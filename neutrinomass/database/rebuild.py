#!/usr/bin/env python3

"""Reproducible, bounded-memory building blocks for database regeneration."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
import gzip
import json
import math
import os
from pathlib import Path
import resource
import sqlite3
import sys
import tempfile
from time import perf_counter

from neutrinomass.completions.completions import (
    _completion_with_momentum_contributions,
    HistoricalDerivativeBasis,
    PROJECTED_LORENTZ_OPERATORS,
    UnreducedSecondDerivativeBasis,
    append_unique_completions,
    are_equivalent_completions,
    base_exotic_label,
    canonical_derivative_partitions,
    canonical_propagator_cut,
    deriv_operator_completion_stream,
    exact_completion_bucket_key,
    exotic_species,
    is_singlet,
    operator_completions,
    operator_strip_derivs,
    partition_leaves,
    unique_lorentz_completion_operator,
    unique_multi_derivative_projection,
)
from neutrinomass.completions.amplitudes import (
    audit_amplitude_symmetrisation,
)
from neutrinomass.completions.routing import (
    InvalidMomentumGraph, local_fermion_numerator, validate_routes,
)
from neutrinomass.completions.equivalence import clear_interaction_graph_cache
from neutrinomass.completions.vertex_cache import vanishes
from neutrinomass.completions.fingerprints import (
    completion_fingerprint,
    democratic_model_fingerprint,
    propagator_model_fingerprint,
    species_model_fingerprint,
)
from neutrinomass.completions.operators import (
    DERIV_EFF_OPERATORS,
    EFF_OPERATORS,
)
from neutrinomass.database.closures import (
    neutrino_mass_estimate,
    numerical_np_scale_estimate,
)
from neutrinomass.database.database import iter_completions
from neutrinomass.database.deduplication import deduplicate_completion_jsonl
from neutrinomass.database.serialization import (
    dumps_completion,
    iter_completion_jsonl,
    loads_completion,
)


REGULAR_KIND = "regular"
DERIVATIVE_KIND = "derivative"


def file_sha256(path):
    digest = sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def peak_memory_mib():
    maximum = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform != "darwin":
        maximum *= 1024
    return maximum / (1024 * 1024)


def operator_registry():
    overlap = set(EFF_OPERATORS) & set(DERIV_EFF_OPERATORS)
    if overlap:
        raise ValueError(f"Operator registries overlap: {sorted(overlap)}")
    return {**EFF_OPERATORS, **DERIV_EFF_OPERATORS}


def operator_kind(operator_name):
    if operator_name in EFF_OPERATORS:
        return REGULAR_KIND
    if operator_name in DERIV_EFF_OPERATORS:
        return DERIVATIVE_KIND
    raise KeyError(operator_name)


def operator_inventory(legacy_dir):
    """Return the exact registry-to-legacy-file mapping or fail visibly."""

    legacy_dir = Path(legacy_dir)
    legacy = {
        path.stem.removeprefix("op_"): path
        for path in legacy_dir.glob("op_*.dat")
    }
    registry = operator_registry()
    missing_definitions = sorted(set(legacy) - set(registry))
    missing_legacy = sorted(set(registry) - set(legacy))
    if missing_definitions or missing_legacy:
        raise ValueError(
            "Registry/legacy inventory mismatch: "
            f"missing definitions={missing_definitions}, "
            f"missing legacy files={missing_legacy}"
        )
    return tuple(
        {
            "operator": name,
            "kind": operator_kind(name),
            "derivatives": (
                operator_strip_derivs(registry[name].operator)["n_derivs"]
                if name in DERIV_EFF_OPERATORS
                else 0
            ),
            "legacy_path": str(legacy[name].resolve()),
            "legacy_sha256": file_sha256(legacy[name]),
        }
        for name in sorted(registry)
    )


def completion_stream(operator_name):
    if operator_name in EFF_OPERATORS:
        return operator_completions(EFF_OPERATORS[operator_name])
    if operator_name in DERIV_EFF_OPERATORS:
        operator = DERIV_EFF_OPERATORS[operator_name]
        return iter(
            deriv_operator_completion_stream(
                operator,
                canonical_partitions=canonical_derivative_partitions(operator),
            )
        )
    raise KeyError(operator_name)


def topology_key(completion):
    return f"{completion.topology}|{completion.canonical_topology}"


def model_strings(completion):
    def quantum_number_string(info):
        lorentz, colour_up, colour_down, isospin, (_, baryon), (_, hypercharge) = info
        return (
            f"{lorentz},{colour_up}{colour_down},{isospin},"
            f"{hypercharge},{baryon}"
        )

    return tuple(
        sorted(
            quantum_number_string(info)
            for info in democratic_model_fingerprint(completion)
        )
    )


def validate_completion(completion, *, check_vanishing=True):
    exotic_species(completion)
    if check_vanishing and any(vanishes(term) for term in completion.terms):
        raise ValueError("vanishing UV interaction")
    if any(
        not is_singlet(term)
        or sum(field.mass_dim for field in term.fields) > 4
        for term in completion.terms
    ):
        raise ValueError("non-renormalisable or non-singlet UV interaction")

    contributions = getattr(completion, "momentum_contributions", ())
    requested_operator = DERIV_EFF_OPERATORS.get(completion.operator.name)
    if requested_operator is not None:
        # Acceptance requires the complete physical derivative budget even
        # when an older record has no route metadata at all.
        validate_routes(completion, derivative_order=operator_strip_derivs(
            requested_operator.operator)["n_derivs"])
    if not contributions:
        return
    for contribution in contributions:
        if contribution.derivative_degree <= 0:
            raise ValueError("recorded propagator contribution has degree zero")
        if not completion.graph.has_edge(*contribution.edge):
            raise ValueError(
                f"recorded contribution edge is absent: {contribution.edge}"
            )
        particle = completion.graph.edges[contribution.edge]["particle"]
        if base_exotic_label(particle) != base_exotic_label(
            contribution.particle
        ):
            raise ValueError(
                "propagator contribution does not match the edge particle"
            )
        exact_matches = [
            field
            for field in completion.exotics
            if field.label == contribution.particle
        ]
        matching_fields = exact_matches or [
            field
            for field in completion.exotics
            if base_exotic_label(field.label)
            == base_exotic_label(contribution.particle)
        ]
        if (
            not matching_fields
            or len({field.is_fermion for field in matching_fields}) != 1
        ):
            raise ValueError("propagator contribution has ambiguous particle")
        field = matching_fields[0]
        if contribution.numerator_kind == "scalar" and not field.is_boson:
            raise ValueError("scalar numerator recorded on a fermion edge")
        if (
            contribution.numerator_kind in {"mass", "momentum"}
            and not field.is_fermion
        ):
            raise ValueError("fermion numerator recorded on a scalar edge")
        if (
            contribution.cut_side
            and contribution.cut_side
            != canonical_propagator_cut(
                completion.partition, completion.graph, contribution.edge
            )
        ):
            raise ValueError("propagator contribution has a noncanonical cut")

    operator = DERIV_EFF_OPERATORS.get(completion.operator.name)
    if operator is not None:
        requested_degree = operator_strip_derivs(operator.operator)["n_derivs"]
        generated_degree = sum(
            contribution.derivative_degree for contribution in contributions
        )
        if generated_degree != requested_degree:
            raise ValueError(
                "propagator contribution degree does not match the operator"
            )


def round_trip_signature(completion):
    projection = getattr(completion, "lorentz_projection", None)
    return (
        completion_fingerprint(completion),
        tuple(completion.momentum_contributions),
        tuple(projection) if projection is not None else None,
    )


class OrderedSignatureDigest:
    def __init__(self):
        self._digest = sha256()
        self._first = True

    def update(self, value):
        if not self._first:
            self._digest.update(b"\n")
        self._digest.update(repr(value).encode("utf-8"))
        self._first = False

    def hexdigest(self):
        return self._digest.hexdigest()


def _new_stats():
    return {
        "records": 0,
        "local": 0,
        "routed": 0,
        "topologies": Counter(),
    }


def _update_stats(stats, completion):
    stats["records"] += 1
    routed = bool(completion.momentum_contributions)
    stats["routed" if routed else "local"] += 1
    stats["topologies"][topology_key(completion)] += 1


def _serialise_stats(stats):
    return {
        "records": stats["records"],
        "local": stats["local"],
        "routed": stats["routed"],
        "topologies": dict(sorted(stats["topologies"].items())),
    }


def write_generated_artifact(
    path,
    completions,
    *,
    terms_prevalidated=False,
    progress=None,
):
    """Atomically write, validate and stream-audit generated completions.

    ``terms_prevalidated`` is reserved for ``completion_stream``: the partition
    constructor has already rejected every symbolically vanishing vertex.
    Singlet, mass-dimension and route invariants are always checked here.
    """

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    source_stats = _new_stats()
    source_digest = OrderedSignatureDigest()
    source_temporary = tempfile.NamedTemporaryFile(
        mode="wb",
        prefix=f".{path.name}.",
        suffix=".tmp.gz",
        dir=path.parent,
        delete=False,
    )
    source_temporary_path = Path(source_temporary.name)
    decoded_temporary = tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        prefix=f".{path.name}.decoded.",
        suffix=".tmp",
        dir=path.parent,
        delete=False,
    )
    decoded_temporary_path = Path(decoded_temporary.name)
    round_trip_stats = _new_stats()
    round_trip_digest = OrderedSignatureDigest()
    decoded_stats = _new_stats()
    decoded_digest = OrderedSignatureDigest()
    decoded_vertex_rejections = 0
    decoded_rejection_topologies = Counter()
    last_progress_record = 0
    try:
        # Keep generation and decoding in separate passes so tensor construction
        # and representative order are identical to the original census.
        with source_temporary, gzip.open(
            source_temporary, "wt", encoding="utf-8", compresslevel=1
        ) as source_stream:
            for completion in completions:
                validate_completion(
                    completion, check_vanishing=not terms_prevalidated
                )
                _update_stats(source_stats, completion)
                source_digest.update(round_trip_signature(completion))
                source_stream.write(dumps_completion(completion) + "\n")
                if progress is not None and source_stats["records"] % 1000 == 0:
                    progress(source_stats["records"])
                    last_progress_record = source_stats["records"]

        if (
            progress is not None
            and source_stats["records"] != last_progress_record
        ):
            progress(source_stats["records"])

        with decoded_temporary:
            for completion in iter_completion_jsonl(source_temporary_path):
                _update_stats(round_trip_stats, completion)
                signature = round_trip_signature(completion)
                round_trip_digest.update(signature)
                if any(term.safe_simplify() == 0 for term in completion.terms):
                    decoded_vertex_rejections += 1
                    decoded_rejection_topologies[topology_key(completion)] += 1
                    continue
                _update_stats(decoded_stats, completion)
                decoded_digest.update(signature)
                decoded_temporary.write(dumps_completion(completion) + "\n")

        source = _serialise_stats(source_stats)
        round_trip = _serialise_stats(round_trip_stats)
        if source != round_trip:
            raise ValueError("record statistics changed across JSONL round trip")
        if source_digest.hexdigest() != round_trip_digest.hexdigest():
            raise ValueError("completion metadata changed across JSONL round trip")
        decoded_temporary_path.replace(path)
    finally:
        source_temporary_path.unlink(missing_ok=True)
        decoded_temporary_path.unlink(missing_ok=True)

    decoded = _serialise_stats(decoded_stats)
    return {
        **decoded,
        "source_records": source["records"],
        "decoded_vertex_rejections": decoded_vertex_rejections,
        "decoded_rejection_topologies": dict(
            sorted(decoded_rejection_topologies.items())
        ),
        "round_trip_digest": decoded_digest.hexdigest(),
        "source_round_trip_digest": source_digest.hexdigest(),
        "sha256": file_sha256(path),
    }


def _invalid_historical_class(completion, error):
    from neutrinomass.database.reports import diagnostic
    return {
        "fingerprint": repr(completion_fingerprint(completion)),
        "topology": topology_key(completion),
        "reason": str(error),
        "diagnostic": getattr(error,"diagnostic",diagnostic(error)),
        "vanishing_term_indices": [
            index
            for index, term in enumerate(completion.terms)
            if term.safe_simplify() == 0
        ],
    }


def partition_bucketable_historical_records(records):
    """Separate records that cannot enter physical-equivalence bucketing."""

    bucketable = []
    invalid = []
    for completion in records:
        try:
            exact_completion_bucket_key(completion)
        except ValueError:
            try:
                validate_completion(completion)
            except ValueError as error:
                invalid.append(_invalid_historical_class(completion, error))
            else:
                raise
        else:
            bucketable.append(completion)
    return bucketable, invalid


def _historical_projection(operator_name):
    """Build the operator-specific projection assignment once per artifact."""

    if operator_name in PROJECTED_LORENTZ_OPERATORS:
        basis = HistoricalDerivativeBasis.from_operator(
            DERIV_EFF_OPERATORS[operator_name]
        )
        def project(completion):
            projection=basis.project_local_numerator(completion)
            if projection is None:
                raise HistoricalRecordRejection(completion,
                    "HISTORICAL_ZERO_LORENTZ_PROJECTION",basis_labels=basis.labels)
            completion.lorentz_projection=projection
        return project

    derivative_operator = DERIV_EFF_OPERATORS.get(operator_name)
    projection = (
        unique_multi_derivative_projection(derivative_operator)
        if derivative_operator is not None
        else None
    )
    if projection is not None:
        return lambda completion: setattr(
            completion, "lorentz_projection", projection
        )
    if (
        derivative_operator is not None
        and operator_strip_derivs(derivative_operator.operator)["n_derivs"] == 2
    ):
        basis = UnreducedSecondDerivativeBasis.from_operator(
            derivative_operator
        )
        return lambda completion: setattr(
            completion,
            "lorentz_projection",
            basis.project_existing_local(completion.operator.operator),
        )
    return lambda completion: None


def _restore_historical_local_numerator(completion):
    """Recover a missing order-one route from the archived UV tree itself."""
    if (completion.momentum_contributions or completion.derivative_edges
            or completion.derivative_routes):
        validate_routes(completion, derivative_order=1)
        return completion
    if any(f.derivs for term in completion.terms for f in term.indexed_fields):
        # A literal vertex derivative can account for the entire order.
        validate_routes(completion, derivative_order=1)
        return completion
    placements = [
        leaf.field for leaf in partition_leaves(completion.partition) if leaf.field.derivs
    ]
    if len(placements) != 1 or placements[0].derivs != 1:
        raise InvalidMomentumGraph("Historical tree lacks a unique order-one placement")
    numerator = local_fermion_numerator(completion, placements[0])
    if numerator is None:
        raise InvalidMomentumGraph("Historical tree lacks a unique kinetic fermion line")
    restored = _completion_with_momentum_contributions(completion, (numerator,))
    validate_routes(restored, derivative_order=1)
    return restored


class HistoricalRecordRejection(ValueError):
    """A concrete archived tree with a proved invalid derivative budget/projection."""
    def __init__(self,completion,code,**details):
        super().__init__(code)
        self.completion=completion
        self.diagnostic=dict(code=code,**details)


def historical_record_normalizer(operator_name):
    # Legacy ``ExoticField(IndexedField(...))`` expressions construct an
    # intermediate generic tensor head before choosing the scalar/fermion
    # completion class.  For repeated higher representations, that head can
    # retain the legacy symmetry object even though its metadata says
    # ``comm='fermi'``.  Reconstructing through the safe schema creates the
    # concrete field class directly and puts historical validation on the same
    # tensor-statistics footing as fresh generation.
    assign_projection = _historical_projection(operator_name)
    operator = DERIV_EFF_OPERATORS.get(operator_name)
    # Placement-dependent projection needs its own historical comparison.
    # Here the archived EFT operator fixes a single Lorentz structure.
    restore_numerator = (
        operator is not None
        and operator_strip_derivs(operator.operator)["n_derivs"] == 1
    )
    order = operator_strip_derivs(operator.operator)["n_derivs"] if operator is not None else 0
    unique = unique_multi_derivative_projection(operator) if order >= 2 else None
    basis = (UnreducedSecondDerivativeBasis.from_operator(operator)
             if order == 2 and unique is None else None)
    def normalize(completion):
        completion = loads_completion(dumps_completion(completion))
        if order >= 2:
            from neutrinomass.completions.physical_routes import local_physical_expansions,physical_numerators
            if unique is None and basis is None:
                raise RuntimeError(f"UNSUPPORTED_HISTORICAL_ROUTING: {operator_name}")
            emitted = False
            for expanded in local_physical_expansions(completion,order,second_derivative_basis=basis):
                emitted = True
                if unique is not None:
                    expanded.lorentz_projection = unique
                yield expanded
            if not emitted:
                numerator_count=len(physical_numerators(completion))
                impossible=numerator_count>order or (order-numerator_count)%2
                raise HistoricalRecordRejection(completion,
                    "HISTORICAL_DERIVATIVE_BUDGET_IMPOSSIBLE" if impossible else "HISTORICAL_ZERO_LORENTZ_PROJECTION",
                    derivative_order=order,physical_numerators=numerator_count)
            return
        if restore_numerator:
            completion = _restore_historical_local_numerator(completion)
        assign_projection(completion)
        yield completion
    return normalize


def iter_historical_records(operator_name, historical_path, *, on_rejection=None):
    normalize = historical_record_normalizer(operator_name)
    for item in iter_completions(historical_path, trusted=True):
        if item.operator_name != operator_name:
            raise ValueError("Historical archive contains another operator")
        try:
            yield from normalize(item.force(trusted=True))
        except HistoricalRecordRejection as error:
            if on_rejection is None:
                raise
            on_rejection(error)


def historical_classes(operator_name, historical_path):
    records = list(iter_historical_records(operator_name, historical_path))
    bucketable, invalid = partition_bucketable_historical_records(records)
    classes = []
    append_unique_completions(classes, bucketable)
    return records, classes, invalid


def write_historical_artifact(operator_name, historical_path, destination):
    """Normalise legacy records to safe JSONL with a bounded Python working set."""

    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        prefix=f".{destination.name}.",
        suffix=".tmp",
        dir=destination.parent,
        delete=False,
    )
    temporary_path = Path(temporary.name)
    records = 0
    bucketable = 0
    invalid = []
    def reject(error):
        nonlocal records
        records+=1
        invalid.append(_invalid_historical_class(error.completion,error))
    try:
        with temporary:
            for completion in iter_historical_records(
                operator_name, historical_path,on_rejection=reject
            ):
                records += 1
                try:
                    exact_completion_bucket_key(completion)
                except ValueError:
                    try:
                        validate_completion(completion)
                    except ValueError as error:
                        invalid.append(
                            _invalid_historical_class(completion, error)
                        )
                    else:
                        raise
                    continue
                bucketable += 1
                temporary.write(dumps_completion(completion) + "\n")
        temporary_path.replace(destination)
    finally:
        temporary_path.unlink(missing_ok=True)

    return {
        "records": records,
        "bucketable_records": bucketable,
        "unbucketable_invalid": invalid,
        "sha256": file_sha256(destination),
    }


def classify_historical_classes(classes):
    valid = []
    invalid = []
    unsupported = []
    for completion in classes:
        try:
            validate_completion(completion)
        except ValueError as error:
            invalid.append(_invalid_historical_class(completion, error))
        else:
            audit = audit_amplitude_symmetrisation(completion)
            if audit.status == "unsupported":
                valid.append(completion)
                unsupported.append(
                    {
                        "fingerprint": repr(completion_fingerprint(completion)),
                        "topology": topology_key(completion),
                        "reason": audit.reason,
                    }
                )
            elif audit.is_zero:
                invalid.append(
                    _invalid_historical_class(completion, ValueError(audit.reason))
                )
            else:
                valid.append(completion)
    return valid, invalid, unsupported


def audit_amplitude_artifact(source, destination):
    """Filter structurally exact classes by full amplitude symmetrisation."""

    source = Path(source)
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        prefix=f".{destination.name}.",
        suffix=".tmp",
        dir=destination.parent,
        delete=False,
    )
    temporary_path = Path(temporary.name)
    fingerprint_database = tempfile.NamedTemporaryFile(
        prefix=f".{destination.name}.fingerprints.",
        suffix=".sqlite3",
        dir=destination.parent,
        delete=False,
    )
    fingerprint_database_path = Path(fingerprint_database.name)
    fingerprint_database.close()
    input_records = 0
    output_records = 0
    rejected_topologies = Counter()
    derivative_sectors = Counter()
    try:
        with temporary, sqlite3.connect(fingerprint_database_path) as connection:
            connection.execute("CREATE TABLE fingerprints (value TEXT NOT NULL)")
            for completion in iter_completion_jsonl(source):
                input_records += 1
                audit = audit_amplitude_symmetrisation(completion)
                if audit.status == "unsupported":
                    raise ValueError(
                        "Cannot audit completion amplitude at record "
                        f"{input_records}: {audit.reason}"
                    )
                derivative_sectors[audit.derivative_sectors] += 1
                if audit.is_zero:
                    rejected_topologies[topology_key(completion)] += 1
                    continue
                output_records += 1
                temporary.write(dumps_completion(completion) + "\n")
                connection.execute(
                    "INSERT INTO fingerprints(value) VALUES (?)",
                    (repr(completion_fingerprint(completion)),),
                )
            connection.commit()
            completion_digest = sha256()
            first = True
            for (fingerprint,) in connection.execute(
                "SELECT value FROM fingerprints ORDER BY value"
            ):
                if not first:
                    completion_digest.update(b"\n")
                completion_digest.update(fingerprint.encode("utf-8"))
                first = False
        temporary_path.replace(destination)
    finally:
        temporary_path.unlink(missing_ok=True)
        fingerprint_database_path.unlink(missing_ok=True)

    return {
        "input_records": input_records,
        "surviving_records": output_records,
        "rejected_records": input_records - output_records,
        "rejected_topologies": dict(sorted(rejected_topologies.items())),
        "derivative_sectors": {
            str(key): value for key, value in sorted(derivative_sectors.items())
        },
        "completion_digest": completion_digest.hexdigest(),
        "source_sha256": file_sha256(source),
        "destination_sha256": file_sha256(destination),
    }


def amplitude_survival_rank(completion):
    """Prefer a nonzero amplitude when exact representatives are equivalent."""

    audit = audit_amplitude_symmetrisation(completion)
    if audit.status == "unsupported":
        raise ValueError(f"Cannot rank completion amplitude: {audit.reason}")
    return 0 if audit.is_zero else 1


def _write_models(path, models):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=path.parent,
        delete=False,
    )
    temporary_path = Path(temporary.name)
    try:
        with temporary:
            for fields, topologies in sorted(models.items()):
                temporary.write(
                    json.dumps(
                        {
                            "fields": list(fields),
                            "topologies": [list(item) for item in sorted(topologies)],
                        },
                        sort_keys=True,
                        separators=(",", ":"),
                    )
                    + "\n"
                )
        temporary_path.replace(path)
    finally:
        temporary_path.unlink(missing_ok=True)
    return file_sha256(path)


def audit_exact_artifact(
    exact_path,
    model_path,
    historical,
    *,
    work_dir=None,
    classify_historical=False,
):
    """Audit exact classes and historical coverage with a disk-backed index."""

    exact_path = Path(exact_path)
    if work_dir is not None:
        Path(work_dir).mkdir(parents=True, exist_ok=True)
    stats = _new_stats()
    digest = OrderedSignatureDigest()
    models = defaultdict(set)
    species_models = set()
    propagator_models = set()
    comparisons = 0
    missing = []
    historical_classes = 0
    valid_historical = 0
    reproduced_historical = 0
    invalid_historical = []
    unsupported_historical = []

    with tempfile.TemporaryDirectory(dir=work_dir) as directory:
        database_path = Path(directory) / "historical-coverage.sqlite3"
        with sqlite3.connect(database_path) as connection:
            connection.execute("PRAGMA temp_store = FILE")
            connection.execute("PRAGMA cache_size = -8192")
            connection.execute(
                "CREATE TABLE exact_classes (bucket_key TEXT, payload TEXT)"
            )
            # Deduplication only removes records from the fully validated raw
            # stream, so the exact audit need only verify structure, metadata,
            # models and historical coverage.
            for completion in iter_completion_jsonl(exact_path):
                _update_stats(stats, completion)
                digest.update(round_trip_signature(completion))
                models[model_strings(completion)].add(
                    (completion.topology, completion.canonical_topology)
                )
                species_models.add(species_model_fingerprint(completion))
                propagator_models.add(
                    propagator_model_fingerprint(completion)
                )
                connection.execute(
                    "INSERT INTO exact_classes(bucket_key, payload) VALUES (?, ?)",
                    (
                        repr(exact_completion_bucket_key(completion)),
                        dumps_completion(completion),
                    ),
                )
            connection.execute(
                "CREATE INDEX exact_class_buckets ON exact_classes(bucket_key)"
            )
            connection.commit()

            for historical_completion in historical:
                clear_interaction_graph_cache()
                historical_classes += 1
                if classify_historical:
                    try:
                        validate_completion(historical_completion)
                    except ValueError as error:
                        invalid_historical.append(
                            _invalid_historical_class(
                                historical_completion, error
                            )
                        )
                        clear_interaction_graph_cache()
                        continue
                rows = connection.execute(
                    "SELECT payload FROM exact_classes WHERE bucket_key = ?",
                    (repr(exact_completion_bucket_key(historical_completion)),),
                )
                for (payload,) in rows:
                    comparisons += 1
                    if are_equivalent_completions(
                        historical_completion, loads_completion(payload)
                    ):
                        valid_historical += 1
                        reproduced_historical += 1
                        break
                else:
                    if classify_historical:
                        audit = audit_amplitude_symmetrisation(
                            historical_completion
                        )
                        if audit.status == "unsupported":
                            valid_historical += 1
                            unsupported_historical.append(
                                {
                                    "fingerprint": repr(
                                        completion_fingerprint(
                                            historical_completion
                                        )
                                    ),
                                    "topology": topology_key(
                                        historical_completion
                                    ),
                                    "reason": audit.reason,
                                }
                            )
                            missing.append(
                                completion_fingerprint(historical_completion)
                            )
                        elif audit.is_zero:
                            invalid_historical.append(
                                _invalid_historical_class(
                                    historical_completion,
                                    ValueError(audit.reason),
                                )
                            )
                        else:
                            valid_historical += 1
                            missing.append(
                                completion_fingerprint(historical_completion)
                            )
                    else:
                        valid_historical += 1
                        missing.append(
                            completion_fingerprint(historical_completion)
                        )
                clear_interaction_graph_cache()

    model_sha256 = _write_models(model_path, models)
    return {
        **_serialise_stats(stats),
        "round_trip_digest": digest.hexdigest(),
        "democratic_models": len(models),
        "species_models": len(species_models),
        "propagator_models": len(propagator_models),
        "model_artifact": {
            "path": str(Path(model_path).resolve()),
            "sha256": model_sha256,
        },
        "historical_comparisons": comparisons,
        "historical_classes": historical_classes,
        "valid_historical_classes": valid_historical,
        "reproduced_historical_classes": reproduced_historical,
        "invalid_historical_classes": invalid_historical,
        "unsupported_historical_classes": unsupported_historical,
        "missing_historical_fingerprints": [repr(item) for item in missing],
    }


def operator_scale_tev(operator):
    return float(
        max(
            numerical_np_scale_estimate(estimate)
            for estimate in neutrino_mass_estimate(operator)
        )
    )


def operator_scale_gev(operator):
    """Physical GeV value; new report schema explicitly stores TeV instead."""
    return 1000 * operator_scale_tev(operator)


def read_model_artifact(path):
    with Path(path).open(encoding="utf-8") as stream:
        for line_number, line in enumerate(stream, start=1):
            if not line.strip():
                continue
            try:
                record = json.loads(line)
                fields = tuple(record["fields"])
                topologies = tuple(tuple(item) for item in record["topologies"])
            except (KeyError, TypeError, ValueError, json.JSONDecodeError) as error:
                raise ValueError(
                    f"Invalid democratic-model record at {path}:{line_number}"
                ) from error
            if fields != tuple(sorted(set(fields))):
                raise ValueError(
                    f"Non-canonical democratic model at {path}:{line_number}"
                )
            yield fields, topologies


def generated_one_loop_weinberg_models():
    from neutrinomass.database.heavyloops import generate_models

    return tuple(
        sorted(
            {
                tuple(sorted({f"{field},0" for field in model}))
                for model in generate_models()
            }
        )
    )


def filter_democratic_registry(registry, scales, one_loop_models):
    """Filter a regenerated democratic registry by mass and one-loop Weinberg."""

    if set(registry) != set(scales):
        raise ValueError("Model registry and operator-scale keys differ")
    survivors = {
        operator: dict(models) for operator, models in registry.items()
    }
    removed_by_mass = Counter()

    def contains_registered_subset(fields, registered):
        fields = tuple(sorted(fields))
        return any(
            subset in registered
            for size in range(1, len(fields) + 1)
            for subset in combinations(fields, size)
        )

    active_sieves = set()
    scale_groups = defaultdict(list)
    for operator, scale in scales.items():
        scale_groups[scale].append(operator)
    for scale in sorted(scale_groups, reverse=True):
        group = sorted(scale_groups[scale])
        for operator in group:
            retained = {}
            for fields, topologies in survivors[operator].items():
                if contains_registered_subset(fields, active_sieves):
                    removed_by_mass[operator] += 1
                else:
                    retained[fields] = topologies
            survivors[operator] = retained
        for operator in group:
            active_sieves.update(survivors[operator])

    one_loop_scale = 605520000000.0 / (16 * math.pi**2)
    one_loop_sieves = set(one_loop_models)
    removed_by_one_loop = Counter()
    for operator in sorted(scales):
        if scales[operator] >= one_loop_scale:
            continue
        retained = {}
        for fields, topologies in survivors[operator].items():
            if contains_registered_subset(fields, one_loop_sieves):
                removed_by_one_loop[operator] += 1
            else:
                retained[fields] = topologies
        survivors[operator] = retained

    return {
        "survivors": survivors,
        "removed_by_mass": dict(sorted(removed_by_mass.items())),
        "removed_by_one_loop_weinberg": dict(
            sorted(removed_by_one_loop.items())
        ),
        "one_loop_scale_tev": one_loop_scale,
    }


def write_filtered_registry(path, survivors):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=path.parent,
        delete=False,
    )
    temporary_path = Path(temporary.name)
    count = 0
    try:
        with temporary:
            for operator, models in sorted(survivors.items()):
                for fields, topologies in sorted(models.items()):
                    count += 1
                    temporary.write(
                        json.dumps(
                            {
                                "operator": operator,
                                "fields": list(fields),
                                "topologies": [
                                    list(item) for item in sorted(topologies)
                                ],
                            },
                            sort_keys=True,
                            separators=(",", ":"),
                        )
                        + "\n"
                    )
        temporary_path.replace(path)
    finally:
        temporary_path.unlink(missing_ok=True)
    return {"records": count, "sha256": file_sha256(path)}


def reference_census_operator(operator_name, historical_path, output_dir, *, hash_seed=None):
    """Generate and verify one registry operator from first principles."""

    started = perf_counter()

    def progress(stage, **details):
        print(
            json.dumps(
                {
                    "event": "census_progress",
                    "operator": operator_name,
                    "stage": stage,
                    "elapsed_seconds": perf_counter() - started,
                    "peak_memory_mib": peak_memory_mib(),
                    **details,
                },
                sort_keys=True,
            ),
            flush=True,
        )

    registry = operator_registry()
    operator = registry[operator_name]
    kind = operator_kind(operator_name)
    derivative_count = (
        operator_strip_derivs(operator.operator)["n_derivs"]
        if kind == DERIVATIVE_KIND
        else 0
    )
    output_dir = Path(output_dir)
    historical_path = Path(historical_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    raw_path = output_dir / f"op_{operator_name}_remediated.jsonl"
    structural_path = (
        output_dir / f"op_{operator_name}_remediated_structural_unique.jsonl"
    )
    exact_path = output_dir / f"op_{operator_name}_remediated_unique.jsonl"
    model_path = output_dir / f"op_{operator_name}_models.jsonl"

    progress("generation_started")
    generated = write_generated_artifact(
        raw_path,
        completion_stream(operator_name),
        terms_prevalidated=True,
        progress=lambda records: progress(
            "generation_records", records=records
        ),
    )
    progress("generation_completed", records=generated["records"])
    clear_interaction_graph_cache()
    # A unique multi-derivative projection identifies its IBP-related literal
    # placements as one exact class.  Those representatives can have different
    # symmetrised tensors, so retain a nonzero representative whenever one was
    # generated.  Other derivative bases encode placement in their projection
    # coordinates and do not need this additional ranking pass.
    representative_options = {}
    if (
        kind == DERIVATIVE_KIND
        and unique_multi_derivative_projection(operator) is not None
    ):
        representative_options = {
            "representative_rank": amplitude_survival_rank,
            "maximum_rank": 1,
        }
    progress("structural_deduplication_started")
    deduplication = deduplicate_completion_jsonl(
        raw_path,
        structural_path,
        work_dir=output_dir,
        **representative_options,
    )
    progress(
        "structural_deduplication_completed",
        classes=deduplication["exact_classes"],
    )
    progress("amplitude_audit_started")
    amplitude_audit = audit_amplitude_artifact(structural_path, exact_path)
    progress(
        "amplitude_audit_completed",
        survivors=amplitude_audit["surviving_records"],
    )
    with tempfile.TemporaryDirectory(dir=output_dir) as directory:
        historical_raw_path = Path(directory) / "historical.jsonl"
        historical_unique_path = Path(directory) / "historical_unique.jsonl"
        progress("historical_normalisation_started")
        historical_input = write_historical_artifact(
            operator_name, historical_path, historical_raw_path
        )
        progress(
            "historical_normalisation_completed",
            records=historical_input["records"],
        )
        progress("historical_deduplication_started")
        historical_deduplication = deduplicate_completion_jsonl(
            historical_raw_path,
            historical_unique_path,
            work_dir=directory,
        )
        progress(
            "historical_deduplication_completed",
            classes=historical_deduplication["exact_classes"],
        )
        progress("exact_audit_started")
        exact = audit_exact_artifact(
            exact_path,
            model_path,
            iter_completion_jsonl(historical_unique_path),
            work_dir=directory,
            classify_historical=True,
        )
        progress(
            "exact_audit_completed",
            reproduced=exact["reproduced_historical_classes"],
            missing=len(exact["missing_historical_fingerprints"]),
        )
    invalid_historical = (
        historical_input["unbucketable_invalid"]
        + exact["invalid_historical_classes"]
    )
    valid_historical_classes = exact["valid_historical_classes"]
    if exact["missing_historical_fingerprints"]:
        raise ValueError(
            f"{len(exact['missing_historical_fingerprints'])} of "
            f"{valid_historical_classes} valid historical classes missing"
        )
    if generated["records"] != deduplication["input_records"]:
        raise ValueError("deduplication input count differs from generated count")
    if amplitude_audit["input_records"] != deduplication["exact_classes"]:
        raise ValueError("amplitude-audit input differs from structural exact count")
    if exact["records"] != amplitude_audit["surviving_records"]:
        raise ValueError("amplitude-audit output count differs from exact audit")
    if generated["sha256"] != deduplication["source_sha256"]:
        raise ValueError("raw artifact hash changed before deduplication")
    structural_sha256 = file_sha256(structural_path)
    if structural_sha256 != deduplication["destination_sha256"]:
        raise ValueError("structural artifact hash changed after deduplication")
    exact_sha256 = file_sha256(exact_path)
    if exact_sha256 != amplitude_audit["destination_sha256"]:
        raise ValueError("physical exact artifact hash changed after amplitude audit")

    return {
        "schema_version": 2,
        "scale_unit": "TeV",
        "operator": operator_name,
        "kind": kind,
        "derivatives": derivative_count,
        "hash_seed": str(
            hash_seed
            if hash_seed is not None
            else os.environ.get("PYTHONHASHSEED", "")
        ),
        "wall_time_seconds": perf_counter() - started,
        "peak_memory_mib": peak_memory_mib(),
        "operator_scale_tev": operator_scale_tev(operator),
        "records": {
            "generator": generated["records"],
            "local": generated["local"],
            "routed": generated["routed"],
        },
        "provisional_records": generated["source_records"],
        "generation_rejections": {
            "decoded_vanishing_uv_interactions": generated[
                "decoded_vertex_rejections"
            ],
            "topologies": generated["decoded_rejection_topologies"],
        },
        "exact_classes": {
            "all": exact["records"],
            "local": exact["local"],
            "routed": exact["routed"],
        },
        "structural_exact_classes": deduplication["exact_classes"],
        "democratic_models": exact["democratic_models"],
        "species_models": exact["species_models"],
        "propagator_models": exact["propagator_models"],
        "historical": {
            "records": historical_input["records"],
            "classes": (
                historical_deduplication["exact_classes"]
                + len(historical_input["unbucketable_invalid"])
            ),
            "valid_classes": valid_historical_classes,
            "invalid_classes": len(invalid_historical),
            "invalid": invalid_historical,
            "amplitude_unsupported": exact[
                "unsupported_historical_classes"
            ],
            "reproduced": exact["reproduced_historical_classes"],
            "missing": 0,
            "exact_comparisons": exact["historical_comparisons"],
            "artifact": {
                "path": str(historical_path.resolve()),
                "sha256": file_sha256(historical_path),
            },
        },
        "topologies": {
            "generator": generated["topologies"],
            "exact_classes": exact["topologies"],
        },
        "completion_digests": {
            "generator": deduplication["input_completion_digest"],
            "structural_exact_classes": deduplication[
                "exact_completion_digest"
            ],
            "exact_classes": amplitude_audit["completion_digest"],
        },
        "round_trip_digests": {
            "generator": generated["round_trip_digest"],
            "exact_classes": exact["round_trip_digest"],
        },
        "deduplication": deduplication,
        "amplitude_symmetrisation": amplitude_audit,
        "artifacts": {
            "generator": {
                "path": str(raw_path.resolve()),
                "sha256": generated["sha256"],
            },
            "exact_classes": {
                "path": str(exact_path.resolve()),
                "sha256": exact_sha256,
            },
            "structural_exact_classes": {
                "path": str(structural_path.resolve()),
                "sha256": structural_sha256,
            },
            "democratic_models": exact["model_artifact"],
        },
    }


def census_operator(operator_name,historical_path,output_dir,*,hash_seed=None,**options):
    """Compatibility entry point using the same durable staged implementation."""
    from neutrinomass.database.pipeline import run_operator
    from neutrinomass.database.provenance import runtime_provenance,scientific_contract
    from neutrinomass.database.checkpoints import atomic_json
    provenance=runtime_provenance(allow_dirty=options.pop("allow_dirty",False))
    if hash_seed is not None and str(hash_seed) != provenance["hash_seed"]:
        raise ValueError("Hash seed must be set before starting the Python interpreter")
    atomic_json(Path(output_dir)/"environment.json",provenance)
    return run_operator(operator_name,historical_path,output_dir,scientific_contract(provenance),**options)
