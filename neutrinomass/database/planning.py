"""Stable ordered generation ranges; no scientific class is pruned here."""

import hashlib
import json
from math import factorial

from neutrinomass.completions.completions import (
    derivative_generation_context, colour_singlets,
    operator_strip_derivs, construct_operator,
)
from neutrinomass.completions.core import EffectiveOperator
from neutrinomass.completions.topologies import topology_paths
from neutrinomass.database.checkpoints import atomic_json
from neutrinomass.database.rebuild import operator_registry, operator_kind, DERIVATIVE_KIND


def save_plan(path, contract, units):
    """Keep compatible plans intact and return the checksum of the checked bytes."""
    document = dict(contract=contract, units=units)
    if not path.exists():
        atomic_json(path, document)
    raw = path.read_bytes()
    if json.loads(raw) != document:
        raise ValueError("Incompatible operator execution plan")
    return hashlib.sha256(raw).hexdigest()


def plan_identity(path):
    info = path.stat()
    return (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns)


def load_prepared_plan(path, expected_sha256):
    """Hash and decode the same bytes once, before the worker uses any unit."""
    identity = plan_identity(path)
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected_sha256 or plan_identity(path) != identity:
        raise ValueError(f"Generation plan changed since preparation: {path}")
    return json.loads(raw), identity, expected_sha256


def generation_plan(operator_name,assignment_size=256):
    if assignment_size < 1:
        raise ValueError("Assignment chunk size must be positive")
    operator=operator_registry()[operator_name]
    producers=[]
    if operator_kind(operator_name) == DERIVATIVE_KIND:
        _,combos,_,_,_=derivative_generation_context(operator)
        producers.extend(("local",i,combo) for i,combo in enumerate(combos)
                         if combo.operator.simplify() != 0)
        fields,epsilons,_=operator_strip_derivs(operator.operator).values()
        producers.append(("routed",None,EffectiveOperator(operator_name,construct_operator(fields,epsilons))))
    else:
        producers.append(("regular",None,operator))
    units=[]
    for producer,placement,combo in producers:
        kind=combo.topology_type
        assignments=factorial(kind["n_scalars"])*factorial(kind["n_fermions"])
        colours=len(colour_singlets([combo.operator],overcomplete=True))
        for topology in topology_paths(**kind):
            for colour in range(colours):
                for start in range(0,assignments,assignment_size):
                    units.append(dict(producer=producer,placement=placement,
                        topology=topology,colour=colour,
                        assignment_start=start,assignment_stop=min(start+assignment_size,assignments)))
    return units
