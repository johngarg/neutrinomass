#!/usr/bin/env python3

"""Exact contraction-graph comparisons for completion interactions."""

from collections import Counter, OrderedDict
import weakref

import networkx as nx
from sympy import Rational

from neutrinomass.tensormethod.core import IndexedField
from neutrinomass.completions.vertex_cache import current_cache


def field_label_parts(label: str):
    """Return a base label and its conjugate/Dirac-partner suffix bits."""

    suffix = ""
    while label and label[-1] in "†~":
        suffix = label[-1] + suffix
        label = label[:-1]
    return label, "†" in suffix, "~" in suffix


def _normalise_relabeling(relabeling):
    if isinstance(relabeling, str):
        return relabeling, False, False
    return relabeling


def field_relabeling(label: str, label_mapping):
    """Return the mapped label and the conjugate/Dirac orientation flips."""

    base_label, is_conjugate, is_dirac_partner = field_label_parts(label)
    target_label, conjugate_flip, dirac_flip = _normalise_relabeling(
        label_mapping.get(base_label, base_label)
    )
    target_label += "†" if is_conjugate ^ conjugate_flip else ""
    target_label += "~" if is_dirac_partner ^ dirac_flip else ""
    return target_label, conjugate_flip, dirac_flip


def remapped_field_label(label: str, label_mapping) -> str:
    """Relabel an exotic field, applying any supplied orientation flips."""

    return field_relabeling(label, label_mapping)[0]


def _index_key(index):
    raised_index = index if index.is_up else -index
    return index.index_type, str(raised_index)


def _field_signature(field, label_mapping):
    label = remapped_field_label(field.label, label_mapping)
    charges = tuple(
        sorted(
            (name, str(value)) for name, value in field.charges.items()
        )
    )
    return (
        "field",
        label,
        field.dynkin,
        charges,
        "fermi" if field.is_fermion else "bose",
        field.derivs,
    )


def _invariant_signature(invariant):
    head = str(invariant).partition("(")[0]
    return "invariant", head, len(invariant.indices)


def _set_coarse_key(graph):
    node_counts = Counter(
        (data["signature"], graph.degree[node])
        for node, data in graph.nodes(data=True)
    )
    graph.graph["coarse_key"] = tuple(sorted(node_counts.items(), key=repr))


def _mapping_items(label_mapping):
    return tuple(
        (source_label, *_normalise_relabeling(relabeling))
        for source_label, relabeling in sorted(label_mapping.items())
    )


def _interaction_graph(term, mapping_items) -> nx.Graph:
    """Return the tensor-factor/index incidence graph for one interaction.

    Factor ordering and dummy-index names are deliberately absent from the graph.
    Index variance and invariant tensors remain explicit, so inequivalent gauge and
    Lorentz contractions do not collapse to the same representation.
    """

    cache_key = (id(term), mapping_items)
    cached = _GRAPH_CACHE.get(cache_key)
    if cached is not None and cached[0]() is term:
        _GRAPH_CACHE.move_to_end(cache_key)
        return cached[1]

    label_mapping = {
        source_label: (target_label, conjugate_flip, dirac_flip)
        for source_label, target_label, conjugate_flip, dirac_flip in mapping_items
    }
    tensors = [tensor for tensor in term.tensors if hasattr(tensor, "indices")]
    tensor_indices = [
        tuple(
            index
            for index in tensor.indices
            if index.index_type != "Generation"
        )
        for tensor in tensors
    ]
    index_counts = Counter(
        _index_key(index) for indices in tensor_indices for index in indices
    )
    index_nodes = {}
    graph = nx.Graph()

    for factor_number, (tensor, indices) in enumerate(zip(tensors, tensor_indices)):
        factor_node = ("factor", factor_number)
        if isinstance(tensor, IndexedField):
            signature = _field_signature(tensor, label_mapping)
        else:
            signature = _invariant_signature(tensor)
        graph.add_node(factor_node, signature=signature)

        for slot_number, index in enumerate(indices):
            index_key = _index_key(index)
            index_node = index_nodes.get(index_key)
            if index_node is None:
                index_node = ("index", len(index_nodes))
                index_nodes[index_key] = index_node
                graph.add_node(
                    index_node,
                    signature=(
                        "index",
                        index.index_type,
                        "free" if index_counts[index_key] == 1 else "contracted",
                    ),
                )

            port_node = ("port", factor_number, slot_number)
            graph.add_node(
                port_node,
                signature=("port", index.index_type, index.is_up),
            )
            graph.add_edge(factor_node, port_node)
            graph.add_edge(port_node, index_node)

    _set_coarse_key(graph)
    _cache_interaction_graph(cache_key, term, graph)
    return graph


def interaction_graph(term, label_mapping=None) -> nx.Graph:
    """Return the tensor-factor/index incidence graph for one interaction.

    Factor ordering and dummy-index names are deliberately absent from the graph.
    Index variance and invariant tensors remain explicit, so inequivalent gauge and
    Lorentz contractions do not collapse to the same representation.
    """

    return _interaction_graph(term, _mapping_items(label_mapping or {}))


_GRAPH_CACHE_MAXSIZE = 50_000
_GRAPH_CACHE = OrderedDict()


def _cache_interaction_graph(cache_key, term, graph):
    def expire(term_reference):
        cached = _GRAPH_CACHE.get(cache_key)
        if cached is not None and cached[0] is term_reference:
            _GRAPH_CACHE.pop(cache_key, None)

    _GRAPH_CACHE[cache_key] = (weakref.ref(term, expire), graph)
    if len(_GRAPH_CACHE) > _GRAPH_CACHE_MAXSIZE:
        _GRAPH_CACHE.popitem(last=False)


def clear_interaction_graph_cache():
    """Release cached NetworkX graphs between independent workloads."""

    _GRAPH_CACHE.clear()


def _conjugated_index_type(index_type):
    if index_type == "Undotted":
        return "Dotted"
    if index_type == "Dotted":
        return "Undotted"
    return index_type


def _conjugated_field_signature(signature, self_conjugate_scalar=False):
    _, label, dynkin, charges, comm, derivs = signature
    base_label, is_conjugate, is_dirac_partner = field_label_parts(label)
    if self_conjugate_scalar:
        conjugated_label = base_label
    else:
        conjugated_label = base_label + ("" if is_conjugate else "†")
    conjugated_label += "~" if is_dirac_partner else ""
    conjugated_dynkin = dynkin[1] + dynkin[0] + dynkin[3] + dynkin[2] + dynkin[4]
    conjugated_charges = tuple(
        (name, str(-Rational(value))) for name, value in charges
    )
    return (
        "field",
        conjugated_label,
        conjugated_dynkin,
        conjugated_charges,
        comm,
        derivs,
    )


def conjugated_interaction_graph(term):
    """Return the graph of an interaction's implicit Hermitian conjugate."""

    cache_key = (id(term), "conjugate")
    cached = _GRAPH_CACHE.get(cache_key)
    if cached is not None and cached[0]() is term:
        _GRAPH_CACHE.move_to_end(cache_key)
        return cached[1]

    graph = interaction_graph(term).copy()
    tensors = [tensor for tensor in term.tensors if hasattr(tensor, "indices")]
    real_scalar_factors = {
        ("factor", factor_number)
        for factor_number, tensor in enumerate(tensors)
        if tensor.__class__.__name__ == "RealScalar"
    }
    for node, data in graph.nodes(data=True):
        signature = data["signature"]
        if signature[0] == "field":
            data["signature"] = _conjugated_field_signature(
                signature, node in real_scalar_factors
            )
        elif signature[0] == "port":
            _, index_type, is_up = signature
            data["signature"] = (
                "port",
                _conjugated_index_type(index_type),
                not is_up if index_type == "Colour" else is_up,
            )
        elif signature[0] == "index":
            _, index_type, status = signature
            data["signature"] = (
                "index",
                _conjugated_index_type(index_type),
                status,
            )
    _set_coarse_key(graph)
    _cache_interaction_graph(cache_key, term, graph)
    return graph


_NODE_MATCH = nx.algorithms.isomorphism.categorical_node_match("signature", None)


def equivalent_interactions(term1, term2, label_mapping=None) -> bool:
    """Return whether two interactions have isomorphic contraction graphs."""

    graph1 = interaction_graph(term1, label_mapping)
    graph2 = interaction_graph(term2)
    if graph1.graph["coarse_key"] != graph2.graph["coarse_key"]:
        return False
    return nx.is_isomorphic(graph1, graph2, node_match=_NODE_MATCH)


def equivalent_lagrangians(terms1, terms2, label_mapping=None) -> bool:
    """Compare two interaction multisets, including repeated terms."""

    if len(terms1) != len(terms2):
        return False

    # Relabelling changes field signatures, not incidence or node degrees.
    # Reject impossible assignments using the *same* necessary invariant as
    # the full graph comparator, before building any relabelled graphs or
    # running isomorphism. Keep counts: repeated interactions and factors matter.
    right_graphs = [
        (interaction_graph(term), conjugated_interaction_graph(term))
        for term in terms2
    ]
    right_by_key = {}
    for number, alternatives in enumerate(right_graphs):
        for graph in alternatives:
            key = frozenset(graph.graph["coarse_key"])
            right_by_key.setdefault(key, set()).add(number)

    possible = []
    for term in terms1:
        graph = interaction_graph(term)
        counts = Counter()
        for (signature, degree), count in graph.graph["coarse_key"]:
            if signature[0] == "field":
                signature = (signature[0],
                    remapped_field_label(signature[1], label_mapping or {}),
                    *signature[2:])
            counts[signature, degree] += count
        matches = right_by_key.get(frozenset(counts.items()))
        if not matches:
            return False
        possible.append(matches)

    # A necessary perfect matching also rejects multiplicity conflicts without
    # performing expensive contraction isomorphisms. This is not an equality
    # proof: rebuild the graph below from exact matches only.
    coarse_matches = nx.Graph()
    left_nodes = [("left", index) for index in range(len(terms1))]
    right_nodes = [("right", index) for index in range(len(terms2))]
    coarse_matches.add_nodes_from(left_nodes, bipartite=0)
    coarse_matches.add_nodes_from(right_nodes, bipartite=1)
    coarse_matches.add_edges_from(
        (("left", i), ("right", j))
        for i, matches in enumerate(possible) for j in sorted(matches)
    )
    coarse_matching = nx.algorithms.bipartite.maximum_matching(
        coarse_matches, top_nodes=left_nodes
    )
    if not all(node in coarse_matching for node in left_nodes):
        return False

    candidate_matches = nx.Graph()
    candidate_matches.add_nodes_from(left_nodes, bipartite=0)
    candidate_matches.add_nodes_from(right_nodes, bipartite=1)

    cache = current_cache()
    mapping = _mapping_items(label_mapping or {})
    left_graphs = [interaction_graph(term, label_mapping) for term in terms1]
    for left_number, left_graph in enumerate(left_graphs):
        for right_number in sorted(possible[left_number]):
            alternatives = right_graphs[right_number]
            for conjugated, right_graph in enumerate(alternatives):
                if left_graph.graph["coarse_key"] != right_graph.graph["coarse_key"]:
                    continue
                if cache is None:
                    match = nx.is_isomorphic(left_graph, right_graph, node_match=_NODE_MATCH)
                else:
                    # Cache the exact comparison of a single pair. Sharing
                    # one interaction does not equate the whole Lagrangian.
                    key = (cache.vertex_key(terms1[left_number]), mapping,
                           cache.vertex_key(terms2[right_number]), conjugated)
                    if key not in cache.matches:
                        result = nx.is_isomorphic(left_graph, right_graph, node_match=_NODE_MATCH)
                        cache.put(cache.matches, key, result)
                    match = cache.matches[key]
                if match:
                    candidate_matches.add_edge(
                        ("left", left_number), ("right", right_number)
                    )
                    break

    matching = nx.algorithms.bipartite.maximum_matching(
        candidate_matches, top_nodes=left_nodes
    )
    return all(node in matching for node in left_nodes)
