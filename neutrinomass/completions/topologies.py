#!/usr/bin/env python3

"""Functions to read and parse topologies generated with Mathematica."""

import os
import ast
from copy import deepcopy
from functools import lru_cache
from glob import glob
from pathlib import Path
import matplotlib.pyplot as plt
import networkx as nx
from typing import NamedTuple
from neutrinomass.tensormethod.core import IndexedField

# PATH_TO_MV = "/Users/johngargalionis/Dropbox/PhD/mv/"
TOPOLOGY_PATH = os.path.join(os.path.dirname(__file__), "topology_data")
# INTERNAL_PATH = "neutrinomass/neutrinomass/completions/topology_data/"
# TOPOLOGY_PATH = PATH_TO_MV + INTERNAL_PATH
PARTITIONS = os.path.join(TOPOLOGY_PATH, "partitions")
DIAGRAMS = os.path.join(TOPOLOGY_PATH, "diagrams")
GRAPHS = os.path.join(TOPOLOGY_PATH, "graphs")


# The 5s2f panels in Fig. 10 of arXiv:2009.13537 were assembled with the
# topology files in lexicographic filename order and then labelled 1--24.
# Keep that published numbering as the user-facing label while retaining the
# generated filename as the canonical topology identifier.
PAPER_TOPOLOGY_PANEL_ORDER = {
    "5s2f": (
        1,
        10,
        11,
        12,
        13,
        14,
        15,
        16,
        17,
        18,
        19,
        2,
        20,
        21,
        22,
        23,
        24,
        3,
        4,
        5,
        6,
        7,
        8,
        9,
    )
}


class Leaf(NamedTuple):
    field: IndexedField
    node: int


def split_topology_name(topology):
    """Return the field-content prefix and integer suffix of a topology name."""

    prefix, number = Path(topology).stem.rsplit("_", 1)
    return prefix, int(number)


def paper_topology_name(topology):
    """Translate a generated topology identifier to its published label."""

    prefix, number = split_topology_name(topology)
    panel_order = PAPER_TOPOLOGY_PANEL_ORDER.get(prefix)
    if panel_order is None:
        return f"{prefix}_{number}"

    try:
        paper_number = panel_order.index(number) + 1
    except ValueError as error:
        raise ValueError(f"Unknown canonical topology: {prefix}_{number}") from error

    return f"{prefix}_{paper_number}"


def canonical_topology_name(topology):
    """Translate a published topology label to its generated identifier."""

    prefix, paper_number = split_topology_name(topology)
    panel_order = PAPER_TOPOLOGY_PANEL_ORDER.get(prefix)
    if panel_order is None:
        return f"{prefix}_{paper_number}"
    if not 1 <= paper_number <= len(panel_order):
        raise ValueError(f"Unknown published topology: {prefix}_{paper_number}")

    return f"{prefix}_{panel_order[paper_number - 1]}"


def paper_topology_sort_key(topology):
    """Sort topology paths by the numerical label used in the paper."""

    return split_topology_name(paper_topology_name(topology))


def topology_files_by_stem(directory, pattern):
    """Return topology files keyed by their generated topology identifier."""

    return {Path(path).stem: path for path in glob(os.path.join(directory, pattern))}


def read_topology_file(data_path) -> str:
    """Reads the topology and returns the contents of the data file as a string."""
    with open(data_path, "r") as f:
        data_string = f.read()

    return data_string


def eval_partition(partition: str):
    """Parse the restricted ``List``/``S``/``F`` topology grammar safely."""

    def parse(node):
        if not isinstance(node, ast.Call) or not isinstance(node.func, ast.Name):
            raise ValueError("Invalid topology partition expression")
        if node.keywords:
            raise ValueError("Topology partition calls cannot have keywords")

        name = node.func.id
        if name == "List":
            return tuple(parse(argument) for argument in node.args)
        if name not in {"S", "F"} or len(node.args) != 1:
            raise ValueError(f"Invalid topology partition constructor {name}")
        argument = node.args[0]
        if not isinstance(argument, ast.Constant) or type(argument.value) is not int:
            raise ValueError("Topology leaf nodes must be integers")
        return Leaf(name, argument.value)

    return parse(ast.parse(partition, mode="eval").body)


def eval_graph(graph: str):
    G = nx.Graph()
    for edge in graph.splitlines():
        i, j = ast.literal_eval(edge)
        if type(i) is not int or type(j) is not int:
            raise ValueError("Topology graph nodes must be integers")
        G.add_edge(i, j)

    return G


def topology_paths(n_scalars, n_fermions):
    """Check all three inventories, in published order, without parsing graphs."""
    pattern = f"{n_scalars}s{n_fermions}f_*"
    partition_files = topology_files_by_stem(PARTITIONS, pattern)
    diagram_files = topology_files_by_stem(DIAGRAMS, pattern)
    graph_files = topology_files_by_stem(GRAPHS, pattern)

    if not partition_files:
        raise Exception("Topologies not found, please generate them again.")

    file_stems = set(partition_files)
    if file_stems != set(diagram_files) or file_stems != set(graph_files):
        raise Exception("Topology partitions, diagrams and graphs do not match.")

    return {
        name: (partition_files[name], diagram_files[name], graph_files[name])
        for name in sorted(file_stems, key=paper_topology_sort_key)
    }


@lru_cache(maxsize=16)
def _selected_topology(partition, graph, stamps):
    # Keep a pristine template. The caller owns a copy of every graph.
    return eval_partition(read_topology_file(partition)), eval_graph(read_topology_file(graph))


def _file_stamp(path):
    stat = os.stat(path)
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def get_topology_data(n_scalars, n_fermions, *, selected=None):
    """Read fresh, independently mutable graphs for the requested topologies."""
    out = []
    for canonical_name, (p, d, g) in topology_paths(n_scalars, n_fermions).items():
        if selected is not None and canonical_name != selected:
            continue
        topology = {}
        if selected is None:
            topology["partition"] = eval_partition(read_topology_file(p))
            topology["graph"] = eval_graph(read_topology_file(g))
        else:
            partition, graph = _selected_topology(p, g, (_file_stamp(p), _file_stamp(g)))
            topology["partition"] = partition
            topology["graph"] = deepcopy(graph)
        # topology["diagram"] = img
        topology["topology"] = paper_topology_name(canonical_name)
        topology["canonical_topology"] = canonical_name
        topology["partition_file"] = p
        topology["diagram_file"] = d
        topology["graph_file"] = g
        out.append(topology)

    return out
