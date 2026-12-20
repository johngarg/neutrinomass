"""Signed dummy-index canonicalisation for mixed colour/weak amplitudes.

Use the same slot symmetries and free-index ordering as SymPy 1.2. For a
fixed slot order the least dummy numbering is determined in one pass, even
when some index types have no metric. This avoids recomputing a permutation
orbit for every individual colour and weak slot at every stabiliser level.
"""

from functools import lru_cache

import sympy


@lru_cache(maxsize=256)
def _slot_group(components, fixed):
    from sympy.combinatorics.tensor_can import gens_products, get_transversals

    groups = []
    first = 0
    for base, generators, count, comm in components:
        width = generators[0].size - 2
        fixed_slots = []
        for _ in range(count):
            fixed_slots.append([p - first for p in fixed if first <= p < first + width])
            first += width
        groups.append((list(base), list(generators), fixed_slots, comm))
    size, base, generators = gens_products(*groups)
    transversals = get_transversals(base, generators)
    return size, base, generators, transversals


def _canonical_slots(product):
    from sympy.combinatorics.tensor_can import _is_minimal_bsgs, canonical_free
    from sympy.tensor.tensor import components_canon_args

    permutation, groups, metrics = product._index_structure.indices_canon_args()
    components = components_canon_args(product.components)
    if not groups or any(not _is_minimal_bsgs(list(b), g) for b, g, _, _ in components):
        return None
    components = tuple(
        (tuple(map(int, b)), tuple(g), n, c) for b, g, n, c in components
    )
    size, base, generators, _ = _slot_group(components, ())
    free = groups[0][0]
    # canonical_free extends its base in place.
    order = canonical_free(base[:], generators, permutation, free)
    fixed = tuple(order.index(i) for i in range(free))
    _, base, generators, levels = _slot_group(components, fixed)
    if not _is_minimal_bsgs(base, generators):
        return None

    # For each unused pair the least legal image is the next pair of
    # its type. Colour slots keep their variance. Spinor and weak slots may
    # exchange variance with the sign specified by the metric.
    identity = list(range(size))
    least = identity[:]
    pair = {}
    for group, metric in zip(groups, metrics):
        for up, down in zip(group[::2], group[1::2]):
            pair[up] = pair[down] = (group, metric, up, down)
            least[up] = group[0]
            least[down] = group[0] + (metric is None)

    # Dummy renamings act on values, slot permutations act on positions.
    # They commute. At each position all later permutations fix the prefix.
    # Keep every tie and test the sign before discarding duplicates.
    states = {tuple(order[:-2]): order[-2] != size - 2}
    choices = dict(zip(base, levels))
    fixed_pairs = set()
    for pos in range(size - 2):
        level = choices.get(pos, {pos: identity})
        best = min(least[row[i]] for row in states for i in level)
        following = {}
        for indices, negative in states.items():
            for i, move in level.items():
                slot = indices[i]
                if least[slot] != best:
                    continue
                sign = negative ^ (move[-2] != size - 2)
                if slot == best:
                    row = indices if i == pos else tuple(indices[j] for j in move[:-2])
                else:
                    # Exchange this unused pair with the first unused pair.
                    # If their orientations differ, flip only the incoming one.
                    _, metric, up, down = pair[slot]
                    _, _, target, other = pair[best]
                    rename = identity[:]
                    rename[target], rename[other] = up, down
                    if slot == down and best == target:
                        rename[up], rename[down] = other, target
                        sign ^= bool(metric)
                    else:
                        rename[up], rename[down] = target, other
                    row = tuple(rename[indices[j]] for j in move[:-2])
                if row in following and following[row] != sign:
                    return 0
                following[row] = sign
                if len(following) > 256:
                    return None
        states = following
        if best in pair:
            group, metric, up, down = pair[best]
            if up not in fixed_pairs:
                fixed_pairs.add(up)
                least[down] = down
                for j in range(up + 2, group[-1], 2):
                    least[j] = up + 2
                    least[j + 1] = up + 2 + (metric is None)
    if len(states) != 1:
        return None
    indices, negative = next(iter(states.items()))
    return list(indices) + ([size - 1, size - 2] if negative else [size - 2, size - 1])


def simplify_amplitude(operator):
    """Preserve both the sign and the contraction order of safe_simplify."""
    if sympy.__version__ != "1.2" or len(operator.dum) < 8:
        return operator.safe_simplify()
    try:
        return _simplify_gauge_product(operator)
    except IndexError:
        # Keep the original fallback for SymPy's index-free factor case.
        return operator.safe_simplify()


def _simplify_gauge_product(operator):
    from neutrinomass.tensormethod.core import ISOSPIN

    # The induced gauge operator has no Lorentz slots. Keep metric
    # contraction *after* the first canonicalisation as in Operator.simplify.
    product = operator.sorted_components().sorted_components()
    signed = _canonical_slots(product)
    if signed is None:
        return operator.safe_simplify()
    if signed == 0:
        return 0
    canonical = product.perm2tensor(signed, True)
    return canonical.contract_metric(ISOSPIN.metric).canon_bp()
