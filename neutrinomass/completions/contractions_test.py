"""Compare the signed result with SymPy, including sign-changing symmetries."""

from random import Random

import pytest
import sympy

from neutrinomass.completions.contractions import _canonical_slots, simplify_amplitude
from neutrinomass.tensormethod.core import (
    BOSE,
    FERMI,
    IndexedField,
    Operator,
    delta,
    eps,
)


@pytest.mark.skipif(sympy.__version__ != "1.2", reason="pinned canonicaliser")
def test_mixed_metric_canonicalisation_matches_sympy():
    # Two equal Higgs factors, free generation slots, a colour line with
    # fixed variance, and both orientations of antisymmetric weak metrics.
    fields = [
        IndexedField("H", "i0", comm=BOSE),
        IndexedField("H", "i1", comm=BOSE),
        IndexedField("L", "i2 g0", comm=FERMI),
        IndexedField("Q", "c0 i3 g1", comm=FERMI),
        IndexedField("db", "-c1 g2", comm=FERMI),
        IndexedField("X", "i4 i5", comm=BOSE),
    ]
    rng = Random(21)
    outcomes = set()
    for _ in range(24):
        rng.shuffle(fields)
        indices = list(range(6))
        rng.shuffle(indices)
        pairs = [eps(f"-i{i} -i{j}") for i, j in zip(indices[::2], indices[1::2])]
        tensor = Operator(*fields, delta("c1 -c0"), *pairs)
        ordered = tensor.sorted_components().sorted_components()
        slots = _canonical_slots(ordered)
        assert slots is not None
        result = 0 if slots == 0 else ordered.perm2tensor(slots, True)
        assert str(result) == str(tensor.sorted_components().canon_bp())
        assert str(simplify_amplitude(tensor)) == str(tensor.safe_simplify())
        outcomes.add(result == 0)
    assert outcomes == {True, False}
