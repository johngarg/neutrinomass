"""Bounded reuse inside a read-only census pass.

A generated vertex and its JSON reconstruction are deliberately checked in
separate scopes. Nothing here certifies a mutable completion, a momentum
route or a candidate species assignment.
"""

from contextlib import contextmanager
from contextvars import ContextVar

_current = ContextVar("census_vertices", default=None)


class VertexCache:
    def __init__(self):
        self.products = {}
        self.vertices = {}
        self.operators = {}
        self.tensors = {}
        self.zeros = {}
        self.fingerprints = {}
        self.keys = {}
        self.matches = {}
        self.encoded = {}
        self.lorentz = {}

    @staticmethod
    def put(table, key, value, limit=2048):
        if len(table) >= limit:
            table.clear()
        table[key] = value
        return value

    def vertex_key(self, term):
        """Ordered tensor factors and slots, up to a bijection of index names.

        Retain both the concrete SymPy head (including its commutation group,
        absent from TensorHead equality) and the physical field metadata.
        Assigning indices on first use preserves every contraction, variance
        and repeated slot. No permutation of like fields is inferred here.
        """
        from neutrinomass.tensormethod.core import IndexedField

        known = self.keys.get(id(term))
        if known is not None:
            return known[1]
        factors = []
        names = {}
        for tensor in term.tensors:
            head = tensor.args[0]
            slots = tuple(
                (
                    i.tensor_index_type,
                    i.is_up,
                    names.setdefault((i.tensor_index_type, i.name), len(names)),
                )
                for i in tensor.indices
            )
            state = None
            if isinstance(tensor, IndexedField):
                state = (
                    tensor.label,
                    tensor.dynkin,
                    tuple(sorted(tensor.charges.items())),
                    tensor.is_conj,
                    tensor.comm,
                    tensor.derivs,
                    tensor.nf,
                    getattr(tensor, "is_unbarred", None),
                )
            factors.append((type(tensor), head, head.comm, state, slots))
        key = tuple(factors)
        # Keep the object alive for as long as we key on its identity.
        self.put(self.keys, id(term), (term, key))
        return key


# Successive units in a worker share only bounded tables. Generated
# objects never enter the decoder's tables. Every record still goes through
# JSON parsing and route validation, even when its vertices repeat.
_decoded = ContextVar("decoded_vertices", default=None)
_generated_results = ContextVar("generated_vertex_results", default=None)


@contextmanager
def vertex_cache(enabled=True, *, decoded=False, generated=False):
    cache = None
    if enabled:
        cache = _decoded.get() if decoded else None
        if cache is None:
            cache = VertexCache()
            if decoded:
                _decoded.set(cache)
            elif generated:
                # A new generation unit owns its products, tensors and
                # assigned symbols. Only pure, value-keyed results survive.
                results = _generated_results.get()
                if results is None:
                    _generated_results.set((cache.zeros, cache.fingerprints))
                else:
                    cache.zeros, cache.fingerprints = results
    token = _current.set(cache)
    try:
        yield
    finally:
        _current.reset(token)


current_cache = _current.get


def vanishes(term):
    cache = current_cache()
    if cache is None:
        return term.safe_simplify() == 0
    key = cache.vertex_key(term)
    if key not in cache.zeros:
        cache.put(cache.zeros, key, term.safe_simplify() == 0)
    return cache.zeros[key]
