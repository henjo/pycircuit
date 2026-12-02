"""Sets of integer keys -- a matrix's places as row x n + column -- made by a
sort.

numpy's plain `np.unique(x)` (no index, inverse or counts asked) finds the
distinct values with a hash table and then sorts them; on the structural
keys of a large circuit (millions of int64) that is ~25x slower than
sorting the keys and keeping the first of each run, which gives the same
array.  `np.isin` makes such a unique of its second argument.  `unique` and
`isin` here return exactly what numpy's do -- the same values, dtype and
shape -- for integer arrays, and hand anything else to numpy.  Used where
a circuit's pattern is made: `analysis.jacobian_structure` and
`stamped_places`, `_stamp_plan.places`, `_tran_branch`'s C positions,
`_dc_newton_c`'s KLU bind."""
import numpy as np


def _ints(a):
    return type(a) is np.ndarray and a.dtype.kind in 'iu'


def unique(x):
    """`np.unique(x)` for an integer ndarray: its distinct values, sorted,
    flattened, of its dtype -- by a sort of a copy; else numpy's."""
    if not _ints(x):
        return np.unique(x)
    s = np.sort(x, axis=None)
    if s.size:
        first = np.empty(s.size, dtype=bool)
        first[0] = True
        np.not_equal(s[1:], s[:-1], out=first[1:])
        s = s[first]
    return s


def isin(a, b):
    """`np.isin(a, b)` for integer ndarrays of one dtype, `a` not 0-d:
    whether each element of `a` is in `b`, shaped as `a` -- `b`'s distinct
    values (`unique`) searched; else numpy's."""
    if not (_ints(a) and _ints(b) and a.dtype == b.dtype and a.ndim):
        return np.isin(a, b)
    u = unique(b)
    if not u.size:
        return np.zeros(a.shape, dtype=bool)
    i = np.minimum(np.searchsorted(u, a), u.size - 1)
    return u[i] == a
