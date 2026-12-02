"""`_keys`: the structural keys' unique and membership by a sort -- numpy's
own results, byte for byte, without numpy's hash table (roadmap 369)."""
import ast
import inspect
import sys
import warnings

import numpy as np
import numpy.lib._arraysetops_impl as _setops
import pytest

from pycircuit.circuit import (
    _dc_newton_c,
    _keys,
    _stamp_plan,
    _tran_branch,
    analysis,
    circuit,
)
from pycircuit.circuit.dcanalysis import DC
from pycircuit.circuit.tests.test_klu_order import _layers, _mesh
from pycircuit.circuit.transient import Transient

_RNG = np.random.default_rng(369)
_INTS = {
    'empty': np.array([], dtype=np.int64),
    'one': np.array([5]),
    'negative': np.array([-3, 7, -3, 0, -9]),
    'int32 2-D': _RNG.integers(-50, 50, (7, 9)).astype(np.int32),
    'uint8': _RNG.integers(0, 255, 200).astype(np.uint8),
    'all equal': np.full(17, 4, dtype=np.int16),
    'keys': _RNG.integers(0, 10 ** 12, 10 ** 5),
    'extremes': np.array([np.iinfo(np.int64).max, np.iinfo(np.int64).min, 0, np.iinfo(np.int64).max]),
}


def _same(got, ref):
    return (type(got) is type(ref) and got.dtype == ref.dtype and got.shape == ref.shape
            and got.tobytes() == ref.tobytes())


@pytest.mark.parametrize('x', _INTS.values(), ids=_INTS.keys())
def test_unique_is_numpys_for_an_integer_array(x):
    assert _same(_keys.unique(x), np.unique(x))


@pytest.mark.parametrize('x', [np.array([1.5, np.nan, 1.5, -0.0, 0.0]), np.array([True, False, True]),
                               [3, 1, 3], np.ma.masked_array([2, 1, 2], mask=[0, 1, 0])],
                         ids=['floats with NaN', 'bool', 'list', 'masked'])
def test_unique_hands_every_other_input_to_numpy(x, monkeypatch):
    seen = []
    monkeypatch.setattr(np, 'unique', lambda a: seen.append(a) or 'numpy')
    assert _keys.unique(x) == 'numpy' and len(seen) == 1 and seen[0] is x


_PAIRS = {
    '1-D': (_RNG.integers(0, 30, 40), _RNG.integers(0, 30, 10)),
    '2-D a': (_RNG.integers(0, 30, (4, 5)), _RNG.integers(0, 30, 10)),
    'empty b': (_RNG.integers(0, 30, 40), np.array([], dtype=np.int64)),
    'empty a': (np.array([], dtype=np.int64), _RNG.integers(0, 30, 4)),
    'past both ends': (np.array([-7, 0, 31, 99, 30]), np.array([0, 30, 30, 5])),
    'duplicates in b': (np.arange(12), np.array([3, 3, 3, 11, 11])),
    'one b': (np.arange(-2, 3), np.array([0])),
}
_K = _RNG.integers(0, 10 ** 12, 10 ** 5)
_PAIRS['keys'] = (np.concatenate([_RNG.integers(0, 10 ** 12, 10 ** 5), _K[::7]]), _K)


@pytest.mark.parametrize('a, b', _PAIRS.values(), ids=_PAIRS.keys())
def test_isin_is_numpys_for_integer_arrays(a, b):
    assert _same(_keys.isin(a, b), np.isin(a, b))


@pytest.mark.parametrize('a, b', [(np.arange(5, dtype=np.int32), np.arange(3, dtype=np.int64)),
                                  (np.array(3), np.arange(5)), (np.arange(5.0), np.arange(3.0)),
                                  ([1, 2], np.arange(3))],
                         ids=['two dtypes', '0-d a', 'floats', 'list'])
def test_isin_hands_every_other_input_to_numpy(a, b, monkeypatch):
    seen = []
    monkeypatch.setattr(np, 'isin', lambda x, y: seen.append((x, y)) or 'numpy')
    assert _keys.isin(a, b) == 'numpy' and len(seen) == 1


#: the pattern's makers: each asks `_keys`, none numpy's plain unique or isin
_SITES = {'jacobian_structure': analysis.jacobian_structure, 'stamped_places': analysis.stamped_places,
          'places': _stamp_plan.places, '_klu_bind': _dc_newton_c._klu_bind,
          '_plan_nonzeros': _tran_branch._plan_nonzeros}


@pytest.mark.parametrize('fn', _SITES.values(), ids=_SITES.keys())
def test_a_pattern_maker_calls_no_plain_numpy_unique_or_isin(fn):
    calls = [n for n in ast.walk(ast.parse(inspect.getsource(fn).lstrip()))
             if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
             and n.func.attr in ('unique', 'isin') and isinstance(n.func.value, ast.Name)]
    assert calls and {c.func.value.id for c in calls} == {'_keys'}


def test_a_dc_and_a_transient_make_their_patterns_without_the_hash(monkeypatch):
    """A DC and a transient on two grids (one with 0 V vias: the stamped
    places tried, the DC's KLU bound): every pattern maker reached asks
    `_keys`, and numpy's hash table is never under one of them."""
    hashed, asked = [], set()
    orig = _setops._unique_hash

    def hash_(*a, **k):
        f, names = sys._getframe(1), set()
        while f is not None:
            names.add(f.f_code.co_name)
            f = f.f_back
        hashed.append(names & set(_SITES))
        return orig(*a, **k)
    monkeypatch.setattr(_setops, '_unique_hash', hash_)
    for name, fn in (('unique', _keys.unique), ('isin', _keys.isin)):
        def asking(*a, _fn=fn, **k):
            asked.add(sys._getframe(1).f_code.co_name)
            return _fn(*a, **k)
        monkeypatch.setattr(_keys, name, asking)
    for cir in (_layers(8), _mesh(12)):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            DC(cir).solve()
            Transient(cir, toolkit=circuit.numeric).solve(tend=4e-10, timestep=1e-11)
    assert set(_SITES) <= asked
    assert not any(hashed)
