"""The C backend for chained `Behavioural` elements (`_hdl_cbackend`).

The claim under test is BIT-IDENTITY with the numpy path: an element
whose class runs `backend='c'` must return, from `i`, `G`, `q` and `C`,
the same BYTES the generated numpy source returns, over sweeps that
include the extremes the kernel's safety primitives exist for.  Three
exceptions, each measured, each named, each pinned by its own test
rather than hidden in a tolerance:

* **tanh, and on some CPUs more** -- numpy ships its own vectorised
  `tanh`, which differs from libm's by an ulp in ~30% of arguments; on a
  CPU where numpy brings its own `exp`, `log`, ... too (AVX-512 builds),
  those differ as well.  `_hdl_cbackend.libm_check` lists them, once a
  process (here: tanh).  A chain calling a listed function agrees with
  the numpy path only to that ulp (amplified where the model cancels),
  and agrees BITWISE with the same numpy source run with the C library's
  functions -- which is what `test_the_listed_functions_are_the_whole_
  difference` asserts, converting the tolerance into a named cause.
* **the sign of exact zeros** -- the numpy path computes integer-typed
  subchains (`numpy.where(c, 1, 0)` is int64, and an integer zero
  carries no sign) where C is all doubles, so a C zero can be `-0.0`
  where numpy's is `+0.0`.  Values compare equal; only bytes differ.
* **a parameter set the numpy path cannot evaluate** -- an
  all-parameter denominator of exactly zero (`area/rc` at the default
  `rc=0`) raises `ZeroDivisionError` from Python where C returns
  `inf`.  That is a fact about the parameter set (`param = 0` is not
  an off-switch), so the sweeps here use parameter sets the numpy path
  accepts.

Then the machinery around the kernel: selection and status (a request
for C that cannot be served must SAY so, loudly, and run numpy), the
`.so` store (keyed by source + compiler + flags; corrupt objects
rebuilt; warm objects served with no compiler on the PATH), the compile
cache carrying the C text across interpreters, solver-level parity on
DC and transient, and the mutation checks that prove these tests can
fail: a broken kernel helper is caught by the sweep, and every key
ingredient actually changes the key.
"""

import contextlib
import itertools
import math
import os
import re
import shutil
import subprocess
import sys
import textwrap
import warnings

import numpy as np
import pytest
import sympy

import pycircuit.circuit.circuit
import pycircuit.circuit.circuit as cm
from pycircuit.circuit import _hdl_cache as hc
from pycircuit.circuit import _cbuild
from pycircuit.circuit import _hdl_cbackend as cb
from pycircuit.circuit import elements_hdl as eh
from pycircuit.circuit import hdl
from pycircuit.circuit.circuit import Node, defaultepar
from pycircuit.circuit.hdl import (Behavioural, Branch, Contribution,
                                   Collapse, var, maxc, minc)
from pycircuit.utilities.param import Parameter

_CC = cb.find_compiler()[0]
needs_cc = pytest.mark.skipif(_CC is None, reason='no C compiler')

PDK = os.path.expanduser(
    '~/source/IHP-Open-PDK/ihp-sg13g2/libs.tech/ngspice/models')
needs_pdk = pytest.mark.skipif(not os.path.isdir(PDK),
                               reason='IHP Open PDK not present')


## ----------------------------------------------------------------------
## Helpers.

#: Parameter overrides that turn ON the parasitic branches these classes
#: collapse away at their defaults, so the sweep exercises them.
#:
#: NOT a defect list, and an earlier version of this comment said it was
#: ("classes whose DEFAULTS the numpy path cannot evaluate").  Measured
#: 2026-08-26 across all 37 library classes at 28 bias points and four
#: methods: no class raises at its defaults.  What raises is the
#: UNCOLLAPSED BASE function called directly -- which no instance runs,
#: because `Collapse` retargets every instance to a variant with the
#: dividing branch removed.  That is what `rc = 0` is declared to mean.
KW = {'GummelPoonNpnHdl': dict(rc=2.0, re=1.0, rb=100.0),
      'GummelPoonPnpHdl': dict(rc=2.0, re=1.0, rb=100.0),
      'GummelPoonNpnThermalHdl': dict(rc=2.0, re=1.0, rb=100.0,
                                      rth=200.0),
      'RThermalHdl': dict(rth=40.0),
      'PhotodiodeHdl': dict(rsh=1e6, rs=1.0),
      'LedHdl': dict(rs=2.0),
      'MesfetStatzHdl': dict(rs=1.0, rd=1.0),
      'DiodeSpiceThermalHdl': dict(rth=200.0, rs=1.0),
      'DiodeSpiceHdl': dict(IS=1e-14, n=1.6, rs=2.0, cjo=1e-12, tt=1e-9)}


def chained_classes():
    out = []
    for name, c in sorted(vars(eh).items()):
        if isinstance(c, type) and issubclass(c, Behavioural) and \
                c is not Behavioural and '_hdl_info' in c.__dict__:
            out.append(name)
    return out


ALL_CLASSES = chained_classes()
CHAINED = [n for n in ALL_CLASSES if getattr(eh, n)._hdl_info['chained']]
EAGER = [n for n in ALL_CLASSES if n not in CHAINED]


def _instance(cls, **kw):
    e = cls(*[Node('n%d' % k) for k in range(len(cls.terminals))], **kw)
    e.update_iparv()
    return e


@contextlib.contextmanager
def c_backend(cls):
    """The class pinned to C for the block, restored (to whatever the
    environment says) afterwards -- a leaked pin would silently turn
    the REST of the suite into a C-backend run."""
    hdl.set_backend('c', cls)
    try:
        yield
    finally:
        hdl.set_backend(None, cls)


@contextlib.contextmanager
def numpy_backend(cls):
    """The class pinned to numpy for the block -- the REFERENCE side of a
    comparison: under the default ('auto') a class with an instance runs
    C, so a reference taken through the element methods unpinned would
    compare C with C -- restored afterwards."""
    hdl.set_backend('numpy', cls)
    try:
        yield
    finally:
        hdl.set_backend(None, cls)


def _points(n, count=50, seed=0):
    rng = np.random.default_rng(seed)
    pts = [np.ascontiguousarray(p) for p in rng.uniform(-2, 2, (count, n))]
    pts += [np.full(n, v) for v in (1e30, -1e30, 100.0, -100.0, 0.7, 0.0)]
    return pts


def _c_funcs(cls):
    """The distinct chained functions of `cls` that carry a C kernel."""
    funcs = cls._hdl_info['funcs']
    seen, out = set(), []
    for name in cb.C_FUNCS:
        f = funcs.get(name)
        if f is None or id(f) in seen:
            continue
        seen.add(id(f))
        if f.__dict__.get('_hdl_c') is not None:
            out.append((name, f))
    return out


def _compare(ref, out):
    """`'equal'`, `'nan-bits'`, `'zero-sign'` or `'value'`.

    ⚠ **`'zero-sign'` used to mean two different things.**  It was
    returned whenever the values all compared equal but the bytes did
    not -- which is true of a signed zero AND of two NaNs with different
    sign bits, and those are not the same finding.  Split 2026-08-27
    (roadmap sec. 37), after a change was refused on the strength of "16
    signed zeros in PSP's G" that turned out to be **240 NaN sign bits**
    at 16 bias points, all of them points where `G` is already NaN in
    both paths (`fff8000000000000` against `7ff8000000000000`).

    The distinction matters because the two carry different weight.  A
    signed zero is a real, observable value: `1/-0.0` is `-inf`.  **A
    NaN's sign bit is not specified by IEEE-754** for the operations
    that produce one, is not preserved through arithmetic, and cannot be
    observed by any consumer -- every use of a NaN yields a NaN.
    Requiring the two backends to agree on it is requiring something the
    standard does not define.
    """
    ref = np.asarray(ref, float)
    out = np.asarray(out, float)
    if ref.tobytes() == out.tobytes():
        return 'equal'
    both_nan = np.isnan(ref) & np.isnan(out)
    eq = (ref == out) | both_nan
    if not bool(eq.all()):
        return 'value'
    ## Every differing byte is inside a NaN?  Then the disagreement is
    ## about a bit nothing defines.
    rb = ref.view(np.uint64).reshape(ref.shape)
    ob = out.view(np.uint64).reshape(out.shape)
    differing = rb != ob
    return 'nan-bits' if bool((differing & ~both_nan).sum() == 0) else 'zero-sign'


def _sweep(e, cls, pts, ulp=frozenset()):
    """{func name: {'equal': n, 'zero-sign': n, 'value': n}} comparing
    the C kernel against the numpy function it was printed from -- run
    with the C library's functions for those of `ulp` (`_ulp_names`)."""
    args = [float(v) for v in hdl._args_of(e, defaultepar)]
    out = {}
    for name, f in _c_funcs(cls):
        kern = f.__dict__['_hdl_c']
        ref_f = _libm_twin(f, ulp) if ulp else f
        tally = {'equal': 0, 'nan-bits': 0, 'zero-sign': 0,
                 'value': 0}
        for x in pts:
            with np.errstate(all='ignore'):
                ref = np.asarray(ref_f(x, *args), float)
            tally[_compare(ref, kern(e, x, defaultepar))] += 1
        out[name] = tally
    return out


_LIBM_FNS = {}


def _libm_fn(c):
    """The C library's `c` as numpy would be called: a numpy float for a
    scalar (or 0-d array), an array for an array -- through ctypes, so with
    C's inf and NaN where Python's `math` would raise."""
    f = _LIBM_FNS.get(c)
    if f is not None:
        return f
    import ctypes
    import ctypes.util
    raw = getattr(ctypes.CDLL(ctypes.util.find_library('m') or None), c)
    raw.restype = ctypes.c_double
    if c in cb._LIBM_BINARY:
        raw.argtypes = [ctypes.c_double, ctypes.c_double]

        def f(a, b):
            a, b = np.asarray(a, float), np.asarray(b, float)
            if a.ndim == 0 and b.ndim == 0:
                return np.float64(raw(float(a), float(b)))
            A, B = np.broadcast_arrays(a, b)
            return np.array([raw(float(p), float(q)) for p, q in zip(A.ravel(), B.ravel())]
                            ).reshape(A.shape)
    else:
        raw.argtypes = [ctypes.c_double]

        def f(v):
            a = np.asarray(v, float)
            if a.ndim == 0:
                return np.float64(raw(float(a)))
            return np.array([raw(float(t)) for t in a.ravel()]).reshape(a.shape)
    _LIBM_FNS[c] = f
    return f


def _libm_twin(f, names):
    """`f._src` re-executed with each function of `names` (C names, as
    `_hdl_cbackend.libm_check` lists them) swapped for the C library's --
    the ONLY difference from the real numpy path.  `pow` is numpy's `**`
    and cannot be swapped: where it is listed the caller cannot have a
    bitwise twin (`_twin_exact`)."""
    import types
    proxy = types.ModuleType('numpy')
    proxy.__dict__.update(np.__dict__)
    for c, n in cb.LIBM_PAIRS:
        if c in names and c != 'pow':
            setattr(proxy, n, _libm_fn(c))
    ns = hdl._chain_namespace(dict(hdl._KERNEL_NUMPY, _wrapfloor=np.floor))
    ns['numpy'] = proxy
    exec(compile(f._src, '<libm>', 'exec'), ns)  # noqa: S102 -- the twin is the source, re-run
    return ns['_f']


def _ulp_names(found):
    """The listed functions (`libm_check`) the C kernels `found` call."""
    return frozenset().union(*(cb.libm_calls(f._csrc) for _nm, f in found)) & cb.libm_check()


def _twin_exact(names):
    """Whether `_libm_twin` reproduces the kernel bit for bit: every listed
    function it calls can be swapped (`pow` cannot)."""
    return 'pow' not in names


def _class_ulp(cls):
    """The listed functions (`libm_check`) the C of `cls`'s chain functions
    calls, bound or not."""
    funcs = cls._hdl_info['funcs']
    return frozenset().union(*(cb.libm_calls(f._csrc) for f in funcs.values()
                               if getattr(f, '_csrc', None))) & cb.libm_check()


def _agree(ref, got, cls):
    """The C answer `got` against the numpy path's `ref`: the same bytes --
    or, where the class's C calls a listed function (`libm_check`: numpy's
    own differs on this CPU; tanh here, exp, log, ... on some CPUs), the
    same values within the band `test_class_bitwise` holds those classes to."""
    ref, got = np.asarray(ref, float), np.asarray(got, float)
    if ref.tobytes() == got.tobytes():
        return True
    if ref.shape != got.shape or not _class_ulp(cls):
        return False
    eq = (ref == got) | (np.isnan(ref) & np.isnan(got))
    scale = float(np.nanmax(np.abs(np.where(np.isfinite(ref), ref, 0.0)))) if ref.size else 0.0
    return bool(np.allclose(np.where(eq, 0.0, ref), np.where(eq, 0.0, got),
                            rtol=1e-6, atol=1e-9 * max(1.0, scale)))


## ----------------------------------------------------------------------
## Bit identity across the library.

@needs_cc
class TestLibraryBitIdentity(object):
    """Every chained library class, every per-iteration function, 56
    points including +-1e30: the C kernel returns the numpy bytes, with
    only the two named exceptions."""

    @pytest.mark.parametrize('name', CHAINED)
    def test_class_bitwise(self, name):
        ## THE CLASS AN INSTANCE RUNS (2026-10-04).  A MOSFET at its defaults
        ## (no `rd`, `rs`) is a collapse variant; its base class's functions,
        ## which this test compared until then, keep the internal nodes and
        ## divide by the zero resistances -- `i` NaN in 67 % of its entries at
        ## these points, `G` in 22 %, and NaN equals NaN: a fault planted in
        ## the variant's kernel passed it, and the variant's kernels -- the
        ## code a MOSFET runs -- were checked nowhere here
        e = _instance(getattr(eh, name), **KW.get(name, {}))
        cls = type(e)
        n = len(hdl.x_layout(cls))
        args = [float(v) for v in hdl._args_of(e, defaultepar)]
        with c_backend(cls):
            assert cls._hdl_backend_status == 'c', cls._hdl_backend_status
            found = _c_funcs(cls)
            assert found, 'no C kernels attached'
            ## (not vacuous: the reference is a number in most entries)
            for fname, f in found:
                with np.errstate(all='ignore'):
                    share = np.mean([np.isfinite(np.asarray(f(x, *args), float)).mean()
                                     for x in _points(n)])
                assert share > 0.5, (fname, share)
            ulp = _ulp_names(found)
            if not ulp:
                tallies = _sweep(e, cls, _points(n))
                for fname, t in tallies.items():
                    ## Value-identical everywhere; bytes identical bar
                    ## the zero-sign exception -- and a function that is
                    ## MOSTLY zero-sign would mean something else is
                    ## wrong, so require byte-equality to dominate.
                    ## `nan-bits` is counted separately and NOT bounded:
                    ## a NaN's sign bit is not defined by IEEE-754 (see
                    ## `_compare`).  A NaN that should not be there shows
                    ## up in the twin finiteness tests, not here.
                    assert t['value'] == 0, (fname, t)
                    assert t['equal'] >= t['zero-sign'], (fname, t)
                return
            ## a listed function (tanh here; on some CPUs exp, log, ...:
            ## `libm_check`): the ulp of numpy's own function, amplified
            ## where the model cancels, is the ONLY allowed deviation
            ## from the true numpy path (the twin test pins that it IS
            ## that function).  One shared band across all points and
            ## functions, absolute against the function's own scale.
            for fname, f in found:
                kern = f.__dict__['_hdl_c']
                for x in _points(n):
                    with np.errstate(all='ignore'):
                        ref = np.asarray(f(x, *args), float)
                    out = kern(e, x, defaultepar)
                    eq = (ref == out) | (np.isnan(ref) & np.isnan(out))
                    if bool(eq.all()):
                        continue
                    scale = np.nanmax(np.abs(np.where(np.isfinite(ref),
                                                      ref, 0.0)))
                    assert np.allclose(
                        np.where(eq, 0.0, ref), np.where(eq, 0.0, out),
                        rtol=1e-6, atol=1e-9 * max(1.0, scale)), \
                        (fname, x[:4])

    @pytest.mark.parametrize('name', sorted(
        n for n in CHAINED
        if any(cb.libm_calls(getattr(f, '_csrc', None) or '') & cb.libm_check()
               for f in [getattr(eh, n)._hdl_info['funcs'][k] for k in ('i', 'G')])))
    def test_the_listed_functions_are_the_whole_difference(self, name):
        """For every class calling a listed function (`libm_check`: tanh
        here), the C kernel agrees BITWISE with the numpy source run with
        the C library's functions: the ulp against the real numpy path is
        numpy's own function, nothing else.  (The class an instance runs:
        see `test_class_bitwise`.)"""
        e = _instance(getattr(eh, name), **KW.get(name, {}))
        cls = type(e)
        n = len(hdl.x_layout(cls))
        args = [float(v) for v in hdl._args_of(e, defaultepar)]
        with c_backend(cls):
            names = _ulp_names(_c_funcs(cls))
            if not _twin_exact(names):
                pytest.skip(f"numpy's power is not the C library's pow on this CPU, "
                            f"and `**` cannot be swapped in the twin ({cb.libm_status()})")
            for fname, f in _c_funcs(cls):
                twin = _libm_twin(f, names)
                kern = f.__dict__['_hdl_c']
                for x in _points(n):
                    with np.errstate(all='ignore'):
                        ref = np.asarray(twin(x, *args), float)
                    got = _compare(ref, kern(e, x, defaultepar))
                    assert got != 'value', (fname, x[:4], got)

    @pytest.mark.parametrize('name', EAGER)
    def test_eager_classes_stay_numpy_and_say_so(self, name):
        cls = getattr(eh, name)
        with c_backend(cls):
            assert cls._hdl_backend_status.startswith('numpy (eager path')
        ## and the request did not break evaluation
        e = _instance(cls, **KW.get(name, {}))
        n = len(hdl.x_layout(cls))
        with np.errstate(all='ignore'):
            e.i(np.zeros(n))


## ----------------------------------------------------------------------
## The C library against numpy, by CPU (speed round 12, stage 1).

def _planted_log(v):
    """numpy's log, one ulp up above 1.5: what a CPU whose numpy brings its
    own `log` looks like to the probe."""
    v = np.asarray(v, float)
    with np.errstate(all='ignore'):
        out = np.log(v)
        up = np.nextafter(out, np.inf)
    return np.where(np.isfinite(out) & (v > 1.5), up, out)[()]


class TestLibmCheck:
    """`_hdl_cbackend.libm_check`: which of the kernel prelude's functions
    numpy gives other bits for than the C library on this CPU -- and what a
    class calling one does (Andreas, 2026-10-06: keeps C, names it)."""

    def test_the_check_says_what_it_found(self):
        differ, detail = cb._libm_probe()
        assert set(detail) == {c for c, _n in cb.LIBM_PAIRS}
        assert all(m > 0 for _d, m in detail.values())
        assert differ == {c for c, (d, _m) in detail.items() if d}
        ## (kept for the process: measured once)
        assert cb.libm_check() == differ
        assert cb.libm_check() is cb.libm_check()
        assert cb.libm_status().startswith('checked: ')
        for c in differ:
            assert f'{c} differs' in cb.libm_status()

    def test_the_probe_s_c_side_is_the_c_library_s_own_call(self):
        """The probe's C side (libm.c: the function over an array, built with
        the kernels' flags) gives the bits a call of the C library's own
        function gives, one value at a time (`_libm_fn`, ctypes): over the
        probe set, and the binary functions over its grid."""
        ffi, cfn, codes = cb._libm_unit()
        dptr = ffi.typeof('double *')
        vals = cb._libm_probe_values()
        A, B = (m.ravel() for m in np.meshgrid(vals[::12], vals[::29]))
        for c, _n in cb.LIBM_PAIRS:
            a, b = (A, B) if c in cb._LIBM_BINARY else (vals, vals)
            a, b = np.ascontiguousarray(a), np.ascontiguousarray(b)
            out = np.empty_like(a)
            assert cfn(codes['LIBM_' + c.upper()], ffi.from_buffer(dptr, a),
                       ffi.from_buffer(dptr, b), a.size, ffi.from_buffer(dptr, out)) == 0
            f = _libm_fn(c)
            with np.errstate(all='ignore'):
                ref = np.array([f(x, y) if c in cb._LIBM_BINARY else f(x) for x, y in zip(a, b)])
            assert out.view(np.int64).tolist() == ref.view(np.int64).tolist(), c

    def test_a_class_s_libm_calls_are_kept_beside_its_entry(self, monkeypatch, tmp_path):
        """`_libm_calls_of`: the scan's answer, kept (`side_text`) under the
        sources' hash: the same sources read it back without scanning, other
        sources are scanned."""
        from pycircuit.circuit import _hdl_cache
        monkeypatch.setenv('PYCIRCUIT_HDL_CACHE_DIR', str(tmp_path / 'hdlcache'))
        monkeypatch.delenv('PYCIRCUIT_HDL_CACHE', raising=False)
        monkeypatch.setattr(_hdl_cache, 'ENABLED', True)
        cls = type('Keyed', (), {'_hdl_cache_key': 'k' * 64})
        srcs = ['double f(double x) { return exp(x) + sin(x); }', 'y = pow(a, b);']
        scans = []
        real = cb.libm_calls
        monkeypatch.setattr(cb, 'libm_calls', lambda src: scans.append(src) or real(src))
        want = frozenset({'exp', 'sin', 'pow'})
        assert cb._libm_calls_of(cls, srcs) == want and len(scans) == 2
        assert cb._libm_calls_of(cls, srcs) == want and len(scans) == 2
        assert cb._libm_calls_of(cls, srcs[:1]) == {'exp', 'sin'} and len(scans) == 3
        assert cb._libm_calls_of(cls, []) == frozenset()

    def test_a_planted_difference_is_listed(self):
        differ, detail = cb._libm_probe(numpy_funcs={'log': _planted_log})
        assert 'log' in differ and detail['log'][0] > 0
        assert differ - {'log'} == cb.libm_check() - {'log'}

    def test_a_limiter_names_a_helpers_function_only_where_it_calls_it(self):
        """Every limit kernel carries the limiter's whole prelude; only the
        helpers its own code calls count (`_lim_pnj` calls `log`)."""
        from pycircuit.circuit import _hdl_climit as cl
        body = 'int hdl_fn(const double *x, const double *p, double *out) { %s return 0; }'
        assert cb.libm_calls(cl._LIMIT_C + body % '') == frozenset()
        assert cb.libm_calls(cl._LIMIT_C + body % 'out[0] = _lim_pnj(x[0], x[1], p[0], p[1]);'
                             ) == {'log'}
        assert cb.libm_calls(cl._LIMIT_C + body % 'out[0] = exp(x[0]);') == {'exp'}
        ## a chain's own text: each call by its name; a name that only
        ## begins like one (`L_exp`, `expm1`) is not another's
        assert cb.libm_calls('const double L_a = exp(x[0]) + expm1(x[1]) + log1p(x[2]);'
                             ' const double L_b = atan2(L_a, x[0]) + L_exp;'
                             ) == {'exp', 'expm1', 'log1p', 'atan2'}

    @needs_cc
    def test_a_listed_function_is_named_on_the_class(self):
        """A planted `log`: a C class calling it keeps C and names it
        (`_hdl_backend_ulp`, `explain`'s backend line); a class on numpy names
        nothing.  Restored after."""
        saved = dict(cb._LIBM)
        classes = []
        try:
            cb._LIBM['differ'] = cb.libm_check() | {'log'}
            e = _instance(eh.MosLevel1Hdl)
            cls = type(e)
            classes.append(cls)
            with c_backend(cls):
                assert cls._hdl_backend_status == 'c'
                assert 'log' in cls._hdl_backend_ulp
                line = next(ln for ln in hdl.explain(cls, source=False, symbolic=False)
                            .splitlines() if ln.startswith('backend:'))
                assert line.startswith('backend: c (to an ulp of numpy in ') \
                    and 'log' in line, line
            with numpy_backend(cls):
                assert cls._hdl_backend_ulp == ()
        finally:
            cb._LIBM.clear()
            cb._LIBM.update(saved)
            ## (each class named again as the process's own check has it)
            for c in classes:
                hdl.set_backend(None, c)
        assert ('log' in cls._hdl_backend_ulp) == ('log' in cb.libm_check())

    def test_the_check_warns_once_for_a_function_beyond_tanh(self, monkeypatch):
        """The first check that finds a function beyond tanh gives the
        process ONE `PlatformWarning` naming it (a `SimulationWarning`: the
        policy's); the next call measures nothing and says nothing."""
        from pycircuit.circuit.simwarnings import PlatformWarning, SimulationWarning
        assert issubclass(PlatformWarning, SimulationWarning)
        saved = dict(cb._LIBM)
        detail = {c: (0, 10) for c, _n in cb.LIBM_PAIRS}
        detail['log'] = (3, 10)
        calls = []

        def probe():
            calls.append(1)
            cb._LIBM['status'] = 'checked: log differs in 3 of 10'
            return frozenset({'log'}), detail
        monkeypatch.setattr(cb, '_libm_probe', probe)
        try:
            cb._LIBM['differ'] = None
            with pytest.warns(PlatformWarning, match="numpy's log differ"):
                assert cb.libm_check() == {'log'}
            with warnings.catch_warnings():
                warnings.simplefilter('error')
                assert cb.libm_check() == {'log'}
            assert calls == [1]
        finally:
            cb._LIBM.clear()
            cb._LIBM.update(saved)


## ----------------------------------------------------------------------
## Both arms.

class _OverflowArms(Behavioural):
    """The discarded arm overflows: `exp(u)` is inf past u ~ 710, and
    the selection must still return the finite arm -- the property
    `differentiable-numerics` protects, kept in C because `_sel` is a
    CALL whose arguments are both evaluated first."""
    instparams = [Parameter(name='gg', desc='scale', unit='A', default=1e-3)]

    @staticmethod
    def analog(p, m):
        b = Branch(p, m)
        u = var(b.V, 'u')
        big = var(sympy.exp(u), 'big')
        kept = sympy.Piecewise((big, u < 20.0),
                               (sympy.exp(20.0) * (u - 19.0), True))
        return Contribution(b.I, gg * kept)                    # noqa: F821


@needs_cc
class TestBothArmsPreserved(object):

    def test_finite_where_the_discarded_arm_overflows(self):
        e = _instance(_OverflowArms)
        x = np.array([1000.0, 0.0])   # exp(1000) = inf in the dead arm
        with numpy_backend(_OverflowArms), np.errstate(all='ignore'):
            ref_i = e.i(x).copy()
            ref_G = e.G(x).copy()
        ## The VALUE survives the overflowing dead arm, and so does the
        ## Jacobian: the select's derivative is printed as a select of its
        ## arms' sums (`hdl._ChainPrinter.doprint`), so the dead arm's
        ## infinite derivative is no term of the taken one (the chain
        ## rule's `inf * 0` was NaN there).  Same bytes on both backends.
        assert np.isfinite(ref_i).all()
        assert np.isfinite(ref_G).all()
        with c_backend(_OverflowArms):
            assert _OverflowArms._hdl_backend_status == 'c'
            with np.errstate(all='ignore'):
                ci, cG = e.i(x), e.G(x)
        assert ref_i.tobytes() == ci.tobytes()
        assert np.isfinite(ci).all()
        assert ref_G.tobytes() == cG.tobytes()

    def test_both_finite_below_the_seam(self):
        e = _instance(_OverflowArms)
        for v in (15.0, 25.0, 700.0):
            x = np.array([v, 0.0])
            with numpy_backend(_OverflowArms), np.errstate(all='ignore'):
                ref_i, ref_G = e.i(x).copy(), e.G(x).copy()
            with c_backend(_OverflowArms):
                with np.errstate(all='ignore'):
                    ci, cG = e.i(x), e.G(x)
            assert _agree(ref_i, ci, type(e))
            assert _agree(ref_G, cG, type(e))
            assert np.isfinite(ci).all()


## ----------------------------------------------------------------------
## The pow sentinel.

def _pow_sentinel():
    """A double where glibc's `pow(x, -1.0)` differs from `1.0/x` -- the
    value that catches a compiler folding `pow` (measured: 44 in 50 000
    draws, so they miss with probability ~1e-38)."""
    rng = np.random.default_rng(7)
    for x in rng.uniform(0.5, 2.0, 50000):
        if math.pow(x, -1.0) != 1.0 / x:
            return float(x)
    return None


class _ReciprocalModel(Behavioural):
    instparams = [Parameter(name='gg', desc='scale', unit='A', default=1.0)]

    @staticmethod
    def analog(p, m):
        b = Branch(p, m)
        u = var(b.V, 'u')            # an intermediate, so ** stays **
        ## (a FLOAT exponent: `u ** -1` is printed `gg/u`, a division)
        return Contribution(b.I, gg * u ** -1.0)               # noqa: F821


@needs_cc
class TestPowSentinel(object):
    """numpy's scalar `x ** -1.0` is glibc `pow`; gcc folds `pow(x, -1.0)`
    to the (more accurate) `1.0/x` at -O1+ unless told not to.  The
    sentinel pins the `-fno-builtin-pow` contract, and its mutation arm
    proves the sentinel can fail.  (A square was the sentinel until
    2026-10-16: both printers now print it `x * x`, `_sq`.)"""

    def _x(self):
        s = _pow_sentinel()
        if s is None:                            # pragma: no cover
            pytest.skip('no pow/mul-differing double found in 50k draws')
        return np.array([s, 0.0])

    def test_emitted_pow_is_a_real_pow(self):
        x = self._x()
        e = _instance(_ReciprocalModel)
        assert 'pow(' in _ReciprocalModel._hdl_info['funcs']['i']._csrc
        with numpy_backend(_ReciprocalModel):
            ref = e.i(x).copy()
        with c_backend(_ReciprocalModel):
            got = e.i(x)
        assert ref.tobytes() == got.tobytes()
        ## and the point is a real sentinel: pow and the division DO differ here
        s = float(x[0])
        assert math.pow(s, -1.0) != 1.0 / s

    def test_without_the_flag_the_sentinel_fires(self, tmp_path,
                                                 monkeypatch):
        """Drop `-fno-builtin-pow` and the same source, same key
        machinery, produces DIFFERENT bytes at the sentinel -- the
        test's power, measured."""
        x = self._x()
        e = _instance(_ReciprocalModel)
        with numpy_backend(_ReciprocalModel):
            ref = e.i(x).copy()
        ## ⚠ THE CLASS IS RE-BOUND AFTER THE FLAGS ARE RESTORED (2026-10-03):
        ## `c_backend`'s un-pin runs while the flags are still patched, so it
        ## re-bound `_ReciprocalModel` to kernels compiled WITHOUT
        ## `-fno-builtin-pow`, and the module's later tests ran them (the
        ## leak detector's report).  The patches end in this test now, and
        ## the class is re-resolved under the real flags.
        try:
            with pytest.MonkeyPatch.context() as mp:
                mp.setenv('PYCIRCUIT_HDL_CACHE_DIR', str(tmp_path))
                mp.setattr(_cbuild, 'CFLAGS', tuple(
                    f for f in _cbuild.CFLAGS if f != '-fno-builtin-pow'))
                mp.setattr(_cbuild, '_loaded', {})
                with c_backend(_ReciprocalModel):
                    assert _ReciprocalModel._hdl_backend_status == 'c'
                    got = e.i(x)
        finally:
            hdl.set_backend(None, _ReciprocalModel)
        assert ref.tobytes() != got.tobytes()
        assert np.allclose(ref, got, rtol=1e-14)   # one ulp, not garbage


class _SquareModel(Behavioural):
    instparams = [Parameter(name='gg', desc='scale', unit='A', default=1.0)]

    @staticmethod
    def analog(p, m):
        b = Branch(p, m)
        u = var(b.V, 'u')
        return Contribution(b.I, gg * u ** 2)                  # noqa: F821


@needs_cc
def test_a_square_is_one_multiplication_in_both_paths():
    """A square prints `_sq(base)` -- `x * x`, correctly rounded -- in the
    numpy chain and the C alike (Andreas, 2026-10-16; `pow` until then):
    at a double where glibc's `pow(x, 2.0)` differs from `x * x`, both
    paths give `x * x`, byte for byte."""
    rng = np.random.default_rng(7)
    s = next(float(v) for v in rng.uniform(0.5, 2.0, 50000) if math.pow(v, 2.0) != v * v)
    x = np.array([s, 0.0])
    e = _instance(_SquareModel)
    src = _SquareModel._hdl_info['funcs']['i']._csrc
    assert '_sq(' in src and 'pow(' not in src
    with numpy_backend(_SquareModel):
        ref = e.i(x).copy()
    with c_backend(_SquareModel):
        got = e.i(x)
    assert ref.tobytes() == got.tobytes()
    assert ref[0] == s * s and ref[0] != math.pow(s, 2.0)


## ----------------------------------------------------------------------
## Selection, status, fallback.

_SMALL = """
import numpy as np
from pycircuit.circuit.hdl import Behavioural, Branch, Contribution, var
from pycircuit.circuit.circuit import Node
from pycircuit.utilities.param import Parameter
import sympy

class M(Behavioural):
    instparams = [Parameter(name='gg', desc='g', unit='S', default=2.0)]
    @staticmethod
    def analog(p, m):
        b = Branch(p, m)
        u = var(b.V, 'u')
        return Contribution(b.I, gg * sympy.tanh(u) + gg * u ** 2)

e = M(Node('a'), Node('b'))
e.update_iparv()
x = np.array([0.625, 0.0])
print('STATUS', M._hdl_backend_status)
print('BYTES', e.i(x).tobytes().hex(), e.G(x).tobytes().hex())
"""


def _run(code, env=None, check=True, script=None):
    """`code` in a fresh interpreter.  With `script` (a path), the code
    runs from a real file -- `inspect.getsource` works, so the class is
    compile-cacheable; `-c` classes never are."""
    full = dict(os.environ)
    full.update(env or {})
    if script is not None:
        with open(script, 'w') as fh:
            fh.write(code)
        cmd = [sys.executable, str(script)]
    else:
        cmd = [sys.executable, '-c', code]
    p = subprocess.run(cmd, capture_output=True, text=True, env=full)
    if check:
        assert p.returncode == 0, p.stderr
    return p


@needs_cc
class TestSelectionAndFallback(object):

    def test_env_var_selects_c(self, tmp_path):
        p = _run(_SMALL, env={'PYCIRCUIT_HDL_BACKEND': 'c',
                              'PYCIRCUIT_HDL_CACHE_DIR': str(tmp_path)})
        assert 'STATUS c' in p.stdout

    def test_env_var_typo_is_loud(self, tmp_path):
        p = _run(_SMALL, env={'PYCIRCUIT_HDL_BACKEND': 'C99',
                              'PYCIRCUIT_HDL_CACHE_DIR': str(tmp_path)},
                 check=False)
        assert p.returncode != 0
        assert 'unknown HDL backend' in p.stderr

    def test_no_compiler_falls_back_and_says_why(self, tmp_path):
        """PATH stripped: `backend='c'` yields the numpy result, the
        status names the missing compiler, a warning is issued and
        NOTHING raises."""
        ref = _run(_SMALL, env={'PYCIRCUIT_HDL_BACKEND': 'numpy',
                                'PYCIRCUIT_HDL_CACHE_DIR': str(tmp_path)})
        code = ('import warnings\n'
                'with warnings.catch_warnings(record=True) as w:\n'
                '    warnings.simplefilter("always")\n' +
                textwrap.indent(_SMALL, '    ') +
                '\nprint("WARNED", any("no C compiler" in str(x.message)'
                ' for x in w))\n')
        p = _run(code, env={'PYCIRCUIT_HDL_BACKEND': 'c',
                            'PYCIRCUIT_HDL_CACHE_DIR': str(tmp_path),
                            'PATH': '/nonexistent'})
        assert 'STATUS numpy (compile failed: no C compiler' in p.stdout
        assert 'WARNED True' in p.stdout
        assert [ln for ln in p.stdout.splitlines() if
                ln.startswith('BYTES')] == \
            [ln for ln in ref.stdout.splitlines() if ln.startswith('BYTES')]

    def test_per_class_attribute_and_explain(self, tmp_path, monkeypatch):
        monkeypatch.setenv('PYCIRCUIT_HDL_CACHE_DIR', str(tmp_path))

        class M(Behavioural):
            hdl_backend = 'c'
            instparams = [Parameter(name='gg', desc='g', unit='S',
                                    default=1.0)]

            @staticmethod
            def analog(p, m):
                b = Branch(p, m)
                u = var(b.V, 'u')
                return Contribution(b.I, gg * u ** 3)          # noqa: F821

        assert M._hdl_backend_status == 'c'
        assert 'backend: c' in hdl.explain(M, source=False, symbolic=False)
        hdl.set_backend('numpy', M)
        assert M._hdl_backend_status == 'numpy'
        assert 'backend: numpy' in hdl.explain(M, source=False,
                                               symbolic=False)

    def test_set_backend_default_applies_to_new_classes(self, tmp_path,
                                                        monkeypatch):
        monkeypatch.setenv('PYCIRCUIT_HDL_CACHE_DIR', str(tmp_path))
        hdl.set_backend('c')
        try:
            class M(Behavioural):
                instparams = [Parameter(name='gg', desc='g', unit='S',
                                        default=1.0)]

                @staticmethod
                def analog(p, m):
                    b = Branch(p, m)
                    u = var(b.V, 'u')
                    return Contribution(b.I, gg * u * u)       # noqa: F821

            assert M._hdl_backend_status == 'c'
        finally:
            hdl.set_backend(None)

    def test_collapse_variant_follows_the_pin(self):
        """A collapsing model RUNS as a compiled variant subclass;
        pinning the base must reach it, or `set_backend('c', cls)`
        silently leaves every existing instance on numpy (found by the
        benchmark: MosLevel3 at exactly 1x)."""
        cls = eh.MosLevel3Hdl
        e = _instance(cls)
        var_cls = type(e)
        assert var_cls is not cls, 'expected a collapse variant'
        n = len(hdl.x_layout(var_cls))
        x = np.linspace(-0.3, 0.3, n)
        with numpy_backend(cls), np.errstate(all='ignore'):
            assert var_cls._hdl_backend_status == 'numpy'
            ref = e.G(x).copy()
        with c_backend(cls):
            assert var_cls._hdl_backend_status == 'c', \
                var_cls._hdl_backend_status
            with np.errstate(all='ignore'):
                got = e.G(x)
        assert _agree(ref, got, var_cls)
        ## unpinned: the variant -- which has an instance -- runs whatever
        ## the environment's default gives one ('auto': C)
        want = {'numpy': 'numpy', 'c': 'c', 'auto': 'c'}[
            hdl._backend_requested(var_cls)]
        assert var_cls._hdl_backend_status == want

    def test_results_identical_through_the_element_methods(self):
        """The same instance, backend toggled around it: `i/G/q/C`
        bytes unchanged, and the packed-parameter cache follows a
        parameter update."""
        cls = eh.GummelPoonNpnHdl
        e = _instance(cls, **KW['GummelPoonNpnHdl'])
        n = len(hdl.x_layout(cls))
        x = np.linspace(-0.4, 0.4, n)
        with numpy_backend(cls), np.errstate(all='ignore'):
            ref = [getattr(e, m)(x).copy() for m in ('i', 'G', 'q', 'C')]
        with c_backend(cls):
            with np.errstate(all='ignore'):
                got = [getattr(e, m)(x) for m in ('i', 'G', 'q', 'C')]
            assert all(_agree(a, b, type(e)) for a, b in zip(ref, got, strict=True))
            ## a parameter change must invalidate the packed vector
            e.ipar.rc = 4.0
            e.update_iparv()
            with np.errstate(all='ignore'):
                after_c = e.i(x).copy()
        with numpy_backend(cls), np.errstate(all='ignore'):
            after_np = e.i(x)
        assert _agree(after_np, after_c, type(e))
        assert after_c.tobytes() != ref[0].tobytes()


## ----------------------------------------------------------------------
## The .so store.

@needs_cc
class TestSoStore(object):

    def _model_source(self, tag):
        return _SMALL.replace("default=2.0", "default=2.%d" % tag)

    def test_round_trip_second_interpreter_needs_no_compiler(self,
                                                             tmp_path):
        """Interpreter one compiles; interpreter two, with the PATH
        stripped, must still run backend 'c' from the stored `.so`
        (dlopen only) and return the same bytes."""
        env = {'PYCIRCUIT_HDL_BACKEND': 'c',
               'PYCIRCUIT_HDL_CACHE_DIR': str(tmp_path)}
        p1 = _run(_SMALL, env=env)
        assert 'STATUS c' in p1.stdout
        sos = [f for f in os.listdir(tmp_path) if f.endswith('.so')]
        assert sos, 'no shared object was stored'
        p2 = _run(_SMALL, env=dict(env, PATH='/nonexistent'))
        assert 'STATUS c' in p2.stdout
        b1 = [ln for ln in p1.stdout.splitlines() if ln.startswith('BYTES')]
        b2 = [ln for ln in p2.stdout.splitlines() if ln.startswith('BYTES')]
        assert b1 == b2 and b1

    def test_corrupt_so_is_rebuilt(self, tmp_path):
        env = {'PYCIRCUIT_HDL_BACKEND': 'c',
               'PYCIRCUIT_HDL_CACHE_DIR': str(tmp_path)}
        p1 = _run(_SMALL, env=env)
        for f in os.listdir(tmp_path):
            if f.endswith('.so'):
                with open(os.path.join(tmp_path, f), 'wb') as fh:
                    fh.write(b'not an ELF object')
        p2 = _run(_SMALL, env=env)
        assert 'STATUS c' in p2.stdout
        assert [ln for ln in p1.stdout.splitlines()
                if ln.startswith('BYTES')] == \
               [ln for ln in p2.stdout.splitlines()
                if ln.startswith('BYTES')]

    def test_every_key_ingredient_changes_the_key(self, monkeypatch):
        """Source, kernel prelude (and whether there is one), flags,
        compiler identity: each must move the key, or a stale binary
        would be served."""
        csrc = 'void hdl_fn(const double *x, const double *p, '\
               'double *out) { out[0] = x[0]; }\n'
        k0 = cb.source_key(csrc)
        assert cb.source_key(csrc.replace('x[0]', 'p[0]')) != k0
        monkeypatch.setattr(_cbuild, 'CFLAGS', _cbuild.CFLAGS + ('-DX',))
        k_flags = cb.source_key(csrc)
        monkeypatch.undo()
        assert k_flags != k0
        monkeypatch.setattr(hdl, '_KERNEL_C',
                            hdl._KERNEL_C + '/* mutated */\n')
        k_kernel = cb.source_key(csrc)
        monkeypatch.undo()
        assert k_kernel != k0
        assert cb.source_key(csrc, prelude=False) not in (k0, k_kernel)
        ## the compiler's identity lives in the FILENAME, so that a
        ## warm store can be served with no compiler at all
        p0 = os.path.basename(cb.so_path(k0))
        monkeypatch.setattr(_cbuild, '_compiler', ('/usr/bin/cc', 'other 1.0'))
        p_cc = os.path.basename(cb.so_path(cb.source_key(csrc)))
        monkeypatch.undo()
        assert p_cc != p0
        assert cb.source_key(csrc) == k0

    def test_broken_kernel_helper_is_caught_by_the_sweep(self, tmp_path,
                                                         monkeypatch):
        """Mutation check: `_npmax` with numpy's NaN rule REMOVED must
        make the bit-identity sweep fail -- a sweep that would still
        pass would be no evidence."""
        monkeypatch.setenv('PYCIRCUIT_HDL_CACHE_DIR', str(tmp_path))

        class M(Behavioural):
            instparams = [Parameter(name='gg', desc='g', unit='S',
                                    default=1.0)]

            @staticmethod
            def analog(p, m):
                b = Branch(p, m)
                u = var(b.V, 'u')
                return Contribution(b.I, gg * maxc(u, 0.5))    # noqa: F821

        e = _instance(M)
        line = next(ln for ln in hdl._KERNEL_C.splitlines()
                    if ln.startswith('static inline double _npmax('))
        broken = hdl._KERNEL_C.replace(line, line.replace(' || a != a', ''))
        assert broken != hdl._KERNEL_C
        monkeypatch.setattr(hdl, '_KERNEL_C', broken)
        with c_backend(M):
            assert M._hdl_backend_status == 'c'
            tallies = _sweep(e, M, [np.array([np.nan, 0.0])])
        assert any(t['value'] for t in tallies.values()), tallies

    def test_compile_error_reports_and_runs_numpy(self, tmp_path,
                                                  monkeypatch):
        monkeypatch.setenv('PYCIRCUIT_HDL_CACHE_DIR', str(tmp_path))

        class M(Behavioural):
            instparams = [Parameter(name='gg', desc='g', unit='S',
                                    default=1.0)]

            @staticmethod
            def analog(p, m):
                b = Branch(p, m)
                u = var(b.V, 'u')
                return Contribution(b.I, gg * u)               # noqa: F821

        e = _instance(M)
        with numpy_backend(M):
            ref = e.i(np.array([0.5, 0.0])).copy()
        monkeypatch.setattr(hdl, '_KERNEL_C',
                            hdl._KERNEL_C + 'this is not C\n')
        ## (a `CostWarning` since 2026-10-01; the default `UserWarning`
        ## before)
        from pycircuit.circuit.simwarnings import CostWarning
        with pytest.warns(CostWarning, match='build failed'):
            hdl.set_backend('c', M)
        try:
            assert M._hdl_backend_status.startswith(
                'numpy (compile failed:')
            got = e.i(np.array([0.5, 0.0]))
            assert got.tobytes() == ref.tobytes()
        finally:
            ## (numpy, not the default: 'auto' would build again against
            ## the broken prelude, still patched in)
            hdl.set_backend('numpy', M)


## ----------------------------------------------------------------------
## The compile cache carries the C text.

@needs_cc
class TestCompileCacheCarriesC(object):

    def test_freeze_thaw_preserves_the_c_rendering(self):
        info = eh.GummelPoonNpnHdl._hdl_info
        thawed = hc.thaw(hc.freeze(info))
        for k in ('i', 'G'):
            a, b = info['funcs'][k], thawed['funcs'][k]
            assert getattr(a, '_csrc', None) is not None
            assert a._csrc == b._csrc
            assert tuple(a._cshape) == tuple(b._cshape)
            assert tuple(a._clayout) == tuple(b._clayout)

    def test_cache_hit_still_serves_backend_c(self, tmp_path):
        """Second interpreter: pickle hit AND `.so` hit -- no sympy, no
        compiler run -- same bytes."""
        env = {'PYCIRCUIT_HDL_BACKEND': 'c',
               'PYCIRCUIT_HDL_CACHE': '1',
               'PYCIRCUIT_HDL_CACHE_DIR': str(tmp_path)}
        code = _SMALL + "\nfrom pycircuit.circuit import _hdl_cache\n" \
                        "print('CACHE', M._hdl_cache_status)\n"
        script = str(tmp_path / 'small_model_script.py')
        p1 = _run(code, env=env, script=script)
        assert 'CACHE miss' in p1.stdout, p1.stdout
        p2 = _run(code, env=dict(env, PATH='/nonexistent'), script=script)
        assert 'CACHE hit' in p2.stdout
        assert 'STATUS c' in p2.stdout
        assert [ln for ln in p1.stdout.splitlines()
                if ln.startswith('BYTES')] == \
               [ln for ln in p2.stdout.splitlines()
                if ln.startswith('BYTES')]


## ----------------------------------------------------------------------
## Solver parity.

@needs_cc
class TestSolverParity(object):
    """The Newton path sees only the returned arrays, and those are
    byte-identical -- so DC and transient answers must match the numpy
    backend to solver precision."""

    def _bjt_circuit(self):
        from pycircuit.circuit.elements import SubCircuit, VS, R
        from pycircuit.circuit import gnd
        pycircuit.circuit.circuit.default_toolkit = \
            __import__('pycircuit.circuit.toolkit',
                       fromlist=['numeric']).numeric
        c = SubCircuit()
        vc, vb, out = c.add_node('vc'), c.add_node('vb'), c.add_node('out')
        c['VC'] = VS(vc, gnd, v=5.0)
        c['VB'] = VS(vb, gnd, v=0.7)
        c['RB'] = R(vb, 'b', r=1e4)
        c['RC'] = R(vc, out, r=2e3)
        c['Q1'] = eh.GummelPoonNpnHdl(out, 'b', gnd,
                                      **KW['GummelPoonNpnHdl'])
        c.update_iparv()
        return c, out

    def test_bjt_dc(self):
        from pycircuit.circuit.dcanalysis import DC
        from pycircuit.circuit.toolkit import numeric
        from pycircuit.circuit import gnd
        c, out = self._bjt_circuit()
        with numpy_backend(eh.GummelPoonNpnHdl):
            ref = float(DC(c, toolkit=numeric).solve().v(out, gnd))
        with c_backend(eh.GummelPoonNpnHdl):
            got = float(DC(c, toolkit=numeric).solve().v(out, gnd))
        assert abs(got - ref) <= 1e-12 * max(1.0, abs(ref))

    def test_bjt_transient(self):
        from pycircuit.circuit.transient import Transient
        from pycircuit.circuit.elements import SubCircuit, VSin, R, C as Cap
        from pycircuit.circuit.toolkit import numeric
        from pycircuit.circuit import gnd
        pycircuit.circuit.circuit.default_toolkit = numeric

        def build():
            c = SubCircuit()
            vc, vb, out = (c.add_node('vc'), c.add_node('vb'),
                           c.add_node('out'))
            c['VC'] = __import__('pycircuit.circuit.elements',
                                 fromlist=['VS']).VS(vc, gnd, v=5.0)
            c['VB'] = VSin(vb, gnd, vo=0.65, va=0.05, freq=1e6)
            c['RB'] = R(vb, 'b', r=1e4)
            c['RC'] = R(vc, out, r=2e3)
            c['CL'] = Cap(out, gnd, c=1e-11)
            c['Q1'] = eh.GummelPoonNpnHdl(out, 'b', gnd,
                                          **KW['GummelPoonNpnHdl'])
            c.update_iparv()
            return c

        def wave():
            ## ONE Newton on both backends: the 'auto' `chord_jacobian`
            ## decides by the Jacobian's cost, and the C-bound model counts a
            ## hundredth of the numpy one (`C_KERNEL_SHARE`: 57 KB against
            ## 0.6 KB), so left to it the two runs take different Newtons
            ## and agree to the Newton tolerance (9.4e-10), not to rounding
            res = Transient(build(), toolkit=numeric,
                            chord_jacobian=False).solve(
                tend=2e-6, timestep=2e-8, fixed_timestep=True)
            return np.asarray(res.v('out', gnd), float)

        with numpy_backend(eh.GummelPoonNpnHdl):
            ref = wave()
        with c_backend(eh.GummelPoonNpnHdl):
            got = wave()
        assert got.shape == ref.shape
        assert np.allclose(got, ref, rtol=1e-12, atol=1e-12)

    @needs_pdk
    def test_psp_dc_and_transient(self):
        from pycircuit.circuit.dcanalysis import DC
        from pycircuit.circuit.transient import Transient
        from pycircuit.circuit.elements import SubCircuit, VS, VSin, R
        from pycircuit.circuit.toolkit import numeric
        from pycircuit.circuit import gnd, psp_scaling
        from pycircuit.utilities import spicecard
        from pycircuit.circuit.compact import PspMosLongChannel
        pycircuit.circuit.circuit.default_toolkit = numeric
        deck = spicecard.read(os.path.join(PDK, 'cornerMOSlv.lib'),
                              section='mos_tt')
        w, l = 10e-6, 1e-6
        kw = psp_scaling.to_long_channel(
            deck.model_params('sg13g2_lv_nmos_psp', w=w, l=l, ng=1, m=1,
                              pre_layout=1), w=w, l=l, T=273.15 + 27)

        def build(ac):
            c = SubCircuit()
            vdd, g, d = c.add_node('vdd'), c.add_node('g'), c.add_node('d')
            c['VDD'] = VS(vdd, gnd, v=1.2)
            c['VG'] = VSin(g, gnd, vo=0.8, va=0.1, freq=1e6) if ac \
                else VS(g, gnd, v=0.8)
            c['RL'] = R(vdd, d, r=10e3)
            c['M1'] = PspMosLongChannel(d, g, gnd, gnd, **kw)
            c.update_iparv()
            return c

        def dc():
            return float(DC(build(False), toolkit=numeric)
                         .solve().v('d', gnd))

        def tran():
            res = Transient(build(True), toolkit=numeric).solve(
                tend=1e-6, timestep=2e-8, fixed_timestep=True)
            return np.asarray(res.v('d', gnd), float)

        with numpy_backend(PspMosLongChannel):
            ref_dc, ref_tr = dc(), tran()
        with c_backend(PspMosLongChannel):
            assert PspMosLongChannel._hdl_backend_status == 'c'
            got_dc, got_tr = dc(), tran()
        assert abs(got_dc - ref_dc) <= 1e-12 * max(1.0, abs(ref_dc))
        assert np.allclose(got_tr, ref_tr, rtol=1e-12, atol=1e-12)


## ----------------------------------------------------------------------
## PSP bit identity (the spike's sweep, as a test).

@needs_cc
@needs_pdk
@pytest.mark.slow
class TestPspBitIdentity(object):
    """>= 1000 points of the spike's sweep (extreme grid + reference
    biases): `i`, `G`, `q` byte-identical; `C` value-identical with
    only zero-sign byte differences (the integer-lattice exception --
    PSP's charge Jacobian has integer-valued zero cells)."""

    @pytest.fixture(scope='class')
    def psp(self):
        from pycircuit.circuit import psp_scaling
        from pycircuit.utilities import spicecard
        from pycircuit.circuit.toolkit import numeric
        pycircuit.circuit.circuit.default_toolkit = numeric
        deck = spicecard.read(os.path.join(PDK, 'cornerMOSlv.lib'),
                              section='mos_tt')
        w, l = 10e-6, 1e-6
        kw = psp_scaling.to_long_channel(
            deck.model_params('sg13g2_lv_nmos_psp', w=w, l=l, ng=1, m=1,
                              pre_layout=1), w=w, l=l, T=273.15 + 27)
        from pycircuit.circuit.compact import PspMosLongChannel
        e = PspMosLongChannel(cm.Node('d'), cm.Node('g'), cm.Node('s'),
                              cm.Node('b'), **kw)
        e.update_iparv()
        return e

    def _points(self, e):
        ext = (-1e30, -100.0, -1.0, 0.0, 0.7, 1.2, 100.0, 1e30)
        combos = list(itertools.product(ext, repeat=4))
        rng = np.random.default_rng(0)
        keep = rng.choice(len(combos), 700, replace=False)
        raw = [combos[k] for k in sorted(keep)]
        ## reference-sweep biases, without importing the benchmark
        for vg in np.linspace(0.0, 1.2, 61):
            raw.append((0.05, vg, 0.0, 0.0))
            raw.append((1.2, vg, 0.0, 0.0))
            raw.append((0.05, vg, 0.0, -0.6))
        for vd in np.linspace(0.0, 1.2, 61):
            raw.append((vd, 0.6, 0.0, 0.0))
            raw.append((vd, 1.2, 0.0, 0.0))
        with np.errstate(all='ignore'):
            return [np.ascontiguousarray(e.bias(*c), float) for c in raw]

    def test_the_spikes_sweep(self, psp):
        e = psp
        cls = type(e)
        pts = self._points(e)
        assert len(pts) >= 1000
        with c_backend(cls):
            assert cls._hdl_backend_status == 'c'
            ulp = _ulp_names(_c_funcs(cls))
            if not _twin_exact(ulp):
                pytest.skip("numpy's power is not the C library's pow on this CPU, and "
                            '`**` cannot be swapped in the twin')
            tallies = _sweep(e, cls, pts, ulp)
        assert set(tallies) == {'i', 'G', 'q', 'C'}
        for k in ('i', 'G', 'q'):
            t = tallies[k]
            ## Strict: no value may differ and no ZERO may change sign.
            ##
            ## `nan-bits` is deliberately not required to be zero, and
            ## that is a 2026-08-27 correction rather than a relaxation.
            ## It was folded into `zero-sign` before, and on that reading
            ## a change was refused for "16 signed zeros in G" that were
            ## really 240 NaN SIGN BITS at 16 bias points -- every one of
            ## them a point where `G` is already NaN in both paths
            ## (biases like +-1e30, 20 of 36 cells NaN).  IEEE-754 does
            ## not define that bit, arithmetic does not preserve it, and
            ## no consumer can see it.  Requiring it made the suite
            ## sensitive to something that is not a computation.
            ##
            ## What still fails here: any differing VALUE, and any zero
            ## whose sign flips -- `1/-0.0` is `-inf`, so that one is
            ## observable and stays banned.
            assert t['value'] == 0 and t['zero-sign'] == 0, (k, t)
        assert tallies['C']['value'] == 0, tallies['C']
        ## The NaN-bit count is asserted as a RECORDED number rather than
        ## left free, so a change that starts producing NaNs somewhere
        ## new is still caught here.  Measured 2026-08-27: 16 points on
        ## `G`, none on `i` or `q`.
        assert tallies['G']['nan-bits'] <= 32, tallies['G']
        assert tallies['i']['nan-bits'] == 0, tallies['i']
        assert tallies['q']['nan-bits'] == 0, tallies['q']


## ----------------------------------------------------------------------
## The kept libm calls, declared const (F1b, 2026-10-02).

_KEPT = tuple(f[len('-fno-builtin-'):] for f in cb.CFLAGS
              if f.startswith('-fno-builtin-'))


def _const_declared(prelude):
    return re.findall(r'double (\w+)\([^)]*\) __attribute__\(\(const\)\);',
                      prelude)


def test_every_kept_libm_call_is_declared_const():
    """The prelude declares `const` exactly the functions `CFLAGS` keeps
    real libm calls: one the flags do not keep, gcc may already fold its
    own way; one they keep and the prelude misses is computed again at
    every repeat."""
    declared = _const_declared(hdl._KERNEL_C)
    assert len(declared) == len(set(declared))
    assert _KEPT and set(declared) == set(_KEPT)


class _RepeatedPow(Behavioural):
    instparams = [Parameter(name='gg', desc='scale', unit='A', default=1.0)]

    @staticmethod
    def analog(p, m):
        b = Branch(p, m)
        u = var(b.V, 'u')
        w = var(u ** 2.5, 'w')
        return Contribution(b.I, gg * w * w + w)                # noqa: F821


@needs_cc
@pytest.mark.skipif(not shutil.which('objdump'),
                    reason='no objdump')
def test_the_repeated_calls_are_made_once_and_keep_the_bytes(tmp_path,
                                                             monkeypatch):
    """`G` prints the local partial `pow(u, 1.5)` once per unknown: the
    class's kernel makes each call text once (`_calls_once`), so its object
    calls `pow` as often with the declarations as without them; without the
    pass the declarations merged what they could, and without either gcc
    calls it at every repeat -- each measured on the object -- and every
    kernel returns the numpy path's bytes."""
    monkeypatch.setenv('PYCIRCUIT_HDL_CACHE_DIR', str(tmp_path))
    monkeypatch.setattr(_cbuild, '_loaded', {})
    e = _instance(_RepeatedPow)
    fn = _RepeatedPow._hdl_info['funcs']['G']
    assert fn._csrc.count('pow(') >= 3
    xs = [np.array([v, 0.0]) for v in (0.3, 1.7, 2.0, 1e3)]
    with numpy_backend(_RepeatedPow):
        ref = [e.G(x).copy() for x in xs]

    def pow_calls():
        with c_backend(_RepeatedPow):
            assert _RepeatedPow._hdl_backend_status == 'c'
            assert all(e.G(x).tobytes() == r.tobytes()
                       for x, r in zip(xs, ref))
            so = cb.so_path(fn.__dict__['_hdl_c'].key)
        out = subprocess.run(['objdump', '-d', so], capture_output=True,
                             text=True, check=True).stdout
        return sum('<pow@plt>' in ln and 'call' in ln
                   for ln in out.splitlines())

    once = pow_calls()
    plain = hdl._KERNEL_C
    for name in _KEPT:
        plain = '\n'.join(ln for ln in plain.splitlines()
                          if not ln.startswith(f'double {name}('))
    assert not _const_declared(plain)
    with monkeypatch.context() as mp:
        mp.setattr(cb, '_calls_once', lambda *a: 0)
        mp.setattr(_cbuild, '_loaded', {})
        merged = pow_calls()
        mp.setattr(hdl, '_KERNEL_C', plain)
        mp.setattr(_cbuild, '_loaded', {})
        neither = pow_calls()
    monkeypatch.setattr(hdl, '_KERNEL_C', plain)
    monkeypatch.setattr(_cbuild, '_loaded', {})
    assert pow_calls() == once <= merged < neither


## ----------------------------------------------------------------------
## The C backend's defects and gaps, closed before it became the default
## (2026-10-02).

class _TieModel(Behavioural):
    instparams = [Parameter(name='gg', desc='scale', unit='A', default=1.0)]

    @staticmethod
    def analog(p, m):
        b = Branch(p, m)
        u = var(b.V, 'u')
        return Contribution(b.I, gg / maxc(u, -u) + gg / minc(u, -u))  # noqa: F821


def test_the_prelude_carries_numpys_signed_zero_tie_rule():
    """`_npmax`/`_npmin` return the operand numpy returns on a tie of
    signed zeros -- measured, because it follows the hardware (numpy 2.5 on
    x86: the second)."""
    rule = hdl._numpy_tie_rule()
    assert rule == hdl._TIE_RULE
    assert hdl._NPMAXMIN_C[rule] in hdl._KERNEL_C
    if rule is not None:
        a, b = np.float64(-0.0), 0.0
        r = np.maximum(a, b)
        assert np.signbit(r) == np.signbit(a if rule == 'first' else b)


@needs_cc
def test_a_signed_zero_tie_has_numpys_sign_on_c(tmp_path, monkeypatch):
    """`gg / maxc(u, -u) + gg / minc(u, -u)` at u = +-0: the tie's zero
    decides the infinity's sign.  The prelude returned the FIRST operand
    where numpy returns the second -- +inf against -inf (DEFECT, fixed
    2026-10-02; no byte sweep had met such a tie)."""
    monkeypatch.setenv('PYCIRCUIT_HDL_CACHE_DIR', str(tmp_path))
    e = _instance(_TieModel)
    xs = [np.array(v) for v in ([0.0, 0.0], [-0.0, 0.0], [0.0, -0.0])]
    with numpy_backend(_TieModel), np.errstate(all='ignore'):
        ref = [e.i(x).copy() for x in xs]
    assert all(np.all(np.isinf(r)) for r in ref)
    with c_backend(_TieModel):
        assert _TieModel._hdl_backend_status == 'c'
        got = [e.i(x) for x in xs]
    assert [g.tobytes() for g in got] == [r.tobytes() for r in ref]


@needs_cc
def test_a_c_bound_class_under_the_jax_backend_runs_its_jax_twin():
    """Under a JAX toolkit `x` is a tracer no C kernel can read: the jax
    twin answers, whatever the class's backend.  The C kernel was consulted
    first and failed on the tracer (DEFECT, fixed 2026-10-02)."""
    jax = pytest.importorskip('jax')
    import jax.numpy as jnp

    from pycircuit.circuit.toolkit import jaxtoolkit
    nodes = [Node(f'n{k}') for k in range(len(eh.EkvNmosHdl.terminals))]
    ref_el = eh.EkvNmosHdl(*nodes)
    ref_el.update_iparv()
    x = 0.1 + 0.2 * np.arange(len(ref_el.nodes), dtype=float)
    with numpy_backend(eh.EkvNmosHdl):
        ref = ref_el.i(x)
    with c_backend(eh.EkvNmosHdl):
        el = eh.EkvNmosHdl(*nodes, toolkit=jaxtoolkit)
        el.update_iparv()
        assert type(el)._hdl_backend_status == 'c'
        got = jax.jit(lambda v: el.i(v))(jnp.asarray(x))
    assert np.allclose(np.asarray(got), ref, rtol=1e-10, atol=0.0)


@needs_cc
def test_a_temperature_array_runs_the_numpy_function(tmp_path):
    """A kernel takes one temperature; an array of them (a temperature
    sweep's epar) is served by the numpy function, which broadcasts --
    the kernel raised on it (until 2026-10-02)."""
    from types import SimpleNamespace as Epar
    e = _instance(eh.DiodeSpiceHdl)
    assert eh.DiodeSpiceHdl._hdl_info['funcs']['i']._clayout[1] is not None
    x = np.array([0.6, 0.0])
    ep = Epar(T=np.array([280.0, 300.0, 320.0]))
    with numpy_backend(eh.DiodeSpiceHdl):
        ref = e.i(x, ep).copy()
        ref_one = e.i(x, Epar(T=300.0)).copy()
    with c_backend(eh.DiodeSpiceHdl):
        assert type(e)._hdl_backend_status == 'c'
        got = e.i(x, ep)
        one = e.i(x, Epar(T=300.0))
    assert got.tobytes() == ref.tobytes()
    assert _agree(ref_one, one, type(e))


@needs_cc
def test_the_kernel_takes_a_read_only_state_and_any_one_number_as_t():
    """The buffer-protocol call (2026-10-02): a read-only `x` is read, not
    written; a temperature that is a numpy scalar or a 0-d array is one
    number and taken; an int is taken; the bytes are the numpy function's
    in every case."""
    from types import SimpleNamespace as Epar
    e = _instance(eh.DiodeSpiceHdl)
    f = type(e)._hdl_info['funcs']['i']
    x = np.array([0.6, 0.0])
    x.setflags(write=False)
    temps = (300.0, 310, np.float64(320.0), np.array(330.0))
    with numpy_backend(eh.DiodeSpiceHdl):
        ref = [e.i(x, Epar(T=T)).copy() for T in temps]
    with c_backend(eh.DiodeSpiceHdl):
        assert type(e)._hdl_backend_status == 'c'
        assert f.__dict__['_hdl_c'] is not None
        for T, r in zip(temps, ref, strict=True):
            got = e.i(x, Epar(T=T))
            assert _agree(r, got, type(e)), T
            assert got is not r and got.flags.writeable
    assert not x.flags.writeable


@needs_cc
def test_without_cffi_a_request_for_c_runs_numpy_and_says_why(tmp_path,
                                                              monkeypatch):
    """The kernels load through cffi; without it a request for C ran into
    an ImportError out of class creation."""
    ## ⚠ THE UN-PIN RUNS AFTER cffi IS VISIBLE AGAIN (2026-10-03): it used to
    ## run in this test's `finally`, while `monkeypatch` still hid cffi (it
    ## is undone at fixture teardown, later), so `_ReciprocalModel` re-resolved
    ## to numpy and stayed there for the module's later tests -- the leak
    ## detector's report; the same teardown-order shape as the one-worker
    ## anomaly (test_hdl_cse's reference swap).
    from pycircuit.circuit.simwarnings import CostWarning
    try:
        with pytest.MonkeyPatch.context() as mp:
            mp.setenv('PYCIRCUIT_HDL_CACHE_DIR', str(tmp_path))
            real = cb.importlib.util.find_spec
            mp.setattr(cb.importlib.util, 'find_spec',
                       lambda n, *a: None if n == 'cffi' else real(n, *a))
            e = _instance(_ReciprocalModel)
            with pytest.warns(CostWarning, match='cffi is not installed'):
                hdl.set_backend('c', _ReciprocalModel)
            assert _ReciprocalModel._hdl_backend_status == \
                'numpy (cffi not installed)'
            assert not _ReciprocalModel._hdl_info.get('_c_bound')
            e.i(np.array([0.5, 0.0]))
    finally:
        hdl.set_backend(None, _ReciprocalModel)


@needs_cc
def test_a_c_bound_class_is_flagged_and_never_fused():
    """`info['_c_bound']` follows attach / detach, and an evaluation
    session hands a C-bound class's calls to its separate kernels."""
    from pycircuit.circuit import _evalhint, _hdl_cse
    e = _instance(eh.MosLevel1Hdl)
    info = type(e)._hdl_info
    x = 0.1 + 0.2 * np.arange(len(e.nodes), dtype=float)
    with c_backend(eh.MosLevel1Hdl):
        assert info['_c_bound'] is True
        with _evalhint.evaluating('i', 'G'):
            assert _hdl_cse.take(e, 'i', x, defaultepar, info,
                                 hdl._args_of) is None
    with numpy_backend(eh.MosLevel1Hdl):
        assert not info.get('_c_bound')


def test_an_exponent_that_is_a_where_value_has_no_c_rendering():
    """numpy raises to a 0-d ARRAY exponent through its fast power path
    (2, 1/2, -1 squared / rooted / reciprocated, not `pow`), so no one C
    form agrees: the printer refuses it, and the class runs numpy."""

    class PowWhere(Behavioural):
        instparams = [Parameter(name='gg', desc='g', unit='S', default=1.0)]

        @staticmethod
        def analog(p, m):
            b = Branch(p, m)
            u = var(b.V, 'u')
            k = var(sympy.Piecewise((2, u > 0), (0.5, True)), 'k')
            return Contribution(b.I, gg * (u * u + 1) ** k)     # noqa: F821

    fn = PowWhere._hdl_info['funcs']['i']
    assert getattr(fn, '_csrc', None) is None
    assert 'exponent that is a numpy.where value' in fn._creason


@needs_cc
def test_a_key_being_built_elsewhere_is_left_to_its_builder(tmp_path,
                                                           monkeypatch):
    """The build lock: while another holder has a key, the parallel
    pre-build leaves it alone (no duplicate `cc`), and `load_kernel` builds
    it once the lock is free."""
    monkeypatch.setenv('PYCIRCUIT_HDL_CACHE_DIR', str(tmp_path))
    monkeypatch.setattr(_cbuild, '_loaded', {})
    src = cb.fuse_source(_ReciprocalModel._hdl_info)
    key = cb.source_key(src._csrc)
    assert cb.find_so(key) is None
    with cb._key_lock(key) as mine:
        assert mine
        with cb._key_lock(key, blocking=False) as other:
            assert not other
        cb._build_missing_parallel([src])
        assert cb.find_so(key) is None
    _ffi, _cfn, _key, cold, _secs = _cbuild.load_kernel(src._csrc, cb.fused_cdef())
    assert cold and cb.find_so(key) is not None


if __name__ == '__main__':                        # pragma: no cover
    sys.exit(pytest.main([__file__, '-v']))


@needs_cc
def test_a_subclass_built_first_resolves_its_base_s_backend_under_the_base():
    """A plain Python subclass of an 'auto' class shares its base's
    `_hdl_info`; built first, it resolves the base's backend -- and the
    status is the base's, which the subclass reads through (until
    2026-10-22 it was noted on the subclass alone: the base's info bound C
    while its status still read 'auto (resolved at the first instance)')."""
    from pycircuit.circuit.toolkit import numeric

    def analog(p, m):
        b = Branch(p, m)
        u = var(b.V, 'u')
        return Contribution(b.I, gg * u * u)                    # noqa: F821

    base = hdl.BehaviouralMeta(
        '_FreshAuto', (Behavioural,),
        {'instparams': [Parameter(name='gg', desc='scale', unit='A', default=1e-3)],
         'analog': staticmethod(analog)})
    assert base._hdl_backend_status == 'auto (resolved at the first instance)'

    class Sub(base):
        def G(self, x, epar=defaultepar, params_tree=None):
            return 0.5 * np.asarray(super().G(x, epar), float)

    Sub('p', 'n', toolkit=numeric)
    assert base._hdl_info['_backend_pending'] is False
    assert base._hdl_backend_status == 'c', base._hdl_backend_status
    assert '_hdl_backend_status' not in Sub.__dict__

