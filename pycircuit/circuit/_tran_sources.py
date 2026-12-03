"""THE SOURCES IN C: the direct source pass (`_stamp_plan.source_direct`)
-- `u(t)` of a circuit of VS- and IS-family sources -- and the earliest of
their `next_event(t)`, as `csrc/sources.c`.

The Python evaluates per source `v = a + f(t)` (`a` its DC value, `f` its
`function`: `func.TimeFunction`, `Sin`, `Pulse`, `PWL`, `Exp`, `AM`,
`SFFM`), scattered in element order into bins from +0.0.  A `Table` holds
the same sources as the C reads them: one call makes the vector `u(t)`,
another the earliest event after `t` -- bit for bit the Python's, or
declined.

OWNS nothing on others' objects: a `Table` holds what it read.  The C loop
keeps the table it uses on the stepping loop (`c.tab`, `_tran_loop_c`),
checks `holds` once an entry and calls the C on the table's struct itself,
every attempt.  `_paths` prefix `sources_c:`: `sources_c:built` (a table
made), `sources_c:u` and `sources_c:next` (the Python entries' serves), the
declines (`sources_c:<reason>`) and the hand-backs (`sources_c:bail:<why>`);
inside the C loop the pass counts as the Python's (`src.direct:served`,
`u:called`), re-created by `_tran_loop_c._write_back`.  Switch: `ENABLED`
(env `PYCIRCUIT_SOURCES_C=0`), read by `table_for` at every build.

DECLINE, NEVER DIFFER.  A table is built only where every source's value
comes the fast float way -- the waveform one of the seven exactly (no
subclass, no `f` or `next_event` of its own on the instance, its class's
`f` and `next_event` -- and a sine's `_sin_scalar` -- `func`'s own:
`_genuine`), the numeric
toolkit's own `exp`, `sin`, `where` and `pi`, every
parameter a float (or a small int: its float exact), the DC value and the
waveform not both ints (the Python adds those as ints), an exponential's
`tau` nonzero (the Python raises), numpy's `exp` and `sin` the C library's
on this CPU (`_hdl_cbackend.libm_check`).  A call where the C would leave
the Python's route -- a non-finite value, one past the fast add's 1e300
guard, a sine past `_sin_scalar`'s guards, numpy's error state not
ignoring underflow -- returns None, and the Python makes it.  A table
holds its inputs as it read them and `holds` compares them all (each
source's `function`, its class, its attributes, a PWL's points, the DC
value): stale, it is not used; nor is it once a class's `f` or
`next_event` (or `_sin_scalar`) is patched after its build (`genuine`,
checked by `holds` and by every call).

A CURRENT SOURCE BANK (`_bulk`, kind 'I': pulse sources held as arrays)
is read from the pass's program too (`_SourceDirect.banks`): its sources as
pulse rows after the elements', in its order -- their DC values and
waveforms the bank's own arrays, which `holds` checks by identity (a bank is
constant).  `entries` stays the elements' (what the loops count as calls).

`Table.u` and `Table.next_event` are the Python entries (the twin's tests);
the C loop checks what `_call` checks once an entry (`_tran_loop_c.run`);
the direct pass keeps a table on its program and calls `_call` itself
where the program's stamp holds the table's inputs
(`_stamp_plan._direct_c`).
History: `doc/transient_history.md`.
"""
import os

import numpy as np

from pycircuit.circuit import _cbuild, _paths

_PC = _paths.COUNTS
_no = _paths.no


def _quiet(_why):
    """A decline not counted (`quiet`): None."""


ENABLED = os.environ.get('PYCIRCUIT_SOURCES_C', '1') != '0'
STATUS = 'not loaded'

SOURCES_C = _cbuild.csrc('sources.c')
SOURCES_CDEF = _cbuild.csrc('sources.h')
_CODES = _cbuild.constants(SOURCES_CDEF)
BAIL = _cbuild.bails(_CODES, 'SOURCES_BAIL_')

_driver = None
#: an int parameter's bound in magnitude (exclusive): below it its float is
#: exact, and so is the difference of two of them
_INT_MAX = 2 ** 52
_F64 = np.float64


def driver():
    """`(ffi, cfn, differ)` once loaded -- `differ` the C library functions
    whose numpy twin gives other bits on this CPU -- or None (`STATUS`)."""
    global _driver, STATUS
    if _driver is None:
        _driver = False
        from pycircuit.circuit import _hdl_cbackend as cb
        try:
            ffi, cfn, _key, _cold, _secs = _cbuild.load_unit(SOURCES_C, SOURCES_CDEF, 'pcx_sources')
        except (_cbuild.CompileError, OSError) as e:
            STATUS = f'off ({e})'
            return None
        _driver = (ffi, cfn, cb.libm_check())
        STATUS = 'on'
    return _driver or None


#: THE WAVEFORMS' OWN `f` AND `next_event` -- what the C makes in their
#: place -- and `Sin.f`'s scalar path, `func._sin_scalar`, as `func` defines
#: them (`_genuine`, read once every one is): the Python's pass calls a
#: class's patch, which the C would not see
_GEN = {}
_WAVEFORMS = ('TimeFunction', 'Sin', 'Pulse', 'PWL', 'Exp', 'AM', 'SFFM')


def _genuine():
    """`{class: (its f, its next_event)}` of the seven waveforms, and
    `_sin_scalar` under None, as `func` defines them -- or None: one is a
    stand-in (read again next time)."""
    g = _GEN.get('g')
    if g is None:
        from pycircuit.circuit import func
        M = 'pycircuit.circuit.func'
        classes = [getattr(func, nm) for nm in _WAVEFORMS]
        objs = [(getattr(c, a), f'{c.__name__}.{a}', M) for c in classes
                for a in ('f', 'next_event')]
        objs.append((func._sin_scalar, '_sin_scalar', M))
        if not all(_paths.genuine(*o) for o in objs):
            return None
        g = {c: (c.f, c.next_event) for c in classes}
        g[None] = func._sin_scalar
        _GEN['func'], _GEN['g'] = func, g
    return g


def _patched(cls):
    """Whether the waveform class `cls`'s `f` or `next_event` -- or, for a
    sine, `_sin_scalar` -- is not `func`'s own as it stands."""
    g = _GEN.get('g') or _genuine()
    if g is None:
        return True
    own = g.get(cls)
    if own is None:
        return False                    # (not one of the seven: `_waveform`'s 'class')
    return (cls.f is not own[0] or cls.next_event is not own[1]
            or (cls is _GEN['func'].Sin and _GEN['func']._sin_scalar is not g[None]))


def _num(v):
    """`v` as the C's double, or None: a float, numpy's, or an int whose
    float is exact (not a bool)."""
    t = type(v)
    if t is float or t is _F64:
        return float(v)
    if t is int and -_INT_MAX < v < _INT_MAX:
        return float(v)
    return None


def _is_int(v):
    return type(v) is int


#: THE PULSE GROUPS (csrc/sources.h): the PULSE sources of one timing share
#: its next event and the period's piece, made once a group a call -- the
#: same answers; env `PYCIRCUIT_SOURCE_GROUPS=0` turns them off (an A/B)
GROUPS = os.environ.get('PYCIRCUIT_SOURCE_GROUPS', '1') != '0'


def _groups(kind, poff, par, pulse):
    """THE PULSE GROUPS' arrays for a table's columns: per source its
    group (`grp`, -1 for a source not PULSE), per group its first source
    (`gfirst`) -- one group per timing (td, tr, tf, pw, per) bit for bit,
    in the order of their first sources -- and a call's work (`gt`,
    `gpiece`, `gnext`); none (one -1 per source, no group) where `GROUPS`
    is off or no PULSE is in the table."""
    ns = kind.size
    grp = np.full(max(ns, 1), -1, dtype=np.int64)
    first = np.zeros(1, dtype=np.int64)
    pul = np.flatnonzero(kind == pulse)
    if GROUPS and pul.size:
        at = poff[pul][:, None] + np.arange(2, 7)
        timing = np.ascontiguousarray(par[at]).view(np.int64)
        _u, idx, inv = np.unique(timing, axis=0, return_index=True, return_inverse=True)
        order = np.argsort(idx, kind='stable')
        rank = np.empty_like(order)
        rank[order] = np.arange(order.size)
        grp[pul] = rank[inv.reshape(-1)]
        first = pul[idx[order]].astype(np.int64)
    ng = first.size
    return {'grp': grp, 'gfirst': first, 'gt': np.zeros(ng), 'gpiece': np.zeros(ng, dtype=np.int64),
            'gnext': np.zeros(ng)}


class Table:
    """One direct source pass's sources as the C reads them, and what they
    were read from (`holds`)."""

    __slots__ = ('arrays', 'banks', 'cfn', 'entries', 'ffi', 'funcs', 'has_sin', 'kinds', 'n', 'ns',
                 'out', 'pts', 's', 'sin_scalar', 'tk', 'uses_libm', 'val', 'vst')

    def __init__(self, ffi, cfn, n, rows, kinds, a, params, npts, entries, tk, banks=()):
        poff, off = [], 0
        for p in params:
            poff.append(off)
            off += len(p)
        i64 = np.int64
        cols = {
            'kind': np.array(kinds, dtype=i64),
            'isv': np.array([r[0] for r in rows], dtype=i64),
            'row0': np.array([r[1] for r in rows], dtype=i64),
            'row1': np.array([r[2] for r in rows], dtype=i64),
            'row2': np.array([r[3] for r in rows], dtype=i64),
            'poff': np.array(poff, dtype=i64),
            'npts': np.array(npts, dtype=i64),
            'a': np.array(a, dtype=float),
            'par': np.array([x for p in params for x in p], dtype=float),
        }
        ## (each bank's sources after the elements': pulse rows, its seven
        ## values each, read from its arrays)
        pulse = _CODES['SOURCES_PULSE']
        for bk, ia, ib in banks:
            m = len(bk)
            z = np.zeros(m, dtype=i64)
            add = {'kind': np.full(m, pulse, dtype=i64), 'isv': z, 'row0': ia, 'row1': ib,
                   'row2': z, 'poff': off + 7 * np.arange(m, dtype=i64), 'npts': z,
                   'a': bk.value, 'par': bk.wave.reshape(-1)}
            off += 7 * m
            for k, v in add.items():
                cols[k] = np.concatenate([cols[k], np.asarray(v, dtype=cols[k].dtype)])
            kinds = list(kinds) + [pulse]
        if not cols['par'].size:
            cols['par'] = np.zeros(1)
        cols.update(_groups(cols['kind'], cols['poff'], cols['par'], pulse))
        self.arrays = arr = {k: np.ascontiguousarray(v) for k, v in cols.items()}
        self.ffi, self.cfn, self.n, self.ns = ffi, cfn, n, int(arr['kind'].size)
        self.banks = tuple((bk, bk.value, bk.wave) for bk, _ia, _ib in banks)
        self.out = np.empty(max(n, 1))
        self.s = s = ffi.new('sources_t *')
        s.n, s.ns = n, self.ns
        fb = ffi.from_buffer
        self.pts = [fb('int64_t *' if v.dtype == i64 else 'double *', v) for v in arr.values()]
        for (k, _v), h in zip(arr.items(), self.pts):
            setattr(s, k, h)
        s.ng = int(arr['gfirst'].size) if arr['grp'].size and arr['grp'].max() >= 0 else 0
        self.pts.append(fb('double *', self.out))
        s.out = self.pts[-1]
        ## (THE VALUES ON THE POOL, sources.h: each source's value and verdict
        ## made on pool.c's pool from its minimum -- the threads the core's are,
        ## kept by `set_threads` -- the scatter in the sources' order after)
        self.val, self.vst = np.empty(max(self.ns, 1)), np.empty(max(self.ns, 1), dtype=i64)
        self.pts += [fb('double *', self.val), fb('int64_t *', self.vst)]
        s.val, s.vst = self.pts[-2], self.pts[-1]
        from pycircuit.circuit import _tran_core
        _tran_core._threaded(s)
        s.pool_fn = ffi.cast('void *', _tran_core.pool_address())
        self.kinds = frozenset(kinds)
        self.uses_libm = bool(self.kinds & {_CODES['SOURCES_SIN'], _CODES['SOURCES_EXP'],
                                            _CODES['SOURCES_AM'], _CODES['SOURCES_SFFM']})
        self.has_sin = _CODES['SOURCES_SIN'] in self.kinds
        self.entries, self.tk = entries, tk
        ## (its waveforms' classes and the `f`, `next_event` they held --
        ## `func`'s own, as `table_for` found them -- and `_sin_scalar`)
        self.funcs = tuple((c, c.f, c.next_event) for c in dict.fromkeys(e[3] for e in entries))
        self.sin_scalar = _GEN['g'][None]

    def genuine(self):
        """Whether each waveform's class holds the `f` and `next_event` --
        and a sine `_sin_scalar` -- it was built under: one patched since is
        the Python's pass."""
        for c, f, e in self.funcs:
            if c.f is not f or c.next_event is not e:
                return False
        return not self.has_sin or _GEN['func']._sin_scalar is self.sin_scalar

    def holds(self):
        """Whether every input the table was built from is as it was read:
        each source's `function` (the object, its class, its attributes,
        a PWL's points) and its DC value -- and its classes' pieces
        (`genuine`)."""
        if not self.genuine():
            return False
        for bk, value, wave in self.banks:
            if bk.value is not value or bk.wave is not wave:
                return False
        for el, key, fn, cls, attrs, pts, a in self.entries:
            d = el.__dict__
            if d.get('function', fn) is not fn or type(fn) is not cls:
                return False
            if d['iparv']._values.get(key) is not a:
                return False
            fd = fn.__dict__
            if len(fd) != len(attrs) or any(fd.get(k) is not v for k, v in attrs):
                return False
            if pts is not None and (tuple(fn.times), tuple(fn.values)) != pts:
                return False
        return True

    def _call(self, mode, t, quiet=False):
        ## (what the Python reads on every call: the toolkit's functions, the
        ## sine's scalar switch, numpy's error state for underflow; `quiet`:
        ## nothing counted, the direct pass's call -- `_stamp_plan._direct_c`)
        no = _quiet if quiet else _no
        tk = self.tk
        if not (tk.exp is np.exp and tk.sin is np.sin and tk.where is np.where):
            return no('sources_c:toolkit')
        if not self.genuine():
            return no('sources_c:patched')
        if self.uses_libm:
            from pycircuit.circuit import func
            if (self.has_sin and not func.SIN_SCALAR) or not func._underflow_ignored():
                return no('sources_c:errstate')
        if not (type(t) is float or type(t) is _F64):
            return no('sources_c:t')
        s = self.s
        s.mode, s.t = mode, float(t)
        status = self.cfn(s)
        if status != _CODES['SOURCES_DONE']:
            return no('sources_c:bail:' + BAIL.get(status, str(status)))
        return s

    def u(self, t):
        """`u(t)` as the direct pass makes it (a new array), or None."""
        s = self._call(_CODES['SOURCES_U'], t)
        if s is None:
            return None
        _PC['sources_c:u'] += 1
        return self.out[:self.n].copy()

    def next_event(self, t):
        """The earliest of the sources' `next_event(t)`, or None."""
        s = self._call(_CODES['SOURCES_NEXT'], t)
        if s is None:
            return None
        _PC['sources_c:next'] += 1
        return float(s.t_next)


def _waveform(fn, func, tk, differ, a):
    """`(kind, params, npts, pts)` of a source's `function` as the C reads
    it, or a decline reason (str)."""
    C = _CODES
    cls = type(fn)
    if cls is func.TimeFunction:
        ## (`f` is the int 0: an int DC value adds as ints in the Python)
        return 'int' if _is_int(a) else (C['SOURCES_DC'], (), 0, None)
    if cls is func.Sin:
        if not func.SIN_SCALAR or {'exp', 'sin'} & differ:
            return 'libm'
        names = ('td', 'theta', 'omega', 'phase', 'offset', 'amplitude')
        kind = C['SOURCES_SIN']
        ## (`_sin_scalar`'s guard on its parameters: past it, numpy's route)
        if not all(type(getattr(fn, k)) in func._NUMBER_T
                   and -func._BIG < getattr(fn, k) < func._BIG for k in names):
            return 'param'
    elif cls is func.Pulse:
        ## (a zero edge -- `__init__` floors both at `MIN_EDGE`, an assignment
        ## after it does not: the Python's eager `where` divides by it and
        ## raises)
        if not (fn.tr and fn.tf):
            return 'edge'
        names = ('v1', 'v2', 'td', 'tr', 'tf', 'pw', 'per')
        kind = C['SOURCES_PULSE']
    elif cls is func.Exp:
        if 'exp' in differ:
            return 'libm'
        if not (fn.tau1 and fn.tau2):
            return 'tau'
        ## (`f` is `v1` itself before `td1`: an int added as ints)
        if _is_int(a) and _is_int(fn.v1):
            return 'int'
        names = ('v1', 'v2', 'td1', 'tau1', 'td2', 'tau2')
        kind = C['SOURCES_EXP']
    elif cls is func.AM or cls is func.SFFM:
        if 'sin' in differ:
            return 'libm'
        names = (('vo', 'va', 'fc', 'fm', 'm') if cls is func.AM
                 else ('vo', 'va', 'fc', 'mdi', 'fm'))
        kind = C['SOURCES_AM'] if cls is func.AM else C['SOURCES_SFFM']
        p = [_num(getattr(fn, k)) for k in names] + [_num(tk.pi)]
        return 'param' if None in p else (kind, tuple(p), 0, None)
    elif cls is func.PWL:
        T, V = tuple(fn.times), tuple(fn.values)
        if not T or len(T) != len(V):
            return 'pwl'
        p = [_num(x) for x in T + V]
        if None in p or (_is_int(a) and any(map(_is_int, V))):
            return 'param' if None in p else 'int'
        return C['SOURCES_PWL'], tuple(p), len(T), (T, V)
    else:
        return 'class'
    p = [_num(getattr(fn, k)) for k in names]
    return 'param' if None in p else (kind, tuple(p), 0, None)


def table_for(sd, quiet=False):
    """The `Table` of a direct source pass `sd` (`_stamp_plan._SourceDirect`:
    its sources, rows and order), or None (declined, counted -- `quiet`:
    nothing counted, the direct pass's own table)."""
    no = _quiet if quiet else _no
    if not ENABLED:
        return no('sources_c:off')
    drv = driver()
    if drv is None:
        return no('sources_c:driver')
    ffi, cfn, differ = drv
    from pycircuit.circuit import func
    from pycircuit.circuit.toolkit import NumericToolkit
    n = sd.n
    banks = getattr(sd, 'banks', ())
    if not sd.ent and not banks:
        return no('sources_c:empty')
    if not sd.ent and _genuine() is None:
        ## (the waveforms' own pieces read once, as an element's check reads them)
        return no('sources_c:patched')
    rows, kinds, avals, params, npts, entries = [], [], [], [], [], []
    tk0 = None
    for el, key, _desc, r in sd.ent:
        d = el.__dict__
        fn = d.get('function')
        if fn is None:
            fn = el.function
        ## (a time function with its own `f` or `next_event` -- set on the
        ## instance, as a user's injected noise sets it -- is the Python's:
        ## the C makes its class's waveform)
        fd = fn.__dict__
        if 'f' in fd or 'next_event' in fd:
            return no('sources_c:own')
        ## (its class's `f` or `next_event` patched: the Python's pass calls
        ## the patch)
        if _patched(type(fn)):
            return no('sources_c:patched')
        tk = fd.get('toolkit')
        if type(tk) is not NumericToolkit or tk.exp is not np.exp or tk.sin is not np.sin \
                or tk.where is not np.where:
            return no('sources_c:toolkit')
        if tk0 is None:
            tk0 = tk
        a = d['iparv']._values.get(key)
        af = _num(a)
        if af is None:
            return no('sources_c:param')
        w = _waveform(fn, func, tk, differ, a)
        if w.__class__ is str:
            return no('sources_c:' + w)
        kind, p, npt, pts = w
        if key == 'v':
            if not 0 <= r[2] < n:
                return no('sources_c:rows')
            rows.append((1, 0, 0, r[2]))
        else:
            if not (0 <= r[0] < n and 0 <= r[1] < n):
                return no('sources_c:rows')
            rows.append((0, r[0], r[1], 0))
        kinds.append(kind)
        avals.append(af)
        params.append(p)
        npts.append(npt)
        entries.append((el, key, fn, type(fn), tuple(fn.__dict__.items()), pts, a))
    if tk0 is None:
        ## (a bank's sources alone: the C makes what the bank's arrays make,
        ## no toolkit read -- the numeric one stands in for the checks)
        from pycircuit.circuit import circuit
        tk0 = circuit.numeric
    if not quiet:
        _PC['sources_c:built'] += 1
    return Table(ffi, cfn, n, rows, kinds, avals, params, npts, entries, tk0, banks)
