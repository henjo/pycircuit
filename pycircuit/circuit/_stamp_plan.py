"""THE CONSTANT-STAMP PLAN: a SubCircuit's assembly that does not re-stamp
the elements whose stamps cannot change (2026-10-01; the speed plan's P2).

Assembly was a Python loop over every element on every pass -- `x[nodemap]`,
a method call that built or fetched a stamp, list appends, then one
`bincount` -- five passes per Newton iterate (C, q, u, i, G), 73-86 % of a
transient on an ordinary circuit, where most elements (R, C, L, sources) have
stamps that never change.  This plan keeps that arithmetic and drops the
loop for them.  BIT-IDENTICAL BY CONSTRUCTION:

* A MATRIX pass (G, C) is still one `bincount` over the same values in the
  same order: the constant elements' stamp entries sit pre-filled in a
  template buffer, the others are called in order and written into their
  slots.  Exact zeros of a constant stamp are left out: a bin starts at
  +0.0 and so is never -0.0, and adding +-0.0 to it changes no bit.
* A VECTOR pass (i, q) computes a constant element's ``dot(S, x[nodemap])``
  -- exactly what `Circuit.i` / `Circuit.q` do -- as ONE `np.matmul` over
  every constant element of one stamp size: it reaches the same BLAS gemv
  per element, so it is bit-identical (measured 0 of 20000 differ; a
  per-process self-check per stamp size falls back to per-element `np.dot`
  if a numpy or BLAS ever made them differ).  All-zero stamp rows give +-0
  entries and are left out -- exact for a FINITE `x` only (`0 * inf` is
  NaN), so a non-finite `x` takes the legacy loop.

WHICH ELEMENTS ARE CONSTANT, per method pair (G with i, C with q), decided by
METHOD IDENTITY: the partner (`i` / `q`) is exactly `Circuit`'s default and
the matrix method is `Circuit`'s zero one, or the method of the nearest class
declaring `_constant_stamps` naming it (a stamp built only in `update()`,
independent of x, t and epar).  An override breaks the identity, so a
subclass that computes its own `G` drops out without saying so.
`Circuit.linear` is NOT used: linear is not constant (a TLine is linear and
re-stamped from its history), and BSource and the switches said linear until
2026-10-02.  Per element too: no instance attribute shadowing the methods,
the circuit's own toolkit, a real `(k, k)` ndarray stamp.

WHEN IT RUNS: the numeric toolkit exactly (not sparse, JAX or symbolic), no
`params_tree`, methods G, C, i, q (never `CY`), a 1-D float64 ndarray `x` of
the circuit's size, no `dtype` on a vector pass.  Anything else, and any
non-real stamp a non-constant element returns, takes the legacy loop.

WHEN IT IS REBUILT: the parameter epoch moved (`ParameterDict._epoch`, a new
sentinel on every notification an element observes -- every parameter write
goes through it, except a write of parameters the element only reads at
evaluation time, `Circuit._live_params`, or one that changes no value), the
element node map is a new object (topology), or the circuit's size changed.  `invalidate()` for what none of those see (a stamp
mutated in place).  `ENABLED` (env `PYCIRCUIT_STAMP_PLAN=0` turns it off) is
read on every pass, so a measurement can A/B it.

THE C-BOUND HDL CLASSES ARE ONE CALL EACH (`_hdl_batch`, 2026-10-03; speed
round 6): the non-constant elements of a chained hdl class whose kernels are
bound run through one C driver per class per pass -- the kernel's own
function pointer on each element's `x[nm]` and the element's own pack, the
outputs written into the elements' slots -- instead of a wrapped call per
element through the loop above (56 -> 7.5 us for a 20-MosLevel1 `G` pass).
Which elements, and what is checked on every pass, is that module's note;
an element a batch hands back is called here as before, in its order.

History: `doc/transient_history.md`, `_stamp_plan`.
"""
import contextlib
import itertools
import operator
import os
import sys

import numpy as np

from pycircuit.circuit import _bulk, _hdl_batch, _paths, _watch
from pycircuit.circuit import toolkit as _toolkit
from pycircuit.utilities import param as _param

_PC = _paths.COUNTS
_no = _paths.no
_PK = {m: {r: f'plan.{m}:{r}' for r in ('off', 'toolkit', 'x', 'nonfinite', 'legacy', 'served')}
       for m in ('G', 'C', 'i', 'q')}

ENABLED = os.environ.get('PYCIRCUIT_STAMP_PLAN', '1') != '0'
#: numpy's float64 dtype: one object, so an identity test is exact
_F64DT = np.dtype(np.float64)
#: the source pass from the plan (`assemble_source`; env `PYCIRCUIT_SOURCE_PLAN=0`)
SOURCE_PLAN = os.environ.get('PYCIRCUIT_SOURCE_PLAN', '1') != '0'
#: ... for a circuit of this many elements or more: the plan's fixed checks
#: cost more than the loop's visits below it (a pass on a MOS chain, in
#: instructions: 4 elements +3.5 %, 6 even, 8 -3.4 %, 12 -9.7 %, 42 -33.6 %;
#: 2026-10-05)
SOURCE_MIN_ELEMENTS = 6
_SK = {m: {r: f'src.{m}:{r}' for r in ('off', 'toolkit', 'gate', 'groups', 'shadowed',
                                         'patched', 'element', 'served')}
       for m in ('u', 'dudt')}
#: THE SOURCES EVALUATED DIRECTLY (`source_direct`, speed round 10, B3.7):
#: the `u` pass of a circuit whose called elements are all independent
#: sources of the VS or IS family, in Python floats, its checks stamped --
#: every circuit size; env `PYCIRCUIT_SOURCE_DIRECT=0` turns it off
SOURCE_DIRECT = os.environ.get('PYCIRCUIT_SOURCE_DIRECT', '1') != '0'
_SD = {r: f'src.direct:{r}' for r in ('off', 'toolkit', 'gate', 'groups', 'shadowed', 'patched',
                                       'element', 'kind', 'served', 'memo')}
#: THE SOURCES OF ONE SOLVE (`source_memo`, roadmap 198): per circuit (its
#: `id`) open, `[the vectors source_direct made by (t, analysis), how many it
#: keeps]`; kept up to `SOURCE_MEMO_BYTES` of them, then begun again
_MEMO = {}
SOURCE_MEMO_BYTES = 16 << 20

_PARTNER = {'G': 'i', 'C': 'q'}
_MATRIX = {'i': 'G', 'q': 'C'}

#: per stamp size, whether a batched `np.matmul` reproduced per-element
#: `np.dot` in this process (checked once on the first stamps of that size)
_MATMUL_OK = {}


def pair_kind(cls, m):
    """'zero', 'cached' or None for the matrix method `m` ('G' or 'C') of the
    element class `cls` -- see the module note."""
    from pycircuit.circuit.circuit import Circuit
    p = _PARTNER[m]
    if getattr(cls, p) is not getattr(Circuit, p):
        return None
    f = getattr(cls, m)
    if f is getattr(Circuit, m):
        return 'zero'
    for k in cls.__mro__:
        decl = k.__dict__.get('_constant_stamps')
        if decl is not None:
            return 'cached' if (m in decl and f is getattr(k, m)) else None
    return None


def _element_kind(cir, el, m, k, kinds=None):
    """`pair_kind` for this element, with the per-element checks; and its
    stamp when 'cached'.  Returns `(kind, stamp)`.  `kinds`: a build's
    classes' `pair_kind`s, each made once (no class changes during one
    build)."""
    if k == 0 or el.toolkit is not cir.toolkit:
        return None, None
    if m in el.__dict__ or _PARTNER[m] in el.__dict__:
        return None, None
    cls = type(el)
    if kinds is None:
        kind = pair_kind(cls, m)
    else:
        kind = kinds.get(cls, kinds)
        if kind is kinds:
            kind = kinds[cls] = pair_kind(cls, m)
    if kind != 'cached':
        return kind, None
    from pycircuit.circuit.circuit import defaultepar
    S = getattr(el, m)(np.zeros(k), defaultepar)
    if (not isinstance(S, np.ndarray) or S.shape != (k, k)
            or S.dtype.kind not in 'fiub'):
        return None, None
    return 'cached', S


class _MatrixPlan:
    """One matrix method's plan: the template buffer, the flat indices, the
    non-constant calls with their slots (see the module note)."""

    __slots__ = ('batches', 'calls', 'flat', 'reduced', 'template')

    def __init__(self, cir, m):
        ## In the elements' order: each constant stamp's nonzeros (their
        ## flat indices and values, in the stamp's order), each called
        ## element's slots (its flat indices, zero values) -- the stamps
        ## of one size read at once (`_stamp_rows`), each element's entries
        ## placed at its offset.
        n = cir.n
        idxmap = cir._map_indices_2d
        nodemaps = cir.elementnodemap
        kinds = {}
        segs, calls = [], []
        cached, called = {}, {}
        for inst, el in cir.elements.items():
            nm = nodemaps[inst]
            rc = idxmap.get(inst)
            k = len(nm)
            kind, S = _element_kind(cir, el, m, k, kinds)
            if kind == 'zero':
                continue
            if kind == 'cached':
                if rc is None:
                    continue
                g = cached.setdefault(k, ([], [], []))
                segs.append((0, k, len(g[0])))
                g[0].append(S)
                g[1].append(rc[0])
                g[2].append(rc[1])
                continue
            if rc is None:
                segs.append((2, (inst, el, nm, -1, -1)))
                continue
            size = len(rc[0])
            g = called.setdefault(size, ([], []))
            segs.append((1, size, len(g[0]), inst, el, nm))
            g[0].append(rc[0])
            g[1].append(rc[1])
        ## THE BULK ELEMENTS (`_bulk`): each bank a run of 2 x 2 constant
        ## stamps after every element, its rows after the elements' of the
        ## size (their blocks' rows and columns as `update_node_map` makes
        ## an element's)
        chunks = {}
        for bk, ia, ib in _bulk.of(cir, m):
            cached.setdefault(2, ([], [], []))
            ch = chunks.setdefault(2, [])
            segs.append((3, 2, len(ch)))
            ch.append((bk.stamps(), np.stack([ia, ia, ib, ib], axis=1),
                       np.stack([ia, ib, ia, ib], axis=1)))
        kept = {k: _stamp_rows(g, k * k, n, chunks.get(k, ())) for k, g in cached.items()}
        counts = {k: v[3][:len(cached[k][0])].tolist() for k, v in kept.items()}
        offs = {k: np.empty(len(v[3]), dtype=np.intp) for k, v in kept.items()}
        coffs = {k: np.empty(len(g[0]), dtype=np.intp) for k, g in called.items()}
        starts = _chunk_starts(cached, chunks)
        pos = 0
        for sg in segs:
            if sg[0] == 0:
                _t, k, j = sg
                offs[k][j] = pos
                pos += counts[k][j]
            elif sg[0] == 1:
                _t, size, j, inst, el, nm = sg
                coffs[size][j] = pos
                calls.append((inst, el, nm, pos, pos + size))
                pos += size
            elif sg[0] == 3:
                pos = _chunk_offsets(offs, kept[sg[1]][3], starts, sg, pos)
            else:
                calls.append(sg[1])
        flat = np.empty(pos, dtype=np.intp)
        template = np.zeros(pos)
        for k, (V, K, F, _cnt) in kept.items():
            dest = (offs[k][:, None] + (np.cumsum(K, axis=1) - 1))[K]
            flat[dest] = F[K]
            template[dest] = V[K]
        for size, (Rs, Cs) in called.items():
            dest = coffs[size][:, None] + np.arange(size)
            flat[dest] = (np.asarray(Rs, dtype=np.intp) * n + np.asarray(Cs, dtype=np.intp))
        self.flat = flat
        self.template = template
        self.calls, self.batches = _hdl_batch.split(cir, m, calls)
        ## (`_reduced_matrix`'s slots and bins, by the index it drops)
        self.reduced = {}


def _stamp_rows(g, kk, n, chunks=()):
    """One size's constant stamps (`g`: the stamps, their rows and columns,
    `kk` entries each) at once: `(V, K, F, counts)` -- the values as
    float64, which are nonzero, the flat indices, each stamp's count.
    `chunks`: the banks' runs `(S, rows, cols)` of the size, their rows
    after the elements'."""
    Ss, Rs, Cs = g
    V = np.asarray(Ss, dtype=np.float64).reshape(len(Ss), kk)
    F = (np.asarray(Rs, dtype=np.intp) * n + np.asarray(Cs, dtype=np.intp)).reshape(len(Ss), kk)
    if chunks:
        V = np.concatenate([V] + [S.reshape(-1, kk) for S, _r, _c in chunks])
        F = np.concatenate([F] + [r.astype(np.intp) * n + c.astype(np.intp) for _S, r, c in chunks])
    K = V != 0.0
    return V, K, F, K.sum(axis=1)


def _chunk_starts(cached, chunks):
    """Per size, each bank run's first row in the size's rows (after the
    elements'), and the end: `{k: [start_0, ..., end]}`."""
    out = {}
    for k, ch in chunks.items():
        st = [len(cached[k][0])]
        for c in ch:
            st.append(st[-1] + len(c[0]))
        out[k] = st
    return out


def _chunk_offsets(offs, cnt, starts, sg, pos):
    """A bank run's rows placed from `pos` in order, each its `cnt` entries
    (the elements' loop, at once): the next position."""
    _t, k, c = sg
    j0, j1 = starts[k][c], starts[k][c + 1]
    w = cnt[j0:j1]
    offs[k][j0:j1] = pos + np.cumsum(w) - w
    return pos + int(w.sum())


class _VectorPlan:
    """One vector method's plan: the constant elements grouped by stamp size
    for the batched product, the non-constant calls, the flat indices."""

    __slots__ = ('batches', 'calls', 'groups', 'idx', 'length')

    def __init__(self, cir, v):
        m = _MATRIX[v]
        ## In the elements' order: each constant stamp of two or more rows
        ## its nonzero rows (a group of its size for the batched product:
        ## the stamps, their nodes, the rows' places in the stacked product
        ## and in the vector), each called element its slots -- the stamps
        ## of one size read at once, each element's entries placed at its
        ## offset; the groups in the order their sizes' first kept stamp
        ## comes.  (A 1x1 stamp: `np.dot` on it is a scalar product, not
        ## gemv -- called per element like any other.)
        idxmap = cir._map_indices_1d
        nodemaps = cir.elementnodemap
        kinds = {}
        segs, calls = [], []
        cached, called = {}, {}
        for inst, el in cir.elements.items():
            nm = nodemaps[inst]
            ind = idxmap.get(inst)
            k = len(nm)
            kind, S = _element_kind(cir, el, m, k, kinds)
            if kind == 'zero':
                continue
            if kind == 'cached' and k >= 2 and ind is not None:
                g = cached.setdefault(k, ([], [], [], []))
                segs.append((0, k, len(g[0])))
                g[0].append(S)
                g[1].append(nm)
                g[2].append(ind)
                g[3].append(len(segs) - 1)
                continue
            if ind is None:
                segs.append((2, (inst, el, nm, -1, -1)))
                continue
            size = len(ind)
            g = called.setdefault(size, [])
            segs.append((1, size, len(g), inst, el, nm))
            g.append(ind)
        ## THE BULK ELEMENTS (`_bulk`): each bank a run of 2 x 2 constant
        ## stamps after every element (its nodes its ends' rows)
        chunks = {}
        for bk, ia, ib in _bulk.of(cir, v):
            cached.setdefault(2, ([], [], [], []))
            ch = chunks.setdefault(2, [])
            segs.append((3, 2, len(ch)))
            ch.append((bk.stamps(), np.stack([ia, ib], axis=1), len(segs) - 1))
        rows = {}
        for k, (Ss, _nm, _ind, _at) in cached.items():
            S = np.asarray(Ss, dtype=np.float64).reshape(len(Ss), k, k)
            if k in chunks:
                S = np.concatenate([S] + [c[0] for c in chunks[k]])
            R = np.any(S != 0, axis=2)
            cnt = R.sum(axis=1)
            rows[k] = (S, R, cnt, cnt[:len(Ss)].tolist())
        offs = {k: np.empty(len(r[2]), dtype=np.intp) for k, r in rows.items()}
        coffs = {k: np.empty(len(g), dtype=np.intp) for k, g in called.items()}
        starts = _chunk_starts(cached, chunks)
        pos = 0
        for sg in segs:
            if sg[0] == 0:
                _t, k, j = sg
                offs[k][j] = pos
                pos += rows[k][3][j]
            elif sg[0] == 1:
                _t, size, j, inst, el, nm = sg
                coffs[size][j] = pos
                calls.append((inst, el, nm, pos, pos + size))
                pos += size
            elif sg[0] == 3:
                pos = _chunk_offsets(offs, rows[sg[1]][2], starts, sg, pos)
            else:
                calls.append(sg[1])
        idx = np.empty(pos, dtype=np.intp)
        first, groups = [], []
        for k, (_Ss, NM, IND, at) in cached.items():
            S, R, cnt, _el = rows[k]
            NMa = np.asarray(NM, dtype=np.intp).reshape(len(NM), k)
            INDa = np.asarray(IND, dtype=np.intp).reshape(len(IND), k)
            ata = np.asarray(at, dtype=np.intp)
            if k in chunks:
                NMa = np.concatenate([NMa] + [c[1].astype(np.intp) for c in chunks[k]])
                INDa = np.concatenate([INDa] + [c[1].astype(np.intp) for c in chunks[k]])
                ata = np.concatenate([ata] + [np.full(len(c[1]), c[2], dtype=np.intp)
                                              for c in chunks[k]])
            on = cnt > 0
            if not on.any():
                continue
            Rk = R[on]
            dst = (offs[k][on][:, None] + (np.cumsum(Rk, axis=1) - 1))[Rk]
            idx[dst] = INDa[on][Rk]
            Sk = np.ascontiguousarray(S[on])
            first.append(int(ata[on][0]))
            groups.append((k, Sk, NMa[on], np.flatnonzero(Rk), dst))
        for size, IND in called.items():
            dest = coffs[size][:, None] + np.arange(size)
            idx[dest] = np.asarray(IND, dtype=np.intp)
        self.groups = [(S, I, sel, dst, _matmul_ok(k, S))
                       for _f, (k, S, I, sel, dst) in sorted(zip(first, groups), key=lambda t: t[0])]
        self.idx = idx
        self.length = pos
        self.calls, self.batches = _hdl_batch.split(cir, v, calls)


def _matmul_ok(k, S):
    """Whether a batched `np.matmul` reproduces per-element `np.dot` for
    stamps of size `k` in this process -- checked once, on these stamps."""
    ok = _MATMUL_OK.get(k)
    if ok is None:
        ## (its first 1 024 stamps: a bank's run is millions)
        S = S[:1024]
        rng = np.random.default_rng(0)
        X = rng.standard_normal((S.shape[0], k)) * 10.0 ** rng.integers(
            -8, 3, (S.shape[0], 1))
        with np.errstate(all='ignore'):
            batched = np.matmul(S, X[:, :, None])[:, :, 0]
        single = np.array([np.dot(S[e], X[e]) for e in range(S.shape[0])])
        ok = _MATMUL_OK[k] = bool(np.array_equal(batched, single))
    return ok


class _Plan:
    __slots__ = ('builds', 'elements', 'epoch', 'methods', 'n', 'nodemap', 'pattern', 'places')

    def __init__(self, cir, epoch, builds):
        self.epoch = epoch
        ## (the ELEMENTS dict too: a shallow copy may keep the node map object
        ## and hold other elements)
        self.elements = cir.elements
        self.nodemap = cir.elementnodemap
        self.n = cir.n
        self.methods = {}
        self.builds = builds
        ## (THE PACKED LAYOUT's pattern, `packed_pattern`: made where asked;
        ## its places with the G and C plans they were sorted from, `places`)
        self.pattern = self.places = None


def _plan_for(cir):
    """The circuit's current plan, rebuilt when it went stale.  (Its modules
    imported once, read by attribute -- `_param.ParameterDict` is what the
    function-level import made it at every call, 1.5 k instructions of the
    4.3 k a call it cost on every assembly; speed round 12.)"""
    epoch = _param.ParameterDict._epoch
    plan = cir.__dict__.get('_stamp_plan')
    if (plan is None or plan.epoch is not epoch
            or plan.elements is not cir.elements
            or plan.nodemap is not cir.elementnodemap
            or plan.n != len(cir.nodes) + len(cir.branches)):
        plan = _Plan(cir, epoch, 1 if plan is None else plan.builds + 1)
        cir.__dict__['_stamp_plan'] = plan
    return plan


def invalidate(cir):
    """Drop `cir`'s plan: for a change the plan cannot see (a stamp array
    mutated in place, a method patched on a class)."""
    cir.__dict__.pop('_stamp_plan', None)


def _ineligible(cir, x):
    """None where the plan serves `x`, else the reason (`_paths`).  (The
    toolkit's module imported once and the dtype compared by identity first,
    as numpy's own float64 dtype is one object: 1.6 k and 0.75 k of the 4.9 k
    a call this cost on every assembly; speed round 12.)"""
    if not ENABLED:
        return 'off'
    if type(cir.toolkit) is not _toolkit.NumericToolkit:
        return 'toolkit'
    if not (type(x) is np.ndarray and (x.dtype is _F64DT or x.dtype == np.float64)
            and x.ndim == 1 and x.shape[0] == len(cir.nodes) + len(cir.branches)):
        return 'x'
    return None


def _eligible(cir, x):
    return _ineligible(cir, x) is None


def _call(el, m, subx, args):
    ## the legacy MATRIX loop's wrapping, so a failing element reads the same
    ## (the vector loop never wrapped, and neither does `assemble_vector`)
    try:
        return getattr(el, m)(subx, *args)
    except Exception as e:  # noqa: BLE001 -- re-raised, as the loop does
        raise e.__class__(str(e) + ' at element ' + str(el)
                          + ', args=' + str(args))


def _call_plain(el, v, subx, args):
    return getattr(el, v)(subx, *args)


_DEFAULT_EPAR = None


def _run_batches(x, args, p, buf, got, call, m):
    """The plan's batches (`_hdl_batch`) into `buf`: True, or False with
    `got` extended by everything computed so far, for the legacy loop.  An
    element a batch hands back is called here, in its order."""
    global _DEFAULT_EPAR
    if args:
        epar = args[0]
    else:
        if _DEFAULT_EPAR is None:
            from pycircuit.circuit.circuit import defaultepar
            _DEFAULT_EPAR = defaultepar
        epar = _DEFAULT_EPAR
    filled = []
    for bt in p.batches:
        res = bt.run(x, epar)
        served = ()
        if res is not None:
            OUT, pos = res
            if pos is None:
                buf[bt.dst] = OUT.reshape(-1)
                filled.extend(bt.slots)
                continue
            for j, e in enumerate(pos):
                a, b = bt.slots[e]
                buf[a:b] = OUT[j].reshape(-1)
                filled.append((a, b))
            served = set(pos)
        for e, (inst, el, nm, a, b) in enumerate(bt.entries):
            if e in served:
                continue
            rhs = call(el, m, x[nm], args)
            val = np.asarray(rhs).ravel()
            got.append((a, b, rhs))
            if val.dtype.kind not in 'fiub' or val.size != b - a:
                for a2, b2 in filled:
                    got.append((a2, b2, buf[a2:b2]))
                return False
            buf[a:b] = val
    return True


def _every_call(p):
    """The plan's non-constant calls, batched or not."""
    yield from p.calls
    for bt in p.batches:
        yield from bt.entries


def assemble_matrix(cir, m, x, args, drop=None):
    """`m` ('G' or 'C') at `x` through the plan, or None for the legacy loop.
    `drop` an index: the matrix without that row and column -- the bytes of
    the full one cut (`analysis.remove_row_col`), assembled so
    (`_reduced_matrix`) where the plan serves."""
    K = _PK[m]
    why = _ineligible(cir, x)
    if why is not None:
        return _no(K[why])
    plan = _plan_for(cir)
    mp = plan.methods.get(m)
    if mp is None:
        mp = plan.methods[m] = _MatrixPlan(cir, m)
    got = []
    for inst, el, nm, a, b in mp.calls:
        rhs = _call(el, m, x[nm], args)
        if a >= 0:
            got.append((a, b, rhs))
    buf = mp.template.copy()
    for a, b, rhs in got:
        val = np.asarray(rhs).ravel()
        if val.dtype.kind not in 'fiub' or val.size != b - a:
            _PC[K['legacy']] += 1
            return _dropped(_legacy_matrix(cir, m, x, args, mp, got), drop, cir)
        buf[a:b] = val
    if mp.batches and not _run_batches(x, args, mp, buf, got, _call, m):
        _PC[K['legacy']] += 1
        return _dropped(_legacy_matrix(cir, m, x, args, mp, got), drop, cir)
    _PC[K['served']] += 1
    n = plan.n
    pk = sys.modules.get('pycircuit.circuit._packed')
    if pk is not None and pk.active(cir):
        return _packed_matrix(cir, plan, mp, buf, drop, pk)
    if drop is not None:
        return _reduced_matrix(mp, buf, n, drop)
    if not mp.flat.size:
        ## (an EMPTY bincount is int64 even with weights: the loop's zeros)
        return np.zeros((n, n))
    return _binned(mp, None, mp.flat, buf, n)


#: the entries from which `_binned` puts a matrix on small pages:
#: `_tran_core.PATTERN_PAGES_FROM` (a test holds the two equal; read here
#: without importing it, as an assembly imports nothing)
PAGES_FROM = 1 << 20


def _binned(mp, key, flat, w, side):
    """`np.bincount(flat, weights=w, minlength=side * side)` as a side x side
    matrix.  From `_tran_core.PATTERN_PAGES_FROM` entries on small pages
    (`_tran_core.pattern_zeros`): each bin summed over its slots in their
    order from +0.0, as bincount sums it, and only the bins' pages written
    -- bincount's own output, written where its bins land, is resident by
    whole huge pages at size.  The pattern is not kept with it
    (`pattern_of` names none): a caller may write it anywhere.  `key` names
    the layout in the plan's cache (`mp.reduced`)."""
    size = side * side
    if size < PAGES_FROM:
        return np.bincount(flat, weights=w, minlength=size).reshape(side, side)
    from pycircuit.circuit import _tran_core
    got = mp.reduced.get(('bins', key))
    if got is None or got[0] is not flat:
        uniq, inv = np.unique(flat, return_inverse=True)
        got = mp.reduced[('bins', key)] = (flat, uniq, inv.reshape(-1))
    _flat, uniq, inv = got
    out = _tran_core.pattern_zeros(size)
    out[uniq] = np.bincount(inv, weights=w, minlength=len(uniq))
    return out.reshape(side, side)



def register_bins(cir, m, arr):
    """Keep with `arr` -- matrix `m` as the plan's bins just made it at size
    (`_binned`: small pages, zero off the bins' places) -- those places as
    its pattern (`_tran_core.pattern_of`), for a caller that owns it and
    writes nothing into it: its scans then read the places, not n^2
    entries.  True where kept; False where `arr` is not such a matrix
    (another plan, already registered, or not on small pages)."""
    from pycircuit.circuit import _tran_core
    plan = cir.__dict__.get('_stamp_plan')
    mp = None if plan is None else plan.methods.get(m)
    got = None if mp is None else mp.reduced.get(('bins', None))
    if (got is None or got[0] is not mp.flat or type(arr) is not np.ndarray
            or arr.shape != (plan.n, plan.n) or _tran_core.pattern_of(arr) is not None):
        return False
    mm = _tran_core._mapping(arr)
    if mm is None:
        return False
    _tran_core._PAGES[mm] = got[1]
    return True

def _reduced_matrix(mp, buf, n, k):
    """The plan's matrix without row and column `k`, from the slots `buf`:
    each kept entry's bin summed from its slots in the plan's order -- the
    sum its bin in the full matrix makes, so `remove_row_col`'s bytes --
    without the n x n matrix and its copy (one (n-1)^2 array instead of an
    n^2 and an (n-1)^2: at n = 520, 1.39 ms -> 0.11 ms, the pair of large
    arrays a call being what glibc's allocator made slow)."""
    m = n - 1
    red = mp.reduced.get(k)
    if red is None:
        rows, cols = np.divmod(mp.flat, n)
        keep = (rows != k) & (cols != k)
        red = mp.reduced[k] = (keep, ((rows - (rows > k)) * m + (cols - (cols > k)))[keep])
    keep, rflat = red
    if not rflat.size:
        ## (an EMPTY bincount is int64 even with weights: the cut zeros)
        return np.zeros((m, m))
    return _binned(mp, k, rflat, buf[keep], m)


def places(cir, plan):
    """The places `plan`'s G and C put values at, and the diagonal's: their
    flat indices (row x n + column), sorted, each once -- one sort a plan,
    read by the packed layout's pattern (`packed_pattern`) and the transient
    core's (`_tran_core._Flat.arrays`).  Kept with the two plans' slot
    arrays it was sorted from, and sorted again where either was replaced."""
    mps = []
    for m in ('G', 'C'):
        mp = plan.methods.get(m)
        if mp is None:
            mp = plan.methods[m] = _MatrixPlan(cir, m)
        mps.append(mp)
    held = plan.places
    if held is not None and held[0] is mps[0].flat and held[1] is mps[1].flat:
        return held[2]
    n = plan.n
    from pycircuit.circuit import _keys
    u = _keys.unique(np.concatenate([np.arange(n, dtype=np.int64) * (n + 1)]
                                    + [np.asarray(mp.flat, dtype=np.int64) for mp in mps]))
    plan.places = (mps[0].flat, mps[1].flat, u)
    return u


def packed_pattern(cir, plan, pk):
    """THE PACKED LAYOUT's pattern for `plan` (`_packed`): the places its G
    and C put values, and the diagonal (`places`) -- made once a plan."""
    pat = plan.pattern
    if pat is None:
        n = plan.n
        u = places(cir, plan)
        pat = plan.pattern = pk.Pattern(n, u // n, u % n)
    return pat


def _packed_matrix(cir, plan, mp, buf, drop, pk):
    """The plan's matrix on the pattern (`_packed.PatternMatrix`): each
    place's value its slots summed in the plan's order from +0.0, as the
    dense bincount sums its bin -- the same bytes at every place; `drop`
    cut as `remove_row_col` cuts (`PatternMatrix.reduced`)."""
    pat = packed_pattern(cir, plan, pk)
    got = mp.reduced.get(('packed', None))
    if got is None or got[0] is not pat:
        rows, cols = np.divmod(np.asarray(mp.flat, dtype=np.int64), plan.n)
        got = mp.reduced[('packed', None)] = (pat, pat.index_of(rows, cols))
    idx = got[1]
    v = (np.bincount(idx, weights=buf, minlength=pat.nnz).astype(np.float64, copy=False)
         if idx.size else np.zeros(pat.nnz))
    out = pk.PatternMatrix(pat, v)
    return out if drop is None else out.reduced(drop)


def _dropped(A, k, cir):
    """`A` without row and column `k` (`analysis.remove_row_col`), or `A`."""
    if k is None:
        return A
    from pycircuit.circuit.analysis import remove_row_col
    return remove_row_col((A,), k, cir.toolkit)[0]


def constant_matrix(cir, m, x):
    """Matrix `m`'s plan where every stamp in it is constant -- no call and
    no batch, so the matrix is one for every x, t and epar -- and the plan
    serves `x`; else None.  A NEW object whenever the plan is rebuilt (a
    parameter write, a topology change), so a caller may key on it."""
    if _ineligible(cir, x) is not None:
        return None
    plan = _plan_for(cir)
    mp = plan.methods.get(m)
    if mp is None:
        mp = plan.methods[m] = _MatrixPlan(cir, m)
    return mp if not mp.calls and not mp.batches else None


def assemble_vector(cir, v, x, args):
    """`v` ('i' or 'q') at `x` through the plan, or None for the legacy loop."""
    K = _PK[v]
    why = _ineligible(cir, x)
    if why is not None:
        return _no(K[why])
    if not np.isfinite(x).all():
        return _no(K['nonfinite'])
    plan = _plan_for(cir)
    vp = plan.methods.get(v)
    if vp is None:
        vp = plan.methods[v] = _VectorPlan(cir, v)
    got = []
    for inst, el, nm, a, b in vp.calls:
        rhs = getattr(el, v)(x[nm], *args)
        if a >= 0:
            got.append((a, b, rhs))
    buf = np.empty(vp.length)
    for S, I, sel, dst, ok in vp.groups:
        if ok:
            with np.errstate(all='ignore'):
                Y = np.matmul(S, x[I][:, :, None])
        else:
            Y = np.array([np.dot(S[e], x[I[e]]) for e in range(S.shape[0])])
        buf[dst] = Y.reshape(-1)[sel]
    for a, b, rhs in got:
        val = np.asarray(rhs).ravel()
        if val.dtype.kind not in 'fiub' or val.size != b - a:
            _PC[K['legacy']] += 1
            return _legacy_vector(cir, v, x, args, vp, got)
        buf[a:b] = val
    if vp.batches and not _run_batches(x, args, vp, buf, got, _call_plain, v):
        _PC[K['legacy']] += 1
        return _legacy_vector(cir, v, x, args, vp, got)
    _PC[K['served']] += 1
    if not vp.idx.size:
        return np.zeros(plan.n)
    return np.bincount(vp.idx, weights=buf, minlength=plan.n)


## -- THE SOURCE PASS (speed round 8, stage 2a; 2026-10-04) ------------------------
##
## `u` and `dudt` have no x and no constant stamps; their cost is the loop:
## 42 elements visited for two real sources on a 20-MosLevel1 chain, each
## asked whether it is the default source or a generated zero (`_hdl_batch.
## zero_source`) -- 237 k instructions a pass, 88 k of them the two sources'
## own `u` and the scatter.  The plan keeps the elements to CALL, in dict
## order, with what made the others skippable, and per call keeps today's
## checks: the switch and the analysis gate, the default method's identity,
## each class's method identity and its `zero_source` verdict (its own code
## check), and every element as at the build -- identity, type, `__dict__`
## object and no instance `m` (tuple compares and one mapped `in`, at C
## speed).  The calls, the scatter and the `:called` count are the loop's.
## A plan whose build saw an instance shadow is not used (the loop runs).

class _SourcePlan:
    __slots__ = ('call', 'default_fn', 'dicts', 'direct', 'els', 'fns', 'shadowed', 'types',
                 'zero_classes')

    def __init__(self, cir, m):
        Circuit = _src_types()[0]
        self.default_fn = default_fn = getattr(Circuit, m)
        idxmap = cir._map_indices_1d
        classes, call, els, shadowed = {}, [], [], False
        for inst, el in cir.elements.items():
            cls = type(el)
            if cls not in classes:
                fn = getattr(cls, m)
                classes[cls] = (fn, 'default' if fn is default_fn else
                                'zero' if _hdl_batch.zero_source(cls, m) else 'call')
            shadowed = shadowed or m in el.__dict__
            els.append(el)
            if classes[cls][1] == 'call':
                call.append((el, idxmap.get(inst)))
        self.call, self.shadowed = call, shadowed
        self.els = tuple(els)
        self.types = tuple(map(type, self.els))
        self.dicts = tuple(map(_GETDICT, self.els))
        self.fns = tuple((cls, fn) for cls, (fn, _v) in classes.items())
        self.zero_classes = tuple(cls for cls, (_fn, v) in classes.items() if v == 'zero')
        ## (`source_direct`'s program: None until asked, False where an
        ## element called is not a source it evaluates)
        self.direct = None


_GETDICT = operator.attrgetter('__dict__')


_SRC = {}


def _src_types():
    """`(Circuit, NumericToolkit)`, imported once (a per-call import is a
    measurable share of a pass)."""
    if not _SRC:
        from pycircuit.circuit.circuit import Circuit
        from pycircuit.circuit.toolkit import NumericToolkit
        _SRC['t'] = (Circuit, NumericToolkit)
    return _SRC['t']


def _source_unfit(cir, sp, m, Circuit):
    """Why the source plan `sp` does not serve `cir`'s pass `m` now (a
    reason of `_SK`), or None: an instance shadow, a method patched on a
    class or a generated zero source no longer one, the elements or their
    types or dicts not the ones it was built from."""
    if sp.shadowed:
        return 'shadowed'
    if getattr(Circuit, m) is not sp.default_fn:
        return 'patched'
    for cls, fn in sp.fns:
        if getattr(cls, m) is not fn:
            return 'patched'
    for cls in sp.zero_classes:
        if not _hdl_batch.zero_source(cls, m):
            return 'patched'
    vals = tuple(cir.elements.values())
    if vals != sp.els or tuple(map(type, vals)) != sp.types:
        return 'element'
    dicts = tuple(map(_GETDICT, vals))
    if dicts != sp.dicts or any(map(operator.contains, dicts, itertools.repeat(m))):
        return 'element'
    return None


def source_direct(cir, args):
    """The `u` pass (no x, no dtype, not 'ac') where every element it calls
    is an independent source of the library's VS or IS family -- each
    source's value its parameter (`iparv.v`, `.i`) plus its time function's
    `f(t)`, the very expression its `u` evaluates, in the loop's order --
    scattered as the loop's `bincount` scatters: bins from +0.0, each
    contribution added in element order, in Python floats where every value
    is a float (`_SourceDirect.run`); or None (counted): the plan or the
    loop.  Its checks stamped (`_watch`): while no dict a full check read has
    changed, what no watcher sees is compared on every call (`same`).
    (speed round 10, B3.7: a pass on the PSP stage was 117 k instructions,
    ~55 k of them the loop around its two sources, ~60 k their `u`.)"""
    K = _SD
    ## THE SOURCES OF ONE SOLVE (`source_memo`, roadmap 198): where one is
    ## open for this circuit, a time asked again is the vector made then,
    ## before any check -- only a pass this program served is kept, and the
    ## opener vouches that nothing it read moves within the solve -- a copy
    ## (a caller may write it); a time that cannot be a key is made as before
    held = _MEMO.get(id(cir)) if _MEMO else None
    key = None
    if held is not None and len(args) > 2:
        key = (args[0], args[2])
        try:
            got = held[0].get(key)
        except TypeError:
            key = got = None
        if got is not None:
            _PC[K['memo']] += 1
            return got.copy()
    why = _direct_gate(cir, len(args) >= 3 and args[2] == 'ac')
    if why is not None:
        return _no(K[why])
    Circuit, NumericToolkit = _SRC['t']
    plan = cir.__dict__.get('_stamp_plan')
    sp = plan.methods.get('src:u') if plan is not None else None
    sd = sp.direct if sp is not None else None
    ep = _watch.EPOCH
    if sd is None or ep is None or sd.stamp != ep.value or not sd.same(cir, Circuit):
        sd = direct_checked(cir, Circuit, NumericToolkit)
        if type(sd) is str:
            return _no(K[sd])
    else:
        sd.held += 1
    if sd.ent is None:
        return _no(K['kind'])
    out = _direct_c(sd, args, ep)
    if out is None:
        out = sd.run(cir, args)
    if key is not None:
        if len(held[0]) >= held[1]:
            held[0].clear()
        held[0][key] = out.copy()
    _PC[K['served']] += 1
    return out


def _direct_gate(cir, ac):
    """Why the direct pass is not taken whatever its program (`_SD`'s key),
    or None: the switches, the toolkit, the zero-source rule (and an 'ac'
    pass), the circuit's evaluation groups."""
    if not (ENABLED and SOURCE_DIRECT):
        return 'off'
    _Circuit, NumericToolkit = _SRC['t'] if _SRC else _src_types()
    if type(cir.toolkit) is not NumericToolkit:
        return 'toolkit'
    if not _hdl_batch.SKIP_ZERO_SOURCE or ac:
        return 'gate'
    if getattr(cir, '_eval_groups', None):
        return 'groups'
    return None


def direct_rechecked(cir):
    """The direct pass's program checked afresh where the C stepping loop
    finds its stamp no longer holding (`_tran_loop_c._sources`): the gates
    and the full check `source_direct` would make at its next call -- the
    program stamped, or None."""
    if _direct_gate(cir, False) is not None:
        return None
    Circuit, NumericToolkit = _SRC['t']
    sd = direct_checked(cir, Circuit, NumericToolkit)
    return None if type(sd) is str or sd.ent is None else sd


def direct_checked(cir, Circuit, NumericToolkit):
    """The direct pass's FULL CHECK (`source_direct`'s, where its stamp no
    longer holds -- and the C stepping loop's, `_tran_loop_c._sources`):
    the plan's, as `assemble_source` makes it, the program's facts again,
    then the stamp -- a program that cannot be (`ent` None) stamped as well:
    its decline is then this cheap.  The program (`_SourceDirect`), or why
    not (`_SD`'s key)."""
    before = _watch.now()
    plan = _plan_for(cir)
    sp = plan.methods.get('src:u')
    if sp is None:
        sp = plan.methods['src:u'] = _SourcePlan(cir, 'u')
    why = _source_unfit(cir, sp, 'u', Circuit)
    if why is not None:
        return why
    ## (the loop and its scatter, which the pass stands in for, as
    ## defined: not shadowed on the circuit nor replaced on its class)
    G = _genuine()
    cd, cc = cir.__dict__, type(cir)
    if ('_add_element_subvectors' in cd or '_scatter_1d' in cd
            or cc._add_element_subvectors is not G['loop']
            or cc._scatter_1d is not G['scatter']):
        return 'patched'
    sd = sp.direct
    if sd is None:
        sd = sp.direct = _SourceDirect.build(cir, sp, plan.n)
    if sd.ent is not None and not sd.check(NumericToolkit):
        return 'kind'
    sd.arm(cir, sp, Circuit, before)
    return sd


def _direct_c(sd, args, ep):
    """`sd.run(cir, args)`'s vector made by the C sources' table
    (`_tran_sources`, the pass's pinned twin) where the program's stamp
    holds -- `_SourceDirect.arm` watches what the table read: each source's
    element, its values and its time function's attributes -- the table
    checked once a stamp (`holds`), and a PWL's points, which no watcher
    sees, left to the Python.  Its count the pass's own (`u:called`), and
    no other: the table made and called quietly, so a watched run counts
    what an unwatched one does.  None: the Python's run."""
    an = args[2] if len(args) > 2 else None
    if (ep is None or sd.stamp < 0 or sd.stamp != ep.value
            or an not in _LAZY['gen']['cir'].timedomain_analyses):
        return None                     # paths: not a decline (the Python's run)
    from pycircuit.circuit import _tran_sources
    if sd.tab_at != sd.stamp:
        tab = sd.tab
        if not tab or not tab.holds():
            ## (a PWL's points, which no watcher sees: the Python's pass)
            from pycircuit.circuit import func
            tab = (None if any(type(e[0].__dict__.get('function')) is func.PWL for e in sd.ent)
                   else _tran_sources.table_for(sd, quiet=True))
        sd.tab, sd.tab_at = tab or False, sd.stamp
    tab = sd.tab
    if tab is False:
        return None                     # paths: not a decline (the Python's run)
    if tab._call(_tran_sources._CODES['SOURCES_U'], args[0] if args else 0.0, quiet=True) is None:
        return None                     # paths: not a decline (the Python's run)
    _PC['u:called'] += len(sd.ent)
    return tab.out[:tab.n].copy()


@contextlib.contextmanager
def source_memo(cir):
    """THE SOURCES OF ONE SOLVE (roadmap 198): while it is open,
    `source_direct` keeps each vector it makes for `cir`, by time and
    analysis, and hands a copy of it for that time asked again -- a PSS's
    walks traverse one grid, every stage time once a walk (a Howland
    testbench's Radau PSS: 28 800 vectors for 9 600 times; 8.7 -> 8.2 s).
    The values are the program's -- each source's parameter plus its time
    function's `f(t)` -- so the opener vouches that neither moves while it
    is open: one solve, no parameter written and no time function replaced
    in it (a sweep writes between its solves, which drop the memo).  Up to
    `SOURCE_MEMO_BYTES` of vectors kept, then begun again; nested, the
    outer one serves."""
    k = id(cir)
    if k in _MEMO:
        yield
        return
    _MEMO[k] = [{}, max(64, SOURCE_MEMO_BYTES // (8 * max(int(getattr(cir, 'n', 1)), 1)))]
    try:
        yield
    finally:
        _MEMO.pop(k, None)


class _SourceDirect:
    """`source_direct`'s program for one source plan: per source its element,
    its parameter's key and its class's `function` descriptor, its rows --
    and what a full check read, stamped; the circuit's current source banks
    with their rows (`banks`: `(bank, ia, ib)`), their sources after the
    elements'."""

    __slots__ = ('arms', 'banks', 'dicts', 'els', 'ent', 'held', 'n', 'others', 'same_cls',
                 'stamp', 'tab', 'tab_at', 'types')

    @classmethod
    def build(cls, cir, sp, n):
        """The program -- its `ent` None where an element the plan calls is
        not a VS- or IS-family source as the library defines it (its `u` the
        family's own, its time function the family's descriptor, its rows
        the ones that `u`'s values fill, within the vector)."""
        G = _genuine()
        self = cls()
        self.n, self.arms, self.held, self.stamp = n, 0, 0, -1
        self.els = self.dicts = self.types = self.same_cls = self.others = self.banks = ()
        self.ent = None
        ## (the C sources' table and the stamp it was checked at: `_direct_c`)
        self.tab, self.tab_at = None, -2
        ent = []
        for el, idx in sp.call:
            fn = type(el).u
            if fn is G['VS.u']:
                key, desc, size = 'v', G['VS.function'], 3
            elif fn is G['IS.u']:
                key, desc, size = 'i', G['IS.function'], 2
            else:
                return self
            if idx is None:
                return self
            rows = tuple(int(k) for k in idx)
            if len(rows) != size or not all(0 <= k < n for k in rows):
                return self
            ent.append((el, key, desc, rows))
        banks = tuple(_bulk.of(cir, 'u'))
        for _bk, ia, ib in banks:
            if ia.size and not (0 <= min(int(ia.min()), int(ib.min()))
                                and max(int(ia.max()), int(ib.max())) < n):
                return self
        self.ent, self.banks = tuple(ent), banks
        return self

    def check(self, NumericToolkit):
        """The facts the program rests on that live in instance dicts: each
        source's parameters `ParameterDict`'s own, its key a parameter and no
        attribute of its own, its toolkit numeric with the backend's `array`
        (what makes `u`'s values float64), its class's `function` the
        family's descriptor -- and `ParameterDict`'s lookup as defined."""
        G = _genuine()
        PD = G['PD']
        if PD.__getattr__ is not G['PD.getattr']:
            return False
        arr = G['array']
        for el, key, desc, _rows in self.ent:
            d = el.__dict__
            ip = d.get('iparv')
            tk = d.get('toolkit')
            if (type(ip) is not PD or key not in ip._parameters or key in ip.__dict__
                    or key in PD.__dict__ or type(tk) is not NumericToolkit
                    or tk.array is not arr or type(el).function is not desc):
                return False
        return True

    def arm(self, cir, sp, Circuit, before):
        """Stamp what the full check read (`_watch.arm`): the circuit's dict,
        its elements dict and node map, the sources' dicts and their
        parameter dicts, the zero classes' generated-function dicts, the
        batch module's switch; keep what no watcher sees for `same`.  The
        other elements' dicts are not watched -- a limiter writes its state
        into its element's every iteration (`Diode`), and its stamp would
        never hold -- only an instance `u` of theirs matters, looked for on
        every call (`others`)."""
        ent = self.ent or ()
        self.els, self.dicts, self.types = sp.els, sp.dicts, sp.types
        src = {id(e[0]) for e in ent}
        self.others = tuple(d for el, d in zip(sp.els, sp.dicts) if id(el) not in src)
        G = _genuine()
        self.same_cls = ((Circuit, 'u', sp.default_fn),
                         (type(cir), '_add_element_subvectors', G['loop']),
                         (type(cir), '_scatter_1d', G['scatter'])) + tuple(
            (c, 'u', fn) for c, fn in sp.fns) + tuple(
            (type(el), 'function', desc) for el, _k, desc, _r in ent)
        self.arms, self.held = _watch.counted(self.arms, self.held), 0
        if self.arms > _watch.MAX_ARMS:
            self.stamp = -1
            return
        dicts = [cir.__dict__, cir.elements, cir._map_indices_1d, _hdl_batch.__dict__]
        for el, _k, _d, _r in ent:
            d = el.__dict__
            ip = d['iparv']
            dicts += [d, ip.__dict__, ip._parameters, d['toolkit'].__dict__]
            ## (what the C sources' table read too -- the values, the time
            ## function's attributes -- which the pass reads afresh each call)
            dicts.append(ip._values)
            fn = d.get('function')
            if fn is not None:
                dicts.append(fn.__dict__)
        self.tab_at = -2
        for c in sp.zero_classes:
            info = c._hdl_info
            dicts += [info, info['funcs']]
        self.stamp = _watch.arm(dicts, before)

    def same(self, cir, Circuit):
        """What no dict watcher sees, as the stamped check left it: the
        elements' `__dict__` objects and types, the classes' `u` and
        `function`, `ParameterDict`'s lookup, the vector's length."""
        if (tuple(map(_GETDICT, self.els)) != self.dicts
                or tuple(map(type, self.els)) != self.types or cir.n != self.n
                or any(map(operator.contains, self.others, itertools.repeat('u')))):
            return False
        for c, name, f in self.same_cls:
            if getattr(c, name) is not f:
                return False
        G = _LAZY['gen']
        PD = G['PD']
        pdd = PD.__dict__
        return PD.__getattr__ is G['PD.getattr'] and 'v' not in pdd and 'i' not in pdd

    def run(self, cir, args):
        """The pass: each source's value as its `u` makes it, then the
        loop's bincount -- every bin from +0.0, each contribution added in
        element order (a VS's two +0.0 contributions leave every bin as it
        is: a bin started at +0.0 never holds -0.0) -- in Python floats where
        every value is Python's or numpy's float; else the arrays `u` makes,
        through the loop's own scatter."""
        t = args[0] if args else 0.0
        an = args[2] if len(args) > 2 else None
        n, ent = self.n, self.ent
        if an not in _LAZY['gen']['cir'].timedomain_analyses:
            ## (`u`'s integer zeros: +0.0 in every bin; a bank puts nothing)
            _PC['u:called'] += len(ent)
            return np.zeros(n)
        vals = []
        out = [0.0] * n
        floats = True
        for el, key, _desc, rows in ent:
            d = el.__dict__
            fn = d.get('function')
            if fn is None:
                fn = el.function
            a = d['iparv']._values[key]
            b = fn.f(t)
            ## (the value as `u` makes it: in Python floats where neither
            ## operand can make numpy's add warn -- both within 1e300 -- else
            ## that add, its warnings from `u`'s own line: `_added`)
            ta, tb = type(a), type(b)
            if ((ta is float or ta is _F64 or ta is int) and -_BIG < a < _BIG
                    and (tb is float or tb is _F64 or tb is int) and -_BIG < b < _BIG
                    and (ta is not int or tb is not int)):
                v = float(a) + float(b)
            else:
                v = _added(a, b, key)
            vals.append(v)
            if floats:
                tv = type(v)
                if tv is not float and tv is not _F64:
                    floats = False
                    continue
                v = float(v)
                if key == 'v':
                    out[rows[2]] += -v
                else:
                    out[rows[0]] += v
                    out[rows[1]] += -v
        _PC['u:called'] += len(ent)
        if not floats:
            return self._arrays(cir, vals, t, an)
        out = np.array(out)
        ## (the banks' sources after the elements', each entry added in
        ## order onto the bins as they stand -- the C table's sum)
        for bk, ia, ib in self.banks:
            rows, v = _bulk.source_entries(bk, ia, ib, t, an)
            np.add.at(out, rows, v)
        return out

    def _arrays(self, cir, vals, t, an):
        """A value not a float: the arrays each `u` returns for it and the
        loop's scatter -- the loop's own answer, the banks' after it."""
        pending_idx, pending_val = [], []
        for (el, key, _desc, rows), v in zip(self.ent, vals):
            tk = el.__dict__['toolkit']
            rhs = tk.array([0, 0, -v]) if key == 'v' else tk.array([v, -v])
            pending_idx.append(np.array(rows, dtype=int))
            pending_val.append(np.asarray(rhs).ravel())
        for bk, ia, ib in self.banks:
            rows, v = _bulk.source_entries(bk, ia, ib, t, an)
            pending_idx.append(rows)
            pending_val.append(v)
        n = self.n
        if not pending_idx:
            return cir.toolkit.zeros(n)
        return cir._scatter_1d(cir.toolkit.zeros(n), pending_idx, pending_val, n)


_F64 = np.float64
_BIG = 1e300
_LAZY = {}


def _genuine():
    """What the direct pass stands in for, as defined -- captured once, at
    its first use (the other fast paths' rule): `VS.u`, `IS.u` and their
    classes' `function` descriptors, the loop and its scatter
    (`SubCircuit._add_element_subvectors`, `_scatter_1d`), `ParameterDict`
    and its lookup, the numeric backend's `array`, the circuit module (its
    `timedomain_analyses`)."""
    G = _LAZY.get('gen')
    if G is None:
        from pycircuit.circuit import _numeric
        from pycircuit.circuit import circuit as cm
        from pycircuit.circuit.elements import IS, VS
        from pycircuit.utilities.param import ParameterDict
        G = _LAZY['gen'] = {
            'VS.u': VS.u, 'IS.u': IS.u,
            'VS.function': VS.__dict__['function'], 'IS.function': IS.__dict__['function'],
            'loop': cm.SubCircuit._add_element_subvectors,
            'scatter': cm.SubCircuit._scatter_1d,
            'PD': ParameterDict, 'PD.getattr': ParameterDict.__getattr__,
            'array': _numeric.array, 'cir': cm, 'VS': VS, 'IS': IS}
    return G


def _added(a, b, key):
    """`a + b` as `VS.u` (key 'v') or `IS.u` ('i') makes it -- the value
    and its type -- where numpy may warn about it: its warnings re-emitted
    from `u`'s own line, with that module's registry, as numpy emits them
    there (a raise, a call or a print in numpy's error state happens here as
    it would there)."""
    import warnings
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter('always')
        v = a + b
    if W:
        fname, line, mod = _u_add_site(key)
        for w in W:
            warnings.warn_explicit(w.message, w.category, fname, line, module=mod.__name__,
                                   registry=mod.__dict__.setdefault('__warningregistry__', {}),
                                   module_globals=mod.__dict__)
    return v


def _u_add_site(key):
    """`(filename, line, module)` of the add in `VS.u` ('v') or `IS.u`
    ('i') -- read from their source once (the pinned pair of the sources
    and their direct pass fails where `u` changes)."""
    site = _LAZY.get('site:' + key)
    if site is None:
        import inspect
        import sys
        G = _genuine()
        fn = G['VS.u'] if key == 'v' else G['IS.u']
        text = f'self.iparv.{key} + self.function.f(t)'
        lines, start = inspect.getsourcelines(fn)
        hits = [start + k for k, ln in enumerate(lines) if text in ln]
        if len(hits) != 1:
            raise RuntimeError(f'{fn.__qualname__}: its add ({text!r}) not found once')
        site = _LAZY['site:' + key] = (fn.__code__.co_filename, hits[0],
                                       sys.modules[fn.__module__])
    return site


def assemble_source(cir, m, args):
    """`m` ('u' or 'dudt', no x, no dtype) through the plan, or None for
    the legacy loop (`SubCircuit._add_element_subvectors`)."""
    Circuit, NumericToolkit = _SRC['t'] if _SRC else _src_types()
    K = _SK[m]
    if not (ENABLED and SOURCE_PLAN):
        return _no(K['off'])
    tk = cir.toolkit
    if type(tk) is not NumericToolkit:
        return _no(K['toolkit'])
    if not _hdl_batch.SKIP_ZERO_SOURCE or (len(args) >= 3 and args[2] == 'ac'):
        return _no(K['gate'])
    if getattr(cir, '_eval_groups', None):
        return _no(K['groups'])
    plan = _plan_for(cir)
    sp = plan.methods.get('src:' + m)
    if sp is None:
        sp = plan.methods['src:' + m] = _SourcePlan(cir, m)
    why = _source_unfit(cir, sp, m, Circuit)
    if why is not None:
        return _no(K[why])
    _PC[K['served']] += 1
    n = plan.n
    lhs = tk.zeros(n)
    pending_idx, pending_val = [], []
    for el, indices in sp.call:
        rhs = getattr(el, m)(*args)
        if indices is None:
            continue
        pending_idx.append(indices)
        pending_val.append(np.asarray(rhs).ravel())
    _paths.COUNTS[m + ':called'] += len(pending_val)
    ## (the current source banks' sources after the elements: `_bulk`)
    for bk, ia, ib in _bulk.of(cir, m):
        got = _bulk.source_entries(bk, ia, ib, args[0], args[2] if len(args) > 2 else None,
                                   m == 'dudt')
        if got is not None:
            pending_idx.append(got[0])
            pending_val.append(got[1])
    if pending_idx:
        lhs = cir._scatter_1d(lhs, pending_idx, pending_val, n)
    return lhs


def _legacy_matrix(cir, m, x, args, mp, got):
    """A non-real stamp from a non-constant element: the legacy pending lists,
    the constant elements re-called (they are pure), the non-constant ones'
    values reused -- never called twice."""
    computed = {a: rhs for a, b, rhs in got}
    by_inst = {inst: a for inst, el, nm, a, b in _every_call(mp)}
    idxmap = cir._map_indices_2d
    pending_rc, pending_val = [], []
    for inst, el in cir.elements.items():
        rc = idxmap.get(inst)
        if rc is None:
            continue
        a = by_inst.get(inst)
        rhs = (computed[a] if a is not None and a in computed
               else getattr(el, m)(x[cir.elementnodemap[inst]], *args))
        pending_rc.append(rc)
        pending_val.append(np.asarray(rhs).ravel())
    for bk, ia, ib in _bulk.of(cir, m):
        b_rows, b_cols, b_vals = _bulk.matrix_entries(bk, ia, ib)
        pending_rc.append((b_rows, b_cols))
        pending_val.append(b_vals)
    n = cir.n
    return cir._scatter_2d(cir.toolkit.zeros((n, n)), pending_rc, pending_val,
                           n)


def _legacy_vector(cir, v, x, args, vp, got):
    """The vector pass's fallback, as `_legacy_matrix`."""
    computed = {a: rhs for a, b, rhs in got}
    by_inst = {inst: a for inst, el, nm, a, b in _every_call(vp)}
    idxmap = cir._map_indices_1d
    pending_idx, pending_val = [], []
    for inst, el in cir.elements.items():
        ind = idxmap.get(inst)
        if ind is None:
            continue
        a = by_inst.get(inst)
        rhs = (computed[a] if a is not None and a in computed
               else getattr(el, v)(x[cir.elementnodemap[inst]], *args))
        pending_idx.append(ind)
        pending_val.append(np.asarray(rhs).ravel())
    for bk, ia, ib in _bulk.of(cir, v):
        b_idx, b_vals = _bulk.vector_entries(bk, ia, ib, x)
        pending_idx.append(b_idx)
        pending_val.append(b_vals)
    n = cir.n
    return cir._scatter_1d(cir.toolkit.zeros(n), pending_idx, pending_val, n)
