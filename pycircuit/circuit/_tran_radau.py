"""The coupled Radau IIA(3) stages: the full and the transformed Newton.  A
theme of `Transient` (see `transient.py`).
"""

import math
import os
import weakref

import numpy as np

from pycircuit.circuit import (
    _evalhint,
    _paths,
    _tran_core,
    _tran_radau_c,
    _tran_radau_tc,
    _watch,
)
from pycircuit.circuit import pcnr as _pcnr
from pycircuit.circuit._limiting import (
    limit_sync,
    limiter_snapshot,
    state_restore,
    stateful_limiters,
)
from pycircuit.circuit._tran_newton import _EarlyAbort
from pycircuit.circuit.analysis import (
    NoConvergenceError,
    jacobian_structure,
    remove_row_col,
)
from pycircuit.circuit.simwarnings import (
    UsageWarning,
    warn,
)
from pycircuit.circuit.toolkit import NumericToolkit

#: the transform's frozen factors made once a step (`_radau_frozen`, speed
#: round 10, B3.1); env `PYCIRCUIT_RADAU_FROZEN=0` makes them every iteration
RADAU_FROZEN = os.environ.get('PYCIRCUIT_RADAU_FROZEN', '1') != '0'
#: the transform's complex factor on the analysis solver's structural pattern
#: where it chose `StructuralKLU` (`_radau_frozen`, roadmap 259): one analysis
#: a run, refactors after, where a pattern of nonzeros changed as a device's
#: entries turned exactly zero -- an analysis and a fresh factor each (gm19
#: under Radau 6.6 % and 4.3 % of the solve).  Measured at its gate: gm19's
#: Radau solve 3.14 -> 2.74 s (1.146x), rich3 1.19x, arom 1.12x, the 27 gold
#: decks' Radau summed 1.03x, each deck's error within its tolerance nudges'
#: spread -- a round-off change (another ordering); env
#: `PYCIRCUIT_RADAU_STRUCTURAL=0` keeps the patterns of nonzeros
STRUCTURAL = os.environ.get('PYCIRCUIT_RADAU_STRUCTURAL', '1') != '0'
#: the stages' readers' passes in one core call a stage (`_stage_end_passes`,
#: speed round 10, B3.2); env `PYCIRCUIT_STAGE_FUSE=0` leaves each reader its
#: own evaluation
STAGE_FUSE = os.environ.get('PYCIRCUIT_STAGE_FUSE', '1') != '0'
#: a plain run's coupled stage block on a StructuralKLU from
#: `linearsolver.MIN_N_FOR_SPARSE` unknowns (`_run_stage_klu`, roadmap 202);
#: env `PYCIRCUIT_RADAU_KLU=0` leaves it to numpy's dense solve
RADAU_KLU = os.environ.get('PYCIRCUIT_RADAU_KLU', '1') != '0'
#: numpy's solve as imported: a caller's stand-in takes the per-iteration path
_NP_SOLVE = np.linalg.solve
#: radau5's embedded weights (`_radau_error_estimate`'s ``dd1, dd2, dd3``)
_DD = (-(13.0 + 7.0 * math.sqrt(6.0)) / 3.0, (-13.0 + 7.0 * math.sqrt(6.0)) / 3.0, -1.0 / 3.0)
_NOCONV = 'Radau IIA(3) transform (simplified Newton) did not converge'
_FROZEN = {}
#: the unknowns from which the error estimate's ``C F1`` (`_radau_error_
#: estimate`, `_radau_early_check`) sums C's pattern (`_c_times`) where the
#: run's core holds one, not numpy's dense matmul (roadmap 267): a long
#: 4 000-stage run 1.43x, its values moved ~1e-13 V at 2 000 stages with a
#: coupling capacitor at every one (1.6e-9 of the tolerance, the same steps);
#: every gold deck is under it, bit for bit as before
PATTERN_FROM = 1000


def _est_pattern(tr, n):
    """``(pat, rows, cols)``: the run's core's pattern (n x n flat positions,
    sorted: row-major) and its rows and columns where the estimate's product
    sums it (`PATTERN_FROM` unknowns or more, the core's pattern held), else
    None -- the rule loop.c's `est_pat` follows (`_tran_tcloop_c`,
    `_tran_stageloop_c`)."""
    if n < PATTERN_FROM or type(tr.toolkit) is not NumericToolkit:
        return None
    core = _tran_core.core_for(tr)
    if core is None or not core.npat:
        return None
    pat = core.arrays['pat']
    rows, cols = np.divmod(pat, n)
    return pat, rows, cols


def _c_times(C, F1, ep):
    """``C F1``: numpy's matmul, or with the pattern `ep` (`_est_pattern`)
    each row's pattern entries' products ``C[i, j] F1[j]`` added in the
    pattern's order to +0.0 -- `np.bincount`'s weighted sums are one
    sequential loop, loop.c's `tc_cmul` the same; an entry off the pattern is
    zero (the pattern holds every position a matrix pass writes), and a zero
    adds nothing to a sum of finite products."""
    if ep is None:
        return np.asarray(C @ F1)
    pat, rows, cols = ep
    return np.bincount(rows, weights=np.ravel(C)[pat] * F1[cols], minlength=F1.shape[0])


def _transform_rhs(F0, F1, F2, p):
    """The transform's right-hand sides ``-(P[k,0] F0 + P[k,1] F1 + P[k,2]
    F2)``, k = 0, 1 (`p` the six entries).  ONE PLACE for the per-iteration
    and the frozen solve.  Under numpy's errstate with overflow and invalid
    ignored: a residual too large for its quotients by the step (``P`` is
    of order ``1/h``) gives an infinite or NaN right-hand side, the update
    is then non-finite and `_RadauStages._transform_loop` stops at the next
    residual -- handled, so not numpy's warning to print (one leaked from
    here on rich3 under Radau, plan 261 L64)."""
    p00, p01, p02, p10, p11, p12 = p
    with np.errstate(over='ignore', invalid='ignore'):
        rhs0 = -(p00 * F0 + p01 * F1 + p02 * F2)
        rhs1 = -(p10 * F0 + p11 * F1 + p12 * F2)
    return rhs0, rhs1


def _transform_back(w0, w1, v):
    """``dY_i = V[i,0].real w0 + 2 Re(V[i,1] w1)``, concatenated (`v` the
    pairs ``(V[i,0].real, V[i,1])``): one place for both solves, as
    `_transform_rhs`."""
    dY = [a * w0 + 2.0 * np.real(b * w1) for a, b in v]
    return np.concatenate(dY)


#: (the analysis solver's StructuralKLU class, once imported: `real_solve`)
_SK = []


class _Packing:
    """The positions `_RadauStages._radau_frozen_packed` makes the frozen
    factors at, for a paged core, a reference row and the analysis solver's
    choice `sk` (None: not made yet): the StructuralKLU's structure, or the
    core's pattern reduced -- `rows`, `cols` column by column, rows
    ascending; `take` the reduced matrix's flat indices, `ftake` the full
    one's -- `ok` where every entry of the core's reduced pattern is among
    them (`C` and `G` zero off them: the factors are too)."""

    __slots__ = ('cols', 'core', 'ftake', 'iref', 'm', 'ok', 'rows', 'sk', 'take')

    def __init__(self, core, iref, sk):
        n = core.n
        m = n - 1
        self.core, self.iref, self.sk, self.m = core, iref, sk, m
        pat = np.asarray(core.arrays['pat'], dtype=np.int64)
        I, J = pat // n, pat % n
        keep = (I != iref) & (J != iref)
        ri = I[keep] - (I[keep] > iref)
        rj = J[keep] - (J[keep] > iref)
        red = ri * m + rj
        if sk is None:
            order = np.lexsort((ri, rj))
            rows, cols = ri[order], rj[order]
            self.ok = True
        else:
            take = np.asarray(sk.take, dtype=np.int64)
            rows, cols = take // m, take % m
            self.ok = bool(np.isin(red, take).all())
        self.rows, self.cols = rows, cols
        self.take = rows * m + cols
        self.ftake = (rows + (rows >= iref)) * n + (cols + (cols >= iref))


class _FrozenTransform:
    """One step's transform, frozen (`_RadauStages._radau_frozen`): its `P`
    entries, `V`'s, the real factor with its kept LU (or the analysis
    solver to call: `kept`, its StructuralKLU's numeric a refactor of `rf`
    one of these solves made) and the complex factor marshalled for its
    solver (or the per-call complex solve).  One an attempt."""

    __slots__ = ('__weakref__', 'cf', 'cs', 'kept', 'ls', 'lu', 'm', 'p', 'prep', 'rf', 'tk', 'v',
                 'zs')

    def real_solve(self, b0):
        """``((lam_0 / h) Cr + Gr)^{-1} b0``: the kept LU's for a finite
        right-hand side (numpy's solve, bit for bit), the analysis solver's
        otherwise -- on its StructuralKLU, the refactor of `rf` its last
        solve here made kept (`kept`: no fresh factor since): the same
        values on the same pivots, the same factors (`solve_kept`)."""
        if self.lu is not None and np.isfinite(b0).all():
            return self.lu.solve(b0)
        ls = self.ls
        sk = getattr(ls, '_choice', ls)
        if sk.__class__ is not _SK[0]:
            return np.asarray(ls.solve(self.rf, b0, self.tk), dtype=float)
        f0, r0 = sk.factors, sk.refactors
        x = (ls.solve_kept if self.kept else ls.solve)(self.rf, b0, self.tk)
        self.kept = sk.factors == f0 and (self.kept or sk.refactors == r0 + 1)
        return np.asarray(x, dtype=float)

    def solve(self, R3):
        """`_RadauStages._radau_transform_solve(R3, Cr, Gr, h)` against the
        frozen factors: its operations, in its order (the real solve
        `real_solve`)."""
        m = self.m
        R3 = np.asarray(R3, dtype=float)
        rhs0, rhs1 = _transform_rhs(R3[0:m], R3[m:2 * m], R3[2 * m:3 * m], self.p)
        w0 = self.real_solve(np.real(rhs0))
        if self.prep is not None:
            w1 = np.asarray(self.zs.solve_prepared(self.prep, rhs1), dtype=complex)
        else:
            w1 = np.asarray(self.cs(self.cf, rhs1), dtype=complex)
        return _transform_back(w0, w1, self.v)


def _same_matrix(a, b):
    """`a` and `b` the same matrix: one object, or equal entries of one
    shape."""
    return a is b or (np.shape(a) == np.shape(b) and _tran_core.pattern_equal(a, b))


def _lam_folds(lam):
    """Whether the transform's eigenvalues are ones whose quotients by a
    step in 1e-290..1e290 cannot raise a flag (`_radau_frozen`'s scalars,
    made outside numpy's errstate where the factors are made in C):
    `lam[0].real`, `lam[1].real` and `lam[1].imag` each of magnitude in
    1e-10..1e10 -- read once for each `lam`."""
    got = _FROZEN.get('lam')
    if got is None or got[0] is not lam:
        ok = all(1e-10 < abs(float(x)) < 1e10 for x in (lam[0].real, lam[1].real, lam[1].imag))
        got = _FROZEN['lam'] = (lam, ok)
    return got[1]


def _frozen_chain():
    """The transform's pieces as defined (`_paths.genuine`), read once; None
    while one is not."""
    if 'chain' not in _FROZEN:
        from pycircuit.circuit import _numeric
        from pycircuit.circuit.analysis import Analysis
        from pycircuit.circuit.linearsolver import (
            AutoSolver,
            ComplexKLUSolver,
            DenseSolver,
            StructuralKLU,
        )
        from pycircuit.circuit.toolkit import NumericToolkit
        R, L = 'pycircuit.circuit._tran_radau', 'pycircuit.circuit.linearsolver'
        own = ((_RadauStages._radau_transform_solve, '_RadauStages._radau_transform_solve', R),
               (_RadauStages._radau_complex_solve, '_RadauStages._radau_complex_solve', R),
               (_RadauStages._radau_transform_matrices,
                '_RadauStages._radau_transform_matrices', R),
               (Analysis._get_linearsolver, 'Analysis._get_linearsolver',
                'pycircuit.circuit.analysis'),
               (AutoSolver.solve, 'AutoSolver.solve', L),
               (AutoSolver._select, 'AutoSolver._select', L),
               (DenseSolver.solve, 'DenseSolver.solve', L),
               (_numeric.linearsolver, 'linearsolver', 'pycircuit.circuit._numeric'),
               (ComplexKLUSolver.solve, 'ComplexKLUSolver.solve', L),
               (ComplexKLUSolver.prepare, 'ComplexKLUSolver.prepare', L),
               (ComplexKLUSolver.solve_prepared, 'ComplexKLUSolver.solve_prepared', L),
               (ComplexKLUSolver.prepare_values, 'ComplexKLUSolver.prepare_values', L),
               (ComplexKLUSolver.prepare_structural, 'ComplexKLUSolver.prepare_structural', L),
               (ComplexKLUSolver.prepare_structural_values,
                'ComplexKLUSolver.prepare_structural_values', L),
               (ComplexKLUSolver.prepare_packed, 'ComplexKLUSolver.prepare_packed', L))
        if not all(_paths.genuine(*o) for o in own):
            return None
        _FROZEN['chain'] = tuple(o for o, _q, _m in own)
        _FROZEN['types'] = (ComplexKLUSolver, AutoSolver, DenseSolver, NumericToolkit, _numeric)
        _SK[:] = [StructuralKLU]
    return _FROZEN['chain']


#: the `_paths` counts of `_RadauStages._radau_early_check`'s checks and
#: aborts: the early abort's, and the stall check's (`_radau_stall_check`)
_EARLY_KEYS = ('radau.early:checks', 'radau.early:aborts')
_STALL_KEYS = ('radau.stall:checks', 'radau.stall:aborts')

#: THE STALL CHECK'S SIZE (`radau_stall_check='auto'`): from this many
#: unknowns the check at `STALL_CHECK_AUTO`, below it none.  Measured (plan
#: 261 L16): at size a stall's coupled Newton costs seconds (2 s at 3 974
#: unknowns, 10 s at 8 105) and the mesh's were all rejected after it -- a
#: 2-D mesh's Radau 1.45-1.63x; on the small gold decks it costs
#: milliseconds and keeps steps the check would turn away (todd3 1.2-1.7x
#: slower with the check on).
STALL_CHECK_FROM_N = 1024
STALL_CHECK_AUTO = 2.0


def stall_threshold(tr):
    """The stall check's threshold for `tr`'s run (`radau_stall_check`):
    'auto' -- `STALL_CHECK_AUTO` from `STALL_CHECK_FROM_N` unknowns, else
    0 (off) -- or the number asked for.  The Python's check and the C
    loop's (`_tran_tcloop_c._load_early`) both read it here."""
    th = tr.par.radau_stall_check
    if isinstance(th, str):
        return STALL_CHECK_AUTO if tr.cir.n >= STALL_CHECK_FROM_N else 0.0
    return float(th)


class _RadauArm:
    """The early abort armed for one adaptive Radau attempt
    (`Transient.radau_early_abort`; `_SteppingLoop.take` sets it as
    `tr._radau_arm`, `_rk_step_transformed` pops it): the threshold `th`,
    the stepping family `fam` (`_StageSteps`: its normalisation) and the
    point the attempt left, `x_last`, with its step `h`."""

    __slots__ = ('fam', 'h', 'th', 'x_last')

    def __init__(self, th, fam, x_last, h):
        self.th, self.fam, self.x_last, self.h = th, fam, x_last, h


class _RadauAbort(_EarlyAbort):
    """A Radau attempt abandoned at the transform's first iterate: its
    estimate there normalised as `judge` normalises it -- the RMS `err`, the
    worst unknown `worst` -- and the attempt's point and step (the arm's),
    what the family's rejection reads (`_StageSteps.reject_early`)."""

    def __init__(self, err, worst, x_last, h):
        Exception.__init__(self, err)
        self.err, self.worst, self.x_last, self.h = err, worst, x_last, h
        self.s = self.p = None


class _RadauStages:
    """The coupled Radau IIA(3) stages: the full and the transformed Newton.  A
    theme of `Transient` (see `transient.py`)."""

    def _coupled_stage_context(self, x0, t, provided_function):
        """What every Radau IIA(3) coupled step shares before its Newton:
        the tableau, the step, the stage times, the source, the reduced-vector
        map (the reference row dropped) and the entering charge."""
        from types import SimpleNamespace
        integ = self.base_integrator
        tk = self.toolkit
        iref = self.irefnode
        h = self._dt
        tn = t - h
        cvec = np.array(integ.C, dtype=float)
        arr = lambda v: tk.array(v, dtype=float)

        def red(v):
            return np.concatenate((np.asarray(v)[:iref],
                                   np.asarray(v)[iref + 1:]))
        _rec = self._memo_get(x0)
        if _rec is None or 'q' not in _rec:
            ## (the evaluate core's passes where it serves: speed round 9,
            ## stage 8 -- `_tran_core.passes`)
            P = _tran_core.passes(self, x0, 'q')
            qn = P['q'] if P is not None else arr(self.cir.q(x0, self.epar))
        else:
            qn = _rec['q']
        return SimpleNamespace(
            Amat=np.array(integ.A, dtype=float), h=h, tn=tn, iref=iref,
            arr=arr, red=red, src=self._stage_source(provided_function),
            qn=qn, m=red(qn).shape[0],
            tstage=[tn + cvec[i] * h for i in range(3)])

    def _coupled_stage_system(self, ctx, qi, Ki, Ci=None, Gi=None):
        """The coupled stage residual ``R_i = q(Y_i) - q(x_n) - h sum_j A_ij
        K_j`` (reduced) and, with `Ci`/`Gi`, its block Jacobian ``J[i][j] =
        delta_ij C_i + h A_ij G_j`` -- from per-stage lists, whatever
        linearisation produced them (limited device evaluations, PCNR's
        Schur-reduced conductance, ...)."""
        m, h, A, red = ctx.m, ctx.h, ctx.Amat, ctx.red
        R = np.empty(3 * m)
        Jbig = None if Ci is None else np.zeros((3 * m, 3 * m))
        for i in range(3):
            Fi = qi[i] - ctx.qn - h * sum(A[i, j] * Ki[j] for j in range(3))
            R[i * m:(i + 1) * m] = red(Fi)
            if Jbig is not None:
                for j in range(3):
                    if i == j:
                        blk = Ci[i] + h * A[i, j] * Gi[j]
                    else:
                        blk = h * A[i, j] * Gi[j]
                    (blk_r,) = remove_row_col((blk,), ctx.iref, self.toolkit)
                    Jbig[i * m:(i + 1) * m, j * m:(j + 1) * m] = \
                        np.asarray(blk_r)
        return R, Jbig

    def _rk_step_coupled_pcnr(self, x0, t, provided_function=None):
        """The coupled Radau IIA(3) step with PCNR as the limiting, IN EVERY
        STAGE, instead of per-device ``cir.limit``.

        Structurally identical to :meth:`_rk_step_coupled` -- the SAME coupled
        ``3m`` Newton on ``F_i = q(Y_i) - q(x_n) - h sum_j A_ij K_j`` -- but the
        stage residual current and Jacobian are the JUNCTION-CONTINUATION
        effective ones.  For each stage ``j`` an augmented system is built at the
        device limiting voltages ``v_lim[j]`` and Schur-reduced onto the MNA
        size, giving ``i_eff_j``/``G_eff_j`` (:func:`pcnr.schur_reduce`, with
        ``u_extra=0`` so it is the plain effective ``i``/``G``, the companion
        living in ``q`` and ``A`` as in the non-PCNR coupled step).  These
        replace ``cir.i``/``cir.G`` in the identical assembly, so
        ``K_j = -(i_eff_j + u(t_j))`` and ``J[i][j] = delta_ij C + h A_ij
        G_eff_j``.  The coupled solve delivers each stage's ``dx_MNA``; the
        limiting voltages advance by the paper's correct phase (``dx_lim`` from
        :func:`pcnr.dx_lim_of` on the coupled ``dx_MNA``, then
        :func:`pcnr.refine`), never by ``cir.limit``.

        At convergence ``v_lim`` equals the junction voltage, so
        ``i_eff``/``G_eff`` equal ``cir.i``/``cir.G`` and the accepted point is
        bit-identical to what device limiting reaches on a single-junction stage
        -- while PARALLEL junctions on one branch, which per-device limiting
        cannot resolve (they fight over the shared branch voltage, order-
        dependently), are limited JOINTLY here.  Same return and side-effect
        contract as :meth:`_rk_step_coupled`.
        """
        junctions = _pcnr.pcnr_devices(self.cir)
        ctx = self._coupled_stage_context(x0, t, provided_function)
        iref = ctx.iref
        arr, red, src, tstage, m = (ctx.arr, ctx.red, ctx.src, ctx.tstage,
                                    ctx.m)
        epar = self.epar
        tk = self.toolkit
        xn = x0

        ## Stage values and their PCNR limiting voltages.  `v_lim[j]` is the
        ## per-stage state that stands in for each device's internal `_vlim`;
        ## seeded (and limited) from the stage guess, exactly like the DC and
        ## single-stage paths.
        ## STAGE PREDICTOR -- and here it seeds the LIMITING too: `v_lim_init`
        ## reads the stage guess, and limiting the seed is what fixed PCNR's
        ## one documented failure (`pcnr.py`), so a seed nearer the answer is
        ## the same medicine.
        Y = self._pred_stages(xn, tstage)
        v_lim = [_pcnr.v_lim_init(junctions, Y[j]) for j in range(3)]
        reltol = self.par.reltol
        abstol = float(self.par.vabstol)
        maxit = int(self.par.maxiter)
        converged = False
        for _ in range(maxit):
            qi, Ki, Ci, Geff, glim = [], [], [], [], []
            for j in range(3):
                qi.append(arr(self.cir.q(Y[j], epar)))
                Ci.append(arr(self.cir.C(Y[j], epar)))
                ## EFFECTIVE i/G at the stage's limiting voltages: the augmented
                ## junction system Schur-reduced onto the MNA size.  With
                ## `u_extra=0`/`J_extra=0` these are the plain effective `i`/`G`
                ## (the companion stays in q and A, not folded in as a DC-flow
                ## source the way the sequential DIRK stage PCNR does it).
                g_mna, g_lim, J_mm, _J_ml, _J_lm, didv = _pcnr.augmented_system(
                    self.cir, Y[j], v_lim[j], junctions, epar,
                    u_extra=0.0, dense_blocks=False, J_extra=0.0)
                ## ⚠ THE RESIDUAL CURRENT IS `g_mna`, NOT the Schur RHS
                ## `f_eff`.  `augmented_system` STAMPS the junction current at
                ## `v_lim` into `g_mna` (via `dev.stamp`), so `g_mna` is the
                ## PHYSICAL MNA current with junctions at `v_lim` -- exactly
                ## `cir.i` once `v_lim` == the branch voltage.  `f_eff =
                ## g_mna - J_ml g_lim` folds the junction current into the
                ## Newton-STEP right-hand side instead, where it VANISHES as
                ## `g_lim -> 0`; using it as the residual drops the junction
                ## current at convergence and converges the coupled Newton to a
                ## neighbouring, wrong root.  Only `G_eff = J_eff` (the
                ## Schur-reduced Jacobian) is taken here; the junction is
                ## eliminated from the step by the correct phase (`dx_lim_of` +
                ## `refine`) below.
                ## History: `doc/transient_history.md`, `Transient._rk_step_coupled_pcnr`.
                _f_eff, G_eff = _pcnr.schur_reduce(
                    g_mna, g_lim, J_mm, junctions=junctions, didv=didv)
                Ki.append(-(np.asarray(g_mna, dtype=float) + src(tstage[j])))
                Geff.append(np.asarray(G_eff, dtype=float))
                glim.append(g_lim)
            ## residual blocks (reduced) and dense 3m x 3m Jacobian -- identical
            ## to _rk_step_coupled with i_eff/G_eff in place of cir.i/cir.G.
            R, Jbig = self._coupled_stage_system(ctx, qi, Ki, Ci, Geff)
            dY = np.linalg.solve(Jbig, -R)
            scale = 0.0
            lim_ok = True
            for i in range(3):
                di = dY[i * m:(i + 1) * m]
                di_full = np.asarray(tk.insert(di, iref, 0.0))
                ## The correct phase: dx_lim from THIS stage's g_lim and the
                ## coupled dx_MNA, then each device limits only its own probes
                ## (refine).  No `cir.limit` anywhere -- PCNR IS the limiting.
                dx_lim = _pcnr.dx_lim_of(junctions, glim[i], di_full)
                Y_prev = Y[i]
                v_new = _pcnr.refine(junctions, v_lim[i], v_lim[i] + dx_lim,
                                     epar, x_old=Y_prev)
                if not _pcnr.lim_converged(glim[i], v_new, reltol,
                                           self.par.vabstol):
                    lim_ok = False
                Y[i] = Y_prev + di_full
                v_lim[i] = v_new
                scale = max(scale, np.max(np.abs(di)))
            ynorm = max(np.max(np.abs(red(Y[i]))) for i in range(3))
            if lim_ok and scale <= reltol * ynorm + abstol:
                converged = True
                break
        if not converged:
            ## ⚠ THERE IS DELIBERATELY NO CONTINUATION LADDER HERE.  The step
            ## instead FALLS BACK to the device-limiting coupled solve (see the
            ## caller, `_rk_step_coupled`), which carries one.
            ##
            ## No circuit is known where PCNR fails at a normal iteration
            ## budget, and a transient suppresses its failure mode structurally
            ## -- PCNR fails on a far-off INITIAL GUESS, and every step here
            ## starts from the last accepted state.  The design a ladder would
            ## take, and the failure signature that would justify building it,
            ## are in the history.  ⚠ Do NOT validate a candidate by starving
            ## `maxiter`: a ladder must end with a PURE solve of the original
            ## system, so a starved budget defeats the final rung whatever the
            ## deformation.
            ## History: `doc/transient_history.md`, `Transient._rk_step_coupled_pcnr`.
            raise NoConvergenceError(
                'Radau IIA(3) coupled PCNR stage Newton did not converge')

        ## SYNC each device's internal `_vlim` to the converged solution: PCNR
        ## never called `cir.limit`, so the epilogue's `i`/`G` at the step
        ## end (`_iq`, the returned J) would otherwise linearise at a stale
        ## `_vlim`.  The step end is the last stage, and `limit_sync` puts
        ## the state exactly there (see _rk_stage_pcnr); the chain of
        ## `limit(Y[j], Y[j])` it replaces reached it only while consecutive
        ## stages were close (its first syncs landed up to 25 mV short).
        limit_sync(self.cir, Y[-1], epar)
        return self._finish_radau(ctx, x0, t, provided_function, Y)

    def _stage_limiter_states(self, Y, lims, epar):
        """Each coupled stage's own limiting state, `S[j]` (None per stage
        without stateful limiters): the step's entering state synced to the
        stage's seed `Y[j]`.  The full and the simplified (transformed)
        coupled Newton's one set-up (written out in each until 2026-10-01,
        the review's O13); why each stage owns one is at
        `_coupled_stage_solver`."""
        if not lims:
            return [None] * 3
        S0 = limiter_snapshot(lims)
        S = []
        for j in range(3):
            state_restore(S0)
            self.cir.limit(Y[j], Y[j], epar)
            S.append(limiter_snapshot(lims))
        return S

    def _stages_converged(self, Y, S, lims, scale, reltol, abstol, red):
        """The coupled Newton's convergence test: the largest stage update
        `scale` within `reltol` of the largest reduced stage (`red`) plus
        `abstol`, AND every stateful limiter at rest (`_limiters_at_rest`):
        a small step is not a converged one while a limiter still holds a
        stage short of its node voltage."""
        ynorm = max(np.max(np.abs(red(Y[i]))) for i in range(3))
        return scale <= reltol * ynorm + abstol and (
            not lims or self._limiters_at_rest(Y, S, lims))

    def _limiters_at_rest(self, Y, S, lims):
        """Whether every stage's device current, read at the limiting state
        its Newton solved with (`S[j]`), is the device's EXACT current at
        `Y[j]` (`limit_sync`) -- within `reltol` and `iabstol`.

        ⚠ A SMALL STEP IS NOT CONVERGENCE WHILE A LIMITER IS CLAMPING.  A
        `Diode` reads its current as the tangent at `_vlim`; clamped far
        below the node voltage, that tangent carries almost nothing, and
        the Newton's next step is tiny because the diode is effectively
        OFF.  Measured with per-stage states and the step test alone: a
        diode driven through 1 ohm came back at 6.18 V on a 50 us step (the
        whole source voltage), "converged" after two iterations.  The
        coupled Newton tests the step alone, so it asks the limiters.  Each
        stage's state is put back.

        (This said the ordinary Newton was saved by its residual test,
        `conv_f`.  It was not: `F` is read with the junction at `_vlim`
        too, and KCL can hold there -- a 5 V clamp with a parallel 1 k
        returned the bare divider's 2.5 V, both tests met (D-b,
        2026-10-15).  The ordinary Newtons now refuse an iteration on which
        a stateful limiter limited, SPICE's noncon: `_limiting.NONCON`.)"""
        epar = self.epar
        reltol = float(self.par.reltol)
        iabstol = float(self.par.iabstol)
        at_rest = True
        for j in range(3):
            state_restore(S[j])
            i_state = np.asarray(self.cir.i(Y[j], epar), dtype=float)
            limit_sync(self.cir, Y[j], epar, lims)
            i_exact = np.asarray(self.cir.i(Y[j], epar), dtype=float)
            state_restore(S[j])
            if np.any(np.abs(i_state - i_exact) > reltol * np.abs(i_exact) + iabstol):
                at_rest = False
        return at_rest

    def _run_stage_klu(self):
        """A plain run's coupled stage block solver (`_open_run`): where the
        tableau is fully implicit, on the numeric toolkit, with no
        `linearsolver=` given and from `MIN_N_FOR_SPARSE` block unknowns, a
        StructuralKLU on the circuit's structural pattern tiled over the
        stage blocks -- the shooting walk's (`_InnerTransient._step_klu`) --
        made once per topology and size (`_stage_klu_run`), set as
        `_stage_klu`, which the C stage Newton and the Python's solve on; a
        caller's own `_stage_klu` (a PSS's) is never replaced.  As the
        analysis' sparse solver from 250 unknowns (Andreas, 2026-10-02), the
        answers move against the dense LU's: ~1e-8 V on a 3.3 V testbench
        over four periods, the circuit's conditioning amplifying the other
        rounding -- Andreas: "Build, default on" (roadmap 202)."""
        from pycircuit.circuit.linearsolver import MIN_N_FOR_SPARSE, StructuralKLU
        td = self.__dict__
        cur, run = td.get('_stage_klu'), td.get('_stage_klu_run')
        if cur is not None and (run is None or cur is not run[2]):
            return
        integ = self.base_integrator
        m = self.cir.n - 1
        s = len(getattr(integ, 'A', ()))
        klu = None
        if (RADAU_KLU and m > 0 and s >= 2
                and getattr(integ, 'is_fully_implicit', lambda: False)()
                and isinstance(self.toolkit, NumericToolkit)
                and getattr(self.par, 'linearsolver', None) is None
                and s * m >= MIN_N_FOR_SPARSE):
            nodemap = self.cir.elementnodemap
            if run is not None and run[0] is nodemap and run[1] == (s, m):
                klu = run[2]
            else:
                st = jacobian_structure(self.cir, self.irefnode)
                if st is not None and st[0] == m:
                    _m, r, c = st
                    rows = np.concatenate([r + i * m for j in range(s) for i in range(s)])
                    cols = np.concatenate([c + j * m for j in range(s) for i in range(s)])
                    order = np.lexsort((rows, cols))
                    ref = weakref.ref(self)
                    try:
                        klu = StructuralKLU(s * m, rows[order], cols[order],
                                            fallback=lambda: ref()._get_linearsolver())
                    except ImportError:
                        klu = None
                td['_stage_klu_run'] = (nodemap, (s, m), klu)
        if klu is None:
            td.pop('_stage_klu', None)
        else:
            td['_stage_klu'] = klu

    def _coupled_stage_solver(self, x0, t, provided_function):
        """The dense coupled step's Newton and residual for the step
        entering at `x0`: ``(ctx, stage_newton, block_residual, seed0)``.
        `_rk_step_coupled` solves with them; the PCNR and transform paths
        build them only once the branch screen fires, to confirm a second
        root of the SAME step equation (its roots do not depend on which
        Newton found the first)."""
        ctx = self._coupled_stage_context(x0, t, provided_function)
        Amat, h, iref = ctx.Amat, ctx.h, ctx.iref
        arr, red, src, qn, tstage, m = (ctx.arr, ctx.red, ctx.src, ctx.qn,
                                        ctx.tstage, ctx.m)
        epar = self.epar
        tk = self.toolkit
        xn = x0

        ## Stage values, initialised at the previous solution.  Solved in the
        ## reference-removed space of dimension m = n-1 per stage; the coupled
        ## system is 3m.  Newton to the transient tolerances.
        reltol = self.par.reltol
        abstol = float(self.par.vabstol)
        maxit = int(self.par.maxiter)
        ## (the run's, as `_newton` reads them: `_begin_run` makes them --
        ## a walk of the circuit's elements, 45 us a step on a Howland
        ## testbench, roadmap 198)
        lims = self.__dict__.get('_stateful_lims')
        if lims is None:
            lims = self._stateful_lims = stateful_limiters(self.cir)
        ## (a bypassed device returns its last evaluation for a NEARBY point,
        ## so its values depend on history: no memo then)
        _nobypass = float(getattr(epar, 'bypasstol', -1.0) or -1.0) < 0.0
        stage_klu = self.__dict__.get('_stage_klu')

        def _stage_newton(seed, gshunt=0.0, damped=False):
            """The coupled `3m` Newton, optionally with a node-to-ground shunt.

            ⚠ THE SHUNT ENTERS AS A CONDUCTANCE IN THE DEVICE CURRENT, not as
            `F + g x` on the residual.  This residual is in CHARGE units
            (`q - q_n - h sum A K`) and its Jacobian is `C + h A G`, so adding a
            conductance straight to either is dimensionally wrong -- `g` has to
            arrive where `G` does.  Adding it to `i` and to `G` is also what
            makes the deformed problem a real circuit (every node shunted to
            ground by `g`), so the ladder tracks a physical branch.
            """
            if not gshunt and not damped:
                ## (the undamped Newton in one C call where it serves, the
                ## memo left as below: `_tran_radau_c`, speed round 9, B2;
                ## None -- declined or handed back, nothing left behind)
                Yc = _tran_radau_c.solve(self, ctx, seed, src, provided_function, lims,
                                         _nobypass, reltol, abstol, maxit)
                if Yc is not None:
                    return Yc
            Y = [np.array(y, dtype=float) for y in seed]
            ## ⚠ EACH STAGE OWNS ITS LIMITING STATE.  The three stages are
            ## solved SIMULTANEOUSLY, and a stateful limiter (`Diode`) keeps
            ## ONE `_vlim`, which its `i` / `G` read.  Shared, each stage was
            ## limited and re-synced against ANOTHER stage's state, and the
            ## three states could settle into a cycle with none of them on its
            ## stage: a diode driven to 0.85 V came out 1.05e-4 V off the
            ## exact solution at 2.5 us steps, and 0.87 V off (1.67 V where
            ## 0.80 V is right) on the first 25 us step.  So each stage keeps
            ## its own (`S[j]`), swapped in before it is read or limited --
            ## the sequential DIRK's Newton per stage, which met the exact
            ## solution to 5.6e-16 on the same circuit.  Each starts from the
            ## step's entering state, synced to its seed.
            S = self._stage_limiter_states(Y, lims, epar)

            def assemble(Y, S):
                """Residual and block Jacobian at the stage vector `Y`, each
                stage read at its own limiting state `S[j]`."""
                qi, Ki, Ci, Gi = [], [], [], []
                for j in range(3):
                    if S[j] is not None:
                        state_restore(S[j])
                    ## (the stage's four passes in one evaluate-core call where
                    ## it serves -- `_tran_core.passes`, speed round 9, stage
                    ## 8; else one evaluation session: `_evalhint`)
                    P = _tran_core.passes(self, Y[j], 'qiGC')
                    if P is not None:
                        qi.append(P['q'])
                        i_j, G_j = P['i'], P['G']
                        Ci.append(P['C'])
                    else:
                        with _evalhint.evaluating('q', 'i', 'G', 'C'):
                            qi.append(arr(self.cir.q(Y[j], epar)))
                            i_j = arr(self.cir.i(Y[j], epar))
                            G_j = arr(self.cir.G(Y[j], epar))
                            Ci.append(arr(self.cir.C(Y[j], epar)))
                    ## (the evaluations at this stage, for the step's
                    ## readers -- `_memo_get`; never under a shunt or a
                    ## stateful limiter)
                    if not gshunt and not lims and _nobypass:
                        self._memo_put(Y[j], {'q': qi[-1], 'i': i_j,
                                              'C': Ci[-1], 'G': G_j})
                    if gshunt:
                        i_j = i_j + gshunt * np.asarray(Y[j], dtype=float)
                        G_j = G_j + gshunt * np.eye(np.asarray(G_j).shape[0])
                    Ki.append(-(i_j + src(tstage[j])))
                    Gi.append(G_j)
                ## residual blocks (reduced) and dense 3m x 3m Jacobian
                return self._coupled_stage_system(ctx, qi, Ki, Ci, Gi)

            ## ⚠ BACKTRACKING LINE SEARCH, AS A RETRY (owner decision).  A
            ## whole class of circuits cannot be integrated undamped at ANY
            ## grid: a nonlinearity fed by a branch current through a
            ## capacitor sees the companion difference quotient, whose stage
            ## sensitivity is tau/h, and the undamped basin is 0.94 h/(k tau)
            ## (READING-LOG 2.156) -- refining the grid SHRINKS it in
            ## proportion.  The rule and floor are `DampedNewton`'s (Armijo
            ## 1e-4, alpha >= 0.05).
            ## ⚠⚠ WHY A RETRY AND NOT A BLANKET SEARCH: a blanket line search
            ## CHANGES CONVERGED ANSWERS.  At h = 100 tau on a tanh charge
            ## circuit the coupled stage system has more than one root (its
            ## a_23 < 0 makes the coupled equations non-monotone where the
            ## scalar map is monotone); the undamped-plus-limited path finds
            ## the physical one, v in [0, 1], and the damped path a spurious
            ## one at v = -0.010.  So `damped=False` (the first attempt) is the
            ## undamped Newton -- the full step always, the undamped
            ## convergence test on it -- and the search is tried only after it
            ## has failed, before the shunt ladder.
            ## History: `doc/transient_history.md`, `Transient._coupled_stage_solver`.
            R, Jbig = assemble(Y, S)
            converged = False
            for _ in range(maxit):
                ## A SINGULAR SYSTEM FAILS THE ATTEMPT -- NoConvergenceError, as
                ## the DC solvers wrap one -- so the caller's rescues take their
                ## turn: the step rejected and retried smaller, and at `minstep`
                ## the gshunt ladder, whose conductance makes this matrix
                ## regular.  numpy's LinAlgError passed every one of them and
                ## ended the run.
                ## History: `doc/transient_history.md`, `Transient._coupled_stage_solver`.
                ## (a shooting walk's transient solves the block on the walk's
                ## StructuralKLU, its own sequence -- `tr._stage_klu`, set by
                ## `_InnerTransient._new_transient`; else numpy's dense solve)
                try:
                    dY = (np.linalg.solve(Jbig, -R) if stage_klu is None
                          else stage_klu.solve(Jbig, -R, tk))
                except np.linalg.LinAlgError as exc:
                    raise NoConvergenceError(
                        'Radau IIA(3) coupled stage Newton met a singular Jacobian'
                        + ('' if not gshunt else ' at gshunt=%g S' % gshunt)) from exc
                Rnorm = float(np.sum(np.abs(R)))
                alpha = 1.0
                while True:
                    Y_trial, S_t = [], []
                    scale = 0.0
                    for i in range(3):
                        if S[i] is not None:
                            state_restore(S[i])
                        di = alpha * dY[i * m:(i + 1) * m]
                        ## LIMITING IS LOAD-BEARING ON A NONLINEAR JUNCTION.
                        ## Without it the coupled Newton on a diode overshoots
                        ## the exponential and settles on a spurious
                        ## near-linear solution (a mixer produces a pure
                        ## sinusoid with no harmonics -- measured).
                        Y_prev = Y[i]
                        Y_new = self.cir.limit(Y_prev + tk.insert(di, iref, 0.0),
                                               Y_prev, epar)
                        Y_trial.append(Y_new)
                        S_t.append(limiter_snapshot(lims) if lims else None)
                        step_i = red(np.asarray(Y_new) - np.asarray(Y_prev))
                        scale = max(scale, np.max(np.abs(step_i)))
                    R_t, J_t = assemble(Y_trial, S_t)
                    ## ⚠ THE UNDAMPED CONVERGENCE TEST, ON THE FULL STEP,
                    ## BEFORE THE LINE SEARCH SEES IT.  Testing the size of a
                    ## DAMPED step lets a step at the floor stop the iteration
                    ## short of the root; requiring a full step to pass Armijo
                    ## hangs at the roundoff floor, where both residual norms
                    ## are noise and the test fails by chance.  A converged
                    ## full step is accepted here exactly as the undamped
                    ## Newton accepts it; the search engages only when the full
                    ## step is neither small nor residual-reducing.
                    ## ⚠ AND ONLY WITH EVERY LIMITER AT REST (`_limiters_at_rest`):
                    ## a small step is not a converged one while a stateful
                    ## limiter still holds a stage short of its node voltage.
                    ## History: `doc/transient_history.md`, `Transient._coupled_stage_solver`.
                    if alpha == 1.0 and self._stages_converged(
                            Y_trial, S_t, lims, scale, reltol, abstol, red):
                        converged = True
                        break
                    if not damped:
                        break                      # the undamped Newton: the full step, always
                    if float(np.sum(np.abs(R_t))) <= Rnorm * (1.0 - 1e-4 * alpha):
                        break                      # Armijo satisfied
                    if alpha * 0.5 <= 0.05:
                        break                      # floor: keep the smallest tried
                    alpha *= 0.5
                Y, R, Jbig, S = Y_trial, R_t, J_t, S_t
                if converged:
                    break
            if not converged:
                raise NoConvergenceError(
                    'Radau IIA(3) coupled stage Newton did not converge'
                    + ('' if not gshunt else ' at gshunt=%g S' % gshunt))
            ## the step end (the last stage) is what the epilogue reads
            if S[2] is not None:
                state_restore(S[2])
            return Y

        def _block_residual(Ylist):
            """`max |F_i|` for the coupled system, assembled from the SAME
            formula the solve uses: `F_i = q(Y_i) - q(x_n) - h sum_j A_ij K_j`
            with `K_j = -(i(Y_j) + u(t_j))`.

            ⚠ This exists because a FIXED-POINT test was not enough: if the
            solve hands its seed back, re-solving from that seed hands it back
            again and the fixed-point test passes vacuously.  A residual is a
            measurement; a fixed point of a broken solve is not.  So each
            stage's devices are read EXACTLY at it (`limit_sync`), not at
            whatever limiting state the last solve left, which is put back.
            """
            Ks = []
            snap = limiter_snapshot(lims) if lims else None
            try:
                for j, Yj in enumerate(Ylist):
                    if lims:
                        limit_sync(self.cir, Yj, epar, lims)
                    Ks.append(-(arr(self.cir.i(Yj, epar)) + src(tstage[j])))
            finally:
                if snap is not None:
                    state_restore(snap)
            worst = 0.0
            for i in range(3):
                Fi = arr(self.cir.q(Ylist[i], epar)) - qn \
                    - h * sum(Amat[i, j] * Ks[j] for j in range(3))
                worst = max(worst, float(np.max(np.abs(np.asarray(Fi)))))
            return worst

        seed0 = self._pred_stages(xn, tstage)
        return ctx, _stage_newton, _block_residual, seed0

    def _rk_step_coupled(self, x0, t, provided_function=None):
        """One Radau IIA(3) step: the three collocation stages solved as ONE
        coupled ``3n`` Newton system.  Fully implicit -- no explicit first
        stage, no per-stage one-LU shortcut -- and stiffly accurate, so the
        step IS the last stage (``x_{n+1} = Y_3``, ``c_3 == 1``).  Self-starting
        (the only past state is ``x0``), so no history ring is read.

        The stage system in the charge formulation ``q'(x) = -(i(x) + u(t))`` is

            F_i(Y) = q(Y_i) - q(x_n) - h sum_j A_ij K_j = 0,   K_j = -(i(Y_j)+u(t_j))

        with block Jacobian ``J[i][j] = delta_ij C(Y_i) + h A_ij G(Y_j)`` --
        exactly ``(I3 (x) C + h A (x) G)`` in the linear case.  This dense
        coupled solve is the DEFAULT and the correctness reference.

        ⚠ THE COST TRANSFORM is the fast path, opt-in via the
        ``radau_transform`` Parameter.  It block-diagonalises the coupled
        system through ``eig(A^{-1})`` into one REAL and one COMPLEX `m x m`
        solve (see :meth:`_rk_step_transformed`) -- an
        ``O((3m)^3)`` dense solve becomes two sparse ones.  It is SIMPLIFIED
        Newton (one Jacobian per step), so on a strongly nonlinear step it can
        fail to converge; then this falls back to the dense full-Newton path
        below, so the answer is never wrong, only occasionally slower.

        When ``_rk_want_est`` is set (by the stepping loop's `_StageSteps` on
        an adaptive run) it also
        leaves the filtered embedded 5(3) error estimate in ``_rk_est`` (see
        :meth:`_radau_error_estimate`); the fixed-step path does not set the flag
        and pays nothing for it.  Returns ``(x, None, J, None)`` like
        `solve_timestep`, with ``J`` the last-stage operator, and leaves
        ``_iq``/``_q_cache`` set so the history push after the step is consistent.
        """
        ## ⚠ PCNR, WHERE ASKED FOR AND APPLICABLE, TAKES PRECEDENCE over the
        ## cost transform: it is a robustness the caller asked for, it has
        ## no transform variant, and run first the transform answered every
        ## step it converged on with device limiting, so `pcnr=True` did
        ## nothing and said nothing.
        use_pcnr = self._rk_use_pcnr()
        transform = self._newton_option(self.par.radau_transform,
                                        'radau_transform')
        ## (warned only where the transform was ASKED for: 'auto' gives way
        ## to PCNR silently)
        if self.par.radau_transform is True and use_pcnr and \
                not getattr(self, '_transform_pcnr_warned', False):
            self._transform_pcnr_warned = True
            warn(
                'Transient: radau_transform=True is not combined with '
                'pcnr=True -- PCNR has no transform variant, and it takes '
                'precedence: each step is solved by the dense coupled PCNR '
                'Newton.', UsageWarning)
        if transform and use_pcnr:
            _paths.COUNTS['radau.transform:pcnr'] += 1
        if transform and not use_pcnr:
            try:
                return self._rk_step_transformed(
                    x0, t, provided_function)
            except NoConvergenceError:
                ## simplified Newton stalled on this (nonlinear) step -- fall
                ## through to the dense full-Newton solve, which is the
                ## correctness reference and always converges here.
                _paths.COUNTS['radau.transform:fallback'] += 1
                self._radau_transform_fallbacks = getattr(
                    self, '_radau_transform_fallbacks', 0) + 1
        if use_pcnr:
            ## PCNR is the first-class limiting here too: the coupled solve keeps
            ## its structure but limits every junction, IN EVERY STAGE, by the
            ## joint continuation instead of per-device `cir.limit` -- which is
            ## the case device limiting cannot handle (parallel junctions on one
            ## branch fight over the shared voltage).  See _rk_step_coupled_pcnr.
            ##
            ## ⚠ AND IT FALLS BACK, exactly as the LMM step does (and DC before
            ## it): a PCNR failure on ONE step drops to the device-limiting
            ## coupled solve below rather than ending the transient.  That is
            ## what answers "what happens on a circuit bad enough to need the
            ## ladder?" -- the PCNR Newton has no continuation ladder of its own
            ## (a gshunt one and a junction-gmin one were both built and MEASURED
            ## not to rescue it: its bottleneck is the junction limiter's slew,
            ## which no deformation of the circuit accelerates), but the path it
            ## falls back to HAS one.  So the rescue is reached by falling back
            ## to the limiting that carries it, not by duplicating a ladder that
            ## does not work here.
            ##
            ## ⚠ THE TWO LIMITINGS AGREE AT THE ROOT (measured 0.0 / 5e-18 rel on
            ## a single junction), so a fallback step is not a different answer
            ## -- EXCEPT where PCNR was load-bearing: PARALLEL junctions on one
            ## branch, which per-device limiting resolves order-dependently.
            ## The warning says so, because that is the one case where a silent
            ## fallback would hand back a subtly different orbit.
            def _say(exc):
                _pairs = [(ra, rb) for _i, _e, ra, rb
                          in _pcnr.pcnr_junctions(self.cir)]
                _parallel = len(_pairs) != len(set(_pairs))
                self._pcnr_failed(
                    'coupled PCNR', t, exc,
                    ' -- ⚠ THIS CIRCUIT HAS PARALLEL JUNCTIONS ON ONE BRANCH, '
                    'which is the case PCNR exists for; the fallback resolves '
                    'them order-dependently' if _parallel else '')
            out, ok = self._pcnr_attempt(
                lambda: self._rk_step_coupled_pcnr(x0, t, provided_function),
                _say)
            if ok:
                return out
        ## (a new step for the device memo: this step's stages, and the
        ## previous step's, whose last is this step's start)
        self._memo_step()
        ctx, _stage_newton, _block_residual, seed0 = self._coupled_stage_solver(
            x0, t, provided_function)
        from pycircuit.circuit.nrsolver import _adaptive_conductance_ladder
        try:
            Y = _stage_newton(seed0)
        except NoConvergenceError:
            ## ⚠ THE CONTINUATION RESCUE REACHES THE COUPLED PATH TOO.  It is
            ## armed by `_solve` once the step has shrunk to `minstep`, and
            ## `_continuation_rescue` is read inside `self._newton`, which the
            ## coupled solve does not go through -- so it is read here too.
            ##
            ## Only the gshunt rung is offered: it is the one deformation that
            ## is structure-free (every node to ground through `g`, entering
            ## exactly where `G` does), so it needs no MNA row map and no
            ## per-stage junction bookkeeping.  Rungs march in exponent space
            ## and ONLY A PURE SOLVE IS RETURNED -- see
            ## `_adaptive_conductance_ladder`.
            ##
            ## ⚠ THE LINE SEARCH IS THE LAST RESORT, AFTER THE LADDER (owner
            ## decision).  As the FIRST retry it pre-empts the ladder and can
            ## beat it to a SPURIOUS root (a tanh charge circuit at
            ## h = 100 tau); the ladder tracks a physical branch and the
            ## search does not.  Where no ladder is available -- the PSS path
            ## never arms one, it drives `solve_timestep` on its own grid --
            ## there is nothing to pre-empt, so the search is the one retry
            ## there, opt-in through `_damped_last_resort`, which PSS sets; a
            ## plain adaptive transient keeps its step sequence unchanged.
            ## History: `doc/transient_history.md`, `Transient._rk_step_coupled`.
            if not getattr(self, '_continuation_rescue', False):
                if getattr(self, '_damped_last_resort', False):
                    Y = _stage_newton(seed0, damped=True)
                else:
                    raise
            else:
                try:
                    Y = _adaptive_conductance_ladder(
                        lambda seed, g: _stage_newton(seed, g),
                        lambda seed: _stage_newton(seed, 0.0),
                        seed0, label='coupled-stage gshunt stepping')
                except NoConvergenceError:
                    Y = _stage_newton(seed0, damped=True)
                self.statistics.gmin_rescues += 1
        return self._finish_radau(ctx, x0, t, provided_function, Y,
                                  solver=(_stage_newton, seed0, _block_residual))

    def _finish_radau(self, ctx, x0, t, provided_function, Y, solver=None, real=None):
        """The end every Radau IIA(3) coupled step shares, once its stages `Y`
        are solved and the devices sit at the last stage's limiting state: the
        branch check, the step end, the embedded error estimate.

        `solver` is the dense path's own ``(stage_newton, seed0, residual)``.
        The paths with their own Newton (PCNR, the transform) pass None: the
        branch check's confirmation then re-solves the same step equation with
        the dense coupled solver, built only if the screen fires.  `real`:
        the transform's ``(C, G, real solve)`` (the error estimate's)."""
        ## (the passes the step's readers make at its stages, one core call
        ## a stage: `_stage_end_passes`, speed round 10, B3.2 -- on the paths
        ## with a Newton of their own; the dense Newton has recorded all
        ## four passes at every assembly's stages, the converged ones too)
        if solver is None:
            self._stage_end_passes(Y)

        ## BRANCH DETECTION on the COUPLED path.  ⚠ This path does NOT go
        ## through `self._newton`, so the check wired there does not reach
        ## the fully-implicit method -- which is the PSS default.  Same screen, same
        ## confirmation, but the solve being re-run is the coupled `3m`
        ## `_stage_newton` rather than a single-stage residual, so it needs its
        ## own call: a stage of the block can be at a rank drop while the
        ## others are not, and it is the BLOCK that has to be re-solved.
        ## History: `doc/transient_history.md`, `Transient._rk_step_coupled`.
        if solver is None:
            self._branch_after_coupled(
                None, None, Y, None,
                build=lambda: self._coupled_stage_solver(x0, t,
                                                         provided_function))
        else:
            self._branch_after_coupled(solver[0], solver[1], Y, solver[2])

        ## x_{n+1} == the last stage (stiff accuracy); the stage values are
        ## kept for the shooting monodromy, which needs all three
        xnp1, J = self._finish_stage_step(t, ctx.tstage, Y, ctx.Amat[2, 2],
                                          ctx.h, ctx.src)

        ## THE EMBEDDED 5(3) ERROR ESTIMATE (Hairer & Wanner Vol II, IV.8, the
        ## radau5 estimator), gated so the fixed-step path pays nothing.  See
        ## :meth:`_radau_error_estimate` for the construction and its gates.
        if getattr(self, '_rk_want_est', False):
            self._rk_est = self._radau_error_estimate(x0, Y, ctx.tn, ctx.h,
                                                      ctx.src, ctx.arr, real=real)
        return xnp1, None, J, None

    def _stage_end_passes(self, Y):
        """THE STAGES' READERS' PASSES, ONE CORE CALL A STAGE (speed round
        10, B3.2).  At the step's end ``x_{n+1} = Y[-1]`` the branch screen
        reads `C` and `_finish_stage_step` then evaluates `q`, `i` and `G`:
        two evaluations of one state, the device kernels run twice (on the
        PSP stage `C` 199 k instructions and `qiG` ~290 k; `qiCG` in one
        call 308 k: the kernels share their statements).  Here the passes
        the memo lacks there are made in one call (`_tran_core.passes`, bit
        for bit the circuit's own) and recorded (`_memo_put`), and each
        reader finds its own in the memo.  At the other stages the screen
        reads `C` and -- where the shooting walk factors the step at once
        (`_stage_G_read`, set around the step by `_walk_stage`) -- the
        shooting reads `G` (`_InnerTransient._G_at`): `CG` in one call
        there.  Only where the memo records (`_memo_ok`: a rolling memo, no
        stateful limiter, no bypass -- a recorded value is the one
        re-evaluating gives); where the core does not serve, each reader
        evaluates as before (counted).  After the transform's C call the
        passes may already be made: its hand-off (`_tran_radau_tc`, speed
        round 12, stage 5a) is taken for its own stages where every call
        below would find its readiness as stamped, its counters made as
        theirs (`radau.fuse:handed`); else dropped (`:unhanded`) and the
        calls made."""
        ## (what the transform's C made of these very passes in its call --
        ## `_tran_radau_tc`, speed round 12, stage 5a: taken for these
        ## stages only, the watch counter unmoved since, all four passes
        ## wanted at the last stage, and `passes`'s readiness holding as
        ## stamped, its counters made as its calls make them; else the calls)
        hand = self.__dict__.pop('_tc_end', None)
        if not STAGE_FUSE:
            return _paths.no('radau.fuse:off')
        if not self._memo_ok():
            return _paths.no('radau.fuse:memo')
        get, put = self._memo_get, self._memo_put
        x = Y[-1]
        rec = get(x)
        need = 'qiCG' if rec is None else ''.join(k for k in 'qiCG' if k not in rec)
        if hand is not None:
            if (hand[0] is Y and hand[1] == _watch.now() and need in ('qiCG', '')
                    and _tran_core.passes_held(self, hand[4])):
                _paths.COUNTS['radau.fuse:handed'] += 1
            else:
                _paths.COUNTS['radau.fuse:unhanded'] += 1
                hand = None
        if need:
            if hand is not None:
                _tran_core.passes_count(self, hand[4])
                vals = hand[2]
            else:
                vals = _tran_core.passes(self, x, need)
                if vals is None:
                    return _paths.no('radau.fuse:core')
            put(x, vals)
        if self.__dict__.get('_stage_G_read'):
            cg = hand[3] if hand is not None else None
            for j, y in enumerate(Y[:-1]):
                rec = get(y)
                if rec is None or ('C' not in rec and 'G' not in rec):
                    if cg is not None:
                        _tran_core.passes_count(self, hand[4])
                        vals = cg[j]
                    else:
                        vals = _tran_core.passes(self, y, 'CG')
                        if vals is None:
                            return _paths.no('radau.fuse:core')
                    put(y, vals)
        _paths.COUNTS['radau.fuse:served'] += 1

    def _radau_error_estimate(self, xn, Y, tn, h, src, arr, real=None):
        """The filtered embedded 5(3) error estimate for one Radau IIA(3) step
        (Hairer & Wanner Vol II, IV.8 -- the radau5 estimator), in STATE units.

        A lower-order (order 3) embedded solution ``yhat`` differs from the
        order-5 step by a combination of the three stage INCREMENTS
        ``Z_i = Y_i - x_n`` plus a fictitious explicit stage ``f(x_n)``:

            F1  = (dd1 Z1 + dd2 Z2 + dd3 Z3) / h            (state/time)
            rhs = C(x_n) F1 + f0,   f0 = -(i(x_n) + u(t_n)) (charge-rate)
            est = ((gamma_r/h) C(x_n) + G(x_n))^{-1} rhs     (state)

        with the radau5 constants ``dd1 = -(13+7 sqrt6)/3``,
        ``dd2 = (-13+7 sqrt6)/3``, ``dd3 = -1/3`` and ``gamma_r`` the real
        eigenvalue of ``A^{-1}`` (``RadauIIA3Integrator.GAMMA_REAL``).

        ⚠ THE FILTER IS WHAT MAKES IT STIFF-ROBUST, and it is the SAME real
        factor the cost transform uses.  An unfiltered embedded difference
        grows like ``|lambda h|`` on a stiff mode while the true error is
        damped to zero by L-stability, forcing the controller to crawl through
        exactly the transient the method exists to step over; the real-factor
        inverse maps it back to a bounded state error.  Solved in the
        reference-removed space (the full factor is singular on that row).

        ⚠ ON THE TRANSFORM'S OWN REAL SOLVE where the step took it (`real`:
        its ``(C, G, solve)``, used where those are the very `C` and `G`
        read here -- compared: a stateful limiter's sync may move them -- on
        the numeric toolkit): radau5's one factor for the Newton and the
        estimate, ``(lam_0 / h) Cr + Gr`` with the transform's ``lam_0``
        (`eig`'s, 5 ulp above GAMMA_REAL), solved as the transform solves it
        -- the frozen factor already made (numpy's kept LU, or the analysis
        solver's KLU: `_FrozenTransform.real_solve`), or the per-iteration
        solve's analysis solver, the same bytes -- where a fresh dense LU
        was made every step (opampal, 518 unknowns: 3.6 of 15.7 s).
        Elsewhere (the coupled paths) as before.

        ⚠ THE dd WEIGHTS WERE VALIDATED, NOT TRUSTED (roadmap 0j).  On the
        smooth RC the estimate scales as ``h^4`` (the order-3 embedded), and
        the adaptive controller it drives spends more steps and lands closer
        as ``reltol`` tightens -- both measured before this shipped.
        """
        import math
        integ = self.base_integrator
        gamma_r = integ.GAMMA_REAL
        s6 = math.sqrt(6.0)
        dd1 = -(13.0 + 7.0 * s6) / 3.0
        dd2 = (-13.0 + 7.0 * s6) / 3.0
        dd3 = -1.0 / 3.0
        epar = self.epar
        iref = self.irefnode
        tk = self.toolkit
        Y1, Y2, Y3 = Y
        xn = np.asarray(xn, dtype=float)
        Z1 = np.asarray(Y1, dtype=float) - xn
        Z2 = np.asarray(Y2, dtype=float) - xn
        Z3 = np.asarray(Y3, dtype=float) - xn
        F1 = (dd1 * Z1 + dd2 * Z2 + dd3 * Z3) / h
        ## ⚠ THE DEVICES AT `x_n`, EXACTLY: after the step a stateful
        ## limiter sits at the step END, and `i(x_n)` read there is the
        ## tangent at `x_{n+1}` -- so it is synced to `x_n` for these reads
        ## and put back (`limit_sync`).
        ## (the run's, as the stage solver reads them: `_begin_run` makes
        ## them -- a walk of the circuit's elements every attempt otherwise)
        lims = self.__dict__.get('_stateful_lims')
        if lims is None:
            lims = self._stateful_lims = stateful_limiters(self.cir)
        ## (x_n's where the step that reached it recorded them -- without a
        ## stateful limiter, the memo's premise: the values recomputing gives)
        rec = None if lims else self._memo_get(xn)
        if rec is not None and 'C' in rec and 'G' in rec and 'i' in rec:
            _paths.COUNTS['radau.est:memo'] += 1
            Cn, Gn = rec['C'], rec['G']
            f0 = -(rec['i'] + src(tn))
        else:
            snap = limiter_snapshot(lims) if lims else None
            try:
                if lims:
                    limit_sync(self.cir, xn, epar, lims)
                P = _tran_core.passes(self, xn, 'CGi')
                if P is not None:
                    Cn, Gn = P['C'], P['G']
                    f0 = -(P['i'] + src(tn))
                else:
                    Cn = arr(self.cir.C(xn, epar))
                    Gn = arr(self.cir.G(xn, epar))
                    f0 = -(arr(self.cir.i(xn, epar)) + src(tn))
            finally:
                if snap is not None:
                    state_restore(snap)
        rhs = _c_times(Cn, F1, _est_pattern(self, F1.shape[0])) + np.asarray(f0)
        rhs_r = tk.concatenate((rhs[:iref], rhs[iref + 1:]))
        if (real is not None and type(tk) is NumericToolkit
                and _same_matrix(Cn, real[0]) and _same_matrix(Gn, real[1])):
            _paths.COUNTS['radau.est:transform'] += 1
            est_r = real[2](np.asarray(rhs_r, dtype=float))
        else:
            _paths.COUNTS['radau.est:fresh'] += 1
            real_factor = (gamma_r / h) * np.asarray(Cn) + np.asarray(Gn)
            (Rf,) = remove_row_col((real_factor,), iref, tk)
            est_r = self.toolkit.linearsolver(Rf, rhs_r)
        return self.toolkit.insert(est_r, iref, 0.0)

    def _radau_transform_matrices(self):
        """``(lam, V, Tinv)`` for the Radau cost transform, cached.

        ``A^{-1} = V diag(lam) V^{-1}`` with the eigenvalues ORDERED as
        ``[gamma_r (real), alpha + i beta, alpha - i beta]`` -- the real one
        first, then the pair with positive imaginary part, then its conjugate.
        Since ``A`` is real, ``V[:,0]`` is real and ``V[:,1] = conj(V[:,2])``,
        so the conjugate stage is free and the transform advances with one real
        and one complex ``m x m`` solve.
        """
        cached = getattr(self, '_radau_Tmats', None)
        if cached is not None:
            return cached
        A = np.array(self.base_integrator.A, dtype=float)
        Ainv = np.linalg.inv(A)
        lam, V = np.linalg.eig(Ainv)
        order = np.argsort(np.abs(lam.imag))
        ir = order[0]
        rest = [i for i in range(3) if i != ir]
        ip = rest[0] if lam[rest[0]].imag > 0 else rest[1]
        ic = rest[1] if ip == rest[0] else rest[0]
        idx = [ir, ip, ic]
        lam = lam[idx]
        V = V[:, idx]
        Tinv = np.linalg.inv(V)
        cached = (lam, V, Tinv)
        self._radau_Tmats = cached
        return cached

    def _radau_complex_solve(self, A, b):
        """Solve the complex system ``A x = b`` for the transform's complex
        stage, through :class:`ComplexKLUSolver` (cached) with a dense fallback
        when libklu is absent."""
        zs = getattr(self, '_radau_zsolver', 'unset')
        if zs == 'unset':
            try:
                from pycircuit.circuit.linearsolver import ComplexKLUSolver
                zs = ComplexKLUSolver()
            except ImportError:
                zs = None
            self._radau_zsolver = zs
        if zs is not None:
            return zs.solve(A, b)
        return np.linalg.solve(np.asarray(A, dtype=complex), np.asarray(b))

    def _radau_transform_solve(self, R3, Cr, Gr, h):
        """One transformed coupled solve: ``dY = (I3 (x) C + h A (x) G)^{-1}
        (-R3)`` via the ``A^{-1}`` eigenbasis, returning the reduced ``3m``
        update.

        Multiplying the coupled system by ``(A^{-1} (x) I)/h`` and
        diagonalising ``A^{-1} = V Lam V^{-1}`` decouples it into
        ``(lam_k C/h + G) w_k = rhs_k`` with
        ``rhs = -(Lam V^{-1} (x) I)/h R3``.  The real ``k=0`` block is a real
        solve; the ``k=1`` block a complex solve; ``k=2`` is its conjugate
        (free).  Then ``dY_i = V[i,0] w0 + 2 Re(V[i,1] w1)`` (real)."""
        lam, V, Tinv = self._radau_transform_matrices()
        m = Cr.shape[0]
        R3 = np.asarray(R3, dtype=float)
        F = (R3[0:m], R3[m:2 * m], R3[2 * m:3 * m])
        P = (np.diag(lam) @ Tinv) / h
        rhs0, rhs1 = _transform_rhs(F[0], F[1], F[2], (P[0, 0], P[0, 1], P[0, 2],
                                                       P[1, 0], P[1, 1], P[1, 2]))
        Cr = np.asarray(Cr, dtype=float)
        Gr = np.asarray(Gr, dtype=float)
        real_factor = (lam[0].real / h) * Cr + Gr
        w0 = np.asarray(self._get_linearsolver().solve(
            real_factor, np.real(rhs0), self.toolkit), dtype=float)
        comp_factor = (lam[1] / h) * Cr + Gr
        w1 = np.asarray(self._radau_complex_solve(comp_factor, rhs1),
                        dtype=complex)
        return _transform_back(w0, w1, [(V[i, 0].real, V[i, 1]) for i in range(3)])

    def _radau_frozen(self, Cr, Gr, h):
        """THE TRANSFORM'S FROZEN FACTORS, ONCE A STEP (speed round 10, B3.1):
        a `_FrozenTransform` whose `solve(R3)` is `_radau_transform_solve(R3,
        Cr, Gr, h)` -- or None (declined, counted), and each iteration calls
        that.

        The transform's Newton is SIMPLIFIED: `C` and `G` are frozen at `x_n`
        for the whole step, so `P`, the real and complex factors and their
        factorisations are the same at every iteration -- and
        `_radau_transform_solve` made them again each time: `P`, both
        factors, a dense LU of the real one (`numpy.linalg.solve`), a scipy
        CSC copy of the complex one (382 k instructions of a 578 k complex
        solve on the PSP stage) and its KLU refactor.  Here they are made
        once: the real factor's LU kept (`linearsolver.NumpyLU`, bit for bit
        numpy's solve) where the analysis solver's choice is the dense one,
        the complex factor marshalled once (`ComplexKLUSolver.prepare`) and
        refactored once (`solve_prepared`: a refactor of the same values is
        not repeated; the residual check and its fallback run on every
        solve).  Each iteration forms the right-hand sides and the update in
        `_radau_transform_solve`'s operations and order.  Made under
        `numpy.errstate(all='raise')`: an operation that would warn leaves
        the step to the per-iteration solve, which warns as before.  The two
        factors and the complex one's packed values come from one C call
        where it serves (`_tran_radau_tc.fold`, speed round 12, stage 5b):
        numpy's bytes and its errstate's flags, every decision here."""
        if not RADAU_FROZEN:
            return _paths.no('radau.frozen:off')
        chain = _FROZEN.get('chain') or _frozen_chain()
        if chain is None:
            return _paths.no('radau.frozen:patched')
        T = type(self)
        d = self.__dict__
        if ((T._radau_transform_solve, T._radau_complex_solve, T._radau_transform_matrices,
             T._get_linearsolver) != chain[:4]
                or '_radau_transform_solve' in d or '_radau_complex_solve' in d
                or '_radau_transform_matrices' in d or '_get_linearsolver' in d):
            return _paths.no('radau.frozen:patched')
        ZS, AS, DS, NTK, NUM = _FROZEN['types']
        lam, V, Tinv = self._radau_transform_matrices()
        Cr = np.asarray(Cr, dtype=float)
        Gr = np.asarray(Gr, dtype=float)
        ## (`P`'s entries and `V`'s are functions of the step alone: made once
        ## a step size, the same values -- speed round 10, B3.5)
        pc = self.__dict__.get('_radau_Pc')
        if pc is not None and (pc[0] != h or type(pc[0]) is not type(h) or pc[3] is not lam
                               or pc[4] is not V or pc[5] is not Tinv):
            pc = None
        ## THE FACTORS IN C (speed round 12, stage 5b): both from one call --
        ## numpy's operations, its complex product's form, the flags its
        ## errstate raises on -- with the complex one's packed values where
        ## they fall in the last record's pattern (`_tran_radau_tc.fold`); every
        ## decision below is made here, in its order.  numpy where the step's
        ## `P` is new (made under that errstate), where the scalars could
        ## raise (a step outside 1e-290..1e290, or `lam` outside
        ## 1e-10..1e10), or where the call declines.
        ## THE COMPLEX FACTOR ON THE STRUCTURAL PATTERN (roadmap 259): where
        ## the analysis solver chose `StructuralKLU` (its analysis made), the
        ## complex factor's record is on its pattern -- one analysis a run,
        ## refactors after (`ComplexKLUSolver.prepare_structural`) -- so the
        ## C's packed values of the last pattern of nonzeros are not asked for
        ls = self._get_linearsolver()
        sk = ls._choice if STRUCTURAL and type(ls) is AS else None
        if type(sk) is not _SK[0] or not sk._symbolic:
            sk = None
        fd = None
        if pc is not None and 1e-290 < h < 1e290 and _lam_folds(lam):
            zs0 = d.get('_radau_zsolver')
            fd = _tran_radau_tc.fold(Cr, Gr, lam[0].real / h, lam[1] / h,
                                     zs0._csc_last if type(zs0) is ZS and sk is None else None)
        if fd is not None:
            if fd[0]:
                return _paths.no('radau.frozen:fp')
            real_factor, comp_factor = fd[1], fd[2]
        else:
            try:
                with np.errstate(all='raise'):
                    if pc is None:
                        P = (np.diag(lam) @ Tinv) / h
                        pc = self._radau_Pc = (
                            h, (P[0, 0], P[0, 1], P[0, 2], P[1, 0], P[1, 1], P[1, 2]),
                            tuple((V[i, 0].real, V[i, 1]) for i in range(3)), lam, V, Tinv)
                    real_factor = (lam[0].real / h) * Cr + Gr
                    comp_factor = (lam[1] / h) * Cr + Gr
            except FloatingPointError:
                return _paths.no('radau.frozen:fp')
        fz = _FrozenTransform()
        fz.kept = False
        fz.m = Cr.shape[0]
        fz.p, fz.v = pc[1], pc[2]
        fz.rf, fz.cf, fz.tk = real_factor, comp_factor, self.toolkit
        fz.ls = ls
        fz.lu = None
        ## the real solve is numpy's where the solver is the dense one --
        ## `AutoSolver` once it chose it, or a `DenseSolver` -- on the numeric
        ## toolkit, each piece as defined
        if type(ls) is AS:
            dense = ls._choice
            ok = (AS.solve is chain[4] and AS._select is chain[5]
                  and 'solve' not in ls.__dict__ and '_select' not in ls.__dict__)
        else:
            dense, ok = ls, True
        if (ok and type(dense) is DS and DS.solve is chain[6] and 'solve' not in dense.__dict__
                and type(self.toolkit) is NTK and self.toolkit.linearsolver is chain[7]
                and NUM.linearsolver is chain[7] and np.linalg.solve is _NP_SOLVE
                and (fd is not None or np.isfinite(real_factor).all())):
            from pycircuit.circuit.linearsolver import NumpyLU
            ## (the last LU made here refilled once the one frozen transform
            ## that reads it is gone -- nothing else can read its factors:
            ## speed round 10, B3.5)
            last = self.__dict__.get('_radau_lu')
            reuse = last if last is not None and last.owner() is None else None
            lu = fz.lu = NumpyLU.make(real_factor, reuse=reuse)
            if lu is not None:
                lu.owner = weakref.ref(fz)
                self._radau_lu = lu
        zs = getattr(self, '_radau_zsolver', 'unset')
        if zs == 'unset':
            ## (made as `_radau_complex_solve` makes it, at its first call)
            try:
                zs = ZS()
            except ImportError:
                zs = None
            self._radau_zsolver = zs
        fz.zs, fz.prep, fz.cs = zs, None, self._radau_complex_solve
        if (type(zs) is ZS and (ZS.solve, ZS.prepare, ZS.solve_prepared) == chain[8:11]
                and not ('solve' in zs.__dict__ or 'prepare' in zs.__dict__
                         or 'solve_prepared' in zs.__dict__)):
            ## (on the structural pattern where there is one; else the packed
            ## values the C made in the last record's pattern -- `prepare`'s
            ## own record of them, as it would make it -- or `prepare`)
            if (sk is not None and ZS.prepare_structural is chain[12]
                    and 'prepare_structural' not in zs.__dict__):
                fz.prep = zs.prepare_structural(comp_factor, sk)
            if fz.prep is not None:
                _paths.COUNTS['radau.frozen:structural'] += 1
            elif (fd is not None and fd[3] is not None and ZS.prepare_values is chain[11]
                    and 'prepare_values' not in zs.__dict__):
                fz.prep = zs.prepare_values(fd[3], comp_factor)
            else:
                fz.prep = zs.prepare(comp_factor)
        _paths.COUNTS['radau.frozen:served'] += 1
        return fz

    def _radau_packing(self, iref, Cn, Gn):
        """THE FROZEN FACTORS AT SIZE: where the transient's core is paged
        (`_tran_core.paged`), `C` and `G` at x_n its n x n float64 arrays and
        the analysis solver an AutoSolver not yet chosen or on its analysed
        StructuralKLU, the positions `_radau_frozen_packed` makes the factors
        at -- the solver's structure, or before its choice the core's
        pattern reduced (`m`, `rows`, `cols` column by column, rows
        ascending; `take`, the reduced matrix's flat indices; `ftake`, the
        full one's), every entry of the core's reduced pattern among them --
        kept for the run (`_radau_pack`); else None."""
        rec = self.__dict__.get('_tran_core')
        core = rec[1] if rec is not None else None
        if core is None or not _tran_core.paged(core):
            return None
        n = core.n
        for a in (Cn, Gn):
            if not (type(a) is np.ndarray and a.dtype == np.float64 and a.shape == (n, n)
                    and a.flags.c_contiguous):
                return None
        chain = _FROZEN.get('chain') or _frozen_chain()
        if chain is None:
            return None
        ls = self._get_linearsolver()
        if type(ls) is not _FROZEN['types'][1]:
            return None
        sk = ls._choice
        if sk is not None and (type(sk) is not _SK[0] or not sk._symbolic or sk.m != n - 1):
            return None
        pk = self.__dict__.get('_radau_pack')
        if pk is not None and pk.core is core and pk.iref == iref and pk.sk is sk:
            return pk if pk.ok else None
        pk = self._radau_pack = _Packing(core, iref, sk)
        return pk if pk.ok else None

    def _radau_frozen_packed(self, pk, Cn, Gn, h):
        """`_radau_frozen` with its factors made at `pk`'s positions alone
        (`_radau_packing`): `C` and `G` there, the real and complex factors'
        entries by the same numpy operations, the real one on pattern pages
        (zero off them, as numpy's is: `C` and `G` are), the complex one's
        record `prepare_structural`'s on the solver's structure -- or before
        its choice `prepare`'s, its own nonzeros -- from those entries.  The
        same transform, bit for bit, where no n x n matrix is made.  None --
        nothing written, nothing counted -- wherever `_radau_frozen` itself
        must decide: a piece shadowed, a scale that is not finite (an
        `inf * 0` off the positions would flag), a flag under its errstate,
        no SciPy product."""
        if not RADAU_FROZEN:
            return None
        chain = _FROZEN.get('chain') or _frozen_chain()
        if chain is None:
            return None
        T = type(self)
        d = self.__dict__
        if ((T._radau_transform_solve, T._radau_complex_solve, T._radau_transform_matrices,
             T._get_linearsolver) != chain[:4]
                or '_radau_transform_solve' in d or '_radau_complex_solve' in d
                or '_radau_transform_matrices' in d or '_get_linearsolver' in d):
            return None
        ZS = _FROZEN['types'][0]
        lam, V, Tinv = self._radau_transform_matrices()
        s0, c1 = lam[0].real / h, lam[1] / h
        if not (math.isfinite(s0) and math.isfinite(c1.real) and math.isfinite(c1.imag)):
            return None
        pc = d.get('_radau_Pc')
        if pc is not None and (pc[0] != h or type(pc[0]) is not type(h) or pc[3] is not lam
                               or pc[4] is not V or pc[5] is not Tinv):
            pc = None
        try:
            with np.errstate(all='raise'):
                if pc is None:
                    P = (np.diag(lam) @ Tinv) / h
                    pc = (h, (P[0, 0], P[0, 1], P[0, 2], P[1, 0], P[1, 1], P[1, 2]),
                          tuple((V[i, 0].real, V[i, 1]) for i in range(3)), lam, V, Tinv)
                Cp = Cn.ravel()[pk.ftake]
                Gp = Gn.ravel()[pk.ftake]
                rp = s0 * Cp + Gp
                cp = c1 * Cp + Gp
        except FloatingPointError:
            return None
        zs = d.get('_radau_zsolver', 'unset')
        if zs == 'unset':
            try:
                zs = ZS()
            except ImportError:
                zs = None
            self._radau_zsolver = zs
        if not (type(zs) is ZS and (ZS.solve, ZS.prepare, ZS.solve_prepared) == chain[8:11]
                and not ('solve' in zs.__dict__ or 'prepare' in zs.__dict__
                         or 'solve_prepared' in zs.__dict__)
                and ZS.prepare_structural_values is chain[13] and ZS.prepare_packed is chain[14]
                and 'prepare_structural_values' not in zs.__dict__
                and 'prepare_packed' not in zs.__dict__):
            return None
        if pk.sk is not None:
            if not (STRUCTURAL and ZS.prepare_structural is chain[12]
                    and 'prepare_structural' not in zs.__dict__):
                return None
            prep = zs.prepare_structural_values(cp, pk.sk)
        else:
            prep = zs.prepare_packed(cp, pk.m, pk.rows, pk.cols)
        if prep is None:
            return None
        self._radau_Pc = pc
        m = pk.m
        rf = _tran_core.pattern_pages(m, pk.take)
        rf.reshape(-1)[pk.take] = rp
        fz = _FrozenTransform()
        fz.kept = False
        fz.m = m
        fz.p, fz.v = pc[1], pc[2]
        fz.rf, fz.cf, fz.tk = rf, None, self.toolkit
        fz.ls = self._get_linearsolver()
        fz.lu = None
        fz.zs, fz.prep, fz.cs = zs, prep, self._radau_complex_solve
        if pk.sk is not None:
            _paths.COUNTS['radau.frozen:structural'] += 1
        _paths.COUNTS['radau.frozen:packed'] += 1
        _paths.COUNTS['radau.frozen:served'] += 1
        return fz

    def _rk_step_transformed(self, x0, t, provided_function=None):
        """One Radau IIA(3) step by the COST TRANSFORM -- simplified Newton
        (one Jacobian, evaluated at ``x_n``) with each iteration's coupled
        solve done through the ``A^{-1}`` eigenbasis: one real and one complex
        ``m x m`` solve (:meth:`_radau_transform_solve`) instead of a dense
        ``3m`` factorisation.  The residual is the FULL per-stage residual, so
        the root is the same as the dense path; only the Jacobian is frozen.

        Raises ``NoConvergenceError`` if the frozen Jacobian does not carry the
        iteration to tolerance in ``maxiter`` steps -- the caller
        (:meth:`_rk_step_coupled`) then falls back to the dense
        full-Newton solve.  Sets the same downstream state (``_rk_Y``,
        ``_iq``, ``_q_cache``, ...) so every consumer is identical to the dense
        path."""
        ctx = self._coupled_stage_context(x0, t, provided_function)
        h, iref = ctx.h, ctx.iref
        arr, src, tstage = ctx.arr, ctx.src, ctx.tstage
        epar = self.epar
        tk = self.toolkit
        xn = x0

        ## this step's device memo (the dense path rolls it too, after the
        ## transform's dispatch): the frozen `C` and `G` at `x_n` are the
        ## previous step's final stage's, recorded by `_finish_stage_step`
        self._memo_step()
        _rec = self._memo_get(xn) or {}
        need = [k for k in ('C', 'G') if k not in _rec]
        ## the FROZEN Jacobian pieces, at x_n, reduced -- the whole point:
        ## factored implicitly once per step and reused every iteration
        P = _tran_core.passes(self, xn, ''.join(need)) if need else None
        if P is not None:
            Cn = _rec['C'] if 'C' in _rec else P['C']
            Gn = _rec['G'] if 'G' in _rec else P['G']
        else:
            with _evalhint.evaluating(*need):
                Cn = _rec['C'] if 'C' in _rec else arr(self.cir.C(xn, epar))
                Gn = _rec['G'] if 'G' in _rec else arr(self.cir.G(xn, epar))
        if need and self._memo_ok():
            self._memo_put(xn, {'C': Cn, 'G': Gn})
        ## (the transform's factors, once a step: `_radau_frozen`, speed round
        ## 10, B3.1; None -- each iteration makes them.  At size made at the
        ## solver's structure alone, no n x n `Cr`, `Gr` or factor:
        ## `_radau_frozen_packed`)
        pk = self._radau_packing(iref, Cn, Gn)
        fz = self._radau_frozen_packed(pk, Cn, Gn, h) if pk is not None else None
        if fz is not None:
            Cr = Gr = None
        else:
            (Cr,) = remove_row_col((Cn,), iref, tk)
            (Gr,) = remove_row_col((Gn,), iref, tk)
            Cr = np.asarray(Cr, dtype=float)
            Gr = np.asarray(Gr, dtype=float)
            fz = self._radau_frozen(Cr, Gr, h)

        ## STAGE PREDICTOR.  ⚠ This path is SIMPLIFIED Newton (one Jacobian per
        ## step), so it is the one that benefits most from starting near the
        ## root and the one that most needs the clamp: it has no fresh Jacobian
        ## to recover from a wild guess, only the dense fallback.
        Y = self._pred_stages(xn, tstage)
        reltol = self.par.reltol
        abstol = float(self.par.vabstol)
        maxit = int(self.par.maxiter)
        ## ⚠ EACH STAGE OWNS ITS LIMITING STATE, and the step converges only
        ## with every limiter at rest -- as the dense path, and for its
        ## reasons (`_coupled_stage_solver`): shared, the transform landed
        ## 1.09e-4 V off the exact solution on a diode driven to 0.85 V.
        lims = stateful_limiters(self.cir)
        S = self._stage_limiter_states(Y, lims, epar)
        ## (the loop in one C call where it serves -- its iterates, the
        ## source memo and the two factorisations' state as the loop leaves
        ## them: `_tran_radau_tc`, speed round 10, B3.3; False -- the loop's
        ## own False; None -- declined or handed back, and the loop runs from
        ## the same seed)
        _nobypass = float(getattr(epar, 'bypasstol', -1.0) or -1.0) < 0.0
        ## (the transform's real solve, for the error estimate: the frozen
        ## factor's, or the per-iteration solve's own -- `_radau_transform_
        ## solve`'s real factor and solver -- with the C and G at x_n it is of)
        if fz is not None:
            real = (Cn, Gn, fz.real_solve)
        else:
            lam0 = self._radau_transform_matrices()[0][0].real
            ls = self._get_linearsolver()
            real = (Cn, Gn, lambda b: np.asarray(ls.solve((lam0 / h) * Cr + Gr, b, tk),
                                                 dtype=float))
        ## THE EARLY ABORT (`radau_early_abort`, 2026-10-21): where the
        ## stepping loop armed this attempt (`_RadauArm`, read once), the
        ## loop's first iteration alone -- the C's (its False the loop's own,
        ## its iterate read back) or the Python's -- and, not converged
        ## there, the estimate at that iterate (`_radau_early_check`): over
        ## the threshold the attempt is abandoned (`_RadauAbort`), else the
        ## loop goes on from the iterate for the rest of its iterations --
        ## the iterates one call makes.
        arm = self.__dict__.pop('_radau_arm', None)
        done = False
        if arm is not None and maxit > 1:
            Yc = _tran_radau_tc.solve(self, ctx, fz, Y, src, provided_function, lims,
                                      _nobypass, reltol, abstol, 1, probe=True)
            if Yc is False:
                ## (the C's iterate, read in its buffer; then the C goes on
                ## from it -- or, handed back, the Python loop)
                self._radau_early_check(arm, ctx, x0, _tran_radau_tc.iterate(self), lims, real)
                Yc = _tran_radau_tc.resume(self, fz, maxit - 1)
                if Yc is None:
                    Y = _tran_radau_tc.seed(self)
                    if not self._transform_loop(ctx, fz, Y, S, lims, Cr, Gr, reltol, abstol,
                                                maxit - 1):
                        self._radau_stall_check(arm, ctx, x0, Y, lims, real)
                        raise NoConvergenceError(_NOCONV)
                elif Yc is False:
                    self._radau_stall_check(arm, ctx, x0, _tran_radau_tc.iterate(self), lims, real)
                    raise NoConvergenceError(_NOCONV)
                done = True
            elif Yc is None:
                done = self._transform_loop(ctx, fz, Y, S, lims, Cr, Gr, reltol, abstol, 1)
                if not done:
                    self._radau_early_check(arm, ctx, x0, Y, lims, real)
                    maxit -= 1
            else:
                done = True
        if not done:
            Yc = _tran_radau_tc.solve(self, ctx, fz, Y, src, provided_function, lims,
                                      _nobypass, reltol, abstol, maxit)
            if Yc is False or (Yc is None and not self._transform_loop(
                    ctx, fz, Y, S, lims, Cr, Gr, reltol, abstol, maxit)):
                ## (THE STALL CHECK at the iterate the loop stopped at: the
                ## C's in its buffer, else the Python loop's)
                self._radau_stall_check(arm, ctx, x0, _tran_radau_tc.iterate(self)
                                        if Yc is False else Y, lims, real)
                raise NoConvergenceError(_NOCONV)
        if Yc is not None:
            Y = Yc
        ## the step end (the last stage) is what the epilogue reads
        if S[2] is not None:
            state_restore(S[2])
        return self._finish_radau(ctx, x0, t, provided_function, Y, real=real)

    def _radau_early_check(self, arm, ctx, x0, Y, lims, real, th=None, keys=_EARLY_KEYS):
        """THE EARLY ABORT's test (`radau_early_abort`) at the transform's
        first iterate `Y`, not converged there -- the stall check's at the
        stalled one (`_radau_stall_check`: its threshold `th`, its counts'
        `keys`): the step's embedded estimate
        at `Y` -- `_radau_error_estimate`'s, ``((lam_0/h) C + G)^-1 (C F1 +
        f0)``, on the step's frozen ``C`` at `x0` and its real solve `real`,
        made in the reduced space; ``f0 = -(i(x0) + u(t_n))`` once a point
        (its retries share it: `_StageSteps.early_f0`), ``i`` from the memo
        or one pass; with a stateful limiter, the estimate itself, which
        reads them synced to `x0` -- normalised as the family's `judge`
        normalises it.  Over the arm's threshold: `_RadauAbort`.

        Why (roadmap 159, 2026-10-21): over Radau's 20 decks 736 attempts
        ran the transform to `maxiter` and the dense fallback, 31 % of the
        time, 614 of them rejected after; the estimate at the first iterate
        is the final one to a few % (median ratio 1.00).  Measured at the
        default 2: -32.5 % summed, the fallbacks 736 -> 220.  ~75 us a check
        in Python (ring, n = 88), so `f0` is made once a point and the
        estimate in the reduced space, where `_radau_error_estimate` would
        read the devices again and insert the reference row."""
        h, fam = ctx.h, arm.fam
        if lims:
            est = self._radau_error_estimate(x0, Y, ctx.tn, h, ctx.src, ctx.arr, real=real)
            err, ek = fam.normalised(arm.x_last, Y[2], arm.h, est)
        else:
            pt = fam.early_f0
            if pt is None or pt[0] is not x0:
                rec = self._memo_get(x0) or {}
                i_n = rec.get('i')
                if i_n is None:
                    P = _tran_core.passes(self, x0, 'i')
                    if P is not None:
                        i_n = P['i']
                    else:
                        with _evalhint.evaluating('i'):
                            i_n = ctx.arr(self.cir.i(x0, self.epar))
                pt = fam.early_f0 = (x0, -(i_n + ctx.src(ctx.tn)))
            xn = np.asarray(x0, dtype=float)
            F1 = (_DD[0] * (Y[0] - xn) + _DD[1] * (Y[1] - xn) + _DD[2] * (Y[2] - xn)) / h
            rhs = _c_times(real[0], F1, _est_pattern(self, F1.shape[0])) + pt[1]
            iref = ctx.iref
            est_r = real[2](np.concatenate((rhs[:iref], rhs[iref + 1:])))
            err, ek = fam.normalised(arm.x_last, Y[2], arm.h, est_r, kept=True)
        _paths.COUNTS[keys[0]] += 1
        if err > (arm.th if th is None else th):
            _paths.COUNTS[keys[1]] += 1
            raise _RadauAbort(err, float(np.max(np.asarray(ek))), arm.x_last, arm.h)

    def _radau_stall_check(self, arm, ctx, x0, Y, lims, real):
        """THE STALL CHECK (`radau_stall_check`, roadmap 297): where the
        transform's Newton ran its iterations on an armed attempt without
        converging, the early abort's test (`_radau_early_check`) at the
        iterate it stopped at, `Y`, against the stall's threshold, counted
        as the stall's: over it `_RadauAbort`, the attempt abandoned as an
        early abort is; else the caller's NoConvergenceError and the coupled
        Newton.  Not armed, or the threshold 0 (`stall_threshold`: 'auto'
        below `STALL_CHECK_FROM_N` unknowns): nothing.

        Why (plan 261 L16): on a 2-D mesh every fallback was the step over a
        pulse's edge, its estimate 45-63 once the coupled Newton had solved
        it exactly -- 2 s at 3 974 unknowns, 10 s at 8 105 -- only for the
        error test to reject it; at the first iterate the stages have moved
        as a linear response, which the embedded pair reads as exact
        (1e-10), and at the stalled iterate the estimate reads 92-130.  The
        loop in C makes it as `tc_stall`."""
        if arm is None:
            return
        th = stall_threshold(self)
        if th:
            self._radau_early_check(arm, ctx, x0, Y, lims, real, th, _STALL_KEYS)

    def _transform_loop(self, ctx, fz, Y, S, lims, Cr, Gr, reltol, abstol, maxit):
        """The transform's simplified Newton from the stages `Y` (updated in
        place, as their limiter states `S`): True once converged within
        `maxit` iterations.  Per iteration each stage's `q` and `K` at its
        own limiting state, the residual, the transform's solve (the step's
        frozen factors, `fz`; None: made each iteration), and per stage the
        step, the limiter and its snapshot; the test after the update.
        `_tran_radau_tc` runs it in C where it serves.

        A NON-FINITE RESIDUAL ENDS THE LOOP: False at once (counted
        `radau.transform:nonfinite`), the stages left at the last iterate,
        whose devices gave it.  The factors are frozen, so a NaN in the
        residual is a NaN in every later update and residual: the loop
        cannot converge from there, and it ran on to `maxit` evaluating the
        devices at NaN -- rich3 under Radau 97 iterations, 0.29 s of a
        0.40 s attempt; todd3 at reltol / 10 84 (plan 261 L65).  The coupled
        Newton after it starts from its own seed either way; the early abort
        and the stall check read the last iterate where they read NaN.  The
        C bails at that residual (its right-hand side not finite, or a flag
        raised) and this loop decides."""
        h, iref = ctx.h, ctx.iref
        arr, red, src, tstage, m = (ctx.arr, ctx.red, ctx.src, ctx.tstage,
                                    ctx.m)
        epar = self.epar
        tk = self.toolkit
        for _ in range(maxit):
            ## each stage's q and K read ONCE, at its own limiting state
            qi_all, Ki_all = [], []
            for j in range(3):
                if S[j] is not None:
                    state_restore(S[j])
                P = _tran_core.passes(self, Y[j], 'qi')
                if P is not None:
                    qi_all.append(P['q'])
                    Ki_all.append(-(P['i'] + src(tstage[j])))
                else:
                    with _evalhint.evaluating('q', 'i'):
                        qi_all.append(arr(self.cir.q(Y[j], epar)))
                        Ki_all.append(-(arr(self.cir.i(Y[j], epar))
                                        + src(tstage[j])))
            R, _J = self._coupled_stage_system(ctx, qi_all, Ki_all)
            if not np.isfinite(R).all():
                _paths.COUNTS['radau.transform:nonfinite'] += 1
                return False
            dY = fz.solve(R) if fz is not None else self._radau_transform_solve(R, Cr, Gr, h)
            scale = 0.0
            for i in range(3):
                if S[i] is not None:
                    state_restore(S[i])
                di = dY[i * m:(i + 1) * m]
                Y_prev = Y[i]
                Y_trial = Y_prev + tk.insert(di, iref, 0.0)
                Y_new = self.cir.limit(Y_trial, Y_prev, epar)
                Y[i] = Y_new
                if lims:
                    S[i] = limiter_snapshot(lims)
                step_i = red(np.asarray(Y_new) - np.asarray(Y_prev))
                scale = max(scale, np.max(np.abs(step_i)))
            if self._stages_converged(Y, S, lims, scale, reltol, abstol, red):
                return True
        return False
