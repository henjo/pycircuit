# Copyright (c) 2008 Pycircuit Development Team
# See LICENSE for details.

import math
import time

import numpy as np


from pycircuit.circuit.analysis import *
from pycircuit.circuit import _evalhint
from pycircuit.circuit import pcnr as _pcnr
from pycircuit.circuit._limiting import (limit_sync, stateful_limiters)
from pycircuit.circuit.simwarnings import (
    AccuracyWarning,
    ConvergenceWarning,
    UsageWarning,
    warn,
)
## The clamp the step controller applies to every accepted step, the force-accept
## path in `solve()` included: one bound, named once.  `stepcontroller` imports
## nothing from this package, so this is import-safe at module level.
## History: `doc/transient_history.md`, `transient.py`.
from pycircuit.circuit.stepcontroller import (LTE_ALGEBRAIC_MODES,
                                              MAX_GROWTH_RATIO,
                                              IntegralController,
                                              MIN_SHRINK_RATIO,
                                              RETRY_ORDER_MIN,
                                              RETRY_ORDER_MODES,
                                              charge_floor,
                                              normalised_error)
## THE THEMES `Transient` is assembled from (`_tran_*.py`, 2026-10-01; the
## review's O8) -- the stepping loop, its policy and the Parameters stay
## here.
from pycircuit.circuit import _tran_newton
from pycircuit.circuit._tran_newton import _EarlyAbort, _EarlyArm, _StepNewton
from pycircuit.circuit._tran_branch import _BranchCheck
from pycircuit.circuit.linearsolver import (
    MIN_N_FOR_STRUCTURAL_KLU,
    MIN_N_FOR_STRUCTURAL_KLU_OP_AND_STAGES,
)
from pycircuit.circuit import _packed, _paths, _tran_companion, _tran_core, _tran_loop_c, _tran_newton_c
from pycircuit.circuit._tran_companion import _CompanionModel
from pycircuit.circuit._tran_history import _RunHistory, results_matrix
from pycircuit.circuit._tran_grid import OutputGrid, SavedRows, resample_uniform
from pycircuit.circuit._tran_result import DeviceCurrents, TransientResult, resolve_save
from pycircuit.circuit.toolkit import numeric as _numeric_toolkit
from pycircuit.circuit._tran_predictor import _StagePredictor
from pycircuit.circuit._tran_initial import _InitialState
from pycircuit.circuit._tran_fang import _CoupledLTE
from pycircuit.circuit._tran_pcnr import _PCNRSteps
from pycircuit.circuit._tran_stages import _SequentialStages
from pycircuit.circuit._tran_glm import _NordsieckGLM
from pycircuit.circuit._tran_radau import _RadauAbort, _RadauArm, _RadauStages
from pycircuit.circuit._tran_events import _StepEvents

## STAGE 2a -- BLAS held at one thread for the whole run (`_blas`: why, where
## else -- PSS, DC's dense LU -- and the measurements).  Re-exported here for
## `shooting.pss` and the API (`blas_single_thread_available`).
from pycircuit.circuit._blas import _single_threaded_blas
from pycircuit.circuit._blas import blas_single_thread_available  # noqa: F401 (the API's name)


#: What a Radau run's saved charge-device currents are, said once a run
#: (`_tran_result.DeviceCurrents`): each device's own collocation derivative,
#: which at a node add to the run's equation only as well as the stage solve
#: converged, over the step -- on the gold decks up to about 2 % of the node's
#: current at fast edges with the cost transform, a few tenths of a percent
#: with the dense Newton; the multistep methods' close to the run's own.
_RADAU_CURRENTS = (
    "save: under Radau a device's charge current is its own collocation derivative, which at a "
    "node adds up to the circuit's equation only as well as the stage solve converged, divided by "
    "the step: measured up to about 2 % of the node's current at fast edges with radau_transform "
    "(a few tenths of a percent without). Gear-2, trap and Euler close to the run's own equations.")


class TransientStatistics(object):
    """What a transient run actually did, as opposed to what it returned.

    Without these counts a run that takes 40x more steps than expected is
    indistinguishable, from the outside, from one that does not.

    On the COUPLED path a persistently failing point raises BY DESIGN (F13):
    its steps are solved, not rejected for error, so its only force-accept
    is a step the excursion veto (`max_dv_step`) still refused after
    `_CoupledSteps.max_reject` retries.  `rejected_steps` counts failed Newton
    attempts too, on every path.

    The force-accept counter is the one to read first.  It counts steps accepted
    with an unbounded truncation error, and it should be zero on every
    circuit measured -- so a non-zero value is the run telling you that part of
    its own result is not error-controlled.

    History: `doc/transient_history.md`, `TransientStatistics`.
    """

    __slots__ = ('accepted_steps', 'rejected_steps', 'newton_iterations',
                 'force_accepts', 'order_drops', 'breakpoints_hit',
                 'gmin_rescues', 'state_events_hit', 'state_event_cuts',
                 'branch_screens', 'branch_points', 'chord_fallbacks',
                 'early_aborts', 'bypassed_evaluations',
                 'min_step', 'max_step', 'solve_seconds', 'total_seconds')

    def __init__(self):
        self.accepted_steps = 0
        self.rejected_steps = 0
        self.newton_iterations = 0
        self.force_accepts = 0
        self.order_drops = 0
        self.breakpoints_hit = 0
        ## P18: failed time points recovered by the continuation ladder.
        self.gmin_rescues = 0
        ## E7: state events landed (a step cut to a declared crossing, the
        ## history restarted there) and the secant re-solves it took
        self.state_events_hit = 0
        self.state_event_cuts = 0
        ## `branch_check`: steps whose `rank C` fell below its structural
        ## value (screened), and those a re-solve found a second root of.
        ## ⚠ Both must be in `__slots__`: without them `_branch_count` raises
        ## on the first screen of every `solve`, and the check catches its
        ## own error and switches itself off.
        ## History: `doc/transient_history.md`, `TransientStatistics`.
        self.branch_screens = 0
        self.branch_points = 0
        ## `chord_jacobian`: steps whose chord iterations stopped contracting
        ## and were handed to the full Newton
        self.chord_fallbacks = 0
        ## `early_abort`: attempts abandoned at their first Newton iterate
        ## (each one of `rejected_steps` too)
        self.early_aborts = 0
        ## `bypass`: device evaluations the bypass skipped (each linearized
        ## at its device's last full evaluation instead)
        self.bypassed_evaluations = 0
        self.min_step = None
        self.max_step = None
        self.solve_seconds = 0.0
        self.total_seconds = 0.0

    def _note_step(self, dt):
        self.min_step = dt if self.min_step is None else min(self.min_step, dt)
        self.max_step = dt if self.max_step is None else max(self.max_step, dt)

    def as_dict(self):
        return {k: getattr(self, k) for k in self.__slots__}

    def __repr__(self):
        pct = (100.0 * self.solve_seconds / self.total_seconds
               if self.total_seconds else float('nan'))
        return (
            'accepted %d, rejected %d (%.1f%% of attempts), Newton iterations %d '
            '(%.1f per accepted step)\n'
            'force-accepts %d, order drops %d, breakpoints hit %d, '
            'state events landed %d (%d cuts)\n'
            'step %.4g .. %.4g s\n'
            'time %.3f s total, %.3f s in the Newton solve (%.1f%%)'
            % (self.accepted_steps, self.rejected_steps,
               100.0 * self.rejected_steps
               / max(1, self.accepted_steps + self.rejected_steps),
               self.newton_iterations,
               self.newton_iterations / max(1, self.accepted_steps),
               self.force_accepts, self.order_drops, self.breakpoints_hit,
               self.state_events_hit, self.state_event_cuts,
               self.min_step if self.min_step is not None else float('nan'),
               self.max_step if self.max_step is not None else float('nan'),
               self.total_seconds, self.solve_seconds, pct))


#: What `Transient._glm_startup` did, for a caller that LINEARISES it (the
#: shooting's GLM period map, `_PeriodWalks._glm_startup_linearisation`): the
#: start time, the substep, the substep count, the substep states, each
#: substep's converged stages, and the Runge-Kutta method that took them.
from pycircuit.circuit._tran_glm import GLMStartupTrace  # noqa: F401  (re-exported)


class LastStep:
    """What the last `Transient.solve_timestep` left, for a caller that
    drives the steps itself (the shooting: `_InnerTransient.solve_timestep`,
    `_PeriodWalks`); `Transient.last_step` hands one out.

    ⚠ READ-ONLY AND LIVE, NOT A RECORD: each field is the transient's own
    object, not a copy.  The next step overwrites it, and the periodic
    gauge shift moves a stage method's `Y[-1]` -- which IS the step's `x`
    -- in place; so read it before the next step and copy what must
    outlive it.  (A snapshot would not be bit-identical to the reads it
    replaces, for exactly that reason.)

    Multistep: `C` (the charge Jacobian at the solution), `Geq` (the
    companion conductance), `coeffs` (the companion coefficients of the
    integrator that ACTUALLY ran -- Euler's on an order-dropped step).
    Stage methods: `Y` (stage states, full width), `K` (stage
    derivatives).  Nordsieck GLM: `nordsieck_in` (the vector the step
    entered with, after its rescale), `rho` (that rescale, `h / h_prev`; 1
    when none), `nordsieck` (the vector it left), `restarted` (it began
    afresh past the run's opening), `startup` (the last startup's
    `GLMStartupTrace`; None after `_glm_startup_override`)."""
    __slots__ = ('_tr',)

    def __init__(self, tr):
        self._tr = tr

    C = property(lambda self: self._tr._Cmat)
    Geq = property(lambda self: self._tr._Geq)
    coeffs = property(lambda self: self._tr._companion_coeffs)
    Y = property(lambda self: self._tr._rk_Y)
    K = property(lambda self: self._tr._rk_K)
    nordsieck_in = property(lambda self: self._tr._glm_Q_in)
    rho = property(lambda self: getattr(self._tr, '_glm_rho', 1.0))
    nordsieck = property(lambda self: self._tr._glm_Q[0])
    restarted = property(
        lambda self: bool(getattr(self._tr, '_glm_restarted', False)))
    startup = property(lambda self: self._tr._glm_startup_trace)


class TransientStepError(NoConvergenceError, RuntimeError):
    """A time point that could not be solved even at `minstep`, after the
    continuation rescue.  Both a `NoConvergenceError` and a `RuntimeError`,
    so a caller written against either catches it.

    History: `doc/transient_history.md`, `TransientStepError`."""


## ---------------------------------------------------------------------------
## THE STEP FAMILIES -- what differs between integrators in the one stepping
## loop of `Transient._solve` (`_SteppingLoop`).  The loop owns everything else: breakpoints, `tend`, the failure ladder and rescue, the
## excursion veto, the rejection budget and force-accept, state events, the
## bookkeeping of an accepted step.  A family supplies:
##
##   attempt(X, t, h, hold, provided_function) -> (x_new, h_taken, J)
##       one step from X[-1] (`hold`: its size is imposed), or raises
##       NoConvergenceError
##   judge(X, x_new, h, J, clamped)  ->  (ok, h_next)  its error test
##   h_after_force(h, h_next)  ->  the step after a force-accept
##   next_breakpoint(t), after_accept(landing), finish()
##
## and its retry budget at one time point: `max_retries` attempts in all, of
## which `max_reject` may be rejections for error -- then the step is
## force-accepted.
## History: `doc/transient_history.md`, `transient.py`.
## ---------------------------------------------------------------------------

class _StepFamily(object):
    """What the step families share unless they say otherwise: the
    breakpoints are the transient's own, a step is one `solve_timestep` from
    `X[-1]` at the size asked, a force-accept takes the step the error test
    proposed, and nothing is kept between accepts or after the run."""

    def next_breakpoint(self, t):
        ## (the run's end merges a corner within `minbreak` of it)
        return self.tr._next_breakpoint(t, self.run.tend)

    def attempt(self, X, t, h, _hold, provided_function):
        x_new, _feval, J, _f = self.tr.solve_timestep(
            X[-1], t + h, provided_function=provided_function)
        return x_new, h, J

    def h_after_force(self, _h, h_next):
        return h_next

    def after_accept(self, landing):
        pass

    def finish(self):
        pass


class _LMMSteps(_StepFamily):
    """Linear multistep methods (euler, trap, theta, gear): a step is one
    companion-model Newton solve, judged by the step controller on the
    divided-difference charge LTE (`IntegralController` unless the caller
    injected one).

    ⚠ THREE REJECTIONS, THEN FORCE-ACCEPT -- SIX WHERE `lte_algebraic=
    'charge'` FLOORS A CURRENT.  Near a source corner the LTE estimate can stay above
    tolerance for arbitrarily small steps while the stored history is
    frozen; without a cap the step collapses and the solve grinds.  After
    `max_reject` the already-converged step is accepted (only its LTE was
    too high) with an order drop, so time advances and the history
    refreshes.  The controller's lower-band GROWTH retries (a too-accurate
    step redone larger, F14) are not rejections and do not count here.
    'charge''s floor makes a loop-closing current's estimate fall below
    tolerance at a corner, after up to five rejections (gm2: 714, 227, 44,
    4.8 times its tolerance), where the third cut those retries off;
    without the floor ('judge', 'skip', or no such current) the estimate
    may never fall, and six let gm3's step under 'judge' shrink to minstep
    and fail where three force-accept it (2026-10-13)."""

    max_reject = 3
    ## (the budget of a run whose currents `lte_algebraic='charge'` floors,
    ## set on the instance)
    max_reject_charge = 6
    ## F14: the growth retries count here, bounding over/under alternation
    max_retries = 10

    def __init__(self, tr, run):
        self.tr, self.run = tr, run
        if tr._lte_charge() is not None:
            self.max_reject = self.max_reject_charge
        if getattr(tr, 'step_controller', None) is None:
            from pycircuit.circuit.stepcontroller import IntegralController
            tr.step_controller = IntegralController()
            ## Marked so the coupled family can tell this apart from a
            ## controller the CALLER injected.  Without the distinction, any
            ## object that ran an LMM run first presents this auto-created
            ## controller to a coupled run, which then refuses a controller
            ## nobody asked for.
            ## History: `doc/transient_history.md`, `_LMMSteps.__init__`.
            tr._step_controller_is_auto = True
        ## ITEM 2+.3 / STAGE 12A: applied to whichever controller is in use,
        ## including one the caller injected, and re-applied every run so a
        ## running maximum or a band cannot leak from a previous solve.
        tr.step_controller.set_relref(tr.par.relref)
        tr.step_controller.set_lte_band(tr.par.lte_gamma_min,
                                        tr.par.lte_gamma_max,
                                        tr.par.lte_eta)
        tr.step_controller.set_retry_order(tr.par.retry_order)
        th = tr.par.early_abort
        if th and not th >= 1.0:
            raise ValueError(f"early_abort must be 0 (off) or at least 1, not {th!r}")
        if tr.par.lte_jacobian not in ('auto', 'converged', 'seed'):
            raise ValueError("lte_jacobian must be 'auto', 'converged' or 'seed', "
                             f"not {tr.par.lte_jacobian!r}")

    def judge(self, X, x_new, h, J, clamped):
        tr, run = self.tr, self.run
        inp = tr._lte_inputs(
            x_new, X[-1], J, h, run.abstol, run.max_step,
            ## STAGE 12A -- a truncated step is not LTE-limited, so Fang's
            ## lower bound must not try to grow it
            clamped=clamped, x_hist=X[-1:-4:-1])
        ## THE ERROR TEST ON THE SEED'S FACTORS (`Transient.lte_jacobian`):
        ## J^-1 Eg by the chord's own factors the attempt's Newton held
        ## (`_newton`, `_tran_newton_c`), J not made (None)
        fac = tr.__dict__.pop('_lte_fac', None)
        if fac is not None:
            inp['linsolver'] = fac
            _paths.COUNTS['lte:seed'] += 1
        return tr.step_controller.evaluate_step(**inp)

    def h_after_force(self, h, _h_next):
        ## the clamp every accepted step obeys -- 4b's point is that the
        ## force-accept must not bypass it
        return min(self.run.max_step, h * MAX_GROWTH_RATIO)


class _StageSteps(_StepFamily):
    """Runge-Kutta methods (radau, trbdf2, esdirk43) and Nordsieck GLMs:
    self-starting, so no divided-difference LTE -- a step is judged by the
    method's own embedded estimate, the filtered `_rk_est` the step leaves
    (a GLM delivers `_glm_error_estimate` through the same slot).  Accept at
    ``err <= 1``, the RMS over the unknowns of ``est / (reltol ref +
    abstol)``; after an accepted step the next is ``h * clamp(0.9
    err^(-1/(p+1)), 0.5, 2)`` with ``p = EMBEDDED_ORDER`` (TR-BDF2 2(3) ->
    1/3, Radau 5(3) -> 1/4), so one anomalous estimate cannot swing the step
    wildly.  After a REJECTED step the retry is sized as the multistep
    family's: by the WORST unknown's normalised error, at the order the
    point's tries measured (`retry_order`), the shrink bounded by
    `MIN_SHRINK_RATIO` -- see `judge`.  No history to freeze at a corner,
    so more rejections are meaningful than for an LMM.

    ⚠ `ref` IS THE MULTISTEP FAMILY'S `relref`, default 'sigglobal': each
    unknown against the largest value of its unit group (node voltages,
    branch currents) so far.  A pointwise reference collapses to
    `lte_iabstol` wherever a source's branch current crosses zero, and that
    row then sets the step: on a hard-driven diode TR-BDF2 takes 1537
    attempts under 'pointlocal' and 324 under 'sigglobal', for the same
    error.  The price is where the pointwise reference had over-delivered:
    esdirk43 on a rectifier at reltol 1e-6 is 2e-6 V off under
    'pointlocal', 4e-5 under 'sigglobal'.  'pointlocal' is
    ``max(|x_new|, |x_n|)``, as in the multistep family and radau5.
    `TRTOL` is NOT applied: these are the embedded pairs' own estimates,
    not a divided difference to be over-estimated.

    The running maximum takes ACCEPTED points only (`X[-1]` at each
    judgement); a candidate counts for its own judgement, so a rejected
    step's overshoot never loosens the rest of the run.
    History: `doc/transient_history.md`, `_StageSteps`."""

    max_reject = max_retries = 12
    SAFETY, K = 0.9, 0.5

    def __init__(self, tr, run):
        self.tr, self.run = tr, run
        n = tr.cir.n
        self.keep = [i for i in range(n) if i != tr.irefnode]
        from pycircuit.circuit.stepcontroller import RELREF_MODES
        if tr.par.relref not in RELREF_MODES:
            raise ValueError("relref must be one of %r, not %r"
                             % (RELREF_MODES, tr.par.relref))
        self.relref = tr.par.relref
        if tr.par.retry_order not in RETRY_ORDER_MODES:
            raise ValueError(f"retry_order must be one of {RETRY_ORDER_MODES!r}, "
                             f"not {tr.par.retry_order!r}")
        self.retry_order = tr.par.retry_order
        th = tr.par.radau_early_abort
        if th and not th >= 1.0:
            raise ValueError(f"radau_early_abort must be 0 (off) or at least 1, not {th!r}")
        th = tr.par.radau_stall_check
        if th != 'auto' and (isinstance(th, str) or (th and not th >= 1.0)):
            raise ValueError(f"radau_stall_check must be 'auto', 0 (off) or at least 1, "
                             f"not {th!r}")
        ## (x_last, h, worst) of the last rejection, None after an acceptance;
        ## the order the last retry measured, for 'carried'
        self._retry = self._q_carried = None
        ## (the early abort's ``(x_n, f0)`` at the point its attempts leave:
        ## `_RadauStages._radau_early_check`)
        self.early_f0 = None
        self.n_nodes = len(tr.cir.nodes)
        self.running = None
        ## an adaptive run asks the step for its estimate; a fixed grid leaves
        ## the flag as the caller set it
        if not run.fixed:
            tr._rk_want_est = True

    def _reference(self, x_last, x_new):
        """The `ref` in ``reltol ref + abstol``, per `relref` (see the class
        note): the running maximum over the ACCEPTED points, `x_last` folded
        in, then the candidate `x_new` for this judgement only."""
        from pycircuit.circuit.stepcontroller import sigglobal_reference
        last = np.abs(np.asarray(x_last, dtype=float))
        new = np.abs(np.asarray(x_new, dtype=float))
        if self.relref == 'pointlocal':
            return np.maximum(last, new)
        self.running = last if self.running is None \
            else np.maximum(self.running, last)
        ref = np.maximum(self.running, new)
        if self.relref == 'alllocal':
            return ref
        return sigglobal_reference(ref, self.n_nodes)

    def normalised(self, x_last, x_new, h, est, kept=False):
        """``(err, ek)``: the estimate `est` of the step from `x_last` to
        `x_new` normalised as `judge` judges it -- each kept unknown's
        ``est / (reltol ref + abstol)`` (`ek`) and their RMS (`err`).
        `judge`'s, and the early abort's at the transform's first iterate
        (`_RadauStages._radau_early_check`; `kept`: `est` holds the kept
        unknowns alone, in their order)."""
        tk = self.tr.toolkit
        ## (`lte_algebraic='charge'`'s floor, as the LMM error test's)
        abstol = charge_floor(self.run.abstol, self.tr._lte_charge(),
                              self.tr.par.lte_chgtol, h)
        wt = (self.tr.par.reltol * tk.array(self._reference(x_last, x_new))
              + tk.array(abstol))
        ## (`normalised_error`: a 0/0 entry is 0, not a NaN that rejects the
        ## step and then grows it)
        ek = tk.array(normalised_error(np.asarray(est) if kept else np.asarray(est)[self.keep],
                                       np.asarray(wt)[self.keep]))
        mask = self.tr._lte_mask()
        if mask is not None:
            ek = ek * np.asarray(mask, dtype=float)[self.keep]
        return float((tk.sum(ek * ek) / len(self.keep)) ** 0.5), ek

    def judge(self, X, x_new, h, _J, _clamped):
        err, ek = self.normalised(X[-1], x_new, h, self.tr.toolkit.array(self.tr._rk_est))
        p = int(self.tr.base_integrator.EMBEDDED_ORDER) + 1
        if err <= 1.0:
            self._retry = None
            grow = self.SAFETY * (err if err > 1e-16 else 1e-16) ** (-1.0 / p)
            return True, h * min(1.0 / self.K, max(self.K, grow))
        ## THE RETRY (2026-10-13; Andreas: "Build for the family";
        ## doc/hdl_roadmap_260824.md, 131).  A rejection used to shrink by the
        ## accepted step's law -- the RMS, at the fixed order p, bounded by K
        ## -- and at a loop-closing source current's corners it ran out: the
        ## RMS dilutes one unknown 7x over its tolerance to ~1.1, each retry
        ## shrank ~12 %, and the twelfth rejection forced the step (radau, 27
        ## gold decks at lte_chgtol 1e-18: 2 190 forced, gm19 failing on a
        ## singular matrix).  Now the multistep family's retry
        ## (`stepcontroller`, `RETRY_ORDER_MIN`): the WORST unknown's error,
        ## from the point's second try at the order its two tries measured,
        ## the shrink bounded by MIN_SHRINK_RATIO; acceptance unchanged.
        ## Radau: 2 190 -> 2 forced (4049osc's start, under every rule), gm19
        ## completes, 27 % less time for 10 % more steps, every gold column
        ## passing as before.
        worst = float(np.max(np.asarray(ek)))
        return False, self._retry_after(X[-1], h, worst, p)

    def _retry_after(self, x_last, h, worst, p):
        """The step after a rejection whose worst unknown's normalised error
        is `worst`, the retry's order and record made (`_retry_order`):
        `judge`'s and an early abort's (`reject_early`) one law."""
        q = self._retry_order(x_last, h, worst, p)
        self._retry = (x_last, h, worst)
        return h * max(MIN_SHRINK_RATIO, (self.SAFETY ** p / worst) ** (1.0 / q))

    def reject_early(self, abort):
        """An attempt abandoned at the transform's first iterate
        (`_RadauAbort`): a rejection at its estimate there, the retry sized
        as `judge` sizes one (`_retry_after`).  Returns the next step."""
        p = int(self.tr.base_integrator.EMBEDDED_ORDER) + 1
        return self._retry_after(abort.x_last, abort.h, abort.worst, p)

    def _retry_order(self, x_last, h, worst, p):
        """The order the retry after this rejection is sized by: `p` at a
        point's first rejection; from its second (the previous try left the
        same accepted state, `x_last` by identity, and was larger) the order
        the two tries measured, ``ln(e1/e2)/ln(h1/h2)`` clamped to
        ``[RETRY_ORDER_MIN, p]`` -- `StepController._retry_exponent`'s rule
        on the worst unknown.  Unlike that rule, a worst error that did not
        fall since the previous try is retried at `p` (as measured, R).
        `retry_order` 'assumed' keeps `p`; 'carried' takes the last measured
        order at a first rejection too."""
        if self.retry_order == 'assumed':
            return p
        prev = self._retry
        if (prev is not None and prev[0] is x_last
                and prev[1] > h * (1.0 + 1e-9) and prev[2] > worst > 0.0):
            q = min(max(math.log(prev[2] / worst) / math.log(prev[1] / h),
                        RETRY_ORDER_MIN), p)
            self._q_carried = q
            return q
        if self.retry_order == 'carried' and self._q_carried is not None:
            return min(self._q_carried, p)
        return p

    def finish(self):
        if not self.run.fixed:
            self.tr._rk_want_est = False


class _CoupledSteps(_StepFamily):
    """`coupled_lte=True`: Fang, "A New Time-Stepping Method for Circuit
    Simulation" (DAC 2013).  The solution and the step size are solved
    TOGETHER at each time point (`fang_timestep`, Figure 4's two-stage
    Newton), so there is no backup due to LTE -- the step size is solved, not
    retried, and `judge` always accepts; the solved step carries forward as
    the next guess (Figure 3).  The LTE is eq (6)'s solution-space estimate
    (`SolutionLTEController`), not the charge divided difference; see
    `doc/fang_stage12_conclusions.md` sec. 3.  A held step (landing, `tend`,
    a fixed grid, an event cut) has nothing to solve for; one whose LTE
    stays over the band returns unconverged and goes the way of a Newton
    failure -- smaller, and at `minstep` it raises.  So the only rejection
    the loop can make of a coupled step is the excursion veto.

    ⚠ TLINE WAVEFRONT ARRIVALS AND THE KINK DISCIPLINE ARE THIS FAMILY'S.
    A source corner reaching a delay line re-emerges at the far end TD later
    as a from-zero kink in an ALGEBRAIC variable that no element reports, so
    each corner schedules {corner + TD, corner + 2*TD} as breakpoints, and a
    landing empties the step ring (cold-start semantics for eq (6)).  History
    that straddles such a kink poisons the solution-space LTE (h cancels:
    err = 1/(TRTOL*reltol) = 1428.6 on the JAX probe; a ~10 fs crawl, 113
    points to cross one edge here).  The LMM family's integrator-side LTE
    decays with h and never livelocks, and applied there the reset MOVED the
    pulsed-RC comparison 9.8e-4 -> 5.4e-3 V (test_coupled_breakpoints) -- so
    it is gated on delay lines and on this family, by measurement."""

    max_reject = max_retries = 10

    def __init__(self, tr, run):
        import heapq
        self.tr, self.run = tr, run
        self._heapq = heapq
        ## R1 HARDENING: the sigglobal running maximum would otherwise
        ## survive on the cached controllers across runs of one object
        for ctrl in (getattr(tr, 'step_controller', None),
                     getattr(tr, '_fang_controller', None)):
            if ctrl is not None and hasattr(ctrl, 'set_relref'):
                ctrl.set_relref(tr.par.relref)
        ## the coupled step's once-per-run setup (`Transient._fang_setup`)
        tr._fang_run = tr._fang_setup(tr.par.coupled_method)
        ## F5: the 'auto' band sentinel resolved once, to Fang's values
        self.band = tr._coupled_band()
        self.tline_tds = sorted({float(e.iparv.TD)
                                 for _nm, e in tr.cir.elements.items()
                                 if type(e).__name__ == 'TLine'})
        self.arrivals = []
        self.seen_corners = set()

    def next_breakpoint(self, t):
        tr, run = self.tr, self.run
        t_break = tr._next_breakpoint(t, run.tend)
        if self.tline_tds:
            if t_break < run.tend and t_break not in self.seen_corners:
                self.seen_corners.add(t_break)
                for td in self.tline_tds:
                    for k in (1, 2):
                        arrival = t_break + k * td
                        if arrival < run.tend:
                            self._heapq.heappush(self.arrivals, arrival)
            guard = t + tr.par.minbreak * max(abs(t), 1.0)
            while self.arrivals and self.arrivals[0] <= guard:
                self._heapq.heappop(self.arrivals)
            if self.arrivals:
                t_break = min(t_break, self.arrivals[0])
        self.t_break = t_break
        return t_break

    def attempt(self, X, t, h, hold, provided_function):
        tr, run = self.tr, self.run
        ## THE STEP MAY NOT GROW PAST THE BREAKPOINT: fang solves for its own
        ## h and could grow across the corner the entry h cleared (measured
        ## on the pulsed TLine: landing 8.9e-12 PAST it -- a straddled kink).
        ## Capping at the gap makes growth land exactly ON it.  A fixed grid
        ## keeps the caller's step uncapped.
        cap = run.max_step
        if not run.fixed and self.t_break < float('inf'):
            gap = self.t_break - t
            if gap > 0.0:
                cap = min(run.max_step, gap)
        gamma_min, gamma_max, eta = self.band
        x_new, h_solved, iters, converged = tr.fang_timestep(
            X[-1], t, h, X[-1:-4:-1],
            provided_function=provided_function,
            hold_h=hold, grid_locked=run.fixed,
            method=tr.par.coupled_method,
            gamma_min=gamma_min, gamma_max=gamma_max, eta=eta,
            hmin=tr.par.minstep, max_step=cap)
        ## STAGE 12-3: the inner Newton iterations are real work, counted
        ## for a failed attempt too
        tr.statistics.newton_iterations += int(iters)
        if not converged:
            raise NoConvergenceError(
                'coupled transient: the (x, h) Newton did not converge at '
                't=%g s, h=%g s (or a held step stayed over the LTE band)'
                % (t, h))
        return x_new, h_solved, None

    def judge(self, _X, _x_new, h, _J, _clamped):
        ## THE SOLVED STEP CARRIES FORWARD -- the whole point of the method
        ## (gate 12B-0: writing anything else here took 151,176 steps where
        ## the standard path takes 4,067, and the count did not move with
        ## `reltol`)
        return True, max(h, self.tr.par.minstep)

    def after_accept(self, landing):
        ## COUPLED KINK DISCIPLINE (see the class note): a landing empties
        ## the step ring, on delay-line circuits only
        if landing and self.tline_tds:
            self.tr._dt_last = None
            self.tr._dt_last2 = None

    def finish(self):
        self.tr._fang_run = None


#: THE STATE MANIFEST (the C stepping loop plan's stage R2a, 2026-10-10):
#: every attribute a stepping loop writes on the transient, by its role --
#: MEASURED, not read off the code: a write census and a first-access trace
#: over the benchmark cases and every step family (doc/hdl_roadmap_260824.md,
#: section 99); `test_run_state.py` fails on a write it does not declare.
#:   'carried'  a step leaves it and the next step reads it: what one step
#:              hands the next -- the state a C loop marshals;
#:   'run'      decided once a run, at its setup or lazily at its first
#:              step: R2b's one run context;
#:   'step'     written and then read within one step -- parked on the
#:              transient between the step's pieces: R2c's one setup and one
#:              write-back.
#: The loop's own state between attempts (`t`, `h`, `landing`, ...) is on
#: `_SteppingLoop`, not here.
_RUN_STATE = {
    ## carried
    '_qlast': ('carried', 'q at the last accepted point: the companion history'),
    '_iqlast': ('carried', 'the companion current at the last accepted point'),
    '_dt_last': ('carried', 'the last accepted step'),
    '_dt_last2': ('carried', 'the accepted step before it'),
    '_is_first_step': ('carried', ('drop the order on the next step (a breakpoint landed, '
                                   'a force-accept)')),
    '_no_history': ('carried', 'true until the run\'s first step is accepted'),
    '_pred_hist': ('carried', 'the predictor\'s accepted points'),
    '_pred_fast': ('carried', 'the fast predictor\'s memo of that history'),
    '_C_cache': ('carried', 'C at the last converged point, with its x: reused when x repeats'),
    '_C_pattern': ('carried', ('a C the evaluation core wrote on its pattern (or a tuple of a '
                               'stage step\'s C\'s, the C stage Newton\'s), with the pattern: '
                               'the branch screen reads only those entries of that C')),
    '_dev_memo': ('carried', 'the device evaluations of this step and the previous one'),
    '_branch_cmax': ('carried', 'the branch check\'s running bound on C'),
    '_glm_Q': ('carried', 'the Nordsieck vector after the last accepted step'),
    '_glm_prev': ('carried', 'the last GLM step\'s stage values (its error estimate)'),
    '_glm_restarted': ('carried', 'the GLM restarted (a breakpoint, a rejection)'),
    '_glm_rho': ('carried', 'the GLM\'s step ratio'),
    ## run
    '_tran_core': ('run', 'the evaluation core\'s plan, its stamp and a call counter'),
    '_newton_c': ('run', 'the C Newton\'s record'),
    '_newton_c_no': ('run', 'why the C Newton declined, kept until the stamp moves'),
    '_radau_c': ('run', 'the C Radau stage solve\'s record'),
    '_stage_klu': ('run', ('the StructuralKLU a fully implicit tableau\'s coupled stage Newton '
                           'solves on (set by the PSS for its walks, or by a plain run: '
                           '`_run_stage_klu`)')),
    '_stage_klu_run': ('run', ('a plain run\'s own stage KLU: (the topology, the size, the '
                               'StructuralKLU or None)')),
    '_radau_tc': ('run', 'the C Radau transform loop\'s record'),
    '_sens_c': ('run', ('the C shooting sensitivities\' record, on a shooting walk\'s inner '
                       'transient')),
    '_stagewalk_c': ('run', ('the C stage walk\'s context (its struct, buffers, predictor '
                            'state), on a shooting walk\'s inner transient')),
    '_pred_c': ('run', 'the C predictor\'s state for a coupled stage step\'s seeds'),
    '_tc_end': ('step', ('the step\'s end passes the C transform loop made, with their stamp: '
                        'taken by `_stage_end_passes` in the same step')),
    '_passes_no': ('run', 'why the passes\' C declined, kept until the stamp moves'),
    '_has_limiters': ('run', 'whether any element limits its Newton step'),
    '_jacobian_expensive': ('run', 'the \'auto\' Newton options\' verdict on the circuit'),
    '_newton_tol_cache': ('run', 'the Newton tolerances per unknown'),
    '_row_names_cache': ('run', 'the reduced system\'s row names'),
    '_lte_mask_cache': ('run', 'the error test\'s algebraic-unknown mask'),
    '_lte_charge_cache': ('run', 'the error test\'s capacitive-loop currents, with the size'),
    '_default_linearsolver': ('run', 'the linear solver, made at the first solve'),
    '_branch_rank0': ('run', 'the branch check\'s structural rank'),
    '_branch_generic': ('run', 'the branch certificate\'s generic C and pattern'),
    '_branch_cert': ('run', 'the branch certificate\'s data'),
    '_branch_const': ('run', 'the branch check\'s constant part'),
    '_branch_varying': ('run', 'the branch check\'s varying part'),
    '_j_unread': ('run', 'the loop\'s mark: no attempt reads its Jacobian'),
    '_lte_seed': ('run', 'the loop\'s mark: the error test on the seed\'s factors (`lte_jacobian`)'),
    '_first_iterate': ('run', 'the loop\'s mark: the full Newton takes its first iterate (`linear_newton`)'),
    '_pred_wmemo': ('run', 'the predictor\'s weights, by step ratios'),
    '_memo_rolling': ('run', 'whether the device memo has started rolling'),
    '_rk_want_est': ('run', 'whether the stage family wants the error estimate'),
    '_fang_run': ('run', 'the coupled (Fang) family\'s run'),
    '_glm_startup_trace': ('run', 'the GLM startup\'s trace'),
    'statistics_glm_startups': ('run', ('the GLM startups counted (a statistic kept on the '
                                        'transient, not in `statistics`)')),
    ## step
    '_q_cache': ('step', 'the companion: q at the point being solved'),
    '_iq': ('step', 'the companion current'),
    '_Geq': ('step', 'the companion conductance'),
    '_Cmat': ('step', 'the companion\'s C'),
    '_companion_coeffs': ('step', 'the integrator\'s coefficients for this step'),
    '_effective_method': ('step', 'the integrator this step uses (Euler on an order drop)'),
    'active_integrator': ('step', 'that integrator'),
    '_dt': ('step', 'the step being attempted'),
    '_early_arm': ('step', 'the early abort armed for the attempt (`_EarlyArm`); removed after it'),
    '_lte_fac': ('step', 'the chord\'s factors the attempt\'s error test takes (`lte_jacobian`); removed by it'),
    '_radau_arm': ('step', 'the Radau early abort armed for the attempt (`_RadauArm`); removed after it'),
    '_u_memo': ('step', 'the step\'s source values'),
    '_pred_pending': ('step', 'the predictor\'s pending point'),
    '_conv_session': ('step', 'the converged point\'s evaluation session'),
    '_rk_Y': ('step', 'the stage values'),
    '_rk_K': ('step', 'the stage derivatives'),
    '_rk_est': ('step', 'the stage error estimate'),
    '_glm_Q_in': ('step', 'the GLM step\'s input Nordsieck vector'),
    '_glm_Q_at_entry': ('step', 'its copy, for a retry'),
}


#: LANDING AHEAD's stretch (`_SteppingLoop._corner_size`): a breakpoint at most
#: this many times the size asked away is landed on in one step -- the error
#: test's aim is 0.9**p of its tolerance, so a 1.1x step of order 2 meets
#: ~0.97 of it where the prediction holds
LAND_STRETCH = 1.1

#: THE STEP LADDER's kept factors (`Transient.step_ladder`, `_cholklu`'s THE
#: KEPT FACTORS, within its BUDGET): around a corner a run on the ladder
#: cycles through ~7-8 matrices -- the cut's step, the regrowth at each
#: ratio, the approach and the landing -- and its first steps make one
#: matrix each; twelve held keep the corners' while the first steps' age
#: out (the IBM grids' factorizations: `doc/hdl_roadmap_260824.md`, 360)
LADDER_KEEP = 12


def _ladder_rung(h, anchor, minstep):
    """THE STEP LADDER's rung for an asked size `h`: the largest `anchor` x
    2^-k not over `h` (within 1e-9 of it: that rung), halved exactly --
    loop.c's `ladder_rung` bit for bit -- or `h` itself where `h` is not
    below the anchor, not positive, or the rung would fall under
    `minstep`."""
    if not (h > 0.0 and anchor > 0.0) or h >= anchor:
        return h
    r = anchor
    lim = h * (1.0 + 1e-9)
    while r > lim:
        r *= 0.5
    return r if r >= minstep else h


class _SteppingLoop:
    """THE ONE STEPPING LOOP of `Transient._solve`, over a step family
    (`_LMMSteps`, `_StageSteps`, `_CoupledSteps`), the same for every
    method.  Each attempt is placed (`where`: a breakpoint, `tend`), taken
    (`take`: smaller on a Newton failure, the rescue at `minstep`), judged
    (`judge`: the family's error test, the excursion veto, the rejection
    budget and the force-accept), cut to a declared state event (`event`)
    and accepted (`accept`).  A phase returning False ends the attempt --
    `where` the run; the others retry from `where` at the size they set.

    What lives between attempts is here, not on the transient: `t`, `h`,
    `landing` (this attempt ends on a breakpoint, or the last one landed a
    state event) and `order_drop` (the last step was force-accepted) --
    both mean "do not fit a 2nd-order polynomial through this point" and
    take effect on the NEXT attempt, which, after a rejection, is the retry
    of the same point -- this time point's `rejects` / `point_retries`, the
    state-event secant cuts in flight (`ev_iter`, E7), and `imposed` (the
    next attempt's size was imposed: an event cut, the excursion veto); and
    the steps the run could not take as asked (`fixed_fallbacks`,
    `forced`), warned once after it.

    F14 (doc/transient_review_260820.md): a lower-band GROWTH retry -- the
    controller redoing a too-ACCURATE step larger -- is a voluntary redo,
    not a failure, and must not trip the force-accept (on a QUIESCENT
    circuit the opening ramp's growth retries would reach it and warn
    spuriously).  Over-tolerance rejections strictly shrink in every
    controller, growth retries return only behind a strict-growth guard, so
    `h_next > h` tells them apart; the family's `max_retries` bounds both
    against pathological alternation.

    Split out of `_solve` (2026-10-01), statement for statement.

    THE COUPLINGS A TWIN OF THIS LOOP MUST COPY (the C stepping loop plan's
    stage R2d, 2026-10-10; what it carries between steps: `_RUN_STATE`):

    * THE STEP'S SIZE, WHO DECIDED IT -- three flags, each set by one phase:
        `clamped` (`where`)  where the step must END decided it: a
                             breakpoint landed on (adaptive) or `tend`;
        `imposed` (`take`, `judge`, `event`)  the NEXT attempt's size was
                             imposed: a state-event cut, the excursion veto,
                             or a Newton failure's smaller retry of a step
                             already held; cleared by `accept`;
        `hold` (`where`)     `clamped or fixed or imposed`: the coupled
                             family must not solve this size back up.
      `landing` (`where`, `event`, `accept`) and `order_drop` (`judge`) both
      mean "drop the order on the next attempt"; `where` hands them on as
      `tr._is_first_step` (its meaning, not its name: `_RUN_STATE`).
    * THE ORDER DROP'S PATH: `where` -> `tr._is_first_step` -> the
      integrator's `check_order_drop` -> `tr._effective_method` (the step's
      companion) -> `accept`'s `order_drops` count.
    * THE VETO AFTER AN ACCEPT: `judge` asks the family first, whose error
      test RECORDS the step in the controller as accepted; the excursion
      veto (`_excursion_ratio`) may then turn it into a rejection, the
      controller's record left as the accept made it.  A twin keeps that
      order: the controller's accept, then the veto.
    * THE RETRY'S "SAME POINT" is object identity: the controller compares
      its last rejection's `x_last` with this attempt's (`X[-1]`, by `is`)
      to measure the retry's order (`stepcontroller._retry_exponent`).  A
      twin needs an index of the accepted points instead -- and the periodic
      shift (PSS) edits `X`'s last entries in place, so the index must move
      there too, or a shifted point would read as the same point.
    * `X` IS BOTH THE OUTPUT AND THE HISTORY: `accept` appends to it, the
      family and the controller read its last entries.
    History: `doc/transient_history.md`, `Transient._solve`."""

    def __init__(self, tr, family, run, X, tend, timestep, provided_function):
        self.tr, self.family, self.run = tr, family, run
        self.X, self.timelist = X, []
        ## what the run keeps of each accepted point as it goes, told of
        ## each (`OutputGrid`, `SavedRows`); None: the run keeps them all
        self.store = None
        self.tend, self.timestep = tend, timestep
        self.fixed = run.fixed
        self.provided_function = provided_function
        self.minstep = tr.par.minstep
        ## The opening ramp exists to stop the ONE step the controller cannot
        ## check from dominating the run.  Under `fixed_timestep` there is no
        ## controller and the step is never adapted, so ramping would not
        ## open small and grow -- it would run the ENTIRE simulation at
        ## `timestep*1e-3`, a thousand times more steps for a result the
        ## caller explicitly asked to be uniform.
        ## History: `doc/transient_history.md`, `Transient._solve`.
        self.h = timestep if self.fixed else min(tr._opening_step(timestep),
                                                 run.max_step)
        ## THE STEP LADDER's anchor (`Transient.step_ladder`): the run's
        ## `max_step` where on, 0.0 where off -- `_corner_size` reads it
        self.ladder = 0.0 if self.fixed else tr._step_ladder(family, run)
        self.t = 0.0
        self.landing = self.order_drop = self.landing_ahead = False
        self.rejects = self.point_retries = 0
        self.fixed_fallbacks, self.forced = [], []
        self.ev_iter = 0
        self.imposed = False
        ## NOTHING READS A FIXED MULTISTEP STEP'S JACOBIAN: `judge` returns
        ## before the family's error test, `event` does nothing, and the
        ## other pieces only carry it (PSS's steps and the adaptive test do
        ## read theirs).  For this loop and the pieces as defined, every
        ## attempt's converged point is then evaluated without G (`want_j`
        ## in `_solve_timestep`; speed round 9, C0) -- a stand-in for any of
        ## them, on the instance or the class, may read J, and gets it.
        G, me = _paths.genuine, __name__
        self.j_unread = bool(
            _tran_core.SKIP_UNREAD_J and self.fixed and type(self) is _SteppingLoop
            and type(tr) is Transient and type(family) is _LMMSteps
            and not ('solve_timestep' in tr.__dict__ or '_solve_timestep' in tr.__dict__
                     or '_attempt_step' in tr.__dict__)
            and all(G(getattr(_SteppingLoop, m), '_SteppingLoop.' + m, me)
                    for m in ('execute', 'where', 'take', 'judge', 'event', 'accept'))
            and G(_LMMSteps.attempt, '_StepFamily.attempt', me)
            and G(Transient.solve_timestep, 'Transient.solve_timestep', me)
            and G(Transient._solve_timestep, 'Transient._solve_timestep', me)
            and G(Transient._attempt_step, 'Transient._attempt_step', me))
        ## THE ERROR TEST ON THE SEED'S FACTORS (`Transient.lte_jacobian`
        ## 'seed'): an adaptive Gear-2 run's attempts (the method its
        ## accuracy was measured on; its order drops' Euler steps with it),
        ## for this loop and the pieces as defined -- `_newton` (or the C
        ## Newton) holds the chord's factors for `judge`, and the converged
        ## point is evaluated without G (`_solve_timestep`); a stand-in for
        ## any of them, on the instance or the class, may read J, and gets it.
        asked = tr.par.lte_jacobian
        self.lte_seed = bool(
            (asked == 'seed' or (asked == 'auto' and tr.cir.n >= _tran_newton.LTE_SEED_FROM_N))
            and not self.fixed and type(self) is _SteppingLoop
            and type(tr) is Transient and type(family) is _LMMSteps
            and type(tr.base_integrator).__name__ == 'Gear2Integrator'
            and not ('solve_timestep' in tr.__dict__ or '_solve_timestep' in tr.__dict__
                     or '_attempt_step' in tr.__dict__)
            and all(G(getattr(_SteppingLoop, m), '_SteppingLoop.' + m, me)
                    for m in ('execute', 'take', 'judge'))
            and G(_LMMSteps.attempt, '_StepFamily.attempt', me)
            and G(_LMMSteps.judge, '_LMMSteps.judge', me)
            and G(Transient.solve_timestep, 'Transient.solve_timestep', me)
            and G(Transient._solve_timestep, 'Transient._solve_timestep', me)
            and G(Transient._attempt_step, 'Transient._attempt_step', me))
        ## THE FIRST ITERATE ACCEPTED (`Transient.linear_newton`): this
        ## run's multistep steps -- `_newton` and the C Newton read the mark
        self.first_iterate = tr._linear_newton(family)
        ## (the stepping loop in C, `_tran_loop_c`: its state on this loop,
        ## or None where the loop never tries it -- `attach` says which)
        self.c = _tran_loop_c.attach(self)

    def execute(self):
        ## (marked for this loop's attempts alone: `j_unread`, `lte_seed`)
        tr = self.tr
        if self.j_unread:
            tr._j_unread = True
        if self.lte_seed:
            tr._lte_seed = True
        if self.first_iterate:
            tr._first_iterate = True
        try:
            while self.t < self.tend:
                ## (the attempts the stepping loop in C makes, fixed or
                ## adaptive, where it can: `_tran_loop_c`)
                if self.c is not None and _tran_loop_c.run(self):
                    continue
                if not self.where():
                    break
                if not (self.take() and self.judge() and self.event()):
                    continue
                self.accept()
        finally:
            if self.j_unread:
                tr.__dict__.pop('_j_unread', None)
            if self.lte_seed:
                tr.__dict__.pop('_lte_seed', None)
                tr.__dict__.pop('_lte_fac', None)
            if self.first_iterate:
                tr.__dict__.pop('_first_iterate', None)
            self.family.finish()

    def where(self):
        """1. Where this attempt may end.  False: the run is over.

        A breakpoint is a discontinuity (a VPulse corner): the step is
        truncated to land exactly on it, and the step after it drops the
        order -- `_is_first_step` means "do not trust a 2nd-order polynomial
        through this point", not "there is no history": the rings keep
        rolling, and the controller is handed `_no_history` (true only at
        the genuine start of a run) so a truncated step is still checked (a
        pulse train fires four per period; a sine none since stage 4g(a),
        `Sin.next_event`)."""
        tr, t, h = self.tr, self.t, self.h
        ## (roadmap 137: a residue under `minbreak` at the run's end is
        ## rounding, not a step -- the adaptive twin of the grid's rule below)
        mb = tr.par.minbreak * max(abs(self.tend), 1.0)
        if not self.fixed and self.tend - t <= mb:
            return False
        ## (this attempt starts on the breakpoint the last one landed on)
        on_corner = self.landing and abs(t - self.t_break) <= 1e-12 * max(abs(t), 1e-300)
        if self.landing or self.order_drop:
            tr._is_first_step = True
        self.order_drop = False
        t_break = self.t_break = self.family.next_breakpoint(t)
        if not self.fixed:
            h = self._corner_size(t, h, t_break, on_corner)
        if self.fixed:
            ## STAGE 4h -- UNDER `fixed_timestep` THE GRID WINS: a breakpoint
            ## does not move it (a truncation would be permanent and
            ## collapse the step geometrically), but crossing one still drops
            ## the order.  `<=`, TOLERANCED: `t` accumulates by `+= h`, so an
            ## edge exactly on a grid point is a float knife-edge (measured:
            ## the drop fired at the first edge and missed every later one).
            ## History: `doc/transient_history.md`, `Transient._solve`.
            self.landing = t_break <= t + h * (1.0 + 1e-9)
        elif t + h > t_break or self.landing_ahead:
            h = float(t_break - t)
            self.landing = True
        else:
            self.landing = False
        ## STAGE 12A -- was this step's size chosen, or imposed?
        clamped = self.landing and not self.fixed
        if t + h > self.tend:
            h = self.tend - t
            clamped = True
            ## what a uniform grid leaves at `tend` is rounding residue, not
            ## a step (a final 2.033e-20 s step against 1e-6 ones)
            if self.fixed and h <= 1e-9 * self.timestep:
                self.h = h
                return False
        elif not self.fixed and self.tend - (t + h) <= mb:
            ## a step ending within `minbreak` short of the end ends AT it:
            ## max-size steps accumulate to an ulp or two under `tend` (a
            ## final 2e-22 s step against 5e-9 ones, schmitecl)
            h = self.tend - t
            clamped = True
        self.h, self.clamped = h, clamped
        ## a step whose size was decided by where it must land is HELD: the
        ## coupled family has nothing to solve for (F3: unheld, its final
        ## step grew past `tend` in 5 of 6 configurations)
        self.hold = clamped or self.fixed or self.imposed
        return True

    def _corner_size(self, t, h, t_break, on_corner):
        """An adaptive attempt's size against the breakpoint ahead.

        THE CORNER'S START (`Transient.corner_cut`): the first step from the
        breakpoint just landed on is at most `corner_cut` x min(the size
        asked, the gap to the next breakpoint) -- the first-order step after a
        corner, taken at the size asked, carried the run's largest error
        against a reference (ibmpg3t: 0.236 mV, 0.049 with the cut), and the
        cut reads exact corner times and the controller's size alone.

        LANDING AHEAD (`Transient.land_ahead`): a breakpoint beyond this step
        but within two of it (and before the run's end) is stretched onto --
        a landing -- where it is at most `LAND_STRETCH` x the size asked and
        within `max_step`, else reached in two equal steps (half the way
        now).  Without it the step ending just short of a corner left the
        remainder, down to 1e-4 of a step, as the next one: a size that is
        the difference t_break - t turns the step times' rounding (~1e-19 s)
        into differences of 1e-3 .. 1e-1 between two runs whose solves round
        differently, and the steps after it ramp up at the growth cap.

        THE STEP LADDER (`Transient.step_ladder`, `ladder` the run's anchor):
        first the size asked is rounded down to a rung, `max_step` x 2^-k
        (`_ladder_rung`), the cut's size after it too, and the approach to a
        breakpoint is a rung at most half the way (then the landing) in place
        of two equal halves -- so a run comes back to the same few step sizes,
        and on a linear grid to the same matrices, whose factors are kept
        (`LADDER_KEEP`).  A smaller step than the error test allows: none
        larger is taken.

        Returns the size; `landing_ahead` set where it stretched."""
        par = self.tr.par
        self.landing_ahead = False
        a = self.ladder
        if a:
            h = _ladder_rung(h, a, self.minstep)
        rem = float(t_break - t)
        cut = par.corner_cut
        if cut and on_corner:
            h = min(h, cut * min(h, rem))
            if a:
                h = _ladder_rung(h, a, self.minstep)
        if par.land_ahead and h < rem < 2.0 * h and rem < self.tend - t:
            if rem <= LAND_STRETCH * h and rem <= self.run.max_step:
                self.landing_ahead = True
            else:
                h = _ladder_rung(0.5 * rem, a, self.minstep) if a else 0.5 * rem
        return h

    def take(self):
        """2. Take it: smaller on a Newton failure, or where the attempt was
        abandoned at its first Newton iterate (`early_abort`).  False: retry
        smaller."""
        tr, h = self.tr, self.h
        tr._dt = h
        arm = self.early_arm()
        if arm is not None:
            if type(arm) is _RadauArm:
                tr._radau_arm = arm
            else:
                tr._early_arm = arm
        try:
            self.x_new, self.h, self.J = tr._attempt_step(
                self.family, self.X, self.t, h, self.hold,
                self.provided_function)
        except _EarlyAbort as abort:
            ## THE EARLY ABORT (`Transient.early_abort`): the attempt's error
            ## estimate at its first iterate was already over the threshold.
            ## A rejection at that error, as `judge` makes one -- the
            ## controller's shrink and retry record (`reject_early`), the
            ## point's counts -- its Newton's one iteration counted where it
            ## was abandoned
            tr.statistics.rejected_steps += 1
            tr.statistics.early_aborts += 1
            self.point_retries += 1
            self.rejects += 1
            ## (a Radau attempt's: its family's retry law, `judge`'s)
            if type(abort) is _RadauAbort:
                h_next = self.family.reject_early(abort)
            else:
                h_next = tr.step_controller.reject_early(abort.s, abort.err, abort.p)
            self.h = max(h_next, self.minstep)
            self.imposed = False
            return False
        except NoConvergenceError:
            ## (the rescue below is not armed)
            tr.__dict__.pop('_early_arm', None)
            tr.__dict__.pop('_radau_arm', None)
            ## A failed attempt is retried smaller: a rejection in all but
            ## name, and counted as one (F13).
            tr.statistics.rejected_steps += 1
            if self.fixed:
                ## STAGE 4h -- a fixed grid that cannot be honoured must say
                ## so (counted; one warning a run, after the loop -- until
                ## 2026-10-01 one per step, each with its own `t`, which
                ## Python's once-per-location filter cannot collapse; the
                ## review's X8)
                self.fixed_fallbacks.append((self.t, h * 0.25))
            h = h * 0.25
            ## a step whose size was imposed is retried smaller STILL
            ## imposed: the coupled family then solves the circuit only
            ## (unheld, its (x, h) Newton cost +25-38 % Newton iterations on
            ## the pulsed RC for no accuracy)
            self.imposed = self.hold
            if h >= self.minstep:
                self.h = h
                return False
            ## P18 phase 3 (+P25): the LAST resort -- the point is re-solved
            ## at `minstep` through the junction-gmin -> gshunt ->
            ## pseudo-transient chain, and only a converged solution flows on
            h = self.minstep
            self.x_new, self.h, self.J = tr._rescue_step(
                self.family, self.X, self.t, h, self.hold,
                self.provided_function)
        finally:
            tr.__dict__.pop('_early_arm', None)
            tr.__dict__.pop('_radau_arm', None)
        return True

    def early_arm(self):
        """The early abort armed for this attempt (`_EarlyArm`, which
        `_newton` and `_tran_newton_c.solve` read), or None.  Armed -- as
        loop.c's `take` arms it -- on an adaptive multistep step with history
        (two accepted points), while a rejection there would leave a full
        attempt in the point's budget (`max_reject`, `max_retries`), above
        `minstep`, under the integral controller with its default band, PCNR
        off."""
        tr, fam = self.tr, self.family
        if type(fam) is _StageSteps:
            return self.radau_arm()
        th = tr.par.early_abort
        if not th or self.fixed or type(fam) is not _LMMSteps or len(self.X) < 2:
            return None
        if not (self.rejects + 1 < fam.max_reject and self.point_retries + 1 < fam.max_retries
                and self.h > self.minstep):
            return None
        ctrl = tr.step_controller
        if (type(ctrl) is not IntegralController or tr.par.pcnr
                or (ctrl.lte_gamma_min, ctrl.lte_gamma_max, ctrl.lte_eta) != (0.0, 1.0, None)):
            return None
        return _EarlyArm(float(th), self.X[-1], self.h, self.clamped, self.run.abstol,
                         self.run.max_step)

    def radau_arm(self):
        """The Radau early abort armed for this attempt (`_RadauArm`, which
        the transform step reads: `_RadauStages._rk_step_transformed`), or
        None.  Armed on an adaptive stage-family step whose estimate the
        step makes (`_rk_want_est`), while a rejection there would leave a
        full attempt in the point's budget (`max_reject`, `max_retries`),
        above `minstep`."""
        tr, fam = self.tr, self.family
        th = tr.par.radau_early_abort
        if not th or self.fixed or not getattr(tr, '_rk_want_est', False):
            return None
        if not (self.rejects + 1 < fam.max_reject and self.point_retries + 1 < fam.max_retries
                and self.h > self.minstep):
            return None
        return _RadauArm(float(th), fam, self.X[-1], self.h)

    def judge(self):
        """3. Judge it: the family's error test, then the excursion veto
        (`max_dv_step` / `max_di_step`).  False: retry at the size set."""
        if self.fixed:
            self.h_next = self.timestep
            return True
        tr, family, h = self.tr, self.family, self.h
        ok, h_next = family.judge(self.X, self.x_new, h, self.J, self.clamped)
        ratio = tr._excursion_ratio(self.x_new, self.X[-1]) if ok else None
        vetoed = ratio is not None and ratio > 1.0
        if vetoed:
            ok, h_next = False, h * max(MIN_SHRINK_RATIO, 0.9 / ratio)
        if not ok:
            growth = h_next > h
            if self.point_retries < family.max_retries and (
                    growth or (self.rejects < family.max_reject
                               and h > self.minstep)):
                tr.statistics.rejected_steps += 1
                self.point_retries += 1
                self.rejects += 0 if growth else 1
                self.h = max(h_next, self.minstep)
                ## the bound decided this size, so the coupled family must
                ## not solve it back up (unheld, its (x, h) Newton grew
                ## straight past the bound again)
                self.imposed = vetoed
                return False
            if not growth:
                ## FORCE-ACCEPT (4b): the error is still over tolerance and
                ## the budget is spent; the converged step is taken with an
                ## order drop, and the run says so -- the accepted error is
                ## unbounded.
                tr.statistics.force_accepts += 1
                self.order_drop = True
                h_next = family.h_after_force(h, h_next)
                ## (one warning a run, after the loop: X8)
                self.forced.append((self.t, h, self.rejects))
        self.rejects = self.point_retries = 0
        self.h_next = h_next
        return True

    def event(self):
        """4. A declared state event inside the step: cut to it (E7) by the
        secant on the fraction and re-solve, holding the cut step; the
        landed step restarts the history as a corner does.  Not from the
        initial condition (`len(X) > 1`).  False: retry the cut step."""
        tr = self.tr
        if tr._ev_rows is not None and not self.fixed and len(self.X) > 1:
            evs = tr._state_event_step(self.X[-1], self.x_new, self.h,
                                       self.t + self.h, self.ev_iter,
                                       self.minstep)
            if evs is not None and evs[0] == 'cut':
                self.ev_iter += 1
                self.h = evs[1] * self.h
                self.imposed = True
                return False
            self.ev_iter = 0
            if evs is not None and tr.EVENT_RESTART_HISTORY:
                self.landing = True
        return True

    def accept(self):
        """5. Accept it, and size the next attempt."""
        tr, h = self.tr, self.h
        self.imposed = False
        ## a step is judged a landing by where it ENDED: a coupled step that
        ## grew onto the corner is one in every way that matters
        on_break = self.t + h >= self.t_break * (1.0 - 1e-12)
        self.landing = self.landing or on_break
        t = self.t = self.t + h
        self.X.append(copy(self.x_new))
        self.timelist.append(t)
        if self.store is not None:
            ## (the accepted attempt's companion, for `save`'s device currents;
            ## a stage step's, its step and stages: `DeviceCurrents`)
            step = tr._companion_coeffs
            if step is None and self.store.currents is not None:
                step = ('stage', h, tr._rk_Y[0], tr._rk_Y[1], False)
            self.store.advance(step)
        tr.statistics.accepted_steps += 1
        tr.statistics._note_step(h)
        if on_break:
            tr.statistics.breakpoints_hit += 1
        if tr._effective_method == 'EulerIntegrator' and \
                type(tr.base_integrator).__name__ != 'EulerIntegrator':
            tr.statistics.order_drops += 1
        if hasattr(tr.cir, 'accept_step'):
            tr.cir.accept_step(t, self.X[-1], tr.epar)
        tr._roll_history(self.x_new, h, self.X)
        self.family.after_accept(self.landing)
        self.h = (min(self.h_next, self.run.max_step) if not self.fixed
                  else self.timestep)


class Transient(_StepNewton, _BranchCheck, _CompanionModel, _RunHistory, _StagePredictor, _InitialState, _CoupledLTE, _PCNRSteps, _SequentialStages, _NordsieckGLM, _RadauStages, _StepEvents, Analysis):
    """Simple transient analysis class.

    NOT REENTRANT: one Transient object runs one solve at a time.  The run
    threads state through the instance (_dt, _dt_last, _qlast, _iqlast,
    _is_first_step, _q_cache, the cached controllers), and fang_timestep
    communicates the trial step to get_diff via self._dt -- sharing an object
    across threads or interleaving solves corrupts all of it silently.
    (Review hygiene note; the fields are reset per run, so SEQUENTIAL solves
    on one object are fine.)

    The time step is adaptive (LTE-controlled, capped by `timestep_max`);
    `fixed_timestep=True` keeps the caller's uniform grid instead.

    **Backend parity** (doc/backend_parity_260821.md is the ledger): this
    class and `JAXTransient` share their parameter vocabulary and their
    defaults -- Gear-2 integration on the standard path, tend/50 as the
    default step cap, the same tolerances, band, `relref` modes, `uic`/`ic`
    machinery (the JAX class binds these methods verbatim), `outputstep`,
    and `provided_function`.  The coupled research path (`coupled_lte=True`,
    Fang DAC 2013) and PCNR run on both backends, sharing the Gear-2
    default since P22's state-row mask (eq (6) measured on state rows
    only; algebraic rows are slaved through the Jacobian).
    CPU-only, with cause: every STAGE and MULTIVALUE method (radau, trbdf2,
    esdirk43, the Nordsieck GLMs -- `JAXTransient` takes the three LMM
    companions, euler, trap and gear, and nothing else) and the
    `nrsolver`/`scaler`/`linearsolver` strategy objects -- per-iteration
    Python dispatch that a traced loop cannot host, so `JAXTransient`
    refuses them permanently (P17).  JAX-only by design: `solve_batched`
    (P20) -- one compiled kernel integrating every lane of a parameter sweep
    concurrently; this class gets no imitation of it, because a Python loop
    over `Transient` is already expressible and honest about its cost.

    Each step solves the method's companion system ``i(x) + iq + u(t) = 0``
    (a stage method: its stages) by Newton (`_newton`, or the strategy
    objects above), the integrator supplying the companion current `iq` --
    Gear-2 by default (the `integrator` Parameter).

    Example: an RC network charging from zero (`uic=True`; the default
    starts from the DC operating point, where it already sits), with a
    time constant of 9.9 ms and a final value of 9.9 V at `net2`:

    >>> circuit.default_toolkit = numeric
    >>> c = SubCircuit()
    >>> n1 = c.add_node('net1')
    >>> n2 = c.add_node('net2')
    >>> c['Is'] = IS(gnd, n1, i=10)
    >>> c['R1'] = R(n1, gnd, r=1)
    >>> c['R2'] = R(n1, n2, r=1e3)
    >>> c['R3'] = R(n2, gnd, r=100e3)
    >>> c['C'] = C(n2, gnd, c=1e-5)
    >>> tran = Transient(c, uic=True)
    >>> res = tran.solve(tend=10e-3, timestep=1e-4)
    >>> expected = 9.9 * (1 - np.exp(-10e-3 / 9.9e-3))
    >>> bool(abs(res.v(n2, gnd)[-1] - expected) < 1e-2 * expected)
    True
    """

    def _get_integrator(self):
        from pycircuit.circuit.integrator import (Integrator, Gear2Integrator)
        integrator = getattr(self.par, 'integrator', None)
        if integrator is None:
            ## Gear-2 is the shipped default (P6, owner decision), the same
            ## method as the JAX backend: half the steps and half the
            ## wall-clock of Euler on the same circuit at the same
            ## tolerance, and the conformance harness pins the pair.  The
            ## coupled path uses it too, with eq (6) measured on state rows
            ## only (`_state_row_mask`, P22).
            ## History: `doc/transient_history.md`, `Transient._get_integrator`.
            return Gear2Integrator()
        if not isinstance(integrator, Integrator):
            raise TypeError(
                "integrator must be an Integrator instance (e.g. EulerIntegrator(), "
                "TrapezoidalIntegrator(), Gear2Integrator()), not %r" % (integrator,))
        return integrator

    #: THE SPD REDUCTION (`_cholklu`): a linear grid's matrix on CHOLMOD
    #: from `_cholklu.CHOLMOD_FROM` unknowns (`analysis.Analysis._SPD_PLAN`)
    _SPD_PLAN = True

    @property
    def _STRUCTURAL_KLU_MIN_N(self):
        """KLU on the circuit's structure from `MIN_N_FOR_STRUCTURAL_KLU`
        (40) unknowns on the multistep methods the C stepping loop serves
        (`_tran_core.FORMULA`: Gear-2, the default, Euler, trapezoidal,
        theta) -- their crossover, measured 2026-10-16; from
        `MIN_N_FOR_STRUCTURAL_KLU_OP_AND_STAGES` (150) on the stage methods
        TRBDF2 and ESDIRK43 (measured 2026-10-20: 40 lost on small decks)
        and Radau (measured 2026-10-24, roadmap 219: its C transform solves
        the KLU real factor since 215; 40 lost on small decks too); None,
        `min_n`, on the GLMs (not measured)."""
        integ = getattr(self.par, 'integrator', None)
        name = 'Gear2Integrator' if integ is None else type(integ).__name__
        if name in _tran_core.FORMULA:
            return MIN_N_FOR_STRUCTURAL_KLU
        if name in ('TRBDF2Integrator', 'ESDIRK43Integrator', 'RadauIIA3Integrator'):
            return MIN_N_FOR_STRUCTURAL_KLU_OP_AND_STAGES
        return None

    parameters = Analysis.parameters + \
        [Parameter(name='analysis', desc='Analysis name', 
                   #default='transient'),
                   default='tran'),
         Parameter(name='reltol', 
                   desc='Relative tolerance', unit='', 
                   default=1e-4),
         Parameter(name='iabstol', 
                   desc='Absolute current error tolerance', unit='A', 
                   default=1e-12),
         ## P2: same name and default as the JAX backend's Parameter.
         Parameter(name='TRTOL',
                   desc='LTE tolerance multiplier (lteratio in a commercial simulator): the '
                        'allowed truncation error is this many times the '
                        'Newton-solve tolerance',
                   unit='', default=7.0),
         ## NEWTON's x-tolerance on node rows, and nothing else.  Shared with `DC`,
         ## which uses the same value, so the operating point and the steps after it
         ## are solved to the same accuracy.
         ## ⚠ 1e-6 in DC, Transient, JAXTransient and PSS TOGETHER -- the four
         ## share one meaning and one default.  1e-12 is below what double
         ## precision can deliver on a node once ANY unknown in the circuit is
         ## large.  `lte_vabstol` is NOT this quantity.
         ## History: `doc/transient_history.md`, `Transient.parameters`.
         Parameter(name='vabstol',
                   desc='Absolute voltage error tolerance for the Newton solve',
                   unit='V',
                   default=1e-6),
         ## THE STEP CONTROLLER's tolerances, which are a different quantity: they
         ## apply to `lte = J^-1 Eg`, not to Newton's residual or its x-update.
         ##
         ## 1e-12.  `sigglobal` (the default `relref`) references every unknown to
         ## the largest signal in the circuit, so the reference cannot degenerate
         ## and the floor is never reached: `lte_vabstol` at 1e-6, 1e-9 and 1e-12
         ## gives **bit-identical** results under it.  **If you select
         ## `relref='pointlocal'`, this floor becomes load-bearing** (+8.5-9.2%
         ## steps at 1e-12) and 1e-6 may be the better choice for your circuit.
         ## History: `doc/transient_history.md`, `Transient.parameters`.
         Parameter(name='lte_vabstol',
                   desc='Absolute voltage tolerance for the local truncation error',
                   unit='V',
                   default=1e-12),
         Parameter(name='lte_iabstol',
                   desc='Absolute current tolerance for the local truncation error',
                   unit='A',
                   default=1e-12),
         ## What the RELATIVE part of the LTE tolerance is measured against --
         ## a commercial simulator's parameter of the same name, and its default.
         ##
         ## `pointlocal` references each unknown to itself, at this instant.  On a
         ## node carrying no signal that reference tends to zero, so the tolerance
         ## collapses to the absolute floor and the controller chases numerical
         ## noise on an idle node.
         ##
         ## `sigglobal` IS THE DEFAULT, as in a commercial simulator; all six
         ## integrator/formula combinations are monotone in both step count and
         ## error under it.  Measured at MATCHED ACCURACY (its error at a given
         ## `reltol` is ~1.5x larger, so equal `reltol` overstates the win):
         ##
         ##   euler 1.48-2.06x fewer steps, gear2 1.44-1.60x, trapezoidal 1.31-1.47x
         ## History: `doc/transient_history.md`, `Transient.parameters`.
         Parameter(name='relref',
                   desc="Reference for the relative LTE tolerance, for every "
                        "integrator: 'sigglobal' "
                        "(against the largest signal anywhere -- the default, as in "
                        "a commercial simulator), 'pointlocal' (each unknown against itself, "
                        "pycircuit's historical behaviour), or 'alllocal' (against "
                        "its own past maximum)",
                   unit='',
                   default='sigglobal'),
         ## The error test on ALGEBRAIC unknowns -- a branch current no charge
         ## depends on (a voltage source's, a controlled source's).  'charge'
         ## (the default since 2026-10-13): those that close a loop of
         ## capacitors and other such branches (MNA index 2: a source driving
         ## a MOS gate carries the gate charge's slope, whose estimate does
         ## not fall with the step) judged by the charge they move in a step,
         ## the absolute tolerance at least `lte_chgtol / h`
         ## (`stepcontroller.charge_floor`); every other unknown as under
         ## 'judge'.  'judge': every unknown alike -- those currents collapsed
         ## slowlatch's step, and on the 27 gold decks 384 steps were
         ## force-accepted over tolerance on 15 ('charge': none, every gold
         ## column and those currents as accurate as before, 8 % more steps).
         ## 'skip': every charge-free current left out, as ngspice judges only
         ## device charges -- it cost accuracy six tests measure (an HDL
         ## Laplace element, a VCO phase, a BJT turn-off ...), whose currents
         ## close no capacitive loop.  `doc/hdl_roadmap_260824.md`, 76.
         Parameter(name='lte_algebraic',
                   desc="The LTE test on algebraic branch currents (no charge "
                        "depends on them): 'charge' (those closing a capacitive "
                        "loop judged by the charge they move in a step), 'judge' "
                        "(as every unknown) or 'skip' (ngspice's)",
                   unit='',
                   default='charge'),
         ## 'charge''s floor, 1e-18 C: it binds where the step falls below
         ## picoseconds -- where such a current's estimate stops being
         ## truncation error -- and not at ordinary steps.  At 1e-15 C (built
         ## first) it was 0.7 mA at a 10 ps step: those currents' waveforms
         ## came out 3.2x less accurate than under 'judge' against fixed-step
         ## references (the median over 21 gold decks, up to 16x), near
         ## ngspice's; at 1e-18 C as accurate (median 1.00x, worst 1.6x).
         ## `doc/hdl_roadmap_260824.md`, 130.
         Parameter(name='lte_chgtol',
                   desc="The charge a current closing a capacitive loop may move "
                        "in a step in error (lte_algebraic='charge')",
                   unit='C',
                   default=1e-18),
         ## The order a rejected step's retry assumes (`stepcontroller.
         ## RETRY_ORDER_MODES`): 'assumed' every retry h^p; 'measured' (the
         ## default) from the second retry at a point the order its two tries
         ## measured; 'carried' the first retry too, at the order the last
         ## point measured.  The multistep and (since 2026-10-13) the stage
         ## family's (`_StageSteps._retry_order`).
         Parameter(name='retry_order',
                   desc="The error order a rejected step's retry is sized by: "
                        "'assumed' (the method's), 'measured' (from the second "
                        "retry at a point, the order its tries measured -- the "
                        "default) or 'carried' (the first retry too, at the "
                        "order the previous point measured)",
                   unit='',
                   default='measured'),
         ## THE EARLY ABORT (2026-10-14; Andreas: "Build it now";
         ## doc/hdl_roadmap_260824.md, 132): a multistep attempt whose error
         ## estimate at its FIRST Newton iterate -- the step's own chain on
         ## x1 and its charge, J^-1 by the seed's factorisation, which the
         ## Newton holds -- is already over this many times the tolerance is
         ## abandoned there as a rejection at that error, saving the rest of
         ## its Newton.  Measured on the 27 gold decks: 9 % fewer Newton
         ## iterations, ~6 % less solve time, no forced step, every gold
         ## column passing as before (`_SteppingLoop.take`).  0: off; else at
         ## least 1 (a smaller one would abandon steps the error test passes).
         ## THE DEFAULT 1.25 (2026-10-14; roadmap 134), was 2: every rejection
         ## that still ran to the end estimated 2 or less at its first
         ## iterate, and only 7 of 78 989 accepted attempts above 1.25 --
         ## 5.8 % fewer Newton iterations, 3.3-3.7 % less solve time, no
         ## forced step, no gold column moved across its pass, no deck more
         ## than 3 % slower; 1.5 and 1.1 each slowed a deck (todd3,
         ## slowlatch) by more than 5 %.
         Parameter(name='early_abort',
                   desc='A multistep attempt whose error estimate at its first '
                        'Newton iterate exceeds this many times the tolerance is '
                        'abandoned there as a rejection (0: never)',
                   unit='',
                   default=1.25),
         ## THE ERROR TEST'S JACOBIAN, OPT-IN (2026-11-05; Andreas: "1 opt-in
         ## 2 B' 3 wider nudges"; doc/hdl_roadmap_260824.md, 257).  The
         ## adaptive Gear-2 error test takes J^-1 Eg; 'converged' (the
         ## default) evaluates and factors J at the converged point for it --
         ## a second Jacobian a step beside the chord's at the seed.  'seed':
         ## an attempt whose sparse chord (KLU) converged within
         ## `_tran_newton.LTE_SEED_ITERS` iterations solves with the chord's
         ## own factors instead, its converged point evaluated for C and q
         ## alone; the Newton itself unchanged.  Gear-2 runs alone (the
         ## method its accuracy was measured on).  Measured (roadmap 257,
         ## and 258's gate with the C loop entering before the run's KLU
         ## numeric exists): jge under gear2 3.56 -> 2.89 s (1.23x), rich3
         ## 1.27x, gm19 1.22x, mux8 1.15x, voter25 1.13x, the 27 gold decks
         ## summed 14.9 -> 12.7 s (1.17x); 24 of 25 judged decks within 1.25x
         ## the spread that tolerance nudges of +-0.1..3 % give, toronto's
         ## worst edge 2 % past it -- an answer change, so off by default;
         ## taken as measured (Andreas, "B").  Inert without the sparse
         ## chord, on a fixed grid, for the other methods and the shooting.
         ## 'auto', THE DEFAULT (2026-11-07; Andreas, "Start with the seed";
         ## roadmap 287): 'seed' from `_tran_newton.LTE_SEED_FROM_N` (1 024)
         ## unknowns, where its refactors are the run's largest cost -- a
         ## 2-D mesh 1.48-1.53x, an active delay line 1.16x -- and 'converged'
         ## below, every gold deck's answers as they were.  Above the size its
         ## edges move as a +-0.1 % `reltol` nudge moves them (3.4 ps at worst
         ## on a 4 000-stage delay line, against 3.3 ns from a reltol/100 run).
         Parameter(name='lte_jacobian',
                   desc="The adaptive Gear-2 error test's Jacobian: "
                        "'converged' (evaluated and factored at the converged "
                        "point), 'seed' (where the sparse chord converged "
                        "within 3 iterations, the chord's own factors of the "
                        "seed's Jacobian -- faster, the answers move within "
                        "the tolerance's spread) or 'auto' (the default: "
                        "'seed' from 1 024 unknowns, else 'converged')",
                   unit='',
                   default='auto'),
         ## THE RADAU EARLY ABORT (2026-10-21; roadmap 159): an adaptive
         ## Radau attempt whose embedded estimate at the transform's first
         ## iterate, normalised as the step is judged, is over this is
         ## abandoned there as a rejection, its retry sized by the stage
         ## family's law -- not run to `maxiter` and the dense fallback
         ## first (`_RadauStages._radau_early_check`).  Measured at 2 on
         ## Radau's 20 decks: -32.5 % summed time (voter25 -72 %, todd3 -59,
         ## rich3 -36, gm19 -34, mux8 -24 %), the transform's dense fallbacks
         ## 736 -> 220, no gold column moved across its pass, no forced
         ## step; mike2 +6.8 % (a retry sized 1e-5 apart moves its step
         ## sequence: today's run under reltol * (1 +- 1e-5) spans the same
         ## range) -- under its line's +3 %, accepted by Andreas.  0: off.
         Parameter(name='radau_early_abort',
                   desc='An adaptive Radau attempt whose error estimate at its '
                        'first transform iterate exceeds this many times the '
                        'tolerance is abandoned there as a rejection (0: never)',
                   unit='',
                   default=2.0),
         ## THE STALL CHECK (2026-11-08; roadmap 297): an attempt the early
         ## abort armed whose transform Newton ran `maxiter` iterations
         ## without converging is judged by the early abort's check at the
         ## iterate it stopped at -- over the threshold it is abandoned as a
         ## rejection, as an early abort is; else the coupled Newton solves
         ## the step as before (`_RadauStages._radau_stall_check`).  Why: on a
         ## 2-D mesh every fallback was the step over a pulse's edge, 45-63x
         ## over its tolerance, which the coupled Newton solved exactly (0.4 s
         ## at 2 030 unknowns, 2 s at 3 974, 10 s at 8 105) for the error test
         ## to reject: the first iterate reads it as exact (1e-10), the
         ## stalled one 92-130.  'auto', THE DEFAULT (Andreas: "1"): 2 from
         ## `_tran_radau.STALL_CHECK_FROM_N` (1 024) unknowns, off below --
         ## on at every size it turned away fallbacks the small gold decks
         ## keep (todd3 1.2-1.7x slower).  A number: that threshold at every
         ## size; 0: off.  Armed only where `radau_early_abort` is.
         Parameter(name='radau_stall_check',
                   desc='An armed adaptive Radau attempt whose transform Newton '
                        'stalls (maxiter iterations, not converged) is judged at '
                        'the iterate it stopped at: an error estimate over this '
                        'many times the tolerance abandons it there as a '
                        "rejection, else the coupled Newton solves the step -- 'auto' "
                        '(the default: 2 from 1 024 unknowns, off below), a number '
                        '(at every size), 0 (never); armed only where '
                        'radau_early_abort is on',
                   unit='',
                   default='auto'),
         ## STAGE 12A -- Fang's acceptance band (DAC 2013 eq 15) and step-change
         ## damper (eq 16).  The defaults are the historical one-sided test, so
         ## nothing changes until a caller asks; see `StepController.set_lte_band`
         ## for why the paper's own 0.7/3.0 are not adopted as defaults.
         ## THE DEFAULT IS THE STRING 'auto', NOT A NUMBER, AND NOT None --
         ## F5's lesson (doc/transient_review_260820.md).  Every documented
         ## value is meaningful (0.0 disables the lower bound, 1.0 is the
         ## historical threshold, None disables the damper), so a numeric or
         ## None default cannot be told apart from an explicit request for it.
         ## 'auto' resolves per path: the standard
         ## controller maps it to (0.0, 1.0, None) inside set_lte_band, the
         ## coupled path maps it to Fang's (0.7, 3.0, 0.15) in _coupled_band.
         ## Any explicit value is honoured verbatim on both paths.
         ## History: `doc/transient_history.md`, `Transient.parameters`.
         Parameter(name='lte_gamma_min',
                   desc="Lower edge of the LTE acceptance band, as a fraction of "
                        "the LTE tolerance. A step whose normalised error falls "
                        "below this is redone LARGER, rather than accepted as "
                        "wasted work. 0 disables the lower bound. 'auto' (the "
                        "default) means 0 on the standard path, 0.7 (Fang) on "
                        "the coupled path.",
                   unit='',
                   default='auto'),
         Parameter(name='lte_gamma_max',
                   desc="Upper edge of the LTE acceptance band, as a fraction of "
                        "the LTE tolerance. 1.0 is the historical rejection "
                        "threshold; above 1 fewer steps are redone. 'auto' (the "
                        "default) means 1.0 standard, 3.0 (Fang) coupled.",
                   unit='',
                   default='auto'),
         Parameter(name='lte_eta',
                   desc="Relative limit on the change in step size between "
                        "consecutive steps, |dh| <= eta*h (Fang eq 16, ~0.15). "
                        "None leaves the change bounded only by zero stability. "
                        "'auto' (the default) means None standard, 0.15 coupled.",
                   unit='',
                   default='auto'),
         ## STAGE 12B -- how the coupled path corrects the step size.
         ##
         ## 'approx'   Fang sec. 3.4: the new step comes from the error RATIO
         ##            (eq 17) and the solution is corrected by eq (18).  The
         ##            default, and the one with the measured record.
         ## 'bordered' Fang eq (12)/(14), RETIRED: asking for it raises.
         ## History: `doc/transient_history.md`, `Transient.parameters`.
         Parameter(name='coupled_method',
                   desc="Step-size correction for coupled_lte=True: 'approx' "
                        "(Fang sec 3.4, the only one; 'bordered' is retired "
                        "and raises)",
                   unit='',
                   default='approx'),
         ## THE RADAU COST TRANSFORM.  radau5's eig(A^-1) split: one real and one complex m x m solve per
         ## SIMPLIFIED-Newton iteration instead of the dense 3m system, and the
         ## dense full Newton when it stalls.  Measured on a diode-loaded RC
         ## ladder: fixed step 1.74x at m = 102 and 3.05x at m = 402, the answer
         ## the same to the Newton tolerance (1.2e-5 at the defaults; the
         ## dense-vs-transform test pins 1e-9 at tight ones); adaptive 1.5x
         ## (m = 52) to 3.1x (m = 402), at most one fallback per run.
         ## Simplified Newton can stall on a strongly nonlinear step, and the
         ## dense solve is the correctness reference, so it is on where the
         ## Jacobian is the expensive part: 'auto' (the default since
         ## 2026-10-01) where the circuit's compiled Jacobian reaches
         ## `AUTO_JACOBIAN_CODE` (the measurements are there).
         ## History: `doc/transient_history.md`, `Transient.parameters`.
         Parameter(name='radau_transform',
                   desc="Solve each Radau IIA step by the eig(A^-1) cost "
                        "transform: one real and one complex m x m solve per "
                        "iteration instead of the dense 3m one, falling back "
                        "to the dense solve if it stalls. 'auto' (default): "
                        "on where the circuit's compiled device Jacobians are "
                        "expensive (compact models: up to 68 % faster), off "
                        "otherwise; True / False force it. With pcnr=True on a "
                        "circuit PCNR applies to, PCNR's dense coupled solve is "
                        "used instead (warned where the transform was asked "
                        "for).",
                   unit='', default='auto'),
         ## THE CHORD JACOBIAN on the multistep step's Newton (`ChordNewton`):
         ## the Jacobian -- `G` and the companion's `C` -- evaluated and
         ## factored once at the step's seed, the residual alone (`i`, `q`,
         ## the source) every iteration; the full Newton from the same seed
         ## where it stops contracting.  The step ends at the converged point
         ## exactly as the full Newton's does (`jacobian_only`), so the step
         ## controller, the branch check and the shooting read the same
         ## state.  'auto' (the default): on where the circuit's compiled
         ## Jacobian reaches `AUTO_JACOBIAN_CODE`.  Measured (2026-10-01): a compact
         ## MOSFET (PSP) common-source stage, whose `G` and `C` are 92 % of
         ## the solve -- gear transient 5.5 -> 3.4 s, gear PSS 23.7 -> 15.5 s
         ## (`G` 3.18 -> 2.0 a step), the same iterations, the answers 1e-13
         ## apart; van der Pol -6 %, a comparator oscillator -1 %, a
         ## switching PWM loop +15 % (29 fallbacks), a diode mixer twice the
         ## Newton iterations for 39 % fewer `G`.
         ## History: `doc/transient_history.md`, `ChordNewton`.
         Parameter(name='chord_jacobian',
                   desc="Multistep methods (gear, trap, euler, theta): hold "
                        "each step's Newton Jacobian at its seed (the chord "
                        "method), iterating on the residual alone, and fall "
                        "back to the full Newton where it stops contracting. "
                        "'auto' (default): on where the circuit's compiled "
                        "device Jacobians are expensive (compact models: "
                        "5-32 % faster), off otherwise; True / False force "
                        "it.",
                   unit='', default='auto'),
         ## STAGE 13 -- PCNR instead of limiting, on the transient path too.
         ## Off by default for the same measured reason as on DC: gate 13-4 puts
         ## it at +60-80% per Newton iteration, for a consistency these circuits
         ## do not currently need.
         Parameter(name='pcnr',
                   desc='Use Predictor/Corrector Newton-Raphson instead of '
                        'limiting (Aadithya et al.); off by default',
                   unit='', default=False),
         Parameter(name='maxiter',
                   desc='Maximum number of iterations', unit='',
                   default=100),
         Parameter(name='integrator',
                   desc='Integration strategy (an Integrator instance, e.g. '
                        "EulerIntegrator(), TrapezoidalIntegrator(), "
                        "Gear2Integrator()); default Gear2Integrator() -- "
                        'the same method the JAX backend defaults to (P6)',
                   unit='',
                   default=None),
         Parameter(name='uic',
                   desc='Use initial conditions (skip DC OP computation)', unit='',
                   default=False),
         Parameter(name='state_events',
                   desc='Land the circuit\'s declared STATE events (a VSwitch '
                        'window edge, `Circuit.state_events()`): a crossing '
                        'inside an accepted step cuts the step to the '
                        'crossing and restarts the history there, as a '
                        'source corner does',
                   unit='', default=True),
         ## STAGE 10.3 -- SPICE's `.ic`, for `uic=True`.
         ##
         ## A start from a vector of zeros leaves a whole class of circuit
         ## unstartable: an LC tank at zero is AT an equilibrium and stays there,
         ## and a latch at zero sits on its metastable point.  Neither can be
         ## simulated at all without a way to say where it starts.
         ##
         ## Node voltages only: element initial conditions are the elements'
         ## own `ic` -- see `_initial_state`.
         ## History: `doc/transient_history.md`, `Transient.parameters`.
         Parameter(name='ic',
                   desc="Initial node voltages, as {node: volts} (a name or a "
                        "Node instance): with uic=True the starting values; "
                        "without, held while the operating point is solved and "
                        "released at t = 0 (SPICE's .ic)",
                   unit='V',
                   default=None),
         Parameter(name='nodeset',
                   desc="Node voltages the operating point is solved from, as "
                        "{node: volts}: a solve with them held, then one without "
                        "(SPICE's .nodeset); not with uic=True",
                   unit='V',
                   default=None),
         Parameter(name='minbreak',
                   desc='Minimum time difference for breakpoint events', unit='s',
                   default=1e-14),
         ## LANDING AHEAD and THE CORNER'S START (`_SteppingLoop._corner_size`):
         ## an adaptive run's steps around a breakpoint (a source corner)
         Parameter(name='land_ahead',
                   desc='A breakpoint beyond the next step but within two of it is '
                        'stretched onto (at most 1.1x the step, within max_step) or '
                        'reached in two equal steps, so no step before it is a sliver',
                   unit='', default=True),
         Parameter(name='corner_cut',
                   desc='The first step from a breakpoint just landed on is at most '
                        'this fraction of the smaller of the size asked and the gap '
                        'to the next breakpoint (0: no cut)',
                   unit='', default=0.25),
         ## THE STEP LADDER (`_SteppingLoop._corner_size`, `_step_ladder`;
         ## `doc/hdl_roadmap_260824.md`, 350): an adaptive step's size rounded
         ## down to `max_step` x 2^-k, so the matrices of a linear grid recur
         ## and CHOLMOD's kept factors serve them -- on by default where the
         ## run's matrix is the SPD reduction's (Andreas, 2026-11-24)
         Parameter(name='step_ladder',
                   desc="An adaptive step's size is rounded down to max_step / 2**k "
                        "(the corner cut's and the approach to a breakpoint too), and "
                        "its CHOLMOD factors are kept: 'auto' -- a multistep run whose "
                        "matrix is the linear grid's SPD reduction --, True or False",
                   unit='', default='auto'),
         ## THE FIRST ITERATE ACCEPTED (`_linear_newton`, `_affine`;
         ## `doc/hdl_roadmap_260824.md`, 352): on a circuit whose step
         ## residual is affine in x the full Newton's first iterate is the
         ## step's solution to the solve's rounding, and the convergence test
         ## would spend a second evaluation and solve confirming it -- taken
         ## as it is where the step ladder's 'auto' takes CHOLMOD; a small
         ## circuit keeps the second iteration's refinement (it is cheap)
         Parameter(name='linear_newton',
                   desc="A multistep step's full Newton takes its first iterate as the "
                        "solution where the circuit is affine (every element's G and C "
                        "constant stamps, i and q their products, nothing limiting): "
                        "'auto' -- where the run's matrix is the linear grid's SPD "
                        "reduction on CHOLMOD --, True (any affine circuit) or False",
                   unit='', default='auto'),
         ## DEVICE BYPASS (SPICE's), OFF BY DEFAULT, GEAR-2 ALONE: a device the
         ## evaluation core evaluates (compiled, in a circuit the core serves)
         ## whose terminal voltages each moved within `reltol` * |v| + `vabstol`
         ## of its last full evaluation is not evaluated: it is LINEARIZED there
         ## (its currents and charges from that evaluation's, plus its G and C
         ## times the change) -- a Gear-2 run's stepping only (`_bypass_arm`);
         ## the operating point, the other methods and every other analysis
         ## evaluate every device.  An answer change within the run's
         ## tolerance, measured on the 27 gold decks: each one's error inside
         ## the spread a 0.1 % `reltol` nudge gives; jge 1.30x, the other large
         ## decks 1.01-1.07x (`doc/hdl_roadmap_260824.md`, 255; Radau left out
         ## there: one deck's edge outside its nudges' spread).
         ## `statistics.bypassed_evaluations` counts the evaluations skipped.
         Parameter(name='bypass',
                   desc='Device bypass (Gear-2 runs): a device whose terminal voltages '
                        'moved within reltol and vabstol of its last full evaluation is '
                        'linearized there instead of evaluated', unit='',
                   default=False),
         Parameter(name='minstep',
                   desc='Minimum timestep to prevent infinite loops', unit='s',
                   default=1e-18),
         ## STAGE 10.2 -- ask for a uniform output grid instead of resampling by
         ## hand.  `None` keeps the solver's own adaptive points, which is what
         ## every existing caller gets.
         Parameter(name='outputstep',
                   desc='Spacing of a UNIFORM output grid; None returns the '
                        "solver's own adaptive points. Results are interpolated "
                        'quadratically, to match the integrator -- see '
                        'resample_uniform.  The grid is made as the run goes, '
                        'so a long run holds the grid, not every step',
                   unit='s',
                   default=None),
         ## What a run keeps (`_tran_result`): every unknown by default.
         Parameter(name='save',
                   desc="The signals a run keeps, at the solver's own timestamps (on "
                        "outputstep's grid if one is asked for): a node's name for its "
                        "voltage, i(term) for a current with the name res.i() takes "
                        "(i(vin.plus), i(M1.d)). A device holding charge has its current "
                        "made during the run (Euler, trap, Gear-2; Radau with a warning: its "
                        "currents close a node only as well as its stage solve converged); at a start the run "
                        "imposed (uic, ic, x0) its first point is its static current. None "
                        'keeps every unknown',
                   unit='', default=None),
         ## The commercial-simulator-class VOLTAGE CHECK: on a purely resistive/
         ## algebraic network (a designer exploring an amplifier topology
         ## with Rs and controlled sources, no reactances yet) NO error
         ## estimator has anything to measure -- the charge-based LTE is
         ## identically zero and P22's mask excludes algebraic rows from the
         ## coupled band -- so the run samples at the step cap and nothing
         ## reports how coarse that is.  Bounding the PER-STEP node-voltage
         ## change controls output resolution directly, tracks the actual
         ## waveform (a slewing output gets dense points, a quiet one does
         ## not), and is robust where solution-LTE was not: |dv| ~ h*slew is
         ## h-proportional by construction, so it cannot h-cancel.
         Parameter(name='max_dv_step',
                   desc='Per-step node-voltage excursion bound (the commercial-'
                        'simulator-style voltage check), as a FACTOR: the bound '
                        'is max_dv_step * lte_vabstol (e.g. 2e11 at the '
                        "default 1e-12 bounds steps to 0.2 V); 'auto' "
                        'derives it from sampling theory (points_per_period), so it scales with the '
                        'tolerance family exactly as the LTE does. Factors '
                        'below 1 clamp to 1 (a bound below the Newton '
                        'accuracy measures noise). None disables. Controls '
                        'output resolution on circuits where no LTE exists '
                        '(resistive/algebraic networks).',
                   unit='',
                   default=None),
         Parameter(name='max_di_step',
                   desc='Per-step branch-current excursion bound, as a '
                        'FACTOR times lte_iabstol; the current-row sibling of '
                        "max_dv_step, same clamp-at-1 floor. 'auto' derives "
                        'the bound from sampling theory -- see '
                        'points_per_period. None disables.',
                   unit='',
                   default=None),
         ## THE SCIENTIFIC SETTING (owner request): N points per period of a
         ## sinusoid is per-step excursion <= 2*pi*swing/N, so 'auto' bounds
         ## the step to (2*pi/N) * max(static source swing, running signal
         ## maximum).  The source term (the signal_scale element hook)
         ## anchors the bound at signal BIRTH -- every running-reference
         ## scheme h-cancels there, the trap this file now documents three
         ## times -- and the running per-unit-group maximum grows the bound
         ## as an amplifier's output reveals gain the sources cannot know.
         Parameter(name='points_per_period',
                   desc="Sampling density behind max_dv_step/max_di_step = "
                        "'auto': at least this many points per period of a "
                        'full-swing sinusoid (per-step excursion '
                        '2*pi*swing/N). 64 resolves harmonics to ~20th '
                        'order with Nyquist margin.',
                   unit='',
                   default=64),
         ## The step cap (`timestep_max`) is DECOUPLED from `timestep` (owner
         ## decision): a shared value makes the step count on gentle circuits a
         ## property of the requested output density rather than of the error
         ## control.  `timestep` only sets the opening-step scale and the
         ## fixed_timestep grid.
         ## History: `doc/transient_history.md`, `Transient.parameters`.
         Parameter(name='timestep_max',
                   desc='Largest accepted timestep; None means tend/50, the '
                        'SPICE TMAX default. Decoupled from timestep, which '
                        'only sets the opening-step scale and the '
                        'fixed_timestep grid',
                   unit='s',
                   default=None),
         ## STAGE 3.  The opening step, which the controller must accept
         ## unevaluated because there is no history to difference against.  `None`
         ## means `timestep * 1e-3`; see `Transient._opening_step` for why opening
         ## at `timestep` made `reltol` unable to influence the answer at all.
         Parameter(name='firststep',
                   desc='Size of the first timestep; None means timestep*1e-3, '
                        'and a larger value is capped at timestep. The first '
                        'step cannot be error-checked, so taking it large lets '
                        'its error dominate the whole run.',
                   unit='s',
                   default=None),
         Parameter(name='bypasstol',
                   desc="The Python devices' own bypass tolerance (the Diode's "
                        'cache), with bypass; unset: none -- not the compiled '
                        "devices' bypass, which reads reltol and vabstol", unit='V',
                   default=None)]

    ## `irefnode` is not an argument: passing it fails loudly (F18).
    ## History: `doc/transient_history.md`, `Transient.__init__`.
    def __init__(self, cir, toolkit=None, **kvargs):
        ## `toolkit` is forwarded: `Transient(cir, toolkit=X)` runs on X, not
        ## on `cir.toolkit`.
        ## History: `doc/transient_history.md`, `Transient.__init__`.
        super(Transient, self).__init__(cir, toolkit=toolkit, **kvargs)

        ## ⚠ PCNR BOOKKEEPING IS INITIALISED HERE, NOT ONLY IN `_solve`.
        ## `_solve` resets these per analysis, which is right -- but SHOOTING
        ## never calls `_solve`: it drives `solve_timestep` directly on its own
        ## grid, and the PCNR paths read these attributes.  Defining them at
        ## construction makes every entry point safe, and `_solve`'s reset
        ## still gives each analysis a clean count.
        ## History: `doc/transient_history.md`, `Transient.__init__`.
        self._reset_pcnr_counts()

        ## THE REFERENCE NODE IS `self.irefnode`, SET HERE AND NOWHERE ELSE
        ## SPONTANEOUSLY -- `solve()` overwrites it from its `refnode`
        ## argument.  One fact, one home: a second copy (a `refnode=gnd`
        ## default somewhere) gives two reference nodes in one solve (F7).
        ## History: `doc/transient_history.md`, `Transient.__init__`.
        self.irefnode = self.cir.get_node_index(gnd)

        self._qlast  = None #q history
        self._iqlast = None #dq/dt history
        
        self._dt = None
        self._dt_last = None
        ## STAGE 4g(b).  The step before `_dt_last`.  It stays None until the run
        ## has taken two steps, which is exactly when `_qlast[2]` stops being the
        ## seeded initial charge and becomes a real past point -- so a single
        ## `None` tells an estimator both that the step and the charge are
        ## missing, and there is no second flag to keep in sync.
        self._dt_last2 = None
        self._is_first_step = True
        ## Distinct from _is_first_step, which is re-armed at every breakpoint to
        ## force an order drop.  This one is true only until the first step of a
        ## run has been accepted, and it is what the step controller is given.
        self._no_history = True



    def _step_ladder(self, family, run):
        """THE STEP LADDER's anchor for an adaptive run (`step_ladder`): the
        run's `max_step` where the ladder is on, 0.0 where off.  True: on.
        'auto': on for a multistep run (`_LMMSteps`) whose matrix is the
        linear grid's SPD reduction -- an AutoSolver's choice, made here as
        its first matrix would make it (`_packed.choice`, or
        `AutoSolver.choose_on_structure`: `_tran_newton_c._choice`'s), the
        StructuralKLU on CHOLMOD (`_cholklu`, from `CHOLMOD_FROM` unknowns)
        -- whose factors are then kept (`LADDER_KEEP`, within the memory
        left: `_cholklu`'s THE BUDGET, its limit `memory_limit()`, or
        `KEEP_BYTES` where none can be read).  Below `CHOLMOD_FROM`, or with
        CHOLMOD off, nothing is chosen early."""
        mode = self.par.step_ladder
        if mode is True:
            return float(run.max_step)
        if mode is False or mode is None:
            return 0.0
        if mode != 'auto':
            raise ValueError(f"step_ladder must be 'auto', True or False, not {mode!r}")
        ch = self._grid_cholmod(family)
        if ch is None:
            return 0.0
        from pycircuit.circuit import _cholklu
        ch.keep_factors(LADDER_KEEP, limit=_cholklu.memory_limit())
        return float(run.max_step)

    def _grid_cholmod(self, family):
        """The run's StructuralKLU on CHOLMOD where a multistep run's matrix
        is the linear grid's SPD reduction (`step_ladder`'s and
        `linear_newton`'s 'auto'), else None -- an AutoSolver's choice, made
        here as its first matrix would make it (`_packed.choice`, or
        `AutoSolver.choose_on_structure`: `_tran_newton_c._choice`'s), on
        CHOLMOD (`_cholklu`, from `CHOLMOD_FROM` unknowns).  Below
        `CHOLMOD_FROM`, or with CHOLMOD off, nothing is chosen early."""
        if type(family) is not _LMMSteps:
            return None
        from pycircuit.circuit import _cholklu, linearsolver
        m = self.cir.n - 1
        if not _cholklu.ENABLED or m < _cholklu.CHOLMOD_FROM:
            return None
        ls = self._get_linearsolver()
        if type(ls) is not linearsolver.AutoSolver:
            return None
        ch = (_packed.choice(ls, m) if _packed.active(self.cir)
              else ls._choice or ls.choose_on_structure(m))
        if type(ch) is not linearsolver.StructuralKLU or not ch.cholmod:
            return None
        return ch

    def _linear_newton(self, family):
        """THE FIRST ITERATE ACCEPTED for a run (`linear_newton`): True
        where its multistep steps' full Newton takes its first iterate as
        the solution -- the switch on (`_tran_newton.LINEAR_NEWTON`), a
        multistep run (`_LMMSteps`), the circuit affine (`_affine`); 'auto'
        also its matrix the linear grid's SPD reduction on CHOLMOD
        (`_grid_cholmod`).  True never takes it where the circuit is not
        affine."""
        mode = self.par.linear_newton
        if mode is False or mode is None:
            return False
        if mode is not True and mode != 'auto':
            raise ValueError(f"linear_newton must be 'auto', True or False, not {mode!r}")
        if not _tran_newton.LINEAR_NEWTON or type(family) is not _LMMSteps:
            return False
        if mode == 'auto' and self._grid_cholmod(family) is None:
            return False
        return self._affine()

    def _affine(self):
        """Whether every step residual of this circuit is affine in x: the
        stamp plan's G and C each one matrix for every x, t and epar
        (`_stamp_plan.constant_matrix`: every element's stamps constant by
        method identity, its `i` and `q` `Circuit`'s own products of them,
        no instance override) and nothing limiting (`_newton_limiter`).  The
        sources (`u`, a provided function) are x's free terms; the multistep
        companion is linear in q.  `Circuit.linear` is not read: an element
        that is not linear need not say so.  False where the plan does not
        serve the circuit (another toolkit, the plan off)."""
        from pycircuit.circuit import _stamp_plan
        x = np.zeros(self.cir.n)
        return (_stamp_plan.constant_matrix(self.cir, 'G', x) is not None
                and _stamp_plan.constant_matrix(self.cir, 'C', x) is not None
                and self._newton_limiter() is None)

    def _opening_step(self, timestep):
        """The size of the first step of a run.

        STAGE 3.  The step controller accepts the first step unevaluated, because
        with no history there is nothing to difference and no truncation error can
        be estimated, so the opening step is the **only unchecked** step in the
        run.  Opened large, its error dominates everything after it: at
        `timestep`, an RC step response's global error is the same to five digits
        from reltol 1e-3 to 1e-6, and for every integrator.

        Opening at `timestep * 1e-3` costs one cheap step and leaves the controller
        to grow the step from there, which it does geometrically, so the ramp is
        paid off within a handful of steps.

        History: `doc/transient_history.md`, `Transient._opening_step`.
        """
        firststep = self.par.firststep
        if firststep is None:
            return timestep * 1e-3
        if firststep <= 0:
            raise ValueError(
                "firststep must be positive, not %r; pass None to use the default "
                "ramp of timestep*1e-3" % (firststep,))
        ## capped at `timestep`, the opening-step scale: asking for more is more
        ## likely a mistake than an intent
        return min(firststep, timestep)

    @property
    def last_step(self):
        """What the last step left, read-only and live (`LastStep`)."""
        return LastStep(self)

    def solve_timestep(self, x0, t, provided_function=None):
        """One step of the run's method from `x0` to time `t`; the step
        length is `self._dt`, set by the caller (the stepping loop, or the
        shooting's inner transient).  Dispatched on the integrator: a
        Nordsieck GLM (`_solve_timestep_glm`), any Runge-Kutta tableau
        (`_solve_timestep_rk`), PCNR when asked for and a device takes part
        (`_solve_timestep_pcnr`), else the multistep companion Newton below.

        Returns ``(x, feval, J, f)``: the new state and the step's Jacobian at
        it (the step controller and the shooting walks read `J`; on the
        multistep path it is None inside a stepping loop that reads none:
        `_SteppingLoop.j_unread`).  `feval` and `f` are read by no caller --
        None on every path but PCNR's, and `f` is None on the multistep path
        by design (`jacobian_only`).
        """
        ## THE STEP'S SOURCE MEMO lives exactly as long as this call
        ## (`_source_at`, speed round 4): `u(t)` assembled once per time
        ## within the step, and nothing of it left for the next one -- a
        ## later caller at the same `t` (the shooting re-entering a period,
        ## a source whose state `accept_step` moved) assembles afresh.
        self._u_memo = {} if _tran_companion.U_MEMO else None
        try:
            return self._solve_timestep(x0, t, provided_function)
        finally:
            self._u_memo = None

    def _solve_timestep(self, x0, t, provided_function=None):
        """`solve_timestep`'s body: the dispatch on the integrator, and the
        multistep companion Newton."""
        from pycircuit.circuit.integrator import RungeKuttaIntegrator
        ## ⚠ THE STEP STARTS FROM ITS ENTERING POINT, NOT FROM THE LAST
        ## ATTEMPT'S DEVICE STATE.  A stateful limiter (`Diode`) reads `i` /
        ## `G` as the tangent at its stored `_vlim`, and a REJECTED attempt
        ## leaves that at its own end: the retry's explicit first stage read
        ## `i(x_n)` there, and adaptive TR-BDF2 on a hard-driven diode took
        ## 1653 steps where the state-free twin takes 1117 (ESDIRK43 506 /
        ## 473).  PSS re-enters every period at a new `x0` the same way.
        ## After an accepted step the state already sits exactly on the
        ## entering point, so a run without rejections is unchanged.
        lims = getattr(self, '_stateful_lims', None)
        if lims is None:
            lims = self._stateful_lims = stateful_limiters(self.cir)
        if lims:
            limit_sync(self.cir, x0, self.epar, lims)
        if getattr(self.base_integrator, 'is_multivalue', lambda: False)():
            ## a Nordsieck general linear method: r = p + 1 values per unknown
            ## carried between steps, DIRK-like sequential stages, a starting
            ## vector computed at the first step -- see `_solve_timestep_glm`
            return self._solve_timestep_glm(x0, t, provided_function)
        if isinstance(self.base_integrator, RungeKuttaIntegrator):
            ## ANY Runge-Kutta method: the one tableau-driven stage step, which
            ## picks the DIRK-sequential or fully-implicit-coupled path from the
            ## tableau's structure.  PCNR (when `par.pcnr`) is the limiting on
            ## both paths -- see `_rk_stage_pcnr` and `_rk_step_coupled_pcnr`;
            ## it flows to shooting too, since the inner transient calls this
            ## same method.
            ## History: `doc/transient_history.md`, `Transient.solve_timestep`.
            return self._solve_timestep_rk(x0, t, provided_function)
        ## STAGE 13 -- the PCNR path, when asked for and when the circuit has a
        ## device that participates.  A circuit with no PCNR junction falls
        ## through: there is nothing for the method to do, and refusing would be
        ## a worse answer than solving it the ordinary way.
        if self.par.pcnr:
            ## Gate PARTICIPATION on the device records, not on the
            ## pnj-only pair view: that view exists for the gmin ladders
            ## and is empty for a circuit of pure fetlim/limvds devices,
            ## so gating on it would let `pcnr=True` on a MOSFET
            ## differential pair fall through to the ordinary solver
            ## SILENTLY.
            ## History: `doc/transient_history.md`, `Transient.solve_timestep`.
            if _pcnr.pcnr_devices(self.cir):
                ## Same fallback as DC(pcnr=True): a PCNR failure on one
                ## timestep falls through to the ordinary step solver rather
                ## than ending the transient.  See dcanalysis and
                ## `_pcnr_attempt`.
                out, ok = self._pcnr_attempt(
                    lambda: self._solve_timestep_pcnr(x0, t, provided_function),
                    lambda exc: self._pcnr_failed('PCNR', t, exc))
                if ok:
                    return out
            else:
                ## Asked for, and no device declares a probe.  Falling
                ## through is right -- refusing would be a worse answer --
                ## but it must SAY SO, or `pcnr=True` and `pcnr=False` are
                ## indistinguishable from outside.
                ## History: `doc/transient_history.md`, `Transient.solve_timestep`.
                self.pcnr_status = 'no-participants'

        n=self.cir.n
        dt = self._dt
        ## (inside a stepping loop that reads no step's Jacobian, the
        ## converged point is evaluated without G: `_SteppingLoop.j_unread`)
        want_j = not self._j_unread
        
        def func(x):
            return self._residual_and_jacobian(x, t, provided_function)

        def jacobian_only(x):
            """The converged-point evaluation, without the residual nobody reads.

            ITEM 2+.2.  Newton needs `f` on every iteration -- it is what drives the
            update.  The *final* evaluation at the converged point is different: its
            `f` is unpacked by both callers and then never referenced again (`solve`
            at the `x, feval, J, f = ...` site, and the coupled path likewise). Only
            `J` is consumed, by the step controller.

            So `cir.i(x)` and `cir.u(t)` are not assembled here.  `C`, `q` and `G`
            are all still needed -- `C` and `G` build `J`, and `q` feeds the charge
            cache and the history roll -- so this is not a cheaper approximation of
            the same work, it is the same work minus two vectors that have no
            consumer.

            `f` is returned as None rather than a zero vector, so any future caller
            that starts reading it fails loudly instead of silently using zeros --
            which is the whole lesson of stage 1.

            WHERE NOTHING READS `J` EITHER -- a fixed multistep run, whose loop
            never asks the step controller (`want_j` False:
            `_SteppingLoop.j_unread`, speed round 9, C0), or an attempt whose
            error test takes the chord's own factors (`_lte_fac`:
            `Transient.lte_jacobian`) -- the core evaluates C and q alone and
            `J` is None too, by the same rule; the numpy path computes G all
            the same (its warnings stay where they were).

            History: `doc/transient_history.md`, `Transient.solve_timestep`.
            """
            ## (the converged point's session, which the branch screen's `C`
            ## read at this state shared: `_conv_session`)
            with _evalhint.evaluating(session=conv):
                ## (the evaluate core, `_tran_core`: C, q and G in one call
                ## where it serves, the same state; the path below where not)
                r = _tran_core.evaluate(self, x, t, provided_function,
                                        'j' if want_j and '_lte_fac' not in self.__dict__
                                        else 'c')
                if r is not None:
                    return r
                _iq, Geq = self._companion_at(x)
                J = self.cir.G(x, self.epar) + Geq
            return None, _tran_companion._as_float(J, self.toolkit)

        def residual_only(x):
            """The step residual alone, for the chord iterations
            (`chord_jacobian`): `i`, `q` and the source at `x`, the companion
            current from `q` (`get_diff`).  Every multistep companion's current
            is a function of the charges alone -- the conductance it also
            returns is the only use of `C`, and it is discarded here, so the
            seed's `C` (`_Cmat`, set by the evaluation at the seed) stands
            in.  The step's state is the full Newton's after it all the same:
            `jacobian_only` evaluates the converged point."""
            with _evalhint.evaluating('q', 'i'):
                ## (the evaluate core: i and q in one call, the conductance
                ## from the held `_Cmat`, where it serves)
                r = _tran_core.evaluate(self, x, t, provided_function, 'f')
                if r is not None:
                    return r
                q = self.cir.q(x, self.epar)
                iq, _geq = self.get_diff(q, self._Cmat)
                u = self._source_at(t, provided_function)
                return _tran_companion._as_float(
                    self.cir.i(x, self.epar) + iq + u, self.toolkit)

        ## STAGE PREDICTOR.  A multistep method has no stages, so its analogue
        ## is the classical one: extrapolate the accepted history to `t`.  The
        ## seed it replaces is `x_n`, a whole step behind.
        ## THE CONVERGED POINT IS ONE EVALUATION SESSION: the branch screen
        ## reads `C` there (inside `_newton`) and `jacobian_only` then `q`
        ## and `G` -- the session object both re-enter (`_evalhint`), so a
        ## compiled model computes the three in one fused pass
        conv = _evalhint.Session(('C', 'q', 'G'))
        self._conv_session = conv
        try:
            seed = self._pred_or(x0, t)
            ## THE NEWTON SOLVE IN C, the converged point with it, where it
            ## serves (`_tran_newton_c`); `_newton` where it does not
            fj = None
            r = _tran_newton_c.solve(self, func, t, provided_function, seed,
                                     residual_only, want_j)
            if r is None:
                x = self._newton(func, seed, residual=residual_only)
            else:
                x, fj = r
        finally:
            self._conv_session = None
        ## ⚠ AND IT MUST RECORD ITS OWN NODE.  The stage methods get theirs for
        ## free next to `_rk_Y`; this path has no stages, so without this line
        ## the history never reaches two entries and the predictor declines
        ## every step in silence -- measured, 200 calls and 0 predictions.
        self._pred_pending = (t, ())
        ## The source term does not enter `J`, and `jacobian_only` returns
        ## `f = None` by design, so the reduced evaluation stays correct with
        ## `provided_function` folded into `func` above (F4).
        f, J = fj if fj is not None else jacobian_only(x)
        return x, None, J, f
    
    #: True while a stepping loop runs whose steps' Jacobian nothing reads
    #: (`_SteppingLoop.j_unread`): `_solve_timestep` evaluates the converged
    #: point without G
    _j_unread = False

    ## `analytical_eh` is not an argument (F8): passing it raises TypeError.
    ## History: `doc/transient_history.md`, `Transient.solve`.
    def solve(self, refnode=gnd, tend=1e-3, x0=None, timestep=1e-6, provided_function=None, fixed_timestep=False, coupled_lte=False):
        """Integrate the circuit from 0 to `tend`; returns the run's
        `CircuitResult` over time (also `self.result`), the start point
        included and `statistics` attached.

        `x0` is the start state; None means the DC operating point, or with
        `uic=True` the `ic` vector (zeros where none is given).  `timestep`
        sets the opening-step scale (`firststep`) and, with
        `fixed_timestep=True`, the uniform grid the run keeps; otherwise the
        step is LTE-controlled and capped by `timestep_max`.
        `provided_function(t)` is an extra source term added to `u(t)`.
        `coupled_lte=True` runs Fang's coupled `(x, h)` step (`fang_timestep`)
        instead of the predict/accept loop.  The steps themselves are
        `_solve`'s.
        """
        ## (the caller may have changed the circuit since the last run --
        ## its flat view too, `Analysis._sync_cir`)
        self._sync_cir()
        if x0 is not None:
            self._refuse_x0(x0)
        self._memo_clear()
        ## Stage 2a: hold BLAS to one thread for the whole run.  It wraps the whole
        ## transient rather than just the linear solve because the win is not in the
        ## solve -- that is ~2% of runtime, so even an infinite speedup there could
        ## not produce the measured 1.72x.  The cost is thread-pool overhead spread
        ## across the many small numpy operations in assembly, and that is only
        ## avoided by setting the limit once, outside the loop.
        ## THE PACKED LAYOUT (`_packed`): from `PACKED_FROM` unknowns a run of
        ## the C stepping loop's multistep methods (`_tran_core.FORMULA`) holds
        ## its matrices on the circuit's pattern, where its solver solves
        ## there (`_packed.takes`)
        packed = (not coupled_lte and type(self._get_integrator()).__name__ in _tran_core.FORMULA
                  and _packed.takes(getattr(self.par, 'linearsolver', None)))
        with _single_threaded_blas(), _packed.scope(self.cir, packed):
            return self._solve(refnode, tend, x0, timestep, provided_function,
                               fixed_timestep, coupled_lte)

    def _finish_result(self, X, timelist, t_start, store=None, saved=None):
        """The run's `CircuitResult`.

        ⚠ The t=0 point IS part of the result -- SPICE convention, and what
        the JAX backend does.  `X[0]` is the operating point (or the uic
        vector) the run worked to compute; dropping it makes every
        index-aligned backend comparison off by one and leaves
        resample_uniform unable to reproduce the initial value (F12(a)).

        STAGE 10.2 -- on a uniform grid if one was asked for, interpolated
        from the solver's own points, deliberately: the adaptive grid is
        what the error control is defined on, so the solver keeps choosing
        its own steps and only the REPORTED points change.  `store`, what
        the run kept as it went (`OutputGrid`'s grid, `SavedRows`' rows of
        `save`), finishes it; without one the points are resampled and
        their saved rows taken here, bit for bit the same.  A
        `TransientResult`: its `i()` makes a device's current at each
        point's time (`_tran_result`).
        The statistics are reachable from the result, not only from the
        analysis (Stage 6(c), F13), so a caller who kept only the waveform
        can still ask what produced it.

        `X` is the run's list, spent here where its rows are gathered
        (`results_matrix`): nothing reads it after.

        History: `doc/transient_history.md`, `Transient._finish_result`."""
        rows = None if saved is None else saved.rows
        currents = None
        if store is not None:
            timelist, X = store.finish()
            if saved is not None and saved.charged:
                X, I = X[:len(rows)], X[len(rows):]
                currents = {term: I[j] for j, (term, *_rest) in enumerate(saved.charged)}
        else:
            X = (results_matrix(X) if self.toolkit is _numeric_toolkit else self.toolkit.array(X)).T
            timelist = self.toolkit.array([0.0] + timelist)
            if self.par.outputstep is not None:
                timelist, X = resample_uniform(timelist, X, step=self.par.outputstep)
            if rows is not None:
                X = X[rows]
        self.statistics.total_seconds = time.perf_counter() - t_start
        self.result = TransientResult(self.cir, x=X, sweep_values=timelist, rows=rows,
                                      saved=None if saved is None else saved.names, epar=self.epar,
                                      currents=currents)
        self.result.statistics = self.statistics
        return self.result

    @staticmethod
    def _is_stage_family(integ):
        """Whether `integ` steps as a stage family (`_StageSteps`): a
        Runge-Kutta method, or a Nordsieck GLM -- not a Runge-Kutta method,
        but self-starting, keeping no charge ring and delivering its own
        estimate through `_rk_est`."""
        from pycircuit.circuit.integrator import RungeKuttaIntegrator
        return (isinstance(integ, RungeKuttaIntegrator)
                or getattr(integ, 'is_multivalue', lambda: False)())

    def _run_max_step(self, tend, timestep, fixed_timestep):
        """The run's clamp on how large an ACCEPTED step may grow, and the
        delay elements' cap on it (with its warning under a fixed grid)."""
        ## The clamp on how large an ACCEPTED step may grow (`timestep_max`).
        ## Decoupled from `timestep` by owner decision (see the Parameter):
        ## None means SPICE's TMAX default, tend/50.  `timestep` promises no
        ## output density, so a cap below it just clamps the opening step like
        ## any other.
        ## History: `doc/transient_history.md`, `Transient._solve`.
        max_step = self.par.timestep_max
        if max_step is None or max_step <= 0:
            max_step = tend / 50.0

        ## STAGE 8(d) -- a delay element caps the step, per line.
        ##
        ## `TLine` interpolates its history at `t - TD`; with `dt` comparable to
        ## `TD` there is nothing to interpolate between, and the delay simply comes
        ## out wrong (4x TD at twice the cap under `fixed_timestep`).  The adaptive
        ## controller usually rescues it, so it only bites the configuration
        ## nobody checks.
        ##
        ## The cap is asked of the ELEMENTS rather than hard-coded here, so a future
        ## delay element gets it by implementing one method.
        ## History: `doc/transient_history.md`, `Transient._solve`.
        element_cap = self.cir.max_timestep() if hasattr(self.cir, 'max_timestep') else None
        if element_cap is not None:
            ## Under `fixed_timestep` the caller has taken the grid into their own
            ## hands, so silently substituting a finer one would be the wrong kind
            ## of help -- but running on regardless is worse, because the error is a
            ## WRONG DELAY and nothing else reports it.  Warn and obey, which is what
            ## the force-accept and non-convergence paths already do.  The
            ## comparison is against the GRID, not the cap: since timestep_max
            ## decoupled from timestep, the cap says nothing about how coarse
            ## the caller's fixed grid is.
            if fixed_timestep:
                if timestep > element_cap:
                    warn(
                        'transient: fixed_timestep=%g exceeds the %g s cap a delay '
                        'element needs (TD/2). The propagation delay will come out too '
                        'long -- measured 4x at twice the cap -- and nothing else will '
                        'report it. Use a timestep <= %g, or drop fixed_timestep.'
                        % (timestep, element_cap, element_cap), AccuracyWarning)
            elif element_cap < max_step:
                max_step = element_cap
        return max_step

    def _step_family(self, run, coupled_lte):
        """The run's step family (`_LMMSteps`, `_StageSteps`, or
        `_CoupledSteps` for `coupled_lte`) -- see the note at its use in
        `_solve`."""
        if coupled_lte:
            return _CoupledSteps(self, run)
        if self._is_stage_family(self.base_integrator):
            return _StageSteps(self, run)
        return _LMMSteps(self, run)

    def _refuse_x0(self, x0):
        """A ValueError unless `x0` is the whole state, `(cir.n,)`.  ⚠ One of
        another shape went in as given and failed deep in the step -- an
        IndexError or a broadcast error, or past the sparse paths' sizes a
        dense fallback's allocation (7.9 TiB on a million-node grid) --
        naming neither x0 nor n."""
        n = self.cir.n
        shape = np.shape(x0)
        if shape == (n,):
            return
        hint = (' (one short: the reduced state, without the reference node?)'
                if shape == (n - 1,) else '')
        raise ValueError(f'x0 has shape {shape}; the circuit has {n} unknowns, so x0 '
                         f'must have shape ({n},){hint}')

    def _solve(self, refnode=gnd, tend=1e-3, x0=None, timestep=1e-6, provided_function=None, fixed_timestep=False, coupled_lte=False):
        """`solve`'s run, inside its single-threaded BLAS: the start state
        (`_open_run`), then ONE stepping loop (`_SteppingLoop`) over the
        method's step family (`_LMMSteps`, `_StageSteps`, or `_CoupledSteps`
        for `coupled_lte`), the breakpoints and state events landed on the
        way, then `_finish_result`."""
        self._reset_pcnr_counts()
        if coupled_lte:
            self._refuse_coupled_on_stage()
        saved = self._resolve_save(refnode, coupled_lte)
        X = self._open_run(refnode, x0, provided_function, coupled_lte)

        ## Stage 6(c).  Created per run, so a second `solve()` reports its own
        ## numbers rather than the sum of every run on this object.
        self.statistics = TransientStatistics()
        ## the branch check reports (and may fail) once PER RUN, and its
        ## collapse scale is this run's (`_branch_screen`)
        self._branch_error = None
        self._branch_warned = False
        self._branch_cmax = 0.0
        if self.par.lte_algebraic not in LTE_ALGEBRAIC_MODES:
            raise ValueError(f"lte_algebraic must be one of {LTE_ALGEBRAIC_MODES!r}, "
                             f"not {self.par.lte_algebraic!r}")
        self.__dict__.pop('_lte_mask_cache', None)
        self.__dict__.pop('_lte_charge_cache', None)
        _t_run_start = time.perf_counter()
        max_step = self._run_max_step(tend, timestep, fixed_timestep)

        ## SOLUTION-flavoured, not residual-flavoured.  This vector is used by the
        ## step controller as a tolerance on `lte = J^-1 * Eg`, which carries the
        ## units of the solution vector x -- volts on node rows, amps on branch rows.
        ## `_newton` needs the other flavour, because there the tolerance applies to
        ## the residual f (KCL currents at nodes), and it builds both separately as
        ## `abstol`/`xtol`.  This is the `xtol` one; `_newton`'s `abstol` here would
        ## apply iabstol (1 pA) as a *voltage* tolerance to every node.
        ##
        ## It reads `lte_vabstol`/`lte_iabstol`, NOT `vabstol`/`iabstol`, so the
        ## controller's knob moves without silently moving Newton's convergence
        ## criterion with it (decision 0.3a).
        ## History: `doc/transient_history.md`, `Transient._solve`.
        abstol = self._lte_abstol_vector()

        ## THE STEP FAMILY -- the only thing about stepping that depends on the
        ## integrator (see `_LMMSteps`, `_StageSteps`, `_CoupledSteps`): how
        ## one step is taken and judged.  Everything else is the same loop
        ## (`_SteppingLoop`) for every method.  A Nordsieck GLM is not a
        ## Runge-Kutta method, but it is self-starting, keeps no charge ring
        ## and delivers its own estimate through `_rk_est`, so it is a stage
        ## family.
        ## History: `doc/transient_history.md`, `Transient._solve`.
        from types import SimpleNamespace
        run = SimpleNamespace(tend=float(tend), max_step=max_step,
                              abstol=abstol, fixed=bool(fixed_timestep))
        family = self._step_family(run, coupled_lte)
        loop = _SteppingLoop(self, family, run, X, tend, timestep,
                             provided_function)
        loop.store = self._output_store(X, loop.timelist, run.tend, saved)
        core = self._bypass_arm(family)
        try:
            loop.execute()
        finally:
            if core is not None:
                self.statistics.bypassed_evaluations = core.bypassed()
                core.bypass(None)
        self._warn_run_summary(loop.fixed_fallbacks, loop.forced, timestep)
        return self._finish_result(X, loop.timelist, _t_run_start, loop.store, saved)

    #: the methods whose derivative `DeviceCurrents` repeats on a device's
    #: own charge (the multistep companion; Radau IIA's collocation)
    _CURRENT_METHODS = ('EulerIntegrator', 'TrapezoidalIntegrator', 'Gear2Integrator', 'RadauIIA3Integrator')

    def _resolve_save(self, refnode, coupled_lte=False):
        """`save`'s names against the circuit the result reports on
        (`resolve_save`), before the run spends anything; None: keep every
        unknown.  A charge-holding device's current is made during a
        multistep run of the numeric toolkit (`_CURRENT_METHODS`)."""
        if self.par.save is None:
            return None
        cir = getattr(self.cir, '_flat_of', None) or self.cir
        method = type(self._get_integrator()).__name__
        charge = None
        if method not in self._CURRENT_METHODS or coupled_lte:
            charge = (f'its current is made during the run for {", ".join(self._CURRENT_METHODS)} '
                      f'(not {method}{" coupled" if coupled_lte else ""})')
        elif self.toolkit is not _numeric_toolkit:
            charge = 'its current is made during the run on the numeric toolkit alone'
        return resolve_save(cir, self.par.save, cir.get_node_index(refnode), charge)

    def _output_store(self, X, timelist, tend, saved):
        """What the run keeps as it goes, for a run of the numeric
        toolkit's float rows: `outputstep`'s grid (`OutputGrid`, of `save`'s
        rows if given), else `save`'s rows (`SavedRows`); None otherwise,
        the run keeping its points (`_finish_result` makes the result from
        them at its end)."""
        step, x0 = self.par.outputstep, X[0]
        if (self.toolkit is not _numeric_toolkit or type(x0) is not np.ndarray
                or x0.ndim != 1 or x0.dtype != np.float64):
            return None
        rows = None if saved is None else saved.rows
        currents = None
        if saved is not None and saved.charged:
            A = getattr(self.base_integrator, 'A', None)
            currents = DeviceCurrents(saved.charged, self.epar, x0,
                                      None if A is None else np.linalg.inv(np.array(A, dtype=float))[-1])
            if A is not None:
                warn(_RADAU_CURRENTS, AccuracyWarning)
        if step is not None:
            return OutputGrid(X, timelist, step, tend, rows, currents)
        return None if rows is None else SavedRows(X, timelist, rows, currents)

    def _bypass_arm(self, family):
        """`bypass`: the device bypass armed on the circuit's evaluation core
        for the run's stepping, with the run's `reltol` and `vabstol` --
        the core, or None (not asked, a run other than Gear-2's multistep
        steps -- the method its accuracy was measured on -- or a circuit the
        core does not serve: nothing bypassed).  Armed after the operating point and disarmed when
        the stepping ends (`_solve`), so the operating point, a shooting's
        steps and every other analysis evaluate every device.  (A parameter
        changed during the run gives the circuit another core, not armed:
        the rest of the run evaluates every device.)"""
        if (not self.par.bypass or not _tran_core.CORE or type(family) is not _LMMSteps
                or type(self.base_integrator).__name__ != 'Gear2Integrator'):
            return None
        core = _tran_core.core_for(self)
        if core is not None:
            core.bypass((float(self.par.reltol), float(self.par.vabstol)))
        return core

    def _open_run(self, refnode, x0, provided_function, coupled_lte):
        """`_solve`'s start state: the elements' state cleared, the reference
        node and the state events set up, `x0` from the initial conditions
        (`uic`) or the operating point, the run's history begun on it and
        the elements told.  Returns the run's state list, `[x0]`."""
        ## STAGE 8(d) -- clear per-analysis element state BEFORE anything seeds it.
        ##
        ## Position matters: after the initial `accept_step(0.0, ...)` this would
        ## wipe the very history that call seeds, and `TLine.G` would see an empty
        ## buffer and stamp the line as a DC SHORT.  Elements that carry state
        ## must be reset before the run seeds them, not after.
        ## History: `doc/transient_history.md`, `Transient._solve`.
        if hasattr(self.cir, 'reset_state'):
            self.cir.reset_state(self.epar)

        ## The DC operating point that seeds a non-uic run knows nothing about
        ## `provided_function`, so with the extra source in the residual the
        ## t=0 state does not satisfy the t->0+ equations and the opening
        ## steps integrate a startup transient the fix itself manufactured
        ## (F4, second-order effect (i)).  Start from uic=True or an explicit
        ## x0 to avoid it -- or thread the term into the seeding DC, which is
        ## the fuller fix if this warning is ever load-bearing.  The source is
        ## also invisible to `next_event`, so a DISCONTINUOUS
        ## provided_function gets neither breakpoint truncation nor an order
        ## drop: it must be smooth.
        if provided_function is not None and x0 is None and not self.par.uic:
            warn(
                'transient: provided_function adds a source the DC operating '
                'point does not see, so the run opens from an inconsistent '
                'state and integrates a spurious startup transient. Pass '
                'uic=True or an explicit x0.', UsageWarning)

        X = []
        self.irefnode=self.cir.get_node_index(refnode)
        n = self.cir.n
        self._init_state_events(n)
        x0_given = x0 is not None
        if x0 is None:
            if self.par.uic:
                ## Skip the operating point and start from the stated initial
                ## conditions -- zeros for anything `ic` does not name.
                x0 = self._initial_state(refnode)
            else:
                ## A failed operating point raises rather than silently
                ## becoming a vector of zeros.
                x0 = self._solve_operating_point(refnode)
        x = x0
        ## A large circuit's kept DC solver holds a factor no step reads
        ## (`dcanalysis.release_kept_factor`)
        from pycircuit.circuit import dcanalysis
        if n >= dcanalysis.DC_FACTOR_KEPT_BELOW:
            dcanalysis.release_kept_factor(self.cir)

        ## Without `uic` the analysis-level `ic` HOLDS the operating point
        ## (SPICE's `.ic`, released at t = 0 -- `_solve_operating_point`);
        ## an explicit `x0` replaces that operating point, so the hold
        ## would silently do nothing.  Element initial conditions are
        ## starting values: SPICE ignores them without UIC, and a silent
        ## drop is the defect class this project keeps finding, so they
        ## are refused.  `include_state=False`: an Idt/Idtmod `ic` pins the
        ## DC operating point (LRM), so it is meaningful without uic and
        ## exempt here.
        if not self.par.uic:
            if self._descendant_has_ic(self.cir, include_state=False):
                raise ValueError(
                    "an element initial condition (such as L(..., ic=...)) was "
                    "given without uic=True. It is a starting value, which the "
                    "operating point overwrites (SPICE ignores it). Pass "
                    "uic=True, or drop it; an analysis-level ic holds the "
                    "operating point instead (SPICE's .ic).")
            if (self.par.ic or self.par.nodeset) and x0_given:
                raise ValueError(
                    "ic or nodeset without uic=True shapes the operating point, "
                    "which an explicit x0 replaces: drop one.")
        elif self.par.nodeset:
            raise ValueError("nodeset with uic=True: uic solves no operating "
                             "point for it to start.")

        if coupled_lte:
            ## P22: eq (6)'s state-row mask, built once at the seed
            self._lte_state_mask = self._state_row_mask(x0)
        self._begin_run(x, n)
        ## (a fully implicit tableau's stage block on a StructuralKLU from
        ## 250 unknowns, a plain run's own: `_run_stage_klu`)
        self._run_stage_klu()

        X.append(copy(x))
        if hasattr(self.cir, 'accept_step'):
            self.cir.accept_step(0.0, X[-1], self.epar)
        return X

    def _warn_run_summary(self, fixed_fallbacks, forced, timestep):
        """One warning a run for each kind of step it could not take as
        asked (the fixed grid's Newton fallbacks, the force-accepts), and
        for its PCNR fallbacks (`_warn_pcnr_summary`)."""
        if fixed_fallbacks:
            t0, h0 = fixed_fallbacks[0]
            warn(
                f'transient: Newton did not converge at {len(fixed_fallbacks)} '
                f'step(s) with the requested fixed timestep {timestep:.6g} s '
                f'-- the first at t={t0:.6g} s, falling back to {h0:.6g} s for '
                'that step (each a quarter of the step it replaced). The '
                'output grid is no longer uniform.', ConvergenceWarning)
        if forced:
            t0, h0, r0 = forced[0]
            warn(
                'transient: local truncation error still above tolerance after '
                f'the rejection budget at {len(forced)} step(s) -- the first at '
                f't={t0:.6g} s (h={h0:.6g} s, {r0} rejections); those steps '
                'were accepted with an order drop. The accepted error is '
                'unbounded -- treat the waveform near those times with '
                'suspicion (statistics: force_accepts).', AccuracyWarning)
        self._warn_pcnr_summary('transient')

    def _attempt_step(self, family, X, t, h, hold, provided_function):
        """One attempt of the family's step, timed."""
        _t0 = time.perf_counter()
        try:
            return family.attempt(X, t, h, hold, provided_function)
        finally:
            self.statistics.solve_seconds += time.perf_counter() - _t0

    def _rescue_step(self, family, X, t, h, hold, provided_function):
        """The last resort at `minstep`: the step re-solved with the
        continuation chain armed (`_continuation_rescue`, read by `_newton`),
        or a `TransientStepError` naming the point.

        One loop, one ladder: every step family reaches it.

        History: `doc/transient_history.md`, `Transient._rescue_step`."""
        self._dt = h
        ## ⚠ WHETHER THIS PATH REACHES A LADDER AT ALL
        ## (`_honours_continuation_rescue`): the error must not claim a rescue
        ## that was never attempted, and a success is a rescue only where one
        ## could run
        ## History: `doc/transient_history.md`, `Transient._rescue_step`.
        honours = self._honours_continuation_rescue()
        self._continuation_rescue = True
        try:
            out = self._attempt_step(family, X, t, h, hold, provided_function)
            if honours:
                self.statistics.gmin_rescues += 1
            return out
        ## (a ladder whose last rung ends on a singular Jacobian raises
        ## `SingularMatrix`: the step's failure all the same, so it is this
        ## error, a `NoConvergenceError`, with that as its cause)
        except (NoConvergenceError, SingularMatrix) as e:
            if honours:
                raise TransientStepError(
                    'Transient solver failed to converge: timestep shrank below '
                    'minstep=%gs at t=%s, and the gmin/gshunt/pseudo-transient '
                    'continuation could not rescue the point: %s'
                    % (self.par.minstep, t, e)) from e
            raise TransientStepError(
                'Transient solver failed to converge: timestep shrank below '
                'minstep=%gs at t=%s, and this step path carries no '
                'continuation rescue (neither a ladder nor a fallback to one), '
                'so none was attempted: %s' % (self.par.minstep, t, e)) from e
        finally:
            self._continuation_rescue = False



if __name__ == "__main__":
    import doctest
    doctest.testmod()
