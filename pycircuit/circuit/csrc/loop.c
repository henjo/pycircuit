#include <stdint.h>
#include <stddef.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include "pcx_abi.h"
#include "pcx_vpool.h"
#include "pcx_minmax.h"
#include "pcx_fenv.h"
#include "pcx_dense.h"
/* the units this one calls through the pointers it is handed: their
   structs and entries */
#include "pcx_klu.h"
#include "newton.h"
#include "pred.h"
#include "branch.h"
#include "sources.h"
#include "lte.h"
#include "ctrl.h"
#include "lmmsens.h"
#include "pcx_verdict.h"
#include "pcx_held.h"
#include "pcx_kluseq.h"
#include "radau.h"
#include "radau_tc.h"
#include "radau_fold.h"
#include "pcx_stagestep.h"
#include "loop.h"

/* a call to a unit through its pointer, typed by the unit's own declaration:
   a struct that is not its own does not compile */
#define CALL(fn, entry, p) (((__typeof__(&entry)) (fn))(p))
/* `integrator.SHRINK_GUARD_RATIO` (test_loop_c holds the two together) */
#define SHRINK_GUARD_RATIO 0.1
/* `transient.LAND_STRETCH` (test_loop_c holds the two together) */
#define LAND_STRETCH 1.1
#define COPY(dst, src, n) memcpy((dst), (src), (size_t) (n) * sizeof(double))
/* the multistep step's copies of n (the attempt, the running maximum, the
   point, the rings, the predictor's node): from PCX_VPOOL_MIN entries in
   blocks on the pool (pcx_vpool.h), every byte a memcpy's; `s` the loop */
#define PCOPY(dst, src, n) \
    ((void) pcx_vpool_run(s->pool_fn, s->nthreads, &s->pooled, PCX_VPOOL_COPY, (dst), (src), (n)))
/* the seed's finiteness scan, the same way: 1 where every entry is finite */
#define PFINITE(v, n) pcx_vpool_run(s->pool_fn, s->nthreads, &s->pooled, PCX_VPOOL_FINITE, 0, (v), (n))
/* a ring's logical slot r (0 the newest): its physical row under the
   rotation `ring_o` */
static inline double *ring_slot(const loop_t *s, double *ring, long r)
{
    return ring + ((s->ring_o + r) % s->hist_len) * s->n;
}

/* `_next_breakpoint` on the table: `cir.next_event` is numpy's maximum of t
   and the sources' earliest event after it (every other element's answer
   is inf: checked at the loop's entry); a corner closer than `minbreak`
   (relative) is passed over, looking again `minbreak * 1e3` on, as
   `_StepEvents._next_breakpoint` does.  `m` is Python's `max(abs(t), 1.0)`
   (the first argument kept unless the second is strictly greater); `nb` is
   numpy's `maximum(t, t_next)`, `t >= t_next ? t : t_next` for a finite t
   (a NaN `t_next` propagates, as numpy's does).  A corner within
   `minbreak` of the run's end (relative to it) is the end, `tend`, as the
   families pass it.  0: the table handed the time back, nothing written to
   `out`. */
static int next_breakpoint(loop_t *s, double t, double *out)
{
    sources_t *src = (sources_t *) s->src;
    double m = pcx_py_max(fabs(t), 1.0), nb;
    src->mode = SOURCES_NEXT;
    src->t = t;
    if (CALL(s->src_fn, pcx_sources, src) != SOURCES_DONE) return 0;
    nb = pcx_np_maximum(t, src->t_next);
    if (nb <= t + s->minbreak * m) {
        double t2 = t + (s->minbreak * 1e3) * m;
        src->mode = SOURCES_NEXT;
        src->t = t2;
        if (CALL(s->src_fn, pcx_sources, src) != SOURCES_DONE) return 0;
        nb = pcx_np_maximum(t2, src->t_next);
    }
    if (fabs(nb - s->tend) <= s->minbreak * pcx_py_max(fabs(s->tend), 1.0)) nb = s->tend;
    *out = nb;
    return 1;
}

/* THE ATTEMPT'S CHORD NUMERIC (loop.h): at its Newton's call the entry and
   the counts kept (`ck_open`); a made attempt frees the entry where its
   Newton replaced it (`ck_commit`); the attempt the loop stops in is the
   Python's, which repeats it from the entry (`ck_back`) -- and a run numeric
   its Newton made (newton.h's THE RUN'S FIRST NUMERIC): kept with a made
   attempt and counted, freed with one the Python repeats */
static void ck_commit(loop_t *s)
{
    newton_t *nt = (newton_t *) s->newton;
    if (!s->ck_live) return;
    s->ck_live = 0;
    pcx_held_commit(s->held_st, s->held_own);
    s->held_own = 0;
    if (s->ck_entry != nt->ck.klu_num) pcx_klu_free(&nt->ck, s->ck_entry);
    s->nums_made += nt->num_made;
    nt->num_made = 0;
}

static void ck_open(loop_t *s, newton_t *nt)
{
    pcx_klu_t *k = &nt->ck;
    ck_commit(s);
    s->ck_entry = k->klu_num;
    s->ck_r0 = k->refactors;
    s->ck_f0 = k->factors;
    s->ck_p0 = k->pivot_fallbacks;
    s->ck_q0 = k->residual_fallbacks;
    s->ck_k0 = k->residual_kept;
    s->ck_live = 1;
    nt->ck_defer = 1;
    /* (and the held values' checkpoint, on the run numeric as it stands:
       left open by a stop, for the glue -- loop.h) */
    s->held_own = pcx_held_open(s->held_st, nt->klu_num);
}

static void ck_back(loop_t *s)
{
    newton_t *nt = (newton_t *) s->newton;
    pcx_klu_t *k;
    if (!s->ck_live) return;
    k = &nt->ck;
    s->ck_live = 0;
    if (nt->num_made) {
        pcx_klu_free(k, nt->klu_num);
        nt->klu_num = 0;
        nt->num_made = 0;
    }
    if (k->klu_num != s->ck_entry) pcx_klu_free(k, k->klu_num);
    k->klu_num = k->klu_out = s->ck_entry;
    k->refactors = s->ck_r0;
    k->factors = s->ck_f0;
    k->pivot_fallbacks = s->ck_p0;
    k->residual_fallbacks = s->ck_q0;
    k->residual_kept = s->ck_k0;
}

/* What every attempt the loop makes leaves -- accepted or rejected, as the
   Python's `_tran_newton_c` write-back and error test leave it: the
   converged point, its charge and current, its C and Geq (the buffer the
   Newton wrote), the step and companion it was made with, the screen's
   maximum, and where it was judged the error test's running reference and
   error.  The Newton's `xc`, `qj`, `iqj` hold only until its next call:
   copied here into xatt, qatt, iqatt -- but an accepted multistep
   attempt's (`accepted`), which `accept` copies into the rings' newest slot
   and the predictor's newest node and points xatt_p, qatt_p, iqatt_p at
   (THE ATTEMPT POINTED, loop.h). */
static void attempt_made(loop_t *s, const loop_attempt_t *a, int judged, int accepted)
{
    newton_t *nt = (newton_t *) s->newton;
    branch_t *br = (branch_t *) s->branch;
    long n = s->n;
    if (!accepted) {
        PCOPY(s->xatt, nt->xc, n);
        PCOPY(s->qatt, nt->qj, n);
        PCOPY(s->iqatt, nt->iqj, n);
        s->xatt_p = s->xatt;
        s->qatt_p = s->qatt;
        s->iqatt_p = s->iqatt;
    }
    s->cur = a->nxt;
    s->att_h = a->h;
    s->att_h_last = a->h_last;
    s->att_t = a->tn;
    s->att_formula = a->formula;
    if (br) {
        s->cmax = br->ref;
        s->screens++;
    }
    if (judged) {
        lte_t *le = (lte_t *) s->lte;
        if (s->keeps_run) {
            PCOPY(s->run, le->out, n);
            s->have_run = 1;
        }
        s->last_err = a->err;
        s->ltes++;
        s->lte_seeds += nt->lte_held;
        s->lte_affine += nt->lte_affine;
        s->lte_reused += le->reused;
        s->lte_bounded += le->bounded;
        s->lte_euler += a->formula == PCX_FORMULA_EULER;
    }
    s->iters += nt->iters;
    s->jkey_held += nt->jkey_held;
    s->kept_held += nt->kept_held;
    s->c_spared += nt->c_spared;
    if (nt->chord) s->fb_reused += nt->reused;
    else s->full_reused += nt->reused;
    s->chord_fallbacks += nt->fallbacks;
    if (nt->klu_sym) s->fb_refactors += nt->fb_iters;
    s->early_checks += a->early_checks;
    if (s->hk >= 2) s->pred_fast++;
    s->attempts++;
    ck_commit(s);
}

/* THE STEP LADDER's rung for an asked size `h` (`transient._ladder_rung`):
   the largest anchor x 2^-k not over h (within 1e-9 of it: that rung),
   halved exactly -- the Python's bit for bit -- or h itself where h is not
   below the anchor, not positive, or the rung would fall under `minstep` */
static double ladder_rung(double h, double anchor, double minstep)
{
    double r = anchor, lim;
    if (!(h > 0.0 && anchor > 0.0) || h >= anchor) return h;
    lim = h * (1.0 + 1e-9);
    while (r > lim) r *= 0.5;
    return r >= minstep ? r : h;
}

/* an adaptive attempt's size against the breakpoint ahead
   (`_SteppingLoop._corner_size`): THE STEP LADDER first, where on -- the
   size asked rounded down to a rung, the cut's and the approach's too --
   then THE CORNER'S START -- from the breakpoint
   just landed on, at most `corner_cut` x min(the size, the gap) -- then
   LANDING AHEAD -- a breakpoint beyond the step but within two of it, before
   the run's end, stretched onto (1: a landing) within `LAND_STRETCH` x the
   size and `max_step`, else half the way to it */
static int corner_size(const loop_t *s, double t, double *h, double t_break, int on_corner)
{
    double rem = t_break - t;
    if (s->ladder != 0.0) *h = ladder_rung(*h, s->ladder, s->minstep);
    if (s->corner_cut != 0.0 && on_corner) {
        *h = pcx_py_min(*h, s->corner_cut * pcx_py_min(*h, rem));
        if (s->ladder != 0.0) *h = ladder_rung(*h, s->ladder, s->minstep);
    }
    if (s->land_ahead && *h < rem && rem < 2.0 * *h && rem < s->tend - t) {
        if (rem <= LAND_STRETCH * *h && rem <= s->max_step) return 1;
        *h = s->ladder != 0.0 ? ladder_rung(0.5 * rem, s->ladder, s->minstep) : 0.5 * rem;
    }
    return 0;
}

/* 1. where (`_SteppingLoop.where`): the order drop a landing or a force
   asks for, the breakpoint -- a grid crosses it, an adaptive step lands on
   it -- and the run's end.  0, or the status to stop with */
static long where(loop_t *s, loop_attempt_t *a)
{
    double t = s->t, h = s->h;
    double mb = s->minbreak * pcx_py_max(fabs(s->tend), 1.0);
    int on_corner;
    /* (an adaptive run's residue under `minbreak` at its end is rounding,
       not a step: the run is over, nothing written -- the Python's) */
    if (s->adaptive && s->tend - t <= mb) return LOOP_DONE;
    /* (this attempt starts on the breakpoint the last one landed on) */
    on_corner = s->landing && fabs(t - s->t_break) <= 1e-12 * pcx_py_max(fabs(t), 1e-300);
    a->t = t;
    a->have_tn = 0;
    a->is_first = s->is_first || s->landing || s->order_drop;
    a->clamped = 0;
    if (!next_breakpoint(s, t, &a->t_break)) return LOOP_BAIL_SOURCES;
    if (s->adaptive) {
        int ahead = corner_size(s, t, &h, a->t_break, on_corner);
        if (t + h > a->t_break || ahead) {
            h = a->t_break - t;
            a->landing = 1;
        } else {
            a->landing = 0;
        }
        a->clamped = a->landing;
        if (t + h > s->tend) {
            h = s->tend - t;
            a->clamped = 1;
        /* (a step ending within `minbreak` short of the end ends at it) */
        } else if (s->tend - (t + h) <= mb) {
            h = s->tend - t;
            a->clamped = 1;
        }
    } else {
        /* (`_SteppingLoop.where`'s tolerances, both of them) */
        a->landing = a->t_break <= t + h * (1.0 + 1e-9);
        if (t + h > s->tend) {
            h = s->tend - t;
            /* (a uniform grid's rounding residue: the run is over -- the
               state left as the last accept left it, `where` the Python's) */
            if (h <= 1e-9 * s->timestep) return LOOP_DONE;
        }
    }
    a->h = h;
    return 0;
}

/* 2. take (`_SteppingLoop.take`): the companion (`check_order_drop`,
   `bdf2_alphas`; its shrink guard `SHRINK_GUARD_RATIO`, its growth limit
   `zs_ratio`, `ZERO_STABILITY_RATIO`), the seed (the predictor's, or the
   last point), u at the attempt's end, the Newton -- its inputs as
   `_tran_newton_c.solve` sets them -- and the branch screen after it.  0,
   or the status to stop with */
static long lte_setup(loop_t *s, const loop_attempt_t *a, const double *xc, const double *q,
                      const double *J);

/* THE EARLY ABORT, armed for the attempt as `_SteppingLoop.early_arm` arms
   it: history (two accepted points), a full attempt left in the point's
   budget, above minstep -- the error test set up for the attempt, its x, q
   and J the Newton's at its first iterate (a 2nd-order step with no third
   point is not armed: `lte_setup`).  The charge handed here is a
   placeholder: the Newton's check sets the iterate's own, and the judge's
   set-up the attempt's */
static void arm_early(loop_t *s, const loop_attempt_t *a, newton_t *nt)
{
    nt->early_lte = 0;
    if (s->early_th > 0.0 && s->adaptive && s->npoint >= 2 && s->rejects + 1 < s->max_reject
            && s->point_retries + 1 < s->max_retries && a->h > s->minstep
            && lte_setup(s, a, s->xlast, s->qring, 0) == 0) {
        nt->early_lte = s->lte;
        nt->early_lte_fn = s->lte_fn;
        nt->early_th = s->early_th;
    }
}

/* the Newton's iteration limit rejected here, not handed back: the glue
   takes it (`newton_reject`), the step's quarter above minstep, and a chord's
   where its full Newton fallback met the limit (`fb_limit`) */
static int limit_rejected(const loop_t *s, const newton_t *nt, long st, double h)
{
    return st == NEWTON_BAIL_MAXITER && s->newton_reject && h * 0.25 >= s->minstep
           && (!nt->chord || nt->fb_limit);
}

/* the attempt's Newton (`pcx_newton`) with THE AFFINE C's flags around it
   (newton.h): before, which of the two C buffers holds the run's one C
   (`c_have`, under the switch `affine_c`); after, a C pass made into Cj, that
   C where the affine step made it */
static long newton_call(loop_t *s, const loop_attempt_t *a, newton_t *nt)
{
    long st;
    nt->cc_held = s->affine_c && s->cur >= 0 && s->c_have[s->cur];
    nt->cj_held = s->affine_c && s->c_have[a->nxt];
    st = CALL(s->newton_fn, pcx_newton, nt);
    if (nt->c_made) s->c_have[a->nxt] = nt->lte_affine;
    return st;
}

static long take(loop_t *s, loop_attempt_t *a)
{
    newton_t *nt = (newton_t *) s->newton;
    pred_t *pr = (pred_t *) s->pred;
    sources_t *src = (sources_t *) s->src;
    branch_t *br = (branch_t *) s->branch;
    long n = s->n, st;
    double h = a->h, h_last;
    const double *seed;
    a->tn = a->have_tn ? a->tn : a->t + h;
    h_last = s->have_dt_last ? s->dt_last : h;
    a->h_last = h_last;
    a->formula = s->base;
    if (s->base == PCX_FORMULA_GEAR2) {
        if (a->is_first || h / h_last > s->zs_ratio
                || (h / h_last < SHRINK_GUARD_RATIO && s->shrink_guard))
            a->formula = PCX_FORMULA_EULER;
    } else if (s->base == PCX_FORMULA_TRAPEZOIDAL) {
        if (a->is_first) a->formula = PCX_FORMULA_EULER;
    } else if (s->base != PCX_FORMULA_EULER) {
        return LOOP_BAIL_FORMULA;
    }
    a->a0 = a->a1 = a->a2 = 0.0;
    if (a->formula == PCX_FORMULA_GEAR2) {
        a->a0 = (2.0 * h + h_last) / (h * (h + h_last));
        a->a1 = -(h + h_last) / (h * h_last);
        a->a2 = h / (h_last * (h + h_last));
    }
    pr->hk = s->hk;
    pr->ho = s->hx_o;
    pr->ttarget = a->tn;
    st = CALL(s->pred_fn, pcx_pred, pr);
    if (st == PRED_DONE) seed = pr->out;
    else if (st == PRED_NONE) seed = s->xlast;
    else return LOOP_BAIL_PRED;
    if (!PFINITE(seed, n)) return LOOP_BAIL_NEWTON;
    if (s->walk) {
        /* (the walk's sources: the table's row, the Python's own vector) */
        nt->u = s->wu + s->wj * n;
    } else {
        src->mode = SOURCES_U;
        src->t = a->tn;
        if (CALL(s->src_fn, pcx_sources, src) != SOURCES_DONE) return LOOP_BAIL_SOURCES;
        nt->u = src->out;
    }
    nt->formula = a->formula;
    nt->a0 = a->a0;
    nt->a1 = a->a1;
    nt->a2 = a->a2;
    nt->h = h;
    nt->theta = 0.0;
    nt->q1 = ring_slot(s, s->qring, 0);
    nt->q2 = (a->formula == PCX_FORMULA_GEAR2) ? ring_slot(s, s->qring, 1) : ring_slot(s, s->qring, 0);
    nt->iq1 = (a->formula == PCX_FORMULA_TRAPEZOIDAL || a->formula == PCX_FORMULA_THETA)
              ? ring_slot(s, s->iqring, 0) : ring_slot(s, s->qring, 0);
    nt->xseed = seed;
    nt->have_cache = s->cur >= 0;
    a->nxt = (s->cur == 0) ? 1 : 0;
    if (s->cur >= 0) {
        nt->cx = s->xatt_p;
        nt->cC = s->cC[s->cur];
    }
    nt->Cj = s->cC[a->nxt];
    nt->Geqj = s->Geq[a->nxt];
    arm_early(s, a, nt);
    ck_open(s, nt);
    st = newton_call(s, a, nt);
    nt->ck_defer = 0;
    nt->early_lte = 0;
    a->early_checks = (st == NEWTON_EARLY || st == NEWTON_CONVERGED || nt->fb_limit) ? nt->early_checks : 0;
    if (st == NEWTON_EARLY) return LOOP_JUDGE_EARLY;
    if (limit_rejected(s, nt, st, h)) return LOOP_JUDGE_NEWTON;
    if (st != NEWTON_CONVERGED) return LOOP_BAIL_NEWTON;
    if (br) {
        br->C = nt->Cj;
        br->cmax = s->cmax;
        if (CALL(s->branch_fn, pcx_branch, br) != BRANCH_QUIET) return LOOP_BAIL_SCREEN;
    }
    return 0;
}

/* the error test on the attempt (as `_tran_lte_c.max_error` calls it): its
   scalars as `_tran_lte_c` makes them in Python floats -- Euler `-0.5 *
   (2.0 * h / (h + hl) if hl else 1.0)`, Gear `-h * (h + hl)` (the unary
   minus first), the trapezoid `-(h ** 2)`; Python's `**` on floats is libm
   `pow`, which can differ from `h * h` in the last bit, so `pow` it is
   (`-fno-builtin-pow` keeps the call) -- its vectors the attempt's and the
   rings'.  0 (`err` set), or LOOP_BAIL_LTE */
static long lte_setup(loop_t *s, const loop_attempt_t *a, const double *xc, const double *q,
                      const double *J)
{
    lte_t *le = (lte_t *) s->lte;
    double h = a->h;
    double coef, hl = a->h_last, hl2 = 0.0, s12 = 0.0, s23 = 0.0, s123 = 0.0;
    int euler = a->formula == PCX_FORMULA_EULER;
    if (euler) {
        coef = -0.5 * ((hl != 0.0) ? (2.0 * h) / (h + hl) : 1.0);
        hl = 0.0;
    } else {
        if (!s->have_dt_last2) return LOOP_BAIL_LTE;
        hl2 = s->dt_last2;
        coef = (a->formula == PCX_FORMULA_GEAR2) ? (-h) * (h + hl) : -pow(h, 2.0);
        s12 = h + hl;
        s23 = hl + hl2;
        s123 = s12 + hl2;
    }
    if (!(isfinite(coef) && isfinite(s12) && isfinite(s23) && isfinite(s123)))
        return LOOP_BAIL_LTE;
    le->formula = euler ? LTE_FORMULA_EULER : LTE_FORMULA_DD3;
    le->h1 = h;
    le->h2 = hl;
    le->h3 = hl2;
    le->coef = coef;
    le->s12 = s12;
    le->s23 = s23;
    le->s123 = s123;
    le->xc = xc;
    le->xl = s->xlast;
    le->q = q;
    le->q1 = ring_slot(s, s->qring, 0);
    le->q2 = ring_slot(s, s->qring, 1);
    le->q3 = ring_slot(s, s->qring, 2);
    le->iq1 = ring_slot(s, s->iqring, 0);
    le->J = J;
    le->run = s->run;
    le->have_run = s->have_run;
    return 0;
}

/* THE ERROR TEST ON THE SEED'S FACTORS (newton.h's `lte_held`): J^-1 Eg by
   the sparse chord's own numeric of the seed's J, which the Newton left in
   place -- as the Python's `_Factored` solves with the chord's `fac` -- or,
   THE AFFINE STEP's (`lte_affine`), by the full Newton's numeric of the
   seed's J, the converged point's bit for bit; its flags tested as the full
   test's (`lu_quiet` 0) */
static void held_factors(lte_t *le, const newton_t *nt)
{
    le->lu_mode = LTE_LU_KLU;
    le->lu_num = nt->lte_affine ? nt->klu_num : nt->ck.klu_num;
    le->lu_sym = nt->klu_sym;
    le->lu_common = nt->klu_common;
    le->lu_klu_solve = nt->klu_solve;
}

/* the error test on the attempt's converged point (`lte_setup`, then
   pcx_lte; on the seed's factors where the Newton held them).  A numeric
   this attempt's Newton made is the test's too.  A full test with no run
   numeric to refactor -- the loop entered under the seed mark before
   anything made it (`_tran_loop_c._judge`) -- hands the attempt back,
   LOOP_BAIL_NUMERIC, and the Python's test makes it (KLU would refuse the
   NULL numeric too: the test is the loop's own, and named).  0 (`err` set),
   LOOP_BAIL_NUMERIC or LOOP_BAIL_LTE */
static long error_test(loop_t *s, loop_attempt_t *a)
{
    newton_t *nt = (newton_t *) s->newton;
    lte_t *le = (lte_t *) s->lte;
    long st;
    if (nt->num_made) le->klu_num = nt->klu_num;
    if (!nt->lte_held && le->klu_sym && !le->klu_num) return LOOP_BAIL_NUMERIC;
    if ((st = lte_setup(s, a, nt->xc, nt->qj, nt->Jj)) != 0) return st;
    if (nt->lte_held) held_factors(le, nt);
    st = CALL(s->lte_fn, pcx_lte, le);
    le->lu_mode = LTE_LU_NONE;
    if (st != LTE_DONE) return LOOP_BAIL_LTE;
    a->err = le->err;
    return 0;
}

/* a rejection the budget allows -- a growth always, a shrink while the
   point's rejections and the step allow (either family's budget at one
   point): 1, or 0 where it is spent */
static int retry_fits(const loop_t *s, const loop_attempt_t *a, double hn)
{
    double h = a->h;
    int growth = hn > h;
    return s->point_retries < s->max_retries
           && (growth || (s->rejects < s->max_reject && h > s->minstep));
}

/* the rejection retried at the point: its counts, the next step `max(hn,
   minstep)` -- either family's (`_SteppingLoop.judge`) */
static void retry_note(loop_t *s, const loop_attempt_t *a, double hn)
{
    int growth = hn > a->h;
    s->rejected++;
    s->point_retries++;
    s->rejects += !growth;
    s->imposed = 0;
    s->landing = a->landing;
    s->is_first = a->is_first;
    s->order_drop = 0;
    s->att_rejected = 1;
    s->t_break = a->t_break;
    s->h = pcx_py_max(hn, s->minstep);
}

/* THE FORCE-ACCEPT (loop.h): the attempt's (t, h, the point's
   rejections) into `forced`, as `_SteppingLoop.judge` appends them, counted;
   its order drop noted for after its accept */
static void force_note(loop_t *s, loop_attempt_t *a)
{
    double *f = s->forced + 3 * s->nforced;
    f[0] = a->t;
    f[1] = a->h;
    f[2] = (double) s->rejects;
    s->nforced++;
    a->forced = 1;
}

static int retry_at_point(loop_t *s, loop_attempt_t *a)
{
    ctrl_t *ct = (ctrl_t *) s->ctrl;
    if (!retry_fits(s, a, ct->h_next)) return 0;
    attempt_made(s, a, 1, 0);
    retry_note(s, a, ct->h_next);
    return 1;
}

/* THE EARLY ABORT's rejection (`_SteppingLoop.take`'s, `IntegralController.
   reject_early`): the law at the estimate the Newton stopped at, its retry
   record; the point's counts and the next step as `retry_at_point` keeps
   them; the Newton's iteration counted.  Nothing of the attempt is recorded
   as made: the cache, the rings and the `att_*` fields stay the last made
   attempt's, as the Python's raise leaves its state */
static void early_reject(loop_t *s, const loop_attempt_t *a)
{
    ctrl_t *ct = (ctrl_t *) s->ctrl;
    newton_t *nt = (newton_t *) s->newton;
    ct->err = nt->early_err;
    ct->p = (a->formula == PCX_FORMULA_EULER) ? 2.0 : 3.0;
    ct->h = a->h;
    ct->max_step = s->max_step;
    ct->point = s->npoint - 1;
    CALL(s->ctrl_fn, pcx_ctrl, ct);
    s->iters += nt->iters;
    if (nt->chord) s->fb_reused += nt->reused;
    else s->full_reused += nt->reused;
    s->early_checks += a->early_checks;
    if (s->hk >= 2) s->pred_fast++;
    s->rejected++;
    s->early_aborts++;
    ck_commit(s);
    s->point_retries++;
    s->rejects++;
    s->imposed = 0;
    s->landing = a->landing;
    s->is_first = a->is_first;
    s->order_drop = 0;
    s->t_break = a->t_break;
    s->h = pcx_py_max(ct->h_next, s->minstep);
}

/* THE NEWTON'S ITERATION LIMIT, rejected as `_SteppingLoop.take` rejects
   its exception: the attempt retried at a quarter of its step (above
   minstep: below it the rescue is the Python's), still imposed where its
   step was held; a rejection counted, its seed made; nothing of the attempt
   recorded as made, its iterations not counted (a failed solve adds none),
   the point's rejection counts and the law's record untouched */
static void newton_reject(loop_t *s, const loop_attempt_t *a)
{
    const newton_t *nt = (const newton_t *) s->newton;
    if (s->hk >= 2) s->pred_fast++;
    s->rejected++;
    s->newton_rejects++;
    s->early_checks += a->early_checks;
    /* (the full Newton's solves: a refactor of the run's numeric each, but
       where it held the values: pcx_held.h) */
    if (nt->klu_sym) {
        s->fb_refactors += nt->maxiter;
        s->fb_reused += nt->reused;
    }
    ck_commit(s);
    s->imposed = a->clamped || s->imposed;
    s->landing = a->landing;
    s->is_first = a->is_first;
    s->order_drop = 0;
    s->t_break = a->t_break;
    s->h = a->h * 0.25;
}

/* THE BOUND's threshold (lte.h): half the error under which this attempt's
   law decides as at none -- grown by the whole `max_growth` ((target /
   e)^(1/p) at least it) or held at `max_step` (h times that at least
   max_step), target 0.9^p as ctrl.c's -- where the law itself, asked on
   copies of its state at no error and at three quarters of that error (a
   margin for the solve's own rounding), decides the same: its step is then
   the same for any error up to there.  Else 0: no skip */
static double law_free(const loop_t *s, const ctrl_t *ct, const loop_attempt_t *a)
{
    ctrl_t lo = *ct, hi;
    double p = (a->formula == PCX_FORMULA_EULER) ? 2.0 : 3.0, target = pow(0.9, p);
    double t = target / pow(ct->max_growth, p);
    if (s->max_step > 0.0) {
        double c = target * pow(a->h / s->max_step, p);
        if (c > t) t = c;
    }
    lo.p = p;
    lo.h = a->h;
    lo.max_step = s->max_step;
    lo.point = s->npoint - 1;
    hi = lo;
    lo.err = 0.0;
    hi.err = 0.75 * t;
    CALL(s->ctrl_fn, pcx_ctrl, &lo);
    CALL(s->ctrl_fn, pcx_ctrl, &hi);
    return (lo.accepted && hi.accepted && lo.h_next == hi.h_next) ? 0.5 * t : 0.0;
}

/* 3. judge (`_SteppingLoop.judge`, `_LMMSteps.judge`): a fixed grid's next
   step; adaptive, the error test (`error_test`), the controller's law, the
   rejection budget (`retry_at_point`).  LOOP_JUDGE_ACCEPT (`h_next` set),
   LOOP_JUDGE_RETRY, or the status to stop with (the budget spent: the
   force-accept and its warning's record are the Python's, the law's
   record put back as it was) */
static long judge(loop_t *s, loop_attempt_t *a)
{
    ctrl_t *ct = (ctrl_t *) s->ctrl;
    long had_retry, kept_point, had_q, st;
    double kept_h, kept_err, kept_q;
    a->err = 0.0;
    a->forced = 0;
    if (!s->adaptive) {
        a->h_next = s->timestep;
        return LOOP_JUDGE_ACCEPT;
    }
    had_retry = ct->have_retry;
    kept_point = ct->retry_point;
    had_q = ct->have_q;
    kept_h = ct->retry_h;
    kept_err = ct->retry_err;
    kept_q = ct->q_carried;
    ((lte_t *) s->lte)->skip_below = s->lte_bound ? law_free(s, ct, a) : 0.0;
    if ((st = error_test(s, a)) != 0) return st;
    ct->err = a->err;
    /* (`_max_error`'s exponent: the order + 1; the point the attempt left
       from as an index, where the Python keeps the object) */
    ct->p = (a->formula == PCX_FORMULA_EULER) ? 2.0 : 3.0;
    ct->h = a->h;
    ct->max_step = s->max_step;
    ct->point = s->npoint - 1;
    CALL(s->ctrl_fn, pcx_ctrl, ct);
    if (!ct->accepted) {
        if (retry_at_point(s, a)) return LOOP_JUDGE_RETRY;
        if (s->force_c) {
            /* THE FORCE-ACCEPT (loop.h): the controller's retry record as
               its law left it; a shrink forced, the clamp after it; a
               growth past the retries the law's own step */
            if (!(ct->h_next > a->h)) {
                force_note(s, a);
                a->h_next = pcx_py_min(s->max_step, a->h * ct->max_growth);
            } else {
                a->h_next = ct->h_next;
            }
            s->rejects = s->point_retries = 0;
            return LOOP_JUDGE_ACCEPT;
        }
        ct->have_retry = had_retry;
        ct->retry_point = kept_point;
        ct->retry_h = kept_h;
        ct->retry_err = kept_err;
        ct->have_q = had_q;
        ct->q_carried = kept_q;
        return LOOP_BAIL_FORCE;
    }
    s->rejects = s->point_retries = 0;
    a->h_next = ct->h_next;
    return LOOP_JUDGE_ACCEPT;
}

/* the accepted point's bookkeeping either family makes (`_SteppingLoop.
   accept`): its step into X and T, the statistics' extremes (set first,
   then replaced only when strictly beyond), the landing (`on_break`'s
   tolerance is `accept`'s), the point (into xlast where `copy_xlast`: the
   stage family's; the multistep family's points xlast at its node), the
   step history, the next step */
static void accept_point(loop_t *s, const loop_attempt_t *a, const double *x, int copy_xlast)
{
    long n = s->n;
    double h = a->h, tn = a->tn;
    int on_break = a->t + h >= a->t_break * (1.0 - 1e-12);
    s->att_rejected = 0;
    s->imposed = 0;
    s->landing = a->landing || on_break;
    s->is_first = 0;
    s->order_drop = 0;
    s->t = tn;
    if (s->nout) {
        /* THE SAVED ROWS: the point's x[out_rows], and the point full in
           the ring of the newest */
        double *o = s->XO + s->k * s->nout;
        long j;
        for (j = 0; j < s->nout; j++) o[j] = x[s->out_rows[j]];
        PCOPY(s->X + (s->k % LOOP_XRING) * n, x, n);
    } else {
        PCOPY(s->X + s->k * n, x, n);
    }
    s->T[s->k] = tn;
    if (!s->have_hm || h < s->hmin) s->hmin = h;
    if (!s->have_hm || h > s->hmax) s->hmax = h;
    s->have_hm = 1;
    s->breaks += on_break;
    if (copy_xlast) PCOPY(s->xlast, x, n);
    s->have_dt_last2 = s->have_dt_last;
    s->dt_last2 = s->dt_last;
    s->dt_last = h;
    s->have_dt_last = 1;
    s->t_break = a->t_break;
    /* (`accept`'s `min(h_next, max_step)`: the first argument kept unless
       the second is strictly smaller) */
    s->h = s->adaptive ? pcx_py_min(a->h_next, s->max_step) : s->timestep;
    s->npoint++;
    s->k++;
}

/* 5. accept, the multistep family's: the attempt recorded, its order drop
   counted, the rings, the predictor's node, then the point's bookkeeping */
static void accept(loop_t *s, const loop_attempt_t *a)
{
    newton_t *nt = (newton_t *) s->newton;
    long n = s->n;
    double tn = a->tn;
    double *node;
    attempt_made(s, a, (int) s->adaptive, 1);
    s->euler_steps += (a->formula == PCX_FORMULA_EULER && s->base != PCX_FORMULA_EULER);
    /* the rings (`_ring_push`): the newest first, the oldest dropped -- the
       oldest slot written, the rotation moved on (`ring_slot`) */
    s->ring_o = (s->ring_o + s->hist_len - 1) % s->hist_len;
    PCOPY(ring_slot(s, s->qring, 0), nt->qj, n);
    PCOPY(ring_slot(s, s->iqring, 0), nt->iqj, n);
    s->qatt_p = ring_slot(s, s->qring, 0);
    s->iqatt_p = ring_slot(s, s->iqring, 0);
    /* the predictor's node (`_pred_note`: appended past every node, so its
       sort keeps it last and its dedupe -- `1e-14 * max(abs(t), 1.0)`,
       `_StagePredictor`'s -- compares it with the one before alone; the
       newest PRED_HIST_MAX kept, the capacity pred.c and the glue's `ht` /
       `hx` buffers share) */
    {
        double m = pcx_py_max(fabs(tn), 1.0);
        if (s->hk && fabs(tn - s->ht[s->hk - 1]) <= 1e-14 * m) {
            s->hk--;
        } else if (s->hk == PRED_HIST_MAX) {
            memmove(s->ht, s->ht + 1, (PRED_HIST_MAX - 1) * sizeof(double));
            s->hx_o = (s->hx_o + 1) % PRED_HIST_MAX;
            s->hk = PRED_HIST_MAX - 1;
        }
        s->ht[s->hk] = tn;
        node = s->hx + ((s->hx_o + s->hk) % PRED_HIST_MAX) * n;
        PCOPY(node, nt->xc, n);
        s->hk++;
        /* (the attempt's point and the last accepted one: this node) */
        s->xatt_p = node;
        s->xlast = node;
    }
    /* the step's companion at its point's index (`save`'s device currents:
       `_tran_loop_c._steps`) */
    s->SH[s->k] = a->h;
    s->SHL[s->k] = a->h_last;
    s->SF[s->k] = a->formula;
    accept_point(s, a, node, 0);
}
/* `remove_row_col` of the full `C` (n x n, row-major) into `dst` (m x m) */
static void reduce_mat(const double *C, double *dst, long n, long r)
{
    long i, j, o = 0;
    for (i = 0; i < n; i++) {
        if (i == r) continue;
        for (j = 0; j < n; j++) if (j != r) dst[o++] = C[i * n + j];
    }
}

/* `_LiveMonodromy._prune`'s test on the state one step on: 1 where a
   column is zero in P_n, P_{n-1} and Pq_n alike (`np.any(P != 0, axis=0)`:
   a NaN live) -- the prune then the Python's */
static int walk_dies(const loop_t *s)
{
    long m = s->m, w = s->w, r, c;
    const double *P0 = s->Pb[s->p0], *P1 = s->Pb[s->p1], *Pq = s->Pqb[s->pq];
    for (c = 0; c < w; c++) {
        int live = 0;
        for (r = 0; r < m && !live; r++)
            live = P0[r * w + c] != 0.0 || P1[r * w + c] != 0.0 || Pq[r * w + c] != 0.0;
        if (!live) return 1;
    }
    return 0;
}

/* the walk's step map after step `a` (`_walk_lmm`'s, `_lmmsens_c.step`): the
   step's J and C reduced, its coefficients (`companion_coefficients`:
   Gear-2's alphas, Euler's `1.0 / h` and `-1.0 / h`, the trapezoid's
   `2.0 / h`, `-2.0 / h` and -1), lmmsens.c on the live columns, then the
   rings moved on (`_LiveMonodromy.advance`; its prune, on its first steps
   and then every 64th, tested).  0, LOOP_WALK_MAP: the map handed back,
   the rings as they were, or LOOP_WALK_PRUNE: a column dead, the rings
   moved on and the prune the Python's */
static long walk_map(loop_t *s, const loop_attempt_t *a)
{
    newton_t *nt = (newton_t *) s->newton;
    lmmsens_t *mp = (lmmsens_t *) s->map;
    long fr = 3 - s->cn - s->cp, p2 = 3 - s->p0 - s->p1, st;
    double h = a->h;
    reduce_mat(nt->Jj, s->Jf, s->n, s->iref);
    reduce_mat(nt->Cj, s->Cr[fr], s->n, s->iref);
    mp->b = 0.0;
    if (a->formula == PCX_FORMULA_GEAR2) {
        mp->L = 3;
        mp->alpha[0] = a->a0;
        mp->alpha[1] = a->a1;
        mp->alpha[2] = a->a2;
    } else {
        mp->L = 2;
        mp->alpha[0] = (a->formula == PCX_FORMULA_EULER ? 1.0 : 2.0) / h;
        mp->alpha[1] = (a->formula == PCX_FORMULA_EULER ? -1.0 : -2.0) / h;
        if (a->formula != PCX_FORMULA_EULER) mp->b = -1.0;
    }
    mp->w = s->w;
    mp->P0 = s->Pb[s->p0];
    mp->P1 = s->Pb[s->p1];
    mp->Pq = s->Pqb[s->pq];
    mp->C1 = s->Cr[s->cn];
    mp->C2 = s->Cr[s->cp];
    mp->Cn = s->Cr[fr];
    mp->Jf = s->Jf;
    mp->Pn = s->Pb[p2];
    mp->Pqn = s->Pqb[1 - s->pq];
    /* (the capacitances' column lists the last map made, moved on one
       place: the first map of a call reads them afresh) */
    mp->reuse = s->maps ? 3 : 0;
    st = CALL(s->map_fn, pcx_lmmsens, mp);
    if (st != LMMSENS_DONE) {
        s->map_status = st;
        return LOOP_WALK_MAP;
    }
    s->maps++;
    s->p1 = s->p0;
    s->p0 = p2;
    s->pq = 1 - s->pq;
    s->cp = s->cn;
    s->cn = fr;
    s->mono_n++;
    if ((s->mono_n <= 4 || s->mono_n % 64 == 0) && walk_dies(s)) return LOOP_WALK_PRUNE;
    return 0;
}

/* the walk (`_lmmwalk_c`): the table's steps from `wj`, each made by `take`
   with its end the grid's, accepted (every one: no judge), then its map.
   It stops before a step a unit hands back, nothing of it made; or after a
   step whose map handed back or whose prune is the Python's
   (LOOP_WALK_MAP, LOOP_WALK_PRUNE: `wj` past it) */
static long walk(loop_t *s)
{
    loop_attempt_t a;
    long st;
    for (; s->wj < s->wsteps; s->wj++) {
        if (s->k >= s->cap) return LOOP_FULL;
        memset(&a, 0, sizeof a);
        a.t = s->t;
        a.h = s->wh[s->wj];
        a.tn = s->wt[s->wj];
        a.have_tn = 1;
        a.is_first = (int) s->is_first;
        a.t_break = INFINITY;
        if ((st = take(s, &a)) != 0) return st;
        accept(s, &a);
        if ((st = walk_map(s, &a)) != 0) {
            s->wj++;
            return st;
        }
    }
    return LOOP_DONE;
}

/* THE STAGE FAMILY (loop.h) */

/* the start `x`'s record in output set `o` (`A` assemblies): the stage
   whose bytes are `x`'s -- `_memo_get`'s key -- the latest put where
   several are (`_memo_put`'s update): its q, C, G, i into `a`.  1, or 0 */
static int stage_find(const loop_t *s, long o, long A, const double *x, loop_attempt_t *a)
{
    long n = s->n, nn = n * n, k;
    for (k = 3 * A - 1; k >= 0; k--) {
        if (memcmp(s->oset[o][0] + k * n, x, (size_t) n * sizeof(double))) continue;
        a->rq = s->oset[o][1] + k * n;
        a->ri = s->oset[o][2] + k * n;
        a->rC = s->oset[o][3] + k * nn;
        a->rG = s->oset[o][4] + k * nn;
        return 1;
    }
    return 0;
}

/* a pass's G from the core's bin into `G`: at the pattern's entries
   alone where the pass wrote the pattern (`pass_zero`; the buffer zero off
   it), else whole */
static void pass_G(const loop_t *s, double *G, const double *binG)
{
    long k;
    if (s->pass_zero)
        for (k = 0; k < s->cnpat; k++) G[s->cpat[k]] = binG[s->cpat[k]];
    else
        COPY(G, binG, s->n * s->n);
}

/* the core's passes at the start as `_tran_core.passes` makes them
   (formula 4; its want bits -- the pattern's where the core has one, C
   written there alone, the buffer zero off it -- C its own input and
   output, q in place, G and i from the core's bins) into `xr_*`, the
   record no generation holds: one call for the context's 'q' and the
   estimate's 'CGi', each output the same bits; the core's flags are not
   numpy's: cleared */
static void stage_pass(loop_t *s, loop_attempt_t *a)
{
    radau_t *rs = (radau_t *) s->radau;
    core_fn_t core = (core_fn_t) rs->core_fn;
    long n = s->n;
    core(rs->core, s->xlast, rs->T, s->pass_bits, PCX_FORMULA_PASSES, 0.0, 0.0, 0.0, 1.0, 0.0,
         rs->dummy, rs->dummy, rs->dummy, rs->dummy, s->xr_C, s->xr_C, s->xr_q, rs->dummy,
         rs->dummy, rs->dummy, rs->dummy);
    pass_G(s, s->xr_G, rs->binG);
    COPY(s->xr_i, rs->bini, n);
    feclearexcept(FE_ALL_EXCEPT);
    a->rq = s->xr_q;
    a->rC = s->xr_C;
    a->rG = s->xr_G;
    a->ri = s->xr_i;
}

/* the start's record as `_coupled_stage_context` reads its charge: in the
   last made attempt's generation (the first attempt: the entry's memo,
   which the glue copied into `xr_*` where it holds the start), else the
   core's passes -- counted, as `_tran_core.passes` counts them */
static void stage_start(loop_t *s, loop_attempt_t *a)
{
    if (s->made == 0 && s->first_rec) {
        a->rq = s->xr_q;
        a->rC = s->xr_C;
        a->rG = s->xr_G;
        a->ri = s->xr_i;
        return;
    }
    if (s->made > 0 && stage_find(s, s->gen0, s->A0, s->xlast, a)) return;
    stage_pass(s, a);
    a->passes++;
}

/* the start's record as the estimate reads it (`_memo_get` after the
   Newton's puts): this attempt's own set first (a stage the start's very
   bytes), else the context's -- a generation's, or the passes then made,
   made again (counted: the estimate's own; the same bits).  A record
   found is the estimate's memo hit (`radau.est:memo`) */
static void stage_est_rec(loop_t *s, loop_attempt_t *a)
{
    if (stage_find(s, a->set, a->A, s->xlast, a) || a->passes == 0) {
        a->estmemo = 1;
        return;
    }
    a->passes++;
}

/* u(tt) into row `row` of `ust`: a time this attempt asked before is that
   answer (the step's source memo, `_source_at`'s, by Python's `==`), else
   the table's -- a direct pass, counted.  0, or LOOP_BAIL_SOURCES */
static long stage_u(loop_t *s, loop_attempt_t *a, double tt, long row)
{
    sources_t *src = (sources_t *) s->src;
    long n = s->n, k;
    for (k = 0; k < a->nu; k++) {
        if (a->ut[k] != tt) continue;
        if (a->us[k] != row) COPY(s->ust + row * n, s->ust + a->us[k] * n, n);
        a->uhit++;
        return 0;
    }
    src->mode = SOURCES_U;
    src->t = tt;
    if (CALL(s->src_fn, pcx_sources, src) != SOURCES_DONE) return LOOP_BAIL_SOURCES;
    COPY(s->ust + row * n, src->out, n);
    a->ut[a->nu] = tt;
    a->us[a->nu] = row;
    a->nu++;
    a->umiss++;
    return 0;
}

/* C F where `est_pat` (`_tran_radau._c_times`): each row's pattern entries'
   products C[i, j] F[j] added in `cpat`'s order (row-major) to +0.0 --
   `np.bincount`'s sequential sums; `packed` C the pattern's values in its
   order, else n x n */
static void tc_cmul(const loop_t *s, const double *C, int packed, const double *F, double *y)
{
    long n = s->n, k;
    const int64_t *row = s->crow, *col = s->ccol;
    for (k = 0; k < n; k++) y[k] = 0.0;
    for (k = 0; k < s->cnpat; k++)
        y[row[k]] += (packed ? C[k] : C[s->cpat[k]]) * F[col[k]];
}

/* `_radau_error_estimate` with the cost transform off (a fresh real
   factor) into the error test's `lte`: F1 = (dd1 Z1 + dd2 Z2 + dd3 Z3) / h
   (Z_i = Y_i - x_n), the right-hand side C_n F1 + f0 (numpy's matmul,
   dgemv row-major; f0 = -(i_n + u(t_n))), the real factor (gamma_r / h)
   C_n + G_n over the full width then reduced, numpy's solve (dgesv on its
   column-major copy; numpy's errstate there raises only on invalid), the
   estimate with +0.0 at the reference row -- numpy's operations in their
   order.  0, or LOOP_BAIL_ESTIMATE where numpy would warn or raise */
static long stage_estimate(loop_t *s, const loop_attempt_t *a, const double *Y)
{
    lte_t *le = (lte_t *) s->lte;
    long n = s->n, r = s->iref, i, j, ri, cj;
    int64_t m = n - 1, one = 1, info = 0;
    double h = a->h, g, *F = s->eF, *rhs = le->lte;
    volatile double sink;
    const double *x = s->xlast, *u0 = s->ust + 4 * n;
    int flags = s->under_ok ? (PCX_FP_FLAGS & ~FE_UNDERFLOW) : PCX_FP_FLAGS;
    feclearexcept(FE_ALL_EXCEPT);
    for (i = 0; i < n; i++)
        F[i] = ((s->dd1 * (Y[i] - x[i]) + s->dd2 * (Y[n + i] - x[i]))
                + s->dd3 * (Y[2 * n + i] - x[i])) / h;
    if (s->est_pat)
        tc_cmul(s, a->rC, 0, F, rhs);
    else
        ((dgemv64_t) s->dgemv)(PCX_CBLAS_ROW_MAJOR, PCX_CBLAS_NO_TRANS, n, n, 1.0, a->rC, n, F, 1,
                               0.0, rhs, 1);
    for (i = 0; i < n; i++) rhs[i] = rhs[i] + (-(a->ri[i] + u0[i]));
    for (i = 0, ri = 0; i < n; i++) if (i != r) s->eb[ri++] = rhs[i];
    g = s->gamma_r / h;
    for (j = 0, cj = 0; j < n; j++) {
        for (i = 0, ri = 0; i < n; i++) {
            double v = g * a->rC[i * n + j] + a->rG[i * n + j];
            /* (the reference row and column: made, as numpy makes the full
               factor before it drops them -- their flags count) */
            if (i == r || j == r) {
                sink = v;
                continue;
            }
            s->eA[cj * m + ri] = v;
            ri++;
        }
        if (j != r) cj++;
    }
    (void) sink;
    if (fetestexcept(flags)) return LOOP_BAIL_ESTIMATE;
    feclearexcept(FE_ALL_EXCEPT);
    ((dgesv64_t) s->dgesv)(&m, &one, s->eA, &m, s->eipiv, s->eb, &m, &info);
    if (info != 0 || fetestexcept(FE_INVALID)) {
        feclearexcept(FE_ALL_EXCEPT);
        return LOOP_BAIL_ESTIMATE;
    }
    feclearexcept(FE_ALL_EXCEPT);
    pcx_put_ref(s->eb, rhs, n, r);
    return 0;
}

/* 2. take, the stage family's (`_rk_step_coupled`: the dense coupled
   Newton, the cost transform off): the stage times from the step's end as
   `_coupled_stage_context` makes them (`tn = t_end - h`, `tn + c_i h`), the
   step's nodes in merge order, the start's record, the sources at the stage
   times, the seeds, the C stage Newton writing the set the last made
   attempt's is not in, each stage's screen, the sources at the end
   (`_finish_stage_step`'s `iq`) and, adaptive, the start's record again,
   its sources and the estimate.  0, or the status to stop with: before the
   Newton nothing of the attempt is made; after it, its result is held for
   the Python's repeat (the glue's `_tran_radau_c.hold`) */
static long stage_take(loop_t *s, loop_attempt_t *a)
{
    radau_t *rs = (radau_t *) s->radau;
    long n = s->n, i, st, o;
    double h = a->h;
    const double *Y;
    a->tn = a->t + h;
    a->t0 = a->tn - h;
    for (i = 0; i < 3; i++) a->ts[i] = a->t0 + s->ct[i] * h;
    a->formula = 0;
    a->nu = a->umiss = a->uhit = a->passes = a->estmemo = 0;
    s->held = 0;
    s->cur_h = h;
    if (!pcx_stage_order(a->ts, a->tn, s->hk, s->ht, a->nodes, a->ord)) return LOOP_BAIL_NODES;
    stage_start(s, a);
    a->fast = pcx_stage_seeds(s->pred_fn, (pred_t *) s->pred, s->hk, a->ts, s->xlast, s->useed,
                              n);
    if (a->fast < 0) return LOOP_BAIL_PRED;
    for (i = 0; i < 3; i++) if ((st = stage_u(s, a, a->ts[i], i)) != 0) return st;
    o = a->set = (s->gen0 == 0) ? 1 : 0;
    COPY(s->hq, a->rq, n);
    rs->qn = s->hq;
    rs->u = s->ust;
    rs->seed = s->useed;
    rs->h = h;
    rs->Ya = s->oset[o][0];
    rs->qa = s->oset[o][1];
    rs->ia = s->oset[o][2];
    rs->Ca = s->oset[o][3];
    rs->Ga = s->oset[o][4];
    rs->klu.klu_num = s->klu_cur;
    if (CALL(s->radau_fn, pcx_radau, rs) != RADAU_CONVERGED) return LOOP_BAIL_RADAU;
    s->held = 1;
    if (rs->klu.klu_sym) s->klu_cur = rs->klu.klu_out;
    a->A = rs->assemblies;
    Y = a->Ys = s->oset[o][0] + (a->A - 1) * 3 * n;
    {
        long b = ((a->A - 1) * 3 + 2) * n;
        a->q3 = s->oset[o][1] + b;
        a->i3 = s->oset[o][2] + b;
        a->C3 = s->oset[o][3] + b * n;
        a->G3 = s->oset[o][4] + b * n;
    }
    a->cmax = s->cmax;
    if (!pcx_stage_screen(s->branch_fn, (branch_t *) s->branch,
                          s->oset[o][3] + (a->A - 1) * 3 * n * n, n, &a->cmax))
        return LOOP_BAIL_SCREEN;
    if ((st = stage_u(s, a, a->tn, 3)) != 0) return st;
    if (!s->adaptive) return 0;
    stage_est_rec(s, a);
    if ((st = stage_u(s, a, a->t0, 4)) != 0) return st;
    return stage_estimate(s, a, Y);
}

/* the coupled family's part of an attempt made: its set the last made
   attempt's (`gen0`), the one before kept by its stages (`ygen1`), its
   assemblies, the stage KLU's counts */
static void co_made(loop_t *s, const loop_attempt_t *a)
{
    radau_t *rs = (radau_t *) s->radau;
    long n = s->n;
    if (s->gen0 >= 0) {
        COPY(s->ygen1, s->oset[s->gen0][0], s->A0 * 3 * n);
        s->A1 = s->A0;
    }
    s->gen0 = a->set;
    s->A0 = a->A;
    s->st_assemblies += a->A;
    if (rs->klu.klu_sym) {
        s->st_klu_refactors += rs->klu.refactors;
        s->st_klu_factors += rs->klu.factors;
        s->st_klu_pivot += rs->klu.pivot_fallbacks;
        s->st_klu_resid += rs->klu.residual_fallbacks;
        s->st_klu_on++;
    }
}

/* ---- the transform's attempts (`tmode`: `_rk_step_transformed`) ---- */

/* (the family's retry law, below: the early abort's rejection takes it) */
static double stage_retry(loop_t *s, const loop_attempt_t *a, double worst, double p);

/* the memo's generation in slot g: its record k's state (n) */
static double *tg_state(const loop_t *s, long g, long k)
{
    return s->tg + (g * LOOP_TG_MAX + k) * s->n;
}

/* the record of the state x in slot g (`_memo_get`'s key: the state's
   bytes): its index, or -1 */
static long tg_find(const loop_t *s, long g, const double *x)
{
    long k;
    for (k = 0; k < s->tg_n[g]; k++)
        if (!memcmp(tg_state(s, g, k), x, (size_t) s->n * sizeof(double))) return k;
    return -1;
}

/* `_memo_get`'s record at x: its passes (LOOP_TG_*) -- this attempt's
   generation's, else the one before's; 0 where neither holds one */
static long tg_get(const loop_t *s, const double *x)
{
    long k = tg_find(s, s->tg_gen, x);
    if (k >= 0) return s->tg_f[s->tg_gen][k];
    k = tg_find(s, s->tg_prev, x);
    return k >= 0 ? s->tg_f[s->tg_prev][k] : 0;
}

/* `_memo_put` of the passes f at x: into this attempt's record, made from
   the one before's where that holds one (an attempt puts four at most
   into its new generation: LOOP_TG_MAX holds them) */
static void tg_put(loop_t *s, const double *x, long f)
{
    long g = s->tg_gen, k = tg_find(s, g, x), j;
    if (k < 0) {
        k = s->tg_n[g]++;
        memcpy(tg_state(s, g, k), x, (size_t) s->n * sizeof(double));
        j = tg_find(s, s->tg_prev, x);
        s->tg_f[g][k] = j >= 0 ? s->tg_f[s->tg_prev][j] : 0;
    }
    s->tg_f[g][k] |= f;
}

/* `_memo_step`: the last made attempt's generation becomes the one before
   and the attempt's own opens in the lowest slot neither holds -- the two
   kept until it is made, so a stop takes the roll back (`tc_undo`) */
static void tg_roll(loop_t *s, loop_attempt_t *a)
{
    long k;
    a->tg_gen0 = s->tg_gen;
    a->tg_prev0 = s->tg_prev;
    for (k = 0; k == s->tg_gen || k == s->tg_prev; k++) {}
    s->tg_prev = s->tg_gen;
    s->tg_gen = k;
    s->tg_n[k] = 0;
}

/* the fallback's `_memo_step`, the attempt's second: the transform part's
   generation becomes the one before, the fallback's own opens in the slot
   none of the three holds -- the attempt's start's two stand, so a stop
   takes both rolls back */
static void tg_roll2(loop_t *s, const loop_attempt_t *a)
{
    long k;
    for (k = 0; k == s->tg_gen || k == s->tg_prev || k == a->tg_prev0; k++) {}
    s->tg_prev = s->tg_gen;
    s->tg_gen = k;
    s->tg_n[k] = 0;
}

/* an attempt not made, taken back: the memo's roll, and the point's f0
   where it made it (the Python's repeat makes and counts both) */
static void tc_undo(loop_t *s, const loop_attempt_t *a)
{
    s->tg_gen = a->tg_gen0;
    s->tg_prev = a->tg_prev0;
    s->have_f0 = a->had_f0;
    s->f0_point = a->f0_point0;
    /* (the real factor on KLU: the numeric the attempt found, any other
       freed -- the Python's repeat makes the sequence again from it) */
    if (s->rk_klu) pcx_klu_finish(&((radau_tf_t *) s->tc)->rk, 1);
    if (!a->repat) {
        /* (the complex factor's: a fresh factor the attempt made freed, the
           numeric it found put back -- the Python's repeat makes the same
           refactors and factors from it) */
        radau_tf_t *tf = (radau_tf_t *) s->tc;
        void *num = tf->Numeric;
        if (num != tf->z_num) ((klu_free_numeric_t) s->klu_free_znum)(&num, tf->Common);
        tf->Numeric = tf->z_num;
    } else {
        /* (the new pattern's analysis and factor freed, the old put back:
           the Python's repeat makes its own) */
        radau_tf_t *tf = (radau_tf_t *) s->tc;
        radau_fold_t *fo = (radau_fold_t *) s->fold;
        void *sym = tf->Symbolic, *num = tf->Numeric;
        ((klu_free_numeric_t) s->klu_free_znum)(&num, tf->Common);
        ((klu_free_numeric_t) s->klu_free_sym)(&sym, tf->Common);
        tf->Symbolic = a->old_sym;
        tf->Numeric = a->old_num;
        tf->Ap = (int *) a->old_Ap;
        tf->Ai = (int *) a->old_Ai;
        fo->nz = (const uint8_t *) a->old_nz;
        fo->nnz = a->old_nnz;
        fo->nz_at = a->old_at;
        s->pcur = a->old_pcur;
    }
}

/* x_n's record's pass k (0 q, 1 i, 2 C, 3 G) as the C reads it: in the
   end set it was made in (`te_x`), the coupled set a fallback wrote it in
   (`fbx`), else `xr_*` */
static const double *tc_xv(const loop_t *s, long k)
{
    if (s->te_x >= 0) return s->te[s->te_x][k];
    if (s->fbx) return s->fbv[k];
    return k == 0 ? s->xr_q : k == 1 ? s->xr_i : k == 2 ? s->xr_C : s->xr_G;
}

/* one core call at x as `_tran_core.passes` makes it (formula 4, the want
   bits `bits` -- the pattern's where the core has one, C written there
   alone, the buffer zero off it -- each pass's values whatever else is
   asked): q and C into the buffers given, G and i from the core's bins
   where given (`pass_G`); the core's flags are not numpy's: cleared */
static void tc_pass(loop_t *s, const double *x, long bits, double *q, double *C, double *G,
                    double *iv)
{
    radau_tf_t *tf = (radau_tf_t *) s->tc;
    core_fn_t core = (core_fn_t) tf->core_fn;
    long n = s->n, k;
    if (s->tc_sets) {
        /* (packed sets: C written packed where a set takes it -- `csp`
           else -- G copied from the core's packed bin) */
        double *cp = C ? C : s->csp;
        core(tf->core, x, tf->T, bits | PCX_WANT_PATTERN | PCX_WANT_SETS, PCX_FORMULA_PASSES, 0.0,
             0.0, 0.0, 1.0,
             0.0, tf->dummy, tf->dummy, tf->dummy, tf->dummy, cp, cp, q, tf->dummy, tf->dummy,
             tf->dummy, tf->dummy);
        if (G) COPY(G, tf->binGp, s->cnpat);
        if (iv) COPY(iv, tf->bini, n);
        feclearexcept(FE_ALL_EXCEPT);
        return;
    }
    double *cw = s->tc_packed ? s->cs : C;
    core(tf->core, x, tf->T, bits, PCX_FORMULA_PASSES, 0.0, 0.0, 0.0, 1.0, 0.0,
         tf->dummy, tf->dummy, tf->dummy, tf->dummy, cw, cw, q, tf->dummy, tf->dummy, tf->dummy,
         tf->dummy);
    if (s->tc_packed) {
        /* (packed: C gathered from the scratch where a set takes it, G
           from the bin) */
        if (C)
            for (k = 0; k < s->cnpat; k++) C[k] = s->cs[s->cpat[k]];
        if (G)
            for (k = 0; k < s->cnpat; k++) G[k] = tf->binG[s->cpat[k]];
    } else if (G) {
        pass_G(s, G, tf->binG);
    }
    if (iv) COPY(iv, tf->bini, n);
    feclearexcept(FE_ALL_EXCEPT);
}

/* a C set as a dense reader reads it: packed (`tc_packed`), scattered into
   `cs` -- every pattern entry written, the rest zero -- else itself */
static const double *tc_cdense(loop_t *s, const double *C)
{
    long k;
    if (!s->tc_packed) return C;
    for (k = 0; k < s->cnpat; k++) s->cs[s->cpat[k]] = C[k];
    return s->cs;
}

/* x_n's passes made into `xr_*` where the C holds none of `need` (one
   call makes them all: each pass's values whatever else it is asked) */
static void tc_xmake(loop_t *s, long need)
{
    if (s->te_x >= 0 || s->fbx || (s->xfields & need) == need) return;
    tc_pass(s, s->xlast, s->pass_bits, s->xr_q, s->xr_C, s->xr_G, s->xr_i);
    s->xfields = LOOP_TG_Q | LOOP_TG_I | LOOP_TG_C | LOOP_TG_G;
}

/* numpy's division of the complex (re, im) by the real h: its loop's form
   (Smith's, the divisor's imaginary part +0.0) */
static void tc_cdiv(double re, double im, double h, double *qr, double *qi)
{
    double rat = 0.0 / h, scl = 1.0 / (h + 0.0 * rat);
    *qr = (re + im * rat) * scl;
    *qi = (im - re * rat) * scl;
}

/* `_radau_frozen`'s scalars for the step h: P's rows 0 and 1 (the
   Newton's `p`) where h is not the step they were made for (numpy's
   `(diag(lam) @ Tinv) / h` under its errstate(all='raise'), the product
   numpy's in `tcm`), then the factors' s0 = lam0.real / h and c1 = lam1 /
   h.  0, or 1: a flag that errstate raises on, or h outside the fold's
   range (the Python's) */
static int tc_scalars(loop_t *s, double h)
{
    radau_tf_t *tf = (radau_tf_t *) s->tc;
    radau_fold_t *fo = (radau_fold_t *) s->fold;
    long k;
    if (!(1e-290 < h && h < 1e290)) return 1;
    feclearexcept(FE_ALL_EXCEPT);
    if (!s->tc_hp || h != s->tc_h) {
        for (k = 0; k < 6; k++)
            tc_cdiv(s->tcm[2 * k], s->tcm[2 * k + 1], h, &tf->p[2 * k], &tf->p[2 * k + 1]);
        if (fetestexcept(PCX_FP_FLAGS)) {
            feclearexcept(FE_ALL_EXCEPT);
            s->tc_hp = 0;
            return 1;
        }
        s->tc_h = h;
        s->tc_hp = 1;
    }
    fo->s0 = s->lam0r / h;
    tc_cdiv(s->lam1r, s->lam1i, h, &fo->c1r, &fo->c1i);
    feclearexcept(FE_ALL_EXCEPT);
    return 0;
}

/* the complex factor's new pattern (the fold's nonzeros off the last
   record's: `ComplexKLUSolver.prepare`'s new record, `_csc_of_dense`'s
   gather) into the loop's pattern buffer the current one is not in -- Ap,
   Ai and the mask laid out as A.T, its values into the fold's `ax` -- then
   `solve_prepared`'s new pattern: `klu_analyze` and a fresh
   `klu_z_factor` on it.  What it replaces is kept in the attempt for
   `tc_undo`.  0, or LOOP_BAIL_FOLD (KLU refused: the Python's) */
static long tc_repattern(loop_t *s, loop_attempt_t *a)
{
    radau_tf_t *tf = (radau_tf_t *) s->tc;
    radau_fold_t *fo = (radau_fold_t *) s->fold;
    long m = s->n - 1, i, j, k = 0, b = s->pcur == 0 ? 1 : 0;
    int *Ap = s->pAp[b], *Ai = s->pAi[b];
    uint8_t *nz = s->pnz[b];
    void *sym, *num;
    Ap[0] = 0;
    if (fo->onpat) {
        /* on the core's pattern the fold is zero off it (`fold_pattern`) and
           the mask off it zero from the buffer's start: its entries alone,
           in its order -- column by column, rows ascending, the scan's --
           each column closed as the next begins */
        long e, c = 0;
        for (e = 0; e < fo->pn; e++) {
            const int64_t t = fo->ptr[e], q = fo->pred[e];
            const long jj = (long) (t / m);
            const double re = fo->cf[2 * q], im = fo->cf[2 * q + 1];
            const int on = re != 0.0 || im != 0.0;
            for (; c < jj; c++) Ap[c + 1] = (int) k;
            nz[t] = (uint8_t) on;
            if (on) {
                Ai[k] = (int) (t % m);
                fo->ax[2 * k] = re;
                fo->ax[2 * k + 1] = im;
                k++;
            }
        }
        for (; c < m; c++) Ap[c + 1] = (int) k;
    } else {
        for (j = 0; j < m; j++) {
            for (i = 0; i < m; i++) {
                const double re = fo->cf[2 * (i * m + j)], im = fo->cf[2 * (i * m + j) + 1];
                const int on = re != 0.0 || im != 0.0;
                nz[j * m + i] = (uint8_t) on;
                if (on) {
                    Ai[k] = (int) i;
                    fo->ax[2 * k] = re;
                    fo->ax[2 * k + 1] = im;
                    k++;
                }
            }
            Ap[j + 1] = (int) k;
        }
    }
    sym = ((klu_analyze_t) s->klu_analyze)((int) m, Ap, Ai, tf->Common);
    if (!sym) return LOOP_BAIL_FOLD;
    num = ((klu_factor_t) s->klu_zfactor)(Ap, Ai, fo->ax, sym, tf->Common);
    if (!num) {
        ((klu_free_numeric_t) s->klu_free_sym)(&sym, tf->Common);
        return LOOP_BAIL_FOLD;
    }
    a->repat = 1;
    a->old_sym = tf->Symbolic;
    a->old_num = tf->Numeric;
    a->old_Ap = tf->Ap;
    a->old_Ai = tf->Ai;
    a->old_nz = (void *) fo->nz;
    a->old_nnz = fo->nnz;
    a->old_at = fo->nz_at;
    a->old_pcur = s->pcur;
    tf->Symbolic = sym;
    tf->Numeric = num;
    tf->Ap = Ap;
    tf->Ai = Ai;
    fo->nz = nz;
    fo->nnz = k;
    fo->nz_at = 1;
    s->pcur = b;
    return 0;
}

/* the real factor's values at the analysis solver's pattern (`_ours`'s
   take, once a step: the factor is frozen) into the KLU's `kAx`; 1 where a
   nonzero lies off the pattern (`_ours`'s count: the Python's fallback
   solver then) */
static int tc_rkgather(loop_t *s)
{
    radau_tf_t *tf = (radau_tf_t *) s->tc;
    const radau_fold_t *fo = (const radau_fold_t *) s->fold;
    const double *rf = fo->rf;
    long m = s->n - 1, k, nz = 0, nk = 0;
    /* (on the core's pattern the factor is +0.0 off it) */
    if (fo->onpat)
        for (k = 0; k < fo->pn; k++) nz += rf[fo->pred[k]] != 0.0;
    else
        for (k = 0; k < m * m; k++) nz += rf[k] != 0.0;
    for (k = 0; k < s->rk_nnz; k++) {
        tf->rk.kAx[k] = rf[s->rk_take[k]];
        nk += tf->rk.kAx[k] != 0.0;
    }
    return nz != nk;
}

/* THE COMPLEX FACTOR ON THE STRUCTURAL PATTERN (`zs_struct`): the fold's
   complex values at the analysis solver's positions -- the real factor's
   `rk_take` into the reduced m x m factor, row-major -- explicit zeros
   among them, packed into `zs_ax`, as `ComplexKLUSolver.prepare_structural`
   gathers them; 1 where a nonzero (a NaN one) lies off them -- the
   Python's `prepare` then -- by `count_nonzero`'s counts of both */
static int tc_ckgather(loop_t *s)
{
    const radau_fold_t *fo = (const radau_fold_t *) s->fold;
    const double *cf = fo->cf;
    long m = s->n - 1, k, nz = 0, nk = 0;
    /* (on the core's pattern the factor is +0.0 off it) */
    if (fo->onpat)
        for (k = 0; k < fo->pn; k++) {
            const int64_t q = fo->pred[k];
            nz += cf[2 * q] != 0.0 || cf[2 * q + 1] != 0.0;
        }
    else
        for (k = 0; k < m * m; k++) nz += cf[2 * k] != 0.0 || cf[2 * k + 1] != 0.0;
    for (k = 0; k < s->rk_nnz; k++) {
        const int64_t t = s->rk_take[k];
        s->zs_ax[2 * k] = cf[2 * t];
        s->zs_ax[2 * k + 1] = cf[2 * t + 1];
        nk += cf[2 * t] != 0.0 || cf[2 * t + 1] != 0.0;
    }
    return nz != nk;
}

/* `_FrozenTransform.real_solve` of `eb` in place: dgetrs on the kept LU,
   or the analysis solver's StructuralKLU (`pcx_klu_kept`, its sequence on
   the numeric the attempt holds: `solve_kept` where its real solves kept
   their refactor, `rk_held`).  0, or LOOP_BAIL_ESTIMATE where the
   Python raises (a singular factor, the solve failing, a flag numpy
   reports in the residual) */
static long tc_rsolve(loop_t *s)
{
    radau_tf_t *tf = (radau_tf_t *) s->tc;
    int64_t m = s->n - 1, one = 1, info = 0;
    if (s->rk_klu) {
        long st = pcx_klu_kept(&tf->rk, &tf->rk_held, s->eb, s->rkx, tf->rk_y, tf->rk_t, m,
                               &tf->rk_dense, tf->held_v, tf->held_st);
        feclearexcept(FE_ALL_EXCEPT);
        if (st) return LOOP_BAIL_ESTIMATE;
        COPY(s->eb, s->rkx, m);
        return 0;
    }
    ((dgetrs64_t) tf->dgetrs)("N", &m, &one, s->lua, &m, s->lupiv, s->eb, &m, &info, (size_t) 1);
    feclearexcept(FE_ALL_EXCEPT);
    return info != 0 ? LOOP_BAIL_ESTIMATE : 0;
}

/* `_radau_frozen`'s factors for the step (radau_fold.c, numpy's bytes) of
   x_n's C and G reduced: the real one into the loop's LU buffer
   column-major (`NumpyLU.make`; the Newton's first solve factors it), the
   complex one's nonzeros in the last record's pattern for KLU (the fold's
   `ax`, the Newton's `Ax`).  The fold counted where the Python takes it
   (P the step's already).  0, or LOOP_BAIL_FOLD: a flag, a non-finite
   input, nonzeros off the pattern (the Python's own path) */
static long tc_frozen(loop_t *s, loop_attempt_t *a)
{
    radau_fold_t *fo = (radau_fold_t *) s->fold;
    long n = s->n, m = n - 1, i, j;
    a->fold = s->tc_hp && a->h == s->tc_h;
    if (tc_scalars(s, a->h)) return LOOP_BAIL_FOLD;
    if (fo->onpat) {
        /* (on the core's pattern the fold reads x_n's C and G in place) */
        fo->Cf = tc_xv(s, 2);
        fo->Gf = tc_xv(s, 3);
    } else {
        reduce_mat(tc_xv(s, 2), s->crr, n, s->iref);
        reduce_mat(tc_xv(s, 3), s->grr, n, s->iref);
    }
    CALL(s->fold_fn, pcx_radau_fold, fo);
    if (fo->status != FOLD_STATUS_MADE) return LOOP_BAIL_FOLD;
    if (s->zs_struct) {
        if (tc_ckgather(s)) return LOOP_BAIL_FOLD;
    } else if (!fo->same) {
        long st = tc_repattern(s, a);
        if (st) return st;
    }
    if (s->rk_klu) return tc_rkgather(s) ? LOOP_BAIL_FOLD : 0;
    if (fo->onpat) {
        /* (the real factor +0.0 off the pattern: its entries put
           transposed, the rest zero) */
        memset(s->lua, 0, (size_t) (m * m) * sizeof(double));
        for (i = 0; i < fo->pn; i++) s->lua[fo->ptr[i]] = fo->rf[fo->pred[i]];
        return 0;
    }
    for (j = 0; j < m; j++)
        for (i = 0; i < m; i++) s->lua[j * m + i] = fo->rf[i * m + j];
    return 0;
}

/* x_n's charge for the context (`_coupled_stage_context`, before the
   memo's roll: the record's, else a 'q' pass), the roll, then its C and G
   frozen (the record's, else a 'CG' pass, put) */
static void tc_start(loop_t *s, loop_attempt_t *a)
{
    const long cg = LOOP_TG_C | LOOP_TG_G;
    if (!(tg_get(s, s->xlast) & LOOP_TG_Q)) a->xpass++;
    tc_xmake(s, LOOP_TG_Q);
    tg_roll(s, a);
    if ((tg_get(s, s->xlast) & cg) != cg) {
        a->xpass++;
        tg_put(s, s->xlast, cg);
    }
    tc_xmake(s, cg);
}

/* THE EARLY ABORT's check at the probe's iterate (`_radau_early_check`):
   f0 = -(i_n + u(t_n)) once a point (`early_f0`: x_n's i -- the memo's,
   else an 'i' pass -- and the start's source), F1 at the iterate, `C_n F1 +
   f0` (numpy's dgemv), reduced, dgetrs on the probe's LU, normalised by
   lte.c's STAGE judgement (`normalised(kept=True)`: the reference row out,
   the running reference folded in as `_reference` folds it).  0 to go on,
   LOOP_JUDGE_EARLY (over the threshold: abandoned, `worst` the rejection's),
   or the status to stop with */
static long tc_check(loop_t *s, loop_attempt_t *a)
{
    radau_tf_t *tf = (radau_tf_t *) s->tc;
    lte_t *le = (lte_t *) s->lte;
    long n = s->n, r = s->iref, i, ri, st;
    double h = a->h, *F = s->eF, *rhs = le->lte;
    const double *x = s->xlast, *Y = tf->Y, *Cn;
    int flags = s->under_ok ? (PCX_FP_FLAGS & ~FE_UNDERFLOW) : PCX_FP_FLAGS;
    if (!s->have_f0 || s->f0_point != s->npoint - 1) {
        if (!(tg_get(s, x) & LOOP_TG_I)) a->xpass++;
        tc_xmake(s, LOOP_TG_I);
        if ((st = stage_u(s, a, a->t0, 4)) != 0) return st;
        for (i = 0; i < n; i++) s->tcf0[i] = -(tc_xv(s, 1)[i] + s->ust[4 * n + i]);
        s->have_f0 = 1;
        s->f0_point = s->npoint - 1;
    }
    Cn = s->est_pat ? NULL : tc_cdense(s, tc_xv(s, 2));
    feclearexcept(FE_ALL_EXCEPT);
    for (i = 0; i < n; i++)
        F[i] = ((s->dd1 * (Y[i] - x[i]) + s->dd2 * (Y[n + i] - x[i]))
                + s->dd3 * (Y[2 * n + i] - x[i])) / h;
    if (s->est_pat)
        tc_cmul(s, tc_xv(s, 2), (int) s->tc_packed, F, rhs);
    else
        ((dgemv64_t) s->dgemv)(PCX_CBLAS_ROW_MAJOR, PCX_CBLAS_NO_TRANS, n, n, 1.0, Cn, n, F, 1,
                               0.0, rhs, 1);
    for (i = 0; i < n; i++) rhs[i] = rhs[i] + s->tcf0[i];
    if (fetestexcept(flags)) return LOOP_BAIL_ESTIMATE;
    for (i = 0, ri = 0; i < n; i++) if (i != r) s->eb[ri++] = rhs[i];
    if ((st = tc_rsolve(s)) != 0) return st;
    pcx_put_ref(s->eb, rhs, n, r);
    le->xc = Y + 2 * n;
    le->xl = x;
    le->h1 = h;
    le->run = s->run;
    le->have_run = s->have_run;
    if (CALL(s->lte_fn, pcx_lte, le) != LTE_DONE) return LOOP_BAIL_LTE;
    if (s->keeps_run) {
        COPY(s->run, le->out, n);
        s->have_run = 1;
    }
    a->checked = 1;
    a->worst = le->worst;
    return le->err > s->tc_th ? LOOP_JUDGE_EARLY : 0;
}

/* THE STALL CHECK (`_RadauStages._radau_stall_check`, `radau_stall_check`):
   an armed attempt whose Newton ran its iterations without converging,
   `tc_check` at the iterate it stopped at (tf->Y) against the stall's
   threshold, counted as the stall's (`stalled`, not `checked`): over it
   LOOP_JUDGE_EARLY, the attempt abandoned as an early abort is (`tc_abort`)
   and the C Newton's non-convergence counted as `_outcome` counts the
   Python's (`noconv`, not where the Python loop made it).  0: on to the
   fallback (or its hand-back), not armed or the threshold 0 included */
static long tc_stall(loop_t *s, loop_attempt_t *a)
{
    long checked = a->checked, st;
    double th = s->tc_th;
    if (!a->armed || !(s->stall_th > 0.0)) return 0;
    s->tc_th = s->stall_th;
    st = tc_check(s, a);
    s->tc_th = th;
    a->checked = checked;
    a->stalled = 1;
    if (st == LOOP_JUDGE_EARLY) {
        a->stallab = 1;
        a->noconv = !a->pyloop;
    }
    return st;
}

/* radau_tc.c's Newton on the loop's struct for `maxit` iterations from the
   seeds in `useed`, its end passes into the end set `o`: its status, its
   iterations and refactors added to the attempt's */
static long tc_call(loop_t *s, loop_attempt_t *a, long maxit, long o)
{
    radau_tf_t *tf = (radau_tf_t *) s->tc;
    long st;
    tf->maxiter = maxit;
    tf->e_q = s->te[o][0];
    tf->e_i = s->te[o][1];
    tf->e_C = s->te[o][2];
    tf->e_G = s->te[o][3];
    st = CALL(s->tc_fn, pcx_radau_tc, tf);
    a->iters += tf->iters;
    a->refact += tf->refactored;
    a->zfac += tf->z_factors;
    a->zpiv += tf->z_pivot;
    a->zres += tf->z_resid;
    return st;
}

/* on a new pattern (`tc_repattern`) the C Newton declines in the Python
   (`radau_tc:klu`) and the Python loop iterates: its first complex solve
   on the fresh factor, its second refactoring the same values (both made
   here: radau_tc.c with the numeric fresh, then with a refactor).  Armed,
   its first iteration alone, the check, then the C Newton serves the rest
   from the iterate -- the pattern now analysed -- its source reads the
   memo's hits; not armed, the Python loop makes every iteration.  The
   loop's iterations counted as its (`pyit`), the C's as the C's */
static long tc_newton_repat(loop_t *s, loop_attempt_t *a, long o)
{
    radau_tf_t *tf = (radau_tf_t *) s->tc;
    long n = s->n, st, it;
    tf->klu_fresh = 1;
    st = tc_call(s, a, 1, o);
    a->pyit = 1;
    a->iters = 0;
    a->pyloop = 1;
    if (st != RADAU_TC_MAXITER) return st;
    if (a->armed && s->tc_maxit > 1) {
        if ((st = tc_check(s, a)) != 0) return st;
        COPY(s->useed, tf->Y, 3 * n);
        tf->klu_fresh = 0;
        a->pyloop = 0;
        st = tc_call(s, a, s->tc_maxit - 1, o);
        a->tuhit = 3 + 3 * (a->iters - 1);
        a->served = st == RADAU_TC_CONVERGED;
        return st;
    }
    if (s->tc_maxit <= 1) return st;
    COPY(s->useed, tf->Y, 3 * n);
    tf->klu_fresh = 0;
    it = a->iters;
    st = tc_call(s, a, s->tc_maxit - 1, o);
    a->pyit += a->iters - it;
    a->iters = 0;
    return st;
}

/* the transform's Newton from the seeds: radau_tc.c on the loop's struct
   -- x_n's charge, the stage sources, the factors as `tc_frozen` left them
   (the LU made at the first real solve, the complex values refactored at
   the first complex one) -- with its end passes into the end set x_n's
   record is not in.  Armed, its first iteration alone (the probe), the
   check, then the rest from the iterate (`resume`: the factors kept); on a
   new pattern, `tc_newton_repat`.  0, LOOP_JUDGE_EARLY (abandoned at the
   check), or LOOP_BAIL_TRANSFORM (handed back, or not converged: the
   Python's dense fallback), LOOP_BAIL_END (no end passes: a non-finite
   stage), the check's stop */
static long tc_newton(loop_t *s, loop_attempt_t *a)
{
    radau_tf_t *tf = (radau_tf_t *) s->tc;
    long n = s->n, o = s->te_x == 0 ? 1 : 0, st, it;
    tf->qn = tc_xv(s, 0);
    tf->u = s->ust;
    tf->seed = s->useed;
    tf->h = a->h;
    tf->lu_a = s->lua;
    tf->lu_ipiv = s->lupiv;
    tf->lu_info = -1;
    tf->klu_fresh = 0;
    if (a->repat) {
        st = tc_newton_repat(s, a, o);
        if (st == LOOP_JUDGE_EARLY) return st;
    } else if (a->armed && s->tc_maxit > 1) {
        st = tc_call(s, a, 1, o);
        if (st == RADAU_TC_MAXITER) {
            a->probed = 1;
            if ((st = tc_check(s, a)) != 0) return st;
            COPY(s->useed, tf->Y, 3 * n);
            it = a->iters;
            st = tc_call(s, a, s->tc_maxit - 1, o);
            a->tuhit = 3 * (a->iters - it);
        }
        a->served = st == RADAU_TC_CONVERGED;
    } else {
        st = tc_call(s, a, s->tc_maxit, o);
        a->tuhit = 3 * (a->iters - 1);
        a->served = st == RADAU_TC_CONVERGED;
    }
    if (st != RADAU_TC_CONVERGED) {
        /* (not converged in maxiter: the stall check, then the Python's
           NoConvergenceError, its dense fallback -- here where it is bound,
           `tc_fallback`) */
        if (st == RADAU_TC_MAXITER && (it = tc_stall(s, a)) != 0) return it;
        a->fb = st == RADAU_TC_MAXITER && s->fb_ok;
        a->noconv = a->fb && !a->pyloop;
        return LOOP_BAIL_TRANSFORM;
    }
    if (!tf->end_done) return LOOP_BAIL_END;
    a->pyend = !a->served;
    a->set = o;
    a->Ys = tf->Y;
    a->q3 = s->te[o][0];
    a->i3 = s->te[o][1];
    a->C3 = s->te[o][2];
    a->G3 = s->te[o][3];
    return 0;
}

/* `_stage_end_passes`: the end's record where the memo lacks passes of it
   -- the Newton's end passes handed and put whole (`radau.fuse:handed`,
   the pass they stand for counted where any was missing), or, the memo
   holding some, the missing ones by a pass (`:unhanded`) */
static void tc_end(loop_t *s, loop_attempt_t *a)
{
    const long all = LOOP_TG_Q | LOOP_TG_I | LOOP_TG_C | LOOP_TG_G;
    const double *y3 = a->Ys + 2 * s->n;
    long need = all & ~tg_get(s, y3);
    if (a->pyend) {
        /* (the Python loop converged: no hand-off -- the missing passes by
           one call, put) */
        a->fuse = need ? 4 : 5;
        if (need) tg_put(s, y3, need);
        return;
    }
    if (need == all) {
        a->fuse = 2;
        tg_put(s, y3, all);
    } else if (need) {
        a->fuse = 3;
        tg_put(s, y3, need);
    } else {
        a->fuse = 1;
    }
}

/* `_branch_after_coupled` on the stages: each one's C as `_C_at_state`
   reads it -- the memo's (`memo.C:memo`), else `cir.C`, the core's pass
   bit for bit, put -- and branch.c on it, the screen's maximum carried.
   Nothing read where nothing is screened.  0, or LOOP_BAIL_SCREEN */
static long tc_screen(loop_t *s, loop_attempt_t *a)
{
    branch_t *br = (branch_t *) s->branch;
    long n = s->n, nn = n * n, j;
    double cm = s->cmax;
    a->cmax = s->cmax;
    if (!br) return 0;
    a->screened = 1;
    for (j = 0; j < 3; j++) {
        const double *y = a->Ys + j * n,
                     *Cj = j < 2 ? NULL : s->tc_sets ? a->C3 : tc_cdense(s, a->C3);
        if (tg_get(s, y) & LOOP_TG_C) {
            a->mcmemo++;
        } else {
            a->cpass++;
            tg_put(s, y, LOOP_TG_C);
        }
        if (j < 2) {
            /* (C alone: `cir.C`'s, the pattern's where the core has one) */
            tc_pass(s, y, PCX_PASS_C | (s->pass_bits & PCX_WANT_PATTERN), s->tcq,
                    s->tc_sets ? s->csp : s->tc_packed ? NULL : s->tcC + j * nn, NULL, NULL);
            Cj = s->tc_sets ? s->csp : s->tc_packed ? s->cs : s->tcC + j * nn;
        }
        br->C = Cj;
        br->cmax = cm;
        if (PCX_SCALL(s->branch_fn, pcx_branch, br) != BRANCH_QUIET) return LOOP_BAIL_SCREEN;
        cm = br->ref;
    }
    a->cmax = cm;
    return 0;
}

/* the estimate on the frozen real solve (`_radau_error_estimate` given the
   transform's `real`): x_n's record -- the memo's (`radau.est:memo`), else
   the core's 'CGi' -- F1, `C_n F1 + f0` (numpy's dgemv), reduced, dgetrs
   on the Newton's LU (`NumpyLU.solve`), +0.0 at the reference row, into
   the error test's `lte`.  0, or LOOP_BAIL_ESTIMATE where numpy would warn
   or the solve fails */
static long tc_estimate(loop_t *s, loop_attempt_t *a)
{
    lte_t *le = (lte_t *) s->lte;
    const long need = LOOP_TG_C | LOOP_TG_G | LOOP_TG_I;
    long n = s->n, r = s->iref, i, ri, st;
    double h = a->h, *F = s->eF, *rhs = le->lte;
    const double *x = s->xlast, *u0 = s->ust + 4 * n, *Y = a->Ys, *Cn, *in;
    int flags = s->under_ok ? (PCX_FP_FLAGS & ~FE_UNDERFLOW) : PCX_FP_FLAGS;
    a->estimated = 1;
    if ((tg_get(s, x) & need) == need) a->estmemo = 1;
    else a->xpass++;
    tc_xmake(s, need);
    Cn = s->est_pat ? NULL : tc_cdense(s, tc_xv(s, 2));
    in = tc_xv(s, 1);
    feclearexcept(FE_ALL_EXCEPT);
    for (i = 0; i < n; i++)
        F[i] = ((s->dd1 * (Y[i] - x[i]) + s->dd2 * (Y[n + i] - x[i]))
                + s->dd3 * (Y[2 * n + i] - x[i])) / h;
    if (s->est_pat)
        tc_cmul(s, tc_xv(s, 2), (int) s->tc_packed, F, rhs);
    else
        ((dgemv64_t) s->dgemv)(PCX_CBLAS_ROW_MAJOR, PCX_CBLAS_NO_TRANS, n, n, 1.0, Cn, n, F, 1,
                               0.0, rhs, 1);
    for (i = 0; i < n; i++) rhs[i] = rhs[i] + (-(in[i] + u0[i]));
    if (fetestexcept(flags)) return LOOP_BAIL_ESTIMATE;
    for (i = 0, ri = 0; i < n; i++) if (i != r) s->eb[ri++] = rhs[i];
    if ((st = tc_rsolve(s)) != 0) return st;
    pcx_put_ref(s->eb, rhs, n, r);
    return 0;
}

/* x_n's record into `xr_*`, where a fallback made x_n and wrote the record in
   the set `o` this one is to write (the set the last made fallback's is not
   in: another fallback was made at x_n and rejected since): the estimate reads
   the record after this Newton */
static void tc_fb_keep_x(loop_t *s, long o)
{
    long n = s->n;
    if (!s->fbx || s->fbx_set != o) return;
    COPY(s->xr_q, s->fbv[0], n);
    COPY(s->xr_i, s->fbv[1], n);
    COPY(s->xr_C, s->fbv[2], n * n);
    COPY(s->xr_G, s->fbv[3], n * n);
    s->xfields = LOOP_TG_Q | LOOP_TG_I | LOOP_TG_C | LOOP_TG_G;
    s->fbx = 0;
}

/* THE FALLBACK's Newton (`_rk_step_coupled` after the transform's
   NoConvergenceError): the memo rolled again (`tg_roll2`), x_n's charge as
   the coupled context reads it (the memo's, else a 'q' pass, not put), the
   seeds again (`_pred_stages`, counted again), the stage sources (the
   step's memo), radau.c on the transient's record and its stage KLU into
   the coupled set the last made fallback's is not in (`_tran_radau_c.solve`),
   the records of its assemblies' stages put.  0, or the status to stop with
   (LOOP_BAIL_RADAU: the Python's Newton and its ladder); past the Newton
   the result is held for the Python's repeat */
static long tc_fb_newton(loop_t *s, loop_attempt_t *a)
{
    radau_t *rs = (radau_t *) s->radau;
    const long all = LOOP_TG_Q | LOOP_TG_I | LOOP_TG_C | LOOP_TG_G;
    long n = s->n, i, j, st, o, b;
    tg_roll2(s, a);
    if (!(tg_get(s, s->xlast) & LOOP_TG_Q)) a->xpass++;
    tc_xmake(s, LOOP_TG_Q);
    a->fast2 = pcx_stage_seeds(s->pred_fn, (pred_t *) s->pred, s->hk, a->ts, s->xlast,
                               s->useed, n);
    if (a->fast2 < 0) return LOOP_BAIL_PRED;
    for (i = 0; i < 3; i++) if ((st = stage_u(s, a, a->ts[i], i)) != 0) return st;
    o = a->fbset = (s->gen0 == 0) ? 1 : 0;
    tc_fb_keep_x(s, o);
    COPY(s->hq, tc_xv(s, 0), n);
    rs->qn = s->hq;
    rs->u = s->ust;
    rs->seed = s->useed;
    rs->h = a->h;
    rs->Ya = s->oset[o][0];
    rs->qa = s->oset[o][1];
    rs->ia = s->oset[o][2];
    rs->Ca = s->oset[o][3];
    rs->Ga = s->oset[o][4];
    rs->klu.klu_num = s->klu_cur;
    if (CALL(s->radau_fn, pcx_radau, rs) != RADAU_CONVERGED) return LOOP_BAIL_RADAU;
    s->held = 1;
    if (rs->klu.klu_sym) s->klu_cur = rs->klu.klu_out;
    a->A = rs->assemblies;
    for (i = 0; i < a->A; i++)
        for (j = 0; j < 3; j++) tg_put(s, s->oset[o][0] + (i * 3 + j) * n, all);
    b = ((a->A - 1) * 3 + 2) * n;
    a->Ys = s->oset[o][0] + (a->A - 1) * 3 * n;
    a->q3 = s->oset[o][1] + b;
    a->i3 = s->oset[o][2] + b;
    a->C3 = s->oset[o][3] + b * n;
    a->G3 = s->oset[o][4] + b * n;
    return 0;
}

/* THE FALLBACK (`fb_ok`): its Newton (`tc_fb_newton`), then the dense
   path's `_finish_radau` -- the screen on the last assembly's C's (the
   memo's, the pattern's marks), the sources at the end and, adaptive,
   x_n's record as the estimate reads it (the memo's, else a 'CGi' pass),
   the sources at the start and the estimate on the fresh real factor
   (`stage_estimate`).  0, or the status to stop with */
static long tc_fallback(loop_t *s, loop_attempt_t *a)
{
    const long need = LOOP_TG_C | LOOP_TG_G | LOOP_TG_I;
    branch_t *br = (branch_t *) s->branch;
    long n = s->n, st, c0;
    if ((st = tc_fb_newton(s, a)) != 0) return st;
    a->cmax = s->cmax;
    c0 = br ? br->ncert : 0;
    if (!pcx_stage_screen(s->branch_fn, br, s->oset[a->fbset][3] + (a->A - 1) * 3 * n * n, n,
                          &a->cmax))
        return LOOP_BAIL_SCREEN;
    a->fbcert = br ? br->ncert - c0 : 0;
    if ((st = stage_u(s, a, a->tn, 3)) != 0) return st;
    if (!s->adaptive) return 0;
    if ((tg_get(s, s->xlast) & need) == need) a->estmemo = 1;
    else a->xpass++;
    tc_xmake(s, need);
    a->rq = tc_xv(s, 0);
    a->ri = tc_xv(s, 1);
    a->rC = tc_xv(s, 2);
    a->rG = tc_xv(s, 3);
    if ((st = stage_u(s, a, a->t0, 4)) != 0) return st;
    return stage_estimate(s, a, a->Ys);
}

/* the transform's attempt past its start (`tc_take`): the factors, the
   seeds, the sources at the stage times, the Newton and its end passes,
   the end's record, the screens, the sources at the end and, adaptive, at
   the start, and the estimate -- `_rk_step_transformed` and
   `_finish_radau`'s order; the Newton not converged, the fallback */
static long tc_body(loop_t *s, loop_attempt_t *a)
{
    long i, st;
    if ((st = tc_frozen(s, a)) != 0) return st;
    a->fast = pcx_stage_seeds(s->pred_fn, (pred_t *) s->pred, s->hk, a->ts, s->xlast, s->useed,
                              s->n);
    if (a->fast < 0) return LOOP_BAIL_PRED;
    for (i = 0; i < 3; i++) if ((st = stage_u(s, a, a->ts[i], i)) != 0) return st;
    if ((st = tc_newton(s, a)) != 0) return a->fb ? tc_fallback(s, a) : st;
    tc_end(s, a);
    if ((st = tc_screen(s, a)) != 0) return st;
    if ((st = stage_u(s, a, a->tn, 3)) != 0) return st;
    if (!s->adaptive) return 0;
    if ((st = stage_u(s, a, a->t0, 4)) != 0) return st;
    return tc_estimate(s, a);
}

/* 2. take, the transform's (`_rk_step_transformed`): the stage times from
   the step's end, the step's nodes in merge order, x_n's charge, the
   memo's roll and x_n's C and G frozen (`tc_start`), then `tc_body`.  0,
   or the status to stop with -- the memo's roll taken back: nothing of
   the attempt made (the Python's repeat refactors the same values, and
   the LU is the loop's own) */
static long tc_take(loop_t *s, loop_attempt_t *a)
{
    long i, st;
    double h = a->h;
    a->tn = a->t + h;
    a->t0 = a->tn - h;
    for (i = 0; i < 3; i++) a->ts[i] = a->t0 + s->ct[i] * h;
    a->formula = 0;
    a->nu = a->umiss = a->uhit = a->passes = a->estmemo = 0;
    a->iters = a->refact = a->xpass = a->cpass = a->fuse = a->mcmemo = a->fold = 0;
    a->tuhit = a->served = a->probed = a->checked = a->screened = a->estimated = 0;
    a->repat = a->pyit = a->pyend = 0;
    a->fb = a->noconv = a->pyloop = a->fast2 = a->fbcert = a->A = 0;
    a->stalled = a->stallab = 0;
    a->zfac = a->zpiv = a->zres = 0;
    a->fbset = a->set = -1;
    /* (armed as the stepping loop's `radau_arm` arms it: adaptive, a
       threshold, a full attempt left in the point's budget, above minstep) */
    a->armed = s->adaptive && s->tc_th > 0.0 && s->rejects + 1 < s->max_reject
               && s->point_retries + 1 < s->max_retries && h > s->minstep;
    s->held = 0;
    s->cur_h = h;
    if (!pcx_stage_order(a->ts, a->tn, s->hk, s->ht, a->nodes, a->ord)) return LOOP_BAIL_NODES;
    a->had_f0 = s->have_f0;
    a->f0_point0 = s->f0_point;
    if (s->rk_klu) {
        /* (the real factor's sequence from the numeric the attempt finds) */
        radau_tf_t *tf = (radau_tf_t *) s->tc;
        tf->rk.klu_num = tf->rk.klu_out;
        tf->rk.refactors = tf->rk.factors = tf->rk.pivot_fallbacks = 0;
        tf->rk.residual_fallbacks = tf->rk_dense = 0;
        /* (an attempt's factors are its own: `_radau_frozen`'s new
           `_FrozenTransform`, nothing kept) */
        tf->rk_held = 0;
    }
    /* (the complex factor's numeric the attempt finds, kept until it is
       made or not: radau_tc.h's THE COMPLEX FACTOR'S FRESH FACTORS) */
    ((radau_tf_t *) s->tc)->z_num = ((radau_tf_t *) s->tc)->Numeric;
    tc_start(s, a);
    st = tc_body(s, a);
    /* (abandoned at the early abort, its roll and puts stand: the Python's
       raise leaves them) */
    if (st != 0 && st != LOOP_JUDGE_EARLY) tc_undo(s, a);
    return st;
}

/* an attempt's counts, made or abandoned at the early abort: its passes,
   sources, seeds and stage counts and the transform's own */
static void tc_count(loop_t *s, const loop_attempt_t *a)
{
    s->st_fast += a->fast;
    s->st_umiss += a->umiss;
    s->st_uhit += a->uhit;
    s->st_estmemo += a->estmemo;
    s->tc_frozen++;
    s->tc_iters += a->iters;
    s->tc_uhit += a->tuhit;
    s->tc_refactors += a->refact;
    /* (a non-convergence is the C Newton's serve too, `_outcome`'s) */
    s->tc_served += a->served + a->noconv;
    s->tc_noconv += a->noconv;
    if (s->rk_klu) {
        radau_tf_t *tf = (radau_tf_t *) s->tc;
        s->tc_rkref += tf->rk.refactors;
        s->tc_rkfac += tf->rk.factors;
        s->tc_rkpiv += tf->rk.pivot_fallbacks;
        s->tc_rkres += tf->rk.residual_fallbacks;
        s->tc_rkdense += tf->rk_dense;
    }
    if (a->fb) {
        /* (the fallback's: its seeds, its Newton's assemblies and source
           memo hits after its first, its screen's certificates) */
        s->tc_fb++;
        s->st_fast += a->fast2;
        s->st_assemblies += a->A;
        s->tc_uhit += 3 * (a->A - 1);
        s->tc_fbcert += a->fbcert;
    }
    s->tc_probes += a->probed;
    s->tc_checks += a->checked;
    s->tc_stallchecks += a->stalled;
    s->tc_xpasses += a->xpass;
    s->tc_cpasses += a->cpass;
    s->tc_ends += a->fuse != 0;
    s->tc_handed += a->fuse == 1 || a->fuse == 2;
    s->tc_endpass += a->fuse == 2 || a->fuse == 4;
    s->tc_unhanded += a->fuse == 3;
    s->tc_zfactors += a->zfac;
    s->tc_zpivot += a->zpiv;
    s->tc_zresid += a->zres;
    s->tc_analyses += a->repat;
    s->tc_factors += a->repat;
    s->tc_klu += a->repat;
    s->tc_pyiters += a->pyit;
    /* (the Python loop's iterations after its first read the stage sources
       from the step's memo) */
    if (a->pyit > 1) s->tc_uhit += 3 * (a->pyit - 1);
    s->tc_pyends += a->pyend;
    s->tc_screened += a->screened;
    s->tc_mcmemo += a->mcmemo;
    s->tc_ests += a->estimated;
    s->tc_folds += a->fold;
    s->tc_foldoff += a->fold && a->repat;
}

/* a made attempt's new pattern kept: the analysis and factor it replaced
   freed, as `ComplexKLUSolver.solve_prepared` frees them at its new key
   (an attempt not made frees its own instead, `tc_undo`); and the real
   factor's sequence on KLU kept */
static void tc_kept(loop_t *s, const loop_attempt_t *a)
{
    radau_tf_t *tf = (radau_tf_t *) s->tc;
    void *sym = a->old_sym, *num = a->old_num;
    /* (the real factor on KLU: its sequence stands, the numeric it started
       from freed where another replaced it, as `StructuralKLU.solve`; the
       sequence's the entry from here) */
    if (s->rk_klu) {
        pcx_klu_finish(&tf->rk, 0);
        tf->rk.klu_num = tf->rk.klu_out;
    }
    if (!a->repat) {
        /* (the complex factor's fresh factors kept: the numeric the attempt
           found freed where one replaced it, as `_factor_afresh` frees it) */
        if (tf->Numeric != tf->z_num) {
            num = tf->z_num;
            ((klu_free_numeric_t) s->klu_free_znum)(&num, tf->Common);
        }
        tf->z_num = tf->Numeric;
        return;
    }
    if (num) {
        ((klu_free_numeric_t) s->klu_free_znum)(&num, tf->Common);
        s->tc_numfreed++;
    }
    if (sym) {
        ((klu_free_numeric_t) s->klu_free_sym)(&sym, tf->Common);
        s->tc_symfreed++;
    }
}

/* THE EARLY ABORT's rejection (`_SteppingLoop.take`'s `_RadauAbort`, the
   family's `reject_early`): the retry law at the check's worst unknown
   (`_retry_after`, its record), the point's counts and the next step as
   `take` keeps them; the attempt's counts made, its memo roll and puts
   standing; nothing of its outcome recorded as made */
static void tc_abort(loop_t *s, const loop_attempt_t *a)
{
    double hn = stage_retry(s, a, a->worst, s->pst);
    tc_kept(s, a);
    tc_count(s, a);
    if (a->stallab) s->tc_stallaborts++;
    else s->tc_aborts++;
    s->rejected++;
    s->early_aborts++;
    s->point_retries++;
    s->rejects++;
    s->imposed = 0;
    s->landing = a->landing;
    s->is_first = a->is_first;
    s->order_drop = 0;
    s->t_break = a->t_break;
    s->h = pcx_py_max(hn, s->minstep);
}

/* a fallback made: its coupled set the last made one's (`gen0`), its
   stages the last fallback's this call (`fbY`), the stage KLU's counts */
static void tc_fb_made(loop_t *s, const loop_attempt_t *a)
{
    radau_t *rs = (radau_t *) s->radau;
    s->gen0 = a->fbset;
    s->A0 = a->A;
    COPY(s->fbY, a->Ys, 3 * s->n);
    s->have_fbY = 1;
    if (rs->klu.klu_sym) {
        s->st_klu_refactors += rs->klu.refactors;
        s->st_klu_factors += rs->klu.factors;
        s->st_klu_pivot += rs->klu.pivot_fallbacks;
        s->st_klu_resid += rs->klu.residual_fallbacks;
        s->st_klu_on++;
    }
}

/* the transform's part of an attempt made: its stages kept (`tcY`), the
   step `_radau_Pc` then holds, its pattern, a fallback's, its counts */
static void tc_made(loop_t *s, const loop_attempt_t *a)
{
    COPY(s->tcY, a->Ys, 3 * s->n);
    s->ph_made = a->h;
    s->have_ph = 1;
    if (a->fb) tc_fb_made(s, a);
    tc_kept(s, a);
    tc_count(s, a);
}


/* an attempt judged (accepted, or retried at its point): the family's part
   (`co_made`, `tc_made`); the screen's maximum; the running maximum the
   judgement made and the estimate; the counts; the made attempt's `iq =
   -(i + u(t_end))`; the last attempt made's record */
static void stage_made(loop_t *s, const loop_attempt_t *a)
{
    lte_t *le = (lte_t *) s->lte;
    long n = s->n, i;
    const double *ue = s->ust + 3 * n;
    if (s->tmode) tc_made(s, a);
    else co_made(s, a);
    s->made++;
    if (s->branch) {
        s->cmax = a->cmax;
        s->screens += 3;
    }
    if (s->adaptive) {
        COPY(s->lest, le->lte, n);
        if (s->keeps_run) {
            COPY(s->run, le->out, n);
            s->have_run = 1;
        }
    }
    if (!s->tmode) {
        s->st_fast += a->fast;
        s->st_umiss += a->umiss;
        s->st_uhit += a->uhit;
        s->st_passes += a->passes;
        s->st_estmemo += a->estmemo;
    }
    for (i = 0; i < n; i++) s->liq[i] = -(a->i3[i] + ue[i]);
    s->held = 0;
    s->att_set = a->set;
    for (i = 0; i < 3; i++) s->att_ts[i] = a->ts[i];
    s->att_tend = a->tn;
    s->att_h = a->h;
    s->att_t = a->tn;
    s->attempts++;
}

/* `_StageSteps._retry_after`: the retry's order (`_retry_order`: 'assumed'
   p; from a point's second rejection -- the previous try left this point
   and was larger -- the order the two measured, `ln(e1/e2) / ln(h1/h2)`
   clamped to [RETRY_ORDER_MIN, p], kept as `_q_carried`; 'carried' takes
   it at a first rejection too), the record made, the next step
   `h max(MIN_SHRINK_RATIO, (SAFETY^p / worst)^(1/q))` -- Python's float
   arithmetic, `pow` C's (CPython's `**`) */
static double stage_retry(loop_t *s, const loop_attempt_t *a, double worst, double p)
{
    double q = p, h = a->h;
    long pt = s->npoint - 1;
    if (s->retry_order != LOOP_RETRY_ASSUMED) {
        if (s->have_sretry && s->sretry_point == pt && s->sretry_h > h * (1.0 + 1e-9)
            && s->sretry_worst > worst && worst > 0.0) {
            q = pcx_py_min(pcx_py_max(log(s->sretry_worst / worst) / log(s->sretry_h / h),
                                      s->rq_min), p);
            s->have_sq = 1;
            s->sq = q;
        } else if (s->retry_order == LOOP_RETRY_CARRIED && s->have_sq) {
            q = pcx_py_min(s->sq, p);
        }
    }
    s->have_sretry = 1;
    s->sretry_point = pt;
    s->sretry_h = h;
    s->sretry_worst = worst;
    return h * pcx_py_max(s->min_shrink, pow(pow(s->safety, p) / worst, 1.0 / q));
}

/* 3. judge, the stage family's (`_SteppingLoop.judge`, `_StageSteps.
   judge`): a fixed grid's next step; adaptive, lte.c's STAGE judgement of
   the estimate against the point, accepted at `err <= 1` (the step grown
   by `SAFETY err^(-1/p)` clamped to [K, 1/K], the retry record dropped),
   else `stage_retry` and the loop's budget.  LOOP_JUDGE_ACCEPT,
   LOOP_JUDGE_RETRY, or the status to stop with (the budget spent: the
   force-accept is the Python's, the family's retry record put back) */
static long stage_judge(loop_t *s, loop_attempt_t *a)
{
    lte_t *le = (lte_t *) s->lte;
    double h = a->h, p = s->pst, hn, kh = s->sretry_h, kw = s->sretry_worst, kq = s->sq;
    long khave = s->have_sretry, kpt = s->sretry_point, khq = s->have_sq;
    a->err = 0.0;
    a->forced = 0;
    if (!s->adaptive) {
        a->h_next = s->timestep;
        stage_made(s, a);
        return LOOP_JUDGE_ACCEPT;
    }
    le->xc = a->Ys + 2 * s->n;
    le->xl = s->xlast;
    le->h1 = h;
    le->run = s->run;
    le->have_run = s->have_run;
    if (CALL(s->lte_fn, pcx_lte, le) != LTE_DONE) return LOOP_BAIL_LTE;
    a->err = le->err;
    if (le->err <= 1.0) {
        double e = le->err > 1e-16 ? le->err : 1e-16;
        s->have_sretry = 0;
        a->h_next = h * pcx_py_min(1.0 / s->kclamp,
                                   pcx_py_max(s->kclamp, s->safety * pow(e, -1.0 / p)));
        stage_made(s, a);
        s->rejects = s->point_retries = 0;
        return LOOP_JUDGE_ACCEPT;
    }
    hn = stage_retry(s, a, le->worst, p);
    if (retry_fits(s, a, hn)) {
        stage_made(s, a);
        retry_note(s, a, hn);
        return LOOP_JUDGE_RETRY;
    }
    if (s->force_c) {
        /* THE FORCE-ACCEPT (loop.h): the retry record as the law left it; a
           shrink forced, the step after it the judge's own
           (`_StepFamily.h_after_force`) */
        if (!(hn > h)) force_note(s, a);
        a->h_next = hn;
        stage_made(s, a);
        s->rejects = s->point_retries = 0;
        return LOOP_JUDGE_ACCEPT;
    }
    s->have_sretry = khave;
    s->sretry_point = kpt;
    s->sretry_h = kh;
    s->sretry_worst = kw;
    s->have_sq = khq;
    s->sq = kq;
    return LOOP_BAIL_FORCE;
}

/* 5. accept, the stage family's (`_roll_history` of a stage step): the
   rings -- the point's charge, its `iq` (`stage_made`'s) -- the stages and
   the point noted (`_pred_note`'s merge), the stages on `save`'s device
   rows, then the point's bookkeeping */
static void stage_accept(loop_t *s, const loop_attempt_t *a)
{
    long n = s->n, k;
    const double *Y = a->Ys, *xv[4];
    const double *q3 = a->q3;
    for (k = s->hist_len - 1; k > 0; k--) {
        COPY(s->qring + k * n, s->qring + (k - 1) * n, n);
        COPY(s->iqring + k * n, s->iqring + (k - 1) * n, n);
    }
    COPY(s->qring, q3, n);
    COPY(s->iqring, s->liq, n);
    for (k = 0; k < 3; k++) xv[k] = Y + k * n;
    xv[3] = Y + 2 * n;
    pcx_stage_note(&s->hk, s->ht, s->hx, n, a->nodes, xv, a->ord);
    /* (the first and second stages on `save`'s device rows, the step:
       `_tran_loop_c._stage_steps`) */
    for (k = 0; k < s->nsrows; k++) {
        s->SY[2 * s->k * s->nsrows + k] = Y[s->srows[k]];
        s->SY[(2 * s->k + 1) * s->nsrows + k] = Y[n + s->srows[k]];
    }
    s->SH[s->k] = a->h;
    accept_point(s, a, Y + 2 * n, 1);
    if (s->tmode) {
        /* (x_{n+1}'s record: the end set's, or a fallback's coupled set's) */
        s->te_x = a->fb ? -1 : a->set;
        s->fbx = a->fb;
        s->fbx_set = a->fbset;
        s->fbv[0] = a->q3;
        s->fbv[1] = a->i3;
        s->fbv[2] = a->C3;
        s->fbv[3] = a->G3;
    }
}

/* the stage family's loop (`_SteppingLoop.execute` over `_StageSteps`):
   where, take, judge, accept -- the multistep family's `where` and point
   bookkeeping; its early abort and Newton rejection are not this family's */
/* THE HELD VALUES' CHECKPOINTS of an attempt (loop.h): opened before its
   take on the numerics as they stand -- the run numeric's (the transform's
   real factor) and the stage system's -- and committed where it is made */
static void held_open_attempt(loop_t *s)
{
    void *run = s->rk_klu ? ((radau_tf_t *) s->tc)->rk.klu_num : NULL;
    s->held_own = pcx_held_open(s->held_st, run);
    s->held2_own = pcx_held_open(s->held2_st, s->klu_cur);
}

static void held_commit_attempt(loop_t *s)
{
    pcx_held_commit(s->held_st, s->held_own);
    pcx_held_commit(s->held2_st, s->held2_own);
    s->held_own = s->held2_own = 0;
}

static long stage_loop(loop_t *s)
{
    loop_attempt_t a;
    long st;
    for (;;) {
        if (!(s->t < s->tend)) return LOOP_DONE;
        if (s->k >= s->cap) return LOOP_FULL;
        if ((st = where(s, &a)) != 0) return st;
        held_open_attempt(s);
        if ((st = s->tmode ? tc_take(s, &a) : stage_take(s, &a)) != 0) {
            if (st != LOOP_JUDGE_EARLY) return st;
            tc_abort(s, &a);
            held_commit_attempt(s);
            continue;
        }
        st = stage_judge(s, &a);
        if (st == LOOP_JUDGE_RETRY) {
            held_commit_attempt(s);
            continue;
        }
        if (st != LOOP_JUDGE_ACCEPT) {
            /* (the transform's attempt not made: its memo roll taken back;
               the held values left to the glue -- loop.h) */
            if (s->tmode) tc_undo(s, &a);
            return st;
        }
        stage_accept(s, &a);
        /* (a force-accept's order drop, after the accept that clears it) */
        if (a.forced) s->order_drop = 1;
        held_commit_attempt(s);
    }
}

/* `_SteppingLoop.execute` for a multistep family whose every piece it was
   checked to stand in for, fixed or adaptive: attempt after attempt,
   where / take / judge / accept, the steps taken into X, T and the state.
   It stops BEFORE an attempt it cannot make as the Python would, that
   attempt's state untouched.  On any status the state is the last MADE
   attempt's: `cur` names the C and Geq buffer it wrote (the other may hold
   a discarded attempt's), the `att_*` fields its step, and the rings, the
   predictor's nodes, `xlast`, X and T accepted steps only.  The counts are
   this call's (zeroed here). */
static long lmm_loop(loop_t *s);

/* rows i and j (n each) of `a` exchanged */
static void swap_rows(double *a, long n, long i, long j)
{
    double *p = a + i * n, *q = a + j * n;
    long k;
    for (k = 0; k < n; k++) {
        const double t = p[k];
        p[k] = q[k];
        q[k] = t;
    }
}

/* rows [lo, hi) of `a` in reverse order */
static void reverse_rows(double *a, long n, long lo, long hi)
{
    for (hi--; lo < hi; lo++, hi--) swap_rows(a, n, lo, hi);
}

/* a rotated ring (`L` rows of n, logical row r at physical (o + r) % L) put
   back in order: rotated left by o, by three reversals */
static void unrotate(double *a, long n, long L, long o)
{
    if (o == 0) return;
    reverse_rows(a, n, 0, o);
    reverse_rows(a, n, o, L);
    reverse_rows(a, n, 0, L);
}

/* the Newton at the loop's entry: no key held (THE AFFINE STEP), and no tag
   on the run's numeric or its kept factors where the entry holds none
   (THE KEPT KEYS, `kept_hold`) */
static void ke_entry(newton_t *nt, long hold)
{
    nt->jkey_have = 0;
    if (!hold && nt->tag_clear && nt->klu_num) ((pcx_tag_clear_t) nt->tag_clear)(nt->klu_num);
}

/* THE ATTEMPT POINTED at the loop's exit (loop.h): xatt, qatt, iqatt made
   to hold what their pointers point at and the pointers put back at them --
   before the rings and nodes are put back in order, which moves what they
   point at -- and xlast put back at its own buffer (which no glue reads
   after an exit: each writes it at the entry) */
static void att_settle(loop_t *s)
{
    long n = s->n;
    if (s->xatt_p != s->xatt) COPY(s->xatt, s->xatt_p, n);
    if (s->qatt_p != s->qatt) COPY(s->qatt, s->qatt_p, n);
    if (s->iqatt_p != s->iqatt) COPY(s->iqatt, s->iqatt_p, n);
    s->xatt_p = s->xatt;
    s->qatt_p = s->qatt;
    s->iqatt_p = s->iqatt;
    s->xlast = s->xlast_own;
}

/* the rings and the predictor's nodes put back in order at the loop's exit
   (the glue reads them so, and writes them so at the entry; the predictor's
   `ho` is set again at each attempt, `take`) */
static void loop_unrotate(loop_t *s)
{
    att_settle(s);
    unrotate(s->qring, s->n, s->hist_len, s->ring_o);
    unrotate(s->iqring, s->n, s->hist_len, s->ring_o);
    unrotate(s->hx, s->n, PRED_HIST_MAX, s->hx_o);
    s->ring_o = s->hx_o = 0;
}

long pcx_loop(loop_t *s)
{
    long st;
    s->k = 0;
    s->attempts = s->rejected = s->iters = s->euler_steps = s->breaks = s->screens = 0;
    s->pred_fast = s->ltes = s->lte_seeds = s->lte_euler = s->early_aborts = s->early_checks = 0;
    s->newton_rejects = s->chord_fallbacks = s->fb_refactors = s->nums_made = 0;
    s->full_reused = s->fb_reused = s->lte_reused = 0;
    s->maps = 0;
    s->lte_affine = s->jkey_held = s->kept_held = s->c_spared = 0;
    s->lte_bounded = 0;
    s->nforced = 0;
    s->xatt_p = s->xatt;
    s->qatt_p = s->qatt;
    s->iqatt_p = s->iqatt;
    s->xlast_own = s->xlast;
    s->c_have[0] = s->c_have[1] = 0;
    /* (THE AFFINE STEP's key: none at the entry -- what the Python did
       since the loop last ran may have moved kAx or the numeric; THE KEPT
       KEYS' tags none where the entry holds none -- the circuit's values
       may have moved) */
    if (s->newton) ke_entry((newton_t *) s->newton, s->kept_hold);
    if (s->walk) {
        st = walk(s);
        loop_unrotate(s);
        ck_back(s);
        return s->status = st;
    }
    s->st_fast = s->st_umiss = s->st_uhit = s->st_passes = s->st_estmemo = s->st_assemblies = 0;
    s->st_klu_refactors = s->st_klu_factors = s->st_klu_pivot = s->st_klu_resid = 0;
    s->st_klu_on = 0;
    s->tc_frozen = s->tc_iters = s->tc_uhit = s->tc_refactors = s->tc_served = 0;
    s->tc_probes = s->tc_checks = s->tc_aborts = s->tc_xpasses = s->tc_cpasses = 0;
    s->tc_ends = s->tc_handed = s->tc_endpass = s->tc_unhanded = s->tc_screened = 0;
    s->tc_mcmemo = s->tc_ests = s->tc_folds = 0;
    s->tc_analyses = s->tc_factors = s->tc_foldoff = s->tc_klu = s->tc_pyiters = 0;
    s->tc_symfreed = s->tc_numfreed = 0;
    s->tc_zfactors = s->tc_zpivot = s->tc_zresid = 0;
    s->tc_noconv = s->tc_fb = s->tc_fbcert = s->have_fbY = 0;
    s->tc_rkref = s->tc_rkfac = s->tc_rkpiv = s->tc_rkres = s->tc_rkdense = 0;
    s->tc_pyends = s->tc_stallchecks = s->tc_stallaborts = 0;
    if (s->family == LOOP_FAMILY_STAGE) return s->status = stage_loop(s);
    /* (THE AFFINE STEP and THE KEPT KEYS, newton.h: the Newton's `affine`
       and `kept_keys` for the loop's calls alone -- set for them, cleared
       for the Python's) */
    if (s->newton) {
        ((newton_t *) s->newton)->affine = s->affine;
        ((newton_t *) s->newton)->kept_keys = s->kept_keys;
    }
    st = lmm_loop(s);
    loop_unrotate(s);
    if (s->newton) ((newton_t *) s->newton)->affine = ((newton_t *) s->newton)->kept_keys = 0;
    ck_back(s);
    return s->status = st;
}

/* the multistep family's attempts (`pcx_loop`): its status */
static long lmm_loop(loop_t *s)
{
    loop_attempt_t a;
    long st;
    for (;;) {
        /* `while self.t < self.tend` */
        if (!(s->t < s->tend)) return LOOP_DONE;
        if (s->k >= s->cap) return LOOP_FULL;
        if ((st = where(s, &a)) != 0) return st;
        st = take(s, &a);
        if (st == LOOP_JUDGE_EARLY) {
            early_reject(s, &a);
            continue;
        }
        if (st == LOOP_JUDGE_NEWTON) {
            newton_reject(s, &a);
            continue;
        }
        if (st != 0) return st;
        st = judge(s, &a);
        if (st == LOOP_JUDGE_RETRY) continue;
        if (st != LOOP_JUDGE_ACCEPT) return st;
        /* 4. events: none -- a circuit with a declared state event declines
           at the loop's entry, so no step is cut here */
        accept(s, &a);
        /* (a force-accept's order drop, after the accept that clears it) */
        if (a.forced) s->order_drop = 1;
    }
}
