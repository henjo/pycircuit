"""A RADAU TRANSFORM WHOSE RESIDUAL GOES NON-FINITE (plan 261 L65).

The transform's Newton is simplified: its factors are frozen for the step,
so once a residual is not finite every later update and residual is NaN
and the loop cannot converge.  It ran on to `maxiter` all the same,
evaluating the devices at NaN through the per-element walk -- on rich3
(CircuitSim90) under Radau 97 iterations and 0.29 s of a 0.40 s attempt,
on todd3 at reltol / 10 84 iterations -- before the coupled Newton, which
starts from its own seed, solved the step.  And numpy printed its "invalid
value encountered in add" from the transform's right-hand side on the way.

What these hold: the loop ends at the first non-finite residual, the
devices are never evaluated at a NaN iterate, the step goes on to the
coupled Newton as before, and the right-hand side prints no numpy warning.
"""
import warnings

import numpy as np

from pycircuit.circuit import _paths, _tran_radau, circuit
from pycircuit.circuit.integrator import RadauIIA3Integrator
from pycircuit.circuit.tests.test_radau_stall_check import _mesh
from pycircuit.circuit.transient import Transient


def test_a_non_finite_residual_ends_the_transform_loop_at_once(monkeypatch):
    """One residual of the transform's loop made NaN, once, mid-run: the
    loop returns at once (counted), the coupled Newton solves that step,
    and no residual is ever made from devices evaluated at a NaN iterate --
    where the loop ran its remaining iterations on NaN stages."""
    R = _tran_radau._RadauStages
    loop0, sys0 = R._transform_loop, R._coupled_stage_system
    state = {'in_loop': False, 'calls': 0, 'poisoned': False, 'nan_inputs': 0}

    def loop(self, *a, **k):
        state['in_loop'] = True
        try:
            return loop0(self, *a, **k)
        finally:
            state['in_loop'] = False

    def system(self, ctx, qi_all, Ki_all, *a, **k):
        if not all(np.isfinite(np.asarray(q, float)).all() for q in qi_all):
            state['nan_inputs'] += 1
        Rr, J = sys0(self, ctx, qi_all, Ki_all, *a, **k)
        if state['in_loop']:
            state['calls'] += 1
            if state['calls'] == 25 and not state['poisoned']:
                state['poisoned'] = True
                return np.asarray(Rr, float) * np.nan, J
        return Rr, J

    monkeypatch.setattr(R, '_transform_loop', loop)
    monkeypatch.setattr(R, '_coupled_stage_system', system)
    circuit.default_toolkit = circuit.numeric
    tr = Transient(_mesh(3, 3), toolkit=circuit.numeric, integrator=RadauIIA3Integrator(),
                   corner_cut=0.0, radau_transform=True)
    before = _paths.snapshot()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        res = tr.solve(tend=2e-7, timestep=1e-9)
    counts = _paths.since(before)
    assert state['poisoned']
    assert counts.get('radau.transform:nonfinite') == 1, counts
    assert counts.get('radau.transform:fallback', 0) >= 1, counts
    assert state['nan_inputs'] == 0, state
    assert np.isfinite(np.asarray(res.x, float)).all()
    assert not [x for x in w if issubclass(x.category, RuntimeWarning)], [str(x.message) for x in w]


def test_the_transform_s_right_hand_side_prints_no_numpy_warning():
    """An infinite residual (inf - inf) and one too large for its quotients
    by the step (overflow): the right-hand sides come back non-finite, for
    the loop to stop on, and numpy prints nothing."""
    p = (1e300, -1e300, 2.0, 3.0, 1e308, 5.0)
    F0, F1, F2 = np.array([np.inf, 1.0]), np.array([np.inf, 1e10]), np.array([0.0, 1.0])
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        rhs0, rhs1 = _tran_radau._transform_rhs(F0, F1, F2, p)
    assert not np.isfinite(rhs0).all() and not np.isfinite(rhs1).all()
