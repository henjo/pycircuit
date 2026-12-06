"""THE ARM SUMS and THE ARM GUARDS: the derivative of a select printed as a
select of per-arm sums (`hdl._ChainPrinter.doprint`), and the fused C
kernel making only the arm it takes (`_hdl_cbackend.fuse_csrc`'s guards).

The claims, in order:

* **the guard rule** -- a statement read by one arm alone is made under
  that arm's condition, nested arms carry their conditions outer first, a
  name read anywhere else is made wherever it is read, and a guard is cut
  where its condition cannot be read (made later, or outside the
  statement's passes);
* **the arm sums are the product form's bytes** wherever every term is
  finite: the same printed expression, each select its arm, the terms a
  zero arm makes zero left out -- and finite where an untaken arm's
  derivative is not, which the product form makes NaN;
* **both backends** give a select on lets whose untaken arm has a NaN
  derivative a finite Jacobian, the C kernel guards statements, and the
  two agree bit for bit on both arms.
"""
import numpy as np
import pytest
import sympy

from pycircuit.circuit import _hdl_cbackend as cb
from pycircuit.circuit import hdl
from pycircuit.circuit.circuit import Node, defaultepar
from pycircuit.circuit.hdl import Behavioural, Branch, Contribution, var

try:
    _CC = cb.find_compiler()[0]
except Exception:  # noqa: BLE001 -- no compiler, no C test   # pragma: no cover
    _CC = None
needs_cc = pytest.mark.skipif(_CC is None, reason='no C compiler')

C1 = '(L_a >= 0.0)'
C2 = '(L_a <= -1.0)'


def _guards(text, outs=('L_d',), bits=None):
    order = list(text)
    bits = bits or {n: 1 for n in order}
    return cb._arm_guards(order, dict(text), bits, {'i': list(outs)}, {})


def test_a_statement_read_by_one_arm_alone_is_made_under_its_condition():
    g = _guards({'a': 'x[0] - x[1]', 'b': 'L_a*2.0', 'c': 'L_a*3.0',
                 'd': f'_sel({C1}, L_b, -L_c)'})
    assert g == {'a': (), 'b': ((C1, True),), 'c': ((C1, False),), 'd': ()}
    ## (a statement read only by a guarded one is made under its guard)
    g = _guards({'a': 'x[0] - x[1]', 'e': 'L_a + 1.0', 'b': 'L_e*2.0', 'c': 'L_a*3.0',
                 'd': f'_sel({C1}, L_b, -L_c)'})
    assert g['e'] == ((C1, True),)


def test_nested_arms_carry_their_conditions_outer_first():
    g = _guards({'a': 'x[0]', 'b': 'L_a*2.0', 'c': 'L_a*3.0', 'e': 'L_a*4.0',
                 'd': f'_sel({C1}, L_b, _sel({C2}, L_c, L_e))'})
    assert g['b'] == ((C1, True),)
    assert g['c'] == ((C1, False), (C2, True))
    assert g['e'] == ((C1, False), (C2, False))
    assert cb._sel_lazy(f'_sel({C1}, L_b, _sel({C2}, L_c, L_e))') == (
        f'(({C1}) != 0.0 ? (L_b) : ((({C2}) != 0.0 ? (L_c) : (L_e))))')
    assert cb._guard_text(g['c']) == f'({C1}) == 0.0 && ({C2}) != 0.0'


def test_a_name_read_elsewhere_is_made_wherever_it_is_read():
    ## both arms; an output; a select inside a product (both arms made)
    g = _guards({'a': 'x[0]', 'b': 'L_a*2.0', 'c': 'L_a*3.0',
                 'd': f'_sel({C1}, L_b, L_c + L_b)'})
    assert g['b'] == () and g['c'] == ((C1, False),)
    g = _guards({'a': 'x[0]', 'b': 'L_a*2.0', 'd': f'_sel({C1}, L_b, 1.0)'},
                outs=('L_d', 'L_b'))
    assert g['b'] == ()
    g = _guards({'a': 'x[0]', 'b': 'L_a*2.0', 'd': f'2.0*_sel({C1}, L_b, 1.0)'})
    assert g['b'] == ()
    assert cb._sel_split(f'_sel({C1}, L_b, 1.0) + _sel({C1}, 1.0, L_b)') is None


def test_a_guard_is_cut_where_its_condition_cannot_be_read():
    ## the condition's name made after the statement
    g = _guards({'b': 'x[0]*2.0', 'a': 'x[0] - x[1]', 'd': f'_sel({C1}, L_b, -L_a)'})
    assert g['b'] == ()
    ## the condition's name made in fewer passes than the statement
    text = {'a': 'x[0]', 'b': 'x[0]*2.0', 'd': f'_sel({C1}, L_b, 1.0)'}
    assert cb._arm_guards(list(text), text, {'a': 1, 'b': 3, 'd': 1},
                          {'i': ['L_d']}, {})['b'] == ()
    assert cb._arm_guards(list(text), text, {'a': 3, 'b': 3, 'd': 1},
                          {'i': ['L_d']}, {})['b'] == ((C1, True),)


## ----------------------------------------------------------------------
## the arm sums against the product form, printed and evaluated

def _numpy_value(text, values):
    ns = hdl._chain_namespace(dict(hdl._KERNEL_NUMPY, _wrapfloor=np.floor))
    ns.update(values)
    with np.errstate(all='ignore'):
        return np.asarray(eval(text, ns), float)


def _product_form():
    u, a, b, c = sympy.symbols('u a b c', real=True)
    df, dg, dh, dk = sympy.symbols('df dg dh dk', real=True)
    cond = u >= 0
    expr = (sympy.Piecewise((1, cond), (0, True)) * df
            + sympy.Piecewise((0, cond), (-1, True)) * dg
            + sympy.Piecewise((2 * a * b, cond), (c ** 3, True)) * dh + dk)
    return expr, (u, a, b, c, df, dg, dh, dk)


def test_the_arm_sums_are_the_product_forms_bytes_where_every_term_is_finite():
    expr, syms = _product_form()
    pr = hdl._ChainPrinter()
    arm, prod = pr.doprint(expr), pr._p.doprint(expr)
    assert arm.startswith('numpy.where(') and arm != prod
    rng = np.random.default_rng(20261205)
    vals = {s.name: rng.uniform(-3.0, 3.0, 4001) for s in syms}
    vals['u'][::7] = 0.0
    got, want = _numpy_value(arm, vals), _numpy_value(prod, vals)
    assert got.tobytes() == want.tobytes()
    ## an untaken arm's derivative not finite: the product form NaN there
    vals['dg'] = np.where(vals['u'] >= 0, np.nan, vals['dg'])
    got, want = _numpy_value(arm, vals), _numpy_value(prod, vals)
    taken = vals['u'] >= 0
    assert np.isnan(want[taken]).all() and np.isfinite(got[taken]).all()
    assert got[~taken].tobytes() == want[~taken].tobytes()


## ----------------------------------------------------------------------
## end to end: a select on lets, its untaken arm's derivative NaN

class _TwoArms(Behavioural):
    """`u**2` where `u >= 0`, else `sqrt(-u)`: on lets, so the current's
    derivative goes through the select's partials; the reverse arm and its
    derivative are not finite where `u > 0`, the arm not taken there."""

    @staticmethod
    def analog(plus, minus):
        b = Branch(plus, minus)
        u = var(b.V, 'u')
        f = var(u ** 3, 'f')
        g = var(sympy.sqrt(-u), 'g')
        return Contribution(b.I, var(sympy.Piecewise((f, u >= 0), (g, True)), 's'))


def _mk():
    el = _TwoArms(Node('a'), Node('b'))
    el.update_iparv()
    return el


def _numpy_pass(el, m, v):
    args = [float(a) for a in hdl._args_of(el, defaultepar)]
    with np.errstate(all='ignore'):
        return np.asarray(_TwoArms._hdl_info['funcs'][m](np.asarray([v, 0.0], float), *args),
                          float)


BIAS = (-4.0, -1.0, -0.25, -1e-300, 0.0, 1e-300, 0.25, 1.0, 4.0)


def test_an_untaken_arms_nan_derivative_stays_out_of_the_jacobian():
    el = _mk()
    for v in (0.25, 1.0, 4.0):
        G = _numpy_pass(el, 'G', v)
        assert G[0, 0] == 3.0 * v * v, (v, G)
    G = _numpy_pass(el, 'G', -4.0)
    assert G[0, 0] == -1.0 / (2.0 * 2.0), G


@needs_cc
def test_the_c_kernel_makes_the_taken_arm_alone_and_is_the_numpy_ones():
    el = _mk()
    src = cb.fuse_source(_TwoArms._hdl_info)
    assert src.stats['guarded'] > 0 and src.stats['lazy'] > 0, src.stats
    assert ' ? ' in src._csrc
    hdl.set_backend('c', _TwoArms)
    try:
        assert _TwoArms._hdl_backend_status == 'c', _TwoArms._hdl_backend_status
        for v in BIAS:
            with np.errstate(all='ignore'):
                G = np.asarray(el.G([v, 0.0]), float)
                i = np.asarray(el.i([v, 0.0]), float)
            assert G.tobytes() == _numpy_pass(el, 'G', v).tobytes(), v
            assert i.tobytes() == _numpy_pass(el, 'i', v).tobytes(), v
            assert np.isfinite(G).all(), (v, G)
    finally:
        hdl.set_backend(None, _TwoArms)
