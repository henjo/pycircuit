"""THE TRANSIENT'S SET-UP PASSES BY ARRAYS (roadmap 379): the error test's
capacitive loops (`_tran_history.capacitive_loop_currents`) found by the
couplings' connected components, and its branch ends (`_branch_ends`) by
name -- each against the code it replaced, on drawn matrices and built
node lists."""
import random

import numpy as np

from pycircuit.circuit import _tran_history
from pycircuit.circuit.circuit import Node


def _old_loops(C, nn, ends):
    """`capacitive_loop_currents` as it was: a union-find over the node
    couplings, a node at a time."""
    out = np.zeros(C.shape[0], dtype=bool)
    root = list(range(nn))

    def find(a):
        while root[a] != a:
            root[a] = root[root[a]]
            a = root[a]
        return a

    ii, jj = _tran_history._node_couplings(C, nn, None)
    for a, b in zip(ii.tolist(), jj.tolist()):
        ra, rb = find(a), find(b)
        if ra != rb:
            root[ra] = rb
    edges, rows = [], []
    for k in np.flatnonzero(_tran_history._charge_free(C, nn)).tolist():
        a, b = ends[k]
        if a == b:
            continue
        ga, gb = find(a), find(b)
        if ga == gb:
            out[nn + k] = True
        else:
            edges.append((ga, gb))
            rows.append(nn + k)
    for e in _tran_history._on_cycles(edges):
        out[rows[e]] = True
    return out


def test_the_capacitive_loops_are_the_union_finds():
    """On 300 drawn circuits' C -- node couplings of every density, branch
    currents a charge depends on or not, ends on one node, parallel and
    chained branches -- the same currents found as by the union-find."""
    rng = np.random.default_rng(379)
    reached = 0
    for _ in range(300):
        nn, nb = int(rng.integers(2, 40)), int(rng.integers(1, 25))
        n = nn + nb
        C = np.zeros((n, n))
        for _k in range(int(rng.integers(0, 3 * nn))):
            a, b = rng.integers(0, nn, 2)
            C[a, b] = C[b, a] = rng.uniform(0.5, 2.0)
            C[a, a] += 1.0
            C[b, b] += 1.0
        for k in range(nb):
            if rng.random() < 0.2:
                C[nn + k, rng.integers(0, nn)] = 1.0      # a charge on the current: not free
        ends = [tuple(int(v) for v in rng.integers(0, nn, 2)) for _ in range(nb)]
        got = _tran_history.capacitive_loop_currents(C, nn, ends)
        want = _old_loops(C, nn, ends)
        assert np.array_equal(got, want)
        reached += bool(want.any())
    assert reached > 50


def _old_ends(nodes, branches):
    index = {node: i for i, node in enumerate(nodes)}
    try:
        return [(index[b.plus], index[b.minus]) for b in branches]
    except (KeyError, AttributeError):
        return None


class _Branch:
    def __init__(self, plus, minus):
        self.plus, self.minus = plus, minus


def test_the_branch_ends_are_the_node_keyed_maps():
    """`_branch_ends` against the `Node`-keyed comprehension it replaced: a
    node's last place (a name twice), equal `Node`s that are other objects,
    a global node, an end not among the nodes, a branch with no ends, a
    `Node` subclass among the nodes or the ends, a non-`Node` end."""

    class Pin(Node):
        pass

    a, b, c = Node('a'), Node('b'), Node('c')
    cases = [
        ([a, b, c], [_Branch(a, b), _Branch(Node('c'), Node('a'))]),
        ([a, b, c, Node('b')], [_Branch(Node('b'), c)]),
        ([a, Node('vdd!'), b], [_Branch(Node('vdd!'), a)]),
        ([a, b], [_Branch(a, Node('zz'))]),
        ([a, b], [_Branch(a, b), object()]),
        ([a, Pin('p'), b], [_Branch(Pin('p'), a)]),
        ([a, b], [_Branch(Pin('a'), b)]),
        ([a, b], [_Branch('a', b)]),
        ([], []),
    ]
    rng = random.Random(379)
    names = [f'n{k}' for k in range(30)]
    for _ in range(50):
        nodes = [Node(rng.choice(names)) for _ in range(40)]
        cases.append((nodes, [_Branch(Node(rng.choice(names)), Node(rng.choice(names))) for _ in range(10)]))
    for nodes, branches in cases:
        assert _tran_history._branch_ends(nodes, branches) == _old_ends(nodes, branches)
