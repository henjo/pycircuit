"""THE BULK IMPORT'S PLAIN LINES READ IN C (`_bulkread_c`, csrc/bulkread.c):
a netlist's top file read under the bulk take with the C on leaves the take
and the netlist the Python leaves with it off -- every node, every value to
the bit, the counts, the names' hashes and the 0 V sources in file order,
the same records with the same marks and lines, the same comps -- on built
files that reach every form the C takes, each near miss it hands back,
each reason it declines a file, a run's limits and the node table's
growth; and `import_netlist` makes the same circuit."""
import random
import re

import numpy as np
import pytest

from pycircuit.circuit import _bulk, _bulkread_c, _paths, spice_import
from pycircuit.utilities import spicecard, spicenetlist

pytestmark = pytest.mark.skipif(_bulkread_c.driver() is None, reason='the bulkread unit did not build')

_ADDR = re.compile(r' at 0x[0-9a-fA-F]+')


def _net(net):
    """The read netlist's every part, as text."""
    scope = net.deck.global_scope
    return _ADDR.sub('', repr((
        net.title, net.cards, [(m.name, m.type, sorted(m.raw.items())) for m in net.models.values()],
        net.analyses, net.options, net.prints, net.temps, net.ic, net.nodeset, net.ic_where,
        net.nodeset_where, net.comps, net.unsupported, net.files, sorted(net.subckts),
        sorted(scope.params.items()))))


def _read(path, shorts, on, monkeypatch):
    """`(state, reach)`: the take and the netlist `spicenetlist.read` leaves
    with the C on or off -- the Python's takes hashed as the C's, so the two
    compare -- or the error it raised; the C's `_paths` counts."""
    monkeypatch.setattr(_bulkread_c, 'ENABLED', on)
    _paths.COUNTS.clear()
    take = spice_import._Take(shorts=shorts)
    take.hash_name = _bulkread_c.name_hash
    try:
        net = spicenetlist.read(str(path), take)
    except Exception as e:      # noqa: BLE001 -- a refusal is an outcome to compare
        return ('raise', type(e).__name__, str(e)), {k: v for k, v in _paths.COUNTS.items()
                                                       if k.startswith('bulkread_c:')}
    if take.cid is not None:
        for k in range(3):
            take.materialize(k)     # (the C's held ids as the names they are)
    state = (take.a, take.b, [v.tobytes() for v in take.value], take.names.tobytes(),
             take.short_names.tobytes(), take.sa, take.sb, take._count, take.zero_edges, _net(net))
    return state, {k: v for k, v in _paths.COUNTS.items() if k.startswith('bulkread_c:')}


def _handed_back(path, shorts):
    """The lines a C reading hands back: each statement to `.end` the
    Python's take refuses, or holding a word past 300 characters (a value
    the C leaves to the Python), and the directives."""
    take, n = spice_import._Take(shorts=shorts), 0
    for text, _here, _lineno in spicecard._numbered_lines(str(path), title=True):
        head = text.split(None, 1)[0].lower()
        if head == '.end':
            return n + 1
        n += (head.startswith('.') or not take(text, head)
              or any(len(w) > 300 for w in re.split(r'[\s(),]+', text)))
    return n


def _same(path, monkeypatch, shorts=(False, True), raises=False):
    """The C's reading is the Python's, with and without `shorts` (a raise
    where `raises`) -- and where the C read the file whole, it handed back
    exactly the lines the Python's take refuses (`_handed_back`): the C's
    counts (the last)."""
    for sh in shorts:
        c, reach = _read(path, sh, True, monkeypatch)
        p, _ = _read(path, sh, False, monkeypatch)
        assert c == p, (path, sh)
        assert (c[0] == 'raise') == raises, c[:3]
        if 'bulkread_c:opened' in reach and not raises:
            assert reach.get('bulkread_c:lines', 0) == _handed_back(path, sh), (path, sh)
    return reach


#: value texts: every suffix in its order and case, units, signs and a zero's
#: sign, exponents, leading zeros, an integer past 2^53 and times `k`, the
#: double's edges, overflow and underflow, near misses of the number's form
_VALUES = [
    '1', '10', '007', '0', '-0', '+0', '-0.0', '-0.', '-.0', '-0e5', '-0k', '-0K', '0k', '-0m', '-0meg', '-0x',
    '1k', '1K', '1.5k', '1e3k', '-2k', '1meg', '1MEG', '1Meg', '1mil', '1ms', '1mx', '1mega', '1t', '1g',
    '1u', '1n', '1p', '1f', '1a', '1x', '1_', '1v', '10pf', '5V', '1e', '1e+', '1e-', '1e5', '1E5', '1.e5',
    '.5', '-.5e-3', '+.5', '1.', '1.5.3', '1-2', '+-1', '--1', '.', '-', 'e5', 'k', '1e5k', '2.5e-3meg',
    '9007199254740993', '9007199254740993k', '-9007199254740993k', '12345678901234567890123',
    '123456789012345678901234567890k', '1e999', '-1e999', '1e-999', '4.9e-324', '2.5e-324', '2.4e-324',
    '1.7976931348623157e308', '1.7976931348623158e308', '1.8e308', '1e308k', '1e306meg', '0.1', '0.3',
    '1e-5f', '3.14159265358979323846264338327950288', '1_2', '1a2', '0x10', '1e5.5',
    '0' * 300, '0' * 301, '1' + '0' * 299, '1' + '0' * 300, '-' + '0' * 299, '0' * 297 + 'k',
]


def _drawn_values(n=1500, seed=56):
    rng = random.Random(seed)
    alphabet = '0123456789.e+-kmgtunpfaxv_E'
    return [''.join(rng.choice(alphabet) for _ in range(rng.randrange(1, 9))) for _ in range(n)]


_PULSE = 'pulse(0 1m 0 10p 10p 1n 2n)'

#: lines the C takes (shorts on: the 0 V ones too) and their near misses,
#: each handed back for the Python to read
_FORMS = [
    'r{k} {a} {b} 10', 'R{k} {A} {B} 1.5K', ' \tr{k}\t{a}  {b}\t2meg  ', 'c{k} {a} {b} 1.5p', 'C{k} {a} 0 1E-12',
    'v{k} {a} {b} 0', 'V{k} {a} {b} 0.0', 'v{k} {a} {b} -0', 'v{k} {a} {b} 0m', 'v{k} {a} {b} 1',
    'i{k} {a} 0 ' + _PULSE, 'I{k} {A} 0 PULSE (0, 1M, 0, 10P, 10P, 1N, 2N)', 'i{k} {a} {b} 0 ' + _PULSE,
    'i{k} {a} {b} 1m ' + _PULSE, 'i{k} {a} {b} pulse(0 1m 0 0 10p 1n 2n)', 'i{k} {a} {b} pulse(0 1m 0 10p 0 1n 2n)',
    'i{k} {a} {b} pulse(0 1m 0 10p 10p 0 2n)', 'i{k} {a} {b} pulse(0 1m 0 10p 10p 1n 0)',
    'i{k} {a} {b} pulse(-0 1m -0k 10p 10p 1n 2n)', 'i{k} {a} {b} pulse 0 1m 0 10p 10p 1n 2n',
    'i{k} {a},{b} ' + _PULSE, 'i{k}({a} {b}) ' + _PULSE, 'R{k}\t{a}\t{b}\t1', ' i{k} {a} 0 ' + _PULSE + ' ',
    # near misses
    'r{k} {a} {b} 0', 'r{k} {a} {b} -0', 'r{k} {a} {b} 0k', 'r{k} {a}.x {b} 1', 'r{k}.1 {a} {b} 1', 'r{k} {a} {b}.y 1',
    'r{k} {a} {b}', 'r{k} {a} {b} 1 2', 'r{k} ({a} {b}) 1', 'r{k} {a} {b} r=1', 'r{k} {a} {b} {{1}}',
    "r{k} {a} {b} '1'", 'r{k} {a},{b} 1', 'r{k} {a}, {b} 1', 'r{k} {a} ({b}) 1', 'c{k} {a} {b}) 1',
    'r{k} {a} {b} 1x2', 'c{k} {a} {b} 1,', 'v{k} {a} {b} dc 0', 'i{k} {a}=1 0 ' + _PULSE,
    'i{k} {a} 0 pulse{{0 1m 0 10p 10p 1n 2n}}', "r{k} {a} {b} '1 2'", 'c{k} {a} {b} {{1 2}}', 'r{k} {a} ({b} 1',
    "i{k} {a}'q' 0 " + _PULSE, 'i{k} {a}"q" 0 ' + _PULSE,
    'i{k} {a} {b} 1m', 'i{k} {a} {b} pulse(0 1 0 1n 1n 1n)', 'i{k} {a} {b} pulse(0 1 0 1n 1n 1n 1n 1n)',
    'i{k} {a} {b} 1 2 ' + _PULSE, 'i{k} {a} {b} dc 1 ' + _PULSE, 'i{k} {a} {b} pulse(0 1 0 1n 1n {{x}} 1n)',
    'i{k} {a} {b} sin(0 1 1k)', 'i{k} {a}.b 0 ' + _PULSE, 'i{k} {a} {b} pulse(0 1 0 1n 1n 1n x)',
    'i{k} {a} {b} pulse(0 1 0 1n 1n 1n 1n) 3', 'i{k} {a} {b} ac 1 ' + _PULSE, 'i{k} {a} {b} pulse',
    'l{k} {a} {b} 1n', 'e{k} {a} 0 {b} 0 2', 'g{k} {a} 0 {b} 0 1m', 'd{k} {a} {b} dmod', 'r', 'v', 'i', 'c',
    'v{k} {a} {b} ' + '0' * 301, 'v{k} {a} {b} ' + '0' * 300, 'r{k} {a} {b} ' + '1' * 300,
]

_DIRECTIVES = ['.model dmod d is=1e-14', '.param px=1', '.tran 1n 10n', '.print tran v(n1) i(v3)',
               '.options reltol=1e-3', '.temp 27', '.ic v(n1)=1', '.nodeset v(n2)=0', '.op', '.foo bar',
               '* a comment', '*comp foo bar', '  * indented', '*COMP  x y ', 'r9 a b 1 * not a comment',
               '* comp spaced', '\t*\tCoMp tabbed', '*compx not a word', '*comp_x', '*comp', '*com', 'x *comp no',
               '', '\t', '   ']


def _netlist(tmp_path, lines, title='a title', end=True, name='n.sp'):
    path = tmp_path / name
    with open(path, 'w', newline='') as fh:
        fh.write(title + '\n' + '\n'.join(lines) + ('\n.end\n' if end else '\n'))
    return path


def _grid(seed, n=3000, forms=_FORMS, values=()):
    """`n` lines drawn from `forms` (a node from a small pool, so nodes
    repeat; a name sometimes twice), the directives between, each value
    text in `values` on a capacitor, a resistor, a 0 V source and a pulse."""
    rng = random.Random(seed)
    nodes = [f'n{i}' for i in range(60)] + ['0', 'gnd', 'N1', 'vdd!', '_x', 'a-b']
    out = []
    for k in range(n):
        a, b = rng.choice(nodes), rng.choice(nodes)
        out.append(rng.choice(forms).format(k=rng.randrange(n + 50), a=a, b=b, A=a.upper(), B=b.upper()))
        if rng.random() < 0.02:
            out.append(rng.choice(_DIRECTIVES))
    for j, v in enumerate(values):
        out += [f'cv{j} n1 n2 {v}', f'rv{j} n2 n3 {v}', f'vv{j} n3 n4 {v}',
                f'iv{j} n4 0 pulse({v} 1 {v} {v} 1n {v} 2n)', f'iw{j} n4 0 {v} {_PULSE}']
    return out


def test_the_unit_builds():
    assert _bulkread_c.driver() is not None and _bulkread_c.STATUS == 'on'


def test_the_c_s_factors_are_spicecard_s():
    """bulkread.c's scale factors are `spicecard._SUFFIX`'s in its order,
    each one's `%g` text (what `number` multiplies by), `k` the integer."""
    src = _bulkread_c.BULKREAD_C
    names = re.findall(r'"([^"]*)"', re.search(r'SUFFIX\[\] = \{(.*?)\};', src, re.DOTALL).group(1))
    factors = re.findall(r'"([^"]*)"', re.search(r'FACTOR\[\] = \{(.*?)\};', src, re.DOTALL).group(1))
    assert list(zip(names, factors)) == [(n, f'{m:g}') for n, m in spicecard._SUFFIX]
    assert int(re.search(r'KILO = (\d+)', src).group(1)) == names.index('k')
    assert int(re.search(r'NSUFFIX = (\d+)', src).group(1)) == len(names)
    assert spicecard._literal(factors[names.index('k')]) == 1000


@pytest.mark.parametrize('seed', [0, 1, 2])
def test_a_drawn_netlist_is_read_as_the_python_reads_it(tmp_path, monkeypatch, seed):
    path = _netlist(tmp_path, _grid(seed))
    reach = _same(path, monkeypatch)
    assert reach['bulkread_c:opened'] == 1 and reach['bulkread_c:lines'] > 100


def test_every_value_text_reads_as_spicecard_number(tmp_path, monkeypatch):
    """Each value on each form, the edges and 1 500 drawn texts: the same
    values to the bit (a zero's sign too), the same lines handed back."""
    values = _VALUES + _drawn_values()
    reach = _same(_netlist(tmp_path, _grid(9, n=0, values=values)), monkeypatch)
    numbers = [v for v in values if spicecard._NUMBER.match(v.lower()) and len(v) <= 300]
    assert reach['bulkread_c:opened'] == 1 and len(numbers) > 300
    assert reach['bulkread_c:lines'] <= 5 * len(values) - 2 * len(numbers)    # (the C took them: _same)


@pytest.mark.parametrize('edge', [None, 3, 4, 5, 6])
def test_a_pulse_s_zero_edge_is_marked(tmp_path, monkeypatch, edge):
    vals = ['0', '1m', '-0', '10p', '10p', '1n', '2n']
    if edge is not None:
        vals[edge] = '0'
    path = _netlist(tmp_path, ['r1 a b 1', f'i1 a 0 pulse({" ".join(vals)})'])
    _same(path, monkeypatch)
    monkeypatch.setattr(_bulkread_c, 'ENABLED', True)
    take = spice_import._Take()
    spicenetlist.read(str(path), take)
    assert take.zero_edges == (edge is not None) and take._count == [1, 0, 1]


@pytest.mark.parametrize('line', [
    "c1 a '{b} 1", 'v1 a b" 0', 'c1 a b {1', "i1 a 0 pulse(0 1m 0 10p 10p 1n 2n) '", 'i1 a 0 pulse(0 1 0 1 1 1 1}',
    'i1 a" 0 ' + _PULSE, 'r1 a b =', 'r1 = 5'])
def test_a_line_the_reader_refuses_raises_alike(tmp_path, monkeypatch, line):
    """A line `_items` cannot read, after lines the C took: the C hands it
    back and the reader raises as it does without the C."""
    path = _netlist(tmp_path, ['r0 p q 1', 'c0 p 0 1p', line, 'r9 p q 2'])
    assert _same(path, monkeypatch, raises=True)['bulkread_c:lines'] == 1


def test_the_title_is_not_read_and_nothing_after_end(tmp_path, monkeypatch):
    path = _netlist(tmp_path, ['r1 a b 1', '.end', 'r2 c d 1', 'v9 e f 0'], title='r0 x y 1', end=False)
    reach = _same(path, monkeypatch)
    monkeypatch.setattr(_bulkread_c, 'ENABLED', True)
    take = spice_import._Take(shorts=True)
    spicenetlist.read(str(path), take)
    assert len(take.cid[0]) == 1 and not take.a[0]      # (held as the C's ids)
    take.materialize(0)
    assert take.a[0] == ['a'] and not take.sa and reach['bulkread_c:lines'] == 1


def test_a_file_without_a_last_newline_or_a_title(tmp_path, monkeypatch):
    path = tmp_path / 'n.sp'
    path.write_bytes(b'title\nr1 a b 1\nc1 a 0 1p')
    assert _same(path, monkeypatch)['bulkread_c:opened'] == 1
    for text in (b'', b'title only', b'title\n', b'\n\n\n'):
        path.write_bytes(text)
        assert _same(path, monkeypatch)['bulkread_c:opened'] == 1


@pytest.mark.parametrize('line, why', [
    ('r1 a b 1 \xe9', 'byte'), ('r1 a b 1\r', 'byte'), ('r1 a b\x0c 1', 'byte'), ('r1 a b 1\x00', 'byte'),
    ('r1 a b 1 ; c', 'comment'), ('r1 a b 1 $ c', 'comment'), ('v$1 a b 0', 'comment'), ('+ 2', 'cont'),
    ('  + 2', 'cont'), ('.subckt s a b', 'directive'), ('.ENDS', 'directive'), ('.include inc.sp', 'directive'),
    ('.inc inc.sp', 'directive'), ('.lib lib.sp tt', 'directive'), ('.control', 'directive'),
    ('.endc', 'directive'), ('* ' + 'x' * 70000, 'long'), ('r1 a b 1 ' + 'x' * 70000, 'long'),
])
def test_a_file_the_c_does_not_read_as_the_python_is_declined(tmp_path, monkeypatch, line, why):
    (tmp_path / 'inc.sp').write_text('r7 p q 1\n')
    (tmp_path / 'lib.sp').write_text('.lib tt\nr8 p q 1\n.endl tt\n')
    lines = _grid(3, n=200) + [line, 'r5 x y 2']
    path = tmp_path / 'n.sp'
    with open(path, 'w', newline='', encoding='latin-1') as fh:
        fh.write('t\n' + '\n'.join(lines) + '\n')
    ## (a directive alone: the reader raises on an unclosed .subckt or .control
    ## and a lone .ends -- the C must have declined it all the same)
    reach = _same(path, monkeypatch, raises=line in ('.subckt s a b', '.ENDS', '.control'))
    assert reach == {f'bulkread_c:declined:{why}': 1}


def test_a_line_s_limit_and_the_comp_lines_limit(tmp_path, monkeypatch):
    """A line past `LINE_MAX`, more `*COMP` candidates than `CAP` (or past
    their room, 4 `LINE_MAX`): the file declined; a comment's `*` alone is
    no candidate (ibmpg5t: 67 631 comment lines)."""
    monkeypatch.setattr(_bulkread_c, 'LINE_MAX', 40)
    path = _netlist(tmp_path, ['r1 a b 1', 'r2 a b ' + '1' * 40])
    assert _same(path, monkeypatch) == {'bulkread_c:declined:long': 1}
    assert _same(_netlist(tmp_path, ['*comp ' + 'x' * 30] * 5), monkeypatch) == {'bulkread_c:declined:stars': 1}
    monkeypatch.setattr(_bulkread_c, 'LINE_MAX', 1 << 16)
    monkeypatch.setattr(_bulkread_c, 'CAP', 8)
    many = ['* c'] * 50 + ['*comp x'] * 8 + ['r1 a b 1']
    assert _same(_netlist(tmp_path, many), monkeypatch)['bulkread_c:opened'] == 1
    assert _same(_netlist(tmp_path, many + [' * COMP y']), monkeypatch) == {'bulkread_c:declined:stars': 1}


@pytest.mark.parametrize('cap, line_max', [(1, 1 << 16), (4, 256), (64, 128)])
def test_a_run_s_room_running_out_loses_no_line(tmp_path, monkeypatch, cap, line_max):
    """A run full -- of takes, or of new nodes' names -- hands its takes over
    and the next goes on at the next line."""
    monkeypatch.setattr(_bulkread_c, 'CAP', cap)
    monkeypatch.setattr(_bulkread_c, 'LINE_MAX', line_max)
    lines = [f'r{k} node_{k}_{"x" * (k % 30)} node_{k + 1}_{"x" * ((k + 1) % 30)} {k + 1}' for k in range(400)]
    path = _netlist(tmp_path, lines[:200] + ['l1 a b 1n'] + lines[200:])
    reach = _same(path, monkeypatch)
    assert reach['bulkread_c:runs'] - reach['bulkread_c:lines'] > 4        # (runs ended full)


def test_the_node_table_grows(tmp_path, monkeypatch):
    """Past the C's first node arrays, slots and names' room (32 768 nodes,
    65 536 slots, 1 MB): the same nodes in the same order."""
    lines = [f'r{k} a_rather_long_node_name_{k:06d} a_rather_long_node_name_{k + 1:06d} 1' for k in range(70000)]
    lines += [f'c{k} a_rather_long_node_name_{k:06d} 0 1p' for k in range(0, 70000, 7)]
    reach = _same(_netlist(tmp_path, lines), monkeypatch, shorts=(True,))
    assert reach['bulkread_c:opened'] == 1 and reach['bulkread_c:nodes'] == 70002     # (each node once)


def test_the_hash_is_the_c_s(tmp_path, monkeypatch):
    names = ['r1', 'rlong_name_with_digits_0123456789', 'r_', 'R-X', 'r!']
    path = _netlist(tmp_path, [f'{n} a b 1' for n in names])
    monkeypatch.setattr(_bulkread_c, 'ENABLED', True)
    take = spice_import._Take()
    spicenetlist.read(str(path), take)
    assert take.hash_name is _bulkread_c.name_hash
    assert list(take.names) == [_bulkread_c.name_hash(n.lower()) for n in names]
    assert _bulkread_c.name_hash('') == -3750763034362895579        # FNV-1a's offset, as an int64


def _imported(path, **kw):
    try:
        imp = spice_import.import_netlist(str(path), **kw)
    except Exception as e:      # noqa: BLE001
        return ('raise', type(e).__name__, _ADDR.sub('', str(e)))
    out = [(m.name, m.kind, list(m.nodes), m.cls.__qualname__, sorted(m.params.items()), m.model, str(m.where),
            m.mark) for m in imp.elements]
    cir = imp.circuit
    out += [cir.n, list(cir.elements), [str(getattr(n, 'name', n)) for n in cir.nodes]]
    from pycircuit.circuit import _bulk
    for bk in _bulk.banks(cir):
        out += [bk.name, bk.kind, [str(getattr(n, 'name', n)) for n in bk.nodes]]
        out += [np.ascontiguousarray(a).tobytes() for a in (bk.a, bk.b, bk.value)]
        out += [np.ascontiguousarray(bk.wave).tobytes() if bk.wave is not None else None]
    out += [imp.tran, sorted(imp.merged.items()), imp.report, imp.bulk_read]
    return _ADDR.sub('', repr(out))


@pytest.mark.parametrize('extra', [
    [], ['r1 q r 5', 'r1 s t 6'], ['v3 q r 0', 'v3 q 0 1'], ['.print tran i(vs1)'], ['r1 q r 5', 'r1 q r ' + '1' * 301],
    ['@200 rlong q r ' + '1' * 301], ['@100 rz q r r=10'], ['@50 cz q 0 c=1p', '@300 cy r 0 {2p}'],
    ['@10 iz q 0 pulse(0 {1m} 0 10p 10p 1n 2n)'], ['@150 rlong q r ' + '2' * 301, '@250 rz s t r=5', 'cz q 0 c=1p']])
def test_import_netlist_makes_the_same_circuit(tmp_path, monkeypatch, extra):
    """A grid with the C on and off: the same elements, banks, merges and
    report -- with a name read twice (C and C, C and record, C and the
    Python's take), and a `.print` of a 0 V source the C took: both fall
    back to the record path alike; a kind's bank from the C's ids alone
    (`_Take.coded`), or as names where a record of its kind or a Python
    take (a value past 300 characters) comes among them, at its place
    (`@n`: before the grid's n-th line)."""
    rng = random.Random(7)
    lines = ['v1 vdd 0 1.2', 'vs1 n5 n6 0']
    for k in range(400):
        a, b = f'n{rng.randrange(80)}', f'n{rng.randrange(80)}'
        lines.append(rng.choice([f'r{k} {a} {b} {1 + k % 7}', f'c{k} {a} 0 {k % 5}p', f'v{k} {a} {b} 0',
                                 f'i{k} {a} 0 pulse(0 1m {k}p 10p 10p 1n 2n)', f'i{k} {a} 0 pulse(0 1m 0 0 0 0 0)',
                                 f'l{k} {a} {b} 1n', f'v{k} {a} 0 {k % 3}']))
    for x in sorted((x for x in extra if x.startswith('@')), key=lambda x: -int(x[1:].split()[0])):
        at, line = x[1:].split(' ', 1)
        lines.insert(int(at), line)
    path = _netlist(tmp_path, lines + [x for x in extra if not x.startswith('@')] + ['.tran 1p 1n'])
    for kw in ({'bulk': True, 'strict': False}, {'bulk': True, 'strict': False, 'merge_shorts': True}):
        monkeypatch.setattr(_bulkread_c, 'ENABLED', True)
        _paths.COUNTS.clear()
        on = _imported(path, **kw)
        assert _paths.COUNTS['bulkread_c:opened'] >= 1
        monkeypatch.setattr(_bulkread_c, 'ENABLED', False)
        assert on == _imported(path, **kw), kw


def _old_add_bank_nodes(cir, nodes):
    """`add_bank`'s nodes as it made them before `_held_nodes` / `append_nodes`: a node at a time."""
    from pycircuit.circuit.circuit import Node, _held_node
    have = cir.nodenames
    objs = [nd if isinstance(nd, Node) else _held_node(have, nd) for nd in nodes]
    for nd in objs:
        cir.append_node(nd)
    return objs


def test_add_bank_s_nodes_are_the_per_node_ones():
    """`add_bank`'s batched nodes (`_held_nodes`, `append_nodes`): the same
    objects, list, set and `nodenames` as a node at a time -- a held name, a
    `Node` given, a global name, a new one, a name twice, the ground."""
    from pycircuit.circuit import elements
    from pycircuit.circuit.circuit import Node, SubCircuit, gnd

    def made(batched):
        cir = SubCircuit()
        cir['r0'] = elements.R('a', Node('b'), r=1.0)
        cir['r1'] = elements.R('g!', gnd, r=1.0)
        nodes = ['a', 'b', 'c', Node('d'), 'g!', gnd, 'e', 'c', Node('a'), 'g']
        if batched:
            bank = cir.add_bank('bank:R', 'R', nodes, [0, 2, 4], [1, 3, 5], [1.0, 2.0, 3.0])
            objs = bank.nodes
        else:
            objs = _old_add_bank_nodes(cir, nodes)
        return cir, objs

    (c1, o1), (c0, o0) = made(True), made(False)
    assert [repr(x) for x in o1] == [repr(x) for x in o0]
    assert [x is c1.nodenames.get(x.name) for x in o1] == [x is c0.nodenames.get(x.name) for x in o0]
    assert [repr(n) for n in c1.nodes] == [repr(n) for n in c0.nodes]
    assert sorted(c1.nodenames) == sorted(c0.nodenames)
    assert c1._node_names[2] == c0._node_names[2] and c1._node_names[1] == len(c1.nodes)


@pytest.mark.parametrize('rows', [1, 3, 65536])
def test_the_pulses_zero_edges_are_tran_s(rows, monkeypatch):
    """`_Importer.pulses_taken` against the loop it replaced (`tr or tstep`
    per pulse): 0.0 and -0.0 edges `.tran`'s, a NaN and every other value
    kept, the DC current +0.0 -- in chunks of any size."""
    from array import array
    rng = np.random.default_rng(57)
    w = rng.choice([0.0, -0.0, 1e-12, 2.5, np.nan, -1.0], size=(40, 7))
    imp = spice_import._Importer.__new__(spice_import._Importer)
    imp.take = spice_import._Take()
    imp.take.value[2].frombytes(w.tobytes())
    imp.out = type('Out', (), {'tran': {'tstep': 1e-11, 'tstop': 3e-9}})()
    monkeypatch.setattr(spice_import._Importer, 'PULSE_ROWS', rows)
    g = ([], [], array('d'), array('d'))
    imp.pulses_taken(g, 3, 37)
    want2, want3 = array('d'), array('d')
    tran = imp.out.tran
    for e in range(3, 37):
        v1, v2, td, tr, tf, pw, per = imp.take.value[2][7 * e:7 * e + 7]
        want2.append(0.0)
        want3.extend((v1, v2, td, tr or tran['tstep'], tf or tran['tstep'], pw or tran['tstop'],
                      per or tran['tstop']))
    assert g[2].tobytes() == want2.tobytes() and g[3].tobytes() == want3.tobytes()


def test_the_banks_nodes_and_codes_are_the_loop_s():
    """`_add_banks`' nodes in first-come order over `a` then `b` and their
    codes (`dict.fromkeys`, `zip`, `map`) against the loop they replaced --
    strings, the ground's `Node`, a name only in `b`."""
    from array import array

    from pycircuit.circuit.circuit import SubCircuit, gnd
    rng = random.Random(57)
    pool = [f'n{i}' for i in range(30)] + [gnd]
    a, b = [rng.choice(pool) for _ in range(200)], [rng.choice(pool) for _ in range(199)] + ['only_b']
    cir = SubCircuit()
    spice_import._add_banks(cir, {'R': (a, b, array('d', [1.0] * 200), array('d'))})
    code, nodes = {}, []
    for nd in a + b:
        if nd not in code:
            code[nd] = len(nodes)
            nodes.append(nd)
    (bank,) = _bulk.banks(cir)
    assert [str(n) for n in bank.nodes] == [str(n) for n in nodes]
    assert bank.a.tolist() == [code[nd] for nd in a] and bank.b.tolist() == [code[nd] for nd in b]


def test_the_node_map_is_merged_then_the_ground():
    """`_Importer.node_map`'s `tr.get(x, x)` is `bank_taken`'s old map --
    `merged.get(x, x)`, then `gnd` for '0' -- on merged names, names merged
    into the ground, the ground itself and names not merged; and with no
    merge."""
    from pycircuit.circuit.circuit import gnd
    for merged in ({'a': 'b', 'c': '0', 'd': 'b', 'e': 'e2'}, {}, None):
        imp = spice_import._Importer.__new__(spice_import._Importer)
        imp.out = type('Out', (), {'merged': merged})()
        tr = imp.node_map()
        assert imp.node_map() is tr                       # (made once)
        for x in ('a', 'b', 'c', 'd', 'e', 'e2', '0', 'z', 'gnd'):
            m = (merged or {}).get(x, x)
            want = gnd if m == '0' else m
            assert tr.get(x, x) is want or (tr.get(x, x) == want and isinstance(want, str)), (merged, x)
