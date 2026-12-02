"""THE READER'S PLAIN PATHS (roadmap 370): `spicecard._strip_comments`
returns a line holding no `;` and no `$` as its own text; `spicenetlist._items`
splits a line holding none of ``= { } ' "`` on its separators; the `*COMP`
scan tries its pattern only on a line holding a `*`; the bulk read
(`spice_import._Take`) reads a value's text once.  Each is the answer of the
full reading, pinned here against it on lines built to reach both paths and
on random lines of the characters that steer them."""
import random
import re

import pytest

from pycircuit.circuit import spice_import
from pycircuit.utilities import spicecard, spicenetlist
from pycircuit.utilities.spicecard import SpiceCardError


def _walk(line):
    """`_strip_comments` without its plain return: the character walk."""
    s = line.rstrip('\n')
    if s.lstrip().startswith('*'):
        return ''
    out, quote = [], None
    for ch in s:
        if quote:
            out.append(ch)
            if ch == quote:
                quote = None
            continue
        if ch in "'\"":
            quote = ch
            out.append(ch)
            continue
        if ch == ';' or (ch == '$' and (out[-1] if out else ' ') in ' \t,'):
            break
        out.append(ch)
    return ''.join(out)


#: lines reaching the plain return and the walk: comments, quoted `;` and `$`,
#: a `$` inside a name, a `*` past the start, tabs, a no-break space
_LINES = [
    'r1 a b 10', 'r1 a b 10\n', '', '\n', '   ', '* a comment', '   * indented', '\t*tab',
    'r1 a b 10 ; trailing', 'r1 a b 10;x', "v1 a 0 'x;y' ; c", 'v1 a 0 "q;r"', "v1 a 0 'x;y'",
    'r1 a b 10 $ c', 'r1 a b 10 $c', 'v$d5 a b 1', 'r1 a,$b 1', "e1 a b '1$2'", 'r1 a b 1 * no',
    "r1 a b 'unclosed ; x", 'r1\ta\tb\t1\t;tab', 'r a b 1 ; nbsp', 'r1 a b 1$', '$ all',
    ';', 'x "a$b" $ c', 'i1 a 0 pulse(0, 1m, 0 10p) ; src',
]

#: lines reaching `_items`' plain split and its tokens: assignments, braces
#: and quotes holding separators, a stray brace or `=`, parentheses, commas,
#: tabs, a no-break space
_ITEM_LINES = [
    'r1 a b 10', 'r1 (a b) 10', 'i1 a 0 pulse(0, 1m, 0 10p)', 'i1 a 0 pulse (0,1m,,0)', 'r1 a b r=5',
    'r1 a b r = 5', 'r1 a b {5*2}', 'b1 a b v={f(x, y)}', 'r1 a b {a, b}', "r1 a b 'a b'",
    'r1 a b "a, b"', 'r1 a b }', 'r1 a b {', 'r1 a b =', 'r1 = 5', '', '   ', 'r1\ta b 1',
    'x1 a b cell', ',,,', '(r1)', 'r1 a b 1e-3,', "r1 a b '", 'r1 a b "',
]


def _random_lines(alphabet, n=4000, seed=370):
    rng = random.Random(seed)
    return [''.join(rng.choice(alphabet) for _ in range(rng.randrange(0, 24))) for _ in range(n)]


@pytest.mark.parametrize('line', _LINES)
def test_strip_comments_is_the_walk(line):
    assert spicecard._strip_comments(line) == _walk(line)


def test_strip_comments_is_the_walk_on_random_lines():
    lines = _random_lines("ab1 \t;$'\"*,=(){}+.e\n")
    assert sum(';' not in x and '$' not in x for x in lines) > 400       # both paths reached
    bad = [x for x in lines if spicecard._strip_comments(x) != _walk(x)]
    assert not bad, repr(bad[:5])


def _tokens(text):
    """`_items` read by its tokens alone (the plain split switched off), or
    the error it raises."""
    old = spicenetlist._NOT_PLAIN
    spicenetlist._NOT_PLAIN = re.compile('')       # (matches every line: never plain)
    try:
        return spicenetlist._items(text, 'here')
    except SpiceCardError as e:
        return type(e), str(e)
    finally:
        spicenetlist._NOT_PLAIN = old


def _read(text):
    try:
        return spicenetlist._items(text, 'here')
    except SpiceCardError as e:
        return type(e), str(e)


@pytest.mark.parametrize('line', _ITEM_LINES)
def test_items_plain_split_is_the_tokens(line):
    assert _read(line) == _tokens(line)


def test_items_plain_split_is_the_tokens_on_random_lines():
    lines = _random_lines("ab1 \t,(){}='\". ")
    assert sum(spicenetlist._NOT_PLAIN.search(x) is None for x in lines) > 400
    bad = [x for x in lines if _read(x) != _tokens(x)]
    assert not bad, repr(bad[:5])


def test_the_comp_scan_finds_what_the_pattern_finds(tmp_path):
    lines = ['* title', '*COMP v(1) reltol=0.02', '  * comp x', '\t*Comp abs', '*comparator',
             'r1 a b 1 * comp', 'x*comp', '* comp', 'r1 1 0 1', '.end']
    p = tmp_path / 'c.cir'
    p.write_text('\n'.join(lines) + '\n')
    want = []
    for n, line in enumerate(p.read_text().splitlines(keepends=True), 1):
        m = re.match(r'\s*\*\s*comp\b(.*)', line, re.IGNORECASE)
        if m:
            want.append((m.group(1).strip(), n))
    got = [(text, where.line) for text, where in spicenetlist.read(str(p)).comps]
    assert got == want and len(want) == 4


@pytest.mark.parametrize('held', [spice_import._Take.NUMBERS_HELD, 2])
def test_the_bulk_reads_value_is_numbers(monkeypatch, held):
    monkeypatch.setattr(spice_import._Take, 'NUMBERS_HELD', held)
    take = spice_import._Take()
    texts = ['1k', '2.5e-1', '1meg', '10pf', '-3', 'xyz', '1.2.3', '', '1k', 'xyz', '0', '1e', '.5u']
    for t in texts * 2:
        want = spicecard.number(t) if spicecard._NUMBER.match(t) else None
        assert take._value(t) == want and type(take._value(t)) is type(want), t
    assert len(take._num) <= held


@pytest.mark.parametrize('line, taken', [
    ('i1 a 0 pulse(0 1m 0 10p 10p 0.5n 1n)', True),
    ('i1 a 0 pulse(0 1m x 10p 10p 0.5n 1n)', False),
    ('i1 a 0 x pulse(0 1m 0 10p 10p 0.5n 1n)', False),
    ('i1 a 0 2m pulse(0 1m 0 10p 10p 0.5n 1n)', True),
    ('r1 a b xyz', False),
    ('r1 a b 0', False),
    ('c1 a b 1p', True),
])
def test_the_bulk_read_takes_only_numbers(line, taken):
    take = spice_import._Take()
    assert take(line, line.split()[0].lower()) is taken
    assert take.mark() == (int(taken and line[0] == 'r'), int(taken and line[0] == 'c'),
                           int(taken and line[0] == 'i'))
