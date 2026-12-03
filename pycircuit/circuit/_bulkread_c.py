"""THE BULK IMPORT'S PLAIN LINES READ IN C: `spice_import._Take`'s forms
-- a resistor's, a capacitor's, a 0 V source's and a pulse current
source's line -- read from the netlist's top file by `csrc/bulkread.c`
into the take's own lists and arrays, every other line handed back to
`spicenetlist._read_file`'s loop at its place in the file.

The Python reads a line at a time (`spicecard._numbered_lines`), offers a
top-level element line to the take (`_Take.__call__`) and makes a record
(`Card`) of what it refuses.  `read` reads the file first and declines it
where it holds anything the C does not read exactly as the Python does
(bulkread.c's note): then the Python reads it as before.  Else `read`
returns the file's `*COMP` candidates (the lines `_COMP` could match: the
scan's) and the lines the C hands back, as `_numbered_lines` yields them;
between two, the C's takes are put in the take -- the values, the counts
`mark()` reads, the names' hashes as `_Take.__call__` puts its own; the
nodes as the C's ids (`_Take.cid`, by kind, the names by id `cnames`: each
made a `str` once), turned into names where a Python take or a record of
their kind follows them (`_Take.materialize`), else the bank built from
the ids (`_Take.coded`); a 0 V source's nodes as names (the merge's).  A line handed back
is offered to the take by the loop, as before: the take's own forms are
the C's and more (a value past 300 characters).

THE NAMES' HASH.  The C hashes a name by FNV-1a (`name_hash` here, the
same); a take the C reads hashes every name so (`_Take.hash_name`), its own
takes' and `check`'s too, so a name the C took and one the Python took or
recorded are compared alike.

OWNS nothing on others' objects; `read`'s generator holds the struct, its
buffers and the C's own state until it is closed (the loop's `.end`, its
end, or its collection).  `_paths` prefix `bulkread_c:`: `opened` (a file
read in C), `declined:<why>`, `runs`, `lines` (handed back), `nodes` (the
distinct nodes the C made).  Switch:
`ENABLED` (env `PYCIRCUIT_BULKREAD_C=0`), read at every `read`.
History: `doc/transient_history.md`.
"""
import os

import numpy as np

from pycircuit.circuit import _cbuild, _paths

ENABLED = os.environ.get('PYCIRCUIT_BULKREAD_C', '1') != '0'
STATUS = 'not loaded'

BULKREAD_C = _cbuild.csrc('bulkread.c')
BULKREAD_CDEF = _cbuild.csrc('bulkread.h')
_CODES = _cbuild.constants(BULKREAD_CDEF)
WHY = {v: k[len('BR_WHY_'):].lower() for k, v in _CODES.items() if k.startswith('BR_WHY_')}

#: a run's takes at most; a line's bytes at most (a longer one declines)
CAP = 1 << 16
LINE_MAX = _CODES['BR_LINE_MAX']

_driver = None


def driver():
    """`(ffi, cfn)` once loaded, or None (`STATUS`)."""
    global _driver, STATUS
    if _driver is None:
        _driver = False
        try:
            ffi, cfn, _key, _cold, _secs = _cbuild.load_unit(BULKREAD_C, BULKREAD_CDEF, 'pcx_bulkread')
        except (_cbuild.CompileError, OSError) as e:
            STATUS = f'off ({e})'
            return None
        _driver = (ffi, cfn)
        STATUS = 'on'
    return _driver or None


_FNV_OFFSET = 0xcbf29ce484222325
_FNV_PRIME = 0x100000001b3
_M64 = (1 << 64) - 1


def name_hash(name):
    """The C's hash of the name `name` (FNV-1a over its UTF-8 bytes, an
    int64)."""
    h = _FNV_OFFSET
    for c in name.encode():
        h = ((h ^ c) * _FNV_PRIME) & _M64
    return h - (1 << 64) if h >> 63 else h


def read(take, path, title=True):
    """`(stars, lines)` for the file `path` read under the take `take`
    (`spice_import._Take`) -- `stars` the lines `spicenetlist._COMP` could
    match (blanks, `*`, blanks, `comp` in any case), `(text, lineno)`;
    `lines` a generator of the lines the C hands back, `(text,
    here, lineno)` as `spicecard._numbered_lines` yields them, the C's
    takes put in `take` before each -- or None: the Python reads the file
    (the C off or not built, the file declined or unreadable)."""
    if not ENABLED:
        return None
    drv = driver()
    if drv is None:
        return None
    ffi, cfn = drv
    r = _Reader(ffi, cfn, take, path, title)
    st = r.call(_CODES['BR_OPEN'])
    if st != _CODES['BR_OK']:
        _paths.no('bulkread_c:declined:' + (WHY.get(r.s.why, 'why') if st == _CODES['BR_DECLINE']
                                            else 'fail'))
        return None
    _paths.COUNTS['bulkread_c:opened'] += 1
    take.hash_name = name_hash
    take.cnames, take.cid = [], ([], [], [])
    return r.stars(), r.lines(os.path.dirname(os.path.abspath(path)))


class _Reader:
    """The struct and its buffers for one file."""

    def __init__(self, ffi, cfn, take, path, title):
        self.ffi, self.cfn, self.take, self.where = ffi, cfn, take, path
        s = self.s = ffi.new('bulkread_t *')
        self.path = ffi.new('char[]', os.fsencode(path))
        s.path = self.path
        s.title = int(bool(title))
        s.shorts = int(bool(take.shorts))
        s.cap, s.hbcap = CAP, LINE_MAX
        s.nbcap = 4 * LINE_MAX + 8 * CAP
        self.keep = []
        for name in ('ra', 'rb', 'ca', 'cb', 'ia', 'ib', 'sa', 'sb', 'nh', 'sh', 'stlen', 'stline'):
            self._buf(name, np.zeros(CAP, np.int64), 'int64_t[]')
        for name, size in (('rv', CAP), ('cv', CAP), ('iv', 7 * CAP)):
            self._buf(name, np.zeros(size, np.float64), 'double[]')
        for name, size in (('nbuf', s.nbcap), ('hbuf', LINE_MAX), ('stbuf', 4 * LINE_MAX)):
            self._buf(name, np.zeros(size, np.uint8), 'char[]')

    def _buf(self, name, arr, ctype):
        setattr(self, name, arr)
        cdata = self.ffi.from_buffer(ctype, arr)
        self.keep.append(cdata)
        setattr(self.s, name, cdata)

    def call(self, mode):
        self.s.mode = mode
        return self.cfn(self.s)

    def stars(self):
        """BR_OPEN's `*COMP` candidates: `[(text, lineno), ...]`."""
        s, out, at = self.s, [], 0
        for n, lineno in zip(self.stlen[:s.nst].tolist(), self.stline[:s.nst].tolist()):
            out.append((self.stbuf[at:at + n].tobytes().decode('ascii'), lineno))
            at += n
        return out

    def lines(self, here):
        """The lines handed back, each after the takes before it (`read`)."""
        try:
            yield from self._lines(here)
        finally:
            self.call(_CODES['BR_CLOSE'])

    def _lines(self, here):
        s, take, pc = self.s, self.take, _paths.COUNTS
        names = take.cnames                     # the C's nodes by id
        get = names.__getitem__
        cid, value, count = take.cid, take.value, take._count
        BR_LINE, BR_FULL, BR_EOF, BR_RUN = (_CODES[k] for k in ('BR_LINE', 'BR_FULL', 'BR_EOF',
                                                                 'BR_RUN'))
        while True:
            st = self.call(BR_RUN)
            pc['bulkread_c:runs'] += 1
            if s.nnew:
                names.extend(self.nbuf[:s.nbytes].tobytes().decode('ascii').split())
                pc['bulkread_c:nodes'] += s.nnew
            for k, (na, nb, nv, n, width) in enumerate((
                    (self.ra, self.rb, self.rv, s.nr, 1), (self.ca, self.cb, self.cv, s.nc, 1),
                    (self.ia, self.ib, self.iv, s.ni, 7))):
                if n:
                    cid[k].append((na[:n].copy(), nb[:n].copy()))
                    value[k].frombytes(nv[:width * n].tobytes())
                    count[k] += n
            if s.ns:
                take.sa.extend(map(get, self.sa[:s.ns].tolist()))
                take.sb.extend(map(get, self.sb[:s.ns].tolist()))
                take.short_names.frombytes(self.sh[:s.ns].tobytes())
            if s.nn:
                take.names.frombytes(self.nh[:s.nn].tobytes())
            if s.zero_edges:
                take.zero_edges = True
            if st == BR_LINE:
                pc['bulkread_c:lines'] += 1
                yield self.hbuf[:s.hlen].tobytes().decode('ascii'), here, s.hline
            elif st == BR_EOF:
                return
            elif st != BR_FULL:
                raise MemoryError(f'{self.where}: the C reader failed (no memory, or a read)')
