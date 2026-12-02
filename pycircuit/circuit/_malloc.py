"""THE ALLOCATOR'S MODE: held, not left to its history (glibc only).

glibc serves an allocation above `M_MMAP_THRESHOLD` (128 KB at start: a
dense n x n float64 array from n ~ 130) with fresh mmap'ed pages, and the
first time such a chunk is freed raises the threshold to its size, and
`M_TRIM_THRESHOLD` (when the heap's free top is handed back to the OS) to
twice that.  A process therefore settles into a MODE by its allocation
history: the same deck ran 26.6 or 28.4 s (arom, by whether the coupled
stage C had run) and 31.6 .. 43 s (opampal), and a change that allocates
differently can flip a deck's mode and read as a cost it does not have
(roadmap 156's +5.4 % on arom).  On a large grid the history decides the
peak as well: ibmpg3t's whole-run peak sat on one of two levels ~100 MB
apart on identical code, by how the heap was laid out at the end of the DC
(roadmap 370).

Three modes, chosen when `pycircuit.circuit` is imported:

* FIXED, the default (`fix()`): `FIXED_MMAP_THRESHOLD` 4 MB and
  `FIXED_TRIM_THRESHOLD` 8 MB (glibc's own pairing), held.  A block of 4 MB
  and up -- a large circuit's vectors and factors -- is its own mapping,
  returned to the OS when freed, so it never fragments the heap; a smaller
  one -- a small circuit's dense step matrices, allocated every step --
  is reused from the heap, not faulted in afresh (held at 128 KB, Radau's
  27 gold decks ran 1.2 % slower, rich3 6 %).  On the IBM grids every peak
  is at or under glibc's own mode's and the wall +0.8 % (median: the
  kernel's fresh pages); the gold decks' time is unchanged.  Roadmap 370.
* PINNED (`PYCIRCUIT_MALLOC_PIN=1`, or `pin()`): `MMAP_THRESHOLD` 32 MB
  (glibc's own ceiling for it on 64 bits), `TRIM_THRESHOLD` 256 MB: a large
  array lives in the heap and a freed one is reused, not unmapped and
  faulted in again.  The timing harnesses set it (`benchmarks/_bench.
  pin_malloc`, the gold census; roadmap 158).
* DYNAMIC (`PYCIRCUIT_MALLOC_DYNAMIC=1`): nothing set; glibc adjusts the
  thresholds by the process's history.

A threshold the user set (`MALLOC_MMAP_THRESHOLD_`, `MALLOC_TRIM_THRESHOLD_`,
`MALLOC_TOP_PAD_`, `MALLOC_MMAP_MAX_` or a `glibc.malloc.` tunable) wins in
every mode: the process's allocator is then theirs, and nothing is set.
Every answer is the same bytes in every mode; only where the memory comes
from changes.  `STATUS` says which mode the process is in.
"""
import ctypes
import os
import sys

#: mallopt's parameters (malloc.h)
M_TRIM_THRESHOLD = -1
M_MMAP_THRESHOLD = -3

#: PINNED: the heap keeps large arrays
MMAP_THRESHOLD = 32 * 1024 * 1024
TRIM_THRESHOLD = 256 * 1024 * 1024
#: FIXED: a large circuit's arrays mapped, a small one's step matrices not
FIXED_MMAP_THRESHOLD = 4 * 1024 * 1024
FIXED_TRIM_THRESHOLD = 8 * 1024 * 1024

_USER_ENV = ('MALLOC_MMAP_THRESHOLD_', 'MALLOC_TRIM_THRESHOLD_',
             'MALLOC_TOP_PAD_', 'MALLOC_MMAP_MAX_')

ENABLED = os.environ.get('PYCIRCUIT_MALLOC_PIN', '0') != '0'
DYNAMIC = os.environ.get('PYCIRCUIT_MALLOC_DYNAMIC', '0') != '0'
#: 'dynamic' (nothing set), 'fixed', 'pinned', or why nothing could be set:
#: 'user' (a threshold the user set), 'not glibc', 'refused' (mallopt said no)
STATUS = 'dynamic'


def _glibc():
    """The C library when it is glibc, else None (musl's mallopt is a stub)."""
    if not sys.platform.startswith('linux'):
        return None
    try:
        libc = ctypes.CDLL(None)
    except OSError:
        return None
    if not hasattr(libc, 'gnu_get_libc_version') or not hasattr(libc, 'mallopt'):
        return None
    libc.mallopt.argtypes = (ctypes.c_int, ctypes.c_int)
    libc.mallopt.restype = ctypes.c_int
    return libc


def _user_set():
    return any(k in os.environ for k in _USER_ENV) \
        or 'glibc.malloc.' in os.environ.get('GLIBC_TUNABLES', '')


def _hold(mmap_threshold, trim_threshold, mode):
    """Set both thresholds (which switches glibc's adjustment off); sets and
    returns `STATUS`."""
    global STATUS
    if _user_set():
        STATUS = 'user'
        return STATUS
    libc = _glibc()
    if libc is None:
        STATUS = 'not glibc'
    elif libc.mallopt(M_MMAP_THRESHOLD, mmap_threshold) \
            and libc.mallopt(M_TRIM_THRESHOLD, trim_threshold):
        STATUS = mode
    else:
        STATUS = 'refused'
    return STATUS


def pin():
    """PINNED: the heap keeps large arrays; once a process (also after
    `fix()`); returns `STATUS`."""
    if STATUS in ('dynamic', 'fixed'):
        return _hold(MMAP_THRESHOLD, TRIM_THRESHOLD, 'pinned')
    return STATUS


def fix():
    """FIXED: both thresholds held (4 MB, 8 MB); only from 'dynamic' (it
    never undoes a pin); returns `STATUS`."""
    if STATUS == 'dynamic':
        return _hold(FIXED_MMAP_THRESHOLD, FIXED_TRIM_THRESHOLD, 'fixed')
    return STATUS


if ENABLED:
    pin()
elif not DYNAMIC:
    fix()
