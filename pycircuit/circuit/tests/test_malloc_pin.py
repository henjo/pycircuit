"""The allocator's mode (`_malloc`): fixed by default, pinned on request,
glibc's own on request, a threshold the user set winning over all three.

Each case is a fresh process: the thresholds are a process's, set when
`pycircuit.circuit` is imported (`PYCIRCUIT_MALLOC_PIN=1`,
`PYCIRCUIT_MALLOC_DYNAMIC=1`, neither) or by `pin()` / `fix()`.  What a mode
does is read from glibc's own count of mmap'ed chunks (`mallinfo2().hblks`)
and its heap's size (`arena`):

* BIG: a 24 MB array is mapped (1) or comes from the heap (0) -- pinned,
  the heap; else mapped (unless glibc's history has already raised the
  threshold, which only the dynamic mode allows).
* MID: after that array is freed, an 8 MB array -- glibc's dynamic rule
  has raised the threshold past it (heap, 0); held at 4 MB it is mapped
  (1).
* SMALL: then a 1 MB array -- under the 4 MB held, the heap (0); under a
  threshold of 128 KB, mapped (1).
* TRIMMED: 32 MB freed at the heap's top (500 blocks of 65 KB, each under
  every threshold) is handed back to the OS at once only with the trim
  threshold held under it (8 MB; dynamic, it is twice the 24 MB).  The
  pointers' list is made first and the collector run first and held off,
  so that nothing of the probe's own sits above the blocks (a collection
  inside the loop left a block there).
"""
import ctypes
import os
import subprocess
import sys

import pytest

from pycircuit.circuit import _malloc

pytestmark = pytest.mark.skipif(
    _malloc._glibc() is None or not hasattr(ctypes.CDLL(None), 'mallinfo2'),
    reason='glibc >= 2.33 only')

_PROBE = '''
import ctypes, gc, sys
from pycircuit.circuit import _malloc
import numpy as np
class MI2(ctypes.Structure):
    _fields_ = [(n, ctypes.c_size_t) for n in (
        'arena', 'ordblks', 'smblks', 'hblks', 'hblkhd', 'usmblks', 'fsmblks',
        'uordblks', 'fordblks', 'keepcost')]
libc = ctypes.CDLL(None)
libc.mallinfo2.restype = MI2
libc.malloc.restype = ctypes.c_void_p
libc.malloc.argtypes = (ctypes.c_size_t,)
libc.free.argtypes = (ctypes.c_void_p,)
if sys.argv[1:] == ['pin']:
    _malloc.pin()
if sys.argv[1:] == ['fix']:
    _malloc.fix()
mi = libc.mallinfo2
h0 = mi().hblks
a = np.empty(3 << 20)
big = mi().hblks - h0
del a
h1 = mi().hblks
c = np.empty(1 << 20)
mid = mi().hblks - h1
del c
h2 = mi().hblks
e = np.empty(1 << 17)
small = mi().hblks - h2
del e
gc.collect()
gc.disable()
blocks = [0] * 500
for k in range(500):
    blocks[k] = libc.malloc(65 << 10)
top = mi().arena
for p in reversed(blocks):
    libc.free(p)
trimmed = int(top - mi().arena > 16 << 20)
print(_malloc.STATUS, big, mid, small, trimmed, sep='|')
'''

_OURS = ('PYCIRCUIT_MALLOC_PIN', 'PYCIRCUIT_MALLOC_DYNAMIC',
         'GLIBC_TUNABLES') + _malloc._USER_ENV


def _probe(*args, **env):
    base = {k: v for k, v in os.environ.items() if k not in _OURS}
    out = subprocess.run([sys.executable, '-c', _PROBE, *args],
                         capture_output=True, text=True,
                         env=dict(base, **env), timeout=600, check=False)
    assert out.returncode == 0, out.stderr[-2000:]
    status, *counts = out.stdout.strip().split('|')
    return (status, *map(int, counts))


def test_held_at_4_mb_by_default():
    assert _probe() == ('fixed', 1, 1, 0, 1)
    assert _probe(PYCIRCUIT_MALLOC_PIN='0', PYCIRCUIT_MALLOC_DYNAMIC='0') \
        == ('fixed', 1, 1, 0, 1)


def test_glibcs_own_adjustment_on_request():
    status, _big, mid, small, _trimmed = _probe(PYCIRCUIT_MALLOC_DYNAMIC='1')
    assert (status, mid, small) == ('dynamic', 0, 0)


def test_fix_from_the_dynamic_mode():
    assert _probe('fix', PYCIRCUIT_MALLOC_DYNAMIC='1') == ('fixed', 1, 1, 0, 1)


def test_a_24_mb_array_lives_in_the_heap_once_pinned():
    assert _probe(PYCIRCUIT_MALLOC_PIN='1') == ('pinned', 0, 0, 0, 0)
    assert _probe(PYCIRCUIT_MALLOC_PIN='1', PYCIRCUIT_MALLOC_DYNAMIC='1') \
        == ('pinned', 0, 0, 0, 0)
    assert _probe('pin') == ('pinned', 0, 0, 0, 0)


def test_fix_never_undoes_a_pin():
    assert _probe('fix', PYCIRCUIT_MALLOC_PIN='1') == ('pinned', 0, 0, 0, 0)


def test_a_threshold_the_user_set_wins():
    assert _probe(MALLOC_MMAP_THRESHOLD_='131072')[:4] == ('user', 1, 1, 1)
    assert _probe(PYCIRCUIT_MALLOC_PIN='1',
                  MALLOC_MMAP_THRESHOLD_='131072')[:4] == ('user', 1, 1, 1)
    assert _probe('pin', GLIBC_TUNABLES='glibc.malloc.mmap_threshold=131072'
                  )[:4] == ('user', 1, 1, 1)
