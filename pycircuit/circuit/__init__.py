## THE ALLOCATOR'S MODE: glibc's malloc thresholds are held before anything
## allocates an array -- at 4 MB by default, at 32 MB with env
## `PYCIRCUIT_MALLOC_PIN=1` (the timing harnesses), left to glibc with
## `PYCIRCUIT_MALLOC_DYNAMIC=1` -- so a process's speed and peak do not depend
## on its allocation history (`_malloc`; roadmap 158, 370).
from . import _malloc  # noqa: F401 (imported for its effect)
from .circuit import *
from .elements import *
from .analysis import *
from .dcanalysis import *
from .symbolicdc import *
from .analysis_ss import *
from .nportanalysis import *
## STAGE 10.  `Transient` and `PSS` were the only analyses not reachable from the
## package root: `DC`, `DCSweep`, `AC` and `Noise` all arrive through the
## star-imports above, so `from pycircuit.circuit import Transient` -- the import
## every transient example and every doc page uses -- raised ImportError while its
## neighbours worked.
##
## Imported by name rather than with a star, because `transient.py` and
## `shooting.py` both do `from pycircuit.circuit.analysis import *` themselves,
## so a star here would re-export their transitive imports and make the package
## namespace depend on what those modules happen to pull in.
from .transient import Transient
from .shooting import PSS

from .toolkit import numeric, sparse_numeric, symbolic, symbolic_poly
## THE THREADS the C runs a call's device kernels and limiters on
## (`_tran_core.set_threads`: four by default, or half the CPUs where fewer)
from ._tran_core import get_threads as get_threads, set_threads as set_threads

## SCIPY'S OPENBLAS MAPPED NOW, by its path, scipy not imported (`_cbuild.openblas`):
## the C Newton's chord runs its LAPACK, and the library first mapped mid-solve
## started 23 threads whose start-up spin competed with the solve's own (~0.1 s
## a run, 2026-11-04).  Mapped here (1.4 ms) its threads start over the start-up,
## as `import scipy.linalg` -- 0.1 s more -- started them before.
from . import _cbuild as _cb
try:
    _cb.openblas('scipy')
except (ImportError, OSError):            # pragma: no cover -- no scipy wheel
    pass

## THE START-UP'S OBJECTS FROZEN, OPT-IN (`_freeze`): `freeze_imports()`, or
## `PYCIRCUIT_GC_FREEZE=1` at the end of this import and of the device
## library's -- a setting of the whole process, off unless asked.
from ._freeze import freeze_imports as freeze_imports, freeze_if_asked as _freeze_if_asked
_freeze_if_asked()
