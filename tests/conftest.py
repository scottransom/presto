"""pytest configuration shared by the tests in this directory."""

import os
import shutil
import subprocess
import sys

# In the sanitizer CI job, ASan's runtime is preloaded (LD_PRELOAD) because the Python
# interpreter is not instrumented but the SWIG module's libpresto is.  This process
# already has it loaded, so drop it from the environment that child processes inherit.
# The PRESTO executables are instrumented and need no preload, and forcing ASan into
# uninstrumented programs that they start (e.g. tempo2, via prepfold -timing) can make
# them hang.
_preload = os.environ.get("LD_PRELOAD", "")
if "libasan" in _preload:
    _rest = " ".join(p for p in _preload.replace(":", " ").split() if "libasan" not in p)
    if _rest:
        os.environ["LD_PRELOAD"] = _rest
    else:
        del os.environ["LD_PRELOAD"]

    # Python scripts (e.g. get_TOAs.py) do need it, to load the SWIG module.
    _popen_init = subprocess.Popen.__init__

    def _popen_init_asan(self, args, *pargs, **kwargs):
        prog = str(args[0]) if isinstance(args, (list, tuple)) else ""
        if prog == sys.executable or (shutil.which(prog) or "").endswith(".py"):
            kwargs["env"] = {**(kwargs.get("env") or os.environ), "LD_PRELOAD": _preload}
        _popen_init(self, args, *pargs, **kwargs)

    subprocess.Popen.__init__ = _popen_init_asan
