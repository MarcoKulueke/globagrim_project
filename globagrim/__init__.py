import os

# Numba's OpenMP threading layer otherwise prints a deprecation notice
# ("OMP: Info #276: omp_set_nested routine deprecated") on first use, which
# is noise for users of the model; set KMP_WARNINGS yourself to override.
os.environ.setdefault("KMP_WARNINGS", "0")


def _usable_cpus():
    """Number of CPUs this process may actually use.

    os.cpu_count() reports every CPU of the machine, but a container (such
    as a Binder or JupyterHub session) is often limited to a few of them,
    either by CPU affinity or by a cgroup CPU quota. Starting one thread per
    reported CPU then makes the threads compete for the few allowed ones,
    which slows the model down considerably.
    """
    try:
        n = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):  # not available on macOS / Windows
        n = os.cpu_count() or 1
    quota = None
    try:  # cgroup v2: "<quota> <period>" or "max <period>"
        with open("/sys/fs/cgroup/cpu.max") as f:
            q, p = f.read().split()[:2]
        if q != "max":
            quota = int(q) / int(p)
    except (OSError, ValueError):
        try:  # cgroup v1
            with open("/sys/fs/cgroup/cpu/cpu.cfs_quota_us") as f:
                q = int(f.read())
            with open("/sys/fs/cgroup/cpu/cpu.cfs_period_us") as f:
                p = int(f.read())
            if q > 0:
                quota = q / p
        except (OSError, ValueError):
            pass
    if quota is not None:
        n = min(n, max(1, int(quota)))
    return max(1, n)


# Use only as many threads as there are usable CPUs, unless the user chose a
# number with the NUMBA_NUM_THREADS environment variable. Setting it before
# numba is imported also keeps numba from starting surplus threads.
if "NUMBA_NUM_THREADS" not in os.environ:
    _n = _usable_cpus()
    if _n < (os.cpu_count() or 1):
        os.environ["NUMBA_NUM_THREADS"] = str(_n)
    import numba  # noqa: E402

    # numba may already have been imported (and read the variable) earlier
    numba.set_num_threads(min(_n, numba.config.NUMBA_NUM_THREADS))

from importlib.metadata import PackageNotFoundError, version  # noqa: E402

try:
    __version__ = version("globagrim")
except PackageNotFoundError:  # running from a source tree that isn't installed
    __version__ = "unknown"

from . import model  # noqa: E402
