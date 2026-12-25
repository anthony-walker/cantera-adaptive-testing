"""Pin the numerical libraries to a single thread.

Every headline number in this package is a *ratio* of two wall-clock times, and
only one side of that ratio is threaded. Cantera here is compiled with
``CT_SUNDIALS_USE_LAPACK 1`` and links the conda-forge OpenBLAS, so the
direct/dense baseline factorizes through multithreaded LAPACK while the
preconditioned path (Eigen ``IncompleteLUT``) is single threaded throughout.
Left unpinned on a 14 core machine that measured as::

    dense 0.191 s / precon 0.047 s -> speed-up 4.05      (14 BLAS threads)
    dense 0.256 s / precon 0.047 s -> speed-up 5.41      (1 BLAS thread)

The preconditioned side does not move at all; the dense side gets 34% faster.
So the thread count silently rescales the result, and it does so by an amount
that depends on the core count of whatever machine happened to run the campaign
and on what else was running at the time. Neither is a property of the method
being measured, so we pin to one thread and report what we actually got.

Two layers, because either one alone has a hole:

1. Environment variables, set at import. BLAS libraries read these once, when
   the shared object is loaded, so this only works if we get there before
   ``numpy``/``cantera``.

   Do not trim this list by guessing which variable "should" apply -- which one
   binds depends on how the library was *built*, and the obvious guess is wrong
   here. This OpenBLAS reports ``USE_OPENMP`` (``openblas_get_parallel() == 2``),
   so it takes its thread count from ``OMP_NUM_THREADS`` and **ignores
   ``OPENBLAS_NUM_THREADS`` entirely** -- measured: with only
   ``OPENBLAS_NUM_THREADS=1`` set, ``openblas_get_num_threads()`` still returns
   14. A pthreads build of the same version would behave the opposite way. The
   Apple case is a third variant again: Accelerate reads only
   ``VECLIB_MAXIMUM_THREADS`` and ignores ``OMP_NUM_THREADS``. Setting all of
   them costs nothing and is the only portable answer.
2. ``threadpoolctl``, applied to already-loaded libraries. Some drivers import
   ``numpy`` before this package, and numpy and Cantera share one
   ``libopenblas.0.dylib`` in this environment, so by then the env vars are too
   late. This layer calls ``openblas_set_num_threads`` and friends directly and
   does not care about load order.

Set ``SC_NUM_THREADS`` to override (``SC_NUM_THREADS=0`` disables pinning
entirely, for a deliberate threading experiment).
"""
import os

#: environment variables read by the BLAS/OpenMP runtimes we could plausibly
#: link, on this machine or on the cluster
_THREAD_VARS = (
    "OMP_NUM_THREADS",           # OpenMP; the one that binds on this build
    "OPENBLAS_NUM_THREADS",      # OpenBLAS pthreads builds; a no-op here
    "MKL_NUM_THREADS",           # Intel MKL
    "VECLIB_MAXIMUM_THREADS",    # Apple Accelerate -- ignores OMP_NUM_THREADS
    "BLIS_NUM_THREADS",          # BLIS
    "NUMEXPR_NUM_THREADS",       # numexpr, via pandas
)

#: held at module scope on purpose: threadpoolctl restores the original limits
#: when the controller is used as a context manager, and we want these to stick
#: for the life of the process
_controller = None


def _requested():
    """Thread count to pin to; 0 means "leave the machine alone"."""
    try:
        return max(0, int(os.environ.get("SC_NUM_THREADS", "1")))
    except ValueError:
        return 1


def set_thread_env(n=None):
    """Set the thread-count environment variables. Must run before numpy/cantera.

    Uses assignment rather than setdefault so that a stale value inherited from
    a parent shell cannot quietly un-pin a run.
    """
    n = _requested() if n is None else n
    if n == 0:
        return
    for var in _THREAD_VARS:
        os.environ[var] = str(n)


def limit_loaded_libraries(n=None):
    """Re-limit BLAS/OpenMP runtimes that are already loaded.

    Returns True if the limits were applied. Silently returns False when
    threadpoolctl is unavailable -- the env vars above are still in force, and
    a hard failure here would break plotting-only scripts that never integrate.
    """
    global _controller
    n = _requested() if n is None else n
    if n == 0:
        return False
    try:
        import threadpoolctl
    except ImportError:
        return False
    _controller = threadpoolctl.threadpool_limits(limits=n)
    return True


def thread_report():
    """Actual thread count per loaded runtime, for recording alongside results.

    A claim that a benchmark was single threaded is worth exactly as much as the
    evidence stored next to it, so this goes into the run's YAML rather than
    into a comment.
    """
    report = {"requested": _requested(),
              "env": {v: os.environ.get(v) for v in _THREAD_VARS}}
    try:
        import threadpoolctl
        report["pools"] = {
            f"{p['user_api']}:{os.path.basename(p['filepath'])}": p["num_threads"]
            for p in threadpoolctl.threadpool_info()}
    except Exception as err:                      # pragma: no cover
        report["pools"] = f"unavailable: {err}"
    # recorded, not just checked: a run that escaped pinning must be findable
    # afterwards by grepping the results, not only by whoever watched the log
    offenders = verify()
    if offenders:
        report["UNPINNED"] = offenders
    return report


def verify(strict=False):
    """Check that nothing is running multithreaded. Returns a list of offenders."""
    n = _requested()
    if n == 0:
        return []
    offenders = []
    try:
        import threadpoolctl
        for pool in threadpoolctl.threadpool_info():
            if pool["num_threads"] > n:
                offenders.append(
                    f"{pool['user_api']} ({os.path.basename(pool['filepath'])}) "
                    f"is using {pool['num_threads']} threads, expected {n}")
    except ImportError:
        offenders.append("threadpoolctl is not installed; thread count is unverified")
    if offenders and strict:
        raise RuntimeError("thread pinning failed:\n  " + "\n  ".join(offenders))
    return offenders


# applied at import; see the module docstring for why both layers are needed
set_thread_env()
limit_loaded_libraries()
