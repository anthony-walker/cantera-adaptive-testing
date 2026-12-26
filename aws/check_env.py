"""Verify the solver build, thread pinning and machine before spending hours."""
import os
import sys

kind = "surf"
errors, warnings = [], []

import cantera as ct
import threadpoolctl

print("cantera", ct.__version__, getattr(ct, "__git_commit__", "?"))
if not ct.__version__.startswith("4."):
    errors.append(f"Cantera {ct.__version__} found; these scripts need 4.0")
else:
    # Test for the ILUT fill-factor fix itself, so any branch that has it passes:
    # without it the default fill factor is never set to half the system size.
    _gas = ct.Solution("h2o2.yaml")
    _net = ct.ReactorNet([ct.IdealGasMoleReactor(_gas)])
    _net.preconditioner = _precon = ct.AdaptivePreconditioner()
    _net.initialize()
    _fill = _precon.ilut_fill_factor
    if _fill != _net.n_vars // 2:
        errors.append(f"this Cantera lacks the ILUT fill-factor fix (fill factor {_fill}, "
                      f"expected {_net.n_vars // 2})")

pools = threadpoolctl.threadpool_info()
for p in pools:
    print("threads:", p["user_api"], p["internal_api"], p.get("version"),
          p.get("architecture"), p["num_threads"])
    if p["num_threads"] != 1:
        errors.append(f"{p['internal_api']} is using {p['num_threads']} threads")
if not any(p["internal_api"] == "openblas" for p in pools):
    errors.append("OpenBLAS is not loaded")

if sys.platform.startswith("linux"):
    # without LAPACK, SUNDIALS uses its slow built-in dense solver and the
    # direct-solver timings would not be comparable
    import glob
    import subprocess
    libs = "".join(subprocess.run(["ldd", f], capture_output=True, text=True).stdout
                   for f in glob.glob(os.path.join(os.path.dirname(ct.__file__), "*.so")))
    if not any(x in libs for x in ("openblas", "lapack", "mkl")):
        errors.append("Cantera is not linked to OpenBLAS/LAPACK")

if kind == "surf":
    from cantera_adaptive_testing import pinning
    errors += pinning.verify()
else:
    import cac.combustor  # noqa: F401
    import h5py, rdkit, sklearn  # noqa: F401,E401
    gas = ct.Solution("h2o2.yaml")
    arr = ct.SolutionArray(gas, extra=["time"])
    arr.append(gas.state, time=0.0)
    arr.save("/tmp/cac-h5-check.hdf5", overwrite=True, name="thermo")
    h5py.File("/tmp/cac-h5-check.hdf5").close()

if sys.platform.startswith("linux"):
    mem = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1024**3
    try:
        itype = open("/sys/devices/virtual/dmi/id/product_name").read().strip()
    except OSError:
        itype = "?"
    print(f"machine: {itype}, {os.cpu_count()} vCPU, {mem:.0f} GiB")
    if itype.startswith("t") and itype[1:2].isdigit() or "-flex" in itype:
        errors.append(f"{itype} throttles its CPU; use a non-burstable, non-flex type")
    if kind == "surf" and mem < 60:
        errors.append(f"{mem:.0f} GiB is too small for the 10-reactor dense cases; need 64")

for w in warnings:
    print("WARNING:", w)
for e in errors:
    print("ERROR:", e)
print("check:", "FAILED" if errors else "OK")
sys.exit(bool(errors))
