"""SLURM array-task runner: maps (campaign, task_id) onto the existing
surf-journal drivers, reusing their own resume logic so a re-submitted array
skips completed work.

Task partitioning preserves timing comparability: every quantity the paper
reports as a ratio (speed-up, response factor, cost-per-step) pairs runs that
this mapping keeps inside a single task, i.e. on a single node.

    python run_task.py list                    # show every campaign and task
    python run_task.py <campaign> <task_id>    # run one task (0-based)

Campaigns (tasks):
    perf (15)  perf_nosurf (1)  approx (1)  connector (1)
    egr_md (18)  egr_butane (8)  egr_isooctane (8)  egr_decane (8)
    param (90)  sweep (1)  lightoff (3)
"""
import os
import sys
import subprocess

# Pin numerics to one thread BEFORE numpy/cantera import: the paper's claims
# are timing ratios, and letting BLAS grab a nondeterministic number of cores
# in the dense baselines would bias them, not just add noise. The canonical
# list and the runtime (threadpoolctl) enforcement live in
# cantera_adaptive_testing.pinning, which this package's __init__ applies; the
# duplicate here is deliberate, so the variables are in the environment of every
# subprocess this runner spawns, not just of runs that import the package.
# setdefault is avoided: a value inherited from the submitting shell must not
# be able to quietly un-pin the job.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = os.environ.get("SC_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
WORKDIR = os.path.dirname(HERE)          # scripts/surf-journal
os.chdir(WORKDIR)
sys.path.insert(0, WORKDIR)

NRUNS = int(os.environ.get("SC_NRUNS", "5"))

EGR_MODELS = {
    "egr_md": (None, [1, 2, 3, 4, 5, 6, 7, 8, 9]),
    "egr_butane": ("Butane:PlatinumSmall", [1, 2, 3, 4]),
    "egr_isooctane": ("IsoOctane:PlatinumSmall", [1, 2, 3, 4]),
    "egr_decane": ("Decane1468:PlatinumSmall", [1, 2, 3, 4]),
}
EGR_RATIOS = [0.20, 0.0]
ALL_LEVELS = ["mass", "exclude", "flow", "flow-comp", "flow-comp-pcomp"]


def _egr_tasks(campaign):
    """(egr, N) grid for a connector_egr campaign, stable task ordering."""
    _, stages = EGR_MODELS[campaign]
    return [(egr, n) for egr in EGR_RATIOS for n in stages]


def _egr_labels(campaign, n):
    if campaign == "egr_md":
        # full four-level ablation exists at N<=2 on the big mechanism; the
        # baselines (mass + exclude) carry the N-scaling to 9
        return ALL_LEVELS if n <= 2 else ["mass", "exclude"]
    return ALL_LEVELS


def run_egr(campaign, tid):
    model_spec, _ = EGR_MODELS[campaign]
    if model_spec:
        os.environ["CONNECTOR_EGR_MODEL"] = model_spec
    else:
        os.environ.pop("CONNECTOR_EGR_MODEL", None)
    import connector_egr as ce
    # lift the laptop-era 22 GB RSS ceiling to what this node actually has
    mem_mb = os.environ.get("SLURM_MEM_PER_NODE")
    if mem_mb:
        ce.RSS_LIMIT_GB = max(ce.RSS_LIMIT_GB, int(mem_mb) / 1024.0 - 4.0)
    egr, n = _egr_tasks(campaign)[tid]
    labels = _egr_labels(campaign, n)
    cells = [c for c in ce._cells(stages=[n], labels=labels)
             if abs(float(c[3]) - egr) < 1e-9]
    print(f"[{campaign}:{tid}] egr={egr} N={n} labels={labels} "
          f"-> {len(cells)} cells x {NRUNS} runs")
    ce._run_cells(cells, NRUNS, ce._scan_counts(), f"slurm-{campaign}-{tid}")


def run_param(tid):
    import param_ctdev as pc
    ics = [(T, phi) for T in pc.T_VALS for phi in pc.PHI_VALS]
    T, phi = ics[tid]
    endtime = pc.build_endtimes()[(T, phi)]
    counts = pc._scan_counts()
    print(f"[param:{tid}] T={T} phi={phi} endtime={endtime:.3g}s")
    for variant in pc.VARIANTS:
        key = (pc._prefix(T, phi), pc._token(variant))
        need = NRUNS - counts.get(key, 0)
        for _ in range(max(0, need)):
            out = subprocess.run(
                [sys.executable, os.path.join(WORKDIR, "param_ctdev.py"),
                 "run_one", str(T), str(phi), variant, repr(endtime)],
                capture_output=True, text=True)
            if out.returncode != 0 or "DONE" not in out.stdout:
                print(f"  FAILED {variant} rc={out.returncode}: {out.stderr[-300:]}")
            else:
                print(f"  ok {variant}")


LIGHTOFF = [
    # N steps sample wall_u mdot vstage acat egr out_prefix ignite_T margin mode
    ["10", "100000", "100", "0.0", "4.0", "0.1", "0.2", "0.20",
     "biodiesel_egr_data/N10_egr20_full", "1500.0", "0.003", "precon"],
    ["10", "100000", "100", "0.0", "4.0", "0.1", "0.2", "0.0",
     "biodiesel_egr_data/N10_egr0_full", "1500.0", "0.003", "precon"],
    # the dense run has no practical end; its SLURM walltime is the budget,
    # exactly as the paper's own 33 h "limit of our patience" run
    ["10", "100000", "100", "0.0", "4.0", "0.1", "0.2", "0.20",
     "biodiesel_egr_data/N10_egr20_mass", "1500.0", "0.003", "mass"],
]


def dispatch(campaign, tid):
    if campaign == "perf":
        import perf_ctdev
        model = perf_ctdev.MODELS[tid]
        print(f"[perf:{tid}] {model}")
        perf_ctdev.run(NRUNS, models=[model])
    elif campaign == "perf_nosurf":
        import perf_ctdev_nosurf
        perf_ctdev_nosurf.run(NRUNS)
    elif campaign == "approx":
        import approx_ctdev
        approx_ctdev.run(NRUNS)
    elif campaign == "connector":
        import connector
        connector.run_production(NRUNS)
    elif campaign in EGR_MODELS:
        run_egr(campaign, tid)
    elif campaign == "param":
        run_param(tid)
    elif campaign == "sweep":
        subprocess.run([sys.executable,
                        os.path.join(WORKDIR, "biodiesel_egr.py"), "sweep"],
                       check=True)
    elif campaign == "lightoff":
        os.makedirs("biodiesel_egr_data", exist_ok=True)
        args = LIGHTOFF[tid]
        prefix = args[8]
        # trajectory_autostop has no internal resume; guard against re-burning
        # completed runs (final json for precon; any partial for the dense run,
        # whose walltime budget IS the experiment and must not silently reset)
        done = prefix + ("_partial.json" if args[11] == "mass" else "_final.json")
        if os.path.exists(done):
            print(f"[lightoff:{tid}] SKIP: {done} already exists "
                  f"(delete it to force a rerun)")
            return
        subprocess.run([sys.executable,
                        os.path.join(WORKDIR, "trajectory_autostop.py"), *args],
                       check=True)
    else:
        raise SystemExit(f"unknown campaign {campaign}: "
                         f"one of {sorted(TASK_COUNTS)}")


TASK_COUNTS = {
    "perf": 15, "perf_nosurf": 1, "approx": 1, "connector": 1,
    "egr_md": 18, "egr_butane": 8, "egr_isooctane": 8, "egr_decane": 8,
    "param": 90, "sweep": 1, "lightoff": 3,
}


def list_tasks():
    for c, n in TASK_COUNTS.items():
        print(f"{c:15} {n:3} tasks")
        if c in EGR_MODELS:
            for i, (egr, N) in enumerate(_egr_tasks(c)):
                print(f"    {i:3}: egr={egr} N={N} labels={_egr_labels(c, N)}")


if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] == "list":
        list_tasks()
    elif len(sys.argv) >= 3:
        campaign, tid = sys.argv[1], int(sys.argv[2])
        if campaign not in TASK_COUNTS:
            raise SystemExit(f"unknown campaign {campaign}: one of {sorted(TASK_COUNTS)}")
        if tid >= TASK_COUNTS[campaign]:
            raise SystemExit(f"{campaign} has {TASK_COUNTS[campaign]} tasks; got {tid}")
        dispatch(campaign, tid)
    else:
        print(__doc__)
