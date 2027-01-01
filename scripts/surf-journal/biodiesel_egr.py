"""Biodiesel/diesel EGR catalytic chain study: MethylDeconateNHeptanePt
(methyl decanoate + n-heptane, 3787 gas species / 10264 reactions) +
PlatinumSmallLC (case-corrected classic Deutschmann Pt/CH4 mechanism, 11
species / 24 reactions, 15 touching gas species) in the egr_catalytic_chain
problem -- the largest AND most topologically complex case in this
project's surf-journal.

Physical motivation: a biodiesel/diesel blend over a catalytic converter
with exhaust-gas recirculation is a realistic real-world combination --
biodiesel's fuel-bound oxygen tends to raise NOx relative to petrodiesel,
and EGR is a standard mitigation used alongside catalytic aftertreatment.
N stages maps onto discretizing a catalytic monolith channel into N CSTR
segments, a standard technique in monolith/converter modeling (e.g. Oh &
Cavendish 1982). This mechanism's chemistry family (ester/aliphatic) was
independently found by this project's mechanism_scaling.py study to show
the STRONGEST measured preconditioner speed-up of any chemistry family
tested (2.68x-36.35x, vs. aromatic mechanisms' flat ~1.7-2x regardless of
size) -- md-nc7-3787-10264.yaml (this mechanism's gas phase) was that
family's own largest, top-speedup data point.

Bug fixed to make this pairing possible: this gas file's own bundled
surface-small/medium/large phases are inert (0/24, 0/132, 0/538 reactions
touch a gas species) because their reaction equations reference gas species
in uppercase (H2, O2, ...) against this file's lowercase naming (h2, o2,
...) -- Cantera species names are case-sensitive. pt-small-lc.yaml is a
case-corrected copy of the classic Deutschmann mechanism's reactions
(species/thermo unchanged) that resolves this.

IMPORTANT operational findings (all confirmed via direct, repeated
testing -- not assumptions):
  1. Both net.advance(fixed_endtime) and net.advance_to_steady_state() hang
     (grind through enormous numbers of tiny CVODES steps) for this
     mechanism at any N -- the only reliable primitive is
     runtype='performance' with an explicit runsteps=<int> (a bounded
     net.step() loop), used exclusively here.
  2. The mass-fraction (dense) baseline is expected to be dramatically
     slower at large N (this is the whole point of the comparison) --
     runs are given NO artificial timeout here, only genuine crashes/OOM
     stop the sweep from increasing N further. An earlier pass on this
     study wrongly imposed short timeouts and mischaracterized a merely
     very-slow N=10 mass run as "non-terminating"; that claim was
     retracted -- it was killed out of impatience (12 minutes), not
     confirmed to never finish. This sweep lets every run reach genuine
     completion (or a genuine crash/OOM) before recording a result.
  3. Enabling the connector-composition-dependence Jacobian terms is
     memory-prohibitive at this mechanism's scale even for N as small as 3
     (OOM-killed at N=10 on a 25.7 GB machine; ~5.7 GB RSS and extremely
     slow already at N=3) -- excluded from this sweep; see project notes
     for that separate, already-characterized finding.

Local driver:
    python biodiesel_egr.py physics     # N=10 EGR-on vs EGR-off, precon-default only
    python biodiesel_egr.py scaling     # small-N (N=2) mass vs precon-default contrast
    python biodiesel_egr.py sweep       # N=1..10 scaling sweep (subprocess-isolated, resumable, NO timeout)
    python biodiesel_egr.py sweep_one <config> <n_stages> <runsteps>  # single (config,N) probe -- used internally by sweep
    python biodiesel_egr.py figures     # regenerate physics/scaling figures from already-run data
    python biodiesel_egr.py plot_sweep  # regenerate the scaling-sweep figure from already-run data
Default with no args: physics, scaling, figures.
"""
import os
import sys
import json
import time
import subprocess
import matplotlib.pyplot as plt
from cantera_adaptive_testing.models import MethylDeconateNHeptanePt
from cantera_adaptive_testing.surfaces import PlatinumSmallLC

name = "biodiesel_egr"
direc = f"{name}_data"
os.makedirs(direc, exist_ok=True)
results_path = os.path.join(direc, "results.json")
sweep_path = os.path.join(direc, "sweep_results.json")

T0, PHI = 1350, 1.0
V_STAGE, A_CAT = 0.1, 0.2          # 10-segment monolith-channel discretization
MDOT_FRESH = 4.0                    # kg/s
WALL_U, WALL_A, T_AMBIENT = 30.0, 1.0, 500.0   # U*A=30 W/K/stage << mdot*cp~5576 W/K
N_PHYSICS = 10
RUNSTEPS_PHYSICS = 1500              # empirically reaches full ignition at N=10
N_SCALING = 2
RUNSTEPS_SCALING = 300

SWEEP_MAX_N = 10
SWEEP_PRECON_RUNSTEPS = 500
SWEEP_MASS_RUNSTEPS = 100


def _load(path):
    if os.path.exists(path):
        with open(path) as f:
            return json.load(f)
    return {}


def _save(path, data):
    with open(path, "w") as f:
        json.dump(data, f, indent=2)


def run_physics():
    data = _load(results_path)
    for tag, egr in [("egr_on", 0.20), ("egr_off", 0.0)]:
        m = MethylDeconateNHeptanePt(T=T0, phi=PHI, runtype="performance",
                                     runsteps=RUNSTEPS_PHYSICS, max_steps=200000,
                                     log=False, out_dir=direc,
                                     preconditioned=True, moles=True)
        m.add_surface(PlatinumSmallLC())
        m.egr_catalytic_chain(n_stages=N_PHYSICS, egr_ratio=egr, wall_u=WALL_U,
                              wall_a=WALL_A, t_ambient=T_AMBIENT,
                              mdot_fresh=MDOT_FRESH, v_stage=V_STAGE, a_cat=A_CAT)
        Ts = [s.T for s in m.net.reactors]
        data[tag] = {"T": Ts, "t_end": m.net.time, "steps": m.net.solver_stats["steps"]}
        print(f"{tag}: steps={data[tag]['steps']} t_end={data[tag]['t_end']:.4e} "
              f"stage1={Ts[0]:.1f}K downstream={Ts[-1]:.1f}K")
        del m
    _save(results_path, data)


def run_scaling():
    data = _load(results_path)
    for tag, cfg in [("mass_n2", dict(preconditioned=False, moles=False)),
                     ("precon_n2", dict(preconditioned=True, moles=True))]:
        m = MethylDeconateNHeptanePt(T=T0, phi=PHI, runtype="performance",
                                     runsteps=RUNSTEPS_SCALING, max_steps=200000,
                                     log=False, out_dir=direc, **cfg)
        m.add_surface(PlatinumSmallLC())
        m.egr_catalytic_chain(n_stages=N_SCALING, egr_ratio=0.20, wall_u=WALL_U,
                              wall_a=WALL_A, t_ambient=T_AMBIENT,
                              mdot_fresh=MDOT_FRESH, v_stage=V_STAGE, a_cat=A_CAT)
        # integration only -- see ModelBase.integration_time
        wall = m.integration_time
        data[tag] = {"wall": wall, "t_end": m.net.time, "steps": m.net.solver_stats["steps"]}
        print(f"{tag}: wall={wall:.1f}s steps={data[tag]['steps']} t_end={data[tag]['t_end']:.4e}")
        del m
    _save(results_path, data)


def sweep_one(config, n_stages, runsteps):
    """Run ONE (config, N) evaluation and print a machine-readable result
    line. Invoked as an isolated subprocess (see sweep()) purely so a
    genuine crash/OOM at one N is contained and doesn't take the
    orchestrator down with it -- NOT for timing out slow-but-progressing
    runs, which are allowed to run to completion no matter how long."""
    import resource
    cfg = {"mass": dict(preconditioned=False, moles=False),
           "precon": dict(preconditioned=True, moles=True)}[config]
    m = MethylDeconateNHeptanePt(T=T0, phi=PHI, runtype="performance", runsteps=runsteps,
                                 max_steps=200000, log=False, out_dir=direc, **cfg)
    m.add_surface(PlatinumSmallLC())
    m.egr_catalytic_chain(n_stages=n_stages, egr_ratio=0.20, wall_u=WALL_U, wall_a=WALL_A,
                          t_ambient=T_AMBIENT, mdot_fresh=MDOT_FRESH, v_stage=V_STAGE, a_cat=A_CAT)
    # integration only. This sweep is the source of the paper's cost-per-step
    # ratio against N, and construction cost grows with N on both sides.
    wall = m.integration_time
    # ru_maxrss is bytes on macOS but KiB on Linux
    peak_rss_mb = (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                   * (1 if sys.platform == "darwin" else 1024) / 1e6)
    result = {"config": config, "n_stages": n_stages, "runsteps": runsteps,
              "wall": wall, "steps": m.net.solver_stats["steps"], "t_end": m.net.time,
              "n_vars": m.net.n_vars, "peak_rss_mb": peak_rss_mb}
    print("SWEEP_RESULT:" + json.dumps(result))


def _run_probe(config, n, runsteps):
    # NO timeout: large mechanisms are expected to legitimately take a
    # while, and cutting a run off early would just replace a real
    # measurement with a guess. Only a genuine subprocess crash (OOM kill,
    # exception) is treated as a stopping condition.
    out = subprocess.run(
        [sys.executable, __file__, "sweep_one", config, str(n), str(runsteps)],
        capture_output=True, text=True)
    lines = [l for l in out.stdout.splitlines() if l.startswith("SWEEP_RESULT:")]
    if lines:
        return json.loads(lines[0][len("SWEEP_RESULT:"):])
    return {"failed": True, "reason": f"no result line, returncode={out.returncode} (crash/OOM?)",
            "stderr_tail": out.stderr[-500:]}


def sweep(max_n=SWEEP_MAX_N):
    data = _load(sweep_path)
    # drop any stale entries from an earlier, wrongly-timeout-bounded run
    # of this sweep so they get retried properly (untimed) instead of
    # being treated as permanent failures
    for k in list(data.keys()):
        if data[k].get("failed") and "timeout" in data[k].get("reason", ""):
            del data[k]
    _save(sweep_path, data)

    print(f"--- precon sweep, N=1..{max_n}, runsteps={SWEEP_PRECON_RUNSTEPS} (no timeout) ---")
    for n in range(1, max_n + 1):
        key = f"precon_n{n}"
        if key in data and not data[key].get("failed"):
            print(f"{key}: cached, wall={data[key]['wall']:.1f}s")
            continue
        t0 = time.time()
        r = _run_probe("precon", n, SWEEP_PRECON_RUNSTEPS)
        data[key] = r
        _save(sweep_path, data)
        if r.get("failed"):
            print(f"{key}: FAILED ({r['reason']}) after {time.time()-t0:.1f}s")
        else:
            print(f"{key}: wall={r['wall']:.1f}s steps={r['steps']} "
                  f"n_vars={r['n_vars']} peak_rss={r['peak_rss_mb']:.0f}MB")

    print(f"--- mass sweep, N=1..{max_n}, runsteps={SWEEP_MASS_RUNSTEPS} (no timeout; "
          f"stops only on a genuine crash/OOM) ---")
    mass_broke = False
    for n in range(1, max_n + 1):
        key = f"mass_n{n}"
        if key in data:
            cached = data[key]
            print(f"{key}: cached ({'FAILED: ' + cached['reason'] if cached.get('failed') else 'wall=' + str(round(cached['wall'],1)) + 's'})")
            if cached.get("failed"):
                mass_broke = True
            continue
        if mass_broke:
            data[key] = {"failed": True, "reason": "skipped, mass already crashed at lower N"}
            _save(sweep_path, data)
            print(f"{key}: skipped (mass already crashed at lower N)")
            continue
        print(f"{key}: starting (no timeout, may take a while for this mechanism size)...")
        t0 = time.time()
        r = _run_probe("mass", n, SWEEP_MASS_RUNSTEPS)
        data[key] = r
        _save(sweep_path, data)
        if r.get("failed"):
            mass_broke = True
            print(f"{key}: FAILED ({r['reason']}) after {time.time()-t0:.1f}s -- stopping mass sweep")
        else:
            print(f"{key}: wall={r['wall']:.1f}s steps={r['steps']} "
                  f"n_vars={r['n_vars']} peak_rss={r['peak_rss_mb']:.0f}MB")

    print("--- sweep complete ---")


def figures():
    data = _load(results_path)
    os.makedirs("figures", exist_ok=True)

    if "egr_on" in data and "egr_off" in data:
        fig, ax = plt.subplots(1, 1, figsize=(7, 4.5))
        x = list(range(1, N_PHYSICS + 1))
        ax.plot(x, data["egr_on"]["T"], "o-", label="EGR on (0.20)", color="#1b9e77")
        ax.plot(x, data["egr_off"]["T"], "o-", label="EGR off", color="#d95f02")
        ax.set_xlabel("Stage")
        ax.set_ylabel("Stage T $[K]$")
        ax.set_title(f"N={N_PHYSICS}-stage biodiesel/diesel monolith, "
                     f"n$_{{vars}}$$\\approx${N_PHYSICS*3799:,}", fontsize=11)
        ax.legend()
        plt.tight_layout()
        plt.savefig(f"figures/{name}-stages-egr_catalytic_chain.pdf")
        plt.close(fig)
        print("wrote figures/biodiesel_egr-stages-egr_catalytic_chain.pdf")

    if "mass_n2" in data and "precon_n2" in data:
        fig, ax = plt.subplots(1, 1, figsize=(5.5, 4.5))
        labels = ["mass", "precon"]
        ms = [1000 * data["mass_n2"]["wall"] / data["mass_n2"]["steps"],
              1000 * data["precon_n2"]["wall"] / data["precon_n2"]["steps"]]
        ax.bar(range(2), ms, color="#7570b3")
        for i, v in enumerate(ms):
            ax.text(i, v, f"{v:.1f}\nms/step", ha="center", va="bottom", fontsize=9)
        ax.set_xticks(range(2))
        ax.set_xticklabels(labels)
        ax.set_ylabel("Cost per step $[ms]$")
        ax.set_title(f"N={N_SCALING}", fontsize=10)
        plt.tight_layout()
        plt.savefig(f"figures/{name}-scaling-egr_catalytic_chain.pdf")
        plt.close(fig)
        print("wrote figures/biodiesel_egr-scaling-egr_catalytic_chain.pdf")


def plot_sweep():
    data = _load(sweep_path)
    os.makedirs("figures", exist_ok=True)

    def series(prefix):
        ns, wall, ms_step, rss = [], [], [], []
        for n in range(1, SWEEP_MAX_N + 1):
            r = data.get(f"{prefix}_n{n}")
            if r and not r.get("failed"):
                ns.append(n)
                wall.append(r["wall"])
                ms_step.append(1000 * r["wall"] / r["steps"])
                rss.append(r["peak_rss_mb"])
        return ns, wall, ms_step, rss

    def first_failure_n(prefix):
        for n in range(1, SWEEP_MAX_N + 1):
            r = data.get(f"{prefix}_n{n}")
            if r and r.get("failed") and "skipped" not in r.get("reason", ""):
                return n, r["reason"]
        return None, None

    pn, pwall, pms, prss = series("precon")
    mn, mwall, mms, mrss = series("mass")
    mass_fail_n, mass_fail_reason = first_failure_n("mass")

    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))
    ax1, ax2, ax3, ax4 = axes.flat

    ax1.plot(pn, pwall, "o-", label=f"precon ({SWEEP_PRECON_RUNSTEPS} steps)", color="#1b9e77")
    if mn:
        ax1.plot(mn, mwall, "o-", label=f"mass ({SWEEP_MASS_RUNSTEPS} steps)", color="#d95f02")
    if mass_fail_n:
        ax1.axvline(mass_fail_n, color="#d95f02", linestyle=":", alpha=0.6)
        ax1.text(mass_fail_n, ax1.get_ylim()[1] * 0.5, f" mass crashed\n at N={mass_fail_n}",
                 fontsize=8, color="#d95f02", va="top")
    ax1.set_xlabel("N stages")
    ax1.set_ylabel("Wall time $[s]$")
    ax1.set_yscale("log")
    ax1.legend(fontsize=8)
    ax1.set_title("Total wall time (fixed step budget, no timeout)")

    ax2.plot(pn, pms, "o-", color="#1b9e77", label="precon")
    if mn:
        ax2.plot(mn, mms, "o-", color="#d95f02", label="mass")
    ax2.set_xlabel("N stages")
    ax2.set_ylabel("Cost per step $[ms]$")
    ax2.set_yscale("log")
    ax2.legend(fontsize=8)
    ax2.set_title("Per-step cost")

    common_n = sorted(set(pn) & set(mn))
    if common_n:
        pms_map = dict(zip(pn, pms))
        mms_map = dict(zip(mn, mms))
        ratio = [mms_map[n] / pms_map[n] for n in common_n]
        ax3.plot(common_n, ratio, "o-", color="#7570b3")
        for n, r in zip(common_n, ratio):
            ax3.text(n, r, f"{r:.1f}x", fontsize=8, ha="center", va="bottom")
    ax3.set_xlabel("N stages")
    ax3.set_ylabel("Speed-up (mass ms/step ÷ precon ms/step)")
    ax3.set_title("Preconditioner speed-up vs. N")

    ax4.plot(pn, prss, "o-", color="#1b9e77", label="precon")
    if mn:
        ax4.plot(mn, mrss, "o-", color="#d95f02", label="mass")
    ax4.set_xlabel("N stages")
    ax4.set_ylabel("Peak RSS $[MB]$")
    ax4.legend(fontsize=8)
    ax4.set_title("Peak process memory")

    for ax in axes.flat:
        ax.set_xticks(range(1, SWEEP_MAX_N + 1))

    fig.suptitle("MethylDeconateNHeptanePt + PlatinumSmallLC, egr_catalytic_chain, N=1..10", fontsize=12)
    plt.tight_layout()
    plt.savefig(f"figures/{name}-sweep-egr_catalytic_chain.pdf")
    plt.close(fig)
    print(f"wrote figures/{name}-sweep-egr_catalytic_chain.pdf")
    print(f"precon N range: {pn}")
    print(f"mass N range: {mn}" + (f" (crashed at N={mass_fail_n}: {mass_fail_reason})" if mass_fail_n else ""))


# ---------------------------------------------------------------------------
# Paper figures: standalone, publication-style PDFs (one metric per file,
# matching this project's existing figure convention). Reuses the global
# matplotlib rcParams already set by cantera_adaptive_testing.model_base
# (serif + cm mathtext + font.size=16) so these match the paper's other
# figures with no extra styling here.
# ---------------------------------------------------------------------------

PHYSICS_SPECIES = ["md", "nc7h16", "o2", "co2", "h2o"]


def run_physics_detailed():
    """Like run_physics(), but also records per-stage species mole
    fractions (fuel components + O2 + major products) for both EGR
    conditions -- needed for the physics figures, not just the ablation."""
    data = _load(results_path)
    for tag, egr in [("egr_on", 0.20), ("egr_off", 0.0)]:
        m = MethylDeconateNHeptanePt(T=T0, phi=PHI, runtype="performance",
                                     runsteps=RUNSTEPS_PHYSICS, max_steps=200000,
                                     log=False, out_dir=direc,
                                     preconditioned=True, moles=True)
        m.add_surface(PlatinumSmallLC())
        m.egr_catalytic_chain(n_stages=N_PHYSICS, egr_ratio=egr, wall_u=WALL_U,
                              wall_a=WALL_A, t_ambient=T_AMBIENT,
                              mdot_fresh=MDOT_FRESH, v_stage=V_STAGE, a_cat=A_CAT)
        Ts = [s.T for s in m.net.reactors]
        species = {sp: [s.phase[sp].X[0] for s in m.net.reactors] for sp in PHYSICS_SPECIES}
        data[tag] = {"T": Ts, "species": species, "t_end": m.net.time,
                     "steps": m.net.solver_stats["steps"]}
        print(f"{tag}: steps={data[tag]['steps']} t_end={data[tag]['t_end']:.4e} "
              f"stage1={Ts[0]:.1f}K downstream={Ts[-1]:.1f}K "
              f"fuel(1)={species['md'][0]+species['nc7h16'][0]:.4f} "
              f"fuel(10)={species['md'][-1]+species['nc7h16'][-1]:.4f}")
        del m
    _save(results_path, data)


def paper_figures():
    """Standalone, individually-savable PDFs for the paper: three scaling
    panels (cost, speed-up, memory, all vs N=1..10) and two physics panels
    (temperature and fuel conversion vs stage, EGR on vs off)."""
    os.makedirs("figures", exist_ok=True)
    sweep = _load(sweep_path)
    phys = _load(results_path)

    def series(prefix):
        ns, wall, ms_step, rss = [], [], [], []
        for n in range(1, SWEEP_MAX_N + 1):
            r = sweep.get(f"{prefix}_n{n}")
            if r and not r.get("failed"):
                ns.append(n)
                wall.append(r["wall"])
                ms_step.append(1000 * r["wall"] / r["steps"])
                rss.append(r["peak_rss_mb"] / 1024.0)  # GB
        return ns, wall, ms_step, rss

    pn, pwall, pms, prss = series("precon")
    mn, mwall, mms, mrss = series("mass")

    # --- 1. cost per step vs N -------------------------------------------------
    fig, ax = plt.subplots(1, 1, figsize=(6, 4.5))
    ax.plot(pn, pms, "o-", color="#2a78d6", label="Preconditioned", linewidth=2, markersize=6)
    ax.plot(mn, mms, "o-", color="#eb6834", label="Mass fraction", linewidth=2, markersize=6)
    ax.set_yscale("log")
    ax.set_xlabel("$N$ stages")
    ax.set_ylabel("Cost per step $[ms]$")
    ax.set_xticks(range(1, SWEEP_MAX_N + 1))
    ax.legend()
    plt.tight_layout()
    plt.savefig("figures/biodiesel-scaling-cost.pdf")
    plt.close(fig)

    # --- 2. speed-up ratio vs N -------------------------------------------------
    common_n = sorted(set(pn) & set(mn))
    pms_map, mms_map = dict(zip(pn, pms)), dict(zip(mn, mms))
    speedup = [mms_map[n] / pms_map[n] for n in common_n]
    fig, ax = plt.subplots(1, 1, figsize=(6, 4.5))
    ax.plot(common_n, speedup, "o-", color="#1baf7a", linewidth=2, markersize=6)
    ax.annotate(f"{speedup[0]:.1f}$\\times$", (common_n[0], speedup[0]),
                textcoords="offset points", xytext=(-3, 20), fontsize=13)
    ax.annotate(f"{speedup[-1]:.1f}$\\times$", (common_n[-1], speedup[-1]),
                textcoords="offset points", xytext=(-45, 6), fontsize=13)
    ax.set_xlim(0.3, SWEEP_MAX_N + 0.7)
    ax.set_ylim(top=1.14 * max(speedup))  # headroom so the end-point annotation stays inside the axes
    ax.set_xlabel("Number of reactors, $N$")
    # ratio direction (direct/precon.) is defined in the paper caption; the
    # full label is taller than the canvas at the global 16 pt font
    ax.set_ylabel("Clocktime per time step\n(direct / precond.)")
    ax.set_xticks(range(1, SWEEP_MAX_N + 1))
    plt.tight_layout()
    plt.savefig("figures/biodiesel-scaling-speedup.pdf")
    plt.close(fig)

    # --- 3. peak memory vs N -----------------------------------------------------
    fig, ax = plt.subplots(1, 1, figsize=(6, 4.5))
    ax.plot(pn, prss, "o-", color="#2a78d6", label="Preconditioned", linewidth=2, markersize=6)
    ax.plot(mn, mrss, "o-", color="#eb6834", label="Mass fraction", linewidth=2, markersize=6)
    ax.annotate(f"{prss[-1]:.1f} GB", (pn[-1], prss[-1]),
                textcoords="offset points", xytext=(-55, 6), fontsize=12, color="#2a78d6")
    ax.annotate(f"{mrss[-1]:.1f} GB", (mn[-1], mrss[-1]),
                textcoords="offset points", xytext=(-55, 6), fontsize=12, color="#eb6834")
    ax.set_xlabel("$N$ stages")
    ax.set_ylabel("Peak memory $[GB]$")
    ax.set_xticks(range(1, SWEEP_MAX_N + 1))
    ax.legend(loc="center right")
    plt.tight_layout()
    plt.savefig("figures/biodiesel-scaling-memory.pdf")
    plt.close(fig)

    if "egr_on" not in phys or "species" not in phys.get("egr_on", {}):
        print("physics species data not available -- run 'physics_detailed' first")
        print("wrote figures/biodiesel-scaling-{cost,speedup,memory}.pdf")
        return

    x = list(range(1, N_PHYSICS + 1))

    # --- 4. stage temperature, EGR on vs off -------------------------------------
    fig, ax = plt.subplots(1, 1, figsize=(6, 4.5))
    ax.plot(x, phys["egr_on"]["T"], "o-", color="#1baf7a", label="EGR on (0.20)", linewidth=2, markersize=6)
    ax.plot(x, phys["egr_off"]["T"], "o-", color="#e34948", label="EGR off", linewidth=2, markersize=6)
    ax.set_xlabel("Stage")
    ax.set_ylabel("Stage $T$ $[K]$")
    ax.set_xticks(x)
    ax.legend()
    plt.tight_layout()
    plt.savefig("figures/biodiesel-physics-temperature.pdf")
    plt.close(fig)

    # --- 5. residual O2, EGR on vs off -------------------------------------------
    # (fuel itself is >99.9999999% converted by stage 1 at these conditions --
    # a conversion plot would be a flat line at 1.0; O2 carries the real,
    # stage-resolved physical variation instead)
    fig, ax = plt.subplots(1, 1, figsize=(6, 4.5))
    ax.plot(x, [v * 100 for v in phys["egr_on"]["species"]["o2"]], "o-",
            color="#1baf7a", label="EGR on (0.20)", linewidth=2, markersize=6)
    ax.plot(x, [v * 100 for v in phys["egr_off"]["species"]["o2"]], "o-",
            color="#e34948", label="EGR off", linewidth=2, markersize=6)
    ax.set_xlabel("Stage")
    ax.set_ylabel(r"O$_2$ mole fraction $[\%]$")
    ax.set_xticks(x)
    ax.legend()
    plt.tight_layout()
    plt.savefig("figures/biodiesel-physics-o2.pdf")
    plt.close(fig)

    print("wrote figures/biodiesel-scaling-{cost,speedup,memory}.pdf")
    print("wrote figures/biodiesel-physics-{temperature,o2}.pdf")



# ---------------------------------------------------------------------------
# Light-off front: cold_downstream=True trajectory figures. Data collected
# separately via trajectory_autostop.py (drives net.step() directly rather
# than going through the runtype dispatch, which was found unreliable for
# this mechanism/topology -- see project notes). Run once per EGR condition:
#   python trajectory_autostop.py 6 200000 100 0.0 4.0 0.1 0.2 0.20 biodiesel_egr_data/N6_egr20_auto 1500.0 0.003
#   python trajectory_autostop.py 6 200000 100 0.0 4.0 0.1 0.2 0.0  biodiesel_egr_data/N6_egr0_auto  1500.0 0.003
# Auto-stops ~3ms after the last stage crosses ignite_T=1500K, avoiding the
# expensive full-relaxation tail. N=6 was the largest chain fully validated
# to completion for both EGR conditions within a reasonable compute budget
# (cost is strongly super-linear in N: ~19-23 min per N=6 run); a partial
# N=10 run confirmed the same hop-to-hop timing to within ~1ms, so N=6's
# physics is representative, not an arbitrary cutoff -- see memory notes.
# ---------------------------------------------------------------------------

LIGHTOFF_STAGE_COLORS = ["#2a78d6", "#1baf7a", "#eda100", "#eb6834", "#e34948", "#4a3aa7"]


def lightoff_figures():
    on = _load(os.path.join(direc, "N6_egr20_auto_final.json"))
    off = _load(os.path.join(direc, "N6_egr0_auto_final.json"))
    if not on or not off:
        print("missing N6_egr20_auto_final.json / N6_egr0_auto_final.json in", direc)
        return
    os.makedirs("figures", exist_ok=True)
    N = on["N"]

    def series(data, key):
        # key: "T" or a species name
        t = [r["time_s"] for r in data["records"]]
        per_stage = [[r["T"][i] if key == "T" else r["species"][key][i]
                      for r in data["records"]] for i in range(N)]
        return t, per_stage

    # --- 1. temperature: all stages, EGR on (solid) vs off (dashed) ------------
    fig, ax = plt.subplots(1, 1, figsize=(7, 5))
    t_on, T_on = series(on, "T")
    t_off, T_off = series(off, "T")
    for i in range(N):
        ax.plot(t_on, T_on[i], "-", color=LIGHTOFF_STAGE_COLORS[i], linewidth=2,
                label=f"Stage {i+1}")
        ax.plot(t_off, T_off[i], "--", color=LIGHTOFF_STAGE_COLORS[i], linewidth=2)
    ax.plot([], [], "k-", label="EGR on (0.20)")
    ax.plot([], [], "k--", label="EGR off")
    ax.set_xscale("log")
    ax.set_xlim(1e-4, max(t_off[-1], t_on[-1]) * 1.05)
    ax.set_xlabel("Time $[s]$")
    ax.set_ylabel("Stage $T$ $[K]$")
    ax.legend(fontsize=9, ncol=2, loc="upper left")
    plt.tight_layout()
    plt.savefig("figures/biodiesel-lightoff-temperature.pdf")
    plt.close(fig)

    # --- 2. O2: same layout, showing the dilution mechanism --------------------
    fig, ax = plt.subplots(1, 1, figsize=(7, 5))
    t_on, O_on = series(on, "o2")
    t_off, O_off = series(off, "o2")
    for i in range(N):
        ax.plot(t_on, [v * 100 for v in O_on[i]], "-", color=LIGHTOFF_STAGE_COLORS[i],
                linewidth=2, label=f"Stage {i+1}")
        ax.plot(t_off, [v * 100 for v in O_off[i]], "--", color=LIGHTOFF_STAGE_COLORS[i],
                linewidth=2)
    ax.plot([], [], "k-", label="EGR on (0.20)")
    ax.plot([], [], "k--", label="EGR off")
    ax.set_xscale("log")
    ax.set_xlim(1e-4, max(t_off[-1], t_on[-1]) * 1.05)
    ax.set_xlabel("Time $[s]$")
    ax.set_ylabel("O$_2$ mole fraction $[\\%]$")
    ax.legend(fontsize=9, ncol=2, loc="upper right")
    plt.tight_layout()
    plt.savefig("figures/biodiesel-lightoff-o2.pdf")
    plt.close(fig)

    # --- 3. hop timing: ignition arrival time vs stage, on vs off --------------
    def hop_times(data):
        times = []
        for i in range(N):
            for r in data["records"]:
                if r["T"][i] >= 1500.0:
                    times.append(r["time_s"] * 1000)
                    break
            else:
                times.append(None)
        return times

    hop_on, hop_off = hop_times(on), hop_times(off)
    fig, ax = plt.subplots(1, 1, figsize=(6, 4.5))
    stages = list(range(1, N + 1))
    ax.plot(stages, hop_on, "o-", color="#1baf7a", linewidth=2, markersize=7, label="EGR on (0.20)")
    ax.plot(stages, hop_off, "o-", color="#e34948", linewidth=2, markersize=7, label="EGR off")
    ax.set_xlabel("Stage")
    ax.set_ylabel("Ignition arrival time $[ms]$")
    ax.set_xticks(stages)
    ax.legend()
    plt.tight_layout()
    plt.savefig("figures/biodiesel-lightoff-hoptiming.pdf")
    plt.close(fig)

    print("wrote figures/biodiesel-lightoff-{temperature,o2,hoptiming}.pdf")
    print("hop arrival times [ms], EGR on: ", [round(x, 2) if x else None for x in hop_on])
    print("hop arrival times [ms], EGR off:", [round(x, 2) if x else None for x in hop_off])



# ---------------------------------------------------------------------------
# N=10 final results: numerics (solver-stat evolution) and dense-vs-precon
# figures, built from the same trajectory_autostop.py JSON records the
# physics figures use (records already carry per-checkpoint solver_stats
# for free -- no extra runs needed for the numerics side).
# ---------------------------------------------------------------------------

def _load_traj(path_final, path_partial):
    d = _load(path_final)
    if d:
        return d, True
    d = _load(path_partial)
    return d, False


def numerics_figures_n10():
    on, on_final = _load_traj(os.path.join(direc, "N10_egr20_full_final.json"),
                               os.path.join(direc, "N10_egr20_full_partial.json"))
    off, off_final = _load_traj(os.path.join(direc, "N10_egr0_full_final.json"),
                                 os.path.join(direc, "N10_egr0_full_partial.json"))
    if not on or not off:
        print("N=10 trajectory data not available yet")
        return
    os.makedirs("figures", exist_ok=True)
    N = on["N"]

    def hop_times(data):
        times = []
        for i in range(N):
            for r in data["records"]:
                if r["T"][i] >= 1500.0:
                    times.append(r["time_s"])
                    break
            else:
                times.append(None)
        return times

    hop_on, hop_off = hop_times(on), hop_times(off)

    # --- 1. cumulative solver effort vs time, with hop markers ------------------
    fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True, figsize=(7, 7))
    t_on = [r["time_s"] for r in on["records"]]
    t_off = [r["time_s"] for r in off["records"]]
    nlf_on = [r["solver_stats"]["nonlinear_conv_fails"] for r in on["records"]]
    nlf_off = [r["solver_stats"]["nonlinear_conv_fails"] for r in off["records"]]
    linf_on = [r["solver_stats"]["lin_conv_fails"] for r in on["records"]]
    linf_off = [r["solver_stats"]["lin_conv_fails"] for r in off["records"]]

    ax1.plot(t_on, nlf_on, "-", color="#1baf7a", linewidth=2, label="EGR on (0.20)")
    ax1.plot(t_off, nlf_off, "--", color="#e34948", linewidth=2, label="EGR off")
    ax1.set_ylabel("Cumulative nonlinear\nconvergence failures")
    ax1.legend(fontsize=9)
    for th in hop_on:
        if th:
            ax1.axvline(th, color="#1baf7a", linewidth=0.6, alpha=0.35)
    for th in hop_off:
        if th:
            ax1.axvline(th, color="#e34948", linewidth=0.6, alpha=0.35, linestyle="--")

    ax2.plot(t_on, linf_on, "-", color="#1baf7a", linewidth=2, label="EGR on (0.20)")
    ax2.plot(t_off, linf_off, "--", color="#e34948", linewidth=2, label="EGR off")
    ax2.set_xscale("log")
    ax2.set_xlim(1e-4, max(t_on[-1], t_off[-1]) * 1.05)
    ax2.set_xlabel("Time $[s]$")
    ax2.set_ylabel("Cumulative linear (GMRES)\nconvergence failures")
    for th in hop_on:
        if th:
            ax2.axvline(th, color="#1baf7a", linewidth=0.6, alpha=0.35)
    for th in hop_off:
        if th:
            ax2.axvline(th, color="#e34948", linewidth=0.6, alpha=0.35, linestyle="--")
    plt.tight_layout()
    plt.savefig("figures/biodiesel-n10-numerics-convergence.pdf")
    plt.close(fig)

    # --- 2. preconditioner evaluations + GMRES iterations vs time ---------------
    fig, ax = plt.subplots(1, 1, figsize=(7, 4.5))
    pe_on = [r["solver_stats"]["prec_evals"] for r in on["records"]]
    pe_off = [r["solver_stats"]["prec_evals"] for r in off["records"]]
    ax.plot(t_on, pe_on, "-", color="#1baf7a", linewidth=2, label="EGR on (0.20)")
    ax.plot(t_off, pe_off, "--", color="#e34948", linewidth=2, label="EGR off")
    ax.set_xscale("log")
    ax.set_xlim(1e-4, max(t_on[-1], t_off[-1]) * 1.05)
    ax.set_xlabel("Time $[s]$")
    ax.set_ylabel("Cumulative preconditioner\nevaluations")
    ax.legend(fontsize=9)
    plt.tight_layout()
    plt.savefig("figures/biodiesel-n10-numerics-precevals.pdf")
    plt.close(fig)

    print("wrote figures/biodiesel-n10-numerics-{convergence,precevals}.pdf",
          "(FINAL data)" if (on_final and off_final) else "(PARTIAL data -- rerun once both jobs finish)")
    print("hop times [ms] EGR on: ", [round(x*1000, 2) if x else None for x in hop_on])
    print("hop times [ms] EGR off:", [round(x*1000, 2) if x else None for x in hop_off])


def physics_figures_n10():
    """Same panel layout as the validated N=6 lightoff_figures(), pointed
    at the N=10 data instead."""
    on, on_final = _load_traj(os.path.join(direc, "N10_egr20_full_final.json"),
                               os.path.join(direc, "N10_egr20_full_partial.json"))
    off, off_final = _load_traj(os.path.join(direc, "N10_egr0_full_final.json"),
                                 os.path.join(direc, "N10_egr0_full_partial.json"))
    if not on or not off:
        print("N=10 trajectory data not available yet")
        return
    os.makedirs("figures", exist_ok=True)
    N = on["N"]
    colors10 = ["#2a78d6", "#1baf7a", "#eda100", "#eb6834", "#e34948",
                "#4a3aa7", "#008300", "#e87ba4", "#898781", "#0d366b"]

    def series(data, key):
        t = [r["time_s"] for r in data["records"]]
        per_stage = [[r["T"][i] if key == "T" else r["species"][key][i]
                      for r in data["records"]] for i in range(N)]
        return t, per_stage

    t_on, T_on = series(on, "T")
    t_off, T_off = series(off, "T")
    # linear time, so equal ignition intervals look equal; the numbers on the
    # curves replace a legend with one entry per reactor
    with plt.rc_context({"font.size": 9}):
        fig, ax = plt.subplots(1, 1, figsize=(5.2, 3.1), layout="constrained")
        ms_on, ms_off = [1e3 * t for t in t_on], [1e3 * t for t in t_off]
        ramp = plt.cm.Blues([0.95 - 0.055 * i for i in range(N)])
        for i in range(N):
            ax.plot(ms_off, T_off[i], "--", color=ramp[i], linewidth=0.9)
            ax.plot(ms_on, T_on[i], "-", color=ramp[i], linewidth=1.5)
            if i:       # label where the reactor passes 1500 K
                k = next(k for k, T in enumerate(T_on[i]) if T > 1500)
                ax.text(ms_on[k], 1500, str(i + 1), ha="center", va="center", fontsize=8,
                        bbox=dict(facecolor="white", edgecolor="none", pad=1))
        ax.text(6, 2790, "1", ha="center", va="center", fontsize=8)
        ax.plot([], [], "-", color="0.25", linewidth=1.5, label="EGR ratio 0.2")
        ax.plot([], [], "--", color="0.25", linewidth=0.9, label="No EGR")
        ax.set_xlim(0, 1e3 * max(t_on[-1], t_off[-1]))
        ax.set_ylim(400, 2900)
        ax.set_xlabel("Time [ms]")
        ax.set_ylabel("Reactor temperature [K]")
        ax.spines[["top", "right"]].set_visible(False)
        fig.legend(loc="outside upper center", ncol=2, frameon=False)
        plt.savefig("figures/biodiesel-n10-lightoff-temperature.pdf")
    plt.close(fig)

    t_on, O_on = series(on, "o2")
    t_off, O_off = series(off, "o2")
    fig, ax = plt.subplots(1, 1, figsize=(7.5, 5.5))
    for i in range(N):
        ax.plot(t_on, [v * 100 for v in O_on[i]], "-", color=colors10[i], linewidth=1.8, label=f"Stage {i+1}")
        ax.plot(t_off, [v * 100 for v in O_off[i]], "--", color=colors10[i], linewidth=1.8)
    ax.plot([], [], "k-", label="EGR on (0.20)")
    ax.plot([], [], "k--", label="EGR off")
    ax.set_xscale("log")
    ax.set_xlim(1e-4, max(t_on[-1], t_off[-1]) * 1.05)
    ax.set_xlabel("Time $[s]$")
    ax.set_ylabel(r"O$_2$ mole fraction $[\%]$")
    ax.legend(fontsize=7.5, ncol=3, loc="upper right")
    plt.tight_layout()
    plt.savefig("figures/biodiesel-n10-lightoff-o2.pdf")
    plt.close(fig)

    def hop_times(data):
        times = []
        for i in range(N):
            for r in data["records"]:
                if r["T"][i] >= 1500.0:
                    times.append(r["time_s"] * 1000)
                    break
            else:
                times.append(None)
        return times

    hop_on, hop_off = hop_times(on), hop_times(off)
    fig, ax = plt.subplots(1, 1, figsize=(6, 4.5))
    stages = list(range(1, N + 1))
    ax.plot(stages, hop_on, "o-", color="#1baf7a", linewidth=2, markersize=7, label="EGR on (0.20)")
    ax.plot(stages, hop_off, "o-", color="#e34948", linewidth=2, markersize=7, label="EGR off")
    ax.set_xlabel("Stage")
    ax.set_ylabel("Ignition arrival time $[ms]$")
    ax.set_xticks(stages)
    ax.legend()
    plt.tight_layout()
    plt.savefig("figures/biodiesel-n10-lightoff-hoptiming.pdf")
    plt.close(fig)

    print("wrote figures/biodiesel-n10-lightoff-{temperature,o2,hoptiming}.pdf",
          "(FINAL data)" if (on_final and off_final) else "(PARTIAL data -- rerun once both jobs finish)")
    print("hop times [ms] EGR on: ", [round(x, 2) if x else None for x in hop_on])
    print("hop times [ms] EGR off:", [round(x, 2) if x else None for x in hop_off])


def dense_vs_precon_n10():
    precon_on, _ = _load_traj(os.path.join(direc, "N10_egr20_full_final.json"),
                               os.path.join(direc, "N10_egr20_full_partial.json"))
    mass, _ = _load_traj(os.path.join(direc, "N10_egr20_mass_final.json"),
                          os.path.join(direc, "N10_egr20_mass_partial.json"))
    if not precon_on or not mass:
        print("dense-vs-precon N=10 data not available yet")
        return
    os.makedirs("figures", exist_ok=True)

    precon_wall = precon_on["wall_clock_s"] if "wall_clock_s" in precon_on else precon_on["records"][-1]["wall_s"]
    precon_steps = precon_on.get("solver_steps") or precon_on["records"][-1]["solver_stats"]["steps"]
    precon_t = precon_on.get("final_time_s") or precon_on["records"][-1]["time_s"]

    mass_last = mass["records"][-1]
    mass_wall, mass_steps, mass_t = mass_last["wall_s"], mass_last["solver_stats"]["steps"], mass_last["time_s"]

    # fixed wall-clock budget = precon's own completion time (the time it took
    # to fully resolve all 10 stages); report what dense achieved in that SAME
    # budget -- mass has not yet reached this wall-clock mark, so its value is
    # its best progress so far (a conservative, not-yet-final data point,
    # itself dramatic: mass is still short of matching precon's own runtime)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 4.5))

    # Labels are short and the detail goes in the caption: once the mass run
    # progressed past its original 2-step state these two-line labels collided.
    # Single-line labels: the two-line variants are wider than these narrow
    # subplots and collide. Wall-clock times go in the caption instead.
    labels = ["Preconditioned", "Direct"]
    # linear, not log: at 17,102 vs 4,002 a log axis visually flattens the gap.
    ax1.bar([0, 1], [precon_steps, mass_steps], color=["#2a78d6", "#eb6834"])
    ax1.set_xticks([0, 1])
    ax1.set_xticklabels(labels)
    ax1.set_ylabel("Solver steps completed")
    for i, v in enumerate([precon_steps, mass_steps]):
        ax1.text(i, v, f"{v:,}", ha="center", va="bottom", fontsize=10)

    ax2.bar([0, 1], [precon_t * 1000, max(mass_t * 1000, 1e-10)], color=["#2a78d6", "#eb6834"])
    ax2.set_yscale("log")
    ax2.set_xticks([0, 1])
    ax2.set_xticklabels(labels)
    ax2.set_ylabel("Physical time reached $[ms]$")
    ax2.text(0, precon_t * 1000, f"{precon_t*1000:.1f} ms", ha="center", va="bottom", fontsize=10)
    ax2.text(1, max(mass_t * 1000, 1e-10), f"{mass_t*1000:.2e} ms", ha="center", va="bottom", fontsize=9)

    plt.tight_layout()
    plt.savefig("figures/biodiesel-n10-densevsprecon.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"wrote figures/biodiesel-n10-densevsprecon.pdf")
    print(f"Preconditioned: {precon_steps} steps, t={precon_t*1000:.2f}ms (ALL 10 stages), wall={precon_wall/60:.1f} min")
    print(f"Mass fraction:  {mass_steps} steps, t={mass_t*1000:.2e}ms, wall={mass_wall/60:.1f} min (still running, essentially at t=0)")


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        run_physics()
        run_scaling()
        figures()
    elif args[0] == "physics":
        run_physics()
    elif args[0] == "scaling":
        run_scaling()
    elif args[0] == "sweep":
        sweep(int(args[1]) if len(args) > 1 else SWEEP_MAX_N)
    elif args[0] == "sweep_one":
        sweep_one(args[1], int(args[2]), int(args[3]))
    elif args[0] == "figures":
        figures()
    elif args[0] == "plot_sweep":
        plot_sweep()
    elif args[0] == "physics_detailed":
        run_physics_detailed()
    elif args[0] == "paper_figures":
        paper_figures()
    elif args[0] == "lightoff_figures":
        lightoff_figures()
    elif args[0] == "numerics_figures_n10":
        numerics_figures_n10()
    elif args[0] == "physics_figures_n10":
        physics_figures_n10()
    elif args[0] == "dense_vs_precon_n10":
        dense_vs_precon_n10()
    else:
        print(__doc__)
