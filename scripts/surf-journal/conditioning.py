"""How does the conditioning of the linear system relate to solver cost?

Runs the performance campaign's own reactor problem (plug_flow_reactor) and, as
the solution ignites, forms the matrix the solver actually faces:

    A = I - gamma J          J: finite-difference Jacobian of the full equations
    P = I - gamma J_approx   J_approx: the preconditioner's Jacobian

both scaled by the solver's error weights, with gamma = step size x BDF
coefficient. cond(A) is the difficulty of the system; cond(P^-1 A) is what is
left of it after preconditioning. Five kinds of case, with one JSON file each:

    time     wall time of every step, for both solvers (no matrices formed)
    probe    the condition numbers at up to 30 steps in each phase of the same run
    variant  preconditioners that include more terms (third-body, fall-off),
             with and without the surface: does a more exact one converge faster?
    noprec   GMRES without a preconditioner, stopped after a fixed wall time
    after    GMRES with and without the preconditioner, both continued from the
             same state just after ignition. The noprec runs stop at a different
             stage for each model, so only this case compares across models.

Condition numbers are compared before, during and after ignition, never at one
end time, because models are at different stages of the reaction at a given time.

    python conditioning.py run [nrepeats] [model,model]    # resumable; all but `after`
    python conditioning.py after [nrepeats] [model,model]  # resumable; needs `run` first
    python conditioning.py combine       # conditioning_data/{phases,variants,noprec,after}.csv
    python conditioning.py figures       # figures/conditioning.pdf
"""
import csv
import json
import os
import sys
import time
import warnings

import numpy as np
import cantera_adaptive_testing.models as models
import cantera_adaptive_testing.surfaces as surfaces
from perf_ctdev import MODELS as ALL_MODELS, ENDTIME, MAX_STEPS

direc = "conditioning_data"
MODELS = ALL_MODELS[:10]                        # hydrogen to isooctane (885 variables)
VARIANT_MODELS = ["A2", "A3", "C1", "C5"]       # same size, different fuels
VARIANTS = {"none": {}, "tb": dict(enable_thirdbody=True),
            "tb-fo": dict(enable_thirdbody=True, enable_falloff=True)}
SOLVERS = {"direct": dict(preconditioned=False, moles=False),
           "precon": dict(preconditioned=True, threshold=0.0)}
NPROBES = 30                                    # per phase
NOPREC_WALL = 60.0                              # s
AFTER_WALL = 120.0                              # s
AFTER_START = 1.2                               # ignition times
RESTART_STEP = 1e-12                            # s, step limit after a solver failure
BETA = [1, 1, 2/3, 6/11, 12/25, 60/137]         # BDF coefficient by order
STATS = ["steps", "err_test_fails", "nonlinear_iters", "nonlinear_conv_fails",
         "jac_evals", "lin_iters", "lin_conv_fails", "lin_solve_setups", "prec_evals"]
PHASES = ["before", "during", "after"]
LABELS = {"Hydrogen": "Hydrogen", "GRI": "GRI-Mech 3.0", "A2": "A2", "C5": "C5",
          "JetA": r"Jet A with NO$_x$", "Butane": "Butane", "TwoButonane": "2-Butanone",
          "IsoButene": "Isobutene", "NHeptane": r"$n$-Heptane", "IsoOctane": "Isooctane"}
OFFSETS = {"C5": (-9, 2), "Butane": (-9, 2), "TwoButonane": (-9, 2), "NHeptane": (9, -14)}


def simulate(model, surf, solver, integrate, unpreconditioned=False, **extra):
    """Build the campaign's problem and hand its network to integrate(net)."""
    m = getattr(models, model)(runtype="performance", endtime=ENDTIME, max_steps=MAX_STEPS,
                               log=False, **{**SOLVERS[solver], **extra})
    if surf:
        m.add_surface(getattr(surfaces, surf)())
    if unpreconditioned:
        def plain_gmres():
            m.precon = None
            m.net.linear_solver_type = "GMRES"
            m.net.initialize()
        m.apply_numerical_options = plain_gmres
    out = {}
    m.run_integration = lambda: out.update(integrate(m.net))
    m.plug_flow_reactor()
    return out


def counts(net):
    s = net.solver_stats
    return [int(s.get(k, 0)) for k in STATS]


def timed(net):
    t, T, wall = [], [], []
    while net.time < ENDTIME:
        start = time.perf_counter()
        net.step()
        wall.append(time.perf_counter() - start)
        t.append(net.time)
        T.append(net.reactors[0].T)
    return dict(n_vars=net.n_vars, t=t, T=T, wall=wall, final=counts(net))


def dense(J):
    return np.array(J.todense() if hasattr(J, "todense") else J)


def prober(ref, precon):
    """Repeat the timed run `ref`, recording condition numbers at steps spread
    evenly over each phase (before, during and after ignition)."""
    at = set()
    for m in phase_masks(ref["t"], ignition(ref)):
        steps = np.flatnonzero(m)
        if len(steps):
            at.update(steps[np.linspace(0, len(steps) - 1, NPROBES).astype(int)].tolist())

    def integrate(net):
        rows, t, T, hist = [], [], [], []
        eye = np.eye(net.n_vars)
        while net.time < ENDTIME:
            t0 = net.time
            net.step()
            t.append(net.time)
            T.append(net.reactors[0].T)
            hist.append(counts(net))
            if len(t) - 1 not in at:
                continue
            h = net.time - t0
            gamma = h * BETA[max(1, int(net.solver_stats["last_order"]))]
            w = net.rtol * np.abs(net.get_state()) + net.atol
            scale = w[None, :] / w[:, None]
            A = (eye - gamma * dense(net.finite_difference_jacobian)) * scale
            row = dict(t=net.time, h=h, gamma=gamma, cond_A=float(np.linalg.cond(A)))
            if precon:
                P = (eye - gamma * dense(net.jacobian)) * scale
                row["cond_P"] = float(np.linalg.cond(P))
                row["cond_PA"] = float(np.linalg.cond(np.linalg.solve(P, A)))
            rows.append(row)
        return dict(n_vars=net.n_vars, probes=rows, t=t, T=T, counts=hist, final=counts(net))
    return integrate


def limited(net):
    """Integrate until the end time or the wall-time budget, whichever is first."""
    start, error = time.time(), ""
    try:
        while net.time < ENDTIME and time.time() - start < NOPREC_WALL:
            net.step()
    except Exception as e:                      # giving up is a result here
        error = " ".join(str(e).split())[:300]
    return dict(n_vars=net.n_vars, reached=net.time, wall=time.time() - start,
                final=counts(net), error=error)


def advance(net, budget):
    """Integrate to the end time or the wall budget, about two records a second.

    Without a preconditioner the solver can fail outright. It is then restarted
    from where it stopped, with its first 50 steps limited to RESTART_STEP.
    """
    t, wall, steps = [net.time], [0.0], [0]
    total, n, fails, since = np.zeros(len(STATS), int), 0, 0, None
    start = time.perf_counter()
    while net.time < ENDTIME and time.perf_counter() - start < budget:
        try:
            net.step()
        except Exception:
            fails += 1
            if fails > 1000:
                break
            total += counts(net)
            net.initial_time = net.time
            net.max_time_step = RESTART_STEP
            net.initialize()
            since = 0
            continue
        n += 1
        if since is not None:
            since += 1
            if since == 50:
                net.max_time_step = ENDTIME
                since = None
        if time.perf_counter() - start - wall[-1] > 0.5:
            t.append(net.time)
            wall.append(time.perf_counter() - start)
            steps.append(n)
    t.append(net.time)
    wall.append(time.perf_counter() - start)
    steps.append(n)
    return dict(n_vars=net.n_vars, t=t, wall=wall, steps=steps, failures=fails,
                final=(total + counts(net)).tolist())


def continued(model, surf, t_start, nrepeats):
    """Continue from the state at t_start with and without the preconditioner.
    Both go through a new network, so both pay the same restart."""
    state = {}

    def reach(net):
        while net.time < t_start:
            net.step()
        r = net.reactors[0]
        state.update(t=net.time, TDY=[np.array(x) for x in r.phase.TDY], V=r.volume,
                     coverages=np.array(r.surfaces[0].phase.coverages),
                     y=np.array(net.get_state()))
        return dict(ok=True)

    def resume(net):
        r = net.reactors[0]
        r.phase.TDY = state["TDY"]
        r.volume = state["V"]
        r.surfaces[0].phase.coverages = state["coverages"]
        net.initial_time = state["t"]
        net.initialize()
        w = net.rtol * np.abs(state["y"]) + net.atol
        if np.max(np.abs(net.get_state() - state["y"]) / w) > 0.1:
            raise RuntimeError("the restarted state differs from the saved one")
        return advance(net, AFTER_WALL)

    simulate(model, surf, "precon", reach)
    out = dict(precon=[simulate(model, surf, "precon", resume) for _ in range(nrepeats)],
               noprec=simulate(model, surf, "precon", resume, unpreconditioned=True))
    evals = STATS.index("prec_evals")
    if not all(out["precon"]) or not out["noprec"]:
        return {}
    if out["noprec"]["final"][evals] or not out["precon"][0]["final"][evals]:
        raise RuntimeError("the preconditioner was not switched as intended")
    return out


def path(*parts):
    return os.path.join(direc, "_".join(parts) + ".json")


def load(p):
    with open(p) as f:
        return json.load(f)


def cell(p, *args, func=simulate, **kw):
    """Run one case unless its file exists; a failure is logged, not fatal."""
    if os.path.exists(p):
        return True
    try:
        out = func(*args, **kw)
        if not out:
            raise RuntimeError("integration did not run")
    except Exception as e:
        print(f"FAILED {os.path.basename(p)}: {' '.join(repr(e).split())[-300:]}", flush=True)
        return False
    with open(p + ".tmp", "w") as f:
        json.dump(out, f)
    os.replace(p + ".tmp", p)
    print("DONE", os.path.basename(p), flush=True)
    return True


def run(nrepeats, chosen=None):
    warnings.simplefilter("ignore")
    os.makedirs(direc, exist_ok=True)
    ok = True
    for model, surf in MODELS:
        if chosen and model not in chosen:
            continue
        for solver in SOLVERS:
            for k in range(nrepeats):
                ok &= cell(path(model, solver, f"time{k}"), model, surf, solver, timed)
            if not os.path.exists(path(model, solver, "time0")):
                continue
            ref = load(path(model, solver, "time0"))
            p = path(model, solver, "probe")
            ok &= cell(p, model, surf, solver, prober(ref, solver == "precon"))
            if os.path.exists(p) and load(p)["final"] != ref["final"]:
                print(f"FAILED {os.path.basename(p)}: probing changed the solver's path")
                ok = False
        ok &= cell(path(model, "noprec"), model, surf, "precon", limited, unpreconditioned=True)
    for model in VARIANT_MODELS:
        if chosen and model not in chosen:
            continue
        for surf in (None, "PlatinumSmall"):
            for name, terms in VARIANTS.items():
                parts = (model, surf or "gas", f"variant-{name}")
                p0 = path(*parts, "time0")
                for k in range(nrepeats):
                    ok &= cell(path(*parts, f"time{k}"), model, surf, "precon", timed, **terms)
                if os.path.exists(p0):
                    ok &= cell(path(*parts, "probe"), model, surf, "precon",
                               prober(load(p0), True), **terms)
    return ok


def run_after(nrepeats, chosen=None):
    """The `after` cases; they need the ignition times of the `run` cases."""
    warnings.simplefilter("ignore")
    ok = True
    for model, surf in MODELS:
        if chosen and model not in chosen:
            continue
        if not os.path.exists(path(model, "precon", "time0")):
            print(f"FAILED {model}_after.json: run the conditioning cases first", flush=True)
            ok = False
            continue
        t_ig = ignition(load(path(model, "precon", "time0")))
        ok &= cell(path(model, "after"), model, surf, AFTER_START * t_ig, nrepeats,
                   func=continued)
    return ok


def ignition(run_):
    """Time at which the temperature is halfway to its peak."""
    T = np.maximum.accumulate(run_["T"])
    return float(np.interp((run_["T"][0] + T[-1]) / 2, T, run_["t"]))


def phase_masks(t, t_ig):
    t = np.asarray(t)
    return [t < 0.9 * t_ig, (t >= 0.9 * t_ig) & (t <= 1.1 * t_ig), t > 1.1 * t_ig]


def summarize(*parts):
    """One row per phase for one solver configuration, or None if incomplete."""
    runs = []
    while os.path.exists(path(*parts, f"time{len(runs)}")):
        runs.append(load(path(*parts, f"time{len(runs)}")))
    if not runs or not os.path.exists(path(*parts, "probe")):
        return None
    probe = load(path(*parts, "probe"))
    t, t_ig = runs[0]["t"], ignition(runs[0])
    if any(r["t"] != t for r in runs):
        raise SystemExit(f"{parts}: repeats took different steps")
    # the fastest repeat of each step is the one least disturbed by the machine
    wall = np.min([r["wall"] for r in runs], axis=0)
    total = np.median([sum(r["wall"]) for r in runs])
    hist = np.diff(np.array(probe["counts"]), axis=0, prepend=0)
    probe_t = [r["t"] for r in probe["probes"]]
    rows = []
    for phase, m, q in zip(PHASES, phase_masks(t, t_ig), phase_masks(probe_t, t_ig)):
        row = dict(n_vars=probe["n_vars"], repeats=len(runs), t_ignition=t_ig,
                   total_wall=total, total_steps=len(t), phase=phase, steps=int(m.sum()),
                   ms_per_step=1e3 * wall[m].mean() if m.any() else np.nan, probes=int(q.sum()))
        d = dict(zip(STATS, hist[m].sum(axis=0)))
        row["lin_per_newton"] = d["lin_iters"] / max(1, d["nonlinear_iters"])
        row["jac_evals"] = int(d["jac_evals"])
        row["prec_evals"] = int(d["prec_evals"])
        for k in ("h", "cond_A", "cond_P", "cond_PA"):
            v = [r[k] for r, use in zip(probe["probes"], q) if use and k in r]
            row[k] = np.median(v) if v else np.nan
        rows.append(row)
    for row in rows:
        row["relative_cost"] = row["ms_per_step"] / rows[0]["ms_per_step"]
    return rows


def write(name, rows):
    if not rows:
        return
    with open(os.path.join(direc, name), "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows({k: f"{v:.5g}" if isinstance(v, float) else v for k, v in r.items()}
                    for r in rows)
    print(f"{len(rows)} rows -> {direc}/{name}")


def phases():
    return [dict(model=model, solver=solver, **row) for model, _ in MODELS
            for solver in SOLVERS for row in summarize(model, solver) or []]


def continued_summary(model):
    """Speed-up from preconditioning after ignition, as a ratio of the simulated
    time covered per second of wall time; most unpreconditioned runs never finish."""
    nan = dict.fromkeys(("cond_A", "cond_PA", "speedup"), np.nan)
    if not os.path.exists(path(model, "after")) or not (rows := summarize(model, "precon")):
        return nan
    d = load(path(model, "after"))
    rate = lambda r: (r["t"][-1] - r["t"][0]) / r["wall"][-1]
    step = lambda r: (r["t"][-1] - r["t"][0]) / r["steps"][-1]
    fast, slow = np.median([rate(r) for r in d["precon"]]), d["noprec"]
    # spread of the slow rate over fifths of its run, as a measure of steadiness
    q = np.linspace(0, len(slow["t"]) - 1, 6).astype(int)
    fifths = np.diff(np.array(slow["t"])[q]) / np.maximum(np.diff(np.array(slow["wall"])[q]), 1e-12)
    fifths = fifths[fifths > 0]
    return dict(cond_A=rows[2]["cond_A"], cond_PA=rows[2]["cond_PA"], speedup=fast / rate(slow),
                speedup_low=fast / fifths.max(), speedup_high=fast / fifths.min(),
                step_ratio=step(d["precon"][0]) / step(slow), covered=slow["t"][-1] - slow["t"][0],
                wall=slow["wall"][-1], failures=slow["failures"],
                finished=slow["t"][-1] >= ENDTIME, **dict(zip(STATS, slow["final"])))


def combine():
    rows = phases()
    if not rows:
        raise SystemExit("no conditioning runs found")
    write("phases.csv", rows)
    write("variants.csv", [dict(model=model, surface=surf, variant=name, **row)
                           for model in VARIANT_MODELS for surf in ("gas", "PlatinumSmall")
                           for name in VARIANTS
                           for row in summarize(model, surf, f"variant-{name}") or []])
    out = []
    for model, _ in MODELS:
        if os.path.exists(path(model, "noprec")):
            r = load(path(model, "noprec"))
            out.append(dict(model=model, n_vars=r["n_vars"], reached=r["reached"],
                            wall=r["wall"], **dict(zip(STATS, r["final"])), error=r["error"]))
    write("noprec.csv", out)
    write("after.csv", [dict(model=model, **continued_summary(model)) for model, _ in MODELS
                        if os.path.exists(path(model, "after"))])


def figures():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 13,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.axisbelow": True})
    blue, orange = "#2a78d6", "#eb6834"
    rows = phases()
    get = lambda model, solver, phase, k: next(
        (r[k] for r in rows if (r["model"], r["solver"], r["phase"]) == (model, solver, phase)),
        np.nan)
    shown = [m for m, _ in MODELS if all(any(r["model"] == m and r["solver"] == s for r in rows)
                                         for s in SOLVERS)]
    if not shown:
        raise SystemExit("no complete models to plot")
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 1.2 + 0.34 * max(len(shown), 7)),
                               gridspec_kw=dict(width_ratios=[1.15, 1], wspace=0.36))
    y = np.arange(len(shown))
    before = [get(m, "precon", "after", "cond_A") for m in shown]
    left = [get(m, "precon", "after", "cond_PA") for m in shown]
    a.hlines(y, left, before, color="#c9c9c9", lw=3, zorder=1)
    a.plot(before, y, "o", color=blue, ms=10, label="No preconditioner")
    a.plot(left, y, "D", color=orange, ms=9, label="Preconditioned")
    a.set_xscale("log")
    a.set_xlim(0.4, 10 * np.nanmax(before))
    a.set_xticks(10.0 ** np.arange(0, np.log10(10 * np.nanmax(before)), 3))
    a.minorticks_off()
    a.set_yticks(y, [LABELS[m] for m in shown])
    a.set_xlabel("Condition number after ignition")
    a.grid(axis="x", color="#eeeeee")
    a.legend(frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0),
             fontsize=12, columnspacing=1, handletextpad=0.4)
    gain = [continued_summary(m) for m in shown]
    b.plot([g["cond_A"] for g in gain], [g["speedup"] for g in gain], "o", color=blue, ms=10)
    for m, g in zip(shown, gain):
        dx, dy = OFFSETS.get(m, (9, -4))
        b.annotate(LABELS[m], (g["cond_A"], g["speedup"]), xytext=(dx, dy), fontsize=10.5,
                   textcoords="offset points", ha="left" if dx > 0 else "right")
    b.set_xscale("log")
    b.set_yscale("log")
    b.set_xlim(1e6, 1e18)
    b.set_ylim(10, 1e6)
    b.set_xticks([1e6, 1e9, 1e12, 1e15])
    b.minorticks_off()
    b.set_xlabel("Condition number after ignition")
    b.set_ylabel("Speed-up of GMRES\nfrom preconditioning")
    b.grid(color="#eeeeee")
    for ax, tag, x in ((a, "(a)", -0.4), (b, "(b)", -0.27)):
        ax.set_title(tag, loc="left", x=x)
    os.makedirs("figures", exist_ok=True)
    fig.savefig("figures/conditioning.pdf", bbox_inches="tight")
    plt.close(fig)
    print("figures/conditioning.pdf")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd in ("run", "after"):
        sys.exit(not (run if cmd == "run" else run_after)(
            int(sys.argv[2]) if len(sys.argv) > 2 else 5,
            sys.argv[3].split(",") if len(sys.argv) > 3 else None))
    elif cmd == "combine":
        combine()
    elif cmd == "figures":
        figures()
    else:
        print(__doc__)
