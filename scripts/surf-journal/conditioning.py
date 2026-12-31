"""How does the conditioning of the linear system relate to solver cost?

Runs the performance campaign's own reactor problem (plug_flow_reactor) and, as
the solution ignites, forms the matrix the solver actually faces:

    A = I - gamma J          J: finite-difference Jacobian of the full equations
    P = I - gamma J_approx   J_approx: the preconditioner's Jacobian

both scaled by the solver's error weights, with gamma = step size x BDF
coefficient. cond(A) is the difficulty of the system; cond(P^-1 A) is what is
left of it after preconditioning. Four kinds of case, with one JSON file each:

    time     wall time of every step, for both solvers (no matrices formed)
    probe    the condition numbers at up to 30 steps in each phase of the same run
    variant  preconditioners that include more terms (third-body, fall-off),
             with and without the surface: does a more exact one converge faster?
    noprec   GMRES without a preconditioner, stopped after a fixed wall time

Condition numbers are compared before, during and after ignition, never at one
end time, because models are at different stages of the reaction at a given time.

    python conditioning.py run [nrepeats] [model,model]    # resumable
    python conditioning.py combine       # conditioning_data/{phases,variants,noprec}.csv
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
BETA = [1, 1, 2/3, 6/11, 12/25, 60/137]         # BDF coefficient by order
STATS = ["steps", "err_test_fails", "nonlinear_iters", "nonlinear_conv_fails",
         "jac_evals", "lin_iters", "lin_conv_fails", "lin_solve_setups", "prec_evals"]
PHASES = ["before", "during", "after"]
LABELS = {"Hydrogen": "Hydrogen", "GRI": "GRI-Mech 3.0", "A2": "A2", "C5": "C5",
          "JetA": "Jet A with NOx", "Butane": "Butane", "TwoButonane": "2-Butanone",
          "IsoButene": "Isobutene", "NHeptane": "n-Heptane", "IsoOctane": "Isooctane"}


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


def path(*parts):
    return os.path.join(direc, "_".join(parts) + ".json")


def load(p):
    with open(p) as f:
        return json.load(f)


def cell(p, *args, **kw):
    """Run one case unless its file exists; a failure is logged, not fatal."""
    if os.path.exists(p):
        return True
    try:
        out = simulate(*args, **kw)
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
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.5, 1.6 + 0.42 * max(len(shown), 7)),
                               gridspec_kw=dict(width_ratios=[1.35, 1], wspace=0.32))
    y = np.arange(len(shown))
    before = [get(m, "precon", "after", "cond_A") for m in shown]
    left = [get(m, "precon", "after", "cond_PA") for m in shown]
    a.hlines(y, left, before, color="#c9c9c9", lw=3, zorder=1)
    a.plot(before, y, "o", color=blue, ms=10, label="Without preconditioning")
    a.plot(left, y, "D", color=orange, ms=9, label="With preconditioning")
    a.set_xscale("log")
    a.set_xlim(0.4, 10 * np.nanmax(before))
    a.minorticks_off()
    a.set_yticks(y, [LABELS[m] for m in shown])
    a.set_xlabel("Condition number after ignition")
    a.grid(axis="x", color="#eeeeee")
    for solver, color, mark, label, dx in (
            ("direct", blue, "o", "Direct solver", -0.03),
            ("precon", orange, "D", "Preconditioned solver", 0.03)):
        R = np.array([[get(m, solver, p, "relative_cost") for p in PHASES] for m in shown])
        mid = np.nanmedian(R, axis=0)
        b.errorbar(np.arange(3) + dx, mid, yerr=[mid - np.nanmin(R, axis=0),
                                                 np.nanmax(R, axis=0) - mid],
                   color=color, marker=mark, ms=9, lw=2, capsize=4, label=label)
    b.set_xticks(range(3), ["Before", "During", "After"])
    b.set_xlim(-0.3, 2.3)
    b.set_ylim(bottom=0)
    b.set_xlabel("Ignition")
    b.set_ylabel("Cost per step\n(relative to before ignition)")
    b.grid(axis="y", color="#eeeeee")
    for ax, tag, x in ((a, "(a)", -0.32), (b, "(b)", -0.2)):
        ax.legend(frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.47, 1.0),
                  fontsize=12, columnspacing=1, handletextpad=0.4)
        ax.set_title(tag, loc="left", x=x)
    os.makedirs("figures", exist_ok=True)
    fig.savefig("figures/conditioning.pdf", bbox_inches="tight")
    plt.close(fig)
    print("figures/conditioning.pdf")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "run":
        sys.exit(not run(int(sys.argv[2]) if len(sys.argv) > 2 else 5,
                         sys.argv[3].split(",") if len(sys.argv) > 3 else None))
    elif cmd == "combine":
        combine()
    elif cmd == "figures":
        figures()
    else:
        print(__doc__)
