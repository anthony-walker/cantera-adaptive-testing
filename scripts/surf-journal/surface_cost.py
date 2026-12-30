"""Why does the catalytic surface make the integration more expensive?

Runs the performance campaign's own reactor problem (plug_flow_reactor) and
changes only the surface. Each setup separates one possible cause:

    none        no surface
    inert       surface attached, its reactions turned off: extra variables only
    base        the campaign's surface, starting bare
    adj         starts from the coverages reached after 1 us: no startup transient
    *-fast/slow coverages respond 10x faster/slower at the same production rates:
                changes stiffness while the solution should stay nearly the same

The last pair scales the site density, with rate multipliers that restore every
production rate at given coverages; only d(coverage)/dt changes. The scaling is
verified on each run, and `check` runs record the solution and the Jacobian's
largest eigenvalue so the "same solution" assumption can be tested.

Reports solver step and iteration counts, not timings. Counts shift by several
percent under tiny perturbations, so each repeat starts 0.01 K apart.

    python surface_cost.py run [nrepeats]     # resumable
    python surface_cost.py combine            # surface_cost_data/summary.csv
"""
import csv
import json
import os
import sys
import warnings

import numpy as np
import cantera as ct
import cantera_adaptive_testing.models as models
import cantera_adaptive_testing.surfaces as surfaces
from perf_ctdev import MODELS as ALL_MODELS, ENDTIME, MAX_STEPS

direc = "surface_cost_data"
MODELS = ALL_MODELS[:10]              # hydrogen to isooctane (885 variables)
FACTOR = {"fast": 0.1, "slow": 10.0}  # site-density scaling
SETUPS = ["none", "inert", "base", "adj", "base-fast", "base-slow", "adj-fast", "adj-slow"]
SOLVERS = ["direct", "precon"]
T_ADJ = 1e-6                          # s, when the adjusted coverages are taken
GRID = np.logspace(-11, -3, 33)       # s, where histories are recorded
STATS = ["steps", "err_test_fails", "nonlinear_iters", "nonlinear_conv_fails",
         "jac_evals", "lin_iters", "lin_solve_setups", "prec_evals"]
ReactorSurface = ct.ReactorSurface


def set_response(surf, f):
    """Scale site density by f, keeping production rates at given coverages."""
    start = surf.coverages.copy()
    surf.coverages = np.ones(surf.n_species) / surf.n_species
    before = surf.net_production_rates.copy()
    surf.site_density *= f
    for i, r in enumerate(surf.reactions()):
        if "sticking" not in r.rate.type:   # sticking rates have no such dependence
            order = sum(v for k, v in {**r.reactants, **r.orders}.items()
                        if k in surf.species_names)
            surf.set_multiplier(f ** -order, i)
    error = np.max(np.abs(surf.net_production_rates - before)) / np.max(np.abs(before))
    surf.coverages = start
    if error > 1e-10:
        raise RuntimeError(f"production rates changed by {error:.1e}")


def simulate(model, surf_name, setup, solver, dT, integrate, coverages=None):
    """Build the campaign's problem with this surface setup; call integrate(net, surface)."""
    base, _, speed = setup.partition("-")
    held = {}

    def make_surface(surf, r, A=None):
        if base == "adj":
            surf.coverages = coverages
        if speed:
            set_response(surf, FACTOR[speed])
        held["surface"] = ReactorSurface(surf, r, A=A)
        return held["surface"]

    cfg = (dict(preconditioned=False, moles=False) if solver == "direct"
           else dict(preconditioned=True, threshold=0.0))
    m = getattr(models, model)(runtype="performance", endtime=ENDTIME, max_steps=MAX_STEPS,
                               log=False, inert_surface=setup == "inert", **cfg)
    m.options["T"] += dT
    if setup != "none":
        m.add_surface(getattr(surfaces, surf_name)())
    out = {}
    m.run_integration = lambda: out.update(integrate(m.net, held.get("surface")))
    ct.ReactorSurface = make_surface
    try:
        m.plug_flow_reactor()
    finally:
        ct.ReactorSurface = ReactorSurface
    return out


def counts(net, _):
    times, rows = [], []
    while net.time < ENDTIME:
        net.step()
        stats = net.solver_stats
        times.append(net.time)
        rows.append([int(stats.get(k, 0)) for k in STATS])
    idx = np.searchsorted(times, GRID).clip(0, len(times) - 1)
    return {"n_vars": net.n_vars, "final": dict(zip(STATS, rows[-1])),
            "history": {k: [rows[i][j] for i in idx] for j, k in enumerate(STATS)}}


def solution(net, surface):
    names = [net.component_name(i) for i in range(net.n_vars)]
    iT = next(i for i, n in enumerate(names) if "temperature" in n)
    T, cov, eig = [], [], []
    for i, t in enumerate(GRID):
        net.advance(t)
        T.append(float(net.get_state()[iT]))
        if surface is not None:
            cov.append(surface.phase.coverages.tolist())
        if i % 8 == 0:
            w = np.linalg.eigvals(net.finite_difference_jacobian)
            eig.append([float(t), float(np.max(-w.real))])
    return {"n_vars": net.n_vars, "T": T, "coverages": cov, "eig": eig}


def adjusted(net, surface):
    net.advance(T_ADJ)
    return {"coverages": np.clip(surface.phase.coverages, 0, None).tolist()}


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


def run(nrepeats, chosen=MODELS):
    warnings.simplefilter("ignore")
    os.makedirs(direc, exist_ok=True)
    ok = True
    for model, surf in chosen:
        p = path(model, "adjusted")
        if not cell(p, model, surf, "base", "direct", 0.0, adjusted):
            ok = False
            continue
        cov = load(p)["coverages"]
        for setup in SETUPS:
            ok &= cell(path(model, setup, "check"), model, surf, setup, "direct", 0.0,
                       solution, cov)
            for solver in SOLVERS:
                for k in range(nrepeats):
                    ok &= cell(path(model, setup, solver, f"r{k}"), model, surf, setup, solver,
                               0.01 * k, counts, cov)
    return ok


def combine():
    """One row per model, setup and solver: mean counts, their spread, and how
    far the solution moved from the same start with the normal response."""
    rows = []
    for model, _ in MODELS:
        for setup in SETUPS:
            base, _, speed = setup.partition("-")
            extra = {}
            if os.path.exists(path(model, setup, "check")):
                c = load(path(model, setup, "check"))
                extra["max_eig_end"] = f"{c['eig'][-1][1]:.3e}"
                if speed and os.path.exists(path(model, base, "check")):
                    ref = load(path(model, base, "check"))
                    late = GRID >= T_ADJ
                    extra["dT_max_K"] = f"{np.max(np.abs(np.subtract(c['T'], ref['T']))):.3f}"
                    d = np.abs(np.subtract(c["coverages"], ref["coverages"]))
                    extra["dcov_max_after_1us"] = f"{d[late].max():.4f}"
            for solver in SOLVERS:
                runs = []
                while os.path.exists(path(model, setup, solver, f"r{len(runs)}")):
                    runs.append(load(path(model, setup, solver, f"r{len(runs)}"))["final"])
                if not runs:
                    continue
                row = dict(model=model, setup=setup, solver=solver, repeats=len(runs))
                for k in STATS:
                    row[k] = round(float(np.mean([r[k] for r in runs])), 1)
                row["steps_sd"] = round(float(np.std([r["steps"] for r in runs])), 1)
                row["lin_per_nonlin"] = round(row["lin_iters"] / row["nonlinear_iters"], 3)
                rows.append({**row, **extra})
    if not rows:
        raise SystemExit("no surface_cost runs found")
    fields = ["model", "setup", "solver", "repeats", *STATS, "steps_sd", "lin_per_nonlin",
              "max_eig_end", "dT_max_K", "dcov_max_after_1us"]
    with open(os.path.join(direc, "summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fields)
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows -> {direc}/summary.csv")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "run":
        sys.exit(not run(int(sys.argv[2]) if len(sys.argv) > 2 else 5))
    elif cmd == "combine":
        combine()
    else:
        print(__doc__)
