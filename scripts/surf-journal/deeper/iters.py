"""Speed-up decomposition into fewer-steps vs cheaper-steps (module 'iters').

Aggregate decomposition over the seven paired YAML sources, per-phase windowed
iteration rates from the 16 jth.db 0ep00 pairs, and a decomposition figure.

Definitions (identical to the rest of the package):
    speedup            = runtime_mass / runtime_prec
    steps_ratio_pm     = steps_prec / steps_mass       (the paper's ratio)
    cost_per_step_ratio = speedup * steps_ratio_pm
so identically speedup = cost_per_step_ratio / steps_ratio_pm, and in logs
    log10(speedup) = log10(1/steps_ratio_pm) + log10(cost_per_step_ratio)
i.e. a fewer-steps contribution plus a cheaper-steps contribution.

Outputs:
    analysis-out/iteration_decomposition.csv
    analysis-out/iteration_decomposition_summary.csv
    analysis-out/iteration_phases.csv
    figures/deeper-speedup-decomposition.pdf
"""
import os

import numpy as np

from . import loaders, stats

import matplotlib.pyplot as plt  # backend Agg set in deeper/__init__

YAML_SOURCES = ("jth.yaml", "jet.yaml", "jr.yaml", "performance.yaml",
                "nab.yaml", "pfr.yaml", "surf_fuel.yaml")

# Okabe-Ito based categorical palette, fixed order, validated with the dataviz
# six-checks script (ALL PASS; one adjacent pair sits in the CVD 6-8 floor
# band, which is legal with the per-source marker shapes used below).
SRC_STYLE = {
    "jth.yaml": ("#0072B2", "o"),
    "jet.yaml": ("#E69F00", "s"),
    "jr.yaml": ("#009E73", "^"),
    "performance.yaml": ("#CC79A7", "D"),
    "nab.yaml": ("#56B4E9", "v"),
    "pfr.yaml": ("#D55E00", "P"),
    "surf_fuel.yaml": ("#8C6BB1", "X"),
}
C_STEPS = "#0072B2"   # fewer-steps component
C_COST = "#E69F00"    # cheaper-steps component

PROBLEM_ABBR = {"well_stirred_reactor": "WSR", "plug_flow_reactor": "PFR",
                "network_afterburner": "NAB",
                "network_combustor_exhaust": "NCE",
                "n_reactors": "NR"}

IDENTITY_TOL = 1e-9


def _num(rec, key):
    v = rec["numerical"].get(key)
    return float(v) if isinstance(v, (int, float)) else None


def _ratio(a, b):
    if a is None or b is None or not np.isfinite(a) or not np.isfinite(b) \
            or b == 0:
        return None
    return a / b


def _decomposition_rows():
    rows = []
    for src in YAML_SOURCES:
        recs = loaders.load_yaml_flat(loaders.data_path(src))
        for p in loaders.pair_yaml_baselines(recs):
            r, b = p["prec"], p["mass"]
            sp, sm = _num(r, "steps"), _num(b, "steps")
            nip, nim = _num(r, "nonlinear_iters"), _num(b, "nonlinear_iters")
            li = _num(r, "lin_iters")
            row = dict(
                source=src,
                model=r["model"],
                problem=r["problem"],
                surface=r.get("surface") or "",
                config=r.get("config") or "",
                numbers=";".join("%g" % x for x in r["numbers"]),
                thr_tag=r.get("thr_tag") or "",
                threshold=r.get("threshold"),
                variants="+".join(r["variants"]) if r["variants"] else "",
                speedup=p["speedup"],
                steps_ratio_pm=p["steps_ratio_pm"],
                cost_per_step_ratio=p["cost_per_step_ratio"],
                nonlinear_per_step_prec=_ratio(nip, sp),
                nonlinear_per_step_mass=_ratio(nim, sm),
                rhs_per_step_prec=_ratio(_num(r, "rhs_evals"), sp),
                rhs_per_step_mass=_ratio(_num(b, "rhs_evals"), sm),
                lin_per_nonlin_prec=_ratio(li, nip),
                prec_solves_per_lin_iter=_ratio(_num(r, "prec_solves"), li),
                lin_solve_setups_per_step_prec=_ratio(
                    _num(r, "lin_solve_setups"), sp),
                lin_solve_setups_per_step_mass=_ratio(
                    _num(b, "lin_solve_setups"), sm),
                prec_evals_per_step_prec=_ratio(_num(r, "prec_evals"), sp),
                err_test_fails_per_step_prec=_ratio(
                    _num(r, "err_test_fails"), sp),
                err_test_fails_per_step_mass=_ratio(
                    _num(b, "err_test_fails"), sm),
            )
            if None not in (row["speedup"], row["steps_ratio_pm"],
                            row["cost_per_step_ratio"]):
                row["identity_gap"] = abs(
                    row["speedup"]
                    - row["cost_per_step_ratio"] / row["steps_ratio_pm"])
            else:
                row["identity_gap"] = None
            rows.append(row)
    return rows


def _quartiles(vals):
    v = np.asarray([x for x in vals if x is not None and np.isfinite(x)],
                   float)
    if v.size == 0:
        return None
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    return dict(n=int(v.size), q1=float(q1), median=float(med), q3=float(q3))


def _summarize(rows):
    """Headline statistics; returns (summary_rows, printed lines)."""
    complete = [r for r in rows if r["identity_gap"] is not None]
    gaps = np.array([r["identity_gap"] for r in complete])
    n_fail = int((gaps > IDENTITY_TOL).sum())
    lines = []
    summary = []

    def add(scope, rs):
        cps = _quartiles([r["cost_per_step_ratio"] for r in rs])
        srp = _quartiles([r["steps_ratio_pm"] for r in rs])
        spd = _quartiles([r["speedup"] for r in rs])
        comp = [r for r in rs if r["identity_gap"] is not None
                and r["cost_per_step_ratio"] > 0
                and r["steps_ratio_pm"] > 0]
        n_cost_dom = sum(
            1 for r in comp
            if np.log10(r["cost_per_step_ratio"])
            > np.log10(1.0 / r["steps_ratio_pm"]))
        n_cost_gt1 = sum(1 for r in comp if r["cost_per_step_ratio"] > 1.0)
        row = dict(scope=scope, n_pairs=len(rs),
                   n_complete=len(comp),
                   cps_q1=cps and cps["q1"], cps_median=cps and cps["median"],
                   cps_q3=cps and cps["q3"],
                   steps_ratio_median=srp and srp["median"],
                   speedup_median=spd and spd["median"],
                   frac_cost_component_dominates=(
                       n_cost_dom / len(comp) if comp else None),
                   frac_cost_per_step_ratio_gt1=(
                       n_cost_gt1 / len(comp) if comp else None))
        summary.append(row)
        if cps:
            lines.append(
                "%-18s n=%4d  cost_per_step_ratio median %.3f "
                "IQR [%.3f, %.3f]  steps_ratio_pm med %.3f  speedup med %.3f  "
                "cost-component dominates %.1f%%  cps>1 %.1f%%"
                % (scope, len(comp), cps["median"], cps["q1"], cps["q3"],
                   srp["median"], spd["median"],
                   100.0 * n_cost_dom / len(comp) if comp else float("nan"),
                   100.0 * n_cost_gt1 / len(comp) if comp else float("nan")))

    add("ALL", complete)
    for src in YAML_SOURCES:
        add(src, [r for r in complete if r["source"] == src])
    lines.append("identity |speedup - cps/steps_ratio| max %.3e; "
                 "%d of %d rows exceed %.0e"
                 % (float(gaps.max()) if gaps.size else float("nan"),
                    n_fail, len(complete), IDENTITY_TOL))
    return summary, lines


def _phase_rows():
    """Windowed per-phase iteration rates for the 16 jth.db 0ep00 pairs."""
    db = loaders.data_path("jth.db")
    pairs = loaders.pair_precond_mass(db)
    w = 25
    rows = []
    for key in sorted(pairs):
        model, problem, thr_tag, variants = key
        if thr_tag != "0ep00":
            continue
        prec = loaders.load_run(db, pairs[key]["prec"]["table"])
        mass = loaders.load_run(db, pairs[key]["mass"]["table"])
        t_mid, h = stats.h_series(mass["time"], mass["steps"])
        seg = stats.phase_segments(t_mid, h)
        if seg is None:
            rows.append(dict(model=model, problem=problem, phase="no-window"))
            continue
        t0, t1 = seg["t0"], seg["t1"]
        t_common = float(min(prec["time"][-1], mass["time"][-1]))
        tp, tm = prec["time"][w:], mass["time"][w:]
        series = dict(
            nonlin_per_step_prec=(tp, stats.rolling_rate(
                prec["nonlinear_iters"], prec["steps"], w)),
            nonlin_per_step_mass=(tm, stats.rolling_rate(
                mass["nonlinear_iters"], mass["steps"], w)),
            rhs_per_step_prec=(tp, stats.rolling_rate(
                prec["rhs_evals"], prec["steps"], w)),
            rhs_per_step_mass=(tm, stats.rolling_rate(
                mass["rhs_evals"], mass["steps"], w)),
            lin_per_nonlin_prec=(tp, stats.rolling_rate(
                prec["lin_iters"], prec["nonlinear_iters"], w)),
        )
        masks = dict(
            pre=lambda t: t < t0,
            stiff=lambda t: (t >= t0) & (t <= t1),
            post=lambda t: (t > t1) & (t <= t_common),
        )
        for phase in ("pre", "stiff", "post"):
            row = dict(model=model, problem=problem, thr_tag=thr_tag,
                       phase=phase, t0=t0, t1=t1, t_common=t_common,
                       startup_only=int(seg["startup_only"]))
            for name, (t, v) in series.items():
                m = masks[phase](t) & (t <= t_common) & np.isfinite(v)
                row["med_" + name] = float(np.median(v[m])) if m.any() else None
                row["n_" + name] = int(m.sum())
            rows.append(row)
    return rows


def _figure(rows):
    fig = plt.figure(figsize=(13.0, 5.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.0], hspace=0.45,
                          wspace=0.28, left=0.06, right=0.985, top=0.86,
                          bottom=0.12)
    ax_wsr = fig.add_subplot(gs[0, 0])
    ax_pfr = fig.add_subplot(gs[1, 0])
    ax_sc = fig.add_subplot(gs[:, 1])

    # --- Panel A: stacked signed bars, jth (0ep00) and jet (0ep00 etb+efo) ---
    models = ("A1", "A2", "A3", "C1", "C5", "JP10", "R1", "R2")
    sel = {}
    for r in rows:
        if r["identity_gap"] is None:
            continue
        if r["source"] == "jth.yaml" and r["thr_tag"] == "0ep00":
            sel[("jth", r["model"], r["problem"])] = r
        if r["source"] == "jet.yaml" and r["thr_tag"] == "0ep00" \
                and r["variants"] == "efo+etb":
            sel[("jet", r["model"], r["problem"])] = r

    for ax, problem in ((ax_wsr, "well_stirred_reactor"),
                        (ax_pfr, "plug_flow_reactor")):
        x = np.arange(len(models), dtype=float)
        for off, src, hatch in ((-0.19, "jth", None), (0.19, "jet", "//")):
            for i, mdl in enumerate(models):
                r = sel.get((src, mdl, problem))
                if not r or r["steps_ratio_pm"] <= 0 \
                        or r["cost_per_step_ratio"] <= 0:
                    continue
                comp = (np.log10(1.0 / r["steps_ratio_pm"]),
                        np.log10(r["cost_per_step_ratio"]))
                up = dn = 0.0
                for val, color in zip(comp, (C_STEPS, C_COST)):
                    if val >= 0:
                        ax.bar(x[i] + off, val, 0.34, bottom=up,
                               color=color, hatch=hatch, edgecolor="black",
                               linewidth=0.4)
                        up += val
                    else:
                        ax.bar(x[i] + off, val, 0.34, bottom=dn,
                               color=color, hatch=hatch, edgecolor="black",
                               linewidth=0.4)
                        dn += val
                ax.plot(x[i] + off, np.log10(r["speedup"]), "o",
                        color="black", markersize=3.5, zorder=5)
        ax.axhline(0.0, color="0.4", linewidth=0.8)
        ax.set_xticks(x)
        ax.set_xticklabels(models)
        ax.set_ylabel(r"$\log_{10}$ factor")
        ax.set_title("%s (left bar jth, right hatched bar jet, 0ep00)"
                     % PROBLEM_ABBR[problem], fontsize=9)
        ax.grid(axis="y", color="0.9", linewidth=0.6)
        ax.set_axisbelow(True)

    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    fig.legend(handles=[
        Patch(facecolor=C_STEPS, edgecolor="black", linewidth=0.4,
              label=r"fewer steps: $\log_{10}(1/\mathrm{steps\ ratio})$"),
        Patch(facecolor=C_COST, edgecolor="black", linewidth=0.4,
              label=r"cheaper steps: $\log_{10}(\mathrm{cost/step\ ratio})$"),
        Line2D([], [], marker="o", color="black", linestyle="none",
               markersize=4, label=r"$\log_{10}$ speedup (sum)")],
        fontsize=7, loc="lower left", bbox_to_anchor=(0.05, 0.895), ncol=3,
        framealpha=0.9)

    # --- Panel B: paired scatter over every source ---
    handles = []
    for src, (color, marker) in SRC_STYLE.items():
        xs, ys = [], []
        for r in rows:
            if r["source"] != src or r["identity_gap"] is None:
                continue
            if r["steps_ratio_pm"] <= 0 or r["cost_per_step_ratio"] <= 0:
                continue
            xs.append(np.log10(1.0 / r["steps_ratio_pm"]))
            ys.append(np.log10(r["cost_per_step_ratio"]))
        if xs:
            ax_sc.scatter(xs, ys, s=16, marker=marker, facecolor=color,
                          edgecolor="white", linewidth=0.3, alpha=0.75,
                          label="%s (n=%d)" % (src.split(".")[0], len(xs)))
    xlim, ylim = (0.1, 0.8), (-0.6, 2.9)
    lims = np.array(xlim)
    for c in (0, 1, 2, 3):
        ax_sc.plot(lims, c - lims, linestyle="--", color="0.75",
                   linewidth=0.8, zorder=0)
        x_lab = max(xlim[0] + 0.02, c - (ylim[1] - 0.10))
        ax_sc.annotate(r"$%d\times$" % 10 ** c,
                       xy=(x_lab, c - x_lab + 0.05),
                       fontsize=7, color="0.45")
    ax_sc.axhline(0, color="0.55", linewidth=0.8)
    ax_sc.set_xlim(*xlim)
    ax_sc.set_ylim(*ylim)
    ax_sc.set_xlabel(
        r"fewer-steps contribution  $\log_{10}(1/\mathrm{steps\_ratio_{pm}})$")
    ax_sc.set_ylabel(
        r"cheaper-steps contribution  $\log_{10}(\mathrm{cost\_per\_step\_ratio})$")
    ax_sc.set_title("all paired runs (dashes: iso-speedup)", fontsize=9)
    ax_sc.legend(fontsize=7, loc="lower right", framealpha=0.9)
    ax_sc.grid(color="0.92", linewidth=0.6)
    ax_sc.set_axisbelow(True)

    fig.suptitle("Speed-up decomposition: fewer steps vs cheaper steps",
                 fontsize=12)
    out = os.path.join(loaders.FIG_DIR, "deeper-speedup-decomposition.pdf")
    fig.savefig(out)
    plt.close(fig)
    return out


def run():
    loaders.ensure_dirs()
    rows = _decomposition_rows()
    loaders.write_csv(
        os.path.join(loaders.OUT_DIR, "iteration_decomposition.csv"), rows)
    print("iteration_decomposition.csv: %d rows" % len(rows))

    summary, lines = _summarize(rows)
    loaders.write_csv(
        os.path.join(loaders.OUT_DIR, "iteration_decomposition_summary.csv"),
        summary)
    for ln in lines:
        print(ln)

    phase_rows = _phase_rows()
    loaders.write_csv(
        os.path.join(loaders.OUT_DIR, "iteration_phases.csv"), phase_rows)
    print("iteration_phases.csv: %d rows" % len(phase_rows))

    fig_path = _figure(rows)
    print("figure:", fig_path)
