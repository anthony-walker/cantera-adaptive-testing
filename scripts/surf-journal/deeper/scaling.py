"""Scaling exponents, direct/preconditioned crossover, and speed-up correlates.

Builds a unified pair table over the seven merged-results YAML aggregates,
fits runtime = a * n_species**p per solver on primary (0ep00) rows, solves the
crossover a_m n^p_m = a_p n^p_p, and correlates log10 speed-up against
candidate explanatory variables (end-of-run preconditioner condition number,
Jacobian sparsity, mechanism size, and the step-count ratio).

Note on 'final_condition': the YAML 'numerical.condition' is a SINGLE
end-of-run snapshot — get_numerical_stats() computes np.linalg.cond of the
thresholded preconditioner once after the run completes (near steady state,
where kappa saturates at ~1e21-1e22), and the merge keeps the first run's
numerical block. It is NOT a run-averaged kappa; a run-averaged kappa would
require the per-step sqlite tables, not the YAML aggregates.

Outputs
-------
analysis-out/speedup_table.csv         one row per prec/mass pair
analysis-out/scaling_fits.csv          power-law fits + crossover n*
analysis-out/speedup_correlations.csv  spearman/pearson/perm-p per group
figures/deeper-clocktime-scaling-<problem>.pdf
figures/deeper-correlations.pdf
"""
import os

import numpy as np
import matplotlib.pyplot as plt

from . import loaders
from . import stats

SOURCES = ("performance.yaml", "pfr.yaml", "nab.yaml", "surf_fuel.yaml",
           "jet.yaml", "jr.yaml", "jth.yaml")
MIN_DISTINCT_N = 4   # distinct mechanism sizes needed for a power-law fit
MIN_CORR_PAIRS = 8   # pairs needed before a correlation group is reported

FEATURES = (
    ("log10_final_condition",
     r"$\log_{10}$ end-of-run condition $\kappa(P)$"),
    ("sparsity", "sparsity  $1 - nnz/N^2$"),
    ("log10_n_species", r"$\log_{10}$ n_species"),
    ("log10_inv_steps_ratio", r"$\log_{10}(1/\mathrm{steps\_ratio_{pm}})$"),
)


def _f(v):
    """Float or nan (YAML numerics may be missing/non-numeric strings)."""
    if isinstance(v, bool):
        return float(v)
    return float(v) if isinstance(v, (int, float)) else float("nan")


def _fz(v):
    """Float with absent -> 0.0 (species counts)."""
    x = _f(v)
    return x if np.isfinite(x) else 0.0


def build_table():
    """One row per preconditioned/mass pair across all sources."""
    rows = []
    for src in SOURCES:
        recs = loaders.load_yaml_flat(loaders.data_path(src))
        for pr in loaders.pair_yaml_baselines(recs):
            p, m = pr["prec"], pr["mass"]
            th = p["thermo"]
            gas = _fz(th.get("gas_species"))
            surf = _fz(th.get("surface_species"))
            nz = _f(p["numerical"].get("nonzero_elements"))
            tot = _f(p["numerical"].get("total_elements"))
            sparsity = (1.0 - nz / tot) if (np.isfinite(nz) and
                                            np.isfinite(tot) and tot > 0) \
                else float("nan")
            rows.append(dict(
                source=src,
                problem=p["problem"],
                model=p["model"],
                surface=p.get("surface") or "",
                config=p.get("config") or "",
                key_prec=p["key"],
                key_mass=m["key"],
                thr_tag=p["thr_tag"] or "",
                threshold=(float("nan") if p["threshold"] is None
                           else p["threshold"]),
                variants="|".join(p["variants"]),
                primary=int(p["thr_tag"] == "0ep00"),
                gas_species=gas,
                surface_species=surf,
                n_species=gas + surf,
                n_vars=_f(th.get("n_vars")),
                runtime_prec=_f(p.get("runtime")),
                runtime_mass=_f(m.get("runtime")),
                speedup=_f(pr["speedup"]),
                steps_ratio_pm=_f(pr["steps_ratio_pm"]),
                cost_per_step_ratio=_f(pr["cost_per_step_ratio"]),
                final_condition=_f(p["numerical"].get("condition")),
                sparsity=sparsity,
                endtime_prec=_f(p.get("endtime")),
                endtime_mass=_f(m.get("endtime")),
                nruns=_f(p.get("nruns")),
            ))
    return rows


def _fit_arrays(group_rows):
    """(n, t) arrays for the two solvers; mass baselines deduplicated."""
    n_p = np.array([r["n_species"] for r in group_rows], float)
    t_p = np.array([r["runtime_prec"] for r in group_rows], float)
    seen, n_m, t_m = set(), [], []
    for r in group_rows:
        k = (r["source"], r["problem"], r["key_mass"])
        if k in seen:
            continue
        seen.add(k)
        n_m.append(r["n_species"])
        t_m.append(r["runtime_mass"])
    return n_p, t_p, np.array(n_m, float), np.array(t_m, float)


def _distinct_n(n, t):
    mask = np.isfinite(n) & np.isfinite(t) & (n > 0) & (t > 0)
    return np.unique(n[mask]).size


def _crossover(fit_prec, fit_mass):
    """n* where a_m n^p_m = a_p n^p_p."""
    if not fit_prec or not fit_mass:
        return float("nan")
    dp = fit_mass["p"] - fit_prec["p"]
    if abs(dp) < 1e-12:
        return float("nan")
    return float((fit_prec["a"] / fit_mass["a"]) ** (1.0 / dp))


def _fit_row(source, problem, arrays):
    n_p, t_p, n_m, t_m = arrays
    if _distinct_n(n_p, t_p) < MIN_DISTINCT_N or \
            _distinct_n(n_m, t_m) < MIN_DISTINCT_N:
        return None
    fp = stats.powerlaw_fit(n_p, t_p)
    fm = stats.powerlaw_fit(n_m, t_m)
    if not fp or not fm:
        return None
    return dict(
        source=source, problem=problem,
        a_prec=fp["a"], p_prec=fp["p"], p_prec_lo=fp["p_lo"],
        p_prec_hi=fp["p_hi"], r2_prec=fp["r2"], npts_prec=fp["npts"],
        a_mass=fm["a"], p_mass=fm["p"], p_mass_lo=fm["p_lo"],
        p_mass_hi=fm["p_hi"], r2_mass=fm["r2"], npts_mass=fm["npts"],
        n_crossover=_crossover(fp, fm),
    )


def fit_scaling(rows):
    """Per (source, problem) fits on primary rows, pooled fits, and figures."""
    groups = {}
    for r in rows:
        if r["primary"]:
            groups.setdefault((r["source"], r["problem"]), []).append(r)
    fit_rows, pooled_by_problem, pooled_srcs = [], {}, {}
    for (src, prob) in sorted(groups):
        row = _fit_row(src, prob, _fit_arrays(groups[(src, prob)]))
        if row:
            fit_rows.append(row)
            pooled_by_problem.setdefault(prob, []).extend(groups[(src, prob)])
            pooled_srcs.setdefault(prob, []).append(src)
    for prob in sorted(pooled_by_problem):
        arrays = _fit_arrays(pooled_by_problem[prob])
        row = _fit_row("POOLED", prob, arrays)
        if row:
            fit_rows.append(row)
            _scaling_figure(prob, arrays, row, pooled_srcs[prob])
    return fit_rows


def _scaling_figure(problem, arrays, fit, srcs):
    n_p, t_p, n_m, t_m = arrays
    fig, ax = plt.subplots(figsize=(6.0, 4.5))
    ax.loglog(n_m, t_m, "s", ms=5, mfc="none", color="tab:red",
              label="direct (mass fractions)")
    ax.loglog(n_p, t_p, "o", ms=5, mfc="none", color="tab:blue",
              label="preconditioned (moles)")
    lo = np.nanmin(np.concatenate([n_p, n_m]))
    hi = np.nanmax(np.concatenate([n_p, n_m]))
    ngrid = np.geomspace(max(lo, 1.0), hi, 200)
    ax.loglog(ngrid, fit["a_mass"] * ngrid ** fit["p_mass"], "-",
              color="tab:red",
              label=r"direct fit: $p=%.2f$ [%.2f, %.2f]" % (
                  fit["p_mass"], fit["p_mass_lo"], fit["p_mass_hi"]))
    ax.loglog(ngrid, fit["a_prec"] * ngrid ** fit["p_prec"], "-",
              color="tab:blue",
              label=r"precond fit: $p=%.2f$ [%.2f, %.2f]" % (
                  fit["p_prec"], fit["p_prec_lo"], fit["p_prec_hi"]))
    ns = fit["n_crossover"]
    if np.isfinite(ns) and 0.5 * lo <= ns <= 2.0 * hi:
        ax.axvline(ns, color="k", ls="--", lw=1,
                   label=r"crossover $n^*=%.0f$" % ns)
    elif np.isfinite(ns):
        ax.axvline(max(min(ns, 2.0 * hi), 0.5 * lo), color="k", ls=":", lw=1,
                   label=r"crossover $n^*=%.3g$ (off scale)" % ns)
    ax.set_xlabel("mechanism size $n$ (gas + surface species)")
    ax.set_ylabel("wall-clock runtime [s]")
    # Pooled fits include ONLY sources whose per-source fit passed the
    # MIN_DISTINCT_N gate -- name them rather than claiming "all sources".
    ax.set_title("Clock-time scaling: %s\n(primary 0ep00 rows; pooled over %s)"
                 % (problem.replace("_", " "),
                    ", ".join(s.replace(".yaml", "") for s in srcs)),
                 fontsize=10)
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(loaders.FIG_DIR,
                             "deeper-clocktime-scaling-%s.pdf" % problem))
    plt.close(fig)


def _features(r):
    cond = r["final_condition"]
    n = r["n_species"]
    sr = r["steps_ratio_pm"]
    return dict(
        log10_final_condition=(np.log10(cond)
                               if np.isfinite(cond) and cond > 0
                               else float("nan")),
        sparsity=r["sparsity"],
        log10_n_species=(np.log10(n) if n > 0 else float("nan")),
        log10_inv_steps_ratio=(-np.log10(sr)
                               if np.isfinite(sr) and sr > 0
                               else float("nan")),
    )


def correlations(rows):
    """Spearman/Pearson/permutation-p of log10 speedup vs each feature."""
    prim = [r for r in rows
            if r["primary"] and np.isfinite(r["speedup"]) and r["speedup"] > 0]
    groups = {}
    for r in prim:
        groups.setdefault((r["source"], r["problem"]), []).append(r)
    groups[("ALL", "ALL")] = prim
    corr_rows = []
    for (src, prob) in sorted(groups):
        rs = groups[(src, prob)]
        if len(rs) < MIN_CORR_PAIRS:
            continue
        y = np.array([np.log10(r["speedup"]) for r in rs])
        feats = [_features(r) for r in rs]
        for fkey, _ in FEATURES:
            x = np.array([f[fkey] for f in feats])
            n_used = int((np.isfinite(x) & np.isfinite(y)).sum())
            pval, rho = stats.perm_pvalue(x, y, statfn=stats.spearman)
            corr_rows.append(dict(
                source=src, problem=prob, n_pairs=len(rs), feature=fkey,
                n_used=n_used, spearman=rho, pearson=stats.pearson(x, y),
                perm_p_spearman=pval,
            ))
    _correlation_figure(prim)
    return corr_rows


def _correlation_figure(prim):
    srcs = sorted({r["source"] for r in prim})
    cmap = plt.get_cmap("tab10")
    colors = {s: cmap(i % 10) for i, s in enumerate(srcs)}
    y = np.array([np.log10(r["speedup"]) for r in prim])
    feats = [_features(r) for r in prim]
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 7.5))
    for ax, (fkey, flabel) in zip(axes.ravel(), FEATURES):
        x = np.array([f[fkey] for f in feats])
        for s in srcs:
            m = np.array([r["source"] == s for r in prim])
            ax.plot(x[m], y[m], "o", ms=4, alpha=0.65, color=colors[s],
                    label=s if ax is axes.ravel()[0] else None)
        rho = stats.spearman(x, y)
        ax.set_title(r"pooled Spearman $\rho=%.2f$" % rho, fontsize=9)
        ax.set_xlabel(flabel, fontsize=9)
        ax.set_ylabel(r"$\log_{10}$ speed-up", fontsize=9)
        ax.axhline(0.0, color="k", lw=0.6, alpha=0.5)
        ax.grid(True, alpha=0.25)
    axes.ravel()[0].legend(fontsize=7, loc="best")
    fig.suptitle("Speed-up correlates (primary 0ep00 pairs, all sources)",
                 fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(os.path.join(loaders.FIG_DIR, "deeper-correlations.pdf"))
    plt.close(fig)


def run():
    loaders.ensure_dirs()
    rows = build_table()
    loaders.write_csv(os.path.join(loaders.OUT_DIR, "speedup_table.csv"), rows)
    sp = np.array([r["speedup"] for r in rows], float)
    spp = np.array([r["speedup"] for r in rows if r["primary"]], float)
    print("table: %d pairs (%d primary); speedup range all [%.6f, %.6f], "
          "primary [%.6f, %.6f]" % (
              len(rows), int(sum(r["primary"] for r in rows)),
              np.nanmin(sp), np.nanmax(sp), np.nanmin(spp), np.nanmax(spp)))
    # Empirical crossover bracket on primary rows: quote the range AT the
    # smallest sampled n above the gap separately from the range over ALL
    # n above the gap (their minima differ; see also identity of each min).
    prim = [r for r in rows if r["primary"] and np.isfinite(r["speedup"])]
    n_arr = np.array([r["n_species"] for r in prim], float)
    s_arr = np.array([r["speedup"] for r in prim], float)
    lo_n = sorted({int(n) for n in n_arr if n <= 53})
    gap_hi = float(min(n_arr[n_arr > 53])) if np.any(n_arr > 53) else np.nan
    below = s_arr[n_arr <= 53]
    at_hi = s_arr[n_arr == gap_hi]
    above = s_arr[n_arr >= gap_hi]
    i_min = int(np.argmin(np.where(n_arr >= gap_hi, s_arr, np.inf)))
    print("crossover bracket: n<=53 (sampled %s) speedup [%.4f, %.4f]; "
          "at n=%d speedup [%.2f, %.2f]; all n>=%d speedup [%.2f, %.2f] "
          "(min at %s %s %s n=%d)" % (
              lo_n, float(np.min(below)), float(np.max(below)), int(gap_hi),
              float(np.min(at_hi)), float(np.max(at_hi)), int(gap_hi),
              float(np.min(above)), float(np.max(above)),
              prim[i_min]["source"], prim[i_min]["key_prec"],
              prim[i_min]["problem"], int(prim[i_min]["n_species"])))
    # Headline-ready statement: the three brackets must never be mixed --
    # the min over ALL n>=gap_hi is NOT attained at n=gap_hi.
    print("HEADLINE: speedup %.2f-%.2f for n=%d-%d; %.0f-%.0f at n=%d "
          "(first sampled size above the gap); %.1f-%.0f over all n>=%d"
          % (float(np.min(below)), float(np.max(below)), min(lo_n),
             max(lo_n), float(np.min(at_hi)), float(np.max(at_hi)),
             int(gap_hi), float(np.min(above)), float(np.max(above)),
             int(gap_hi)))

    fit_rows = fit_scaling(rows)
    loaders.write_csv(os.path.join(loaders.OUT_DIR, "scaling_fits.csv"),
                      fit_rows)
    for fr in fit_rows:
        print("fit %-18s %-26s p_mass=%.3f [%.3f,%.3f] "
              "p_prec=%.3f [%.3f,%.3f] n*=%.4g (r2 m=%.3f p=%.3f)" % (
                  fr["source"], fr["problem"], fr["p_mass"], fr["p_mass_lo"],
                  fr["p_mass_hi"], fr["p_prec"], fr["p_prec_lo"],
                  fr["p_prec_hi"], fr["n_crossover"], fr["r2_mass"],
                  fr["r2_prec"]))

    corr_rows = correlations(rows)
    loaders.write_csv(os.path.join(loaders.OUT_DIR,
                                   "speedup_correlations.csv"), corr_rows)
    # Which feature has the largest |spearman| within each group?  Features
    # whose |rho| ties the best (to 1e-9, e.g. sparsity vs log10_n_species
    # when sparsity is monotone in n within the group) share a tie entry
    # instead of letting FEATURES ordering pick an arbitrary winner.
    by_group = {}
    for cr in corr_rows:
        by_group.setdefault((cr["source"], cr["problem"]), []).append(cr)
    wins = {}
    for g, crs in sorted(by_group.items()):
        rhos = {c["feature"]: (abs(c["spearman"])
                               if np.isfinite(c["spearman"]) else -1.0)
                for c in crs}
        best = max(rhos.values())
        tied = sorted(f for f, v in rhos.items() if abs(v - best) <= 1e-9)
        label = tied[0] if len(tied) == 1 else "TIE(%s)" % "~".join(tied)
        wins[label] = wins.get(label, 0) + 1
        if len(tied) > 1:
            print("tie in group %s/%s: %s at |rho|=%.6f"
                  % (g[0], g[1], " ~ ".join(tied), best))
        if g == ("ALL", "ALL"):
            for c in sorted(crs, key=lambda c: -abs(c["spearman"])):
                print("pooled corr %-24s rho=%+.3f r=%+.3f p=%.2g (n=%d)" % (
                    c["feature"], c["spearman"], c["pearson"],
                    c["perm_p_spearman"], c["n_used"]))
    print("strongest-correlate wins by group:", wins)
    print("wrote speedup_table.csv, scaling_fits.csv, "
          "speedup_correlations.csv and figures")
