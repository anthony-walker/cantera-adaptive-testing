"""Mechanism of threshold insensitivity (B2).

1. Sparsity survival S(xi) from jth.db per model x problem (whole run and
   stiff-window restricted), with xi* percentiles of entry removal.
2. Performance (runtime/steps/nonlinear_iters) vs xi from jth.yaml,
   normalized to each model's 0ep00 run; deviation stats vs the paper's
   ~13% mean-variation claim.
3. Preconditioner condition number vs xi from jth.db (median / 90th pct of
   log10 kappa, finite guarded) and the smallest xi that moves the median
   by >0.5 decades from the 0ep00 run.
4. Banding variance decomposition of log10 speedup over conditions x
   thresholds from jpt.yaml and butane.yml.

Outputs: analysis-out/threshold_survival.csv, threshold_survival_summary.csv,
threshold_performance.csv, threshold_performance_summary.csv,
threshold_banding.csv; figures/deeper-survival-<problem>.pdf,
figures/deeper-banding-<model>.pdf.
"""
import os

import numpy as np
import matplotlib.pyplot as plt

from . import loaders, stats

PAPER_XI_LO, PAPER_XI_HI = 1e-18, 1e-1


# ----------------------------------------------------------------- helpers
def _log10_finite(x):
    x = np.asarray(x, float)
    m = np.isfinite(x) & (x > 0)
    return np.log10(x[m])


def _window_slice(d):
    """Record-index window [i0, i1+1] of the run's own stiff phase.

    stats.phase_segments indexes h (length n-1); h[k] spans records k, k+1.
    Returns (lo, hi_inclusive, startup_only) or (None, None, None).
    """
    tm, h = stats.h_series(d["time"], d["steps"])
    seg = stats.phase_segments(tm, h)
    if seg is None:
        return None, None, None
    return seg["i0"], seg["i1"] + 1, seg["startup_only"]


def _first_crossing(thr_sorted, values, predicate):
    """Smallest xi (from thr_sorted, ascending xi) whose value satisfies
    predicate. Returns (thr_tag, xi) or (None, None)."""
    for tag, xi in thr_sorted:
        v = values.get(tag)
        if v is not None and np.isfinite(v) and predicate(v):
            return tag, xi
    return None, None


# ------------------------------------------------------- part 1+3: jth.db
def survival_and_condition():
    db = loaders.data_path("jth.db")
    infos = [loaders.parse_table_name(t) for t in loaders.list_run_tables(db)]
    prec = [i for i in infos if i and not i["mass"] and i["thr_tag"]]
    groups = {}
    for i in prec:
        groups.setdefault((i["model"], i["problem"]), []).append(i)

    rows, summary = [], []
    # per (model, problem): {thr_tag: metrics}
    curves = {}
    for (model, problem), infos_g in sorted(groups.items()):
        per_thr = {}
        for info in infos_g:
            d = loaders.load_run(db, info["table"])
            nnz = d.get("nonzero_elements")
            if nnz is None or nnz.size == 0:
                continue
            lo, hi, startup_only = _window_slice(d)
            if lo is None:
                nnz_win = float("nan")
            else:
                nnz_win = float(np.nanmean(nnz[lo:hi + 1]))
            lk = _log10_finite(d.get("condition", np.array([])))
            per_thr[info["thr_tag"]] = dict(
                threshold=info["threshold"],
                mean_nnz=float(np.nanmean(nnz)),
                mean_nnz_window=nnz_win,
                startup_only=startup_only,
                n_records=int(nnz.size),
                med_log10_kappa=float(np.median(lk)) if lk.size else float("nan"),
                p90_log10_kappa=(float(np.percentile(lk, 90))
                                 if lk.size else float("nan")),
                frac_kappa_nonfinite=(
                    1.0 - lk.size / max(d["condition"].size, 1)
                    if "condition" in d else float("nan")),
            )
        base = per_thr.get("0ep00")
        if not base:
            continue
        thr_sorted = sorted(
            ((tag, m["threshold"]) for tag, m in per_thr.items()
             if m["threshold"] and m["threshold"] > 0),
            key=lambda p: p[1])
        S, S_win = {}, {}
        for tag, m in per_thr.items():
            S[tag] = m["mean_nnz"] / base["mean_nnz"]
            S_win[tag] = (m["mean_nnz_window"] / base["mean_nnz_window"]
                          if np.isfinite(m["mean_nnz_window"])
                          and np.isfinite(base["mean_nnz_window"])
                          and base["mean_nnz_window"] > 0 else float("nan"))
            rows.append(dict(
                model=model, problem=problem, thr_tag=tag,
                threshold=m["threshold"], n_records=m["n_records"],
                mean_nnz=m["mean_nnz"], survival=S[tag],
                mean_nnz_window=m["mean_nnz_window"],
                survival_window=S_win[tag],
                window_startup_only=m["startup_only"],
                med_log10_kappa=m["med_log10_kappa"],
                p90_log10_kappa=m["p90_log10_kappa"],
                frac_kappa_nonfinite=m["frac_kappa_nonfinite"],
            ))
        xi1_tag, xi1 = _first_crossing(thr_sorted, S, lambda s: s <= 0.99)
        xi5_tag, xi5 = _first_crossing(thr_sorted, S, lambda s: s <= 0.95)
        xi25_tag, xi25 = _first_crossing(thr_sorted, S, lambda s: s <= 0.75)
        med0 = base["med_log10_kappa"]
        kshift = {tag: abs(m["med_log10_kappa"] - med0)
                  for tag, m in per_thr.items()}
        kt_tag, kt = _first_crossing(thr_sorted, kshift, lambda v: v > 0.5)
        smallest_tag, smallest_xi = thr_sorted[0]
        summary.append(dict(
            model=model, problem=problem,
            S_at_smallest_xi=S.get(smallest_tag),
            smallest_xi=smallest_xi,
            xi_star_1pct=xi1, xi_star_1pct_tag=xi1_tag,
            xi_star_5pct=xi5, xi_star_5pct_tag=xi5_tag,
            xi_star_25pct=xi25, xi_star_25pct_tag=xi25_tag,
            xi_kappa_shift_0p5dec=kt, xi_kappa_shift_tag=kt_tag,
            med_log10_kappa_0ep00=med0,
            S_min=min(S.values()),
        ))
        curves[(model, problem)] = (thr_sorted, S, S_win)

    loaders.write_csv(os.path.join(loaders.OUT_DIR, "threshold_survival.csv"),
                      rows)
    loaders.write_csv(
        os.path.join(loaders.OUT_DIR, "threshold_survival_summary.csv"),
        summary)

    # figures: one per problem, all models, log-x
    problems = sorted({p for _, p in curves})
    for problem in problems:
        fig, ax = plt.subplots(figsize=(7, 4.5))
        for (model, prob), (thr_sorted, S, S_win) in sorted(curves.items()):
            if prob != problem:
                continue
            xi = np.array([x for _, x in thr_sorted])
            s = np.array([S[t] for t, _ in thr_sorted])
            sw = np.array([S_win.get(t, np.nan) for t, _ in thr_sorted])
            line, = ax.plot(xi, s, "-o", ms=3, label=model)
            ax.plot(xi, sw, "--", lw=1, alpha=0.5, color=line.get_color())
        ax.axvspan(PAPER_XI_LO, PAPER_XI_HI, color="0.9", zorder=0,
                   label="paper range")
        for lev in (0.99, 0.95, 0.75):
            ax.axhline(lev, color="0.6", lw=0.6, ls=":")
        ax.set_xscale("log")
        ax.set_xlabel(r"threshold $\xi$")
        ax.set_ylabel(r"sparsity survival $S(\xi)$ (nnz / nnz at $\xi=0$)")
        ax.set_title("%s (solid: full run, dashed: stiff window)" % problem)
        ax.legend(fontsize=7, ncol=3)
        fig.tight_layout()
        fig.savefig(os.path.join(loaders.FIG_DIR,
                                 "deeper-survival-%s.pdf" % problem))
        plt.close(fig)
    return rows, summary


# ---------------------------------------------------- part 2: performance
def performance_vs_xi():
    recs = loaders.load_yaml_flat(loaders.data_path("jth.yaml"))
    prec = [r for r in recs if not r["mass"] and r.get("thr_tag")]
    groups = {}
    for r in prec:
        groups.setdefault((r["model"], r["problem"]), {})[r["thr_tag"]] = r

    def num(r, k):
        v = r["numerical"].get(k)
        return v if isinstance(v, float) else float("nan")

    metrics = ("runtime", "steps", "nonlinear_iters")
    detail, summary = [], []
    for (model, problem), by_thr in sorted(groups.items()):
        base = by_thr.get("0ep00")
        if not base:
            continue
        ref = dict(runtime=base.get("runtime"),
                   steps=num(base, "steps"),
                   nonlinear_iters=num(base, "nonlinear_iters"))
        devs = {m: {"paper": [], "full": []} for m in metrics}
        for tag, r in sorted(by_thr.items(),
                             key=lambda kv: kv[1]["threshold"] or 0.0):
            xi = r["threshold"]
            row = dict(model=model, problem=problem, thr_tag=tag,
                       threshold=xi)
            vals = dict(runtime=r.get("runtime"),
                        steps=num(r, "steps"),
                        nonlinear_iters=num(r, "nonlinear_iters"))
            for m in metrics:
                v, rv = vals[m], ref[m]
                ratio = (v / rv if isinstance(v, float) and isinstance(rv, float)
                         and np.isfinite(v) and np.isfinite(rv) and rv > 0
                         else float("nan"))
                row[m + "_ratio"] = ratio
                if xi and xi > 0 and np.isfinite(ratio):
                    dev = abs(ratio - 1.0)
                    devs[m]["full"].append(dev)
                    if PAPER_XI_LO <= xi <= PAPER_XI_HI:
                        devs[m]["paper"].append(dev)
            detail.append(row)
        for m in metrics:
            summary.append(dict(
                model=model, problem=problem, metric=m,
                max_dev_paper_range=(max(devs[m]["paper"])
                                     if devs[m]["paper"] else float("nan")),
                mean_dev_paper_range=(float(np.mean(devs[m]["paper"]))
                                      if devs[m]["paper"] else float("nan")),
                max_dev_full_range=(max(devs[m]["full"])
                                    if devs[m]["full"] else float("nan")),
                mean_dev_full_range=(float(np.mean(devs[m]["full"]))
                                     if devs[m]["full"] else float("nan")),
                n_thr_paper=len(devs[m]["paper"]),
                n_thr_full=len(devs[m]["full"]),
            ))
    loaders.write_csv(
        os.path.join(loaders.OUT_DIR, "threshold_performance.csv"), detail)
    loaders.write_csv(
        os.path.join(loaders.OUT_DIR, "threshold_performance_summary.csv"),
        summary)
    return detail, summary


# -------------------------------------------------------- part 4: banding
def banding():
    out_rows = []
    for src in ("jpt.yaml", "butane.yml"):
        recs = loaders.load_yaml_flat(loaders.data_path(src))
        pairs = loaders.pair_yaml_baselines(recs)
        by_model = {}
        for p in pairs:
            r = p["prec"]
            if p["speedup"] is None or p["speedup"] <= 0:
                continue
            nums = tuple(r["numbers"])
            if len(nums) != 2:
                continue
            by_model.setdefault(r["model"], {}).setdefault(nums, {})[
                r["thr_tag"]] = np.log10(p["speedup"])
        for model, conds in sorted(by_model.items()):
            cond_keys = sorted(conds)
            thr_tags = sorted(
                {t for c in conds.values() for t in c},
                key=lambda t: loaders.thr_tag_to_float(t) or 0.0)
            mat = np.full((len(cond_keys), len(thr_tags)), np.nan)
            for i, ck in enumerate(cond_keys):
                for j, t in enumerate(thr_tags):
                    if t in conds[ck]:
                        mat[i, j] = conds[ck][t]
            # variance decomposition
            var_within_list, cond_means = [], []
            for i in range(mat.shape[0]):
                row = mat[i][np.isfinite(mat[i])]
                if row.size >= 2:
                    var_within_list.append(np.var(row, ddof=1))
                if row.size:
                    cond_means.append(row.mean())
            var_within = float(np.mean(var_within_list)) \
                if var_within_list else float("nan")
            var_between = float(np.var(cond_means, ddof=1)) \
                if len(cond_means) >= 2 else float("nan")
            banding_index = (var_between / var_within
                             if var_within and np.isfinite(var_within)
                             and var_within > 0 else float("nan"))
            out_rows.append(dict(
                source=src, model=model,
                n_conditions=len(cond_keys), n_thresholds=len(thr_tags),
                n_pairs=int(np.isfinite(mat).sum()),
                var_within_xi=var_within, var_between_conditions=var_between,
                banding_index=banding_index,
                mean_log10_speedup=float(np.nanmean(mat)),
                geomean_speedup=float(10.0 ** np.nanmean(mat)),
                min_log10_speedup=float(np.nanmin(mat)),
                max_log10_speedup=float(np.nanmax(mat)),
            ))
            # heatmap
            fig, ax = plt.subplots(
                figsize=(7, max(4.0, 0.07 * len(cond_keys) + 1.5)))
            im = ax.imshow(mat, aspect="auto", origin="lower",
                           cmap="viridis", interpolation="nearest")
            ax.set_xticks(range(len(thr_tags)))
            ax.set_xticklabels(thr_tags, rotation=90, fontsize=6)
            phis = [ck[0] for ck in cond_keys]
            ybounds = [i for i in range(len(phis))
                       if i == 0 or phis[i] != phis[i - 1]]
            ax.set_yticks(ybounds)
            ax.set_yticklabels([r"$\phi$=%g, T=%g" % cond_keys[i]
                                for i in ybounds], fontsize=6)
            for i in ybounds[1:]:
                ax.axhline(i - 0.5, color="w", lw=0.5)
            ax.set_xlabel(r"threshold $\xi$ tag")
            ax.set_ylabel(r"condition ($\phi$, T) sorted; labels at $\phi$ "
                          "group starts")
            ax.set_title("%s: log10 speedup (%s)" % (model, src))
            fig.colorbar(im, ax=ax, label=r"$\log_{10}$ speedup")
            fig.tight_layout()
            fig.savefig(os.path.join(loaders.FIG_DIR,
                                     "deeper-banding-%s.pdf" % model))
            plt.close(fig)
    loaders.write_csv(
        os.path.join(loaders.OUT_DIR, "threshold_banding.csv"), out_rows)
    return out_rows


def run():
    loaders.ensure_dirs()
    surv_rows, surv_summary = survival_and_condition()
    perf_detail, perf_summary = performance_vs_xi()
    band_rows = banding()

    # console headline
    print("survival: %d rows, %d model/problem summaries"
          % (len(surv_rows), len(surv_summary)))
    for s in surv_summary:
        print("  %s %s: S(min xi=%.0e)=%.3f xi*1%%=%s xi*5%%=%s xi*25%%=%s "
              "kappa-shift xi=%s"
              % (s["model"], s["problem"], s["smallest_xi"],
                 s["S_at_smallest_xi"], s["xi_star_1pct_tag"],
                 s["xi_star_5pct_tag"], s["xi_star_25pct_tag"],
                 s["xi_kappa_shift_tag"]))
    rt = [s for s in perf_summary if s["metric"] == "runtime"]
    if rt:
        print("runtime deviation vs 0ep00 (paper range): mean of means %.3f, "
              "mean of maxes %.3f"
              % (np.nanmean([s["mean_dev_paper_range"] for s in rt]),
                 np.nanmean([s["max_dev_paper_range"] for s in rt])))
    for b in band_rows:
        print("  banding %s/%s: within=%.4g between=%.4g index=%.2f"
              % (b["source"], b["model"], b["var_within_xi"],
                 b["var_between_conditions"], b["banding_index"]))
