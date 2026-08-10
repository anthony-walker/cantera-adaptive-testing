"""B4: series vs parallel reactor-network mechanism analysis.

Data: four YAML aggregates with in-file mass (direct dense LU) baselines;
keys encode config (series/parallel) and N = numbers[0]; problem is always
'n_reactors'.

IMPORTANT provenance correction (verified against file metadata): series.yaml
is NOT GRI+PlatinumLarge despite its historical designation. Its recorded
config blocks carry surface:'' / sphase:'' (no surface keys in thermo), its
per-reactor Jacobian dimension is exactly 54 = 1 + 53 gas species at every N
(identical to series-nosurf.yaml; sqrt(total_elements)/N == 54), and its run
date is 09-03-23 — one day after the config-identical gas-only
series-nosurf.yaml (08-03-23). The genuinely surface-bearing series-a2.yaml
records surface:'Pt(9):0.1' / sphase:'surface-large'. So series.yaml is
labeled here as GRI gas-only 2023-03-09 runs, and the series-config
prec-step explosion it shows (absent from the 03-08 twin) correlates with
run date / code version, NOT with surface chemistry. A direct cross-file
comparison at matched (config, N) is written to
analysis-out/network_series_vs_nosurf.csv to quantify this.

Outputs:
  analysis-out/network_scaling.csv  per (dataset, model, config, N) row with
      both solvers' counters, cost_per_step, paired ratios, and the
      preconditioned runs' sparsity / condition columns.
  analysis-out/network_fits.csv     power-law fits t = a * N**p (runtime and
      cost_per_step per dataset/config/solver; a/p/r2/p_lo/p_hi columns) plus
      Spearman trends of sparsity and log10(condition) vs N (dedicated
      rho / perm_p columns).
  analysis-out/network_series_vs_nosurf.csv  series.yaml (03-09) vs
      series-nosurf.yaml (03-08) ratios at matched (config, N).
  figures/deeper-network-speedup-vs-N.pdf
  figures/deeper-network-steps-vs-N.pdf
  figures/deeper-network-cost-per-step.pdf
"""
import math

import numpy as np
import matplotlib.pyplot as plt

from . import loaders, stats

# Labels reflect verified metadata: series.yaml is gas-only GRI (see module
# docstring), distinguished from series-nosurf.yaml only by run date.
DATASETS = (
    ("series.yaml", "GRI 03-09 (gas-only)"),
    ("series-a2.yaml", "A2+Pt surface"),
    ("series-nosurf.yaml", "GRI 03-08 (gas-only)"),
    ("series-nosurf-a2.yaml", "A2 gas-only"),
)
CONFIGS = ("series", "parallel")
COUNTERS = ("steps", "nonlinear_iters", "rhs_evals")


def _num(rec, key):
    v = rec["numerical"].get(key)
    return v if isinstance(v, float) else None


def _n_of(rec):
    nums = rec.get("numbers") or []
    return int(nums[0]) if nums else None


def _safe_div(a, b):
    if a is None or b is None or not b:
        return None
    return a / b


def _log10_finite(v):
    if v is None or not math.isfinite(v) or v <= 0:
        return None
    return math.log10(v)


def _collect(source):
    """Rows keyed (model, config, N) with mass_*/prec_* fields for one file."""
    records = loaders.load_yaml_flat(loaders.data_path(source))
    records = [r for r in records if r["problem"] == "n_reactors"
               and r.get("config") in CONFIGS and _n_of(r)]
    pairs = loaders.pair_yaml_baselines(records)
    rows = {}
    for p in pairs:
        prec, mass = p["prec"], p["mass"]
        n = _n_of(prec)
        row = dict(dataset=source, model=prec["model"],
                   config=prec["config"], N=n)
        for tag, rec in (("mass", mass), ("prec", prec)):
            rt = rec.get("runtime")
            row[tag + "_runtime"] = rt
            for c in COUNTERS:
                row["%s_%s" % (tag, c)] = _num(rec, c)
            row[tag + "_cost_per_step"] = _safe_div(rt, _num(rec, "steps"))
        row["speedup"] = p["speedup"]
        row["steps_ratio_pm"] = p["steps_ratio_pm"]
        row["cost_per_step_ratio"] = p["cost_per_step_ratio"]
        # Preconditioner structure (thresholded P, pre-ILUT).
        nnz = _num(prec, "nonzero_elements")
        tot = _num(prec, "total_elements")
        row["nnz"] = nnz
        row["sparsity"] = (1.0 - nnz / tot) \
            if (nnz is not None and tot is not None and tot != 0) else None
        cond = _num(prec, "condition")
        row["condition"] = cond
        row["log10_condition"] = _log10_finite(cond)
        rows[(prec["model"], prec["config"], n)] = row
    return [rows[k] for k in sorted(rows)]


def _series_of(rows, config, field):
    """(N, value) arrays for one config, sorted by N, None -> nan."""
    sel = sorted((r["N"], r.get(field)) for r in rows if r["config"] == config)
    n = np.array([s[0] for s in sel], float)
    v = np.array([np.nan if s[1] is None else s[1] for s in sel], float)
    return n, v


def _fit_row(dataset, model, config, solver, metric, n, v, fit_range="all"):
    if fit_range == "Nge2":
        keep = np.asarray(n, float) >= 2
        n, v = np.asarray(n, float)[keep], np.asarray(v, float)[keep]
    fit = stats.powerlaw_fit(n, v)
    row = dict(dataset=dataset, model=model, config=config, solver=solver,
               metric=metric, kind="powerlaw", fit_range=fit_range)
    if fit:
        row.update(a=fit["a"], p=fit["p"], r2=fit["r2"],
                   p_lo=fit["p_lo"], p_hi=fit["p_hi"], npts=fit["npts"])
    return row


def _trend_row(dataset, model, config, metric, n, v):
    pval, rho = stats.perm_pvalue(n, v, statfn=stats.spearman, n=5000)
    return dict(dataset=dataset, model=model, config=config, solver="prec",
                metric=metric, kind="spearman_vs_N", fit_range="all",
                rho=rho, perm_p=pval,
                npts=int(np.isfinite(np.asarray(v, float)).sum()))


def _rng_str(vals):
    vals = [v for v in vals if v is not None and math.isfinite(v)]
    if not vals:
        return "n/a"
    return "%.4g-%.4g" % (min(vals), max(vals))


def _cross_compare(rows_a, rows_b, name_a, name_b):
    """Ratios name_a/name_b at matched (config, N); rows from _collect."""
    idx_b = {(r["config"], r["N"]): r for r in rows_b}
    out = []
    for ra in sorted(rows_a, key=lambda r: (r["config"], r["N"])):
        rb = idx_b.get((ra["config"], ra["N"]))
        if not rb:
            continue
        out.append(dict(
            config=ra["config"], N=ra["N"],
            prec_runtime_ratio=_safe_div(ra["prec_runtime"],
                                         rb["prec_runtime"]),
            prec_steps_ratio=_safe_div(ra["prec_steps"], rb["prec_steps"]),
            mass_runtime_ratio=_safe_div(ra["mass_runtime"],
                                         rb["mass_runtime"]),
            mass_steps_ratio=_safe_div(ra["mass_steps"], rb["mass_steps"]),
            nnz_a=ra["nnz"], nnz_b=rb["nnz"],
            log10cond_a=ra["log10_condition"],
            log10cond_b=rb["log10_condition"],
            dataset_a=name_a, dataset_b=name_b,
        ))
    return out


def run():
    loaders.ensure_dirs()
    all_rows = []
    fit_rows = []
    per_ds = {}
    for source, label in DATASETS:
        rows = _collect(source)
        per_ds[source] = rows
        all_rows.extend(rows)
        model = rows[0]["model"] if rows else "?"
        for config in CONFIGS:
            for solver in ("mass", "prec"):
                for metric in ("runtime", "cost_per_step"):
                    n, v = _series_of(rows, config, "%s_%s" % (solver, metric))
                    for fr in ("all", "Nge2"):
                        fit_rows.append(_fit_row(
                            source, model, config, solver, metric, n, v, fr))
            for metric in ("sparsity", "log10_condition"):
                n, v = _series_of(rows, config, metric)
                fit_rows.append(_trend_row(source, model, config, metric, n, v))

    fields = ["dataset", "model", "config", "N",
              "mass_runtime", "mass_steps", "mass_nonlinear_iters",
              "mass_rhs_evals", "mass_cost_per_step",
              "prec_runtime", "prec_steps", "prec_nonlinear_iters",
              "prec_rhs_evals", "prec_cost_per_step",
              "speedup", "steps_ratio_pm", "cost_per_step_ratio",
              "nnz", "sparsity", "condition", "log10_condition"]
    scal_path = loaders.OUT_DIR + "/network_scaling.csv"
    loaders.write_csv(scal_path, all_rows, fields)
    fit_path = loaders.OUT_DIR + "/network_fits.csv"
    loaders.write_csv(
        fit_path, fit_rows,
        ["dataset", "model", "config", "solver", "metric", "kind",
         "fit_range", "a", "p", "r2", "p_lo", "p_hi", "rho", "perm_p",
         "npts"])

    # Cross-file confound check: series.yaml (03-09) vs series-nosurf.yaml
    # (03-08) — identical recorded configs (gas-only GRI), different run
    # dates. Ratios quantify the series-config prec anomaly.
    cross = _cross_compare(per_ds["series.yaml"],
                           per_ds["series-nosurf.yaml"],
                           "series.yaml", "series-nosurf.yaml")
    cross_path = loaders.OUT_DIR + "/network_series_vs_nosurf.csv"
    loaders.write_csv(
        cross_path, cross,
        ["config", "N", "prec_runtime_ratio", "prec_steps_ratio",
         "mass_runtime_ratio", "mass_steps_ratio", "nnz_a", "nnz_b",
         "log10cond_a", "log10cond_b", "dataset_a", "dataset_b"])

    colors = {s: c for (s, _), c in zip(
        DATASETS, plt.rcParams["axes.prop_cycle"].by_key()["color"])}
    styles = {"parallel": "-", "series": "--"}

    # Figure 1: paired speedup vs N, all datasets, both configs.
    fig, ax = plt.subplots(figsize=(7, 5))
    for source, label in DATASETS:
        for config in CONFIGS:
            n, v = _series_of(per_ds[source], config, "speedup")
            if n.size:
                ax.plot(n, v, styles[config], color=colors[source],
                        marker="o", ms=3, label="%s %s" % (label, config))
    ax.axhline(1.0, color="gray", lw=0.8, zorder=0)
    ax.set_yscale("log")
    ax.set_xlabel("number of reactors N")
    ax.set_ylabel("speedup = runtime$_{mass}$ / runtime$_{prec}$")
    ax.set_title("Preconditioned vs direct speedup for reactor networks")
    ax.legend(fontsize=8, ncol=2)
    fig.tight_layout()
    fig.savefig(loaders.FIG_DIR + "/deeper-network-speedup-vs-N.pdf")
    plt.close(fig)

    # Figures 2 and 3: per-dataset panels, both solvers x both configs.
    for field, fname, ylab, title in (
            ("steps", "deeper-network-steps-vs-N.pdf", "CVODES steps",
             "Time steps vs network size"),
            ("cost_per_step", "deeper-network-cost-per-step.pdf",
             "runtime / steps [s]", "Cost per step vs network size")):
        fig, axes = plt.subplots(2, 2, figsize=(9, 7), sharex=False)
        for ax, (source, label) in zip(axes.ravel(), DATASETS):
            for solver, color in (("mass", "tab:red"), ("prec", "tab:blue")):
                for config in CONFIGS:
                    n, v = _series_of(per_ds[source], config,
                                      "%s_%s" % (solver, field))
                    if n.size:
                        ax.plot(n, v, styles[config], color=color, marker="o",
                                ms=3, label="%s %s" % (solver, config))
            ax.set_yscale("log")
            ax.set_title(label, fontsize=10)
            ax.set_xlabel("N")
            ax.set_ylabel(ylab)
            ax.legend(fontsize=7)
        fig.suptitle(title)
        fig.tight_layout()
        fig.savefig(loaders.FIG_DIR + "/" + fname)
        plt.close(fig)

    # Console summary for headline extraction.
    for source, label in DATASETS:
        rows = per_ds[source]
        for config in CONFIGS:
            sel = [r for r in rows if r["config"] == config]
            if not sel:
                continue
            top = max(sel, key=lambda r: r["N"])
            print("%s %s: maxN=%d speedup=%.4g steps_ratio_pm=%.4g "
                  "cps_ratio=%.4g sparsity=%s log10cond=%s"
                  % (source, config, top["N"], top["speedup"] or float("nan"),
                     top["steps_ratio_pm"] or float("nan"),
                     top["cost_per_step_ratio"] or float("nan"),
                     top["sparsity"], top["log10_condition"]))
            print("  ranges: mass_steps %s | prec_steps %s (Nge2 %s) | "
                  "log10cond %s (Nge2 %s)" % (
                      _rng_str([r["mass_steps"] for r in sel]),
                      _rng_str([r["prec_steps"] for r in sel]),
                      _rng_str([r["prec_steps"] for r in sel if r["N"] >= 2]),
                      _rng_str([r["log10_condition"] for r in sel]),
                      _rng_str([r["log10_condition"] for r in sel
                                if r["N"] >= 2])))
    print("cross series.yaml / series-nosurf.yaml at matched (config, N):")
    for config in CONFIGS:
        sel = [c for c in cross if c["config"] == config]
        ge2 = [c for c in sel if c["N"] >= 2]
        for name, subset in (("all", sel), ("Nge2", ge2)):
            if not subset:
                continue
            print("  %s [%s]: prec_rt %s | prec_steps %s | mass_rt %s | "
                  "mass_steps %s" % (
                      config, name,
                      _rng_str([c["prec_runtime_ratio"] for c in subset]),
                      _rng_str([c["prec_steps_ratio"] for c in subset]),
                      _rng_str([c["mass_runtime_ratio"] for c in subset]),
                      _rng_str([c["mass_steps_ratio"] for c in subset])))
    for fr in fit_rows:
        if fr.get("kind") == "powerlaw" and "p" in fr:
            print("fit %(dataset)s %(config)s %(solver)s %(metric)s "
                  "[%(fit_range)s]: p=%(p).3f [%(p_lo).3f, %(p_hi).3f] "
                  "r2=%(r2).3f" % fr)
        elif fr.get("kind") == "spearman_vs_N" and "rho" in fr:
            print("trend %(dataset)s %(config)s %(metric)s vs N: "
                  "rho=%(rho).3f perm_p=%(perm_p).4f n=%(npts)d" % fr)
    print("wrote", scal_path)
    print("wrote", fit_path)
    print("wrote", cross_path)
