"""Localize WHERE the direct solver loses time steps, and how preconditioner
conditioning aligns with step size (paper behaviors B5 step-driven claim, B1
conditioning).

For every jth.db pair at thr_tag '0ep00' (8 models x 2 problems) and every
jet.db pair (all 4 approximation variants):

1. h(t) for both solvers via stats.h_series.
2. Stiff window via stats.phase_segments on the MASS run's h.
3. Step loss: cumulative steps of both runs interpolated (np.interp) onto the
   common window [0, min(T_end)]; excess(t) = S_mass(t) - S_prec(t); shares of
   the final excess accrued pre-window / in-window / post-window.
4. kappa alignment (precond runs only): Spearman/Pearson of dlog10(kappa) vs
   dlog10(h) on successive records; same diff-correlation for log10 fro_norm;
   level correlation of sparsity fraction vs h; eigen-proxy pseudo-stiffness
   max(a,b)/max(min(a,b),1e-300) with a=|1-min_eig|, b=|1-max_eig|.

Alignment convention: the per-interval h from stats.h_series (interval i spans
records i -> i+1) is attributed to the record that ends it, so record j>=1
carries h[j-1] and kappa[j]; successive diffs of both log series are then
index-aligned.

Sparsity fraction is defined as the fraction of ZERO entries in the
thresholded preconditioner: 1 - nonzero_elements/total_elements.

Outputs: analysis-out/step_loss.csv, analysis-out/kappa_alignment.csv,
figures/deeper-h-of-t-<model>-<problem>.pdf (16 jth.db 0ep00 pairs).
"""
import os

import numpy as np
import matplotlib.pyplot as plt

from . import loaders
from . import stats

WSR_BAND = (3e-5, 7e-5)  # expected ignition-transient band for these WSR runs


def _log10_pos(x):
    """log10 over strictly positive finite entries, nan elsewhere."""
    x = np.asarray(x, float)
    ok = np.isfinite(x) & (x > 0)
    out = np.full(x.shape, np.nan)
    out[ok] = np.log10(x[ok])
    return out


def _fmt_variants(variants):
    return "+".join(variants) if variants else "none"


def _step_loss_row(db_label, key, prec, mass, seg, caveats):
    """Step-accounting on the common window [0, min(T_end)]."""
    model, problem, thr_tag, variants = key
    tm, sm = mass["time"], mass["steps"]
    tp, sp = prec["time"], prec["steps"]
    T = float(min(tm[-1], tp[-1]))

    # Sanity: cumulative time diffs must rebuild the final time.
    for name, tt in (("mass", tm), ("prec", tp)):
        recon = tt[0] + np.sum(np.diff(tt))
        if abs(recon - tt[-1]) > 1e-9 * max(abs(tt[-1]), 1e-300):
            caveats.append("%s %s/%s %s: sum(diff(time)) mismatch (%g vs %g)"
                           % (db_label, model, problem, name, recon, tt[-1]))

    def excess_at(t):
        return float(np.interp(t, tm, sm) - np.interp(t, tp, sp))

    steps_mass_T = float(np.interp(T, tm, sm))
    steps_prec_T = float(np.interp(T, tp, sp))
    ratio_pm = steps_prec_T / steps_mass_T if steps_mass_T > 0 else np.nan
    x0, xT = excess_at(0.0), excess_at(T)
    denom = xT - x0

    if seg is not None:
        t0 = float(np.clip(seg["t0"], 0.0, T))
        t1 = float(np.clip(seg["t1"], 0.0, T))
        startup_only = bool(seg["startup_only"])
    else:
        t0 = t1 = np.nan
        startup_only = None
        caveats.append("%s %s/%s: phase_segments returned None (no window)"
                       % (db_label, model, problem))

    if seg is not None and abs(denom) > 0:
        share_pre = (excess_at(t0) - x0) / denom
        share_win = (excess_at(t1) - excess_at(t0)) / denom
        share_post = (xT - excess_at(t1)) / denom
        ssum = share_pre + share_win + share_post
        if abs(ssum - 1.0) > 1e-6:
            caveats.append("%s %s/%s: excess shares sum to %.8f != 1"
                           % (db_label, model, problem, ssum))
    else:
        share_pre = share_win = share_post = np.nan
        if seg is not None:
            caveats.append("%s %s/%s: zero net excess on common window; "
                           "shares undefined" % (db_label, model, problem))
    if denom < 0:
        caveats.append("%s %s/%s (%s): NEGATIVE excess (%g) -- prec took more "
                       "steps than mass on common window"
                       % (db_label, model, problem, _fmt_variants(variants),
                          denom))
    if seg is not None and problem == "well_stirred_reactor" and \
            not (t1 >= WSR_BAND[0] and t0 <= WSR_BAND[1]):
        caveats.append("%s %s/%s (%s): stiff window [%.3g, %.3g] does not "
                       "overlap %.0e..%.0e s band"
                       % (db_label, model, problem, _fmt_variants(variants),
                          t0, t1, WSR_BAND[0], WSR_BAND[1]))

    return dict(
        db=db_label, model=model, problem=problem,
        variants=_fmt_variants(variants), T_common=T,
        steps_mass=steps_mass_T, steps_prec=steps_prec_T,
        steps_ratio_pm=ratio_pm, excess_total=xT,
        excess_share_pre=share_pre, excess_share_window=share_win,
        excess_share_post=share_post, window_t0=t0, window_t1=t1,
        startup_only=startup_only,
    )


def _kappa_row(db_label, key, prec, h_prec):
    """Correlations of preconditioner metrics with step size (prec run only).

    h_prec is the per-interval h from stats.h_series; record j>=1 carries
    h_prec[j-1] so that all per-record series below are index-aligned.
    """
    model, problem, thr_tag, variants = key
    lk = _log10_pos(prec["condition"])[1:]          # records 1..n-1
    lh = _log10_pos(h_prec)                          # intervals -> records 1..
    lf = _log10_pos(prec["fro_norm"])[1:]
    with np.errstate(invalid="ignore"):
        sparsity = 1.0 - prec["nonzero_elements"] / prec["total_elements"]
    sparsity = sparsity[1:]

    dk, dh, df = np.diff(lk), np.diff(lh), np.diff(lf)
    a = np.abs(1.0 - prec["min_eigenvalue"])
    b = np.abs(1.0 - prec["max_eigenvalue"])
    # Ratio in log10 space to avoid float overflow when min(a,b) is tiny;
    # median/min/max commute with the monotone 10** transform.
    hi = _log10_pos(np.maximum(a, b))
    lo = _log10_pos(np.maximum(np.minimum(a, b), 1e-300))
    lps = hi - lo
    lps = lps[np.isfinite(lps)]
    with np.errstate(over="ignore"):
        ps = 10.0 ** lps  # inf where the ratio exceeds float range
    lk_fin = lk[np.isfinite(lk)]

    return dict(
        run="%s:%s" % (db_label, prec["_table"]),
        spearman_dk_dh=stats.spearman(dk, dh),
        pearson_dk_dh=stats.pearson(dk, dh),
        spearman_sparsity_h=stats.spearman(sparsity, lh),
        median_pseudostiffness=float(10.0 ** np.median(lps))
        if lps.size else np.nan,
        logk_min=float(lk_fin.min()) if lk_fin.size else np.nan,
        logk_max=float(lk_fin.max()) if lk_fin.size else np.nan,
        # extras beyond the required columns
        spearman_dfro_dh=stats.spearman(df, dh),
        pearson_dfro_dh=stats.pearson(df, dh),
        pseudostiffness_min=float(ps.min()) if ps.size else np.nan,
        pseudostiffness_max=float(ps.max()) if ps.size else np.nan,
        n_records=int(prec["time"].size),
        db=db_label, model=model, problem=problem,
        variants=_fmt_variants(variants),
    )


def _figure(model, problem, prec, mass, hm_t, hm, hp_t, hp, seg):
    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    ax.semilogy(hm_t, hm, color="tab:blue", lw=0.9,
                label="direct (mass) h")
    ax.semilogy(hp_t, hp, color="tab:orange", lw=0.9,
                label="preconditioned h")
    if seg is not None:
        ax.axvspan(seg["t0"], seg["t1"], color="grey", alpha=0.25,
                   label="stiff window (mass)")
    ax.set_xlabel("simulation time [s]")
    ax.set_ylabel("step size h [s]")
    ax.set_title("%s %s (jth.db, 0ep00)" % (model, problem))

    ax2 = ax.twinx()
    lk = _log10_pos(prec["condition"])
    ok = np.isfinite(lk)
    ax2.plot(prec["time"][ok], lk[ok], color="tab:green", lw=0.8, alpha=0.7,
             label=r"log10 $\kappa$(P) (precond)")
    ax2.set_ylabel(r"log10 condition number $\kappa$(P)")

    handles1, labels1 = ax.get_legend_handles_labels()
    handles2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(handles1 + handles2, labels1 + labels2, loc="lower right",
              fontsize=8)
    fig.tight_layout()
    out = os.path.join(loaders.FIG_DIR,
                       "deeper-h-of-t-%s-%s.pdf" % (model, problem))
    fig.savefig(out)
    plt.close(fig)
    return out


def _iter_pairs():
    """Yield (db_label, db_path, key, pair, make_fig) for the required pairs."""
    jth = loaders.data_path("jth.db")
    for key, pair in sorted(loaders.pair_precond_mass(jth).items()):
        if key[2] == "0ep00":
            yield "jth", jth, key, pair, True
    jet = loaders.data_path("jet.db")
    for key, pair in sorted(loaders.pair_precond_mass(jet).items()):
        yield "jet", jet, key, pair, False


def run():
    loaders.ensure_dirs()
    step_rows, kappa_rows, caveats, figures = [], [], [], []

    for db_label, db_path, key, pair, make_fig in _iter_pairs():
        prec = loaders.load_run(db_path, pair["prec"]["table"])
        mass = loaders.load_run(db_path, pair["mass"]["table"])
        prec["_table"] = pair["prec"]["table"]
        for tag, run_ in (("prec", prec), ("mass", mass)):
            for w in run_["_warnings"]:
                if "record_steps" not in w:  # row-count note is expected noise
                    caveats.append("%s %s %s: loader warning: %s"
                                   % (db_label, key, tag, w))

        hm_t, hm = stats.h_series(mass["time"], mass["steps"])
        hp_t, hp = stats.h_series(prec["time"], prec["steps"])
        seg = stats.phase_segments(hm_t, hm)

        step_rows.append(_step_loss_row(db_label, key, prec, mass, seg,
                                        caveats))
        kappa_rows.append(_kappa_row(db_label, key, prec, hp))
        if make_fig:
            figures.append(_figure(key[0], key[1], prec, mass,
                                   hm_t, hm, hp_t, hp, seg))

    step_fields = ["db", "model", "problem", "variants", "T_common",
                   "steps_mass", "steps_prec", "steps_ratio_pm",
                   "excess_total", "excess_share_pre", "excess_share_window",
                   "excess_share_post", "window_t0", "window_t1",
                   "startup_only"]
    kappa_fields = ["run", "spearman_dk_dh", "pearson_dk_dh",
                    "spearman_sparsity_h", "median_pseudostiffness",
                    "logk_min", "logk_max", "spearman_dfro_dh",
                    "pearson_dfro_dh", "pseudostiffness_min",
                    "pseudostiffness_max", "n_records", "db", "model",
                    "problem", "variants"]
    step_csv = os.path.join(loaders.OUT_DIR, "step_loss.csv")
    kappa_csv = os.path.join(loaders.OUT_DIR, "kappa_alignment.csv")
    loaders.write_csv(step_csv, step_rows, step_fields)
    loaders.write_csv(kappa_csv, kappa_rows, kappa_fields)

    # ---- console summary -------------------------------------------------
    def _finite(vals):
        arr = np.asarray([v for v in vals if v is not None], float)
        return arr[np.isfinite(arr)]

    print("pairs analyzed: %d (jth 0ep00: %d, jet: %d); figures: %d"
          % (len(step_rows),
             sum(r["db"] == "jth" for r in step_rows),
             sum(r["db"] == "jet" for r in step_rows), len(figures)))
    for phase in ("pre", "window", "post"):
        vals = _finite([r["excess_share_%s" % phase] for r in step_rows])
        print("excess share %-6s: median %.3f  mean %.3f  [%.3f, %.3f]"
              % (phase, np.median(vals), vals.mean(), vals.min(), vals.max()))
    dominant = {}
    for r in step_rows:
        shares = {p: r["excess_share_%s" % p]
                  for p in ("pre", "window", "post")}
        if all(np.isfinite(list(shares.values()))):
            top = max(shares, key=shares.get)
            dominant[top] = dominant.get(top, 0) + 1
    print("dominant phase counts:", dominant)
    for db_label in ("jth", "jet"):
        ratios = _finite([r["steps_ratio_pm"] for r in step_rows
                          if r["db"] == db_label])
        print("%s steps_ratio_pm: median %.3f  range [%.3f, %.3f]"
              % (db_label, np.median(ratios), ratios.min(), ratios.max()))
    sp = _finite([r["spearman_dk_dh"] for r in kappa_rows])
    pe = _finite([r["pearson_dk_dh"] for r in kappa_rows])
    print("spearman dlogk~dlogh: median %.3f  [%.3f, %.3f]  frac<0: %.2f"
          % (np.median(sp), sp.min(), sp.max(), (sp < 0).mean()))
    print("pearson  dlogk~dlogh: median %.3f  [%.3f, %.3f]"
          % (np.median(pe), pe.min(), pe.max()))
    ps = _finite([r["median_pseudostiffness"] for r in kappa_rows])
    print("median pseudo-stiffness across runs: median %.3g  [%.3g, %.3g]"
          % (np.median(ps), ps.min(), ps.max()))
    if caveats:
        print("caveats (%d):" % len(caveats))
        for c in caveats:
            print("  -", c)
    return dict(step_rows=step_rows, kappa_rows=kappa_rows, caveats=caveats,
                figures=figures, step_csv=step_csv, kappa_csv=kappa_csv)
