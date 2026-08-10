"""numpy-only statistics helpers for the deeper analysis package.

The ct-dev environment has no scipy or pandas, so rank correlation,
permutation p-values, bootstrap intervals, and power-law fits are implemented
here directly.
"""
import numpy as np


def _finite_pairs(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    mask = np.isfinite(x) & np.isfinite(y)
    return x[mask], y[mask]


def pearson(x, y):
    """Pearson correlation over finite pairs; nan with fewer than 3 points."""
    x, y = _finite_pairs(x, y)
    if x.size < 3:
        return float("nan")
    xc = x - x.mean()
    yc = y - y.mean()
    denom = np.sqrt((xc * xc).sum() * (yc * yc).sum())
    return float((xc * yc).sum() / denom) if denom > 0 else float("nan")


def ranks(x):
    """Average ranks (1-based, ties averaged), as scipy.stats.rankdata would."""
    x = np.asarray(x, float)
    order = np.argsort(x, kind="mergesort")
    sorted_x = x[order]
    out = np.empty(x.size, dtype=float)
    base = np.arange(1, x.size + 1, dtype=float)
    i = 0
    while i < x.size:
        j = i
        while j + 1 < x.size and sorted_x[j + 1] == sorted_x[i]:
            j += 1
        out[order[i:j + 1]] = 0.5 * (base[i] + base[j])
        i = j + 1
    return out


def spearman(x, y):
    x, y = _finite_pairs(x, y)
    if x.size < 3:
        return float("nan")
    return pearson(ranks(x), ranks(y))


def perm_pvalue(x, y, statfn=spearman, n=10000, seed=0):
    """Two-sided permutation p-value for statfn(x, y). Returns (p, observed)."""
    x, y = _finite_pairs(x, y)
    observed = statfn(x, y)
    if not np.isfinite(observed):
        return float("nan"), observed
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(n):
        s = statfn(x, rng.permutation(y))
        if np.isfinite(s) and abs(s) >= abs(observed):
            hits += 1
    return (hits + 1) / (n + 1), observed


def powerlaw_fit(n, t, nboot=2000, seed=0):
    """Fit t = a * n**p by log-log least squares over finite positive pairs.

    Returns dict(a, p, r2, p_lo, p_hi, npts) with a bootstrap 95% CI on p,
    or None if fewer than 3 usable points.
    """
    n = np.asarray(n, float)
    t = np.asarray(t, float)
    mask = np.isfinite(n) & np.isfinite(t) & (n > 0) & (t > 0)
    n, t = n[mask], t[mask]
    if n.size < 3:
        return None
    ln, lt = np.log(n), np.log(t)
    p, loga = np.polyfit(ln, lt, 1)
    pred = p * ln + loga
    ss_res = ((lt - pred) ** 2).sum()
    ss_tot = ((lt - lt.mean()) ** 2).sum()
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    rng = np.random.default_rng(seed)
    slopes = []
    for _ in range(nboot):
        idx = rng.integers(0, ln.size, ln.size)
        if np.unique(ln[idx]).size < 2:
            continue
        slopes.append(np.polyfit(ln[idx], lt[idx], 1)[0])
    lo, hi = (np.percentile(slopes, [2.5, 97.5])
              if slopes else (float("nan"), float("nan")))
    return dict(a=float(np.exp(loga)), p=float(p), r2=float(r2),
                p_lo=float(lo), p_hi=float(hi), npts=int(n.size))


def h_series(time, steps):
    """Average integrator step size between successive records.

    Both inputs are cumulative (sim time and CVODES step count). Returns
    (t_mid, h) of length len(time)-1 with h = dt/dsteps, nan where the step
    counter did not advance.
    """
    time = np.asarray(time, float)
    steps = np.asarray(steps, float)
    dt = np.diff(time)
    ds = np.diff(steps)
    with np.errstate(divide="ignore", invalid="ignore"):
        h = np.where(ds > 0, dt / ds, np.nan)
    return 0.5 * (time[1:] + time[:-1]), h


def phase_segments(t, h, pct=10.0):
    """Locate the ignition window from step-size collapse.

    The stiff transient shows up as a cluster of brief dips of h below the
    pct-th percentile of finite h, so the window is the ENVELOPE [first, last]
    of all below-threshold regions — excluding the startup ramp (the region
    touching index 0, where the integrator's tiny initial steps also dip
    below the threshold). Fallback: the startup region itself, flagged via
    startup_only=True, when nothing else dips below.

    Returns dict(i0, i1, t0, t1, h_thr, argmin, startup_only) with i0/i1
    inclusive indices into h — pre-ignition is [0, i0), recovery is
    (i1, end] — or None if fewer than 10 finite h values.

    Per-step tables store no thermodynamic state, so the transient is located
    from solver behavior, not temperature; cross-check detected windows
    against the paper's ~4e-4 s ignition where applicable.
    """
    t = np.asarray(t, float)
    h = np.asarray(h, float)
    finite = np.isfinite(h)
    if finite.sum() < 10:
        return None
    threshold = np.percentile(h[finite], pct)
    masked = np.where(finite, h, np.inf)
    below = masked < threshold
    regions = []
    i = 0
    while i < below.size:
        if below[i]:
            j = i
            while j + 1 < below.size and below[j + 1]:
                j += 1
            regions.append((i, j))
            i = j + 1
        else:
            i += 1
    if not regions:
        return None
    candidates = [r for r in regions if r[0] > 0]
    startup_only = not candidates
    if startup_only:
        candidates = regions
    i0 = min(r[0] for r in candidates)
    i1 = max(r[1] for r in candidates)
    k = i0 + int(np.argmin(masked[i0:i1 + 1]))
    return dict(i0=int(i0), i1=int(i1), t0=float(t[i0]), t1=float(t[i1]),
                h_thr=float(threshold), argmin=int(k),
                startup_only=bool(startup_only))


def rolling_rate(cum, base, w=25):
    """Trailing-window derivative d(cum)/d(base) over w records.

    Both arrays are cumulative counters. Returns an array aligned with input
    indices [w:], nan where base did not advance across the window.
    """
    cum = np.asarray(cum, float)
    base = np.asarray(base, float)
    dc = cum[w:] - cum[:-w]
    db = base[w:] - base[:-w]
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(db > 0, dc / db, np.nan)
