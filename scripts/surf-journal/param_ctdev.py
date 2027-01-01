"""Butane phi/T thresholding-contour campaign on ct-dev (Cantera 4.0.0a2).

Regenerates the sec:ta parametric contours (Tcontour_*/Phicontour_*) on the
shipped preconditioner, replacing the fork-era gas-only campaign in butane.yml.
Design decisions from the 2026-08-10 assessment (PAPER_STATUS.md sec 7):

1. Butane WITH PlatinumSmall attached. The fork grid was gas-only, and on
   ct-dev every gas-only threshold response is flat (spread <= 1.13); the
   threshold axis only carries information with the surface coupled.
2. runtype='performance' with a fixed per-IC endtime = 2x the fork mass
   baseline's recorded steady time at that (T, phi) (from butane.yml).
   runtype='steady' is NOT reused: on ct-dev it false-triggers on the
   pre-ignition plateau at the (900 K, phi=0.5) corner, it is untested with
   surfaces (see PAPER_STATUS op-note 2), and threshold-dependent horizons
   contaminated the fork-era speedups. The steady times are physics
   (ignition + settle for an unchanged mechanism), so they transfer.
3. prefix='T{T}phi{phi}' makes case keys IC-unique (ModelBase classifiers
   exclude T/phi, so keys would otherwise collide across ICs).
4. append_ss=False so no run mutates cantera_adaptive_testing's conditions.db.

Usage (from scripts/surf-journal, ct-dev env):
    python param_ctdev.py run [nruns]     # subprocess-isolated, resumable
    python param_ctdev.py status
    python param_ctdev.py combine         # -> param_ctdev.yaml, fork-style keys
    python param_ctdev.py figures         # -> figures/{T,Phi}contour_*_Butane.pdf
    python param_ctdev.py paper_figure    # -> figures/threshold-conditions-butane.pdf

combine() writes keys in the fork format Butane-<token>-<phi>-<T> so the
contour slicing mirrors threshold.py:create_perturbed_contour; figures() is
that function adapted to .pdf output.
"""
import os
import re
import sys
import subprocess
import numpy as np
import ruamel.yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

name = "param_ctdev"
direc = os.environ.get("PARAM_CTDEV_DATADIR", f"{name}_data")
yml = os.environ.get("PARAM_CTDEV_YML", f"{name}.yaml")
FORK_YML = "butane.yml"  # fork-era campaign; sole use is its per-IC steady times

MODEL = "Butane"
SURFACE = "PlatinumSmall"
PROBLEM = "plug_flow_reactor"
T_VALS = list(range(900, 1650, 50))                 # 15 values
PHI_VALS = [round(i / 10, 1) for i in range(5, 11)]  # 0.5 .. 1.0
THRESHOLDS = [0] + [10 ** -i for i in range(1, 19)]
VARIANTS = [str(t) for t in THRESHOLDS] + ["mass"]   # 20, mass last
MAX_STEPS = 100000
ENDTIME_MARGIN = 2.0


def _token(variant):
    """'0' -> '0ep00'; '1e-06' -> '1em06'; 'mass' -> 'mass' (matches
    ModelBase's threshold classifier token)."""
    if variant == "mass":
        return "mass"
    th = float(variant)
    s = f"{th:.0e}"
    return s.replace("+", "p").replace("-", "m")


def _prefix(T, phi):
    return f"T{int(T)}phi{phi}"


def build_endtimes():
    """Per-IC endtime = ENDTIME_MARGIN x the fork mass baseline's recorded
    steady time at that (T, phi). Raises if any grid IC is missing."""
    yaml = ruamel.yaml.YAML()
    with open(FORK_YML) as f:
        data = dict(yaml.load(f))
    et = {}
    for k, v in data.items():
        parts = k.split("-")
        if len(parts) != 4 or parts[1] != "mass":
            continue
        phi, T = float(parts[2]), int(float(parts[3]))
        et[(T, round(phi, 1))] = ENDTIME_MARGIN * float(v[PROBLEM]["endtime"])
    missing = [(T, p) for T in T_VALS for p in PHI_VALS if (T, p) not in et]
    if missing:
        raise RuntimeError(f"no fork steady time for ICs: {missing}")
    return et


def run_one(T, phi, variant, endtime):
    """Run ONE isolated case (invoked as a subprocess by run())."""
    import cantera_adaptive_testing.models as models
    import cantera_adaptive_testing.surfaces as surfaces
    if variant == "mass":
        cfg = dict(preconditioned=False, moles=False)
    else:
        cfg = dict(preconditioned=True, threshold=float(variant))
    m = getattr(models, MODEL)(
        runtype="performance", endtime=float(endtime), max_steps=MAX_STEPS,
        log=True, out_dir=direc, T=int(T), phi=float(phi),
        prefix=_prefix(T, phi), append_ss=False, **cfg)
    m.add_surface(getattr(surfaces, SURFACE)())
    ok = getattr(m, PROBLEM)()
    if ok is False:
        # the @problem wrapper caught a solver exception and logged an
        # exception entry; exit nonzero so the parent does not count this run
        print(f"EXCEPTION {MODEL} {SURFACE} T{T} phi{phi} {variant}")
        sys.exit(1)
    print(f"DONE {MODEL} {SURFACE} T{T} phi{phi} {variant}")


def _scan_counts(datadir=direc):
    """Completed repeats per (prefix, token), from the case keys ModelBase
    wrote. Key format: Butane-T900phi0.5-PlatinumSmall-1em03."""
    yaml = ruamel.yaml.YAML()
    counts = {}
    if not os.path.isdir(datadir):
        return counts
    for fn in os.listdir(datadir):
        if not fn.endswith(".yaml"):
            continue
        try:
            with open(os.path.join(datadir, fn)) as f:
                data = yaml.load(f)
        except Exception:
            continue
        if not data:
            continue
        if not isinstance(data, dict):
            continue
        for case_key, probs in data.items():
            if not isinstance(probs, dict):
                continue
            parts = case_key.split("-")
            if len(parts) != 4:
                continue
            _, pref, _, tok = parts
            for problem, entry in probs.items():
                if problem != PROBLEM or not isinstance(entry, dict) or "exception" in entry:
                    continue
                counts[(pref, tok)] = counts.get((pref, tok), 0) + 1
    return counts


def _grid():
    """ICs in a deterministic order (ascending horizon). Note wall cost does
    NOT track the horizon — short-horizon hot ICs take the most steps — so
    this is for reproducible resume order, not a cheapest-first schedule."""
    et = build_endtimes()
    ics = sorted(((T, p) for T in T_VALS for p in PHI_VALS), key=lambda ic: et[ic])
    return et, ics


def run(nruns=5):
    et, ics = _grid()
    counts = _scan_counts()
    total = len(ics) * len(VARIANTS)
    cell_i = 0
    for (T, phi) in ics:
        for variant in VARIANTS:
            cell_i += 1
            key = (_prefix(T, phi), _token(variant))
            have = counts.get(key, 0)
            need = nruns - have
            if need <= 0:
                print(f"[{cell_i}/{total}] {key}: cached ({have}/{nruns})", flush=True)
                continue
            print(f"[{cell_i}/{total}] {key} endtime={et[(T, phi)]:.3g}s: "
                  f"running {need} (have {have}/{nruns})", flush=True)
            for _ in range(need):
                # NO wall-clock timeout by design (PAPER_STATUS op-note 3).
                out = subprocess.run(
                    [sys.executable, __file__, "run_one",
                     str(T), str(phi), variant, repr(et[(T, phi)])],
                    capture_output=True, text=True)
                if out.returncode != 0 or "DONE" not in out.stdout:
                    print(f"  FAILED (returncode={out.returncode}): "
                          f"{out.stderr[-500:]}", flush=True)
                else:
                    counts[key] = counts.get(key, 0) + 1
                    print(f"  ok ({counts[key]}/{nruns})", flush=True)


def status():
    counts = _scan_counts()
    _, ics = _grid()
    done = sum(1 for (T, p) in ics for v in VARIANTS
               if counts.get((_prefix(T, p), _token(v)), 0) > 0)
    print(f"{done}/{len(ics) * len(VARIANTS)} cells started, "
          f"{sum(counts.values())} repeats recorded")


def combine(datadir=direc, out_yml=yml):
    """Average runtime across repeats per case, then rekey to the fork format
    Butane-<token>-<phi>-<T> expected by the contour slicer."""
    yaml = ruamel.yaml.YAML()
    case_data = {}
    for fn in sorted(os.listdir(datadir)):
        if not fn.endswith(".yaml"):
            continue
        try:
            with open(os.path.join(datadir, fn)) as f:
                data = yaml.load(f)
        except Exception:
            continue
        if not isinstance(data, dict):
            continue
        for case_key, probs in data.items():
            if not isinstance(probs, dict):
                continue
            for problem, entry in probs.items():
                if problem != PROBLEM or not isinstance(entry, dict) or "exception" in entry:
                    continue
                if case_key not in case_data:
                    case_data[case_key] = {problem: entry}
                else:
                    case_data[case_key][problem]["runtime"] += entry["runtime"]
                    case_data[case_key][problem]["nruns"] += 1
    out = {}
    for case_key, probs in case_data.items():
        parts = case_key.split("-")
        if len(parts) != 4:
            continue
        _, pref, _, tok = parts
        mm = re.fullmatch(r"T(\d+)phi([\d.]+)", pref)
        if not mm:
            continue
        T, phi = int(mm.group(1)), float(mm.group(2))
        probs[PROBLEM]["runtime"] /= probs[PROBLEM]["nruns"]
        out[f"{MODEL}-{tok}-{phi}-{float(T)}"] = probs
    with open(out_yml, "w") as f:
        yaml.dump(out, f)
    print(f"combined {out_yml}: {len(out)} cases")


def figures(in_yml=yml, outdir="figures"):
    """threshold.py:create_perturbed_contour adapted: .pdf output, this
    campaign's YAML, same slicing and axes."""
    yaml = ruamel.yaml.YAML()
    with open(in_yml) as f:
        data = dict(yaml.load(f))
    keys = [k for k in data if MODEL in k]
    mass_data = np.zeros((len(T_VALS), len(PHI_VALS)))
    for mk in (k for k in keys if "mass" in k):
        phi, T = map(float, mk.split("-")[2:])
        mass_data[T_VALS.index(int(T)), PHI_VALS.index(round(phi, 1))] = \
            data[mk][PROBLEM]["runtime"]
    p_data = np.zeros((len(THRESHOLDS), len(T_VALS), len(PHI_VALS)))
    for pk in (k for k in keys if "mass" not in k):
        tok, phi, T = pk.split("-")[1:]
        th = float(re.sub("[1][e][m]", "1e-", re.sub("[e][p]", "e+", tok)))
        p_data[THRESHOLDS.index(th), T_VALS.index(int(float(T))),
               PHI_VALS.index(round(float(phi), 1))] = data[pk][PROBLEM]["runtime"]
    if not mass_data.all() or not p_data.all():
        print("WARNING: grid has empty cells; contours will contain zeros")
    speedup = np.zeros(p_data.shape)
    for i in range(p_data.shape[0]):
        speedup[i, :, :] = np.divide(mass_data, p_data[i],
                                     out=np.zeros_like(mass_data),
                                     where=p_data[i] != 0)
    # x = 10^k carries the data of THRESHOLDS[k], i.e. threshold 1e-k, so the
    # labels run 0, 1e-1, ..., 1e-18 WITHOUT reversal. (threshold.py's
    # create_perturbed_contour reversed the labels while indexing the data
    # forward, so the fork-era published contours carry a MIRRORED threshold
    # axis; deliberately fixed here.)
    threshs = [10 ** i for i in range(len(THRESHOLDS))]
    labels = ["0"] + [r"$\mathregular{10}^{-" + f"{i}" + r"}$"
                      for i in range(1, 19)]
    rot, lb, bb, rb, fw, fh = 30, 0.1, 0.15, 1, 14, 10

    def _panel(x, y, z, ylabel, fname, left):
        levels = np.linspace(np.floor(z.min()), np.ceil(z.max()), 1000)
        plt.contourf(x, y, np.transpose(z), cmap=plt.cm.inferno, levels=levels)
        yts = np.linspace(np.floor(z.min()), np.ceil(z.max()), 5)
        cbar = plt.colorbar(ticks=yts)
        cbar.ax.set_yticklabels([f"{v:.1f}" for v in yts])
        fig = plt.gcf()
        fig.set_figwidth(fw)
        fig.set_figheight(fh)
        fig.tight_layout()
        plt.subplots_adjust(left=left, bottom=bb, right=rb)
        ax = plt.gca()
        ax.set_xscale("log")
        ax.set_xlim([min(threshs), max(threshs)])
        ax.set_xticks(threshs)
        ax.set_xticklabels(labels)
        ax.set_xlabel("Threshold")
        ax.set_ylabel(ylabel)
        plt.xticks(rotation=rot)
        plt.grid(True, axis="both", color="k", linewidth=1)
        plt.savefig(os.path.join(outdir, fname))
        plt.close()

    txp, phiy = np.meshgrid(threshs, PHI_VALS)
    txT, Ty = np.meshgrid(threshs, T_VALS)
    for i, T in enumerate(T_VALS):
        _panel(txp, phiy, speedup[:, i, :], "Equivalence Ratio",
               f"Tcontour_{T}_{MODEL}.pdf", lb)
    for j, phi in enumerate(PHI_VALS):
        _panel(txT, Ty, speedup[:, :, j], "Temperature $[K]$",
               f"Phicontour_{phi}_{MODEL}.pdf", lb + 0.05)
    print(f"wrote {len(T_VALS)} Tcontour + {len(PHI_VALS)} Phicontour PDFs to {outdir}/")


def paper_figure(in_yml=yml, out="figures/threshold-conditions-butane.pdf", phi0=0.9, T0=1350):
    """Speed-up over threshold for (a) every temperature at phi0 and (b) every
    equivalence ratio at T0: one cell per simulation and one color scale, with
    gray at parity so red cells are the ones slower than the direct solver."""
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    with open(in_yml) as f:
        data = ruamel.yaml.YAML(typ="safe").load(f)
    runtime = {}
    for key, entry in data.items():
        _, tok, phi, T = key.split("-")
        runtime[tok, round(float(phi), 1), int(float(T))] = entry[PROBLEM]["runtime"]
    tokens = ["0ep00"] + [f"1em{i:02d}" for i in range(18, 0, -1)]

    def row(phi, T):
        return [runtime["mass", phi, T] / runtime[tok, phi, T] for tok in tokens]

    panels = [("(a) Equivalence ratio %.1f" % phi0, "Initial temperature [K]",
               T_VALS, [row(phi0, T) for T in T_VALS], 2),
              ("(b) Initial temperature %d K" % T0, "Equivalence ratio",
               PHI_VALS, [row(phi, T0) for phi in PHI_VALS], 1)]
    low, high = 0.75, 2.25
    stops = [(0.75, "#e34948"), (1, "#efefef"), (1.35, "#b5d2f5"), (1.75, "#4a8fe0"), (2.25, "#0d366b")]
    cmap = LinearSegmentedColormap.from_list("parity", [((v - low) / (high - low), c) for v, c in stops])
    style = {"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9}
    with plt.rc_context(style):
        fig, axes = plt.subplots(1, 2, figsize=(6.5, 3.3), layout="constrained")
        for ax, (title, ylabel, yvals, z, every) in zip(axes, panels):
            z = np.array(z)
            assert low <= z.min() and z.max() <= high
            im = ax.pcolormesh(z, cmap=cmap, norm=Normalize(low, high),
                               edgecolors="white", linewidth=0.4)
            ax.set_title(title, fontsize=9.5)
            ax.set_ylabel(ylabel)
            ax.set_xlabel("Threshold")
            ax.set_yticks(np.arange(0, len(yvals), every) + 0.5, yvals[::every])
            shown = [0, 6, 10, 14, 18]
            ax.set_xticks([i + 0.5 for i in shown],
                          ["0"] + [f"$10^{{-{19 - i}}}$" for i in shown[1:]])
            ax.tick_params(length=2)
            print(f"{title}: {z.min():.2f} to {z.max():.2f}")
        cbar = fig.colorbar(im, ax=axes, pad=0.02, aspect=25)
        cbar.set_label("Speed-up")
        cbar.set_ticks([0.75, 1, 1.25, 1.5, 1.75, 2, 2.25])
        fig.savefig(out)
        plt.close(fig)
    print(f"saved {out}")


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args or args[0] == "run":
        run(int(args[1]) if len(args) > 1 else 5)
    elif args[0] == "run_one":
        run_one(int(args[1]), float(args[2]), args[3], float(args[4]))
    elif args[0] == "status":
        status()
    elif args[0] == "combine":
        combine()
    elif args[0] == "figures":
        figures()
    elif args[0] == "paper_figure":
        paper_figure()
    else:
        print(__doc__)
