"""Mechanism species-count / chemistry-family scaling study.

Motivated by an anomaly in the plug_flow_reactor speed-up-vs-species-count
sweep (see performance.py / pfr.yaml): Toluene (1389 species, aromatic) shows
a much smaller preconditioner speed-up than ThreeMethylHeptane (1378 species,
aliphatic), despite nearly identical species/reaction counts and Jacobian
sparsity patterns. This study adds mechanisms -- several new, several already
in the model set -- spanning both chemistry families across a denser range of
species counts, to separate "mechanism size" from "chemistry family" (aromatic
vs. aliphatic/ester) as drivers of the preconditioner's analytic Jacobian
assembly cost.

New mechanisms (models.py, unused mechanism files already in
cantera_adaptive_testing/models/, now wired to model classes):
    Alkylaromatics              530 species   aromatic   (toluene fuel)
    TwoMethylheptane            707 species   aliphatic  (n-heptane fuel)
    Decane1468                 1468 species   aliphatic  (n-decane fuel)
    C3MechAromatic              3761 species  aromatic   (toluene fuel)
    MethylNineDecenoateNHeptane 3299 species  ester      (md9d+nc7h16 fuel)

Local (non-SLURM) driver in the style of connector.py / cvi.py:
    python mechanism_scaling.py run [nruns]   # mass baseline + precon(threshold=0) per model
    python mechanism_scaling.py combine       # merge mechanism_scaling_data/*.yaml -> mechanism_scaling.yaml
    python mechanism_scaling.py figures       # speedup/nonlinear-iters/linear-iters/condition-number
                                               # vs. species-count figures (+ a combined diagnostics
                                               # grid), all colored by chemistry family
Default with no args: run 1, combine.
"""
import os
import statistics
import sys
import ruamel.yaml
import matplotlib.pyplot as plt
import cantera_adaptive_testing.models as models

plt.rcParams['mathtext.fontset'] = 'cm'
plt.rcParams['mathtext.rm'] = 'serif'
plt.rcParams["font.family"] = 'serif'
plt.rcParams['font.size'] = 16

name = "mechanism_scaling"
direc = f"{name}_data"
yml = f"{name}.yaml"
problem = "plug_flow_reactor"

# explicit end time (connector.py / cvi.py pattern) -- matches the historical
# pfr-opts convention (options/pfr-opts has no --T override, so each model's
# own class default T is used; endtime=0.001 matches pfr.yaml's config).
ENDTIME = 0.001
# moles intentionally NOT set here: ModelBase defaults moles to
# self.preconditioned when not explicitly overridden, giving the correct
# "-mass" (moles=False, dense) vs "-0ep00" (moles=True, preconditioned)
# classifier pair -- explicitly forcing moles=True here would make the
# baseline case classify as "-moles" instead of "-mass".
OPTS = dict(endtime=ENDTIME, log=True, out_dir=direc,
            enable_falloff=False, enable_thirdbody=False,
            max_time_step=100000.0, max_steps=100000)

# model name -> chemistry family, for the figure's color coding.
# Includes the 5 new models plus existing models needed to fill out a
# self-contained, single-source (ct-dev-only) comparison across the range.
MODEL_FAMILIES = {
    "MethylButanoate": "ester",
    "Alkylaromatics": "aromatic",
    "PropylAcetate": "ester",
    "MethylNineDeconate": "ester",
    "TwoMethylheptane": "aliphatic",
    "NHeptane": "aliphatic",
    "IsoOctane": "aliphatic",
    "C3MechAromaticSmall": "aromatic",
    "C3MechAromaticC7": "aromatic",
    "ThreeMethylHeptane": "aliphatic",
    "Toluene": "aromatic",
    "Decane1468": "aliphatic",
    "C3MechAromaticMid": "aromatic",
    "NHexadecane": "aliphatic",
    "C3MechAromaticLarge": "aromatic",
    "MethylFiveDeconate": "ester",
    "MethylDecanoate": "ester",
    "C3MechAromatic": "aromatic",
    "C3MechAromaticXL": "aromatic",
    "MethylDeconateNHeptane": "ester",
    "MethylNineDecenoateNHeptane": "ester",
    "C3MechAromaticFull": "aromatic",
    "TwoMethylnonadecane": "aliphatic",
    # 2026-08-08: genuinely independent aromatic mechanisms (not C3Mech
    # truncation-ladder cuts -- see PAPER_STALENESS_AUDIT.md / the
    # aromatic-scaling-triple-check finding that 7/9 prior aromatic points
    # were nested species-subsets of one lineage). Sources: Stanford
    # (JetSurF2, Narayanaswamy), KAUST (JinIndene2019), RWTH Aachen (Cai2019).
    "Narayanaswamy2010": "aromatic",
    "JetSurF2": "aromatic",
    "Cai2019": "aromatic",
    "JinIndene2019": "aromatic",
}

FAMILY_COLORS = {"aromatic": "#d7191c", "aliphatic": "#2c7bb6", "ester": "#1a9641"}


def _load_data():
    yaml = ruamel.yaml.YAML()
    with open(yml, "r") as f:
        return yaml.load(f)


def _collect_family_points(data, value_fn):
    """Group (species_count, value, model_name) points by chemistry family.

    value_fn(mname, mass_entry, precon_entry) -> float | None; a None return
    (missing/undefined for that model, e.g. lin_iters/nonlinear_iters == 0)
    skips the point.
    """
    pts_by_family = {"aromatic": [], "aliphatic": [], "ester": []}
    for mname, family in MODEL_FAMILIES.items():
        mass_key, precon_key = f"{mname}-mass", f"{mname}-0ep00"
        if mass_key not in data or precon_key not in data:
            print(f"  skipping {mname}: missing mass or precon(0) case in {yml}")
            continue
        if problem not in data[mass_key] or problem not in data[precon_key]:
            continue
        mass_entry, precon_entry = data[mass_key][problem], data[precon_key][problem]
        value = value_fn(mname, mass_entry, precon_entry)
        if value is None:
            continue
        nsp = mass_entry["thermo"]["gas_species"]
        pts_by_family[family].append((nsp, value, mname))
    return pts_by_family


def _plot_family_lines(ax, pts_by_family, marker="s", linestyle="-", label_suffix="",
                        metric_name="value", value_fmt=".3f", value_suffix="",
                        flag_outliers=False):
    for family, pts in pts_by_family.items():
        if not pts:
            continue
        pts.sort()
        x = [p[0] for p in pts]
        y = [p[1] for p in pts]
        ax.semilogx(x, y, marker=marker, markersize=7, linestyle=linestyle,
                    color=FAMILY_COLORS[family], label=f"{family}{label_suffix}")
        med = statistics.median(v for _, v, _ in pts) if flag_outliers else None
        for nsp, v, mname in pts:
            flag = " ** OUTLIER (>1 order of magnitude from family median) **" \
                if flag_outliers and abs(v - med) > 1 else ""
            print(f"  {family:<10}{mname:<30}species={nsp:<6}"
                  f"{metric_name}={v:{value_fmt}}{value_suffix}{flag}")


def run_cases(runs=1):
    for _ in range(runs):
        for mname in MODEL_FAMILIES:
            mcls = getattr(models, mname)
            print(f"=== {mname} ===", flush=True)
            # mass-fraction direct-solve baseline
            cm = mcls(runtype="performance", preconditioned=False, **OPTS)
            cm.plug_flow_reactor()
            del cm
            # preconditioned mole-based run at threshold=0 (matches the
            # paper's primary "0ep00" performance-run convention)
            cm = mcls(runtype="performance", preconditioned=True, threshold=0.0, **OPTS)
            cm.plug_flow_reactor()
            del cm


def combine_mechanism_scaling_yamls(datadir=direc, out_yml=yml):
    yaml = ruamel.yaml.YAML()
    data = {}
    for cf in sorted(os.listdir(datadir)):
        if not cf.endswith(".yaml"):
            continue
        with open(os.path.join(datadir, cf), "r") as f:
            curr = yaml.load(f)
        if not curr:
            continue
        for case, probs in curr.items():
            for prob, entry in probs.items():
                if "exception" in entry:
                    continue
                if prob not in data.setdefault(case, {}):
                    data[case][prob] = entry
                else:
                    data[case][prob]["runtime"] += entry["runtime"]
                    data[case][prob]["nruns"] += entry["nruns"]
    for case in data:
        for prob in data[case]:
            data[case][prob]["runtime"] /= data[case][prob]["nruns"]
    with open(out_yml, "w") as f:
        yaml.dump(data, f)
    print(f"combined {out_yml}: {list(data.keys())}")


def speedup_figure():
    data = _load_data()
    pts = _collect_family_points(data, lambda m, mass, precon:
        float(mass["runtime"]) / float(precon["runtime"]))

    fig, ax = plt.subplots(1, 1, figsize=(8, 6))
    _plot_family_lines(ax, pts, metric_name="speedup", value_fmt=".2f", value_suffix="x")
    ax.axhline(1.0, color="k", linestyle=":", linewidth=1)
    ax.set_xlabel("Number of Species")
    ax.set_ylabel("Speed-up\n(Dense Method / Preconditioned Method)")
    ax.legend()
    os.makedirs("figures", exist_ok=True)
    plt.subplots_adjust(bottom=0.15, left=0.18)
    plt.savefig(f"figures/{name}-speedup-{problem}.pdf")
    plt.close(fig)
    print(f"saved figures/{name}-speedup-{problem}.pdf")


def nonlinear_iters_figure():
    """Newton iterations per BDF step, precon vs. dense, by chemistry family.

    Nearly flat (1.08-1.14) across every mechanism/family in this sweep --
    Newton-iteration count does not explain the aromatic-vs-aliphatic/ester
    speed-up divergence; this figure is the null-result record of that.
    """
    data = _load_data()
    precon_pts = _collect_family_points(data, lambda m, mass, precon:
        int(precon["numerical"]["nonlinear_iters"]) / int(precon["numerical"]["steps"]))
    dense_pts = _collect_family_points(data, lambda m, mass, precon:
        int(mass["numerical"]["nonlinear_iters"]) / int(mass["numerical"]["steps"]))

    fig, ax = plt.subplots(1, 1, figsize=(8, 6))
    _plot_family_lines(ax, precon_pts, marker="s", linestyle="-", label_suffix=" (precon)",
                        metric_name="nl/step(precon)")
    _plot_family_lines(ax, dense_pts, marker="^", linestyle="--", label_suffix=" (dense)",
                        metric_name="nl/step(dense)")
    ax.set_xlabel("Number of Species")
    ax.set_ylabel("Nonlinear (Newton) Iterations per Step")
    ax.legend(ncol=2, fontsize=11)
    os.makedirs("figures", exist_ok=True)
    plt.subplots_adjust(bottom=0.15, left=0.18)
    plt.savefig(f"figures/{name}-nonlinear_iters-{problem}.pdf")
    plt.close(fig)
    print(f"saved figures/{name}-nonlinear_iters-{problem}.pdf")


def lin_iters_figure():
    """GMRES (linear) iterations per Newton step, preconditioned runs only.

    Dense runs use a direct linear solver (lin_iters is always 0), so there
    is no dense-mode analogue to overlay here.
    """
    data = _load_data()
    pts = _collect_family_points(data, lambda m, mass, precon:
        int(precon["numerical"]["lin_iters"]) / int(precon["numerical"]["nonlinear_iters"])
        if int(precon["numerical"]["nonlinear_iters"]) > 0 else None)

    fig, ax = plt.subplots(1, 1, figsize=(8, 6))
    _plot_family_lines(ax, pts, metric_name="lin/nl")
    ax.set_xlabel("Number of Species")
    ax.set_ylabel("Linear (GMRES) Iterations per\nNewton Iteration")
    ax.legend()
    os.makedirs("figures", exist_ok=True)
    plt.subplots_adjust(bottom=0.15, left=0.18)
    plt.savefig(f"figures/{name}-lin_iters-{problem}.pdf")
    plt.close(fig)
    print(f"saved figures/{name}-lin_iters-{problem}.pdf")


def condition_figure():
    """log10(condition number) of the preconditioner matrix, precon only.

    NOTE: each point is a single end-of-run snapshot of the preconditioner
    matrix (see model_base.py:get_numerical_stats), not a run-averaged mean
    like the paper's other condition-number figures -- so outlier points may
    reflect a snapshot artifact rather than confirmed chemistry-family
    signal. Points flagged >1 order of magnitude from their family's median
    are printed (and should be treated with that caveat, not taken at face
    value without a repeat run).
    """
    data = _load_data()
    pts = _collect_family_points(data, lambda m, mass, precon:
        float(precon["numerical"]["logC"]))

    fig, ax = plt.subplots(1, 1, figsize=(8, 6))
    _plot_family_lines(ax, pts, metric_name="logC", value_fmt=".2f", flag_outliers=True)
    ax.set_xlabel("Number of Species")
    ax.set_ylabel(r"$\log_{10}$(Preconditioner Condition Number)")
    ax.legend()
    os.makedirs("figures", exist_ok=True)
    plt.subplots_adjust(bottom=0.15, left=0.18)
    plt.savefig(f"figures/{name}-condition-{problem}.pdf")
    plt.close(fig)
    print(f"saved figures/{name}-condition-{problem}.pdf")


def diagnostics_figure():
    """Combined 1x3 grid: nonlinear-iters, linear-iters, condition number."""
    data = _load_data()
    nl_pts = _collect_family_points(data, lambda m, mass, precon:
        int(precon["numerical"]["nonlinear_iters"]) / int(precon["numerical"]["steps"]))
    lin_pts = _collect_family_points(data, lambda m, mass, precon:
        int(precon["numerical"]["lin_iters"]) / int(precon["numerical"]["nonlinear_iters"])
        if int(precon["numerical"]["nonlinear_iters"]) > 0 else None)
    cond_pts = _collect_family_points(data, lambda m, mass, precon:
        float(precon["numerical"]["logC"]))

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(18, 5.5))
    _plot_family_lines(ax1, nl_pts, metric_name="nl/step")
    _plot_family_lines(ax2, lin_pts, metric_name="lin/nl")
    _plot_family_lines(ax3, cond_pts, metric_name="logC", value_fmt=".2f", flag_outliers=True)
    ax1.set_ylabel("Newton Iterations / Step")
    ax2.set_ylabel("Linear Iterations / Newton Iteration")
    ax3.set_ylabel(r"$\log_{10}$(Condition Number)")
    for ax in (ax1, ax2, ax3):
        ax.set_xlabel("Number of Species")
    handles, labels = ax1.get_legend_handles_labels()
    fig.suptitle("Preconditioner diagnostics by chemistry family (plug_flow_reactor)",
                 y=0.99, fontsize=14)
    fig.legend(handles, labels, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 0.90))
    os.makedirs("figures", exist_ok=True)
    plt.subplots_adjust(wspace=0.4, bottom=0.15, top=0.78)
    plt.savefig(f"figures/{name}-diagnostics-{problem}.pdf")
    plt.close(fig)
    print(f"saved figures/{name}-diagnostics-{problem}.pdf")


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        run_cases(1)
        combine_mechanism_scaling_yamls()
    elif args[0] == "run":
        run_cases(int(args[1]) if len(args) > 1 else 1)
        combine_mechanism_scaling_yamls()
    elif args[0] == "combine":
        combine_mechanism_scaling_yamls()
    elif args[0] == "figures":
        speedup_figure()
        nonlinear_iters_figure()
        lin_iters_figure()
        condition_figure()
        diagnostics_figure()
    else:
        print(__doc__)
