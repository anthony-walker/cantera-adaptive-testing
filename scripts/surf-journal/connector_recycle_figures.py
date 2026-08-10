"""Candidate replacement figures for the paper's sec:connector (4.3), built
from the recycle-network (egr_catalytic_chain) ablation data across mechanism
sizes, replacing the feed-forward IsoOctane panels that show little.

Two panels, egr = 0.2 (the paper's network configuration):
  A) connector-recycle-steps-ratio.pdf  -- steps(level)/steps(exclude) for
     every preconditioned level (hugs 1.0 for every mechanism and N) with the
     dense mass baseline for contrast (2.4-3.2x): neglecting the terms costs
     no convergence anywhere, while the solvers themselves differ hugely.
  B) connector-recycle-cost-ratio.pdf   -- runtime(level)/runtime(mass) vs N
     for the exclude and flow-comp levels: with the composition terms the
     preconditioner crosses above the dense solver as mechanism size grows;
     without them it stays far below.

Mechanisms are picked up from whichever combined YAMLs exist, so Decane1468
joins automatically once its queued grid lands (connector_egr_decane1468.yaml).
"""
import os
import ruamel.yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams['mathtext.fontset'] = 'cm'
plt.rcParams['mathtext.rm'] = 'serif'
plt.rcParams["font.family"] = 'serif'
plt.rcParams['font.size'] = 16

COLORS = ["#2c7bb6", "#abd9e9", "#fdae61", "#d7191c"]

# (legend label, combined yaml, case-key model, surface, color)
MECHS = [
    ("Butane (241)", "connector_egr_butane.yaml", "Butane", "PlatinumSmall", COLORS[0]),
    ("Isooctane (885)", "connector_egr_isooctane.yaml", "IsoOctane", "PlatinumSmall", COLORS[1]),
    ("Decane (1479)", "connector_egr_decane1468.yaml", "Decane1468", "PlatinumSmall", COLORS[2]),
    ("MD + $n$-C7 (3798)", "connector_egr.yaml", "MethylDeconateNHeptanePt", "PlatinumSmallLC", COLORS[3]),
]
LEVEL_TOKENS = {
    "exclude": "0ep00",
    "flow": "0ep00-efd",
    "flow-comp": "0ep00-efd-ecd",
    "flow-comp-pcomp": "0ep00-efd-ecd-epd",
    "mass": "mass",
}
EGR_TAG = "egr20"
N_RANGE = range(1, 10)


def _load(yml):
    if not os.path.exists(yml):
        return None
    yaml = ruamel.yaml.YAML()
    with open(yml) as f:
        return dict(yaml.load(f))


def _cell(data, model, surf, n, token):
    key = f"{model}-{EGR_TAG}n{n}-{surf}-{token}"
    if key not in data:
        return None
    prob = next(iter(data[key].values()))
    if "exception" in prob or "runtime" not in prob:
        return None
    return prob["runtime"], float(prob["numerical"]["steps"])


def steps_ratio_figure(out="figures/connector-recycle-steps-ratio.pdf"):
    """steps(mass)/steps(level) for every preconditioned ablation level: the
    dense direct solver is the unity baseline and larger is better, matching
    the paper's speed-up convention. Every level sits at ~1.9-3.3x, and the
    four levels are indistinguishable within each mechanism/N cluster."""
    fig, ax = plt.subplots(1, 1)
    any_pts = False
    for label, yml, model, surf, color in MECHS:
        data = _load(yml)
        if data is None:
            continue
        for n in N_RANGE:
            ref = _cell(data, model, surf, n, LEVEL_TOKENS["mass"])
            if ref is None:
                continue
            for lvl in ("exclude", "flow", "flow-comp", "flow-comp-pcomp"):
                c = _cell(data, model, surf, n, LEVEL_TOKENS[lvl])
                if c is not None:
                    ax.plot(n, ref[1] / c[1], marker="o", ms=6,
                            mfc="none", color=color, ls="none")
                    any_pts = True
        ax.plot([], [], marker="o", mfc="none", color=color, ls="none", label=label)
    ax.axhline(1.0, color="k", lw=0.8, ls=":")
    ax.set_ylim([0.8, 3.5])
    ax.set_xlabel("Number of Reactors")
    ax.set_ylabel("Direct-to-preconditioned step ratio")
    ax.set_xticks(list(N_RANGE))
    handles, labels = ax.get_legend_handles_labels()
    if any_pts:
        import matplotlib.lines as mlines
        handles.append(mlines.Line2D([], [], color="k", lw=0.8, ls=":"))
        labels.append("direct (mass)")
    ax.legend(handles, labels, fontsize=11, ncol=3,
              bbox_to_anchor=(0.5, 1.35), loc="upper center")
    plt.subplots_adjust(bottom=0.15, left=0.15, top=0.78)
    plt.savefig(out)
    plt.close()
    print(f"saved {out}")


def cost_ratio_figure(out="figures/connector-recycle-cost-ratio.pdf"):
    """clocktime(level)/clocktime(mass) for ALL FOUR ablation levels. The
    levels collapse pairwise: the flow terms (small filled squares) land
    exactly inside the neglect-all markers, and the pressure-composition
    extension (small filled circles) lands exactly inside the composition
    markers -- only the composition terms move the cost, and they move it
    more the larger the mechanism."""
    # (level, linestyle, marker, markersize, filled)
    STYLES = (("exclude", "-", "s", 9, False),
              ("flow", "none", "s", 4, True),
              ("flow-comp", "--", "o", 9, False),
              ("flow-comp-pcomp", "none", "o", 4, True))
    fig, ax = plt.subplots(1, 1)
    for label, yml, model, surf, color in MECHS:
        data = _load(yml)
        if data is None:
            continue
        for lvl, ls, mk, ms, filled in STYLES:
            ns, ratios = [], []
            for n in N_RANGE:
                mass = _cell(data, model, surf, n, LEVEL_TOKENS["mass"])
                c = _cell(data, model, surf, n, LEVEL_TOKENS[lvl])
                if mass is None or c is None:
                    continue
                ns.append(n)
                ratios.append(c[0] / mass[0])
            if ns:
                ax.semilogy(ns, ratios, color=color, ls=ls, marker=mk, ms=ms,
                            mfc=color if filled else "none")
        ax.plot([], [], color=color, ls="-", label=label)
    ax.axhline(1.0, color="k", lw=0.8, ls=":")
    import matplotlib.lines as mlines
    handles, labels = ax.get_legend_handles_labels()
    handles += [mlines.Line2D([], [], color="k", ls="-", marker="s", ms=9, mfc="none"),
                mlines.Line2D([], [], color="k", ls="none", marker="s", ms=4),
                mlines.Line2D([], [], color="k", ls="--", marker="o", ms=9, mfc="none"),
                mlines.Line2D([], [], color="k", ls="none", marker="o", ms=4)]
    labels += ["all terms neglected", "+ flow (temperature)",
               "+ species composition", "+ pressure composition"]
    ax.legend(handles, labels, fontsize=10.5, ncol=2,
              bbox_to_anchor=(0.5, 1.52), loc="upper center")
    ax.set_xlabel("Number of Reactors")
    ax.set_ylabel("Clocktime relative to direct solver")
    ax.set_xticks(list(N_RANGE))
    plt.subplots_adjust(bottom=0.15, left=0.15, top=0.71)
    plt.savefig(out)
    plt.close()
    print(f"saved {out}")


if __name__ == "__main__":
    steps_ratio_figure()
    cost_ratio_figure()
