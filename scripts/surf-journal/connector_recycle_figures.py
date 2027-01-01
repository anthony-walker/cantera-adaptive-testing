"""Cross-reactor Jacobian term figure (sec:connector), built from the recycle-network
(egr_catalytic_chain, EGR ratio 0.2) ablation data across mechanism sizes.

    python connector_recycle_figures.py    # figures/connector-recycle.pdf

(a) direct-solver time steps over preconditioned time steps: the levels agree to
    within a few percent, so each point is their mean.
(b) speed-up for all four levels. Level 2 falls on level 1 and level 4 on level 3,
    so they are drawn as dots inside the open markers.
"""
import os
import ruamel.yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9})

COLORS = ["#2a78d6", "#1baf7a", "#eb6834", "#4a3aa7"]

# (legend label, combined yaml, case-key model, surface, color)
MECHS = [
    ("Butane (241)", "connector_egr_butane.yaml", "Butane", "PlatinumSmall", COLORS[0]),
    ("Isooctane (885)", "connector_egr_isooctane.yaml", "IsoOctane", "PlatinumSmall", COLORS[1]),
    ("$n$-Decane (1479)", "connector_egr_decane1468.yaml", "Decane1468", "PlatinumSmall", COLORS[2]),
    ("MD/$n$-heptane (3798)", "connector_egr.yaml", "MethylDeconateNHeptanePt", "PlatinumSmallLC", COLORS[3]),
]
LEVEL_TOKENS = {
    "exclude": "0ep00",
    "flow": "0ep00-efd",
    "flow-comp": "0ep00-efd-ecd",
    "flow-comp-pcomp": "0ep00-efd-ecd-epd",
    "mass": "mass",
}
EGR_TAG = "egr20"
N_RANGE = range(1, 8)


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


LEVELS = ["exclude", "flow", "flow-comp", "flow-comp-pcomp"]
SHIFT = [-0.27, -0.09, 0.09, 0.27]      # side by side, so no mechanism hides another


def figure(out="figures/connector-recycle.pdf"):
    fig, (left, right) = plt.subplots(1, 2, figsize=(6.5, 3.5))
    spread = 0
    for (label, yml, model, surf, color), shift in zip(MECHS, SHIFT):
        data = _load(yml)
        points, speedup = [], {level: [] for level in LEVELS}
        for n in N_RANGE:
            direct = _cell(data, model, surf, n, "mass")
            cells = {lv: _cell(data, model, surf, n, LEVEL_TOKENS[lv]) for lv in LEVELS}
            cells = {lv: c for lv, c in cells.items() if c is not None}
            if direct is None or not cells:
                continue
            steps = [c[1] for c in cells.values()]
            spread = max(spread, max(steps) / min(steps) - 1)
            points.append((n + shift, sum(direct[1] / s for s in steps) / len(steps)))
            for lv, c in cells.items():
                speedup[lv].append((n + shift, direct[0] / c[0]))
        left.plot(*zip(*points), "o", color=color, ms=4.5)
        for level, line, marker in (("exclude", "-", "s"), ("flow-comp", "--", "o")):
            right.plot(*zip(*speedup[level]), line, marker=marker, color=color, lw=1.1, ms=4.6, mfc="white")
        for level, marker in (("flow", "s"), ("flow-comp-pcomp", "o")):
            right.plot(*zip(*speedup[level]), marker, color=color, ms=1.9)
    print(f"largest spread in time steps between levels: {100 * spread:.1f}%")

    left.set_ylim(0, 3.5)
    left.set_title("(a) Time steps taken\n(direct / precond.)", fontsize=9.5)
    right.set_yscale("log")
    right.set_title("(b) Speed-up\n(direct / precond.)", fontsize=9.5)
    for ax in (left, right):
        ax.axhline(1, color="0.35", lw=0.8, ls=":")
        ax.set_xticks(list(N_RANGE))
        ax.set_xlim(0.5, 7.5)
        ax.set_xlabel("Number of reactors, $N$")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="0.92", lw=0.6)
        ax.set_axisbelow(True)
    from matplotlib.lines import Line2D
    models = [Line2D([], [], color=m[4], marker="o", ls="none", ms=5, label=m[0]) for m in MECHS]
    gray = dict(color="0.25", lw=1.1)
    levels = [Line2D([], [], ls="-", marker="s", ms=4.6, mfc="white", label="Level 1 (no terms)", **gray),
              Line2D([], [], ls="none", marker="s", ms=1.9, label="Level 2 (+ temperature)", color="0.25"),
              Line2D([], [], ls="--", marker="o", ms=4.6, mfc="white", label="Level 3 (+ mass fractions)", **gray),
              Line2D([], [], ls="none", marker="o", ms=1.9, label="Level 4 (+ pressure)", color="0.25")]
    fig.subplots_adjust(left=0.06, right=0.99, top=0.88, bottom=0.27, wspace=0.17)
    for handles, x in ((models, 0.22), (levels, 0.71)):
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(x, 0.0), ncol=2,
                   frameon=False, fontsize=8, columnspacing=0.8, handletextpad=0.3)
    fig.savefig(out)
    plt.close(fig)
    print(f"saved {out}")


if __name__ == "__main__":
    figure()
