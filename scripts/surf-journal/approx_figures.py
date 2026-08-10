"""Generate the paper's gas-phase-approximation figures (sec:ra) from
approx_ctdev.yaml, replacing the fork-era jet-*.pdf figures.

reaction.py's model_evaluation_bar/model_assumptions_speedup can't be reused
directly: they read per-step series from a companion .db that this campaign
doesn't produce, they hardcode a 5-model layout (range(1, 5)) where this study
has 4, and they hardcode y-limits from the old data (e.g. speed-up 250-360,
where the ct-dev values are near 1). This module keeps their visual language --
grouped bars over the four approximation cases, one hatch/color per model,
dashed baseline at each model's leftmost case -- and reads everything from the
aggregate YAML.

Sparsity is computed as 1 - nonzero_elements/total_elements from the YAML's own
numerical block rather than averaged over a per-step table.

    python approx_figures.py
"""
import ruamel.yaml
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams['mathtext.fontset'] = 'cm'
plt.rcParams['mathtext.rm'] = 'serif'
plt.rcParams["font.family"] = 'serif'
plt.rcParams['font.size'] = 16

HATCHES = ['/', '\\', '-', 'x']
COLORS = ["#e41a1c", "#377eb8", "#4daf4a", "#984ea3"]

MODELS = ["A2", "A3", "C1", "C5"]
CASES = ["0ep00", "0ep00-efo", "0ep00-etb", "0ep00-etb-efo"]
CASE_LABELS = ["neglect third-body\n& fall-off", "include \n fall-off",
               "include \n third-body", "include third-body \n& falloff"]
PROBLEM = "well_stirred_reactor"
YML = "approx_ctdev.yaml"


def _load(yml=YML, problem=PROBLEM):
    yaml = ruamel.yaml.YAML()
    with open(yml) as f:
        data = dict(yaml.load(f))
    out = {}
    for m in MODELS:
        mass = data[f"{m}-mass"][problem]
        rows = []
        for c in CASES:
            e = data[f"{m}-{c}"][problem]
            n = e["numerical"]
            nnz, tot = float(n["nonzero_elements"]), float(n["total_elements"])
            rows.append(dict(
                speedup=mass["runtime"] / e["runtime"],
                steps_ratio=int(mass["numerical"]["steps"]) / int(n["steps"]),
                lin_iters=int(n["lin_iters"]),
                nonlinear_iters=int(n["nonlinear_iters"]),
                condition=float(n["condition"]),
                sparsity=(1 - nnz / tot) * 100,
            ))
        out[m] = rows
    return out


def _bar_figure(field, ylabel, outname, logy=False):
    data = _load()
    bwid = 0.2
    xs = np.array([i for i in range(2, 9, 2)], dtype=float)
    x = xs.copy()
    fig, ax = plt.subplots(1, 1)
    for q, m in enumerate(MODELS):
        y = [r[field] for r in data[m]]
        ax.bar(x, y, width=bwid, align="center", label=m, color=COLORS[q],
               edgecolor="black", hatch=HATCHES[q])
        ax.plot([-2, 10], [y[0]] * 2, color=COLORS[q], linestyle="--", linewidth=0.5)
        x = x + bwid
    if logy:
        ax.set_yscale("log")
    ax.set_xlim([min(xs) - bwid, max(x)])
    ax.legend(ncol=4, bbox_to_anchor=(0.5, 1.275), loc="upper center")
    ax.set_ylabel(ylabel)
    xavg = [(x[i] + xs[i]) / 2 - bwid / 2 for i in range(len(x))]
    ax.set_xticks(xavg)
    ax.set_xticklabels(CASE_LABELS)
    plt.xticks(rotation=-15)
    plt.subplots_adjust(left=0.17, top=0.78, bottom=0.22, right=0.95)
    # bbox_inches='tight' rather than hand-tuned margins: the rotated multi-line
    # case labels and the legend above the axes both overflow otherwise, and the
    # overflow depends on the data range.
    plt.savefig(f"figures/{outname}", bbox_inches="tight")
    plt.close()
    print(f"saved figures/{outname}")


def main():
    _bar_figure("speedup", "Speed-up", "approx-well_stirred_reactor-speedup.pdf")
    _bar_figure("steps_ratio", "Steps ratio", "approx-well_stirred_reactor-steps-ratio.pdf")
    _bar_figure("lin_iters", "Linear Iterations", "approx-lin_iters-well_stirred_reactor.pdf")
    _bar_figure("nonlinear_iters", "Nonlinear Iterations",
                "approx-nonlinear_iters-well_stirred_reactor.pdf")
    _bar_figure("condition", "Condition Number",
                "approx-condition-well_stirred_reactor.pdf", logy=True)
    _bar_figure("sparsity", "Sparsity [\\%]", "approx-sparsity-well_stirred_reactor.pdf")


if __name__ == "__main__":
    main()
