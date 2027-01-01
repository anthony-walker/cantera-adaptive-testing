"""Why is the preconditioned solver faster? One row per model, one panel per measurement.

The top panels are an identity, clocktime = time steps x mean clocktime per time step,
so the ratios (direct over preconditioned) multiply to the speed-up; the bottom panels show what drives the two ratios.

    python breakdown_figures.py     # figures/breakdown-{perf,approx}.pdf

Needs perf_ctdev.yaml, approx_ctdev.yaml and the tables from `conditioning.py combine`.
No thresholding. Condition numbers are medians after ignition and exist only for the
models in conditioning.py; everything else covers the whole run.
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import ruamel.yaml
from perf_ctdev import MODELS

PROBLEM = "plug_flow_reactor"     # the flow reactor the paper calls its WSR
LABELS = ["Hydrogen", "GRI-Mech 3.0", "A2", "C5", r"Jet A with NO$_x$", "Butane", "2-Butanone",
          "Isobutene", r"$n$-Heptane", "Isooctane", "Toluene", r"$n$-Hexadecane", "MD5D",
          r"MD/$n$-heptane", "2-Methyl-nonadecane"]
BLUE, ORANGE = "#2a78d6", "#eb6834"
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 11,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.spines.left": False, "axes.axisbelow": True})


def load_yaml(name):
    with open(name) as f:
        return ruamel.yaml.YAML(typ="safe").load(f)


def conditions(name, **match):
    """{model: (without, with preconditioning)} after ignition."""
    with open(os.path.join("conditioning_data", name)) as f:
        return {r["model"]: (float(r["cond_A"]), float(r["cond_PA"])) for r in csv.DictReader(f)
                if r["phase"] == "after" and all(r[k] == v for k, v in match.items())}


def measure(direct, precon, cond):
    d, p = direct[PROBLEM], precon[PROBLEM]
    nd, n = d["numerical"], p["numerical"]
    speedup = float(d["runtime"]) / float(p["runtime"])
    steps = float(nd["steps"]) / float(n["steps"])
    return dict(speedup=speedup, steps=steps, cost=speedup / steps,
                sparsity=100 * (1 - float(n["nonzero_elements"]) / float(n["total_elements"])),
                iterations=float(n["lin_iters"]) / float(n["nonlinear_iters"]),
                species=round(float(n["total_elements"]) ** 0.5) - 1,
                before=cond[0], after=cond[1])


def draw(series, labels, limits, size, out, names=None):
    """series: list of (rows, color, marker), the rows running from bottom to top."""
    panels = [("speedup", "Speed-up\n(direct / precond.)"), ("steps", "Time steps taken\n(direct / precond.)"),
              ("cost", "Clocktime per time step\n(direct / precond.)"),
              ("sparsity", "Preconditioner\nsparsity [%]"),
              ("iterations", "Linear iterations\nper Newton iteration"),
              ("cond", "Condition number\nafter ignition")]
    fig, axes = plt.subplots(2, 3, sharey=True, figsize=size,
                             gridspec_kw=dict(wspace=0.14, hspace=0.95 / size[1] * 3))
    rows_y = np.arange(len(labels))
    # Each series gets its own line within a row, so equal values stay visible.
    offsets = np.linspace(0.19, -0.19, len(series)) if len(series) > 1 else [0]
    for ax, (key, title) in zip(axes.flat, panels):
        ax.hlines(rows_y, 0, 1, transform=ax.get_yaxis_transform(), color="#efefef", lw=1, zorder=0)
        for (rows, color, mark), offset in zip(series, offsets):
            y = rows_y + offset
            get = lambda k: np.array([r[k] for r in rows])
            if key == "cond":
                ax.hlines(y, get("after"), get("before"), color="#cfcfcf", lw=2, zorder=1)
                ax.plot(get("before"), y, mark, mfc="white", mec=color, mew=1.5, ms=6)
                ax.plot(get("after"), y, mark, color=color, ms=6)
            else:
                if len(series) == 1 and key != "iterations":
                    ax.hlines(y, 0 if key == "sparsity" else 1, get(key), color=color, lw=1.8, alpha=0.35, zorder=1)
                ax.plot(get(key), y, mark, color=color, ms=6.5)
        lo, hi, ticks = limits["ratio" if key in ("speedup", "steps", "cost") else key]
        text = [f"{t:g}" for t in ticks]
        if key not in ("iterations", "sparsity"):
            ax.set_xscale("log")
        if key == "cond":
            text = ["1"] + [rf"$10^{{{int(np.log10(t))}}}$" for t in ticks[1:]]
        elif key in ("speedup", "steps", "cost"):
            ax.axvline(1, color="#666666", ls="--", lw=1, zorder=0)
        ax.set_xlim(lo, hi)
        ax.set_xticks(ticks, text)
        ax.minorticks_off()
        ax.tick_params(axis="y", length=0)
        ax.set_title(title, fontsize=11, pad=5)
    missing = np.isnan([r["before"] for r in series[0][0]])
    if missing.any():
        axes[1, 2].text(0.5, rows_y[missing].mean(), "not measured", style="italic", color="#777777",
                        transform=axes[1, 2].get_yaxis_transform(), ha="center", va="center",
                        fontsize=9.5)
    for row in axes:
        row[0].set_yticks(rows_y, labels, fontsize=10)
        row[0].set_ylim(-0.6, len(labels) - 0.4)
    point = lambda label, color, mark="o", **kw: plt.Line2D(
        [], [], ls="", marker=mark, color=color, ms=6.5, label=label, **kw)
    def legend(ax, handles):
        ax.legend(handles=handles, frameon=False, fontsize=9.5, loc="upper center",
                  bbox_to_anchor=(0.5, -0.5 / (ax.get_position().height * size[1])),
                  handletextpad=0.2, borderaxespad=0)

    legend(axes[1, 2], [point("Without preconditioning", "#555555", mfc="white", mew=1.5),
                        point("With preconditioning", "#555555")])
    if names:
        legend(axes[1, 0], [point(n, c, m) for n, (_, c, m) in zip(names, series)])
    os.makedirs("figures", exist_ok=True)
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print("saved", out)


def show(names, rows):
    for name, r in zip(names, rows):
        print(f"{name:26}", " ".join(f"{k}={v:.4g}" for k, v in r.items()))


def perf():
    data, cond = load_yaml("perf_ctdev.yaml"), conditions("phases.csv", solver="precon")
    rows = [measure(data[f"{m}-{s}-mass"], data[f"{m}-{s}-0ep00"], cond.get(m, (np.nan, np.nan)))
            for m, s in MODELS]
    show([m for m, _ in MODELS], rows)
    draw([(rows, BLUE, "o")], [f"{n} ({r['species']})" for n, r in zip(LABELS, rows)],
         dict(ratio=(0.25, 300, [1, 10, 100]), sparsity=(0, 104, [0, 25, 50, 75, 100]),
              iterations=(0, 5.3, range(6)), cond=(0.3, 1e17, [1, 1e5, 1e10, 1e15])),
         (7.4, 7.6), "figures/breakdown-perf.pdf")


def approx():
    data, models = load_yaml("approx_ctdev.yaml"), ["C5", "C1", "A3", "A2"]
    series = []
    for token, variant, color, mark in (("0ep00", "none", BLUE, "o"),
                                        ("0ep00-etb", "tb", ORANGE, "D")):
        cond = conditions("variants.csv", surface="gas", variant=variant)
        rows = [measure(data[f"{m}-mass"], data[f"{m}-{token}"], cond[m]) for m in models]
        show([f"{m} {token}" for m in models], rows)
        series.append((rows, color, mark))
    draw(series, models, dict(ratio=(0.4, 3.2, [0.5, 1, 2]), sparsity=(0, 104, [0, 25, 50, 75, 100]),
                              iterations=(0, 5.3, range(6)), cond=(0.3, 1e9, [1, 1e3, 1e6])),
         (7.4, 4.3), "figures/breakdown-approx.pdf",
         ["Third-body reactions neglected", "Third-body reactions included"])


if __name__ == "__main__":
    perf()
    approx()
