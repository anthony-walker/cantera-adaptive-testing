"""CVI carbon-deposition study: EthylenePyrolysis + CarbonDeposition in the
cvi_batch_reactor problem (isothermal const-P batch, 8 kPa, pure C2H4 over a
growing pyrocarbon surface) at 1273 K and 1373 K with a preconditioner
threshold sweep.

Local (non-SLURM) driver in the style of connector.py / short.py:
    python cvi.py run [nruns]   # performance runs: mass baseline + threshold sweep, both temps
    python cvi.py combine       # merge cvi_data/*.yaml -> cvi.yaml (averages runtimes)
    python cvi.py figures       # speedup-vs-threshold figure from cvi.yaml
    python cvi.py plot          # trajectory/deposition-history figures (precon, both temps)
Default with no args: run 1, combine.

Case keys carry the temperature as a prefix classifier, e.g.
EthylenePyrolysis-T1373-CarbonDeposition-1em12.
"""
import os
import sys
import ruamel.yaml
import matplotlib.pyplot as plt
from cantera_adaptive_testing.models import EthylenePyrolysis
from cantera_adaptive_testing.surfaces import CarbonDeposition

name = "cvi"
direc = f"{name}_data"
yml = f"{name}.yaml"
problem = "cvi_batch_reactor"

# explicit end time (connector.py pattern) -- no steady-state table needed
ENDTIME = 1.0
# 0 -> exact preconditioner (token 0ep00); decades follow the paper's
# thresholding-analysis convention (tokens 1em18 .. 1em02)
THRESHOLDS = [0, 1e-18, 1e-16, 1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2]
TEMPS = [1273, 1373]
P0 = 8000.0


def opts(T):
    return dict(energy="off", endtime=ENDTIME, log=True, out_dir=direc,
                T=T, P=P0, prefix=f"T{T}")


def run_cases(runs=1):
    for _ in range(runs):
        for T in TEMPS:
            # mass-fraction direct-solve baseline
            cm = EthylenePyrolysis(runtype="performance", preconditioned=False,
                                   moles=False, **opts(T))
            cm.add_surface(CarbonDeposition())
            cm.cvi_batch_reactor()
            del cm
            # preconditioned mole-based threshold sweep
            for th in THRESHOLDS:
                cm = EthylenePyrolysis(runtype="performance", preconditioned=True,
                                       moles=True, threshold=th, **opts(T))
                cm.add_surface(CarbonDeposition())
                cm.cvi_batch_reactor()
                del cm


def combine_cvi_yamls(datadir=direc, out_yml=yml):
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
    print(f"combined {out_yml}: {len(data)} cases")


def _token_threshold(token):
    """0ep00 -> 0.0; 1em12 -> 1e-12"""
    return 0.0 if token.startswith("0") else float(token.replace("m", "-").replace("p", "+"))


def speedup_figure():
    yaml = ruamel.yaml.YAML()
    with open(yml, "r") as f:
        data = yaml.load(f)
    # group runtimes: temperature prefix -> {threshold token or 'mass': runtime}
    groups = {}
    for case, probs in data.items():
        if problem not in probs:
            continue
        parts = case.split("-")
        prefix = parts[1] if len(parts) > 2 and parts[1].startswith("T") else "default"
        groups.setdefault(prefix, {})[parts[-1]] = float(probs[problem]["runtime"])
    fig, ax = plt.subplots(1, 1)
    for prefix in sorted(groups):
        g = groups[prefix]
        if "mass" not in g:
            print(f"{prefix}: no mass baseline, skipping")
            continue
        mass_rt = g.pop("mass")
        toks = sorted(g, key=_token_threshold)
        speedups = [mass_rt / g[t] for t in toks]
        labels = ["0" if t.startswith("0") else f"1e-{t.split('em')[-1]}" for t in toks]
        ax.plot(range(len(toks)), speedups, "o-", label=f"{prefix} (mass {mass_rt:.2f} s)")
        for lbl, s in zip(labels, speedups):
            print(f"{prefix} threshold {lbl}: speedup {s:.2f}x")
    ax.set_xticks(range(len(toks)))
    ax.set_xticklabels(labels, rotation=45)
    ax.axhline(1.0, color="k", linewidth=0.8, linestyle=":")
    ax.set_xlabel("Preconditioner threshold")
    ax.set_ylabel("Speed-up vs mass-fraction baseline")
    ax.legend()
    os.makedirs("figures", exist_ok=True)
    plt.tight_layout()
    plt.savefig(f"figures/{name}-speedup-{problem}.pdf")
    plt.close(fig)


def trajectory_figure():
    for T in TEMPS:
        cm = EthylenePyrolysis(runtype="plot", preconditioned=True, moles=True,
                               energy="off", endtime=ENDTIME, log=False,
                               out_dir=direc, record_steps=10, T=T, P=P0,
                               prefix=f"T{T}")
        cm.add_surface(CarbonDeposition())
        cm.cvi_batch_reactor()
        print("trajectory figure written to figures/ (case", cm.curr_name + ")")
        del cm


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        run_cases(1)
        combine_cvi_yamls()
    elif args[0] == "run":
        run_cases(int(args[1]) if len(args) > 1 else 1)
        combine_cvi_yamls()
    elif args[0] == "combine":
        combine_cvi_yamls()
    elif args[0] == "figures":
        speedup_figure()
    elif args[0] == "plot":
        trajectory_figure()
    else:
        print(__doc__)
