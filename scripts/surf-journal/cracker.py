"""NH3 cracker->combustor reactor-network study: AmmoniaC3 (C3Mech NH3/H2
sub-model, 43 sp) + NickelCracker surface in the cracker_combustor problem.
An isothermal Ni-catalyst cracker (surface chemistry sets the NH3->H2
conversion via N(s)/H(s) site blocking) feeds an adiabatic combustor with a
separate stoichiometric air feed.

The study is a connector-Jacobian ablation: with the historical
skip-everything derivative settings the preconditioned network DIVERGES
(nonlinear-convergence thrashing; erratic dependence on advance targets),
while enabling the cross-reactor connector terms (efd/ecd/epd) makes it
robust. Configs:
    mass         mass-fraction direct-solve baseline
    moles        mole-based, no preconditioner
    precon       preconditioner, skip-everything (paper default) -> diverges
    precon-conn  + flow-device/connector Jacobian terms (efd, ecd, epd)
    precon-all   + falloff and third-body terms as well (etb, efo)

Local driver in the style of connector.py / cvi.py:
    python cracker.py run [nruns]   # performance runs of all configs
    python cracker.py combine       # merge cracker_data/*.yaml -> cracker.yaml
    python cracker.py figures       # runtime/steps comparison figure
    python cracker.py plot          # trajectory figure (precon-conn config)
Default with no args: run 1, combine.

AmmoniaC3Full (5,044 species) is the cluster-scale end of the size ladder:
same configs, pass endtime/max_steps explicitly and expect ~4.5 min + ~3.7 GB
per mechanism load.
"""
import os
import sys
import ruamel.yaml
import matplotlib.pyplot as plt
from cantera_adaptive_testing.models import AmmoniaC3
from cantera_adaptive_testing.surfaces import NickelCracker

name = "cracker"
direc = f"{name}_data"
yml = f"{name}.yaml"
problem = "cracker_combustor"

ENDTIME = 0.6           # ~7 cracker / ~9 combustor residence times
MAX_STEPS = 500000      # generous cap so the diverging config fails loudly
CONN = dict(enable_flow_devices=True,
            enable_connector_composition_dependence=True,
            enable_connector_pressure_composition_dependence=True)
CONFIGS = [
    ("mass", dict(preconditioned=False, moles=False)),
    ("moles", dict(preconditioned=False, moles=True)),
    ("precon", dict(preconditioned=True, moles=True)),
    ("precon-conn", dict(preconditioned=True, moles=True, **CONN)),
    ("precon-all", dict(preconditioned=True, moles=True, **CONN,
                        enable_falloff=True, enable_thirdbody=True)),
]


def run_cases(runs=1):
    for _ in range(runs):
        for tag, cfg in CONFIGS:
            cm = AmmoniaC3(runtype="performance", endtime=ENDTIME,
                           max_steps=MAX_STEPS, log=True, out_dir=direc, **cfg)
            cm.add_surface(NickelCracker())
            cm.cracker_combustor()
            del cm


def combine_cracker_yamls(datadir=direc, out_yml=yml):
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
                d = data.setdefault(case, {}).setdefault(prob,
                    {"runtime": 0.0, "nruns": 0, "failures": 0, "steps": None})
                if "exception" in entry:
                    d["failures"] += 1
                    continue
                d["runtime"] += entry["runtime"]
                d["nruns"] += entry["nruns"]
                steps = entry.get("numerical", {}).get("steps")
                if steps is not None:
                    d["steps"] = float(steps)
    for case in data:
        for prob in data[case]:
            if data[case][prob]["nruns"] > 0:
                data[case][prob]["runtime"] /= data[case][prob]["nruns"]
    with open(out_yml, "w") as f:
        yaml.dump(data, f)
    print(f"combined {out_yml}: {len(data)} cases")


def comparison_figure():
    yaml = ruamel.yaml.YAML()
    with open(yml, "r") as f:
        data = yaml.load(f)
    prefix = "AmmoniaC3-NickelCracker-"
    labels, runtimes, steps, failed = [], [], [], []
    for case, probs in data.items():
        if problem not in probs or not case.startswith(prefix):
            continue
        entry = probs[problem]
        labels.append(case[len(prefix):].replace("0ep00", "precon"))
        ok = entry["nruns"] > 0
        failed.append(not ok)
        runtimes.append(float(entry["runtime"]) if ok else 0.0)
        steps.append(float(entry["steps"]) if ok and entry["steps"] else 0.0)
    if not labels:
        print("no cases found in", yml)
        return
    top = max(runtimes) * 1.15 if any(runtimes) else 1.0
    fig, ax = plt.subplots(1, 1, figsize=(7, 4.5))
    for i, (lbl, rt, st, fl) in enumerate(zip(labels, runtimes, steps, failed)):
        if fl:
            ax.bar(i, top, color="none", edgecolor="crimson", hatch="//")
            ax.text(i, top * 0.5, f"diverged\n(>{MAX_STEPS//1000}k steps)",
                    ha="center", va="center", color="crimson", fontsize=8, rotation=90)
        else:
            ax.bar(i, rt, color="#7570b3")
            ax.text(i, rt, f"{st:,.0f}\nsteps", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("Mean runtime $[s]$")
    os.makedirs("figures", exist_ok=True)
    plt.tight_layout()
    plt.savefig(f"figures/{name}-comparison-{problem}.pdf")
    plt.close(fig)
    for lbl, rt, st, fl in zip(labels, runtimes, steps, failed):
        print(f"{lbl:35s} " + ("DIVERGED" if fl else f"{rt:6.2f} s  {st:9,.0f} steps"))


def trajectory_figure():
    cm = AmmoniaC3(runtype="plot", preconditioned=True, moles=True,
                   endtime=ENDTIME, max_steps=MAX_STEPS, log=False,
                   out_dir=direc, record_steps=20, **CONN)
    cm.add_surface(NickelCracker())
    cm.cracker_combustor()
    print("trajectory figure written to figures/ (case", cm.curr_name + ")")
    del cm


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        run_cases(1)
        combine_cracker_yamls()
    elif args[0] == "run":
        run_cases(int(args[1]) if len(args) > 1 else 1)
        combine_cracker_yamls()
    elif args[0] == "combine":
        combine_cracker_yamls()
    elif args[0] == "figures":
        comparison_figure()
    elif args[0] == "plot":
        trajectory_figure()
    else:
        print(__doc__)
