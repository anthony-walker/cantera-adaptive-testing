"""849-species Pt exhaust-oxidation surface mechanism study: PtExhaustEdge +
PlatinumEdge in catalytic_batch_reactor (single closed catalytic reactor).

This is the RMG pre-reduction "edge" sibling of pt-large.yaml's flux-reduced
"core" -- same paper/job (Kreitz et al., ACS Catal. 2022), 14.4x pt-large's
size, the largest surface mechanism in this project (849 species / 3736
reactions on a chemically inert 29-species gas phase -- ALL reactivity is
surface-catalyzed). Framing: a solver/Jacobian scale stress test using RMG's
full unreduced candidate network, not validated combustion chemistry (edge
species carry rougher estimated kinetics than the flux-converged core).

A bounded feasibility check (see project memory) found this mechanism is
numerically tractable but NOT a good fit for interactive/tunable multi-stage
work: catalytic ignition has a ~10s induction delay (vs. small Pt mechanisms'
near-instant light-off) and even 6x-weaker wall cooling than a validated
small-mechanism tuning fully quenches a chain. This study therefore covers
only what was actually validated: (1) the single-reactor light-off/cost
headline result, and (2) a SMALL, FIXED, ADIABATIC multi-stage chain via
egr_catalytic_chain (wall_u=0, no tuning campaign) as a "does the network
wiring generalize to a much larger surface mechanism" check -- not an
EGR-effect demonstration (none was found at any operating point that
actually converged in the feasibility check).

Local driver:
    python edge.py run [nruns]   # single-reactor mass vs precon cost comparison
    python edge.py combine       # merge edge_data/*.yaml -> edge.yaml
    python edge.py figures       # cost comparison bar chart
    python edge.py plot          # light-off trajectory figure
    python edge.py chain         # N=2/N=3 adiabatic fixed-point wiring check (prints only)
Default with no args: run 1, combine, plot.
"""
import os
import sys
import ruamel.yaml
import matplotlib.pyplot as plt
from cantera_adaptive_testing.models import PtExhaustEdge
from cantera_adaptive_testing.surfaces import PlatinumEdge

name = "edge"
direc = f"{name}_data"
yml = f"{name}.yaml"
problem = "catalytic_batch_reactor"

V_STAGE = 2.0e-5
A_CAT = 2.0

CONFIGS = [
    ("mass", dict(preconditioned=False, moles=False)),
    ("precon", dict(preconditioned=True, moles=True)),
]


def run_cases(runs=1):
    for _ in range(runs):
        for tag, cfg in CONFIGS:
            cm = PtExhaustEdge(runtype="steady", max_steps=200000, log=True,
                               out_dir=direc, append_ss=False, **cfg)
            cm.add_surface(PlatinumEdge())
            cm.catalytic_batch_reactor(volume=V_STAGE, area=A_CAT)
            del cm


def combine_edge_yamls(datadir=direc, out_yml=yml):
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
                    {"runtime": 0.0, "nruns": 0, "steps": None})
                if "exception" in entry:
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


def cost_figure():
    yaml = ruamel.yaml.YAML()
    with open(yml, "r") as f:
        data = yaml.load(f)
    labels, runtimes, steps = [], [], []
    for tag, _ in CONFIGS:
        token = "mass" if tag == "mass" else "0ep00"
        for case, probs in data.items():
            if problem not in probs or not case.startswith("PtExhaustEdge-PlatinumEdge-"):
                continue
            if case.split("-")[-1] == token:
                labels.append(tag)
                runtimes.append(float(probs[problem]["runtime"]))
                steps.append(float(probs[problem]["steps"] or 0))
    fig, ax = plt.subplots(1, 1, figsize=(5, 4.5))
    ax.bar(range(len(labels)), runtimes, color="#7570b3")
    for i, (rt, st) in enumerate(zip(runtimes, steps)):
        ax.text(i, rt, f"{rt:.2f}s\n{st:,.0f} steps", ha="center", va="bottom", fontsize=9)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels)
    ax.set_ylim(0, max(runtimes) * 1.35)
    ax.set_ylabel("Mean time-to-steady-state $[s]$")
    ax.set_title("849-sp Pt edge mechanism, single reactor", fontsize=12)
    os.makedirs("figures", exist_ok=True)
    plt.tight_layout()
    plt.savefig(f"figures/{name}-cost-{problem}.pdf")
    plt.close(fig)
    if len(runtimes) == 2:
        print(f"speedup: {runtimes[0] / runtimes[1]:.2f}x  ({labels[0]} {runtimes[0]:.2f}s -> {labels[1]} {runtimes[1]:.2f}s)")
    for lbl, rt, st in zip(labels, runtimes, steps):
        print(f"{lbl:8s} {rt:7.3f} s  {st:9,.0f} steps")


def trajectory_figure():
    cm = PtExhaustEdge(runtype="plot", preconditioned=False, moles=False,
                       endtime=12.0, max_steps=200000, log=False,
                       out_dir=direc, record_steps=20)
    cm.add_surface(PlatinumEdge())
    cm.catalytic_batch_reactor(volume=V_STAGE, area=A_CAT)
    print("trajectory figure written to figures/ (case", cm.curr_name + ")")
    del cm


def chain_check():
    from cantera_adaptive_testing.models import PtExhaustEdge as M
    for n in (2, 3):
        cm = M(runtype="steady", preconditioned=True, moles=True, max_steps=200000,
              log=False, out_dir=direc, append_ss=False)
        cm.add_surface(PlatinumEdge())
        cm.egr_catalytic_chain(n_stages=n, egr_ratio=0.20, wall_u=0.0, wall_a=0.0,
                               mdot_fresh=4e-7, v_stage=V_STAGE, a_cat=A_CAT + 0.5)
        Ts = [round(s.T, 1) for s in cm.net.reactors]
        print(f"N={n} adiabatic fixed-point chain: steps={cm.net.solver_stats['steps']}, stage T = {Ts}")
        del cm


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        run_cases(1)
        combine_edge_yamls()
        trajectory_figure()
    elif args[0] == "run":
        run_cases(int(args[1]) if len(args) > 1 else 1)
        combine_edge_yamls()
    elif args[0] == "combine":
        combine_edge_yamls()
    elif args[0] == "figures":
        cost_figure()
    elif args[0] == "plot":
        trajectory_figure()
    elif args[0] == "chain":
        chain_check()
    else:
        print(__doc__)
