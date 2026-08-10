"""EGR catalytic reactor chain study: Hydrogen + PlatinumMedium in the
egr_catalytic_chain problem (3-stage cyclic network: last stage's exhaust
partially recycles to the first stage's inlet, each stage loses heat to a
shared ambient/coolant Wall). The first CYCLIC-topology + Wall-heat-loss
network in this harness -- every other network problem (network_combustor_
exhaust, network_afterburner, n_reactors, cracker_combustor) is feed-forward.

NOTE: PlatinumLarge's embedded 'surface-large' phase in hydrogen-10-28.yaml
is non-catalytic (2 reactions, none touching a gas species -- verified) and
must NOT be used here. PlatinumMedium (5 species, 5 reactions, real H2/O2/
H2O adsorption-desorption) is what this problem was tuned against.
PlatinumSmall is even more complete (14 reactions, 11 touching gas species)
but was not the surface the tuning below was validated against -- a
candidate follow-up refinement, not used in this study.

Two studies live here:
  1. Solver ablation at a STRESS operating point (wall_u=174 W/m2/K, just
     below the chain's ignition/extinction cliff at ~175 -- the "nice"
     physics point at wall_u=30 is numerically easy for every config and
     doesn't differentiate them). Uses runtype='steady'
     (advance_to_steady_state) -- fixed-endtime advance()/step() grinds
     through many tiny CVODES steps once this stiff coupled system is near
     its converged state and is impractical for a performance benchmark
     here; advance_to_steady_state is both the correct tool and matches the
     standalone prototype's own methodology.
  2. Physics trajectory figures (nominal walled+EGR, adiabatic, EGR-off) at
     wall_u=30 via runtype='plot'. Uses the MASS-FRACTION baseline
     (preconditioned=False) -- the preconditioned mole formulation also
     converges correctly here but resolves the real-time ignition
     trajectory far less efficiently (confirmed: mass ~0.4s vs precon
     grinding past 200,000 steps for the same fixed endtime); the physics
     is formulation-independent so this is a legitimate, cheaper choice for
     a trajectory figure specifically (verified elsewhere in this project to
     agree with the preconditioned formulation to <1e-3 relative).

Local (non-SLURM) driver in the style of connector.py / cracker.py:
    python egr.py run [nruns]   # solver ablation (stress point)
    python egr.py combine       # merge egr_data/*.yaml -> egr.yaml
    python egr.py figures       # ablation comparison figure
    python egr.py plot          # 3 physics trajectory figures (nominal/adiabatic/egroff)
    python egr.py n4            # N=4 mechanical-extension smoke check (prints only)
Default with no args: run 1, combine, plot.
"""
import os
import sys
import ruamel.yaml
import matplotlib.pyplot as plt
from cantera_adaptive_testing.models import Hydrogen
from cantera_adaptive_testing.surfaces import PlatinumMedium

name = "egr"
direc = f"{name}_data"
yml = f"{name}.yaml"
problem = "egr_catalytic_chain"

T_FRESH, PHI = 700, 0.4
N_STAGES = 3
WALL_A = 10.0
U_NOMINAL = 30.0
U_STRESS = 174.0   # validated near-extinction: 172 ignited, 175 extinct
EGR_NOMINAL = 0.20

CONN = dict(enable_flow_devices=True,
            enable_connector_composition_dependence=True,
            enable_connector_pressure_composition_dependence=True)
ABLATION_CONFIGS = [
    ("mass", dict(preconditioned=False, moles=False)),
    ("moles", dict(preconditioned=False, moles=True)),
    ("precon", dict(preconditioned=True, moles=True)),
    ("precon-conn", dict(preconditioned=True, moles=True, **CONN)),
    ("precon-conn-walls", dict(preconditioned=True, moles=True, **CONN, enable_walls=True)),
]


def run_ablation(runs=1):
    for _ in range(runs):
        for tag, cfg in ABLATION_CONFIGS:
            cm = Hydrogen(prefix="stress", T=T_FRESH, phi=PHI, runtype="steady",
                          max_steps=200000, log=True, out_dir=direc,
                          append_ss=False, **cfg)
            cm.add_surface(PlatinumMedium())
            cm.egr_catalytic_chain(n_stages=N_STAGES, egr_ratio=EGR_NOMINAL,
                                    wall_u=U_STRESS, wall_a=WALL_A)
            del cm


def combine_egr_yamls(datadir=direc, out_yml=yml):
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


def ablation_figure():
    yaml = ruamel.yaml.YAML()
    with open(yml, "r") as f:
        data = yaml.load(f)
    prefix = "Hydrogen-stress-PlatinumMedium-"
    labels, runtimes, steps = [], [], []
    for tag, _ in ABLATION_CONFIGS:
        for case, probs in data.items():
            if problem not in probs or not case.startswith(prefix):
                continue
            tail = case[len(prefix):]
            # classifier append order in model_base.py: etb, efo, efd, ewl, ecd, epd
            token = {"mass": "mass", "moles": "moles", "precon": "0ep00",
                     "precon-conn": "0ep00-efd-ecd-epd",
                     "precon-conn-walls": "0ep00-efd-ewl-ecd-epd"}[tag]
            if tail == token:
                labels.append(tag)
                runtimes.append(float(probs[problem]["runtime"]))
                steps.append(float(probs[problem]["steps"] or 0))
    fig, ax = plt.subplots(1, 1, figsize=(7, 4.5))
    ax.bar(range(len(labels)), runtimes, color="#7570b3")
    for i, (rt, st) in enumerate(zip(runtimes, steps)):
        ax.text(i, rt, f"{st:,.0f}\nsteps", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=9)
    ax.set_ylabel("Mean time-to-steady-state $[s]$")
    ax.set_title(f"stress point, U={U_STRESS:.0f} W/m$^2$/K", fontsize=13)
    os.makedirs("figures", exist_ok=True)
    plt.tight_layout()
    plt.savefig(f"figures/{name}-ablation-{problem}.pdf")
    plt.close(fig)
    for lbl, rt, st in zip(labels, runtimes, steps):
        print(f"{lbl:20s} {rt:7.3f} s  {st:9,.0f} steps")


def physics_figures():
    variants = [
        ("nominal", dict(wall_u=U_NOMINAL, egr_ratio=EGR_NOMINAL)),
        ("adiabatic", dict(wall_u=0.0, egr_ratio=EGR_NOMINAL)),
        ("egroff", dict(wall_u=U_NOMINAL, egr_ratio=0.0)),
    ]
    for prefix, kw in variants:
        cm = Hydrogen(prefix=prefix, T=T_FRESH, phi=PHI, runtype="plot",
                      preconditioned=False, moles=False, endtime=8.0,
                      max_steps=200000, log=False, out_dir=direc, record_steps=20)
        cm.add_surface(PlatinumMedium())
        cm.egr_catalytic_chain(n_stages=N_STAGES, wall_a=WALL_A, **kw)
        Ts = [round(s.T, 1) for s in cm.net.reactors]
        print(f"{prefix:10s} figure written ({cm.curr_name}): stage T = {Ts}")
        del cm


def n4_check():
    cm = Hydrogen(prefix="n4check", T=T_FRESH, phi=PHI, runtype="steady",
                  preconditioned=True, moles=True, max_steps=200000,
                  log=False, out_dir=direc, append_ss=False)
    cm.add_surface(PlatinumMedium())
    cm.egr_catalytic_chain(n_stages=4, egr_ratio=EGR_NOMINAL, wall_u=U_NOMINAL, wall_a=WALL_A)
    Ts = [round(s.T, 1) for s in cm.net.reactors]
    print(f"N=4 mechanical extension: steps={cm.net.solver_stats['steps']}, stage T = {Ts}")


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        run_ablation(1)
        combine_egr_yamls()
        physics_figures()
    elif args[0] == "run":
        run_ablation(int(args[1]) if len(args) > 1 else 1)
        combine_egr_yamls()
    elif args[0] == "combine":
        combine_egr_yamls()
    elif args[0] == "figures":
        ablation_figure()
    elif args[0] == "plot":
        physics_figures()
    elif args[0] == "n4":
        n4_check()
    else:
        print(__doc__)
