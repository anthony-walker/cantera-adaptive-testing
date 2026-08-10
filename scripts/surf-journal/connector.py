import os
import re
import sys
import inspect
import subprocess
import ruamel.yaml
import numpy as np
import cantera as ct
import cantera_adaptive_testing.models as models
import matplotlib.pyplot as plt

plt.rcParams['mathtext.fontset'] = 'cm'
plt.rcParams['mathtext.rm'] = 'serif'
plt.rcParams["font.family"] = 'serif'
plt.rcParams['font.size'] = 16

COLORS = ["#d7191c", "#fdae61", "#abd9e9", "#2c7bb6"]

# Named ablation levels for the cross-reactor "connector" Jacobian terms exposed
# by Cantera's ReactorNet.derivative_settings (skip-flow-devices, skip-walls,
# skip-connector-composition-dependence, skip-connector-pressure-composition-
# dependence). Each level enables one more term than the last, so this is a
# clean incremental sweep rather than a full factorial. skip-walls is left off:
# n_reactors's topology (flow-device-coupled reactors only) never instantiates
# a ct.Wall, so toggling it has no effect on this benchmark.
SCENARIOS = [
    ("exclude", {}),
    ("flow", {"enable_flow_devices": True}),
    ("flow-comp", {"enable_flow_devices": True,
        "enable_connector_composition_dependence": True}),
    ("flow-comp-pcomp", {"enable_flow_devices": True,
        "enable_connector_composition_dependence": True,
        "enable_connector_pressure_composition_dependence": True}),
]
SCENARIO_LABELS = {
    "exclude": "neglect connectors",
    "flow": "flow-devices (temperature only)",
    "flow-comp": "flow-devices (+ species mass fractions)",
    "flow-comp-pcomp": "flow-devices (+ species + pressure)",
}
# single-line versions for bar-chart x-tick labels (rotated, so no wrapping)
SCENARIO_XTICK_LABELS = {
    "exclude": "neglect connectors",
    "flow": "flow-devices (T only)",
    "flow-comp": "flow-devices (+ species)",
    "flow-comp-pcomp": "flow-devices (+ species, P)",
}


def scenario_of(case_key):
    """ Map a combined case key (e.g. "GRI-0ep00-efd-ecd-series-3") back to
        its SCENARIOS label by checking which connector classifier tokens
        are present.
    """
    has_efd = "-efd" in case_key
    has_ecd = "-ecd" in case_key
    has_epd = "-epd" in case_key
    if has_efd and has_ecd and has_epd:
        return "flow-comp-pcomp"
    elif has_efd and has_ecd:
        return "flow-comp"
    elif has_efd:
        return "flow"
    else:
        return "exclude"


def run_cases(direc="connector_data", mods=None, nrs_values=range(1, 11),
              endtime=1e-3, T=1000, P=None, surf=None):
    """ Local (non-SLURM) driver: run the n_reactors series network for
        every model/nrs/ablation-level combination and log results as yaml.
        Mirrors short.py's direct-Python run_cases() pattern.
        Kept for interactive/small-scale use -- the production sweep below
        (run_production) uses the subprocess-isolated, resumable driver
        instead, since a clean isolated timing check found A2's
        flow-comp-pcomp scenario has a real, sharp cost cliff between
        nrs=10 (1.8s) and nrs=15 (>120s) -- a genuine numerical finding
        worth capturing, not something a single in-process sweep should
        let take down the rest of the campaign.
    """
    P = ct.one_atm if P is None else P
    if mods is None:
        mods = [models.Hydrogen, models.GRI, models.A2, models.IsoOctane]
    for m_cls in mods:
        for nrs in nrs_values:
            for label, kwargs in SCENARIOS:
                cm = m_cls(log=True, out_dir=direc, runtype="performance",
                    preconditioned=True, moles=True, T=T, P=P,
                    nrs=nrs, series=True, endtime=endtime, **kwargs)
                if surf is not None:
                    cm.add_surface(surf())
                cm.n_reactors()


# --- Production sweep: subprocess-isolated, resumable, no timeout -----------
# Same convention as perf_ctdev.py: each (model, nrs, scenario) repeat is an
# isolated subprocess so a genuine cost cliff (or crash) at one cell cannot
# take the rest of the sweep down with it, and progress is derived by
# scanning the output directory's own ModelBase-written files, not a
# separate tracking file that could drift out of sync.
# Per-model nrs cap: O(n_species^2) connector-composition-dependence terms
# make cost scale badly with n_species x nrs (874sp IsoOctane at nrs=10
# clean-isolated timing exceeded several minutes for the most expensive
# scenario, vs 2.4s for A2 at nrs=15 -- consistent with the ~54x per-pair
# cost ratio implied by 874^2 vs 119^2). Hydrogen/GRI/A2 confirmed cheap
# (<3s) up to nrs=15 clean-isolated; IsoOctane capped lower to stay tractable
# while still showing the trend at moderate model size.
PROD_MODELS = ["Hydrogen", "GRI", "A2", "IsoOctane"]
PROD_NRS_BY_MODEL = {
    "Hydrogen": list(range(1, 11)),
    "GRI": list(range(1, 11)),
    "A2": list(range(1, 11)),
    "IsoOctane": list(range(1, 7)),
}
PROD_DIREC = "connector_data"


def run_one(model_name, nrs, scenario_label, T=1000, P=None):
    P = ct.one_atm if P is None else P
    kwargs = dict(SCENARIOS)[scenario_label]
    m_cls = getattr(models, model_name)
    cm = m_cls(log=True, out_dir=PROD_DIREC, runtype="performance",
               preconditioned=True, moles=True, T=T, P=P,
               nrs=int(nrs), series=True, endtime=1e-3, **kwargs)
    cm.n_reactors()
    print(f"DONE {model_name} {nrs} {scenario_label}")


def _scan_prod_counts(datadir=PROD_DIREC):
    """Count completed repeats per (model, nrs, scenario) from the case
    keys ModelBase already wrote -- same convention as perf_ctdev.py."""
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
        for case_key, probs in data.items():
            entry = probs.get("n_reactors")
            if not entry or "thermo" not in entry:
                continue
            model_name = case_key.split("-")[0]
            nr = entry["thermo"]["n_reactors"]
            scenario = scenario_of(case_key)
            key = (model_name, nr, scenario)
            counts[key] = counts.get(key, 0) + 1
    return counts


def run_production(nruns=5):
    counts = _scan_prod_counts()
    total_cells = sum(len(PROD_NRS_BY_MODEL[m]) for m in PROD_MODELS) * len(SCENARIOS)
    cell_i = 0
    for model_name in PROD_MODELS:
        for nrs in PROD_NRS_BY_MODEL[model_name]:
            for scenario_label, _ in SCENARIOS:
                cell_i += 1
                key = (model_name, nrs, scenario_label)
                have = counts.get(key, 0)
                need = nruns - have
                if need <= 0:
                    print(f"[{cell_i}/{total_cells}] {key}: cached ({have}/{nruns})")
                    continue
                print(f"[{cell_i}/{total_cells}] {key}: running {need} more (have {have}/{nruns})")
                for _ in range(need):
                    out = subprocess.run(
                        [sys.executable, __file__, "run_one",
                         model_name, str(nrs), scenario_label],
                        capture_output=True, text=True)
                    if out.returncode != 0 or "DONE" not in out.stdout:
                        print(f"  FAILED (returncode={out.returncode}): {out.stderr[-500:]}")
                    else:
                        counts[key] = counts.get(key, 0) + 1
                        print(f"  ok ({counts[key]}/{nruns})")


def prod_status():
    counts = _scan_prod_counts()
    for model_name in PROD_MODELS:
        nrs_list = PROD_NRS_BY_MODEL[model_name]
        for scenario_label, _ in SCENARIOS:
            done = sum(1 for nrs in nrs_list if counts.get((model_name, nrs, scenario_label), 0) > 0)
            print(f"{model_name:12} {scenario_label:18} {done}/{len(nrs_list)} nrs values started")


def combine_connector_yamls(direc="connector_data", yml_name="connector.yaml"):
    """ Combine per-process yaml files into one file, keyed by
        "{case}-{n_reactors}" since the number of reactors is not otherwise
        part of the classifier-derived case key. Mirrors performance.py's
        combine_series_parallel_yamls.
    """
    yaml = ruamel.yaml.YAML()
    files = os.listdir(direc)
    files = list(filter(lambda x: ".yaml" in x, files))
    mods, ___ = zip(*inspect.getmembers(models, inspect.isclass))
    fp = lambda x: os.path.join(direc, x)
    cases = {}
    for m in mods:
        curr_files = list(filter(lambda x: x.startswith(m + "-"), files))
        for cf in curr_files:
            with open(fp(cf), "r") as f:
                data = yaml.load(f)
            case_key = list(data.keys())[0]
            entry = data[case_key].get("n_reactors")
            # skip runs that failed (logged as {"exception": ...}, no thermo/state)
            if not entry or "thermo" not in entry:
                continue
            nr = entry["thermo"]["n_reactors"]
            case_key += f"-{nr}"
            if case_key in cases:
                cases[case_key].append(cf)
            else:
                cases[case_key] = [cf]
    case_data = {}
    for case in cases:
        case_data[case] = {}
        for cf in cases[case]:
            with open(fp(cf), "r") as f:
                data = yaml.load(f)
            if not data:
                continue
            for k1, v1 in data.items():
                for k2, v2 in v1.items():
                    if "exception" in v1[k2]:
                        pass
                    elif k2 not in case_data[case]:
                        case_data[case][k2] = v1[k2]
                    else:
                        case_data[case][k2]["runtime"] += v2["runtime"]
                        case_data[case][k2]["nruns"] += 1
    for c in case_data:
        for p in case_data[c]:
            case_data[c][p]["runtime"] /= case_data[c][p]["nruns"]
    with open(yml_name, 'w') as f:
        yaml.dump(case_data, f)


def _load_nrs_series(yml_name, problem, model):
    """ Return {scenario: (sorted nrs list, aligned numerical-stat dict list)}
        for one model, read from the combined connector yaml.
    """
    yaml = ruamel.yaml.YAML()
    with open(yml_name, 'r') as f:
        data = dict(yaml.load(f))
    keys = list(filter(lambda x: x.startswith(model + "-") and "-series-" in x, data.keys()))
    per_scenario = {label: [] for label, _ in SCENARIOS}
    for k in keys:
        if problem not in data[k]:
            continue
        entry = data[k][problem]
        nr = int(entry["thermo"]["n_reactors"])
        label = scenario_of(k)
        per_scenario[label].append((nr, entry))
    result = {}
    for label, entries in per_scenario.items():
        entries.sort(key=lambda x: x[0])
        result[label] = entries
    return result


def connector_runtime_figure(yml_name="connector.yaml", problem="n_reactors", model="GRI"):
    series = _load_nrs_series(yml_name, problem, model)
    fig, ax = plt.subplots(1, 1)
    for i, (label, _) in enumerate(SCENARIOS):
        entries = series[label]
        if not entries:
            continue
        nrs, runtimes = zip(*[(nr, e["runtime"]) for nr, e in entries])
        ax.plot(nrs, runtimes, color=COLORS[i], marker="s", label=SCENARIO_LABELS[label])
    ax.set_xlabel("Number of Reactors")
    ax.set_ylabel("Clocktime [$s$]")
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=1)
    plt.savefig(f"figures/connector-clocktime-{model}-{problem}.pdf", bbox_inches='tight')
    plt.close()


def connector_speedup_figure(yml_name="connector.yaml", problem="n_reactors", model="GRI", baseline="exclude"):
    series = _load_nrs_series(yml_name, problem, model)
    base = {nr: e["runtime"] for nr, e in series[baseline]}
    fig, ax = plt.subplots(1, 1)
    for i, (label, _) in enumerate(SCENARIOS):
        if label == baseline:
            continue
        overlap = [(nr, base[nr] / e["runtime"]) for nr, e in series[label] if nr in base]
        if not overlap:
            continue
        nrs, speedup = zip(*overlap)
        ax.plot(nrs, speedup, color=COLORS[i], marker="s", label=SCENARIO_LABELS[label])
    ax.axhline(1.0, color="k", linestyle=":", linewidth=1)
    ax.set_xlabel("Number of Reactors")
    ax.set_ylabel(f"Speed-up vs. {SCENARIO_LABELS[baseline]}")
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=1)
    plt.savefig(f"figures/connector-speedup-{model}-{problem}.pdf", bbox_inches='tight')
    plt.close()


def connector_steps_ratio_figure(yml_name="connector.yaml", problem="n_reactors", model="GRI", baseline="exclude"):
    series = _load_nrs_series(yml_name, problem, model)
    base = {nr: int(e["numerical"]["steps"]) for nr, e in series[baseline]}
    fig, ax = plt.subplots(1, 1)
    for i, (label, _) in enumerate(SCENARIOS):
        if label == baseline:
            continue
        overlap = [(nr, int(e["numerical"]["steps"]) / base[nr]) for nr, e in series[label] if nr in base]
        if not overlap:
            continue
        nrs, ratio = zip(*overlap)
        ax.plot(nrs, ratio, color=COLORS[i], marker="s", label=SCENARIO_LABELS[label])
    ax.axhline(1.0, color="k", linestyle=":", linewidth=1)
    ax.set_xlabel("Number of Reactors")
    ax.set_ylabel(f"Steps ratio vs. {SCENARIO_LABELS[baseline]}")
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=1)
    plt.savefig(f"figures/connector-steps-ratio-{model}-{problem}.pdf", bbox_inches='tight')
    plt.close()


def connector_condition_sparsity_bar(yml_name="connector.yaml", problem="n_reactors", model="GRI", nrs=None):
    """ Grouped bar chart of condition number and sparsity across ablation
        levels at one representative network size (largest available if
        nrs is not given), mirroring reaction.py's model_evaluation_bar.
    """
    series = _load_nrs_series(yml_name, problem, model)
    # keep scenarios in their canonical SCENARIOS order/color so a missing
    # scenario never shifts another scenario's color
    present = [(i, label) for i, (label, _) in enumerate(SCENARIOS) if series[label]]
    if nrs is None:
        available_nrs = [set(nr for nr, _ in series[label]) for _, label in present]
        common_nrs = set.intersection(*available_nrs) if available_nrs else set()
        if not common_nrs:
            return
        nrs = max(common_nrs)
    labels = []
    bar_colors = []
    conditions = []
    sparsities = []
    for i, label in present:
        by_nrs = dict(series[label])
        if nrs not in by_nrs:
            continue
        num = by_nrs[nrs]["numerical"]
        labels.append(label)
        bar_colors.append(COLORS[i])
        conditions.append(float(num["condition"]))
        nnz = int(num["nonzero_elements"])
        total = int(num["total_elements"])
        sparsities.append((total - nnz) / total * 100)
    if not labels:
        return
    x = np.arange(len(labels))
    xtick_labels = [SCENARIO_XTICK_LABELS[l] for l in labels]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
    ax1.bar(x, conditions, color=bar_colors, edgecolor="black")
    ax1.set_xticks(x)
    ax1.set_xticklabels(xtick_labels, rotation=40, ha="right")
    ax1.set_ylabel("Condition Number")
    ax2.bar(x, sparsities, color=bar_colors, edgecolor="black")
    ax2.set_xticks(x)
    ax2.set_xticklabels(xtick_labels, rotation=40, ha="right")
    ax2.set_ylabel("Sparsity %")
    fig.suptitle(f"{model}: {nrs} reactors")
    plt.subplots_adjust(wspace=0.35)
    plt.savefig(f"figures/connector-condition-sparsity-{model}-{problem}.pdf", bbox_inches='tight')
    plt.close()


if __name__ == "__main__":
    direc = "connector_data"
    yml = "connector.yaml"
    args = sys.argv[1:]
    if not args or args[0] == "run":
        run_production(int(args[1]) if len(args) > 1 else 5)
        combine_connector_yamls(direc=direc, yml_name=yml)
    elif args[0] == "run_one":
        run_one(args[1], args[2], args[3])
    elif args[0] == "status":
        prod_status()
    elif args[0] == "combine":
        combine_connector_yamls(direc=direc, yml_name=yml)
    elif args[0] == "figures":
        for model in PROD_MODELS:
            connector_runtime_figure(yml_name=yml, model=model)
            connector_speedup_figure(yml_name=yml, model=model)
            connector_steps_ratio_figure(yml_name=yml, model=model)
            connector_condition_sparsity_bar(yml_name=yml, model=model)
    else:
        print("usage: python connector.py [run [nruns] | run_one <model> <nrs> <scenario> | status | combine | figures]")
