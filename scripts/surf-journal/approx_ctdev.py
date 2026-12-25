"""ct-dev re-baseline of the surf-chem paper's gas-phase preconditioner
approximation study (jet.yaml/jth.db, sec:ra "Gas-Phase Preconditioner
Approximations Analysis"), replacing the Feb-2025 ext_fork data.

A2/A3/C1/C5 are four near-identical-size (119 sp), different-fuel jet-fuel
surrogates used to isolate the impact of enabling/disabling third-body and
fall-off reactions on preconditioner performance, independent of raw
mechanism size. Gas-only (no surface) -- confirmed via jet.yaml's stored
config (surface: ""). Unlike perf_ctdev.py's WSR campaign, this reuses the
ORIGINAL steady-state-time-lookup methodology (endtime=0, runsteps=0,
ModelBase looks up a physically-motivated per-model endtime from
cantera_adaptive_testing/models/conditions.db's STEADY_STATE_TIME table --
confirmed those entries still exist and are physical/model properties, not
solver-implementation-dependent, so still valid on ct-dev) rather than the
fixed endtime=0.001 used elsewhere in this re-baseline.

Threshold is fixed at 0 throughout (exact preconditioner) -- this study
isolates gas-phase approximations "without thresholding" per content.tex:394.

5 variants per model: mass (direct baseline) + 4 falloff/thirdbody
combinations (base, +thirdbody, +falloff, +both), x 2 problems
(well_stirred_reactor, plug_flow_reactor) x nruns=5.

Same subprocess-isolated, resumable, no-timeout convention as perf_ctdev.py.

Usage:
    python approx_ctdev.py run [nruns]     # run the full study (default nruns=5)
    python approx_ctdev.py run_one <model> <problem> <variant>
                                            # ONE isolated run (internal)
    python approx_ctdev.py status          # report per-cell completion counts
    python approx_ctdev.py combine         # merge approx_ctdev_data/*.yaml -> approx_ctdev.yaml
"""
import os
import sys
import subprocess
import ruamel.yaml
import cantera_adaptive_testing.models as models
from cantera_adaptive_testing.provenance import is_current_record
from cantera_adaptive_testing.provenance import AVERAGED_FIELDS as _AVERAGED

name = "approx_ctdev"
direc = f"{name}_data"
yml = f"{name}.yaml"
os.makedirs(direc, exist_ok=True)

MODELS = ["A2", "A3", "C1", "C5"]
PROBLEMS = ["well_stirred_reactor", "plug_flow_reactor"]
# (variant token, kwargs) -- mirrors jet.yaml's own classifier tokens exactly
# (etb=enable_thirdbody, efo=enable_falloff) so combine/analysis matches the
# paper's existing conventions.
VARIANTS = [
    ("mass", dict(preconditioned=False, moles=False)),
    ("0ep00", dict(preconditioned=True, threshold=0.0)),
    ("0ep00-etb", dict(preconditioned=True, threshold=0.0, enable_thirdbody=True)),
    ("0ep00-efo", dict(preconditioned=True, threshold=0.0, enable_falloff=True)),
    ("0ep00-etb-efo", dict(preconditioned=True, threshold=0.0,
                            enable_thirdbody=True, enable_falloff=True)),
]


def run_one(model_name, problem, variant_tok):
    cfg = dict(VARIANTS)[variant_tok]
    m_cls = getattr(models, model_name)
    cm = m_cls(runtype="performance", log=True, out_dir=direc,
               max_steps=100000, **cfg)
    getattr(cm, problem)()
    print(f"DONE {model_name} {problem} {variant_tok}")


def _scan_counts(datadir=direc):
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
            model_name = case_key.split("-")[0]
            variant_tok = case_key[len(model_name) + 1:]
            for problem, entry in probs.items():
                if "exception" in entry:
                    continue
                if not is_current_record(entry):
                    continue  # pre-fix record; must be re-run, not resumed
                key = (model_name, problem, variant_tok)
                counts[key] = counts.get(key, 0) + 1
    return counts


def status():
    counts = _scan_counts()
    for model_name in MODELS:
        for problem in PROBLEMS:
            done = sum(1 for tok, _ in VARIANTS if counts.get((model_name, problem, tok), 0) > 0)
            print(f"{model_name:6} {problem:22} {done}/{len(VARIANTS)} variants started")


def run(nruns=5):
    counts = _scan_counts()
    total_cells = len(MODELS) * len(PROBLEMS) * len(VARIANTS)
    cell_i = 0
    for model_name in MODELS:
        for variant_tok, _ in VARIANTS:
            for problem in PROBLEMS:
                cell_i += 1
                key = (model_name, problem, variant_tok)
                have = counts.get(key, 0)
                need = nruns - have
                if need <= 0:
                    print(f"[{cell_i}/{total_cells}] {key}: cached ({have}/{nruns})")
                    continue
                print(f"[{cell_i}/{total_cells}] {key}: running {need} more (have {have}/{nruns})")
                for _ in range(need):
                    out = subprocess.run(
                        [sys.executable, __file__, "run_one",
                         model_name, problem, variant_tok],
                        capture_output=True, text=True)
                    if out.returncode != 0 or "DONE" not in out.stdout:
                        print(f"  FAILED (returncode={out.returncode}): {out.stderr[-500:]}")
                    else:
                        counts[key] = counts.get(key, 0) + 1
                        print(f"  ok ({counts[key]}/{nruns})")


def combine(datadir=direc, out_yml=yml):
    yaml = ruamel.yaml.YAML()
    files = [f for f in os.listdir(datadir) if f.endswith(".yaml")]
    cases = {}
    for fn in files:
        with open(os.path.join(datadir, fn)) as f:
            data = yaml.load(f)
        if not data:
            continue
        case_key = list(data.keys())[0]
        cases.setdefault(case_key, []).append(fn)
    case_data = {}
    for case, case_files in cases.items():
        case_data[case] = {}
        for cf in case_files:
            with open(os.path.join(datadir, cf)) as f:
                data = yaml.load(f)
            for k1, v1 in data.items():
                for k2, v2 in v1.items():
                    if "exception" in v2:
                        continue
                    # see perf_ctdev.combine: averaging a pre-fix runtime
                    # (setup-inclusive, unpinned BLAS) against a corrected one
                    # yields a number belonging to neither regime
                    if not is_current_record(v2):
                        continue
                    if k2 not in case_data[case]:
                        case_data[case][k2] = v2
                    else:
                        for field in _AVERAGED:
                            if field in v2:
                                case_data[case][k2][field] += v2[field]
                        case_data[case][k2]["nruns"] += 1
    for c in case_data:
        for p in case_data[c]:
            for field in _AVERAGED:
                if field in case_data[c][p]:
                    case_data[c][p][field] /= case_data[c][p]["nruns"]
    with open(out_yml, "w") as f:
        yaml.dump(case_data, f)
    print(f"combined {out_yml}: {len(case_data)} cases")


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args or args[0] == "run":
        run(int(args[1]) if len(args) > 1 else 5)
    elif args[0] == "run_one":
        run_one(args[1], args[2], args[3])
    elif args[0] == "status":
        status()
    elif args[0] == "combine":
        combine()
    else:
        print(__doc__)
