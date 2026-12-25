"""Gas-only (no-surface) companion to perf_ctdev.py.

The paper's fig:wsr_noplat compares the WSR with and without a platinum
surface, but the without-surface panel was still fork-era data while the
with-surface panel had been re-baselined on ct-dev -- the comparison was being
drawn across two different Cantera implementations. This runs the identical
campaign with the surface detached so both panels come from the same build.

Identical to perf_ctdev.py in every respect (same 15 model classes, same
mechanism files, same 19 thresholds + mass baseline, same endtime/max_steps,
same subprocess isolation and no-timeout policy) except that add_surface() is
never called. The *Pt model classes are reused deliberately: they point at the
same underlying gas mechanism file as their non-Pt counterparts, so the gas
phase is byte-identical to the with-surface run and the only difference is the
absence of the surface phase.

Note the case keys here are two-part (Model-token), not three-part
(Model-Surface-token) -- ModelBase only appends the surface name when a
surface is attached.

    python perf_ctdev_nosurf.py run [nruns]
    python perf_ctdev_nosurf.py status
    python perf_ctdev_nosurf.py combine
"""
import os
import sys
import subprocess
import ruamel.yaml
import cantera_adaptive_testing.models as models
from cantera_adaptive_testing.provenance import is_current_record
from cantera_adaptive_testing.provenance import AVERAGED_FIELDS as _AVERAGED

from perf_ctdev import MODELS, PROBLEMS, VARIANTS, ENDTIME, MAX_STEPS, _token

name = "perf_ctdev_nosurf"
direc = f"{name}_data"
yml = f"{name}.yaml"
os.makedirs(direc, exist_ok=True)


def run_one(model_name, problem, variant):
    """Run ONE isolated gas-only case, as a subprocess."""
    model_cls = getattr(models, model_name)
    if variant == "mass":
        cfg = dict(preconditioned=False, moles=False)
    else:
        cfg = dict(preconditioned=True, threshold=float(variant))
    m = model_cls(runtype="performance", endtime=ENDTIME, max_steps=MAX_STEPS,
                  log=True, out_dir=direc, **cfg)
    # deliberately no add_surface() -- this is the whole point of this driver
    getattr(m, problem)()
    print(f"DONE {model_name} {problem} {variant}")


def _scan_counts(datadir=direc):
    """Count completed repeats per (model, problem, variant) from the case
    keys ModelBase wrote. Keys are Model-token here (no surface segment)."""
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
            parts = case_key.split("-")
            if len(parts) < 2:
                continue
            model_name, var_tok = parts[0], parts[-1]
            for problem, entry in probs.items():
                if "exception" in entry:
                    continue
                if not is_current_record(entry):
                    continue  # pre-fix record; must be re-run, not resumed
                key = (model_name, problem, var_tok)
                counts[key] = counts.get(key, 0) + 1
    return counts


def status():
    counts = _scan_counts()
    total_cells = len(MODELS) * len(PROBLEMS) * len(VARIANTS)
    for model_name, _surf in MODELS:
        for problem in PROBLEMS:
            done = sum(1 for v in VARIANTS
                       if counts.get((model_name, problem, _token(v)), 0) > 0)
            print(f"{model_name:26} {problem:26} {done}/{len(VARIANTS)} variants started")
    print(f"\ntotal repeats recorded: {sum(counts.values())} "
          f"(target {total_cells} cells x nruns)")


def run(nruns=5):
    counts = _scan_counts()
    total_cells = len(MODELS) * len(PROBLEMS) * len(VARIANTS)
    cell_i = 0
    for model_name, _surf in MODELS:
        for variant in VARIANTS:
            tok = _token(variant)
            for problem in PROBLEMS:
                cell_i += 1
                key = (model_name, problem, tok)
                have = counts.get(key, 0)
                need = nruns - have
                if need <= 0:
                    print(f"[{cell_i}/{total_cells}] {key}: cached ({have}/{nruns})", flush=True)
                    continue
                print(f"[{cell_i}/{total_cells}] {key}: running {need} more "
                      f"(have {have}/{nruns})", flush=True)
                for _ in range(need):
                    out = subprocess.run(
                        [sys.executable, __file__, "run_one",
                         model_name, problem, variant],
                        capture_output=True, text=True)
                    if out.returncode != 0 or "DONE" not in out.stdout:
                        print(f"  FAILED (returncode={out.returncode}): "
                              f"{out.stderr[-500:]}", flush=True)
                    else:
                        counts[key] = counts.get(key, 0) + 1
                        print(f"  ok ({counts[key]}/{nruns})", flush=True)


def combine(datadir=direc, out_yml=yml):
    """Merge per-run yamls into one aggregate, averaging runtime across
    repeats (same logic as perf_ctdev.combine)."""
    yaml = ruamel.yaml.YAML()
    cases = {}
    for fn in os.listdir(datadir):
        if not fn.endswith(".yaml"):
            continue
        with open(os.path.join(datadir, fn)) as f:
            data = yaml.load(f)
        if not data:
            continue
        cases.setdefault(list(data.keys())[0], []).append(fn)
    case_data = {}
    for case, case_files in cases.items():
        case_data[case] = {}
        for cf in case_files:
            with open(os.path.join(datadir, cf)) as f:
                data = yaml.load(f)
            for _k1, v1 in data.items():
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
