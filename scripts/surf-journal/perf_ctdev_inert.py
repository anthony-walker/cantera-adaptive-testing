"""Inert-surface control for the WSR campaign.

perf_ctdev (catalytic surface) and perf_ctdev_nosurf (no surface) together show
that attaching a surface raises the preconditioned speed-up, because it slows
the direct solver more than the preconditioned one. They cannot say whether that
is caused by the 11 extra equations or by their chemistry, since the two arms
differ in both.

This is the third arm that separates them: the same 11 surface species and the
same coverage equations, with every surface reaction rate multiplied by zero.
Dimension is held fixed and only the chemistry is removed, so

    nosurf   -> inert    isolates the cost of the extra equations
    inert    -> reacting isolates the cost of their chemistry

The inertness is applied at runtime via Interface.set_multiplier(0.0) rather
than by editing mechanism files: the surface-small phase is embedded separately
in all 15 host gas files, so a file-based inert twin would mean editing every
one of them and risking a difference other than the intended one.

Note this is a deliberate, controlled use of an inert surface. The same
condition arising *accidentally* -- PlatinumLarge resolving to zero
gas-touching reactions -- is the bug that invalidated the original campaign;
here it is the point, and it is recorded as inert_surface in the logged thermo
block so the two can never be confused.

    python perf_ctdev_inert.py run [nruns]
    python perf_ctdev_inert.py status
    python perf_ctdev_inert.py combine
"""
import os
import sys
import subprocess
import ruamel.yaml
import cantera_adaptive_testing.models as models
import cantera_adaptive_testing.surfaces as surfaces
from cantera_adaptive_testing.provenance import is_current_record
from cantera_adaptive_testing.provenance import AVERAGED_FIELDS as _AVERAGED

from perf_ctdev import MODELS, PROBLEMS, VARIANTS, ENDTIME, MAX_STEPS, _token

name = "perf_ctdev_inert"
direc = f"{name}_data"
yml = f"{name}.yaml"
os.makedirs(direc, exist_ok=True)


def run_one(model_name, surf_name, problem, variant):
    """One isolated cell, identical to perf_ctdev's except for the zeroed
    surface reaction rates."""
    model_cls = getattr(models, model_name)
    surf_cls = getattr(surfaces, surf_name)
    if variant == "mass":
        cfg = dict(preconditioned=False, moles=False)
    else:
        cfg = dict(preconditioned=True, threshold=float(variant))
    m = model_cls(runtype="performance", endtime=ENDTIME, max_steps=MAX_STEPS,
                  log=True, out_dir=direc, inert_surface=True, **cfg)
    m.add_surface(surf_cls())
    getattr(m, problem)()
    print(f"DONE {model_name} {surf_name} {problem} {variant}")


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
            parts = case_key.split("-")
            if len(parts) < 3:
                continue
            for problem, entry in probs.items():
                if "exception" in entry:
                    continue
                if not is_current_record(entry):
                    continue  # pre-fix record; must be re-run, not resumed
                key = (parts[0], parts[1], problem, parts[2])
                counts[key] = counts.get(key, 0) + 1
    return counts


def status():
    counts = _scan_counts()
    total = len(MODELS) * len(PROBLEMS) * len(VARIANTS)
    for model_name, surf_name in MODELS:
        for problem in PROBLEMS:
            done = sum(1 for v in VARIANTS
                       if counts.get((model_name, surf_name, problem, _token(v)), 0) > 0)
            print(f"{model_name:26} {done}/{len(VARIANTS)} variants started")
    print(f"\ntotal repeats recorded: {sum(counts.values())} (target {total} cells x nruns)")


def run(nruns=5):
    counts = _scan_counts()
    total = len(MODELS) * len(PROBLEMS) * len(VARIANTS)
    i = 0
    for model_name, surf_name in MODELS:
        for variant in VARIANTS:
            tok = _token(variant)
            for problem in PROBLEMS:
                i += 1
                key = (model_name, surf_name, problem, tok)
                have = counts.get(key, 0)
                need = nruns - have
                if need <= 0:
                    print(f"[{i}/{total}] {key}: cached ({have}/{nruns})", flush=True)
                    continue
                print(f"[{i}/{total}] {key}: running {need} more "
                      f"(have {have}/{nruns})", flush=True)
                for _ in range(need):
                    out = subprocess.run(
                        [sys.executable, __file__, "run_one",
                         model_name, surf_name, problem, variant],
                        capture_output=True, text=True)
                    if out.returncode != 0 or "DONE" not in out.stdout:
                        print(f"  FAILED (rc={out.returncode}): "
                              f"{out.stderr[-400:]}", flush=True)
                    else:
                        counts[key] = counts.get(key, 0) + 1
                        print(f"  ok ({counts[key]}/{nruns})", flush=True)


def combine(datadir=direc, out_yml=yml):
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
        run_one(args[1], args[2], args[3], args[4])
    elif args[0] == "status":
        status()
    elif args[0] == "combine":
        combine()
    else:
        print(__doc__)
