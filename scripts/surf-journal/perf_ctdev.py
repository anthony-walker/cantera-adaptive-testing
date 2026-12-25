"""ct-dev re-baseline of the surf-chem paper's performance campaign
(performance.yaml / nab.yaml), replacing the Feb-2025 ext_prec-fork data.

Two changes from the original SLURM campaign, per the 2026-08-07 staleness
audit (see PAPER_STALENESS_AUDIT.md):
  1. Runs on upstream Cantera main (ct-dev, 4.0.0a2) instead of the retired
     ext_prec fork.
  2. Uses a VERIFIED CATALYTIC surface instead of PlatinumLarge, which was
     confirmed chemically inert (0 gas-touching reactions) on all 15
     surf-performance models. 11 models use the existing PlatinumSmall
     (embedded surface-small phase, 15/24 reactions touch gas); the 4
     large/lowercase-species models use PlatinumSmallLC via new *Pt model
     classes + combined mechanism files built this session (NHexadecanePt,
     MethylFiveDeconatePt, MethylDeconateNHeptanePt, TwoMethylnonadecanePt).

Scope (Anthony, 2026-08-07/08): WSR (plug_flow_reactor) ONLY -- the paper's
network_combustor_exhaust section (and its network_afterburner sibling,
confirmed unused anywhere in content.tex/surf-chem-paper.tex) is being
REPLACED by the biodiesel-EGR N=10 cold-start result, not re-baselined here.
15 models x 20 threshold/mass variants x nruns=5 (reduced from the original
campaign's literal 100 separate process launches per cell -- 90,000 runs was
cluster-scale, confirmed by tracing combine_surf_yamls).

Local (non-SLURM) driver in the style of biodiesel_egr.py's subprocess-
isolated sweep: each individual run is an isolated subprocess so a crash/OOM
on one of the large mechanisms cannot take down the whole campaign, and
there is NO timeout -- large mechanisms are allowed to run to genuine
completion no matter how long, per the RETRACTION lesson in
biodiesel_egr.py (don't call something "too slow" from impatience).
Resumable: progress is derived by scanning the output directory's own
ModelBase-written YAML files (the same convention performance.py's
check_for_all_cases uses), not a separate tracking file that could drift
out of sync.

Usage:
    python perf_ctdev.py run [nruns]     # run the full campaign (default nruns=5)
    python perf_ctdev.py run_one <model> <surf> <problem> <variant>
                                          # ONE isolated run (internal, used as a subprocess)
    python perf_ctdev.py status          # report per-cell completion counts, no runs
    python perf_ctdev.py combine         # merge perf_ctdev_data/*.yaml -> perf_ctdev.yaml
"""
import os
import sys
import subprocess
import ruamel.yaml
import cantera_adaptive_testing.models as models
import cantera_adaptive_testing.surfaces as surfaces
from cantera_adaptive_testing.provenance import is_current_record
from cantera_adaptive_testing.provenance import AVERAGED_FIELDS as _AVERAGED

name = "perf_ctdev"
direc = f"{name}_data"
yml = f"{name}.yaml"
os.makedirs(direc, exist_ok=True)

PROBLEMS = ["plug_flow_reactor"]

# smallest-to-largest so problems surface early, not at the end of a
# multi-day run. (model_class, surface_class) -- 11 models use the
# host-embedded, already-catalytic PlatinumSmall; the 4 largest/lowercase-
# species models use the case-corrected PlatinumSmallLC + a dedicated *Pt
# model class pointing at a combined mechanism file (see verify step in
# PAPER_STALENESS_AUDIT.md follow-up).
MODELS = [
    ("Hydrogen", "PlatinumSmall"),
    ("GRI", "PlatinumSmall"),
    ("A2", "PlatinumSmall"),
    ("C5", "PlatinumSmall"),
    ("JetA", "PlatinumSmall"),
    ("Butane", "PlatinumSmall"),
    ("TwoButonane", "PlatinumSmall"),
    ("IsoButene", "PlatinumSmall"),
    ("NHeptane", "PlatinumSmall"),
    ("IsoOctane", "PlatinumSmall"),
    ("Toluene", "PlatinumSmall"),
    ("NHexadecanePt", "PlatinumSmallLC"),
    ("MethylFiveDeconatePt", "PlatinumSmallLC"),
    ("MethylDeconateNHeptanePt", "PlatinumSmallLC"),
    ("TwoMethylnonadecanePt", "PlatinumSmallLC"),
]

# 0 -> exact preconditioner (token 0ep00); mirrors the original campaign's
# 19-threshold sweep (1e-1 .. 1e-18) plus a "mass" (direct/dense) baseline.
THRESHOLDS = [0] + [10 ** -i for i in range(1, 19)]
VARIANTS = [str(t) for t in THRESHOLDS] + ["mass"]  # 20 total, mass last (most expensive)

ENDTIME = 0.001
MAX_STEPS = 100000  # matches the original campaign's recorded config value


def _token(variant):
    """'0' -> '0ep00'; '1e-06' -> '1em06'; 'mass' -> 'mass' (matches
    ModelBase's own classifier token so file-scanning below matches how
    ModelBase names its case keys)."""
    if variant == "mass":
        return "mass"
    th = float(variant)
    s = f"{th:.0e}"
    s = s.replace("+", "p").replace("-", "m")
    return s


def run_one(model_name, surf_name, problem, variant):
    """Run ONE isolated case. Invoked as a subprocess (see run()) so a
    crash/OOM on a large mechanism can't take the orchestrator down."""
    model_cls = getattr(models, model_name)
    surf_cls = getattr(surfaces, surf_name)
    if variant == "mass":
        cfg = dict(preconditioned=False, moles=False)
    else:
        cfg = dict(preconditioned=True, threshold=float(variant))
    m = model_cls(runtype="performance", endtime=ENDTIME, max_steps=MAX_STEPS,
                  log=True, out_dir=direc, **cfg)
    m.add_surface(surf_cls())
    getattr(m, problem)()
    print(f"DONE {model_name} {surf_name} {problem} {variant}")


def _scan_counts(datadir=direc):
    """Count completed repeats per (model, surfname, problem, variant) by
    reading the case keys ModelBase already wrote (single source of truth,
    same convention as performance.py's check_for_all_cases)."""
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
            model_name, surf_name, var_tok = parts[0], parts[1], parts[2]
            for problem, entry in probs.items():
                if "exception" in entry:
                    continue  # don't count failed runs toward nruns
                if not is_current_record(entry):
                    continue  # pre-fix record; must be re-run, not resumed
                key = (model_name, surf_name, problem, var_tok)
                counts[key] = counts.get(key, 0) + 1
    return counts


def status():
    counts = _scan_counts()
    total_cells = len(MODELS) * len(PROBLEMS) * len(VARIANTS)
    for model_name, surf_name in MODELS:
        for problem in PROBLEMS:
            done_cells = sum(
                1 for v in VARIANTS
                if counts.get((model_name, surf_name, problem, _token(v)), 0) > 0
            )
            print(f"{model_name:26} {problem:26} {done_cells}/{len(VARIANTS)} variants started")
    total_done = sum(counts.values())
    print(f"\ntotal case-problem-variant repeats recorded: {total_done} "
          f"(target {total_cells} cells x nruns)")


# Small representative cross-section for a quick scoping look before
# committing to the full campaign: spans small/mid/large size and hits all
# three chemistry families the mechanism_scaling study distinguished
# (aliphatic: IsoOctane/TwoMethylnonadecanePt, aromatic: Toluene, ester:
# MethylDeconateNHeptanePt), plus the two smallest/cheapest models (already
# mostly cached from the full-campaign start). Reduced 4-point threshold
# sweep instead of 20: mass baseline, exact (0), one mid, one tight.
SAMPLE_MODELS = [
    ("Hydrogen", "PlatinumSmall"),
    ("GRI", "PlatinumSmall"),
    ("IsoOctane", "PlatinumSmall"),
    ("Toluene", "PlatinumSmall"),
    ("MethylDeconateNHeptanePt", "PlatinumSmallLC"),
    ("TwoMethylnonadecanePt", "PlatinumSmallLC"),
]
SAMPLE_VARIANTS = ["mass", "0", "1e-06", "1e-12"]


def run(nruns=5, models=None, variants=None):
    models = models or MODELS
    variants = variants or VARIANTS
    counts = _scan_counts()
    total_cells = len(models) * len(PROBLEMS) * len(variants)
    cell_i = 0
    for model_name, surf_name in models:
        for variant in variants:
            tok = _token(variant)
            for problem in PROBLEMS:
                cell_i += 1
                key = (model_name, surf_name, problem, tok)
                have = counts.get(key, 0)
                need = nruns - have
                if need <= 0:
                    print(f"[{cell_i}/{total_cells}] {key}: cached ({have}/{nruns})")
                    continue
                print(f"[{cell_i}/{total_cells}] {key}: running {need} more "
                      f"(have {have}/{nruns})")
                for _ in range(need):
                    # NO timeout: large mechanisms are expected to legitimately
                    # take a while; a subprocess crash/OOM is the only thing
                    # that should stop a cell early (returncode != 0 below).
                    out = subprocess.run(
                        [sys.executable, __file__, "run_one",
                         model_name, surf_name, problem, variant],
                        capture_output=True, text=True)
                    if out.returncode != 0 or "DONE" not in out.stdout:
                        print(f"  FAILED (returncode={out.returncode}): "
                              f"{out.stderr[-500:]}")
                    else:
                        counts[key] = counts.get(key, 0) + 1
                        print(f"  ok ({counts[key]}/{nruns})")


def combine(datadir=direc, out_yml=yml):
    """Merge perf_ctdev_data/*.yaml -> perf_ctdev.yaml, averaging runtime
    across repeats (identical logic to performance.py's combine_surf_yamls,
    applied to this campaign's own output directory)."""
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
                    # Without this the mean silently mixes measurement regimes:
                    # a pre-fix "runtime" is setup-inclusive and was taken with
                    # an unpinned BLAS, so averaging it against a corrected one
                    # for the same cell produces a number belonging to neither.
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
    elif args[0] == "sample":
        run(nruns=1, models=SAMPLE_MODELS, variants=SAMPLE_VARIANTS)
    elif args[0] == "run_one":
        run_one(args[1], args[2], args[3], args[4])
    elif args[0] == "status":
        status()
    elif args[0] == "combine":
        combine()
    else:
        print(__doc__)
