"""Cross-reactor Jacobian ablation on the CYCLIC (recycle) network topology.

connector.py answered this question on `n_reactors`, a feed-forward chain:
reservoir -> r0 -> r1 -> ... -> reservoir. There, the block Jacobian is
essentially block-triangular, so dropping the off-diagonal coupling blocks
barely perturbs its spectrum and the null result ("neglecting connector terms
costs no convergence penalty") is close to structurally guaranteed.

The paper's actual network result uses `egr_catalytic_chain`, which adds
    ct.MassFlowController(stages[-1], stages[0], mdot=mdot_recycle)
closing a recycle loop. That makes the block matrix non-triangular, and the
neglected term is precisely the block that closes the cycle, carrying the last
stage's temperature and composition back into the first. Whether the
feed-forward conclusion survives that has never been tested -- and the NH3
cracker network (cracker.py) is a standing counterexample where the
paper-default skip-all settings diverge outright.

The question here is the same one connector.py asks -- what does neglecting
each cross-reactor term cost? -- asked on the network configuration the paper's
own results use, rather than on a feed-forward chain that appears nowhere else
in the paper. The four ablation levels are unchanged from connector.py so the
two studies are directly comparable.

The mechanism is fixed to the paper's own network pairing so that N and the
ablation level are the only variables, and so the result attaches to the
problem sec:perf already reports rather than to a separate proxy.

Two phases, because the composition-enabled levels are expensive enough on 3787
species that sweeping all four to N=9 is not affordable (>45x the neglect case
already at N=2, against a 26 GB machine ceiling that produced a 25.7 GB OOM at
N=10):

  Phase 1 -- full four-level ablation at N=1..4, both flow configurations.
             This is what identifies the best configuration.
  Phase 2 -- one skip setting, the best-converging one from phase 1, carried
             out to N=9 in both flow configurations. A single setting applied
             to both is the point: it keeps the preconditioner configuration
             fixed so that N and the flow configuration are the only things
             varying across the scaling curve.

Convergence is the figure of merit throughout: every cell runs to a fixed end
time with the step count left free, so "better" means reaching the same
physical time in fewer integrator steps. Runtime is recorded alongside and
reported, since a level that converges best while costing far more per step is
a real trade-off and not a win to be hidden.

    python connector_egr.py run [nruns]        # both phases; nruns=5 matches the paper
    python connector_egr.py run1 [nruns]       # phase 1 only -- the proxy-pilot mode
    python connector_egr.py run_level L [nruns]  # MASS + level L, full N=1..9, no
                                                  # phase 1 / select_optimal -- for when
                                                  # the level is already chosen elsewhere
    python connector_egr.py select        # report phase-1 ranking, no runs
    python connector_egr.py status
    python connector_egr.py combine

Set CONNECTOR_EGR_MODEL="Model:Surface" to run the ablation on a cheaper
mechanism as a pilot; its data lands in its own directory and is never pooled
with the default pairing's. See the comment on DEFAULT_PAIRING for why the
composition-enabled levels make that necessary.
"""
import os
import sys
import subprocess
import time
import ruamel.yaml
import cantera_adaptive_testing.models as models
import cantera_adaptive_testing.surfaces as surfaces
from cantera_adaptive_testing.provenance import is_current_record
from cantera_adaptive_testing.provenance import AVERAGED_FIELDS as _AVERAGED

from connector import SCENARIOS

# The paper's own network pairing is the default. Holding chemistry constant
# isolates the connector terms: N and the ablation level are then the only
# variables, and the study sits directly on the problem sec:perf already reports.
#
# CONNECTOR_EGR_MODEL="Model:Surface" swaps in a cheaper mechanism as a pilot and
# moves its data to its own directory, so proxy results can never be averaged in
# with the paper's own. The composition term is a dense n_sp^2 block per
# connector, so its cost scales with the square of the gas mechanism: Butane's
# 230 species give a 52,900-entry block against MethylDecanoate's 14,341,369 --
# 271x smaller -- which is what makes a full four-level sweep affordable when the
# 3787-species version costs days per cell at N=3..4. The surface is unchanged
# (PlatinumSmall/PlatinumSmallLC are the same 11 sp / 24 rxn mechanism, 15
# gas-touching reactions either way), so only the gas chemistry differs.
#
# Read from the environment rather than taken as a flag because _run_cells
# re-invokes this file as a `run_one` subprocess, which inherits the environment
# automatically; a flag would have to be threaded through that boundary by hand.
DEFAULT_PAIRING = "MethylDeconateNHeptanePt:PlatinumSmallLC"
_pairing = os.environ.get("CONNECTOR_EGR_MODEL", DEFAULT_PAIRING).strip()
if _pairing.count(":") != 1 or not all(p.strip() for p in _pairing.split(":")):
    raise SystemExit(f"CONNECTOR_EGR_MODEL must be 'Model:Surface', got {_pairing!r}")
MODELS = [tuple(p.strip() for p in _pairing.split(":"))]

# The default pairing keeps the original paths so existing data stays addressable.
name = ("connector_egr" if _pairing == DEFAULT_PAIRING
        else f"connector_egr_{MODELS[0][0].lower()}")
direc = f"{name}_data"
yml = f"{name}.yaml"
os.makedirs(direc, exist_ok=True)
# Phase 1 sweeps every level; phase 2 extends only the winner. The 25.7 GB OOM
# recorded at N=10 was the machine ceiling (26 GB), not a property of the
# method, so phase 2 is expected to reach 9 -- and if the winning level is a
# composition-enabled one, it may still hit a memory wall partway. That wall is
# a reportable result: each cell is an isolated subprocess, so a level that dies
# at some N is logged and the sweep continues.
STAGES_ABLATION = [1, 2, 3, 4]
STAGES_SCALING = [5, 6, 7, 8, 9]
# Both flow configurations, so the cost of neglecting each term is measured
# under each. 0.20 is the paper's own operating condition and builds the
# recycle MassFlowController; 0.0 leaves mdot_recycle at zero so the controller
# is never created and the same code path runs feed-forward. Everything else --
# chemistry, surface, stage count, end time -- is held fixed between them, which
# connector.py's n_reactors data cannot offer, being a different problem with
# no surface attached.
EGR_RATIOS = [0.20, 0.0]

T_FRESH = 1000.0
PHI = 1.0
WALL_U = 0.0          # adiabatic: isolates flow-device coupling from wall coupling
WALL_A = 10.0
MAX_STEPS = 200000
# Hard memory ceiling per cell, enforced by the orchestrator. RLIMIT_AS is not
# an option here: macOS rejects lowering it and does not enforce it anyway
# (verified). With 26 GB of RAM and a 25.7 GB OOM already on record at N=10, an
# over-budget cell would otherwise thrash for hours and make the machine
# unusable.
# Observed peak across every connector_egr run on record is 12.5 GB and the cap
# has never fired, so 22 GB was far looser than the work needs while sitting
# only 4 GB below the machine ceiling -- close enough that a single large dense
# allocation could cross it between two 2 s polls and take the box down rather
# than the run. 16 GB clears the observed peak with room to spare and leaves
# 10 GB for everything else. Override with SC_RSS_LIMIT_GB if a genuinely
# larger cell needs it.
RSS_LIMIT_GB = float(os.environ.get("SC_RSS_LIMIT_GB", "16.0"))
# Fixed end time, not fixed steps: the question is whether neglecting connector
# terms costs CONVERGENCE, so step count must stay the free variable. Matches
# connector.py's own endtime so the two studies are comparable.
ENDTIME = 1e-5   # pre-ignition: exercises the coupling without paying for full light-off


# The direct/dense solver baseline every other campaign in this project
# carries, so these results can be stated as speed-up on the same footing as
# the rest of the paper. It is one run per (N, flow config), NOT one per skip
# level: with preconditioned=False there is no preconditioner Jacobian and the
# connector skip settings have nothing to act on.
MASS = "mass"


def _tag(egr):
    return "egr20" if egr > 0 else "egr00"


def run_one(model_name, surf_name, n_stages, egr_ratio, scenario_label):
    if scenario_label == MASS:
        cfg = dict(preconditioned=False, moles=False)
    else:
        cfg = dict(preconditioned=True, moles=True, **dict(SCENARIOS)[scenario_label])
    m_cls = getattr(models, model_name)
    s_cls = getattr(surfaces, surf_name)
    egr = float(egr_ratio)
    cm = m_cls(prefix=f"{_tag(egr)}n{n_stages}", T=T_FRESH, phi=PHI,
               runtype="performance", max_steps=MAX_STEPS, log=True,
               out_dir=direc, endtime=ENDTIME, **cfg)
    cm.add_surface(s_cls())
    cm.egr_catalytic_chain(n_stages=int(n_stages), egr_ratio=egr,
                           wall_u=WALL_U, wall_a=WALL_A)
    print(f"DONE {model_name} {n_stages} {egr_ratio} {scenario_label}")


def _cells(stages=None, labels=None):
    """N outermost so the sweep deepens rather than widens: stopping at any
    point leaves every ablation level and both flow configurations complete for
    every N reached, instead of one configuration complete to N=9 and the other
    untouched."""
    stages = STAGES_ABLATION if stages is None else stages
    # Baseline first at each N so a speed-up denominator exists even if the
    # sweep is stopped partway through that N.
    labels = [MASS] + [l for l, _ in SCENARIOS] if labels is None else labels
    for n in stages:
        for model_name, surf_name in MODELS:
            for egr in EGR_RATIOS:
                for label in labels:
                    yield model_name, surf_name, n, egr, label


def _scenario_of(case_key):
    """Map a case key back to its ablation level. Longest token match first --
    '-efd-ecd' is a prefix of '-efd-ecd-epd'."""
    if case_key.endswith("-" + MASS):
        return MASS
    for label, toks in (("flow-comp-pcomp", "-efd-ecd-epd"),
                        ("flow-comp", "-efd-ecd"),
                        ("flow", "-efd"),
                        ("exclude", "")):
        if toks and case_key.endswith(toks):
            return label
    return "exclude"


def _phase1_stats(datadir=direc):
    """Mean steps and runtime per ablation level over the phase-1 cells,
    keyed (label, egr). Steps is the selection criterion; runtime rides along
    so the trade-off stays visible."""
    yaml = ruamel.yaml.YAML()
    acc = {}
    if not os.path.isdir(datadir):
        return acc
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
            for _problem, entry in probs.items():
                if "exception" in entry:
                    continue
                th = entry.get("thermo", {})
                n = th.get("n_stages")
                if n not in STAGES_ABLATION:
                    continue
                egr = 0.20 if (th.get("egr_ratio") or 0) > 0 else 0.0
                k = (_scenario_of(case_key), egr)
                a = acc.setdefault(k, {"steps": [], "runtime": []})
                a["steps"].append(int(entry["numerical"]["steps"]))
                a["runtime"].append(float(entry["runtime"]))
    return acc


def select_optimal(verbose=True):
    """Rank ablation levels by convergence -- mean integrator steps to the same
    fixed end time, pooled over N and both flow configurations. Returns the
    winning label, or None if phase 1 has not produced usable data.

    mass is the baseline, not a candidate: it is excluded from the ranking and
    reported separately as the speed-up denominator."""
    acc = _phase1_stats()
    if not acc:
        if verbose:
            print("no phase-1 data yet")
        return None
    pooled, mass = {}, {"steps": [], "runtime": []}
    for (label, _egr), v in acc.items():
        tgt = mass if label == MASS else pooled.setdefault(
            label, {"steps": [], "runtime": []})
        tgt["steps"] += v["steps"]
        tgt["runtime"] += v["runtime"]
    if not pooled:
        if verbose:
            print("only baseline data so far; no skip settings measured yet")
        return None
    def _mean(v, f):
        return sum(v[f]) / len(v[f])
    if verbose:
        mrt = _mean(mass, "runtime") if mass["runtime"] else None
        print(f"{'level':22} {'mean steps':>11} {'mean runtime':>13} "
              f"{'speed-up':>9} {'cells':>6}")
        if mrt is not None:
            print(f"{MASS + ' (baseline)':22} {_mean(mass, 'steps'):11.0f} "
                  f"{mrt:12.2f}s {'--':>9} {len(mass['steps']):6}")
        for label, v in sorted(pooled.items(), key=lambda kv: _mean(kv[1], "steps")):
            su = f"{mrt / _mean(v, 'runtime'):8.2f}x" if mrt else "n/a"
            print(f"{label:22} {_mean(v, 'steps'):11.0f} "
                  f"{_mean(v, 'runtime'):12.2f}s {su:>9} {len(v['steps']):6}")
        # Per-configuration breakdown, reported for information only. A single
        # skip setting is carried into phase 2 by design and applied to both
        # flow configurations, so a disagreement here does not change what
        # phase 2 runs -- but it is worth seeing rather than averaging away.
        for egr in EGR_RATIOS:
            sub = {l: v for (l, e), v in acc.items() if e == egr and l != MASS}
            if not sub:
                continue
            ranked = sorted(sub.items(), key=lambda kv: _mean(kv[1], "steps"))
            print(f"  egr={egr}: " + ", ".join(
                f"{l} {_mean(v, 'steps'):.0f}" for l, v in ranked))
        winners = set()
        for egr in EGR_RATIOS:
            sub = {l: v for (l, e), v in acc.items() if e == egr and l != MASS}
            if sub:
                winners.add(min(sub.items(), key=lambda kv: _mean(kv[1], "steps"))[0])
        if len(winners) > 1:
            print(f"  NOTE: flow configurations rank levels differently "
                  f"({', '.join(sorted(winners))}). Phase 2 still carries the single "
                  f"pooled winner into both configurations, by design.")
    best = min(pooled.items(), key=lambda kv: _mean(kv[1], "steps"))[0]
    if verbose:
        print(f"\nbest convergence (pooled): {best}")
    return best


def _scan_counts(datadir=direc):
    """Count completed repeats per case key, which already encodes model,
    egr/n_stages prefix, surface, and connector tokens."""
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
            for problem, entry in probs.items():
                if "exception" in entry:
                    continue
                if not is_current_record(entry):
                    continue  # pre-fix record; must be re-run, not resumed
                counts[case_key] = counts.get(case_key, 0) + 1
    return counts


def _key(model_name, surf_name, n, egr, label):
    """Reproduce the case key ModelBase writes. The prefix lands between the
    model and surface names, e.g. Hydrogen-egr20n3-PlatinumSmall-0ep00-efd-ecd,
    and is already unique per cell."""
    if label == MASS:
        return f"{model_name}-{_tag(egr)}n{n}-{surf_name}-{MASS}"
    toks = {"exclude": "", "flow": "-efd", "flow-comp": "-efd-ecd",
            "flow-comp-pcomp": "-efd-ecd-epd"}[label]
    return f"{model_name}-{_tag(egr)}n{n}-{surf_name}-0ep00{toks}"


def curve(label=None):
    """Print the winning level's convergence curve over the full N=1..9 range.

    Phase 2 deliberately runs only N=5..9: the same level's N=1..4 cells were
    already measured in phase 1 under identical settings, so they are reused
    here rather than re-run. This function is where the two halves are stitched
    together, and it is the check that they actually join up."""
    label = label or select_optimal(verbose=False)
    if label is None:
        print("no data yet")
        return
    yaml = ruamel.yaml.YAML()
    series = {}
    for fn in os.listdir(direc):
        if not fn.endswith(".yaml"):
            continue
        try:
            with open(os.path.join(direc, fn)) as f:
                data = yaml.load(f)
        except Exception:
            continue
        if not data:
            continue
        for case_key, probs in data.items():
            if _scenario_of(case_key) != label:
                continue
            for _p, entry in probs.items():
                if "exception" in entry:
                    continue
                th = entry.get("thermo", {})
                n = th.get("n_stages")
                egr = 0.20 if (th.get("egr_ratio") or 0) > 0 else 0.0
                d = series.setdefault((egr, n), {"steps": [], "rt": []})
                d["steps"].append(int(entry["numerical"]["steps"]))
                d["rt"].append(float(entry["runtime"]))
    print(f"convergence curve for '{label}' (phase 1 supplies N<=4, phase 2 N>=5)")
    print(f"{'egr':>5} {'N':>3} {'phase':>6} {'mean steps':>11} {'mean runtime':>13} {'n':>3}")
    for (egr, n) in sorted(series, key=lambda k: (k[0], k[1] or 0)):
        d = series[(egr, n)]
        ph = "P1" if n in STAGES_ABLATION else "P2"
        print(f"{egr:>5} {n:>3} {ph:>6} {sum(d['steps'])/len(d['steps']):11.0f} "
              f"{sum(d['rt'])/len(d['rt']):12.2f}s {len(d['steps']):3}")
    missing = [(e, n) for e in EGR_RATIOS
               for n in STAGES_ABLATION + STAGES_SCALING if (e, n) not in series]
    if missing:
        print(f"gaps (not yet run): {missing}")


def status():
    counts = _scan_counts()
    p1 = list(_cells(STAGES_ABLATION))
    d1 = sum(1 for m, s, n, e, l in p1 if counts.get(_key(m, s, n, e, l), 0) > 0)
    print(f"phase 1: {d1}/{len(p1)} cells started")
    best = select_optimal(verbose=False)
    if best:
        p2 = list(_cells(STAGES_SCALING, [MASS, best]))
        d2 = sum(1 for m, s, n, e, l in p2 if counts.get(_key(m, s, n, e, l), 0) > 0)
        print(f"phase 2 ('{best}'): {d2}/{len(p2)} cells started")
    print(f"{sum(counts.values())} total repeats recorded")


def _run_capped(cmd, poll=2.0):
    """Run cmd, polling its resident set size and killing it if it exceeds
    RSS_LIMIT_GB. Returns (returncode, stdout, stderr, killed, peak_gb).
    No time limit -- slow but progressing runs are allowed to finish, per this
    project's standing rule; only memory is bounded."""
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            text=True)
    peak = 0.0
    killed = False
    while proc.poll() is None:
        try:
            rss_kb = subprocess.run(["ps", "-o", "rss=", "-p", str(proc.pid)],
                                    capture_output=True, text=True).stdout.strip()
            if rss_kb:
                peak = max(peak, int(rss_kb) / 1024**2)
        except (ValueError, OSError):
            pass
        if peak > RSS_LIMIT_GB:
            proc.kill()
            killed = True
            break
        time.sleep(poll)
    out, err = proc.communicate()
    return proc.returncode, out, err, killed, peak


def _run_cells(cells, nruns, counts, phase):
    for i, (model_name, surf_name, n, egr, label) in enumerate(cells, 1):
        key = _key(model_name, surf_name, n, egr, label)
        have = counts.get(key, 0)
        need = nruns - have
        if need <= 0:
            print(f"[{phase} {i}/{len(cells)}] {key}: cached ({have}/{nruns})", flush=True)
            continue
        print(f"[{phase} {i}/{len(cells)}] N={n} egr={egr} {label}: "
              f"running {need} (have {have}/{nruns})", flush=True)
        for _ in range(need):
            rc, out, err, killed, peak = _run_capped(
                [sys.executable, __file__, "run_one", model_name, surf_name,
                 str(n), str(egr), label])
            if killed:
                print(f"  MEMORY-CAPPED at {peak:.1f} GB -- skipping remaining "
                      f"repeats of this cell", flush=True)
                break
            if rc != 0 or "DONE" not in out:
                print(f"  FAILED (rc={rc}, peak {peak:.1f} GB): {err[-400:]}", flush=True)
            else:
                counts[key] = counts.get(key, 0) + 1
                print(f"  ok ({counts[key]}/{nruns}, peak {peak:.1f} GB)", flush=True)


def run(nruns=5, phase2=True):
    """Phase 1: full ablation at N=1..4. Then pick the best-converging level
    and carry only that one out to N=9, in both flow configurations.

    phase2=False stops after the ablation. That is the right mode for a proxy
    mechanism, whose job is to identify the level -- extending a proxy to N=9
    would measure the proxy's own scaling, which is not the question."""
    counts = _scan_counts()
    print(f"=== phase 1: four-level ablation, N={STAGES_ABLATION} ===", flush=True)
    _run_cells(list(_cells(STAGES_ABLATION)), nruns, counts, "P1")

    if not phase2:
        print("\n=== phase 1 complete; phase 2 skipped by request ===", flush=True)
        select_optimal()
        return

    best = select_optimal()
    if best is None:
        print("phase 1 produced no usable data; skipping phase 2", flush=True)
        return
    print(f"\n=== phase 2: '{best}' plus {MASS} baseline, N={STAGES_SCALING}, "
          f"both flow configurations ===", flush=True)
    counts = _scan_counts()
    _run_cells(list(_cells(STAGES_SCALING, [MASS, best])), nruns, counts, "P2")


FULL_STAGES = STAGES_ABLATION + STAGES_SCALING  # 1..9, the paper's full N range


def run_level(level, nruns=5, stages=None):
    """MASS + one externally-chosen skip level across the full N range,
    bypassing phase 1's four-level sweep and select_optimal() entirely.

    For use once the level choice is already justified some other way -- e.g.
    a cheaper proxy mechanism's own N=1..4 ablation -- so the composition
    levels are never paid for on this model beyond whatever phase-1 data
    already exists for them. Existing repeats, however they were produced,
    are reused via the normal _scan_counts() cache; only the missing (N,
    label) cells actually run."""
    stages = FULL_STAGES if stages is None else stages
    counts = _scan_counts()
    print(f"=== {level} + {MASS}, N={stages} ===", flush=True)
    _run_cells(list(_cells(stages, [MASS, level])), nruns, counts, "RL")


def combine(datadir=direc, out_yml=yml):
    """Merge per-run yamls, averaging runtime across repeats."""
    yaml = ruamel.yaml.YAML()
    cases = {}
    for fn in sorted(os.listdir(datadir)):
        if not fn.endswith(".yaml"):
            continue
        with open(os.path.join(datadir, fn)) as f:
            data = yaml.load(f)
        if not data:
            continue
        for case_key, probs in data.items():
            tagged = case_key
            for problem, entry in probs.items():
                if "exception" in entry:
                    continue
                # see perf_ctdev.combine: a pre-fix runtime is setup-inclusive
                # and unpinned, so averaging it with a corrected one produces a
                # number belonging to neither regime
                if not is_current_record(entry):
                    continue
                slot = cases.setdefault(tagged, {})
                if problem not in slot:
                    slot[problem] = entry
                else:
                    for field in _AVERAGED:
                        if field in entry:
                            slot[problem][field] += entry[field]
                    slot[problem]["nruns"] = slot[problem].get("nruns", 1) + 1
    for c in cases:
        for p in cases[c]:
            for field in _AVERAGED:
                if field in cases[c][p]:
                    cases[c][p][field] /= cases[c][p].get("nruns", 1)
    with open(out_yml, "w") as f:
        yaml.dump(cases, f)
    print(f"combined {out_yml}: {len(cases)} cases")


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args or args[0] == "run":
        run(int(args[1]) if len(args) > 1 else 5)
    elif args[0] == "run1":
        run(int(args[1]) if len(args) > 1 else 5, phase2=False)
    elif args[0] == "run_level":
        run_level(args[1], int(args[2]) if len(args) > 2 else 5)
    elif args[0] == "run_one":
        run_one(args[1], args[2], args[3], args[4], args[5])
    elif args[0] == "curve":
        curve()
    elif args[0] == "select":
        select_optimal()
    elif args[0] == "status":
        status()
    elif args[0] == "combine":
        combine()
    else:
        print(__doc__)
