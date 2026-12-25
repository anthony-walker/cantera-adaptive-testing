"""Validate the fixed-step / fixed-dt design before committing the campaign to it.

Design under test (user's proposal): run every ablation level for exactly
RUNSTEPS steps with max_time_step pinned to ENDTIME/RUNSTEPS, so all levels do
identical work AND land on the same physical time. That removes the two
confounds in the current fixed-endtime design (levels reach t=1e-5 in different
step counts) and in biodiesel_egr's design (500 precon steps vs 100 dense steps,
landing at different times).

The thing to check is whether it is actually CHEAPER for the -ecd levels.
Cost there is ~ prec_evals x factorization, and prec_evals was 5 in all 17 runs
measured so far (both N, all 5 levels, all 7 thresholds) -- all at ~265-274
steps. If prec_evals stays 5 at 100 steps, this design saves nothing and the
-ecd levels remain ~250 s at N=1 / ~1900 s at N=2 / ~2 h at N=3.

Also reports t_end: if CVODES cannot hold max_time_step under error control,
the levels will NOT land on the same time and the design needs rethinking.
"""
import json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cantera_adaptive_testing.models as models
import cantera_adaptive_testing.surfaces as surfaces
from connector import SCENARIOS
import connector_egr as ce

OUT = "fixedstep_probe.json"
RUNSTEPS = 100
ENDTIME = ce.ENDTIME            # 1e-5, same as the campaign
DT = ENDTIME / RUNSTEPS         # 1e-7
LEVELS = ["mass"] + [l for l, _ in SCENARIOS]
STAGES = [int(x) for x in (sys.argv[1:] or ["1"])]


def one(level, n_stages):
    if level == "mass":
        cfg = dict(preconditioned=False, moles=False)
    else:
        cfg = dict(preconditioned=True, moles=True, **dict(SCENARIOS)[level])
    cm = models.MethylDeconateNHeptanePt(
        prefix="fsprobe", T=ce.T_FRESH, phi=ce.PHI, runtype="performance",
        runsteps=RUNSTEPS, max_time_step=DT, max_steps=ce.MAX_STEPS,
        log=False, out_dir="fixedstep_probe_data", **cfg)
    cm.add_surface(surfaces.PlatinumSmallLC())
    cm.egr_catalytic_chain(n_stages=n_stages, egr_ratio=0.20,
                           wall_u=ce.WALL_U, wall_a=ce.WALL_A)
    # integration only. This probe reports cost per integrator step as a ratio
    # between the direct and preconditioned solvers, and network construction
    # -- which grows with n_stages and is identical for both solvers -- would
    # otherwise be charged to both sides and pull the ratio toward one.
    wall = cm.integration_time
    s = dict(cm.net.solver_stats)
    return {"level": level, "n": n_stages, "wall": wall,
            "steps": int(s["steps"]), "t_end": cm.net.time,
            "t_target": ENDTIME,
            "prec_evals": int(s.get("prec_evals", -1)),
            "prec_solves": int(s.get("prec_solves", -1)),
            "err_test_fails": int(s.get("err_test_fails", -1)),
            "n_vars": cm.net.n_vars}


if __name__ == "__main__":
    data = json.load(open(OUT)) if os.path.exists(OUT) else {}
    print(f"runsteps={RUNSTEPS} max_time_step={DT:.1e} target t_end={ENDTIME:.1e}",
          flush=True)
    for n in STAGES:
        for lvl in LEVELS:
            key = f"{lvl}_n{n}"
            if key in data:
                print(f"{key}: cached", flush=True)
                continue
            try:
                data[key] = one(lvl, n)
            except Exception as e:
                data[key] = {"level": lvl, "n": n, "failed": repr(e)}
            json.dump(data, open(OUT, "w"), indent=2)
            r = data[key]
            if "failed" in r:
                print(f"{key}: FAILED {r['failed'][:160]}", flush=True)
            else:
                print(f"{key}: wall={r['wall']:.1f}s steps={r['steps']} "
                      f"t_end={r['t_end']:.3e} prec_evals={r['prec_evals']}",
                      flush=True)
