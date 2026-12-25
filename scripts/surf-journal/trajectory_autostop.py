import os, time, sys, json
from cantera_adaptive_testing.models import MethylDeconateNHeptanePt
from cantera_adaptive_testing.surfaces import PlatinumSmallLC

# usage: trajectory_autostop.py N max_steps sample_every wall_u mdot_fresh v_stage a_cat egr_ratio out_prefix ignite_T post_ignite_margin_s [precon]
# precon: "precon" (default) or "mass" -- selects preconditioned mole-based vs dense mass-fraction solve
N = int(sys.argv[1]) if len(sys.argv) > 1 else 6
MAX_STEPS = int(sys.argv[2]) if len(sys.argv) > 2 else 100000
SAMPLE_EVERY = int(sys.argv[3]) if len(sys.argv) > 3 else 100
WALL_U = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
MDOT = float(sys.argv[5]) if len(sys.argv) > 5 else 4.0
VSTAGE = float(sys.argv[6]) if len(sys.argv) > 6 else 0.1
ACAT = float(sys.argv[7]) if len(sys.argv) > 7 else 0.2
EGR = float(sys.argv[8]) if len(sys.argv) > 8 else 0.20
OUT_PREFIX = sys.argv[9] if len(sys.argv) > 9 else 'biodiesel_egr_data/traj_auto'
IGNITE_T = float(sys.argv[10]) if len(sys.argv) > 10 else 1500.0
POST_IGNITE_MARGIN_S = float(sys.argv[11]) if len(sys.argv) > 11 else 0.003  # keep sampling this much longer after last-stage ignition
MODE = sys.argv[12] if len(sys.argv) > 12 else 'precon'
PRECON = (MODE == 'precon')
# Optional wall-clock budget in hours. The dense N=10 run has no practical end,
# so its budget IS the experiment: when set, the run stops cleanly at the budget
# and still writes its final record. 0 (the default) means no budget.
WALL_BUDGET_S = 3600.0 * float(os.environ.get('SC_LIGHTOFF_WALL_H', '0'))
# also checkpoint on elapsed time, since one dense step can take minutes
PARTIAL_EVERY_S = 600.0

SPECIES = ['o2', 'md', 'nc7h16', 'co2', 'h2o']
# CVODES counters are cheap (no matrix ops) -- record every checkpoint for
# free numerics-over-time data alongside the physics trajectory.
STATS_FIELDS = ['steps', 'step_solve_fails', 'rhs_evals', 'nonlinear_iters',
                 'nonlinear_conv_fails', 'err_test_fails', 'jac_evals',
                 'lin_solve_setups', 'lin_rhs_evals', 'lin_iters',
                 'lin_conv_fails', 'prec_evals', 'prec_solves']

m = MethylDeconateNHeptanePt(T=1350, phi=1.0, runtype='performance', runsteps=1,
                              max_steps=2000000, log=False,
                              out_dir=OUT_PREFIX + '_workdir',
                              preconditioned=PRECON, moles=PRECON)
m.add_surface(PlatinumSmallLC())
m.egr_catalytic_chain(n_stages=N, egr_ratio=EGR, wall_u=WALL_U, wall_a=10.0,
                       t_ambient=500.0, mdot_fresh=MDOT, v_stage=VSTAGE, a_cat=ACAT,
                       cold_downstream=True)

net = m.net
print(f"MODE={MODE} n_stages={N} max_steps={MAX_STEPS} sample_every={SAMPLE_EVERY} wall_u={WALL_U} "
      f"mdot_fresh={MDOT} v_stage={VSTAGE} a_cat={ACAT} egr_ratio={EGR} ignite_T={IGNITE_T} "
      f"post_ignite_margin_s={POST_IGNITE_MARGIN_S}", flush=True)

header = ["step", "time_s", "wall_s"] + [f"T{i}" for i in range(N)] + STATS_FIELDS
for sp in SPECIES:
    header += [f"{sp}_{i}" for i in range(N)]
print(", ".join(header), flush=True)

records = []
t0 = time.time()
last_stage_ignite_time = None
step = 0
last_partial = t0
for step in range(MAX_STEPS):
    net.step()
    over_budget = WALL_BUDGET_S > 0 and time.time() - t0 >= WALL_BUDGET_S
    due = time.time() - last_partial >= PARTIAL_EVERY_S
    if step % SAMPLE_EVERY == 0 or step == MAX_STEPS - 1 or over_budget or due:
        Ts = [net.reactors[i].T for i in range(N)]
        specvals = {}
        for sp in SPECIES:
            vals = []
            for i in range(N):
                try:
                    vals.append(float(net.reactors[i].phase[sp].X[0]))
                except Exception:
                    vals.append(float('nan'))
            specvals[sp] = vals
        stats = {k: net.solver_stats.get(k) for k in STATS_FIELDS}
        wall_now = time.time() - t0
        records.append({"step": step, "time_s": net.time, "wall_s": wall_now,
                         "T": Ts, "species": specvals, "solver_stats": stats})
        line = [str(step), f"{net.time:.6e}", f"{wall_now:.2f}"] + [f"{T:.3f}" for T in Ts]
        line += [str(stats[k]) for k in STATS_FIELDS]
        for sp in SPECIES:
            line += [f"{v:.4e}" for v in specvals[sp]]
        print(", ".join(line), flush=True)
        if step % (SAMPLE_EVERY * 20) == 0 or over_budget or due:
            last_partial = time.time()
            with open(OUT_PREFIX + '_partial.json', 'w') as f:
                json.dump({"N": N, "egr_ratio": EGR, "wall_u": WALL_U, "mode": MODE, "records": records}, f)
        if last_stage_ignite_time is None and Ts[-1] >= IGNITE_T:
            last_stage_ignite_time = net.time
            print(f"LAST_STAGE_IGNITED at step={step} time_s={net.time:.6e}", flush=True)
        if last_stage_ignite_time is not None and net.time >= last_stage_ignite_time + POST_IGNITE_MARGIN_S:
            print(f"AUTOSTOP: last stage ignited at t={last_stage_ignite_time:.6e}, "
                  f"stopping at t={net.time:.6e} (margin={POST_IGNITE_MARGIN_S})", flush=True)
            break
    if over_budget:
        print(f"WALL_BUDGET reached at step={step} time_s={net.time:.6e}", flush=True)
        break

wall = time.time() - t0
with open(OUT_PREFIX + '_final.json', 'w') as f:
    json.dump({"N": N, "egr_ratio": EGR, "wall_u": WALL_U, "mode": MODE, "records": records,
                "wall_clock_s": wall, "final_time_s": net.time,
                "solver_steps": net.solver_stats.get('steps'),
                "last_stage_ignite_time_s": last_stage_ignite_time}, f)
print(f"DONE steps={step} final_time={net.time:.6e} wall_clock_s={wall:.1f} "
      f"solver_steps={net.solver_stats.get('steps')} last_stage_ignite_time_s={last_stage_ignite_time}", flush=True)
