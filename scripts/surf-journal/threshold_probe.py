"""Does thresholding rescue the composition-enabled connector levels?

connector_egr ran every cell at threshold=0 (the harness default -- the
'-0ep00-' in its filenames is literally 0e+00), so the dense n_sp^2 connector
block from skip-connector-composition-dependence=False is never pruned. The
paper's thresholding section sweeps 1e-18..1e-1 and 0 and concludes thresholding
is not worthwhile in general; this asks whether it is decisive HERE, the way it
was for hydrogen (content.tex:610).

AdaptivePreconditioner::prunePreconditioner drops on ABSOLUTE magnitude and only
off-diagonal, so whether the block prunes depends on the size of the
dY_k/dn_j * mdot entries, not on their size relative to the diagonal.

One cell only: flow-comp, N=1, egr=0.2 -- the cheapest cell that carries a dense
block (265 s at threshold 0).
"""
import json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cantera_adaptive_testing.models as models
import cantera_adaptive_testing.surfaces as surfaces
from connector import SCENARIOS
import connector_egr as ce

OUT = "threshold_probe.json"
THRESHOLDS = [0.0, 1e-18, 1e-12, 1e-8, 1e-4, 1e-2, 1e-1]
LEVEL = "flow-comp"


def nnz(m):
    a = np.asarray(m.todense()) if hasattr(m, "todense") else np.asarray(m)
    return int(np.count_nonzero(a))


def one(threshold):
    cfg = dict(preconditioned=True, moles=True, threshold=threshold,
               **dict(SCENARIOS)[LEVEL])
    cm = models.MethylDeconateNHeptanePt(
        prefix="thprobe", T=ce.T_FRESH, phi=ce.PHI, runtype="performance",
        max_steps=ce.MAX_STEPS, log=False, out_dir="threshold_probe_data",
        endtime=ce.ENDTIME, **cfg)
    cm.add_surface(surfaces.PlatinumSmallLC())
    cm.egr_catalytic_chain(n_stages=1, egr_ratio=0.20,
                           wall_u=ce.WALL_U, wall_a=ce.WALL_A)
    # integration only; a timer around the call above would also charge this
    # run for phase and network construction, which is identical at every
    # threshold and would flatten the very curve this probe is measuring
    wall = cm.integration_time
    stats = dict(cm.net.solver_stats)
    rec = {"threshold": threshold, "wall": wall,
           "steps": int(stats["steps"]),
           "prec_evals": int(stats.get("prec_evals", -1)),
           "prec_solves": int(stats.get("prec_solves", -1)),
           "n_vars": cm.net.n_vars}
    try:
        rec["nnz_jacobian"] = nnz(cm.precon.jacobian)   # before pruning
        rec["nnz_matrix"] = nnz(cm.precon.matrix)       # after pruning
    except Exception as e:
        rec["nnz_error"] = str(e)
    return rec


if __name__ == "__main__":
    data = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for th in THRESHOLDS:
        key = f"{th:.0e}"
        if key in data:
            print(f"{key}: cached", flush=True)
            continue
        print(f"--- threshold {key} ---", flush=True)
        try:
            data[key] = one(th)
        except Exception as e:
            data[key] = {"threshold": th, "failed": repr(e)}
        json.dump(data, open(OUT, "w"), indent=2)
        r = data[key]
        if "failed" in r:
            print(f"{key}: FAILED {r['failed'][:200]}", flush=True)
        else:
            print(f"{key}: wall={r['wall']:.1f}s steps={r['steps']} "
                  f"nnz {r.get('nnz_jacobian','?')} -> {r.get('nnz_matrix','?')}",
                  flush=True)
