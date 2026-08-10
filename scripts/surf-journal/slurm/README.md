# One-click reproduction of the surf-chem paper's results (SLURM)

Regenerates every campaign, dataset, and figure behind the paper
*"Extending generalized preconditioning to accelerate simulations of coupled
reactor and surface systems"* and zips them into a single archive.

## Quick start (three commands)

```bash
# 0. you need: this repository cloned, SLURM, conda (miniconda/miniforge), internet
#    (setup clones Cantera from GitHub), and ~50 GB of scratch space.

cd cantera-adaptive-testing/scripts/surf-journal/slurm

# 1. point config.sh at your cluster (partition/account/conda path) -- ~4 lines
$EDITOR config.sh

# 2. build the pinned environment + Cantera 4.0.0a2 from source (30-60 min, once)
bash setup_env.sh

# 3. submit everything
bash submit_all.sh
```

When the queue drains (typically 2–3 days wall time given ~30 free nodes;
roughly 1,100–1,500 core-hours total, of which the intentionally-unfinishable
dense light-off job books 144), the collect job leaves
**`scripts/surf-journal/paper_results_<date>.zip`** containing every campaign
aggregate (YAML), the network trajectories/logs, all figures as they appear in
the paper, the SLURM logs, and a MANIFEST recording versions and commits.

## What gets run

| Campaign (paper section) | Jobs | Longest job* |
|---|---|---|
| WSR performance, with surface (§4.3, §4.4) | 15 | ~23 h (largest model) |
| WSR performance, gas-only (§4.3) | 1 | ~10 h |
| Preconditioner approximations (§4.1) | 1 | ~2 h |
| Feed-forward connector chain (§4.2) | 1 | ~8 h |
| Recycle-network ablation, MD+nC7 N=1..9 (§4.2) | 18 | ~29 h (N=9 baselines) |
| Recycle ablation on butane / isooctane / decane (§4.2) | 8+8+8 | ~6 h |
| Butane φ/T thresholding contours (§4.4) | 90 | ~2 h |
| Network cost-per-step sweep N=1..10 (§4.3) | 1 | ~3 h |
| Ten-reactor light-off, preconditioned (§3, §4.3) | 2 | ~2 h |
| Ten-reactor light-off, dense direct solver (§4.3) | 1 | **36 h by design** |

*on the original workstation's cores; the walltimes in `submit_all.sh` carry
~2x headroom over these.

## Three things to know

1. **The dense light-off job is *supposed* to hit its walltime.** The paper's
   own result is that the direct solver cannot practically finish this problem
   (33 h reached 5 % of the simulated time); the job's 36 h limit is the
   experiment's budget, and its partial trajectory is the result. The collect
   job depends on `afterany`, so this timeout never blocks the archive.
2. **Absolute times will differ from the paper** (different hardware); the
   paper's claims are ratios, and the task partitioning keeps every ratio's
   numerator and denominator on the same node. If the cluster mixes node
   generations, set `SC_CONSTRAINT` in `config.sh` so all jobs use one type.
3. **Everything resumes.** If jobs die or the queue is purged, re-run
   `bash submit_all.sh`; each driver scans its own data directory and runs
   only what is missing (the light-off trajectories skip themselves once their
   output exists). Check the COMPLETENESS section of the archive's
   `MANIFEST.txt` before trusting the figures — a timed-out job leaves gaps
   there, and one resubmission fills them.
4. **The φ/T contour grid is a first execution, and its figures are
   deliberately not pixel-identical to the paper's old ones.** The paper's
   previous contour JPGs came from a retired development fork whose plotting
   script mirrored the threshold axis; this kit regenerates them on the
   released solver with the axis corrected (see the note in
   `param_ctdev.py:figures`). Directional conclusions, not pixel identity,
   are the comparison target there.

## Layout

- `config.sh` — cluster-specific knobs (the only file to edit)
- `setup_env.sh` — conda env + Cantera 4.0.0a2 source build at commit `9fade70c7`
- `submit_all.sh` — submits all campaigns + the collect job (the one click)
- `run_task.py` — maps array-task IDs onto the drivers' own resumable cells
- `collect.sh` — combines, regenerates figures, writes MANIFEST, zips
- `requirements-frozen.txt` — the exact package set of the original environment
