#!/bin/bash
# Combine every campaign, regenerate every paper figure, write a manifest, and
# zip the lot. Run by the collect job; safe to re-run by hand at any time.
set -uo pipefail   # no -e: a missing optional artifact should not kill the zip
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
# self-activate so this script also works when run by hand outside the env
if ! python -c "import cantera" 2>/dev/null; then
    set +u; source "$SC_CONDA_SH"; conda activate "$SC_ENV_NAME"; set -u
fi
export OMP_NUM_THREADS="${SC_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export VECLIB_MAXIMUM_THREADS="$OMP_NUM_THREADS"   # Apple Accelerate ignores OMP_NUM_THREADS
export BLIS_NUM_THREADS="$OMP_NUM_THREADS"
export NUMEXPR_NUM_THREADS="$OMP_NUM_THREADS"
cd "$SC_WORKDIR"
mkdir -p figures

echo "=== combines ==="
python perf_ctdev.py combine
python perf_ctdev_nosurf.py combine
python approx_ctdev.py combine
python connector.py combine
python connector_egr.py combine
CONNECTOR_EGR_MODEL="Butane:PlatinumSmall"     python connector_egr.py combine
CONNECTOR_EGR_MODEL="IsoOctane:PlatinumSmall"  python connector_egr.py combine
CONNECTOR_EGR_MODEL="Decane1468:PlatinumSmall" python connector_egr.py combine
python param_ctdev.py combine

echo "=== figures ==="
python wsr_figures.py
python approx_figures.py
python connector_recycle_figures.py
python param_ctdev.py figures
python biodiesel_egr.py paper_figures
python biodiesel_egr.py physics_figures_n10
python biodiesel_egr.py dense_vs_precon_n10   # prints the paper's 33 h dense-vs-precon comparison
python -c "import performance; performance.plot_box_threshold('perf_ctdev.yaml', 'plug_flow_reactor')"
# the paper's example-trajectory figure (fig:wsr) is a plot-mode run, not a campaign
python - <<'EOF'
import cantera_adaptive_testing.models as models
import cantera_adaptive_testing.surfaces as surfaces
m = models.Hydrogen(runtype='plot', endtime=0.001, max_steps=100000, log=False,
                    preconditioned=True, threshold=0.0)
m.add_surface(surfaces.PlatinumSmall())
m.plug_flow_reactor()
print('fig:wsr trajectory regenerated')
EOF

echo "=== manifest ==="
STAMP=$(date +%Y%m%d)
{
  echo "Paper results reproduction -- generated $(date) on $(hostname)"
  echo
  python -c "import cantera; print('cantera', cantera.__version__, 'commit', getattr(cantera,'__git_commit__','?'))"
  echo "harness commit: $(git -C "$SC_REPO_ROOT" rev-parse HEAD 2>/dev/null || echo unknown)"
  echo
  echo "--- campaign aggregates ---"
  ls -la perf_ctdev.yaml perf_ctdev_nosurf.yaml approx_ctdev.yaml connector.yaml \
        connector_egr.yaml connector_egr_butane.yaml connector_egr_isooctane.yaml \
        connector_egr_decane1468.yaml param_ctdev.yaml 2>&1
  echo
  echo "--- COMPLETENESS (each driver's own status; shortfalls here mean a job"
  echo "--- timed out or failed: re-run 'bash submit_all.sh' to fill the gaps) ---"
  for d in perf_ctdev perf_ctdev_nosurf approx_ctdev connector param_ctdev; do
      echo "[$d]"; python "$d.py" status 2>&1
  done
  echo "[connector_egr default]"; python connector_egr.py status 2>&1
  echo "--- FAILED lines in job logs (empty is good) ---"
  grep -l "FAILED" slurm_logs/*.out 2>/dev/null || echo "none"
  echo
  echo "--- pip freeze ---"
  pip freeze
} > MANIFEST.txt
if grep -q "FAILED" slurm_logs/*.out 2>/dev/null; then
    echo "WARNING: some cells FAILED -- see MANIFEST.txt completeness section" | tee -a MANIFEST.txt
fi

echo "=== zip ==="
ZIP="paper_results_${STAMP}.zip"
rm -f "$ZIP"
zip -r "$ZIP" MANIFEST.txt figures \
    perf_ctdev.yaml perf_ctdev_nosurf.yaml approx_ctdev.yaml connector.yaml \
    connector_egr.yaml connector_egr_butane.yaml connector_egr_isooctane.yaml \
    connector_egr_decane1468.yaml param_ctdev.yaml \
    biodiesel_egr_data/sweep_results.json \
    biodiesel_egr_data/N10_*_final.json biodiesel_egr_data/N10_*_partial.json \
    biodiesel_egr_data/N10_*.log slurm_logs \
    -x "slurm_logs/*.core" 2>&1 | tail -3
echo "DONE: $SC_WORKDIR/$ZIP"
