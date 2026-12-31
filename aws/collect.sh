#!/bin/bash
# Build tables and figures from whatever has finished, and zip them.
#   bash aws/collect.sh      -> results-surf.zip
set -uo pipefail     # no -e: one missing input must not block the rest
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
sc_activate
cd "$SC_ROOT"; mkdir -p logs
{ echo "commit: $(git rev-parse HEAD)"; python -c "import cantera as ct; print('cantera:', ct.__version__, ct.__git_commit__)"
  echo "--- local changes"; git status --short -uno; } > PROVENANCE.txt
git diff HEAD -- '*.py' '*.sh' > uncommitted.patch
PROBLEMS=0
step() { echo "--- $*"; "$@" || { echo "PROBLEM: $*"; PROBLEMS=$((PROBLEMS+1)); }; }
{
    echo "collected $(date -u '+%F %T') UTC"; cat PROVENANCE.txt
    echo "--- machine"; cat /sys/devices/virtual/dmi/id/product_name 2>/dev/null; lscpu 2>/dev/null
    echo "--- status"; python aws/run.py status
    echo "--- packages"; conda list
} > MANIFEST.txt 2>&1

cd "$SC_ROOT/scripts/surf-journal"; mkdir -p figures
for d in perf_ctdev perf_ctdev_nosurf approx_ctdev connector connector_egr param_ctdev surface_cost conditioning; do step python $d.py combine; done
for m in Butane IsoOctane Decane1468; do step env CONNECTOR_EGR_MODEL=$m:PlatinumSmall python connector_egr.py combine; done
for f in wsr_figures approx_figures connector_recycle_figures; do step python $f.py; done
step python param_ctdev.py figures
step python conditioning.py figures
for f in paper_figures physics_figures_n10 dense_vs_precon_n10; do step python biodiesel_egr.py $f; done
step python -c "import performance; performance.plot_box_threshold('perf_ctdev.yaml', 'plug_flow_reactor')"
step python -c "
import cantera_adaptive_testing.models as models, cantera_adaptive_testing.surfaces as surfaces
m = models.Hydrogen(runtype='plot', endtime=0.001, max_steps=100000, log=False, preconditioned=True, threshold=0.0)
m.add_surface(surfaces.PlatinumSmall()); m.plug_flow_reactor()"
# report only: repeats that disagree with their siblings are for a person to judge
python scrub_outlier_repeats.py > "$SC_ROOT/logs/outlier-repeats.txt" 2>&1
cd "$SC_ROOT"; rm -f results-surf.zip
P=scripts/surf-journal
zip -qr results-surf.zip MANIFEST.txt PROVENANCE.txt uncommitted.patch logs $P/figures $P/*_data $P/*ctdev*.yaml $P/connector*.yaml
echo "collect finished with $PROBLEMS problem(s): $(ls -lh results-surf.zip | awk '{print $5, $9}')"
exit $((PROBLEMS > 0))
