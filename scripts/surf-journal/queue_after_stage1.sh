#!/bin/bash
# Reordered work queue (2026-08-10, author's direction: Decane1468 goes LAST).
# Supersedes connector_egr_chain.sh's stage 2 and param_after_chain.sh.
# Order: [stage 1 = connector_egr run_level, already running detached]
#   -> stage-1 combine
#   -> param_ctdev Butane phi/T contour campaign (repeat-verified) + figures
#   -> Decane1468 proxy grid (connector_egr run1) + combine, queued last.
# Budget once stage 1 ends: ~11-18 h (param) + ~9 h (Decane ladder estimate).
source ~/miniforge/etc/profile.d/conda.sh
conda activate ct-dev
cd /Users/anthony-walker/nrg-cantera-project/cantera-adaptive-testing/scripts/surf-journal

echo "=== [$(date)] queue armed; waiting for connector_egr stage 1 (run_level) to finish ==="
quiet=0
while [ $quiet -lt 2 ]; do
  sleep 300
  if ps -eo command | grep "[c]onnector_egr" > /dev/null; then
    quiet=0
  else
    quiet=$((quiet+1))
  fi
done

echo "=== [$(date)] STAGE 1 COMBINE: biodiesel EGR run_level data ==="
unset CONNECTOR_EGR_MODEL
python connector_egr.py combine
echo "=== [$(date)] stage-1 combine exit=$? ==="

echo "=== [$(date)] STAGE 2 (moved ahead of Decane): param_ctdev contour campaign ==="
reps=0
for pass in 1 2 3; do
  echo "=== [$(date)] param run pass $pass ==="
  python param_ctdev.py run 5
  reps=$(python param_ctdev.py status | grep -o '[0-9]* repeats' | grep -o '[0-9]*')
  echo "=== [$(date)] pass $pass done: $reps/9000 repeats ==="
  if [ "$reps" = "9000" ]; then break; fi
done
python param_ctdev.py combine
echo "=== [$(date)] param combine exit=$? ==="
python param_ctdev.py figures
echo "=== [$(date)] param campaign complete ($reps/9000 repeats) ==="

echo "=== [$(date)] STAGE 3 (LAST): Decane1468 proxy grid, four-level ablation, N=1..4 ==="
export CONNECTOR_EGR_MODEL="Decane1468:PlatinumSmall"
python connector_egr.py run1 5
echo "=== [$(date)] Decane run1 exit=$? ==="
python connector_egr.py combine
echo "=== [$(date)] Decane combine exit=$? ==="
echo "=== [$(date)] FULL QUEUE COMPLETE ==="
