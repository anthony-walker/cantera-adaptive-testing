#!/bin/bash
source ~/miniforge/etc/profile.d/conda.sh
conda activate ct-dev
cd /Users/anthony-walker/nrg-cantera-project/cantera-adaptive-testing/scripts/surf-journal

echo "=== [$(date)] STAGE 1: biodiesel EGR (MethylDeconateNHeptanePt), exclude+mass, N=1..9 ==="
unset CONNECTOR_EGR_MODEL
python connector_egr.py run_level exclude 5
echo "=== [$(date)] STAGE 1 run_level exit=$? ==="
python connector_egr.py combine
echo "=== [$(date)] STAGE 1 combine done ==="

echo "=== [$(date)] STAGE 2: Decane1468 proxy, four-level ablation, N=1..4 ==="
export CONNECTOR_EGR_MODEL="Decane1468:PlatinumSmall"
python connector_egr.py run1 5
echo "=== [$(date)] STAGE 2 run1 exit=$? ==="
python connector_egr.py combine
echo "=== [$(date)] STAGE 2 combine done ==="

echo "=== [$(date)] CHAIN COMPLETE ==="
