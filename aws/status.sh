#!/bin/bash
#   bash aws/status.sh
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
cd "$SC_ROOT"
if [ -f logs/campaign.pid ] && kill -0 "$(cat logs/campaign.pid)" 2>/dev/null; then echo RUNNING; else echo "NOT RUNNING"; fi
sc_activate
python aws/run.py status
