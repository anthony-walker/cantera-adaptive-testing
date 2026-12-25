#!/bin/bash
# Start (or resume) a campaign in the background; it survives logout.
#   bash aws/start.sh [smoke] [--shutdown]
# --shutdown powers the instance off when the campaign ends, stopping the
# compute charge (disk is kept if the instance's shutdown behaviour is "stop").
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
MODE=run; SHUT=0
for a in "$@"; do case $a in smoke) MODE=smoke;; --shutdown) SHUT=1;; *) echo "unknown option $a"; exit 2;; esac; done
cd "$SC_ROOT"; mkdir -p logs
if [ -f logs/campaign.pid ] && kill -0 "$(cat logs/campaign.pid)" 2>/dev/null; then
    echo "already running (pid $(cat logs/campaign.pid))"; exit 1
fi
sc_activate
python aws/check_env.py
if [ "$MODE" = smoke ]; then exec python aws/run.py smoke; fi
SHUT=$SHUT nohup setsid bash -c '
    python aws/run.py run; rc=$?
    bash aws/collect.sh
    echo "campaign exit code $rc"
    if [ "$SHUT" = 1 ]; then sync; sudo shutdown -h +2; fi' >> logs/campaign.log 2>&1 < /dev/null &
echo $! > logs/campaign.pid
echo "started; follow with: tail -f $SC_ROOT/logs/campaign.log"
echo "progress:            bash aws/status.sh"
