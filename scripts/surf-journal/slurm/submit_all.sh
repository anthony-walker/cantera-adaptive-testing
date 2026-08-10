#!/bin/bash
# THE ONE CLICK. Submits every campaign behind the paper's results as SLURM
# job arrays, then a collect job (combine + figures + zip) that fires when the
# campaigns are done. Safe to re-run: every driver resumes from its own data
# directory, so a re-submission only runs what is missing.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
# (no conda activation needed here -- every job activates inside its own wrap)

cd "$SC_WORKDIR"
mkdir -p slurm_logs
FLAGS="$(sc_flags) --chdir=$SC_WORKDIR -o slurm_logs/%x-%A_%a.out"
RUN="python $SC_KIT_DIR/run_task.py"
JOBIDS=()

submit() { # name array time mem campaign
    local id
    id=$(sbatch --parsable $FLAGS -J "$1" --array="$2" -t "$3" --mem="$4" \
        --cpus-per-task=4 --wrap "source $SC_CONDA_SH && conda activate $SC_ENV_NAME && $RUN $5 \$SLURM_ARRAY_TASK_ID")
    JOBIDS+=("$id")
    printf "%-14s array=%-6s time=%-9s mem=%-4s -> job %s\n" "$1" "$2" "$3" "$4" "$id"
}

echo "Submitting campaigns (each task keeps its own baselines on one node):"
# walltimes carry ~2x headroom over the original single-machine runtimes,
# since cluster cores are often slower than the workstation that set them
submit perf          0-14  48:00:00 16G  perf           # task 14 alone is ~23 h
submit perf-nosurf   0-0   36:00:00 16G  perf_nosurf
submit approx        0-0   06:00:00 8G   approx
submit connector     0-0   24:00:00 16G  connector
submit egr-md        0-17  48:00:00 32G  egr_md         # N=9 mass tasks ~29 h
submit egr-butane    0-7   12:00:00 16G  egr_butane
submit egr-isooct    0-7   12:00:00 16G  egr_isooctane
submit egr-decane    0-7   24:00:00 16G  egr_decane
submit param         0-89  12:00:00 8G   param
submit sweep         0-0   24:00:00 64G  sweep
submit lightoff-p    0-1   24:00:00 32G  lightoff       # tasks 0,1: preconditioned
# task 2 = the dense direct solver: it cannot finish in practical time; its
# walltime IS the experiment budget (the paper ran it 33 h and reported the
# partial trajectory). afterany below means its timeout does not block collect.
DENSE=$(sbatch --parsable $FLAGS -J lightoff-dense --array=2-2 -t 36:00:00 --mem=64G \
    --cpus-per-task=4 --wrap "source $SC_CONDA_SH && conda activate $SC_ENV_NAME && $RUN lightoff \$SLURM_ARRAY_TASK_ID")
JOBIDS+=("$DENSE")
printf "%-14s array=%-6s time=%-9s mem=%-4s -> job %s\n" lightoff-dense 2-2 36:00:00 64G "$DENSE"

DEPS=$(IFS=:; echo "${JOBIDS[*]}")
COLLECT=$(sbatch --parsable $(sc_flags) --chdir="$SC_WORKDIR" -o slurm_logs/collect-%j.out \
    -J collect --dependency=afterany:$DEPS \
    -t 04:00:00 --mem=16G --cpus-per-task=2 \
    --wrap "bash $SC_KIT_DIR/collect.sh")
echo "collect job $COLLECT (fires after all campaigns end, even the walltime-capped dense run)"
echo
echo "Watch with: squeue -u \$USER   |   Results land as $SC_WORKDIR/paper_results_<date>.zip"
