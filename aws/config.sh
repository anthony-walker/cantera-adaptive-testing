# Settings for this campaign kit. Sourced, not run.
export SC_ENV_NAME="${SC_ENV_NAME:-cantera}"     # conda environment in the AMI
# Solver commit the campaign needs (ILUT fill-factor fix): branch adapt-fix of
# github.com/anthony-walker/cantera, not in upstream Cantera.
export SC_CANTERA_COMMIT="de1bdc9e4"
# One numerical thread per process. Do not change.
export SC_NUM_THREADS=1
for _v in OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS BLIS_NUM_THREADS NUMEXPR_NUM_THREADS; do
    export "$_v=1"
done
export MPLBACKEND=Agg PYTHONUNBUFFERED=1
AWS_KIT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SC_ROOT="$(dirname "$AWS_KIT_DIR")"
export PYTHONPATH="$SC_ROOT"                     # always run this checkout's code
sc_activate() {
    [ "${CONDA_DEFAULT_ENV:-}" = "$SC_ENV_NAME" ] && return
    local base d
    base="${SC_CONDA_DIR:-$(conda info --base 2>/dev/null || true)}"
    for d in "$base" "$HOME"/{miniforge3,miniconda3,anaconda3} /opt/{conda,miniforge3,miniconda3}; do
        if [ -n "$d" ] && [ -f "$d/etc/profile.d/conda.sh" ]; then
            set +u
            source "$d/etc/profile.d/conda.sh"
            conda activate "$SC_ENV_NAME" || exit 1
            set -u
            return
        fi
    done
    echo "conda not found; activate the $SC_ENV_NAME environment first"; exit 1
}
