# Settings for this campaign kit. Sourced, not run.
export SC_ENV_NAME="${SC_ENV_NAME:-paper-runs}"
export SC_CONDA_DIR="${SC_CONDA_DIR:-$HOME/miniforge3}"
# Cantera checkout to build; point this at an existing clone to reuse it.
export SC_BUILD_DIR="${SC_BUILD_DIR:-$HOME/cantera}"
# The solver commit the current results were produced with (ILUT fill-factor
# fix). It exists only on this fork branch, NOT in github.com/Cantera/cantera.
export SC_CANTERA_REPO="https://github.com/anthony-walker/cantera.git"
export SC_CANTERA_BRANCH="adapt-fix"
export SC_CANTERA_COMMIT="de1bdc9e4"
# One numerical thread per process. Do not change.
export SC_NUM_THREADS=1
for _v in OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS BLIS_NUM_THREADS NUMEXPR_NUM_THREADS; do
    export "$_v=1"
done
export MPLBACKEND=Agg PYTHONUNBUFFERED=1
AWS_KIT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SC_ROOT="$(dirname "$AWS_KIT_DIR")"
sc_activate() {
    set +u
    source "$SC_CONDA_DIR/etc/profile.d/conda.sh"
    conda activate "$SC_ENV_NAME"
    set -u
}
