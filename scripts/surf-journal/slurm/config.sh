# ---------------------------------------------------------------------------
# The ONLY file you should need to edit. Everything else reads from here.
# ---------------------------------------------------------------------------

# SLURM accounting -----------------------------------------------------------
export SC_PARTITION=""            # e.g. "share" or "compute"; empty = cluster default
export SC_ACCOUNT=""              # e.g. "niemeyer-lab"; empty = your default account
export SC_CONSTRAINT=""           # optional node constraint so all timing jobs land on
                                  # IDENTICAL hardware, e.g. "skylake". Strongly
                                  # recommended if the cluster is heterogeneous.
export SC_EMAIL=""                # optional: job-failure emails

# Environment ----------------------------------------------------------------
# Path to conda's activation script on the cluster (miniconda/miniforge/anaconda).
export SC_CONDA_SH="$HOME/miniconda3/etc/profile.d/conda.sh"
export SC_ENV_NAME="ct-dev-repro"
# Where setup_env.sh clones and builds Cantera (needs ~2 GB).
export SC_BUILD_DIR="$HOME/cantera-build-repro"
# The exact upstream commit every result in the paper was produced with.
export SC_CANTERA_COMMIT="9fade70c7"

# Helpers (do not edit) -------------------------------------------------------
sc_flags() {
    local f=""
    [ -n "$SC_PARTITION" ]  && f="$f --partition=$SC_PARTITION"
    [ -n "$SC_ACCOUNT" ]    && f="$f --account=$SC_ACCOUNT"
    [ -n "$SC_CONSTRAINT" ] && f="$f --constraint=$SC_CONSTRAINT"
    [ -n "$SC_EMAIL" ]      && f="$f --mail-type=FAIL --mail-user=$SC_EMAIL"
    echo "$f"
}
# Repo root and working directory for every job (all drivers must run here).
SC_KIT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SC_WORKDIR="$(dirname "$SC_KIT_DIR")"                    # scripts/surf-journal
export SC_REPO_ROOT="$(cd "$SC_WORKDIR/../.." && pwd)"          # cantera-adaptive-testing
