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
# de1bdc9e4 "Fix bug in adaptive preconditioner": before it, the ILUT fill
# factor was gated on the wrong member (m_drop_tol instead of m_fill_factor),
# so it was never set and every preconditioned run silently used Eigen's
# default of 10 rather than m_dim/2. The previous pin, 9fade70c7, is 48 commits
# behind that, so a cluster build from it would reproduce the bug.
export SC_CANTERA_COMMIT="de1bdc9e4"

# Threads. Every headline number is a ratio of two wall-clock times and only the
# dense side is threaded (Cantera builds with CT_SUNDIALS_USE_LAPACK), so an
# unpinned BLAS rescales the result by an amount that depends on the node's core
# count. Keep this at 1 unless you are deliberately studying threading.
export SC_NUM_THREADS=1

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
