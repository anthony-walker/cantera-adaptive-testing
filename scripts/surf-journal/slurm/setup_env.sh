#!/bin/bash
# One-time environment setup, run on a login node (or `sbatch` it if login-node
# builds are frowned upon: sbatch -c 8 -t 2:00:00 --wrap "bash setup_env.sh").
#
# Builds:
#   1. a conda env pinned to the versions the paper's results were produced with
#   2. Cantera 4.0.0a2 from source at upstream commit $SC_CANTERA_COMMIT
#      (the paper's exact solver code -- no released binary carries this commit)
#   3. the cantera_adaptive_testing harness (pip -e from this repo)
# Takes roughly 30-60 minutes, dominated by the Cantera compile.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

echo "=== [1/4] conda env $SC_ENV_NAME ==="
set +u   # conda's activation scripts are not `set -u`-clean on all versions
source "$SC_CONDA_SH"
conda create -y -n "$SC_ENV_NAME" -c conda-forge \
    python=3.14 numpy=2.5.1 "ruamel.yaml=0.19.1" matplotlib=3.11.1 \
    scons cython boost-cpp cxx-compiler c-compiler fmt yaml-cpp eigen \
    highfive hdf5 pip git pytest
conda activate "$SC_ENV_NAME"
set -u

echo "=== [2/4] Cantera source at $SC_CANTERA_COMMIT ==="
mkdir -p "$SC_BUILD_DIR"
cd "$SC_BUILD_DIR"
if [ ! -d cantera ]; then
    git clone https://github.com/Cantera/cantera.git
fi
cd cantera
git fetch --all --quiet
git checkout "$SC_CANTERA_COMMIT"
git submodule update --init --recursive

echo "=== [3/4] build + install (this is the slow part) ==="
scons build -j"$(nproc)" python_package=full optimize=True \
    boost_inc_dir="$CONDA_PREFIX/include" extra_inc_dirs="$CONDA_PREFIX/include" \
    extra_lib_dirs="$CONDA_PREFIX/lib" system_fmt=y system_yamlcpp=y system_eigen=y
pip install build/python/dist/cantera-*.whl

echo "=== [4/4] harness (pip -e) ==="
cd "$SC_REPO_ROOT"
pip install -e .

python - <<EOF
import cantera
assert cantera.__version__ == "4.0.0a2", cantera.__version__
commit = getattr(cantera, "__git_commit__", "?")
assert commit.startswith("$SC_CANTERA_COMMIT"), \
    f"built commit {commit} != pinned $SC_CANTERA_COMMIT"
print(f"OK: cantera {cantera.__version__} at commit {commit}")
import cantera_adaptive_testing.models  # noqa: F401  (harness imports)
print("OK: cantera_adaptive_testing imports")
EOF
echo "Environment ready. Next: bash submit_all.sh"
