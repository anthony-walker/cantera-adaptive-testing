#!/bin/bash
# One-time setup on a fresh Ubuntu 24.04 x86_64 instance. Safe to re-run.
#   bash aws/setup_env.sh
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
[ "$(uname -sm)" = "Linux x86_64" ] || { echo "expected Linux x86_64, got $(uname -sm)"; exit 1; }

echo "=== [1/5] system ==="
# stop background package updates from competing with (timed) runs
sudo systemctl disable --now unattended-upgrades apt-daily.timer apt-daily-upgrade.timer || true
while sudo fuser /var/lib/dpkg/lock-frontend >/dev/null 2>&1; do sleep 5; done
sudo apt-get update -qq
sudo apt-get install -y -qq curl git zip ca-certificates

echo "=== [2/5] conda environment ==="
if [ ! -x "$SC_CONDA_DIR/bin/conda" ]; then
    curl -fsSL -o /tmp/miniforge.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
    bash /tmp/miniforge.sh -b -p "$SC_CONDA_DIR"
fi
PKGS=(python=3.14 numpy=2.5.1 ruamel.yaml=0.19.1 matplotlib-base=3.11.1 scons cython
      libboost-headers=1.85 gxx_linux-64=14 gcc_linux-64=14 hdf5 pip git setuptools wheel typing-extensions
      jinja2 pytest psutil threadpoolctl=3.6.0 openblas=0.3.33 "libblas=*=*openblas" zip)
PKGS+=(mpi4py openmpi)
if [ ! -d "$SC_CONDA_DIR/envs/$SC_ENV_NAME" ]; then
    "$SC_CONDA_DIR/bin/conda" create -y -q -n "$SC_ENV_NAME" -c conda-forge --override-channels "${PKGS[@]}"
fi
sc_activate

echo "=== [3/5] Cantera $SC_CANTERA_COMMIT ==="
if [ ! -e "$SC_BUILD_DIR/.git" ]; then
    git clone -q --branch "$SC_CANTERA_BRANCH" "$SC_CANTERA_REPO" "$SC_BUILD_DIR"
fi
cd "$SC_BUILD_DIR"
# an existing clone of upstream Cantera lacks this commit, so fetch it by branch
if ! git cat-file -e "$SC_CANTERA_COMMIT^{commit}" 2>/dev/null; then
    git fetch -q "$SC_CANTERA_REPO" "$SC_CANTERA_BRANCH"
fi
git checkout -q "$SC_CANTERA_COMMIT"
git submodule update -q --init --recursive
if ! python -c "import cantera,sys; sys.exit(not cantera.__git_commit__.startswith('$SC_CANTERA_COMMIT'[:7]))" 2>/dev/null; then
    # same options as the reference build: Cantera's own bundled Eigen/SUNDIALS/
    # fmt/yaml-cpp/HighFive (Eigen provides the ILUT being measured), conda OpenBLAS
    scons build -j"$(nproc)" CC="$CC" CXX="$CXX" env_vars=all \
        cxx_flags='-g -Wextra -O3 --std=c++20' python_package=y f90_interface=n googletest=none \
        system_eigen=n system_sundials=n system_fmt=n system_yamlcpp=n system_highfive=n \
        blas_lapack_libs=openblas blas_lapack_dir="$CONDA_PREFIX/lib" \
        boost_inc_dir="$CONDA_PREFIX/include" hdf_support=y \
        hdf_include="$CONDA_PREFIX/include" hdf_libdir="$CONDA_PREFIX/lib"
    pip install --no-deps --force-reinstall build/python/dist/*.whl
fi
grep -q "^#define CT_SUNDIALS_USE_LAPACK 1" include/cantera/base/config.h \
    || { echo "ERROR: SUNDIALS was built without LAPACK; dense timings would not be comparable"; exit 1; }

echo "=== [4/5] project package ==="
pip install --no-deps --no-build-isolation -e "$SC_ROOT"

echo "=== [5/5] check ==="
cd "$SC_ROOT"
python aws/check_env.py
echo "Setup complete. Next: bash aws/start.sh smoke"
