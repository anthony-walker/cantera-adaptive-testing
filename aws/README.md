# AWS campaign: surface-chemistry timings

Instance: `r8a.2xlarge` (8 cores, 64 GiB), 40 GB disk. On-Demand, from the AMI below, shutdown behaviour **Stop**.

```bash
git clone --depth 1 https://github.com/anthony-walker/cantera-adaptive-testing.git && cd cantera-adaptive-testing
bash aws/start.sh smoke        # must pass before the full run
bash aws/start.sh --shutdown   # full run in the background, powers off at the end
bash aws/status.sh             # progress; full log in logs/campaign.log
```

Run `start.sh` again after an interruption or a `git pull` to resume. Results end up
in `results-surf.zip`; `bash aws/collect.sh` makes a partial one at any time.
Copy it off, then terminate the instance.

Results are timing ratios, so jobs run one at a time: run nothing else on the machine
and never mix its timings with another machine's. The run stops after 160 h in total.
Settings are listed at the top of `aws/run.py`.

## AMI

`zip`, and a conda environment named `cantera` holding `numpy ruamel.yaml matplotlib threadpoolctl mpi4py`
and Cantera 4.0 built from any branch with the ILUT fill-factor fix (e.g. `adapt-fix`
of `anthony-walker/cantera`; `start.sh` tests for it). Build it with its bundled Eigen and SUNDIALS and with
OpenBLAS: `scons build system_eigen=n system_sundials=n blas_lapack_libs=openblas
blas_lapack_dir=$CONDA_PREFIX/lib boost_inc_dir=$CONDA_PREFIX/include`.
This repo does not need installing. `start.sh` checks all of this before running.
