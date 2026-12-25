# AWS campaign: surface-chemistry timings

Instance: `r8a.2xlarge` (8 cores, 64 GiB), On-Demand, 40 GB gp3 disk. Avoid `t*` and
`*-flex` types, which throttle the CPU. Results are timing ratios, so one job runs at
a time: run nothing else on the machine, use one instance type throughout, and never
mix its timings with another machine's.

## Run it

On a fresh Ubuntu 24.04 x86_64 instance, from the top folder of this repo:

```bash
bash aws/setup_env.sh
```
```bash
bash aws/start.sh smoke
```
```bash
bash aws/start.sh --shutdown
```

Setup builds Cantera in `~/cantera`. If a clone is already there it is reused: the
pinned solver commit is fetched from the `adapt-fix` branch of
`anthony-walker/cantera`, because upstream Cantera does not contain it, and checked
out. For a clone elsewhere: `SC_BUILD_DIR=/path/to/cantera bash aws/setup_env.sh`.

Start the full run only once the smoke test passes. `--shutdown` powers the
instance off at the end; set its shutdown behaviour to **Stop** so the disk survives.

`bash aws/status.sh` shows progress and `logs/campaign.log` is the running log.
Running `start.sh` again after a reboot or failure resumes finished work.
Results are packed into `results-surf.zip` at the end, or any time with
`bash aws/collect.sh`.

## Options

`python aws/run.py plan` lists the stages in order. The large recycle network is most
of the cost, so it runs one repeat of everything first and extra repeats last.

- `SC_MD_REPS=3,2,1`: large-network repeats for N<=4, N=5-6, N>=7.
- `SC_LIGHTOFF_WALL_H=33`: budget for the dense light-off run, which never finishes.
- `SC_SKIP=egr_md_repeats,lightoff_dense`: leave stages out.

`logs/surf/machine.csv` records load and stolen CPU time each minute.
