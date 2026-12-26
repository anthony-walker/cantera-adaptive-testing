# AWS campaign: surface-chemistry timings

Instance: `r8a.2xlarge` (8 cores, 64 GiB), 40 GB disk. Ubuntu 24.04 x86_64, On-Demand, shutdown behaviour **Stop**.

```bash
git clone --depth 1 https://github.com/anthony-walker/cantera-adaptive-testing.git && cd cantera-adaptive-testing
bash aws/setup_env.sh          # once; builds Cantera in ~/cantera, reusing a clone if present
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
