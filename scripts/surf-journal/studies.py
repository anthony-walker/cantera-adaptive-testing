"""Single entry point for every surf-chem-paper study driver in this directory.

Each study below is one of the individual `*.py` drivers already living in this
folder, each with its own ad hoc `run [nruns] / status / combine / figures` CLI.
This wraps them in one registry so a name, a category, and a scope decision are
attached to every driver in one place, instead of living only in PAPER_STATUS.md
and this project's memory. It does not replace any driver -- it shells out to the
exact same `python <script>.py <args>` invocation a human would type, from this
directory, so per-study behavior (subprocess-per-cell isolation, resumable
_scan_counts() caching, etc.) is untouched.

    python studies.py list                          # registry: what's here, in/out of scope
    python studies.py status [name ...]              # combined status; default = every in-scope study
    python studies.py procs                          # live surf-journal processes (rogue-process check)
    python studies.py run <name> [nruns]              # launch one study, detached
    python studies.py queue <name> [name ...] [nruns]  # chain studies sequentially, one detached process
    python studies.py stop <name>                     # kill a tracked study's whole process group
    python studies.py combine <name>
    python studies.py figures <name>

Operational notes this entry point assumes (see PAPER_STATUS.md sec 8 for the
full list, which this does not change):
  - Must run under the `ct-dev` conda environment; this refuses to start
    otherwise, since a wrong-interpreter run fails confusingly deep inside a
    subprocess rather than immediately.
  - `run`/`queue` detach the child into its own session (equivalent to
    `nohup ... & disown`) so it survives this process exiting.
  - No wall-clock timeouts are imposed on any study; only what the study's own
    driver enforces (most cap RSS, not time). Don't add one here.
  - `run`/`queue` require an explicit study name -- there is deliberately no
    "run everything" default, since most registered studies are already
    complete, deliberately unused, or out of scope, and several share this
    machine's cores with whatever else is already running.
"""
import json
import os
import signal
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
STATE_FILE = os.path.join(HERE, ".studies_state.json")

CATEGORY_ORDER = ["paper", "proxy", "control", "unused", "probe", "rejected", "out-of-scope"]


def _study(script, category, desc, run=None, status_ok=True, combine_ok=True,
           figures_ok=False, env=None, no_run=False):
    return dict(script=script, category=category, desc=desc, run=run,
                status_ok=status_ok, combine_ok=combine_ok, figures_ok=figures_ok,
                env=env or {}, no_run=no_run)


STUDIES = {
    # -- in the paper, actively maintained --
    "perf_ctdev": _study("perf_ctdev.py", "paper",
        "15-model WSR, catalytic surface, 20 variants (Table 1 / sec:perf WSR figures) -- done",
        run=lambda n: ["run", str(n)]),
    "perf_ctdev_nosurf": _study("perf_ctdev_nosurf.py", "paper",
        "Same WSR sweep, surface detached (sec:perf gas-only comparison) -- done",
        run=lambda n: ["run", str(n)]),
    "approx_ctdev": _study("approx_ctdev.py", "paper",
        "A2/A3/C1/C5 approximation cases (sec:ra) -- done",
        run=lambda n: ["run", str(n)]),
    "connector": _study("connector.py", "paper",
        "Feed-forward n_reactors cross-reactor-term ablation (sec:connector figures) -- done",
        run=lambda n: ["run", str(n)], figures_ok=True),
    "connector_egr": _study("connector_egr.py", "paper",
        "Paper's own recycle network (biodiesel EGR): exclude+mass, N=1..9 (sec:connector)",
        run=lambda n: ["run_level", "exclude", str(n)]),
    "biodiesel_egr": _study("biodiesel_egr.py", "paper",
        "N=1..10 light-off + dense-vs-precon sweep (sec:perf network headline numbers) -- done",
        run=lambda n: [], status_ok=False, figures_ok=True),

    # -- proxy mechanisms for the connector_egr ablation, not the paper's own network --
    "connector_egr_butane": _study("connector_egr.py", "proxy",
        "Butane (230 sp) proxy: full four-level ablation N=1..4 -- level-selection pilot, done",
        run=lambda n: ["run1", str(n)],
        env={"CONNECTOR_EGR_MODEL": "Butane:PlatinumSmall"}),
    "connector_egr_isooctane": _study("connector_egr.py", "proxy",
        "IsoOctane (874 sp) proxy: full four-level ablation N=1..4 -- cost-pathology demo",
        run=lambda n: ["run1", str(n)],
        env={"CONNECTOR_EGR_MODEL": "IsoOctane:PlatinumSmall"}),
    "connector_egr_decane1468": _study("connector_egr.py", "proxy",
        "Decane1468 (1468 sp) proxy: full four-level ablation N=1..4 -- larger cost-pathology magnitude",
        run=lambda n: ["run1", str(n)],
        env={"CONNECTOR_EGR_MODEL": "Decane1468:PlatinumSmall"}),

    # -- controls / probes outside the paper's regular pipeline --
    "perf_ctdev_inert": _study("perf_ctdev_inert.py", "control",
        "Inert-surface control -- STOPPED BY DECISION 2026-08-10 (feeds no section of the "
        "paper); resumable at 254/300 cells if a reviewer asks why the surface raises speed-up",
        run=lambda n: ["run", str(n)]),
    "mechanism_scaling": _study("mechanism_scaling.py", "unused",
        "27 mechanisms x 3 chemistry families -- complete, deliberately unused in the paper",
        run=lambda n: ["run", str(n)], status_ok=False, figures_ok=True),
    "threshold_probe": _study("threshold_probe.py", "probe",
        "Threshold sweep on one flow-comp cell -- complete, answered (PAPER_STATUS.md sec 7)",
        run=lambda n: [], status_ok=False, combine_ok=False),
    "fixedstep_probe": _study("fixedstep_probe.py", "rejected",
        "REJECTED DESIGN -- fails on all three counts tested; do not revive without reading "
        "PAPER_STATUS.md sec 7 first",
        run=None, status_ok=False, combine_ok=False, no_run=True),

    # -- out of scope by decision (PAPER_STATUS.md sec 5); listed for discoverability only --
    "cracker": _study("cracker.py", "out-of-scope",
        "NH3 cracker->combustor network -- standing counterexample where paper-default "
        "skip-all settings DIVERGE outright",
        run=None, no_run=True, status_ok=False),
    "cvi": _study("cvi.py", "out-of-scope",
        "CVI carbon-deposition batch-reactor study (EthylenePyrolysis + CarbonDeposition)",
        run=None, no_run=True, status_ok=False),
    "edge": _study("edge.py", "out-of-scope",
        "849-species Pt exhaust-oxidation surface mechanism stress test (RMG edge model)",
        run=None, no_run=True, status_ok=False),
    "egr": _study("egr.py", "out-of-scope",
        "Standalone 3-stage cyclic EGR chain + wall heat loss study (superseded by connector_egr)",
        run=None, no_run=True, status_ok=False),
}


def _check_environment():
    try:
        import cantera  # noqa: F401
    except ImportError:
        print("ERROR: `cantera` is not importable under this interpreter.\n"
              "  Run `conda activate ct-dev` before invoking studies.py -- every driver here "
              "needs it, and a wrong-interpreter run fails confusingly deep inside a subprocess "
              "rather than immediately.", file=sys.stderr)
        sys.exit(1)


def _load_state():
    if os.path.exists(STATE_FILE):
        with open(STATE_FILE) as f:
            return json.load(f)
    return {}


def _save_state(state):
    with open(STATE_FILE, "w") as f:
        json.dump(state, f, indent=2)


def _is_alive(pid):
    try:
        os.kill(pid, 0)
    except (OSError, ProcessLookupError):
        return False
    return True


def _clean_env(study):
    """A fresh copy of this process's environment, with CONNECTOR_EGR_MODEL
    explicitly cleared before applying the study's own override (if any) --
    so a proxy variant can never silently inherit a stray value, and the
    default `connector_egr` entry always gets the paper's own network."""
    env = os.environ.copy()
    if study["script"] == "connector_egr.py":
        env.pop("CONNECTOR_EGR_MODEL", None)
    env.update(study["env"])
    return env


def _sorted_names(names=None):
    names = names or list(STUDIES)
    return sorted(names, key=lambda n: (CATEGORY_ORDER.index(STUDIES[n]["category"]), n))


def cmd_list():
    state = _load_state()
    print(f"{'name':<26}{'category':<14}{'live':<6}desc")
    for name in _sorted_names():
        s = STUDIES[name]
        live = "yes" if name in state and _is_alive(state[name]["pid"]) else ""
        print(f"{name:<26}{s['category']:<14}{live:<6}{s['desc']}")


def cmd_status(names):
    state = _load_state()
    names = _sorted_names(names) if names else [
        n for n in _sorted_names() if not STUDIES[n]["no_run"]]
    for name in names:
        if name not in STUDIES:
            print(f"=== {name}: unknown study ===")
            continue
        s = STUDIES[name]
        print(f"=== {name} ({s['category']}) ===")
        if name in state:
            alive = _is_alive(state[name]["pid"])
            tag = "RUNNING" if alive else "not running (last tracked run has exited)"
            print(f"  tracked pid {state[name]['pid']}: {tag}, "
                  f"started {state[name]['started']}, log {state[name]['log']}")
        if s["status_ok"]:
            try:
                out = subprocess.run(
                    [sys.executable, s["script"], "status"], cwd=HERE,
                    env=_clean_env(s), capture_output=True, text=True, timeout=120)
                print(out.stdout.rstrip() or out.stderr.rstrip())
            except subprocess.TimeoutExpired:
                print("  (status command timed out after 120s)")
        else:
            print(f"  {s['desc']}")
            print("  (no `status` subcommand in this driver; see its own doc/log for detail)")
        print()


def cmd_procs():
    scripts = {s["script"] for s in STUDIES.values()}
    out = subprocess.run(
        ["ps", "-eo", "pid,ppid,etime,pcpu,rss,command"],
        capture_output=True, text=True).stdout
    lines = out.splitlines()
    header, rows = lines[0], lines[1:]
    matched = []
    for line in rows:
        parts = line.split(None, 5)
        if len(parts) < 6:
            continue
        pid, ppid, etime, pcpu, rss, command = parts
        tokens = command.split()
        if any(os.path.basename(t) in scripts for t in tokens):
            matched.append((pid, ppid, etime, pcpu, rss, command))
    if not matched:
        print("no live surf-journal study processes")
        return
    print(f"{'PID':>8}{'PPID':>8}{'ETIME':>12}{'%CPU':>7}{'RSS(KB)':>10}  COMMAND")
    for pid, ppid, etime, pcpu, rss, command in matched:
        print(f"{pid:>8}{ppid:>8}{etime:>12}{pcpu:>7}{rss:>10}  {command}")
    state = _load_state()
    tracked_pids = {str(v["pid"]) for v in state.values()}
    untracked = [m for m in matched if m[0] not in tracked_pids]
    if untracked:
        print(f"\n{len(untracked)} of the above are not tracked by studies.py "
              "(launched some other way, or a run_one child of a tracked driver -- expected).")


def _spawn_detached(name, script, args, env, log_path):
    logf = open(log_path, "a")
    proc = subprocess.Popen(
        [sys.executable, script, *args], cwd=HERE, env=env,
        stdout=logf, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
        start_new_session=True)
    state = _load_state()
    state[name] = dict(pid=proc.pid, script=script, args=args, log=log_path,
                        started=time.strftime("%Y-%m-%d %H:%M:%S"))
    _save_state(state)
    return proc.pid


def cmd_run(name, nruns, force=False):
    if name not in STUDIES:
        print(f"unknown study '{name}'; see `python studies.py list`", file=sys.stderr)
        sys.exit(1)
    s = STUDIES[name]
    if s["no_run"] or s["run"] is None:
        print(f"'{name}' is not runnable from studies.py: {s['desc']}", file=sys.stderr)
        sys.exit(1)
    state = _load_state()
    if not force and name in state and _is_alive(state[name]["pid"]):
        print(f"'{name}' already has a live tracked run (pid {state[name]['pid']}); "
              "pass force=True / --force to launch another anyway.", file=sys.stderr)
        sys.exit(1)
    args = s["run"](nruns)
    if not args and nruns != 5:
        print(f"note: '{name}' does not take an nruns argument; ignoring {nruns}")
    log_path = os.path.join(HERE, f"{name}_run.log")
    pid = _spawn_detached(name, s["script"], args, _clean_env(s), log_path)
    print(f"launched '{name}' (pid {pid}), detached; log: {log_path}")


def cmd_queue(names, nruns):
    unknown = [n for n in names if n not in STUDIES]
    if unknown:
        print(f"unknown studies: {', '.join(unknown)}", file=sys.stderr)
        sys.exit(1)
    blocked = [n for n in names if STUDIES[n]["no_run"] or STUDIES[n]["run"] is None]
    if blocked:
        print(f"not runnable: {', '.join(blocked)}", file=sys.stderr)
        sys.exit(1)
    qname = "queue_" + "_".join(names)
    log_path = os.path.join(HERE, f"{qname[:80]}_run.log")
    worker_args = ["_chain_worker", *names, "--nruns", str(nruns)]
    pid = _spawn_detached(qname, os.path.abspath(__file__), worker_args,
                           os.environ.copy(), log_path)
    print(f"queued {names} as one chained detached process (pid {pid})")
    print(f"chain banner log: {log_path}")
    print("each study also writes its own '<name>_run.log' as usual")


def _chain_worker(names, nruns):
    for name in names:
        s = STUDIES[name]
        args = s["run"](nruns)
        print(f"=== [{time.strftime('%Y-%m-%d %H:%M:%S')}] START {name} "
              f"({s['script']} {' '.join(args)}) ===", flush=True)
        log_path = os.path.join(HERE, f"{name}_run.log")
        with open(log_path, "a") as logf:
            rc = subprocess.run([sys.executable, s["script"], *args], cwd=HERE,
                                 env=_clean_env(s), stdout=logf,
                                 stderr=subprocess.STDOUT).returncode
        print(f"=== [{time.strftime('%Y-%m-%d %H:%M:%S')}] END {name} "
              f"(exit={rc}) -- see {log_path} ===", flush=True)
        if s["combine_ok"]:
            subprocess.run([sys.executable, s["script"], "combine"], cwd=HERE,
                            env=_clean_env(s))
    print(f"=== [{time.strftime('%Y-%m-%d %H:%M:%S')}] CHAIN COMPLETE: "
          f"{', '.join(names)} ===", flush=True)


def cmd_stop(name):
    state = _load_state()
    if name not in state:
        print(f"'{name}' is not tracked by studies.py (nothing to stop here -- if it's "
              "running, it wasn't launched with `run`/`queue`; find and kill it manually).")
        return
    pid = state[name]["pid"]
    if not _is_alive(pid):
        print(f"'{name}' (pid {pid}) is not running.")
        return
    try:
        os.killpg(pid, signal.SIGTERM)
    except ProcessLookupError:
        print(f"'{name}' (pid {pid}) already exited.")
        return
    time.sleep(2)
    if _is_alive(pid):
        print(f"'{name}' (pid {pid}) did not exit after SIGTERM; "
              f"check `ps` and send SIGKILL by hand if needed.")
    else:
        print(f"'{name}' (pid {pid}) and its child processes stopped.")


def cmd_passthrough(action, name):
    if name not in STUDIES:
        print(f"unknown study '{name}'", file=sys.stderr)
        sys.exit(1)
    s = STUDIES[name]
    ok_key = "combine_ok" if action == "combine" else "figures_ok"
    if not s[ok_key]:
        print(f"'{name}' has no `{action}` subcommand", file=sys.stderr)
        sys.exit(1)
    subprocess.run([sys.executable, s["script"], action], cwd=HERE, env=_clean_env(s))


def main():
    _check_environment()
    args = sys.argv[1:]
    if not args or args[0] == "list":
        cmd_list()
    elif args[0] == "status":
        cmd_status(args[1:])
    elif args[0] == "procs":
        cmd_procs()
    elif args[0] == "run":
        if len(args) < 2:
            print("usage: python studies.py run <name> [nruns]", file=sys.stderr)
            sys.exit(1)
        nruns = int(args[2]) if len(args) > 2 else 5
        cmd_run(args[1], nruns)
    elif args[0] == "queue":
        rest = args[1:]
        nruns = 5
        if "--nruns" in rest:
            i = rest.index("--nruns")
            nruns = int(rest[i + 1])
            rest = rest[:i] + rest[i + 2:]
        if not rest:
            print("usage: python studies.py queue <name> [name ...] [--nruns N]",
                  file=sys.stderr)
            sys.exit(1)
        cmd_queue(rest, nruns)
    elif args[0] == "_chain_worker":
        rest = args[1:]
        nruns = 5
        if "--nruns" in rest:
            i = rest.index("--nruns")
            nruns = int(rest[i + 1])
            rest = rest[:i] + rest[i + 2:]
        _chain_worker(rest, nruns)
    elif args[0] == "stop":
        if len(args) < 2:
            print("usage: python studies.py stop <name>", file=sys.stderr)
            sys.exit(1)
        cmd_stop(args[1])
    elif args[0] in ("combine", "figures"):
        if len(args) < 2:
            print(f"usage: python studies.py {args[0]} <name>", file=sys.stderr)
            sys.exit(1)
        cmd_passthrough(args[0], args[1])
    else:
        print(__doc__)


if __name__ == "__main__":
    main()
