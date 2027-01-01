"""Serial campaign runner for the surface-chemistry paper (single instance).

Every number this paper reports is a ratio of wall-clock times, so exactly one
simulation runs at a time. The existing drivers scan their own output
directories, so stopping and restarting resumes where it left off.

    python aws/run.py plan      # stages in order, with reference hours
    python aws/run.py smoke     # few-minute check + machine speed estimate
    python aws/run.py run       # run / resume everything
    python aws/run.py status

Order: the short campaigns first, then the size sweep and light-off runs, then
one repeat of the expensive 3,800-34,000-variable network study from small to
large, then its extra repeats, and finally the short surface-cost, conditioning
and after-ignition studies.

Settings (environment variables, with defaults):
    SC_NRUNS=3               repeats for the ordinary campaigns
    SC_MD_MAX_N=7            largest network size in the expensive study
    SC_MD_REPS=1,1,1         its repeats for N<=4, N=5-6, N>=7
    SC_LIGHTOFF_WALL_H=10    time budget of the dense light-off run
    SC_MAX_HOURS=160         stop after this many hours in total (0: no cap)
    SC_SKIP=stage,stage      stages to leave out
Raising a setting later and starting again only runs what is missing.
"""
import json
import os
import signal
import subprocess
import sys
import threading
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(ROOT, "scripts", "surf-journal")
LOGS = os.path.join(ROOT, "logs", "surf")
NRUNS = int(os.environ.get("SC_NRUNS", "3"))
MD_MAX_N = int(os.environ.get("SC_MD_MAX_N", "7"))
MD_REPS = [int(x) for x in os.environ.get("SC_MD_REPS", "1,1,1").split(",")]
DENSE_WALL_H = float(os.environ.get("SC_LIGHTOFF_WALL_H", "10"))
MAX_HOURS = float(os.environ.get("SC_MAX_HOURS", "160"))
SKIP = set(filter(None, os.environ.get("SC_SKIP", "").split(",")))
ALL_LEVELS = ["mass", "exclude", "flow", "flow-comp", "flow-comp-pcomp"]
PROXIES = {"butane": "Butane:PlatinumSmall", "isooctane": "IsoOctane:PlatinumSmall",
           "decane": "Decane1468:PlatinumSmall"}
PROXY_STAGES = [1, 2, 3, 4, 5, 6]

# Hours for one repeat of the expensive study at N=1..9 (both flow settings),
# measured on the reference Mac: direct baseline, then composition levels.
MD_HOURS = [0.2, 2.6, 5.2, 8.6, 6.0, 11.8, 16.1, 24.7, 33.0]


def md_reps(n):
    return MD_REPS[0] if n <= 4 else MD_REPS[1] if n <= 6 else MD_REPS[2]


def md_repeat_hours():
    return sum(h * (md_reps(n) - 1) for n, h in enumerate(MD_HOURS[:MD_MAX_N], 1))


# stage -> hours measured on the reference Mac (M-series, one thread)
_r = NRUNS / 5
STAGES = [("approx", 0.2 * _r), ("perf", 6.4 * _r), ("perf_nosurf", 6.2 * _r),
          ("connector", 1.6 * _r), ("param", 6.8 * _r), ("egr_butane", 0.5 * _r),
          ("egr_isooctane", 10.2 * _r), ("lightoff_precon", 1.5), ("sweep", 12.0),
          ("egr_decane", 28.0 * _r), ("lightoff_dense", DENSE_WALL_H),
          ("egr_md_first", sum(MD_HOURS[:MD_MAX_N])), ("egr_md_repeats", md_repeat_hours()),
          ("surface_cost", 0.7), ("conditioning", 0.5),
          ("after_ignition", 0.4)]


def md_plan(first):
    """(stages, labels, target repeats), cheapest reactor counts first.

    Composition-carrying levels are run to N=4, where they overtake the direct
    solver; beyond that they exceed practical memory, so only the neglect-all
    setting and the direct baseline continue to larger N.
    """
    plan = []
    for n in range(1, MD_MAX_N + 1):
        labels = ALL_LEVELS if n <= 4 else ["mass", "exclude"]
        if first:
            plan.append(([n], labels, 1))
        else:
            plan.append(([n], labels, md_reps(n)))
            plan.append(([n], ["exclude"], NRUNS))   # seconds each
    return plan


def rss_limit_gb():
    total = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1024**3
    return max(16.0, total - 6.0)


def egr(plan, model=None):
    """Run network cells in a child process: the driver picks its mechanism and
    output directory from the environment at import time."""
    env = dict(os.environ, SC_RSS_LIMIT_GB=f"{rss_limit_gb():.0f}")
    env.pop("CONNECTOR_EGR_MODEL", None)
    if model:
        env["CONNECTOR_EGR_MODEL"] = model
    return [sys.executable, os.path.abspath(__file__), "_egr", json.dumps(plan)], env


def egr_child(plan):
    sys.path.insert(0, WORK)
    import connector_egr as ce
    counts = ce._scan_counts()
    for stages, labels, reps in plan:
        ce._run_cells(list(ce._cells(stages, labels)), reps, counts, f"N={stages}")


def lightoff(tag, egr_ratio, mode):
    prefix = f"biodiesel_egr_data/N10_{tag}"
    if os.path.exists(os.path.join(WORK, prefix + "_final.json")):
        return None
    env = dict(os.environ)
    env["SC_LIGHTOFF_WALL_H"] = str(DENSE_WALL_H) if mode == "mass" else "0"
    return [sys.executable, "trajectory_autostop.py", "10", "100000", "100", "0.0", "4.0",
            "0.1", "0.2", egr_ratio, prefix, "1500.0", "0.003", mode], env


def commands(stage):
    drv = lambda f, *a: ([sys.executable, f, *a], dict(os.environ))
    n = str(NRUNS)
    if stage in ("approx", "perf", "perf_nosurf", "param"):
        f = {"approx": "approx_ctdev.py", "perf": "perf_ctdev.py",
             "perf_nosurf": "perf_ctdev_nosurf.py", "param": "param_ctdev.py"}[stage]
        return [drv(f, "run", n)]
    if stage == "surface_cost":               # counts, not timings: always 5 repeats
        return [drv("surface_cost.py", "run", "5")]
    if stage == "conditioning":               # short runs: always 5 repeats
        return [drv("conditioning.py", "run", "5")]
    if stage == "after_ignition":             # uses the conditioning stage's ignition times
        return [drv("conditioning.py", "after", "5")]
    if stage == "connector":
        return [([sys.executable, "-c",
                  f"import connector; connector.run_production({NRUNS})"], dict(os.environ))]
    if stage in ("egr_butane", "egr_isooctane", "egr_decane"):
        return [egr([(PROXY_STAGES, ALL_LEVELS, NRUNS)], PROXIES[stage[4:]])]
    if stage == "egr_md_first":
        return [egr(md_plan(True))]
    if stage == "egr_md_repeats":
        return [egr(md_plan(False))]
    if stage == "sweep":
        return [drv("biodiesel_egr.py", "sweep")]
    if stage == "lightoff_precon":
        return [lightoff("egr20_full", "0.20", "precon"), lightoff("egr0_full", "0.0", "precon")]
    if stage == "lightoff_dense":
        return [lightoff("egr20_mass", "0.20", "mass")]
    raise SystemExit(f"unknown stage {stage}")


def monitor(stop):
    """Log load and CPU steal each minute, as evidence the machine was quiet."""
    if not sys.platform.startswith("linux"):
        return
    prev = None
    with open(os.path.join(LOGS, "machine.csv"), "a", buffering=1) as f:
        while not stop.wait(60):
            cpu = [int(x) for x in open("/proc/stat").readline().split()[1:9]]
            if prev:
                d = [a - b for a, b in zip(cpu, prev)]
                f.write(f"{time.strftime('%F %T')},{os.getloadavg()[0]:.2f},"
                        f"{100 * d[7] / max(sum(d), 1):.2f}\n")
            prev = cpu


def done_file(stage):
    return os.path.join(LOGS, stage + ".done")


def signature(stage):
    """Settings that decide how much work a stage is; raising one reopens it."""
    if stage.startswith("egr_md"):
        return f"{stage} N<={MD_MAX_N} reps={MD_REPS} nruns={NRUNS}"
    if stage.startswith("lightoff") or stage in ("sweep", "surface_cost", "conditioning",
                                                 "after_ignition"):
        return stage
    return f"{stage} nruns={NRUNS}"


def is_done(stage):
    try:
        return open(done_file(stage)).read().strip() == signature(stage)
    except OSError:
        return False


def hours_used():
    try:
        return float(open(os.path.join(LOGS, "hours_used")).read())
    except (OSError, ValueError):
        return 0.0


def add_hours(h):
    path, total = os.path.join(LOGS, "hours_used"), hours_used() + h
    with open(path + ".tmp", "w") as f:
        f.write(f"{total:.4f}\n")
    os.replace(path + ".tmp", path)


class OutOfTime(Exception):
    pass


def call(cmd, env, out):
    """Run one driver, charging its time against SC_MAX_HOURS as it goes so a
    reboot does not reset the count, and stopping it (and its children) at the cap."""
    p = subprocess.Popen(cmd, cwd=WORK, env=env, stdout=out, stderr=subprocess.STDOUT,
                         start_new_session=True)
    last = time.time()
    while True:
        try:
            rc = p.wait(timeout=15)
        except subprocess.TimeoutExpired:
            rc = None
        now = time.time()
        add_hours((now - last) / 3600)
        last = now
        if rc is not None:
            return rc
        if MAX_HOURS and hours_used() >= MAX_HOURS:
            os.killpg(p.pid, signal.SIGKILL)
            p.wait()
            raise OutOfTime


def run_stage(stage):
    log = os.path.join(LOGS, stage + ".log")
    t0 = time.time()
    ok = True
    with open(log, "a") as f:
        f.write(f"\n##### attempt {time.strftime('%F %T')}\n")
        f.flush()
        start = f.tell()
        for item in commands(stage):
            if item is None:
                continue                      # already complete
            cmd, env = item
            rc = call(cmd, env, f)
            ok = ok and rc == 0
    with open(log) as f:
        f.seek(start)
        text = f.read()
    # drivers log a failed cell and carry on, so exit status alone is not enough
    bad = [l.strip()[:200] for l in text.splitlines()
           if "FAILED" in l or "MEMORY-CAPPED" in l or "Traceback" in l]
    ok = ok and not bad
    if ok:
        open(done_file(stage), "w").write(signature(stage) + "\n")
    return ok, (time.time() - t0) / 3600, bad


def run():
    os.makedirs(LOGS, exist_ok=True)
    os.makedirs(os.path.join(WORK, "figures"), exist_ok=True)
    os.makedirs(os.path.join(WORK, "biodiesel_egr_data"), exist_ok=True)
    stop = threading.Event()
    threading.Thread(target=monitor, args=(stop,), daemon=True).start()
    failures = 0
    for stage, _ in STAGES:
        if stage in SKIP or is_done(stage):
            print(f"[{stage}] {'skipped by SC_SKIP' if stage in SKIP else 'already done'}")
            continue
        print(f"[{time.strftime('%F %T')}] {stage} started")
        try:
            if MAX_HOURS and hours_used() >= MAX_HOURS:
                raise OutOfTime
            ok, hours, bad = run_stage(stage)
        except OutOfTime:
            print(f"[{time.strftime('%F %T')}] STOPPED at the {MAX_HOURS:g} h cap during {stage}; "
                  "raise SC_MAX_HOURS to continue")
            stop.set()
            return 3
        failures += not ok
        print(f"[{time.strftime('%F %T')}] {stage} {'ok' if ok else 'INCOMPLETE'} ({hours:.2f} h)")
        for line in bad[:10]:
            print("    ", line)
    stop.set()
    print(f"campaign finished; stages needing attention: {failures}")
    return int(failures > 0)


def smoke():
    """Exercise each solver path, and time the dense baseline against the Mac.
    Everything it writes is a valid first repeat, so no work is wasted."""
    os.makedirs(LOGS, exist_ok=True)
    env = dict(os.environ)
    steps = [("ordinary problem (both solvers)",
              [sys.executable, "-c", "import perf_ctdev as p; "
               "m=[x for x in p.MODELS if x[0]=='Hydrogen']; assert m; p.run(1, models=m)"], env),
             ("small reactor network, all levels", *egr([([1], ALL_LEVELS, 1)], PROXIES["butane"])),
             ("large reactor network, N=1", *egr([([1], ["mass", "exclude"], 1)]))]
    ok = True
    for name, cmd, e in steps:
        t0 = time.time()
        r = subprocess.run(cmd, cwd=WORK, env=e, capture_output=True, text=True)
        good = r.returncode == 0 and "FAILED" not in r.stdout and "MEMORY-CAPPED" not in r.stdout
        ok = ok and good
        print(f"{'ok  ' if good else 'FAIL'} {name} ({time.time() - t0:.0f} s)")
        if not good:
            print(r.stdout[-1500:], r.stderr[-1500:])
    speed(ok)
    return int(not ok)


def speed(ok):
    import ruamel.yaml
    yaml = ruamel.yaml.YAML(typ="safe")
    d = os.path.join(WORK, "connector_egr_data")
    times = []
    for fn in os.listdir(d) if ok else []:
        if "n1-" in fn and "-mass-" in fn and fn.endswith(".yaml"):
            for probs in yaml.load(open(os.path.join(d, fn))).values():
                times += [e["runtime"] for e in probs.values() if "runtime" in e]
    if times:
        ratio = sum(times) / len(times) / 106.0
        fixed = DENSE_WALL_H
        hours = sum(h for s, h in STAGES if s not in SKIP and s != "lightoff_dense") * ratio
        hours += 0 if "lightoff_dense" in SKIP else fixed
        print(f"\ndense solve takes {ratio:.2f}x the Mac's time -> roughly {hours:.0f} h "
              f"({hours / 24:.1f} days) for the whole campaign"
              + (f"; it will stop at the {MAX_HOURS:g} h cap" if 0 < MAX_HOURS < hours else ""))


def status():
    print(f"{hours_used():.1f} h used" + (f" of {MAX_HOURS:g}" if MAX_HOURS else ""))
    for stage, _ in STAGES:
        log = os.path.join(LOGS, stage + ".log")
        state = ("skipped" if stage in SKIP else "done" if is_done(stage)
                 else "started" if os.path.exists(log) else "waiting")
        last = ""
        if state == "started":
            lines = [l for l in open(log).read().splitlines() if l.strip()]
            last = lines[-1][:110] if lines else ""
        print(f"{stage:17} {state:8} {last}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "run":
        sys.exit(run())
    elif cmd == "smoke":
        sys.exit(smoke())
    elif cmd == "status":
        status()
    elif cmd == "plan":
        for s, h in STAGES:
            print(f"{s:17} {h:6.1f} h{'   (skipped)' if s in SKIP else ''}")
        print(f"{'total':17} {sum(h for s, h in STAGES if s not in SKIP):6.1f} h at Mac speed")
    elif cmd == "_egr":
        egr_child(json.loads(sys.argv[2]))
    else:
        print(__doc__)
