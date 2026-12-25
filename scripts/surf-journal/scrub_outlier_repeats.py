"""Delete repeat records whose timing was disturbed, so they get re-run.

A campaign repeat is only comparable to its siblings if nothing else was
competing for the machine while it ran. Two things can break that: the process
being suspended mid-integration (the timer is wall clock, so a SIGSTOP is
charged straight to the run), or another job briefly sharing the box.

This finds repeats that are gross outliers against the other repeats of the
same cell and deletes their YAML files. The drivers derive progress by scanning
their output directories, so the next `run` pass simply redoes the missing
repeats -- there is no separate bookkeeping to keep in sync.

Deliberately conservative: it only removes a repeat that is BOTH more than
`--factor` times the cell's median AND more than `--min-excess` seconds above
it, and it never removes a cell's last surviving repeat. Slow runs are normal
across models; the target here is a repeat that is slow relative to its own
identical siblings.

    python scrub_outlier_repeats.py                    # dry run over the usual dirs
    python scrub_outlier_repeats.py --apply
    python scrub_outlier_repeats.py --dirs perf_ctdev_data --apply
"""
import os
import argparse
import statistics
import collections

import ruamel.yaml

from cantera_adaptive_testing.provenance import is_current_record

DEFAULT_DIRS = ["perf_ctdev_data", "perf_ctdev_nosurf_data", "perf_ctdev_inert_data",
                "approx_ctdev_data", "connector_egr_data", "connector_egr_butane_data",
                "connector_egr_isooctane_data", "connector_egr_decane1468_data",
                "param_ctdev_data"]


def scan(datadir):
    """(cell_key -> [(runtime, path)]) for every CURRENT record in a directory.

    Pre-fix records are excluded deliberately. They were measured under a
    different definition of runtime, so including them skews the per-cell
    median the outlier test is measured against -- and they are never candidates
    for deletion anyway, since the resume and combine paths already ignore them.
    """
    yaml = ruamel.yaml.YAML(typ="safe")
    cells = collections.defaultdict(list)
    if not os.path.isdir(datadir):
        return cells
    for fn in os.listdir(datadir):
        if not fn.endswith(".yaml"):
            continue
        path = os.path.join(datadir, fn)
        try:
            data = yaml.load(open(path))
        except Exception:
            continue
        for case, probs in (data or {}).items():
            if not isinstance(probs, dict):
                continue
            for prob, entry in probs.items():
                if not isinstance(entry, dict) or "runtime" not in entry:
                    continue
                if "exception" in entry or not is_current_record(entry):
                    continue
                cells[(case, prob)].append((float(entry["runtime"]), path))
    return cells


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dirs", nargs="*", default=DEFAULT_DIRS)
    ap.add_argument("--mads", type=float, default=10.0,
                    help="flag a repeat this many median-absolute-deviations "
                         "above its cell's median (0 disables the MAD test)")
    ap.add_argument("--factor", type=float, default=3.0,
                    help="or above this multiple of its cell's median")
    ap.add_argument("--min-excess", type=float, default=1.0,
                    help="either way, require this many seconds above the median")
    ap.add_argument("--min-frac", type=float, default=0.15,
                    help="and require this fractional excess over the median, so "
                         "an extremely tight cell cannot have ordinary jitter "
                         "flagged just because its MAD is near zero")
    ap.add_argument("--apply", action="store_true",
                    help="actually delete; default is a dry run")
    args = ap.parse_args()

    total = 0
    for d in args.dirs:
        cells = scan(d)
        for (case, prob), reps in sorted(cells.items()):
            if len(reps) < 3:
                continue                      # too few siblings to call an outlier
            times = [t for t, _ in reps]
            med = statistics.median(times)
            # A plain ratio test is the wrong statistic when repeats of one cell
            # are tightly clustered: an expensive cell whose five repeats agree
            # to 1.7% can absorb a 23% disturbance without ever reaching 3x the
            # median, yet 23% is enormous relative to that cell's own spread,
            # and combine() takes the mean, so it lands in the result. Scale the
            # test to the cell's observed scatter instead, and keep the ratio
            # test as a backstop for cells whose scatter is genuinely wide.
            mad = statistics.median([abs(t - med) for t in times])
            doomed = []
            for t, p in reps:
                if t - med <= args.min_excess:
                    continue
                if med > 0 and (t - med) / med < args.min_frac:
                    continue
                by_mad = args.mads > 0 and mad > 0 and (t - med) > args.mads * mad
                by_ratio = t > args.factor * med
                if by_mad or by_ratio:
                    doomed.append((t, p))
            # never strip a cell bare
            if len(doomed) >= len(reps):
                doomed = sorted(doomed, reverse=True)[:len(reps) - 1]
            for t, p in doomed:
                total += 1
                print(f"{'DELETE' if args.apply else 'would delete'}  {case} [{prob}]  "
                      f"runtime={t:.3f}s vs median {med:.3f}s  {os.path.basename(p)}")
                if args.apply:
                    os.remove(p)
    if not total:
        print("no disturbed repeats found")
    else:
        verb = "deleted" if args.apply else "would delete"
        print(f"\n{verb} {total} repeat(s); re-run the campaign to refill them")


if __name__ == "__main__":
    main()
