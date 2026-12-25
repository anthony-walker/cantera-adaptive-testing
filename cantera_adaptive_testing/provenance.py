"""Tell corrected result records apart from pre-fix ones.

Every campaign driver in scripts/surf-journal resumes by scanning its own output
directory and counting the runs it already has. That is the right design -- the
files are the single source of truth -- but it has a sharp edge after a change
to what "runtime" means: a resumed campaign would keep the old records, add new
ones beside them, and average the two into a single number without anything in
the data showing that had happened.

The 2026-08-17 reviewer fixes changed exactly that. Before them a record's
"runtime" covered the whole problem function, so it also contained ct.Solution
construction (an O(N^2) transport fit -- 15.7 s on the 1389 species gasoline
surrogate, and present in only 8 of the 15 campaign mechanisms) and network
setup, and it was measured with an unpinned BLAS that made the dense baseline
about a third faster than a single-threaded one. Old and new records are not
comparable and must not be pooled.

Rather than stamp a version and rely on remembering to bump it, this keys off
the fields the corrected writer emits and the old one could not: ModelBase now
always records "setup_time" and "threading" next to "runtime".
"""

#: fields ModelBase.problem writes only in the corrected code path
_REQUIRED_FIELDS = ("setup_time", "threading")

#: per-run timings that a combine() must average over repeats rather than
#: inherit from whichever file happened to seed the entry
AVERAGED_FIELDS = ("runtime", "setup_time", "total_time")


def is_current_record(entry):
    """True if `entry` (one problem's dict from a run YAML) is post-fix.

    Failed runs carry an "exception" instead of a runtime and are not current
    by this test either, which is what callers want: they should not count
    toward a completed-repeat total.
    """
    if not isinstance(entry, dict):
        return False
    return all(f in entry for f in _REQUIRED_FIELDS)


def count_stale(data):
    """How many problem records in one loaded YAML predate the fixes.

    Used by the drivers' status output so "0 done" is explained rather than
    just alarming.
    """
    stale = 0
    for probs in (data or {}).values():
        if not isinstance(probs, dict):
            continue
        for entry in probs.values():
            if isinstance(entry, dict) and "exception" not in entry \
                    and not is_current_record(entry):
                stale += 1
    return stale
