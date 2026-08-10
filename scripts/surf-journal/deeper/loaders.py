"""Shared data access for the deeper analysis package.

Paths resolve relative to scripts/surf-journal (the directory containing this
package), so modules work regardless of the caller's cwd. YAML aggregates are
flattened and cached as JSON under analysis-out/cache/ because ruamel's pure
Python safe loader is slow on the multi-megabyte files; cache writes are
atomic (temp file + os.replace) so concurrent processes cannot corrupt them.
The 'config' block of each YAML record is dropped from the cache — reload the
YAML directly in the rare case it is needed.
"""
import csv
import json
import os
import re
import sqlite3
import tempfile

import numpy as np
from ruamel.yaml import YAML

SURF_JOURNAL_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(SURF_JOURNAL_DIR, "analysis-out")
CACHE_DIR = os.path.join(OUT_DIR, "cache")
FIG_DIR = os.path.join(SURF_JOURNAL_DIR, "figures")

# Longest names first so suffix matching is unambiguous.
PROBLEMS = (
    "network_combustor_exhaust",
    "network_afterburner",
    "well_stirred_reactor",
    "plug_flow_reactor",
    "n_reactors",
)
VARIANT_TOKENS = {"etb", "efo", "ntb", "nfo", "efd", "ewl", "ecd", "epd", "rep"}
METADATA_TABLES = {"EXCEPTIONS", "PERFORMANCE", "THERMO_DATA"}
THR_RE = re.compile(r"^\d+e[mp]\d+$")


def ensure_dirs():
    for d in (OUT_DIR, CACHE_DIR, FIG_DIR):
        os.makedirs(d, exist_ok=True)


def data_path(name):
    return os.path.join(SURF_JOURNAL_DIR, name)


def thr_tag_to_float(tag):
    """'1em04' -> 1e-4, '0ep00' -> 0.0, None/'mass'/unparseable -> None."""
    if not tag:
        return None
    m = THR_RE.match(tag)
    if not m:
        return None
    mant, sign, exp = re.match(r"^(\d+)e([mp])(\d+)$", tag).groups()
    return float(mant) * 10.0 ** ((-1 if sign == "m" else 1) * int(exp))


def parse_table_name(name):
    """Classify a sqlite table name like A1_1em04_etb_efo_well_stirred_reactor.

    Returns dict(table, model, problem, mass, thr_tag, threshold, variants)
    or None for metadata/unrecognized tables.
    """
    if name in METADATA_TABLES or name.startswith("sqlite_"):
        return None
    problem = None
    for p in PROBLEMS:
        if name.endswith("_" + p):
            problem = p
            stem = name[: -(len(p) + 1)]
            break
    if problem is None:
        return None
    tokens = stem.split("_")
    model, rest = tokens[0], tokens[1:]
    mass = "mass" in rest
    thr_tag = None
    variants = []
    for tk in rest:
        if tk == "mass":
            continue
        if THR_RE.match(tk):
            thr_tag = tk
        else:
            variants.append(tk)
    return dict(
        table=name,
        model=model,
        problem=problem,
        mass=mass,
        thr_tag=thr_tag,
        threshold=thr_tag_to_float(thr_tag),
        variants=tuple(sorted(variants)),
    )


def list_run_tables(db_path):
    con = sqlite3.connect(db_path)
    try:
        names = [r[0] for r in con.execute(
            "SELECT name FROM sqlite_master WHERE type='table'")]
    finally:
        con.close()
    return [n for n in names if parse_table_name(n)]


def load_run(db_path, table):
    """Load one per-step run table as a dict of float arrays keyed by column.

    Drops the id=0 pre-initialization artifact row. Invariant violations are
    recorded as strings in the '_warnings' list entry rather than raised:
    counters are cumulative CVODES totals, steps/time must be nondecreasing,
    row count should equal max(steps)+1 (one record per step),
    jt_vec_prod_evals should equal lin_iters for preconditioned runs, and
    direct ("mass") runs should report lin_iters == 0.
    """
    con = sqlite3.connect(db_path)
    try:
        cur = con.execute('SELECT * FROM "%s" ORDER BY id' % table)
        cols = [d[0] for d in cur.description]
        rows = cur.fetchall()
    finally:
        con.close()
    warnings = []
    data = {}
    for i, c in enumerate(cols):
        data[c] = np.array(
            [np.nan if r[i] is None else float(r[i]) for r in rows], dtype=float)
    nrows = len(rows)
    if "steps" in data and nrows and nrows != int(np.nanmax(data["steps"])) + 1:
        warnings.append(
            "row count %d != max(steps)+1 = %d (record_steps != 1?)"
            % (nrows, int(np.nanmax(data["steps"])) + 1))
    if "id" in data:
        keep = data["id"] != 0
        if (~keep).sum() != 1:
            warnings.append("expected exactly one id=0 artifact row, found %d"
                            % int((~keep).sum()))
        data = {c: v[keep] for c, v in data.items()}
    for c in ("steps", "time"):
        if c in data and np.any(np.diff(data[c]) < 0):
            warnings.append("%s not monotone nondecreasing" % c)
    preconditioned = "condition" in data
    if preconditioned and "jt_vec_prod_evals" in data and "lin_iters" in data:
        if data["lin_iters"].size and \
                data["jt_vec_prod_evals"][-1] != data["lin_iters"][-1]:
            warnings.append("jt_vec_prod_evals != lin_iters at final record")
    if not preconditioned and "lin_iters" in data and data["lin_iters"].size:
        if data["lin_iters"][-1] != 0:
            warnings.append("mass run reports nonzero lin_iters")
    data["_warnings"] = warnings
    return data


def pair_precond_mass(db_path):
    """Pair preconditioned tables with their direct-solver twins.

    Returns {(model, problem, thr_tag, variants): {'prec': info, 'mass': info}}.
    Mass twins are matched on (model, problem, variants) exactly when possible
    (jth.db style, mass tables carry the variant tokens) and fall back to any
    mass table for (model, problem) (jet.db style, mass tables carry none).
    """
    infos = [parse_table_name(t) for t in list_run_tables(db_path)]
    infos = [i for i in infos if i]
    mass_exact = {(i["model"], i["problem"], i["variants"]): i
                  for i in infos if i["mass"]}
    mass_any = {}
    for i in infos:
        if i["mass"]:
            mass_any.setdefault((i["model"], i["problem"]), i)
    pairs = {}
    for i in infos:
        if i["mass"]:
            continue
        m = mass_exact.get((i["model"], i["problem"], i["variants"])) \
            or mass_any.get((i["model"], i["problem"]))
        if m:
            pairs[(i["model"], i["problem"], i["thr_tag"], i["variants"])] = \
                {"prec": i, "mass": m}
    return pairs


def _to_float_keep(v):
    """Cast stringified numerics to float; booleans to 1.0/0.0; else keep."""
    if isinstance(v, bool):
        return 1.0 if v else 0.0
    if isinstance(v, (int, float)):
        return float(v)
    s = str(v).strip()
    if s.lower() == "true":
        return 1.0
    if s.lower() == "false":
        return 0.0
    try:
        return float(s)
    except ValueError:
        return v


def parse_key_tokens(key):
    """Classify the '-'-separated tokens of a YAML run key.

    Handles e.g. 'Hydrogen-PlatinumLarge-0ep00', 'A1-mass', 'A1-1em04-etb-efo',
    'GRI-0ep00-series-5', 'C1-1em04-0.5-900'. First token is the model; an
    unrecognized non-numeric token becomes the surface name (first occurrence)
    or a variant (subsequent ones); numeric tokens accumulate in 'numbers'
    (reactor count N for series/parallel keys, phi and T for jpt keys).
    """
    tokens = key.split("-")
    out = dict(model=tokens[0], surface=None, thr_tag=None, threshold=None,
               mass=False, config=None, numbers=[])
    variants = []
    for tk in tokens[1:]:
        if tk == "mass":
            out["mass"] = True
        elif THR_RE.match(tk):
            out["thr_tag"] = tk
            out["threshold"] = thr_tag_to_float(tk)
        elif tk in VARIANT_TOKENS:
            variants.append(tk)
        elif tk in ("series", "parallel"):
            out["config"] = tk
        else:
            try:
                out["numbers"].append(float(tk))
            except ValueError:
                if out["surface"] is None:
                    out["surface"] = tk
                else:
                    variants.append(tk)
    out["variants"] = tuple(sorted(variants))
    return out


def load_yaml_flat(yml_path):
    """Flatten a merged results YAML into a list of per-(key, problem) records.

    Each record: source, key, problem, runtime, endtime, nruns, thermo{...},
    numerical{...} (both float-cast where parseable), plus the parse_key_tokens
    fields. Cached as JSON (atomic write); cache hit requires the cache to be
    newer than the YAML. Note 'variants' and 'numbers' come back from the JSON
    cache as lists — convert as needed.
    """
    yml_path = os.path.abspath(yml_path)
    ensure_dirs()
    cache = os.path.join(CACHE_DIR, os.path.basename(yml_path) + ".json")
    if os.path.exists(cache) and \
            os.path.getmtime(cache) >= os.path.getmtime(yml_path):
        with open(cache) as f:
            return json.load(f)
    yaml = YAML(typ="safe")
    with open(yml_path) as f:
        data = yaml.load(f)
    records = []
    for key, problems in (data or {}).items():
        if not isinstance(problems, dict):
            continue
        for problem, rec in problems.items():
            if not isinstance(rec, dict):
                continue
            out = dict(
                source=os.path.basename(yml_path),
                key=key,
                problem=problem,
                runtime=_to_float_keep(rec.get("runtime")),
                endtime=_to_float_keep(rec.get("endtime")),
                nruns=_to_float_keep(rec.get("nruns")),
                thermo={k: _to_float_keep(v)
                        for k, v in (rec.get("thermo") or {}).items()},
                numerical={k: _to_float_keep(v)
                           for k, v in (rec.get("numerical") or {}).items()},
            )
            out.update(parse_key_tokens(key))
            records.append(out)
    tmp = tempfile.NamedTemporaryFile(
        "w", dir=CACHE_DIR, delete=False, suffix=".tmp")
    try:
        json.dump(records, tmp)
        tmp.close()
        os.replace(tmp.name, cache)
    except BaseException:
        tmp.close()
        os.unlink(tmp.name)
        raise
    return records


def _num(rec, key):
    v = rec["numerical"].get(key)
    return v if isinstance(v, float) else None


def pair_yaml_baselines(records):
    """Pair preconditioned records with mass baselines within one source YAML.

    Group key: (source, model, surface, problem, config, numbers). Encodes the
    verified pairing rule — e.g. network baselines live in nab.yaml, not
    performance.yaml, so cross-file pairing is never attempted. Variant tokens
    are deliberately excluded from the key: jet.yaml pairs A1-0ep00-etb etc.
    against the single A1-mass baseline.

    Returns list of dicts: prec, mass, speedup (= runtime_mass/runtime_prec),
    steps_ratio_pm (= steps_prec/steps_mass, the paper's ratio), and
    cost_per_step_ratio (= speedup * steps_ratio_pm), so
    speedup == cost_per_step_ratio / steps_ratio_pm.
    """
    def group(r):
        return (r["source"], r["model"], r.get("surface"), r["problem"],
                r.get("config"), tuple(r["numbers"]))

    baselines = {group(r): r for r in records if r["mass"]}
    pairs = []
    for r in records:
        if r["mass"]:
            continue
        b = baselines.get(group(r))
        if not b:
            continue
        rt_p, rt_m = r.get("runtime"), b.get("runtime")
        speedup = (rt_m / rt_p) if (
            isinstance(rt_p, float) and isinstance(rt_m, float) and rt_p > 0
        ) else None
        st_p, st_m = _num(r, "steps"), _num(b, "steps")
        steps_ratio = (st_p / st_m) if (st_p and st_m) else None
        pairs.append(dict(
            prec=r,
            mass=b,
            speedup=speedup,
            steps_ratio_pm=steps_ratio,
            cost_per_step_ratio=(speedup * steps_ratio)
            if (speedup is not None and steps_ratio is not None) else None,
        ))
    return pairs


def write_csv(path, rows, fieldnames=None):
    """Write a list of dicts to CSV (extra keys ignored, missing left blank)."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    if not rows:
        with open(path, "w", newline="") as f:
            f.write("")
        return
    if fieldnames is None:
        fieldnames = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
