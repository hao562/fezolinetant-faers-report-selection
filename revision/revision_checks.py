#!/usr/bin/env python3
"""Report-level post-review analyses. Only aggregate statistics are written."""
import argparse
import csv
import gzip
import json
import math
import platform
import sqlite3
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

SEED, DRAWS = 20261217, 1000
START, END, ALERT = 20230512, 20260630, 20240912
FIRST, SECOND, THIRD, FOURTH, PASS = range(5)
LABELS = ("not_observed", "exposed_lt_3", "ROR_le_1", "lower_limit_le_1", "retained")


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def save(path, rows):
    with path.open("x", encoding="utf-8", newline="") as out:
        w = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def connect(file):
    # Use a completed, checkpointed SQLite database. Never create journal files.
    wal = file.with_name(file.name + "-wal")
    require(not wal.exists() or wal.stat().st_size == 0, "Checkpoint the input first")
    return sqlite3.connect(file.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)


def date_numbers(column):
    raw = column.to_pandas().astype("string").fillna("").str.strip().str.replace(
        r"\.0$", "", regex=True)
    numbers = pd.to_numeric(raw.where(raw.str.fullmatch("[0-9]{8}")), errors="coerce")
    # Validate the distinct YYYYMMDD strings against the calendar.
    dates = numbers.fillna(-1).to_numpy(dtype=np.int32)
    u, ix = np.unique(dates, return_inverse=True)
    parsed = pd.to_datetime(u.astype(str), format="%Y%m%d", errors="coerce")
    dates[parsed.isna()[ix]] = -1
    dates[raw.eq("").to_numpy(dtype=bool)] = 0
    return dates


def load_flags(conn, demo):
    # Each report occurs once, irrespective of how many reactions it carries.
    query = """SELECT primaryid, has_psss, init_in, fda_in, has_vms
               FROM report_flags WHERE female=1 AND (has_psss=1 OR has_target=0)
               AND (init_in=1 OR fda_in=1)"""
    flags = np.fromiter(conn.execute(query), dtype=[("id", "i8"), ("exposed", "?"),
                        ("s0", "?"), ("s5", "?"), ("vms", "?")])
    flags = flags[np.argsort(flags["id"])]
    ids = flags["id"].copy()
    require(np.all(ids[1:] > ids[:-1]), "Non-unique numeric report ID")
    dates = np.full((2, ids.size), -2, dtype=np.int32)
    columns = ["PRIMARYID", "INIT_FDA_DT", "FDA_DT"]
    for batch in pq.ParquetFile(demo).iter_batches(batch_size=250000, columns=columns):
        key = batch.column(0).cast(pa.int64()).to_numpy()
        ix = np.minimum(np.searchsorted(ids, key), len(ids) - 1)
        keep = ids[ix] == key
        ix = ix[keep]
        require((dates[0, ix] == -2).all() and len(np.unique(ix)) == len(ix),
                "Repeated date record")
        for j in (0, 1):
            dates[j, ix] = date_numbers(batch.column(j + 1).filter(pa.array(keep)))
    require(np.all(dates != -2), "Missing demographic records")
    initial, version = dates
    for field, vals in zip(("s0", "s5"), dates):
        require(np.array_equal(flags[field], (vals >= START) & (vals <= END)),
                "Date mismatch: " + field)
    return flags, initial, version


def date_audit(flags, initial, version):
    rows = []
    for kind, group in [("Exposed", flags["exposed"]), ("Comparator", ~flags["exposed"])]:
        count = lambda x: int(np.count_nonzero(group & x))
        s0, s5 = flags["s0"], flags["s5"]
        early = s0 & (initial < ALERT)
        row = dict(group=kind, S0=count(s0), S5=count(s5), shared=count(s0 & s5),
                   S0_only=count(s0 & ~s5), S5_only=count(s5 & ~s0))
        for label, selection, date in [("S5_only_initial", s5 & ~s0, initial),
                                        ("S0_only_version", s0 & ~s5, version)]:
            parts = {label+"_before_start": count(selection & (date > 0) & (date < START)),
                     label+"_missing": count(selection & (date == 0)),
                     label+"_invalid": count(selection & (date < 0)),
                     label+"_after_end": count(selection & (date > END))}
            require(sum(parts.values()) == count(selection), "Unclassified date")
            row.update(parts)
        row.update(early_initial=count(early),
                   early_version_before_alert=count(early & (version > 0) & (version < ALERT)),
                   early_version_on_or_after_alert=count(early & (version >= ALERT)),
                   early_version_missing_or_invalid=count(early & (version <= 0)))
        rows.append(row)
    require([(r["S0"], r["S5"]) for r in rows] in ([(1817, 1817), (2020921, 2164838)], [(1814, 1814), (2012841, 2155690)]),
            "Unexpected S0/S5 denominators")
    return rows


def reference_matrix(path):
    # All post-review report sets are subsets of S0. Every PT in any of them
    # must already have a name and a classification in the frozen PT file.
    records = {"S0": {}, "S4": {}}
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            k, name = row["specification_id"], row["pt_name"]
            if k in records and int(row["pt_in_specification_universe"]):
                require(name not in records[k], "Duplicate PT")
                records[k][name] = (int(row["a_exposed_with_pt"]), int(row["c_comparator_with_pt"]),
                                    row["analysis_stratum"] == "clinical_ae", int(row["signal"]))
    names = sorted(records["S0"])
    require((len(names), len(records["S4"])) in ((16880,1790), (16871,1787)) and
            set(records["S4"]).issubset(names), "Unexpected PT universe")
    primary = np.array([records["S0"][name][2] for name in names])
    return names, primary, records


def index_reactions(conn, flags, names):
    # Compress the complete report-to-PT mapping. The numeric sorting is
    # essential for reproducing the draws independent of database row order.
    num = {name: j for j, name in enumerate(names)}
    query = """SELECT r.primaryid, r.pt_name FROM report_flags AS f
               CROSS JOIN report_pt AS r ON r.primaryid=f.primaryid
               WHERE f.female=1 AND f.init_in=1 AND (f.has_psss=1 OR f.has_target=0)"""
    rows = np.fromiter(((int(i), num[t]) for i, t in conn.execute(query)),
                       dtype=[("id", "i8"), ("pt", "i4")])
    require(rows.size >= len(flags), "Unexpected number of S0 report-PT pairs")
    order = np.argsort(rows["id"], kind="stable")
    report_ids, sizes = np.unique(rows["id"][order], return_counts=True)
    require(np.array_equal(report_ids, flags["id"]), "Non-matching S0 report IDs")
    offsets = np.concatenate(([0], np.cumsum(sizes)))
    pts = rows["pt"][order]
    # Verify uniqueness even if the portable input lacks a composite primary key.
    adjacent = pts[1:] == pts[:-1]
    adjacent[offsets[1:-1] - 1] = False
    require(not np.any(adjacent), "Repeated PT within report")
    return offsets, pts


def aggregate(index, selected, n):
    offsets, pts = index
    starts = offsets[selected]
    lengths = offsets[selected + 1] - starts
    # Expand each chosen row into all of its PT indices.
    shifts = starts - (np.cumsum(lengths) - lengths)
    loc = np.arange(lengths.sum()) + np.repeat(shifts, lengths)
    return np.bincount(pts[loc], minlength=n)


def screen(a, c, ne, nc):
    b, d = ne - a, nc - c
    seen = (a + c) > 0
    require(np.all(b >= 0) and np.all(d >= 0), "Invalid report counts")
    correction = ((a == 0) | (b == 0) | (c == 0) | (d == 0)) & seen
    aa, bb, cc, dd = (x[seen] + 0.5 * correction[seen] for x in (a, b, c, d))
    ror, lower, upper = (np.full(len(a), np.nan) for _ in range(3))
    ror[seen] = aa * dd / (bb * cc)
    width = 1.96 * np.sqrt(1/aa + 1/bb + 1/cc + 1/dd)
    lower[seen] = np.exp(np.log(ror[seen]) - width)
    upper[seen] = np.exp(np.log(ror[seen]) + width)
    state = np.select([~seen, a < 3, ror <= 1, lower <= 1],
                      [FIRST, SECOND, THIRD, FOURTH], default=PASS)
    require(np.array_equal(state == PASS, (a >= 3) & (lower > 1)), "Screen mismatch")
    return state, ror, lower, upper, correction


def comparison(primary, ref, alt):
    x, y = primary & (ref == PASS), primary & (alt == PASS)
    lost, added = x & ~y, y & ~x
    n, shared, union = [int(np.sum(v)) for v in (y, x & y, x | y)]
    row = dict(list_size=n, shared=shared, union=union, lost=int(lost.sum()),
               added=int(added.sum()), jaccard=shared / union)
    require((shared + row["lost"] == int(x.sum()) and shared + row["added"] == n and
             union == int(x.sum()) + row["added"] == n + row["lost"]), "List identity failure")
    for key, subset, other in [("lost", lost, alt), ("added", added, ref)]:
        for i in range(PASS):
            row[key + "_" + LABELS[i]] = int(np.count_nonzero(other[subset] == i))
    return row


def observed_sets(flags, initial, index, names, primary, archived):
    summaries, early_table = [], []
    for key, keep in [("S0", flags["s0"]), ("S4", flags["vms"]),
                      ("Early", initial < ALERT)]:
        exp, comp = (np.flatnonzero(keep & g) for g in (flags["exposed"], ~flags["exposed"]))
        ne, nc = len(exp), len(comp)
        a, c = (aggregate(index, g, len(names)) for g in (exp, comp))
        state, ror, lo, hi, corr = screen(a, c, ne, nc)
        if key == "S0":
            ref, groups = state, (exp, comp)
        if key in archived:
            check = {names[j]: (a[j], c[j], primary[j], int(state[j] == PASS))
                     for j in np.flatnonzero(state != FIRST)}
            require(check == archived[key], "Archived PT mismatch: " + key)
        summary = dict(selection=key, exposed=ne, comparator=nc, observed=int((a+c > 0).sum()),
                       all_ge_3=int((a >= 3).sum()), all_pass=int((state == PASS).sum()),
                       primary_ge_3=int(((a >= 3) & primary).sum()))
        summary.update(comparison(primary, ref, state))
        summaries.append(summary)
        print(summary, flush=True)
        if key == "Early":
            for j, name in enumerate(names):
                # Include both unobserved and observed PTs in the S0 universe.
                both = state[j] != FIRST
                early_table.append(dict(pt_name=name, primary_scope=int(primary[j]), a=a[j],
                    b=ne-a[j], c=c[j], d=nc-c[j], corrected=int(corr[j]) if both else "",
                    ROR=ror[j] if both else "", lower95=lo[j] if both else "",
                    upper95=hi[j] if both else "", early_state=LABELS[state[j]],
                    S0_state=LABELS[ref[j]], early_in_list=int(primary[j] and state[j] == PASS),
                    S0_in_list=int(primary[j] and ref[j] == PASS)))
    r = summaries[1]
    require((r["exposed"], r["comparator"], r["list_size"], r["shared"], r["union"]) in
            ((916, 3526, 16, 9, 32), (914, 3490, 16, 10, 32)), "S4 does not match archived results")
    return summaries, early_table, ref, groups


def check_draw(index, samples, names, state, a, c):
    E, C = map(len, samples)
    # Independently reconstruct all selected counts and ordered failure
    # conditions using scalar operations on the same fixed report indices.
    offsets, pts = index
    x, y = [], []
    for chosen, original in zip(samples, (a, c)):
        values = [0] * len(names)
        for i in chosen:
            for pt in pts[offsets[i]:offsets[i+1]]:
                values[pt] += 1
        require(np.array_equal(original, values), "Independent count check failed")
        (x if len(chosen) == E else y).extend(values)
    for j, (u, v) in enumerate(zip(x, y)):
        if u + v == 0:
            code = FIRST
        elif u < 3:
            code = SECOND
        else:
            cells = [u, E-u, v, C-v]
            if 0 in cells:
                cells = [z+0.5 for z in cells]
            est = cells[0] * cells[3] / (cells[1] * cells[2])
            low = math.exp(math.log(est) - 1.96*math.sqrt(sum(1/z for z in cells)))
            code = THIRD if est <= 1 else FOURTH if low <= 1 else PASS
        require(code == state[j], "Independent screen check failed")


def simulate(index, names, primary, ref, groups, observed):
    E, C = observed["exposed"], observed["comparator"]
    num, den = observed["shared"], observed["union"]
    rng = np.random.Generator(np.random.PCG64(SEED))
    rows = []
    for i in range(1, DRAWS+1):
        x = rng.choice(groups[0], E, replace=False)
        y = rng.choice(groups[1], C, replace=False)
        require((len(x), len(y)) == (E, C) and np.unique(np.concatenate((x, y))).size == E+C,
                "Overlapping or repeated reports in draw")
        a, c = (aggregate(index, g, len(names)) for g in (x, y))
        state = screen(a, c, E, C)[0]
        if i in (1, 2, 250, 500, 750, 1000):
            check_draw(index, (x, y), names, state, a, c)
        stats = comparison(primary, ref, state)
        rows.append(dict(draw=i, **stats, below_S4=int(stats["shared"]*den < stats["union"]*num),
                         tied_S4=int(stats["shared"]*den == stats["union"]*num)))
    details = []
    for metric in ("jaccard", "list_size", "shared", "union", "lost", "added"):
        values = [r[metric] for r in rows]
        quants = np.percentile(values, [0, 2.5, 25, 50, 75, 97.5, 100], method="linear")
        details.append(dict(metric=metric, **dict(zip(
            ("min", "p025", "p25", "median", "p75", "p975", "max"), quants))))
    return rows, details


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ("db", "demographics", "matrix", "out"):
        parser.add_argument("--"+opt, type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Use a fresh output directory")
    names, primary, archived = reference_matrix(args.matrix)
    conn = connect(args.db)
    flags, initial, version = load_flags(conn, args.demographics)
    audit = date_audit(flags, initial, version)
    print(audit, flush=True)
    initial = initial[flags["s0"]]
    flags = flags[flags["s0"]]
    index = index_reactions(conn, flags, names)
    conn.close()
    results, early, ref, groups = observed_sets(flags, initial, index, names, primary, archived)
    draws, summary = simulate(index, names, primary, ref, groups, results[1])
    below, tied = (sum(r[k] for r in draws) for k in ("below_S4", "tied_S4"))
    verification = dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
                        pyarrow=pa.__version__, sqlite=sqlite3.sqlite_version, seed=SEED,
                        generator="PCG64", draws=DRAWS, below_S4=below, tied_S4=tied,
                        below_or_equal_S4=below+tied, fraction_at_or_below_S4=(below+tied)/DRAWS,
                        comparison="Exact cross-products vs {shared}/{union}".format(**results[1]), percentile_method="linear",
                        S0_S4_counts_and_status_match=True, selection_and_list_identities=True,
                        independent_scalar_checks=[1, 2, 250, 500, 750, 1000])
    print(summary, verification, flush=True)
    args.out.mkdir(parents=True, exist_ok=False)
    for filename, rows in (("date_audit", audit), ("observed_sets", results),
                           ("downsampling_draws", draws), ("downsampling_summary", summary),
                           ("early_pt_results", early)):
        save(args.out / (filename+".csv"), rows)
    (args.out / "verification.json").write_text(json.dumps(verification, indent=2)+"\n",
                                               encoding="utf-8")


if __name__ == "__main__":
    main()
