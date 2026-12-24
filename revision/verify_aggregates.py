#!/usr/bin/env python3
"""Independent arithmetic checks on the post-review aggregate tables."""
import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path


def require(ok, text):
    if not ok:
        raise ValueError(text)


def read(root, name):
    with (root / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def close(x, y):
    return math.isclose(float(x), float(y), rel_tol=1e-10, abs_tol=1e-12)


def check_list(row, base):
    n, shared, union, lost, added = (int(row[k]) for k in
                                     ("list_size", "shared", "union", "lost", "added"))
    require(base - lost == shared == n - added and base + added == union == n + lost,
            "Inconsistent list counts")
    require(close(row["jaccard"], shared/union), "Incorrect Jaccard value")
    for k in ("lost", "added"):
        require(sum(int(row[part]) for part in row if part.startswith(k+"_")) == int(row[k]),
                "Incorrect category total")


def check_early(rows, early, total):
    require(len(rows) == len({r["pt_name"] for r in rows}) == total, "PT data incomplete")
    counts = Counter()
    for row in rows:
        a, b, c, d = cells = [int(row[k]) for k in "abcd"]
        require(min(cells) >= 0 and a+b == int(early["exposed"]) and c+d == int(early["comparator"]),
                "Inconsistent table margins")
        if a+c == 0:
            state = "not_observed"
            require(all(not row[k] for k in ("corrected", "ROR", "lower95", "upper95")),
                    "Unexpected estimate for unobserved PT")
        else:
            counts["observed"] += 1
            require(int(row["corrected"]) == int(0 in cells), "Wrong correction flag")
            u, v, w, z = [x+0.5 for x in cells] if 0 in cells else cells
            odds = (u/v) / (w/z)
            factor = math.exp(1.96 * math.sqrt(1/u+1/v+1/w+1/z))
            low, high = odds / factor, odds * factor
            require(close(row["ROR"], odds) and close(row["lower95"], low)
                    and close(row["upper95"], high), "Incorrect early estimate")
            state = ("exposed_lt_3" if a < 3 else "ROR_le_1" if odds <= 1 else
                     "lower_limit_le_1" if low <= 1 else "retained")
        require(row["early_state"] == state, "Incorrect early state")
        included = int(row["primary_scope"])
        e, s = included * (state == "retained"), included * (row["S0_state"] == "retained")
        require(int(row["early_in_list"]) == e and int(row["S0_in_list"]) == s,
                "Lists do not match states")
        counts["all_ge_3"] += (a >= 3)
        counts["all_pass"] += (state == "retained")
        counts["primary_ge_3"] += included * (a >= 3)
        counts["list_size"] += e
        counts["shared"] += s * e
        counts["union"] += int(bool(s+e))
        if s and not e:
            counts["lost_"+state] += 1
        if e and not s:
            counts["added_"+row["S0_state"]] += 1
    for k in early:
        if k.startswith(("lost_", "added_")) or k in counts:
            require(counts[k] == int(early[k]), "Incorrect early total for " + k)


def check_draws(root, observed, base):
    rows = read(root, "downsampling_draws")
    summary = read(root, "downsampling_summary")
    qa = json.loads((root / "verification.json").read_text(encoding="utf-8"))
    require(len(rows) == qa["draws"] == 1000 and len(summary) == 6, "Missing draws or metrics")
    below, equal = 0, 0
    for i, row in enumerate(rows, 1):
        check_list(row, base)
        diff = int(row["shared"])*int(observed["union"]) - int(row["union"])*int(observed["shared"])
        require(int(row["draw"]) == i and int(row["below_S4"]) == (diff < 0)
                and int(row["tied_S4"]) == (diff == 0), "Incorrect draw index or tally")
        below += diff < 0
        equal += diff == 0
    require(below == qa["below_S4"] and equal == qa["tied_S4"]
            and below + equal == qa["below_or_equal_S4"]
            and close((below+equal)/len(rows), qa["fraction_at_or_below_S4"]), "Incorrect totals")
    for item in summary:
        values = sorted(float(r[item["metric"]]) for r in rows)
        for name, p in zip(("min", "p025", "p25", "median", "p75", "p975", "max"),
                           (0, 0.025, 0.25, 0.5, 0.75, 0.975, 1)):
            pos = (len(values) - 1) * p
            i, j = math.floor(pos), math.ceil(pos)
            expected = values[i] + (values[j]-values[i])*(pos-i)
            require(close(expected, item[name]), "Incorrect percentile")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    root = parser.parse_args().results
    sets = {r["selection"]: r for r in read(root, "observed_sets")}
    base = int(sets["S0"]["list_size"])
    for row in sets.values():
        check_list(row, base)
    for row in read(root, "date_audit"):
        group = row["group"].lower()
        date = {k: int(v) for k, v in row.items() if k != "group"}
        require(date["S0"] == int(sets["S0"][group]) and
                date["early_initial"] == int(sets["Early"][group]) ==
                sum(n for k, n in date.items() if k.startswith("early_version_")),
                "Dates and denominators disagree")
        for code in ("S0", "S5"):
            require(date[code] == date["shared"] + date[code+"_only"]
                    and date[code+"_only"] == sum(n for k, n in date.items()
                                                   if k.startswith(code+"_only_")), "Date totals")
    check_early(read(root, "early_pt_results"), sets["Early"], int(sets["S0"]["observed"]))
    check_draws(root, sets["S4"], base)
    print("Aggregate checks passed: date totals, early PT estimates, list transitions, "
          "all 1,000 draw summaries and percentiles.")


if __name__ == "__main__":
    main()
