"""Check the supplied counts, RORs, intervals, list membership and overlaps offline."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "published_results"
RULES = ["S0", "S1", "S2", "S3", "S4", "S5"]


def check(test, label):
    if not test:
        raise ValueError(label)


def read(name):
    f = RESULTS / name
    stream = gzip.open if f.suffix == ".gz" else open
    with stream(f, "rt", encoding="utf-8-sig", newline="") as src:
        yield from csv.DictReader(src)


def verify_hashes():
    manifest = ROOT / "SHA256SUMS.csv"
    if not manifest.is_file():
        return "Manifest absent. Checked data only."
    files = set()
    with manifest.open(encoding="utf-8-sig", newline="") as src:
        for row in csv.DictReader(src):
            path = (ROOT / row["path"]).resolve()
            check(ROOT in path.parents and path not in files, "Invalid manifest entry")
            check(hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"], row["path"])
            files.add(path)
    return len(files)


def check_estimate(row, totals, group=False):
    kind = "event" if group else "pt"
    a, b, c, d = (int(row[k + kind]) for k in
                  ("a_exposed_with_", "b_exposed_without_", "c_comparator_with_", "d_comparator_without_"))
    check(min(a, b, c, d) >= 0, "Negative cell count")
    check((a + b, c + d) == totals, "Inconsistent denominators")
    signal = int(row["positive_descriptor" if group else "signal"])
    if not group:
        check((int(row["exposed_reports"]), int(row["comparator_reports"])) == totals, "Row totals")
        check(int(row["pt_in_specification_universe"]) == int(a + c > 0), "Observed status")
    if a + c == 0:
        check(all(not row[k] for k in ("ROR", "ROR_95CI_lower", "ROR_95CI_upper")), "Unobserved PT")
        check(not signal and row["threshold_state"] == "not_observed", "Unobserved state")
        return
    correction = 0.5 if min(a, b, c, d) == 0 else 0.0
    if not group:
        check(float(row["continuity_corrected"]) == int(bool(correction)), "Correction flag")
    aa, bb, cc, dd = [x + correction for x in (a, b, c, d)]
    r = aa * dd / (bb * cc)
    width = 1.96 * math.sqrt(sum(1 / v for v in (aa, bb, cc, dd)))
    lo, hi = math.exp(math.log(r) - width), math.exp(math.log(r) + width)
    for value, key in zip((r, lo, hi), ("ROR", "ROR_95CI_lower", "ROR_95CI_upper")):
        check(math.isclose(value, float(row[key]), rel_tol=1e-10, abs_tol=1e-12), key)
    check(signal == int(a >= 3 and lo > 1), "Screening flag")
    state = ("positive" if signal else "zero_exposed" if not a else
             "insufficient_exposed_cases" if a < 3 else
             "estimate_not_above_one" if r <= 1 else "interval_crosses_one")
    check(row["threshold_state"] == state, "Threshold state")


def verify():
    hashes = verify_hashes()
    totals = json.loads((RESULTS / "totals.json").read_text(encoding="utf-8"))
    denominators = {s: (totals[s]["exposed"], totals[s]["comparator"]) for s in RULES}
    seen = {s: set() for s in RULES}
    primary = {s: set() for s in RULES}
    states = {s: {} for s in RULES}
    counts = {s: {"observed": 0, "all_ge_3": 0, "all_pass": 0,
                  "primary_ge_3": 0, "primary_pass": 0} for s in RULES}
    hepatic = {s: set() for s in RULES}
    all_pt = {s: set() for s in RULES}
    for row in read("pt_specification_results.csv.gz"):
        s, p = row["specification_id"], row["pt_name"]
        check(p and p not in seen[s], "Duplicate or missing term")
        seen[s].add(p)
        check_estimate(row, denominators[s])
        states[s][p] = row["threshold_state"]
        counts[s]["observed"] += int(row["pt_in_specification_universe"])
        if int(row["a_exposed_with_pt"]) >= 3:
            counts[s]["all_ge_3"] += 1
            counts[s]["primary_ge_3"] += int(row["analysis_stratum"] == "clinical_ae")
        if int(row["signal"]):
            counts[s]["all_pass"] += 1
            counts[s]["primary_pass"] += int(row["analysis_stratum"] == "clinical_ae")
            all_pt[s].add(p)
            if row["analysis_stratum"] == "clinical_ae":
                primary[s].add(p)
            if row["analysis_stratum"] in {"clinical_ae", "label_control_liver"}:
                hepatic[s].add(p)
    check(len(seen["S0"]) == 19799 and all(pts == seen["S0"] for pts in seen.values()), "PT matrix")
    pairs = set(itertools.combinations(RULES, 2))
    for row in read("clinical_signal_pairwise_jaccard.csv"):
        s, t = row["specification_1"], row["specification_2"]
        pairs.remove((s, t))
        a, b = primary[s], primary[t]
        check(len(a & b) == int(row["intersection_count"]) and len(a | b) == int(row["union_count"]), "Pair counts")
        check(math.isclose(float(row["jaccard_similarity"]), len(a & b)/len(a | b)), "Jaccard")
    check(not pairs, "Missing pairs")
    union = set.union(*primary.values())
    check(len(union) == 48, "Unexpected number of primary terms")
    status = set()
    for row in read("clinical_signal_status_matrix.csv"):
        p = row["pt_name"]
        check(p not in status, "Duplicate status")
        status.add(p)
        check(int(row["n_positive_specifications"]) == sum(p in group for group in primary.values()), "List count")
        for s in RULES:
            check(int(row[s + "_positive"]) == int(p in primary[s]), "PT membership")
    check(status == union, "List union")
    groups = set()
    for row in read("frozen_candidate_context_by_specification.csv"):
        s = row["specification_id"]
        check_estimate(row, denominators[s], True)
        key = s, row["candidate_id"], row["context_level"], row["component_pts"]
        check(key not in groups, "Duplicate secondary results")
        groups.add(key)
    check(len(groups) == 204, "Missing secondary results")
    scopes = {}
    for label, lists in [("primary", primary), ("primary_plus_hepatic", hepatic), ("all", all_pt)]:
        a = lists["S0"]
        scopes[label] = {s: len(a & lists[s]) / len(a | lists[s]) for s in RULES[1:]}
    reasons = {}
    for s in RULES[1:]:
        for source, target in (("S0", s), (s, "S0")):
            missing = primary[source] - primary[target]
            denied = [states[target][term] for term in missing]
            row = {
                "unobserved": denied.count("not_observed"),
                "fewer_than_3": denied.count("zero_exposed") + denied.count("insufficient_exposed_cases"),
                "ROR_le_1": denied.count("estimate_not_above_one"),
                "lower_limit_le_1": denied.count("interval_crosses_one"),
            }
            check(sum(row.values()) == len(missing), "Transition classification")
            reasons[f"in_{source}_absent_from_{target}"] = row
    return {"all_checks_passed": True, "PT_rows": sum(map(len, seen.values())),
            "PT_strings": len(seen["S0"]), "primary_union": len(union),
            "primary_lists": {s: len(v) for s, v in primary.items()},
            "group_and_component_rows": len(groups), "jaccard_with_S0": scopes,
            "screening_counts": counts, "primary_transitions": reasons,
            "manifest_entries_checked": hashes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.parse_args()
    print(json.dumps(verify(), indent=2))
