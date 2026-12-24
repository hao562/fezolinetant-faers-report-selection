"""Match all exported data cells to the archived aggregate files."""
import argparse
import csv
import gzip
import io
import json
import math
import re
from itertools import zip_longest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT / "published_results"
FILES = [
    "pt_specification_results.csv.gz", "clinical_signal_pairwise_jaccard.csv",
    "clinical_signal_set_summary.csv", "clinical_signal_status_matrix.csv",
    "signal_transition_classification.csv", "specification_membership_summary.csv",
    "frozen_candidate_context_by_specification.csv",
]
FLOAT = re.compile(r"ROR|95CI|jaccard_similarity|_pct$")


def decoded(file):
    if file.suffix == ".gz":
        with gzip.open(file, mode="rt", encoding="utf-8") as reader:
            return reader.read()
    return file.read_text(encoding="utf-8")


def compare(folder, filename):
    reference = decoded(REFERENCE / filename)
    current = decoded(folder / filename)
    rows = csv.reader(io.StringIO(reference))
    names = next(rows)
    if reference == current:
        return {"rows": sum(1 for _ in rows), "identical_csv_text": True}
    values = csv.reader(io.StringIO(current))
    if names != next(values):
        raise ValueError(f"{filename}: header mismatch")
    count = 0
    for count, (x, y) in enumerate(zip_longest(rows, values), 1):
        if x == y:
            continue
        if x is None or y is None or len(x) != len(names) or len(y) != len(names):
            raise ValueError(f"{filename}: row/column count mismatch at row {count}")
        for col, a, b in zip(names, x, y):
            if a == b:
                continue
            if FLOAT.search(col) and a and b and math.isclose(float(a), float(b), rel_tol=1e-10, abs_tol=1e-12):
                continue
            raise ValueError(f"{filename}: mismatch in {col} at data row {count}")
    return {"rows": count, "identical_csv_text": False, "within_float_tolerance": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True, help="Directory created by reproduce.py")
    global REFERENCE
    args = parser.parse_args()
    out = args.results
    matched = {file: compare(out, file) for file in FILES}
    if json.loads((out / "totals.json").read_text()) != json.loads((REFERENCE / "totals.json").read_text()):
        raise ValueError("Membership totals mismatch.")
    new = json.loads((out / "profile.json").read_text())
    old = json.loads((REFERENCE / "profile.json").read_text())
    # The split into within- and cross-batch duplicates depends on file partitioning.
    keys = ("within_batch_duplicate_pairs", "cross_batch_duplicate_pairs")
    if any(new[k] != v for k, v in old.items() if k not in keys):
        raise ValueError("Source row count mismatch.")
    if sum(new[k] for k in keys) != sum(old[k] for k in keys):
        raise ValueError("Duplicate report/PT pair count mismatch.")
    print(json.dumps({"matches": matched, "totals_match": True, "source_counts_match": True,
                      "verification_versions": json.loads((out / "versions.json").read_text())}, indent=2))


if __name__ == "__main__":
    main()
