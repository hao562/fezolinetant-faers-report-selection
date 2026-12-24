"""Reproduce the post hoc report-characteristics table (S10), using the 13-list data.

Requires Python 3.9+ and NumPy. Only aggregate results are written. Source files
are read directly and verified against the study manifest before use.
"""
import argparse
import csv
import hashlib
import io
import math
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
QUARTERS = [f"{y}Q{q}" for y in range(23, 27) for q in range(1, 5)
            if (23, 2) <= (y, q) <= (26, 2)]
NAMES = {"FEZOLINETANT", "VEOZA", "VEOZAH"}
INDICATIONS = ("HOT FLUSH", "MENOPAUSAL SYMPTOMS", "MENOPAUSE", "NIGHT SWEATS")
ROLE = {b"PS", b"SS"}
OCC = {b"MD": 0, b"PH": 1, b"HP": 2, b"CN": 3, b"LW": 4, b"": 5}
REGIONS = {b"US": 0, b"": 2, b"COUNTRY NOT SPECIFIED": 2}
UNITS = {b"DEC", b"MON", b"WK", b"DY", b"HR"}
START, ALERT, END = 20230512, 20240912, 20260630


def require(test, message):
    if not test:
        raise ValueError(message)


class Input:
    def __init__(self, raw):
        wanted = {t + q + ".TXT" for q in QUARTERS for t in ("DEMO", "DELETE", "DRUG", "INDI")}
        self.files = {}
        for p in raw.rglob("*"):
            k = p.name.upper()
            if k in wanted and p.is_file():
                require(k not in self.files, "Duplicate filename " + k)
                self.files[k] = p
        require(set(self.files) == wanted, "Missing files " + str(wanted - self.files.keys()))
        with (ROOT / "verification/raw_input_hashes.csv").open(encoding="utf-8-sig") as f:
            self.hashes = {r["filename"].upper(): r["sha256"] for r in csv.DictReader(f)}

    def stream(self, table, quarter):
        k = table + quarter + ".TXT"
        data = self.files[k].read_bytes()
        require(hashlib.sha256(data).hexdigest() == self.hashes[k], "Different source " + k)
        return io.BytesIO(data)

    def table(self, table, quarter, variables):
        stream = self.stream(table, quarter)
        names = stream.readline().decode("utf-8-sig").upper().strip().split("$")
        return stream, [names.index(k) for k in variables.split()]


def age_group(value, unit):
    """Only ages recorded directly in years contribute to the year bands."""
    try:
        age = float(value)
    except ValueError:
        return 6
    if not math.isfinite(age) or age < 0:
        return 6
    if unit in UNITS:
        return 5
    if unit != b"YR" or age > 120:
        return 6
    return int(age >= 40) + int(age >= 50) + int(age >= 60) + int(age >= 65)


def demo_rows(inp):
    fields = "CASEID CASEVERSION FDA_DT PRIMARYID INIT_FDA_DT SEX AGE AGE_COD OCCP_COD REPORTER_COUNTRY"
    for q, quarter in enumerate(QUARTERS):
        stream, (case, version, dt, pid, initial, sex, age, unit, occ, country) = inp.table("DEMO", quarter, fields)
        for line in stream:
            row = line.rstrip(b"\r\n").split(b"$")
            yield (int(row[case]), int(row[version]), int(row[dt]), int(row[pid]),
                   int(row[initial] or b"0"), row[sex].strip().upper() in (b"F", b"FEMALE"), q,
                   age_group(row[age], row[unit].strip().upper()), OCC[row[occ].strip().upper()],
                   REGIONS.get(row[country].strip().upper(), 1))


def select(inp):
    deleted = set()
    for quarter in QUARTERS:
        for line in inp.stream("DELETE", quarter):
            if line.strip():
                deleted.add(int(line.decode("utf-8-sig")))
    d = np.fromiter(demo_rows(inp), dtype=[
        ("case", "i8"), ("version", "i4"), ("dt", "i4"), ("pid", "i8"),
        ("initial", "i4"), ("female", "?"), ("quarter", "i1"), ("age", "i1"),
        ("occupation", "i1"), ("country", "i1")])
    # Earliest quarter breaks residual ties in the baseline. The final update
    # takes precedence if all three version-ranking keys are tied.
    tie = np.where(d["quarter"] == len(QUARTERS) - 1, d["quarter"], -d["quarter"])
    order = np.lexsort((tie, d["pid"], d["dt"], d["version"], d["case"]))
    keep = order[np.r_[np.diff(d["case"][order]) != 0, True]]
    members = d[keep]
    matched = np.isin(members["case"], list(deleted))
    require((len(d), len(members), len(deleted), int(matched.sum())) ==
            (5298285, 4576342, 65178, 23589), "Case selection discrepancy")
    members = members[~matched & members["female"] & (members["initial"] >= START) &
                      (members["initial"] <= END)]
    require(len(members) == len(np.unique(members["pid"])) == 2014822, "Unexpected female report set")
    return members


def normalized(value):
    return " ".join(value.decode("utf-8").split()).upper()


def report_flags(inp, selected):
    target = np.zeros(len(selected), dtype=bool)
    suspect = np.zeros_like(target)
    indicated = np.zeros_like(target)
    matched = np.zeros((len(selected), len(INDICATIONS)), dtype=bool)
    for q, quarter in enumerate(QUARTERS):
        by_id = {int(selected["pid"][i]): i for i in np.flatnonzero(selected["quarter"] == q)}
        drug, (pid, role, name, active) = inp.table("DRUG", quarter, "PRIMARYID ROLE_COD DRUGNAME PROD_AI")
        for line in drug:
            # The three target tokens contain no internal whitespace.
            upper = line.upper()
            if b"VEOZA" not in upper and b"FEZOLINETANT" not in upper:
                continue
            row = line.rstrip(b"\r\n").split(b"$")
            i = by_id.get(int(row[pid]))
            if i is not None and (normalized(row[name]) in NAMES or
                                  normalized(row[active]) in NAMES):
                target[i] = True
                if row[role].strip().upper() in ROLE:
                    suspect[i] = True
        indications, (pid, term) = inp.table("INDI", quarter, "PRIMARYID INDI_PT")
        for line in indications:
            row = line.rstrip(b"\r\n").split(b"$")
            i = by_id.get(int(row[pid]))
            if i is not None:
                value = normalized(row[term])
                if value:
                    indicated[i] = True
                if value in INDICATIONS:
                    matched[i, INDICATIONS.index(value)] = True
        print("Processed", quarter, flush=True)
    return suspect, ~target, indicated, matched


def summarize(inp):
    selected = select(inp)
    exposed, comparator, indicated, matched = report_flags(inp, selected)
    restricted = np.any(matched, axis=1)
    require(not np.any(exposed & comparator), "Overlapping exposed and comparator reports")
    reference = json.loads((ROOT / "verification/supplementary_selection_counts.json").read_text(encoding="utf-8"))
    for name, arm in [("Exposed", exposed), ("Comparator", comparator)]:
        counts = reference["groups"][name]
        require((arm.sum(), (arm & indicated).sum(), (arm & restricted).sum()) ==
                (counts["total"], counts["recorded_indication"], counts["selected_S4"]),
                "S2 group count mismatch")
        for j, term in enumerate(INDICATIONS):
            require((arm & matched[:, j]).sum() == reference["terms"][term][name], "S2 term count mismatch")
    columns = [("S0_exposed", exposed), ("S0_comparator", comparator),
               ("S4_exposed", exposed & restricted), ("S4_comparator", comparator & restricted)]
    groups = [
        ("age", selected["age"],
         ["under_40", "40_49", "50_59", "60_64", "65_plus", "non_year_unit", "missing_or_unusable"]),
        ("occupation", selected["occupation"], ["MD", "PH", "HP", "CN", "LW", "missing"]),
        ("reporter_country", selected["country"], ["US", "other_recorded_code", "unspecified_or_missing"]),
        ("initial_receipt", (selected["initial"] >= ALERT).astype(int),
         ["before_20240912", "on_or_after_20240912"]),
        ("indication", indicated.astype(int) + restricted.astype(int),
         ["none_recorded", "recorded_without_match", "at_least_one_match"])]
    out = io.StringIO(newline="")
    w = csv.writer(out, lineterminator="\n")
    w.writerow(["column", "denominator", "field", "category", "reports", "percentage"])
    for name, membership in columns:
        n = int(membership.sum())
        for field, values, categories in groups:
            counts = np.bincount(values[membership], minlength=len(categories))
            require(len(counts) == len(categories) and counts.sum() == n, "Incomplete partition " + field)
            for label, count in zip(categories, counts):
                w.writerow([name, n, field, label, count, f"{100 * int(count) / n:.8f}"])
    return out.getvalue()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, required=True, help="Root of extracted ASCII directories")
    ap.add_argument("--out", type=Path, required=True, help="New CSV file outside the input tree")
    args = ap.parse_args()
    require(args.raw.is_dir() and args.raw.resolve() not in args.out.resolve().parents,
            "Use separate source and output paths")
    require(not args.out.exists(), "Output file already exists")
    table = summarize(Input(args.raw))
    reference = Path(__file__).resolve().with_name("report_context.csv")
    if reference.exists():
        require(reference.read_text(encoding="utf-8") == table, "Report characteristics do not match Table S10")
        print("Matched the reference table")
    with args.out.open("x", encoding="utf-8", newline="") as f:
        f.write(table)
    print("Report characteristics verified against Table S2")


if __name__ == "__main__":
    main()
