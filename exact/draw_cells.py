"""Rebuild paired report subsamples from the public quarterly files, in memory.

This implementation is independent of the SQLite analysis. It verifies the S0 and
S4 denominators and event counts against the two distributed PT matrices. The
output contains only PT-level counts for terms eligible for interval screening.
"""
from pathlib import Path
from array import array
import argparse
import csv
import gzip
import hashlib
import io
import json

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SEED = 20261217
DRUGS = {b"FEZOLINETANT", b"VEOZA", b"VEOZAH"}
INDICATIONS = {b"HOT FLUSH", b"NIGHT SWEATS", b"MENOPAUSE", b"MENOPAUSAL SYMPTOMS"}


def require(cond, why):
    if not cond:
        raise ValueError(why)


class Releases:
    def __init__(self, raw):
        with (ROOT / "verification/raw_input_hashes.csv").open(encoding="utf-8-sig") as f:
            self.digest = {row["filename"].upper(): row["sha256"] for row in csv.DictReader(f)}
        self.quarters = sorted(k[4:-4] for k in self.digest if k.startswith("DEMO"))
        self.files = {}
        for p in raw.rglob("*"):
            key = p.name.upper()
            if key in self.digest and p.is_file():
                require(key not in self.files, "Duplicate input: " + key)
                self.files[key] = p
        require(len(self.files) == 65 and len(self.quarters) == 13, "See INPUT_SPECIFICATION.md")

    def read(self, i, table, fields=""):
        key = table + self.quarters[i] + ".TXT"
        data = self.files[key].read_bytes()
        require(hashlib.sha256(data).hexdigest() == self.digest[key], "Input differs: " + key)
        stream = io.BytesIO(data)
        if not fields:
            return stream
        header = stream.readline().decode("utf-8-sig").strip().lower().split("$")
        return stream, [header.index(v) for v in fields.split()]


def demographics(src):
    # Keys for version selection followed by the S0 fields and source quarter.
    batches, deleted = [], {}
    for i in range(13):
        for line in src.read(i, "DELETE"):
            if line.strip():
                deleted[int(line.decode("utf-8-sig"))] = i
        f, (ca, v, dt, pid, it, sex) = src.read(
            i, "DEMO", "caseid caseversion fda_dt primaryid init_fda_dt sex")

        def records():
            for line in f:
                r = line.rstrip(b"\r\n").split(b"$")
                yield (int(r[ca]), int(r[v]), int(r[dt]), int(r[pid]),
                       int(r[it] or 0), r[sex].strip().upper() in (b"F", b"FEMALE"), i)

        batches.append(np.fromiter(records(), dtype="i8,i4,i4,i8,i4,?,i1"))
    data = np.concatenate(batches)
    del batches
    # If all ranking keys tie, the first baseline quarter wins, then the Q2 update.
    tie = np.where(data["f6"] == 12, 12, -data["f6"])
    order = np.lexsort((tie, data["f3"], data["f2"], data["f1"], data["f0"]))
    chosen = data[order[np.r_[np.diff(data["f0"][order]) != 0, True]]]
    del data, order, tie
    require(len(chosen) == 4576342 and len(deleted) == 65178, "Version or deletion count")
    include = chosen["f5"] & (chosen["f4"] >= 20230512) & (chosen["f4"] <= 20260630)
    include &= ~np.isin(chosen["f0"], [k for k, i in deleted.items() if i == 12])
    selected = chosen[include]
    selected = selected[np.argsort(selected["f3"])]
    require(np.all(np.diff(selected["f3"]) > 0), "Duplicate numeric report ID")
    full = ~np.isin(selected["f0"], list(deleted))
    return selected["f3"].copy(), selected["f6"].copy(), full


def normal(s):
    return b" ".join(s.upper().split())


def reaction_index(src, pids, parts):
    role = np.zeros(len(pids), dtype=np.int8)
    vms = np.zeros(len(pids), dtype=bool)
    vocabulary, values = {}, array("Q")
    for i in range(13):
        lookup = {int(pids[j]): int(j) for j in np.flatnonzero(parts == i)}
        f, (p, r, d, a) = src.read(i, "DRUG", "primaryid role_cod drugname prod_ai")
        for line in f:
            line = line.upper()
            # All three search terms contain one of these two substrings.
            if b"VEOZA" not in line and b"FEZOLINETANT" not in line:
                continue
            record = line.rstrip(b"\r\n").split(b"$")
            j = lookup.get(int(record[p]))
            if j is not None and (normal(record[d]) in DRUGS or normal(record[a]) in DRUGS):
                suspect = record[r].strip() in (b"PS", b"SS")
                role[j] = max(role[j], 2 if suspect else 1)
        f, (p, ind) = src.read(i, "INDI", "primaryid indi_pt")
        for line in f:
            record = line.rstrip(b"\r\n").split(b"$")
            j = lookup.get(int(record[p]))
            if j is not None and normal(record[ind]) in INDICATIONS:
                vms[j] = True
        f, (p, t) = src.read(i, "REAC", "primaryid pt")
        for line in f:
            record = line.rstrip(b"\r\n").split(b"$")
            j = lookup.get(int(record[p]))
            if j is not None:
                term = " ".join(record[t].decode("utf-8").split())
                if term:
                    values.append((j << 16) + vocabulary.setdefault(term, len(vocabulary)))
        print("Parsed", src.quarters[i], flush=True)
    require(len(vocabulary) < 65536, "PT index overflow")
    # Sort and remove duplicate (report, PT) pairs. Each report has a contiguous slice.
    x = np.frombuffer(values, dtype=np.uint64)
    x.sort()
    pairs = x[np.r_[True, x[1:] != x[:-1]]]
    report = (pairs >> 16).astype(np.int32)
    term = (pairs % 65536).astype(np.int32)
    offsets = np.r_[0, np.bincount(report, minlength=len(pids)).cumsum()]
    return role, vms, vocabulary, report, term, offsets


def paired(policy, mask, index, writer):
    role, vms, vocabulary, report, term, offsets = index
    folder = ROOT
    names = list(vocabulary)
    size = len(names)
    primary = np.zeros(size, dtype=bool)
    people = {}
    for rule, keep in (("S0", mask), ("S4", mask & vms)):
        exp, comp = keep & (role == 2), keep & (role == 0)
        people[rule] = (np.flatnonzero(exp), np.flatnonzero(comp))
        e, c = people[rule]
        expected = {names[j]: (a, k) for j, (a, k) in enumerate(zip(
            np.bincount(term[exp[report]], minlength=size),
            np.bincount(term[comp[report]], minlength=size))) if a + k}
        observed = {}
        with gzip.open(folder / "published_results/pt_specification_results.csv.gz",
                       "rt", encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                if row["specification_id"] != rule or row["pt_in_specification_universe"] != "1":
                    continue
                require((int(row["exposed_reports"]), int(row["comparator_reports"])) ==
                        (len(e), len(c)), "Denominator mismatch")
                name = row["pt_name"]
                observed[name] = (int(row["a_exposed_with_pt"]), int(row["c_comparator_with_pt"]))
                if rule == "S0":
                    primary[vocabulary[name]] = row["analysis_stratum"] == "clinical_ae"
        require(expected == observed, policy + " " + rule + " event counts differ")
    exposed, comparator = people["S0"]
    ne, nc = map(len, people["S4"])
    sampler = np.random.Generator(np.random.PCG64(SEED))

    def sample(pool, n):
        chosen = sampler.choice(pool, n, replace=False)
        indices = np.concatenate([term[offsets[i]:offsets[i+1]] for i in chosen])
        return np.bincount(indices, minlength=size)

    for i in range(1, 1001):
        a = sample(exposed, ne)
        c = sample(comparator, nc)
        for j in np.flatnonzero(primary & (a >= 3)):
            writer.writerow([policy, i, names[j], a[j], c[j]])
    print(policy, "verified S0 and S4 and drew 1,000 samples", ne, nc, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="New .csv.gz file")
    args = parser.parse_args()
    require(not args.out.exists(), "Choose a new file name")
    src = Releases(args.raw)
    pids, parts, active = demographics(src)
    index = reaction_index(src, pids, parts)
    with args.out.open("xb") as out, gzip.GzipFile(
            filename="", fileobj=out, mode="wb", mtime=0) as gz, io.TextIOWrapper(
            gz, encoding="utf-8", newline="") as text:
        writer = csv.writer(text, lineterminator="\n")
        writer.writerow(["policy", "draw", "pt_name", "a", "c"])
        paired("all13", active, index, writer)


if __name__ == "__main__":
    main()

