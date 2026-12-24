"""Build the four retained tables used in this analysis. Never writes into inputs."""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]
FIELDS = {
    "DEMO": ["PRIMARYID", "CASEID", "CASEVERSION", "FDA_DT", "INIT_FDA_DT", "SEX"],
    "DRUG": ["PRIMARYID", "ROLE_COD", "DRUGNAME", "PROD_AI"],
    "REAC": ["PRIMARYID", "PT"],
    "INDI": ["PRIMARYID", "INDI_PT"],
}
QUARTERS = [(y, q) for y in range(2023, 2027) for q in range(1, 5)
            if (2023, 2) <= (y, q) <= (2026, 2)]
LAST = (2026, 2)


def subpath(table, quarter):
    year, q = quarter
    return Path(f"table={table}/year={year}/quarter=Q{q}")


def file_name(table, quarter):
    year, q = quarter
    return f"{table}{year % 100:02d}Q{q}.TXT"


class Source:
    def __init__(self, raw, prior):
        self.prior = prior
        needed = {file_name(t, quarter) for t in FIELDS for quarter in QUARTERS
                  if not prior or quarter == LAST}
        self.deletion_quarters = QUARTERS
        needed.update(file_name("DELETE", q) for q in self.deletion_quarters)
        self.files = {}
        for file in raw.rglob("*"):
            name = file.name.upper()
            if name in needed and file.is_file():
                if name in self.files:
                    raise ValueError(f"Duplicate input file name: {name}")
                self.files[name] = file
        if self.files.keys() != needed:
            raise ValueError(f"Missing source files: {sorted(needed - self.files.keys())}")
        with (ROOT / "verification/raw_input_hashes.csv").open(encoding="utf-8") as fh:
            self.manifest = {r["filename"].upper(): r for r in csv.DictReader(fh)}

    def contents(self, name):
        raw = self.files[name].read_bytes()
        expected = self.manifest[name]
        digest = hashlib.sha256(raw).hexdigest()
        if digest != expected["sha256"]:
            raise ValueError(f"{name} differs from the study release. Check the file version and line endings.")
        return io.BytesIO(raw)

    def read(self, table, quarter):
        cols = FIELDS[table]
        if self.prior and quarter < LAST:
            files = sorted((self.prior / subpath(table, quarter)).glob("*.parquet"))
            if not files:
                raise ValueError(f"Missing prior Parquet parts for {table} {quarter}")
            for f in files:
                for b in pq.ParquetFile(f).iter_batches(columns=cols, batch_size=250000):
                    yield b.to_pandas().astype("string")
        else:
            name = file_name(table, quarter)
            with self.contents(name) as stream:
                for df in pd.read_csv(stream, sep="$", dtype="string", quoting=csv.QUOTE_NONE,
                                      usecols=lambda x: x.upper() in cols, chunksize=250000,
                                      encoding=self.manifest[name]["encoding"]):
                    df.columns = df.columns.str.upper()
                    yield df.loc[:, cols]


def demographics(src):
    """Use the period extract in two steps to preserve the original tie order."""
    parts = []
    for i, quarter in enumerate(QUARTERS):
        for frame in src.read("DEMO", quarter):
            for field in ("CASEID", "PRIMARYID", "CASEVERSION", "FDA_DT"):
                frame[field] = frame[field].astype("int64")
            frame["part"] = i
            parts.append(frame)
    prior = pd.concat([x for x in parts if x.part.iloc[0] < len(QUARTERS)-1], ignore_index=True)
    latest = pd.concat([x for x in parts if x.part.iloc[0] == len(QUARTERS)-1], ignore_index=True)
    del parts
    ranking = ["CASEID", "CASEVERSION", "FDA_DT", "PRIMARYID"]
    stats = {"demographic_rows_read": len(prior) + len(latest)}
    if src.prior is None:
        # In the initial extract the first partition wins if all ranking keys tie.
        prior = prior.sort_values(ranking + ["part"], ascending=[True]*4 + [False])
        prior = prior.drop_duplicates("CASEID", keep="last")
    elif not prior.CASEID.is_unique:
        raise ValueError("The baseline must be pre-deduplicated by case.")
    stats["baseline_retained"] = len(prior)
    stats["update_rows"] = len(latest)
    joined = pd.concat([prior, latest], ignore_index=True)
    del prior, latest
    # For the final update the most recent partition wins if all ranking keys tie.
    keep = joined.sort_values(ranking + ["part"]).drop_duplicates("CASEID", keep="last")
    stats["duplicate_or_earlier_versions_at_update"] = len(joined) - len(keep)
    del joined
    withdrawn = set()
    by_quarter = {}
    matched = {}
    for q in src.deletion_quarters:
        key = file_name("DELETE", q)
        ids = {int(x) for x in src.contents(key).read().decode("utf-8-sig").splitlines() if x.strip()}
        by_quarter[key] = len(ids)
        matched[key] = int(keep.CASEID.isin(ids).sum())
        withdrawn.update(ids)
    stats["deletions_unique_within_quarter"] = by_quarter
    stats["deletions_matched_within_quarter"] = matched
    stats["policy"] = "union of 13 quarterly lists"
    excluded = keep.CASEID.isin(withdrawn)
    stats["withdrawal_file_cases"] = len(withdrawn)
    stats["withdrawals_in_source"] = int(excluded.sum())
    keep = keep.loc[~excluded].copy()
    if not keep.PRIMARYID.is_unique or not keep.CASEID.is_unique:
        raise ValueError("Nonunique retained identifiers")
    print("Retained demographics:", len(keep), stats, flush=True)
    return keep, stats


def prepare(raw, prior, out):
    src = Source(raw, prior)
    out.mkdir(mode=0o700, parents=True, exist_ok=False)
    keep, audit = demographics(src)
    counts = {t: 0 for t in FIELDS}
    for i, quarter in enumerate(QUARTERS):
        demo = keep.loc[keep.part == i, FIELDS["DEMO"]].sort_index()
        keys = demo.PRIMARYID.to_numpy()
        for table in FIELDS:
            dest = out / subpath(table, quarter)
            dest.mkdir(parents=True)
            if table == "DEMO":
                demo.astype("string").to_parquet(dest / "part-000.parquet", index=False)
                counts[table] += len(demo)
                continue
            for n, frame in enumerate(src.read(table, quarter)):
                member = np.isin(frame.PRIMARYID.to_numpy(dtype="int64"), keys)
                data = frame.loc[member]
                data.to_parquet(dest / f"part-{n:03d}.parquet", index=False)
                counts[table] += len(data)
        print("Finished", quarter, flush=True)
    audit["retained_rows"] = counts
    (out / "preparation.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print("Rows retained:", counts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True, help="Extracted quarterly source tables")
    parser.add_argument("--prior", type=Path, help="Optional pre-deduplicated 2023Q2–2026Q1 Parquet root")
    parser.add_argument("--out", type=Path, required=True, help="New directory for retained partitions")
    args = parser.parse_args()
    prepare(args.raw, args.prior, args.out)
