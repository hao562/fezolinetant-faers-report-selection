"""Rebuild S0–S5 from the retained, source-quarter-linked Parquet dataset."""
from __future__ import annotations

import argparse
import csv
import json
import platform
import sqlite3
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

import engine


def partitions(folder, table):
    for year in range(2023, 2027):
        for quarter in range(1, 5):
            if (2023, 2) <= (year, quarter) <= (2026, 2):
                sub = folder / f"table={table}/year={year}/quarter=Q{quarter}"
                files = sorted(sub.glob("*.parquet"))
                if not files:
                    raise FileNotFoundError(f"Missing partitions under {sub}")
                yield from files


def export_demographics(files, dest):
    columns = ["CASEID", "PRIMARYID", "CASEVERSION", "FDA_DT", "INIT_FDA_DT", "SEX"]
    with pq.ParquetWriter(dest, pa.schema([(k, pa.string()) for k in columns])) as writer:
        for file in files:
            for batch in pq.ParquetFile(file).iter_batches(columns=columns, batch_size=250000):
                frame = batch.to_pandas()
                for name in columns:
                    frame[name] = engine.normalize_ids(frame[name])
                writer.write_table(pa.Table.from_pandas(frame, preserve_index=False))


def drug_sets(files):
    with (engine.ROOT / "dictionaries/drug_dictionary.csv").open(encoding="utf-8-sig") as src:
        names = {row["search_term"] for row in csv.DictReader(src) if row["include_primary"] == "1"}
    any_role, suspect, primary = set(), set(), set()
    columns = ["PRIMARYID", "DRUGNAME", "PROD_AI", "ROLE_COD"]
    for file in files:
        for batch in pq.ParquetFile(file).iter_batches(columns=columns, batch_size=250000):
            data = batch.to_pandas()
            match = (engine.normalize_text(data.DRUGNAME).isin(names)
                     | engine.normalize_text(data.PROD_AI).isin(names))
            ids = engine.normalize_ids(data.PRIMARYID)
            roles = engine.normalize_text(data.ROLE_COD)
            any_role.update(ids[match])
            suspect.update(ids[match & roles.isin(["PS", "SS"])])
            primary.update(ids[match & roles.eq("PS")])
    return any_role, suspect, primary


def run(retained, work):
    policy = json.loads((retained / "preparation.json").read_text())["policy"]
    if policy != "union of 13 quarterly lists":
        raise ValueError("Expected union of 13 quarterly deletion lists")
    engine.ANALYSIS_ID = "FEZO_2026Q2_ALL13"
    engine.PLAN_ID = "REV02_ALL13"
    files = {t: list(partitions(retained, t)) for t in ["DEMO", "DRUG", "INDI", "REAC"]}
    work.mkdir(mode=0o700, parents=True, exist_ok=False)
    out = work / "results"
    con = engine.init_database(work / "analysis.sqlite", out)
    try:
        print("Exporting retained demographics and reading drug records", flush=True)
        export_demographics(files["DEMO"], work / "retained_demographics.parquet")
        flags = drug_sets(files["DRUG"])
        print("Any target / suspect / primary suspect:", *(len(x) for x in flags), flush=True)
        profile = defaultdict(int)
        engine.build_report_flags(con, files["DEMO"], *flags, profile)
        engine.add_vms_flags(con, files["INDI"], profile)
        totals = engine.spec_totals(con)
        print("Membership:", totals, flush=True)
        engine.load_reactions(con, files["REAC"], profile)
        print("Aggregating preferred terms", flush=True)
        matrix = engine.build_pt_results(engine.aggregate_pt_counts(con), totals, engine.load_pt_rules())
        summary, overlap, status = engine.build_signal_outputs(matrix)
        print("Computing transitions, denominators and groups", flush=True)
        tables = {
            "clinical_signal_set_summary": summary,
            "clinical_signal_pairwise_jaccard": overlap,
            "clinical_signal_status_matrix": status,
            "signal_transition_classification": engine.build_transitions(matrix),
            "specification_membership_summary": engine.membership_summary(con, totals, matrix),
            "frozen_candidate_context_by_specification": engine.candidate_context(con, matrix, totals),
        }
        for name, frame in tables.items():
            frame.to_csv(out / (name + ".csv"), index=False)
        matrix.to_csv(out / "pt_specification_results.csv.gz", index=False, compression="gzip")
        versions = {"Python": platform.python_version(), "SQLite": sqlite3.sqlite_version,
                    "pandas": pd.__version__, "PyArrow": pa.__version__, "NumPy": np.__version__}
        for name, obj in [("profile", profile), ("totals", totals), ("versions", versions)]:
            (out / (name + ".json")).write_text(json.dumps(obj, indent=2), encoding="utf-8")
        con.execute("PRAGMA wal_checkpoint(TRUNCATE)")
    finally:
        con.close()
    print("S0–S5 calculation complete. Use compare_results.py to check the regenerated output.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--retained", type=Path, required=True, help="Root of table=... Parquet partitions")
    parser.add_argument("--work", type=Path, required=True, help="New local directory outside the archive")
    args = parser.parse_args()
    run(args.retained, args.work)
