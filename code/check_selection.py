"""Check the original indication and receipt-date summaries (Supplementary Table S2)."""
import argparse
import json
from pathlib import Path
import sqlite3

import pyarrow.parquet as pq

from engine import ROOT, SPECIFICATIONS, VMS_TERMS, normalize_ids, normalize_text, parse_dates, START_DATE, END_DATE
from reproduce import partitions


def check_selection(retained, work):
    db = (work / "analysis.sqlite").resolve()
    con = sqlite3.connect(db.as_uri() + "?mode=ro&immutable=1", uri=True)
    groups = {}
    for arm in ("Exposed", "Comparator"):
        condition = SPECIFICATIONS["S0"][arm.lower()]
        groups[arm] = {k for k, in con.execute(f"SELECT primaryid FROM report_flags WHERE {condition}")}
    con.close()
    dates = dict(processed_demographics=0, different_dates=0, initial_only=0, version_only=0)
    demo = pq.ParquetFile(work / "retained_demographics.parquet")
    for batch in demo.iter_batches(columns=["INIT_FDA_DT", "FDA_DT"], batch_size=250000):
        x = batch.to_pandas()
        first = parse_dates(x.INIT_FDA_DT).between(START_DATE, END_DATE)
        last = parse_dates(x.FDA_DT).between(START_DATE, END_DATE)
        dates["processed_demographics"] += len(x)
        dates["different_dates"] += int((x.INIT_FDA_DT != x.FDA_DT).sum())
        dates["initial_only"] += int((first & ~last).sum())
        dates["version_only"] += int((~first & last).sum())

    present = set()
    term_ids = {t: set() for t in sorted(VMS_TERMS)}
    for file in partitions(retained, "INDI"):
        for b in pq.ParquetFile(file).iter_batches(columns=["PRIMARYID", "INDI_PT"], batch_size=250000):
            frame = b.to_pandas()
            ids = normalize_ids(frame.PRIMARYID)
            terms = normalize_text(frame.INDI_PT)
            present.update(ids[terms.ne("")])
            for t in term_ids:
                term_ids[t].update(ids[terms.eq(t)])
    matching = set.union(*term_ids.values())
    rows = {k: {"total": len(g), "recorded_indication": len(g & present), "selected_S4": len(g & matching)}
            for k, g in groups.items()}
    counts = {t: {k: len(g & s) for k, g in groups.items()} for t, s in term_ids.items()}
    result = {"groups": rows, "terms": counts, "date_comparison": dates}
    archived = ROOT / "verification/supplementary_selection_counts.json"
    if archived.exists() and result != json.loads(archived.read_text(encoding="utf-8")):
        raise ValueError("Selection counts differ from the archived Table S2 data.")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--retained", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    check_selection(args.retained, args.work)
