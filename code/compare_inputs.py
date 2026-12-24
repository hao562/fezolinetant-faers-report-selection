"""Compare the fields actually read for S0–S5 in two retained data trees."""
import argparse
import json
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from prepare import FIELDS, QUARTERS, subpath


def load(base, branch, names):
    files = sorted((base / branch).glob("*.parquet"))
    if not files:
        raise ValueError(f"No files found in {branch}")
    items = [pq.ParquetFile(path).read(columns=names).replace_schema_metadata() for path in files]
    return pa.concat_tables(items).combine_chunks()


def compare(a, b):
    counts = {k: 0 for k in FIELDS}
    sorted_partitions = []
    for quarter in QUARTERS:
        for table, fields in FIELDS.items():
            d = subpath(table, quarter)
            left, right = load(a, d, fields), load(b, d, fields)
            if not left.equals(right):
                # Row order may change when DEMO is sorted for case deduplication.
                keys = [(col, "ascending") for col in fields]
                left = left.take(pc.sort_indices(left, sort_keys=keys))
                right = right.take(pc.sort_indices(right, sort_keys=keys))
                sorted_partitions.append(str(d))
            if not left.equals(right):
                cols = [k for k in fields if not left[k].equals(right[k])]
                raise ValueError(f"{d}: mismatched columns {cols}, lengths {len(left)} and {len(right)}")
            counts[table] += len(left)
            del left, right
    print(json.dumps({"quarters": len(QUARTERS), "fields": FIELDS, "rows": counts,
                      "all_required_values_match_including_multiplicity": True,
                      "partitions_requiring_sort": sorted_partitions}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("a", type=Path)
    parser.add_argument("b", type=Path)
    args = parser.parse_args()
    compare(args.a, args.b)
