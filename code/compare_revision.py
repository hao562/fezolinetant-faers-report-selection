"""Compare post-review output with the supplied results in the tested environment."""
import argparse
from pathlib import Path
import json


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--reference", type=Path,
                        default=Path(__file__).resolve().parents[1] / "revision" / "results")
    args = parser.parse_args()
    files = ["date_audit.csv", "observed_sets.csv", "downsampling_draws.csv",
             "downsampling_summary.csv", "early_pt_results.csv", "verification.json"]
    verdict = {}
    for name in files:
        expected = (args.reference / name).read_text(encoding="utf-8")
        actual = (args.results / name).read_text(encoding="utf-8")
        verdict[name] = expected == actual
    print(json.dumps({"identical_text": verdict}, indent=2))
    if not all(verdict.values()):
        raise SystemExit("Differences found. Check software versions and the individual numeric values.")


if __name__ == "__main__":
    main()
