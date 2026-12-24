#!/usr/bin/env python3
"""Run the confirmed S0-S5 complete-PT Fezolinetant specification analysis."""

from __future__ import annotations

import csv
import itertools
import math
import re
import sqlite3
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq


ROOT = Path(__file__).resolve().parents[1]
ANALYSIS_ID = "FEZO_2026Q2_20260914"
PLAN_ID = "Q2_UPDATE_20260914"
START_DATE = pd.Timestamp("2023-05-12")
END_DATE = pd.Timestamp("2026-06-30")
FEMALE_VALUES = {"F", "FEMALE"}
VMS_TERMS = {"HOT FLUSH", "MENOPAUSAL SYMPTOMS", "MENOPAUSE", "NIGHT SWEATS"}
SPEC_IDS = ("S0", "S1", "S2", "S3", "S4", "S5")


@dataclass(frozen=True)
class PTRule:
    rule_id: str
    analysis_stratum: str
    priority: int
    eligible: bool
    note: str
    compiled: re.Pattern[str]


SPECIFICATIONS = {
    "S0": {
        "label": "corrected_reference",
        "exposed": "female=1 AND init_in=1 AND has_psss=1",
        "comparator": "female=1 AND init_in=1 AND has_target=0",
    },
    "S1": {
        "label": "all_sexes",
        "exposed": "init_in=1 AND has_psss=1",
        "comparator": "init_in=1 AND has_target=0",
    },
    "S2": {
        "label": "primary_suspect_only",
        "exposed": "female=1 AND init_in=1 AND has_ps=1",
        "comparator": "female=1 AND init_in=1 AND has_target=0",
    },
    "S3": {
        "label": "any_target_role",
        "exposed": "female=1 AND init_in=1 AND has_target=1",
        "comparator": "female=1 AND init_in=1 AND has_target=0",
    },
    "S4": {
        "label": "vms_menopause_background",
        "exposed": "female=1 AND init_in=1 AND has_psss=1 AND has_vms=1",
        "comparator": "female=1 AND init_in=1 AND has_target=0 AND has_vms=1",
    },
    "S5": {
        "label": "legacy_fda_receipt_date",
        "exposed": "female=1 AND fda_in=1 AND has_psss=1",
        "comparator": "female=1 AND fda_in=1 AND has_target=0",
    },
}


def normalize_ids(series: pd.Series) -> pd.Series:
    return series.astype("string").fillna("").str.strip().str.replace(r"\.0$", "", regex=True)


def normalize_text(series: pd.Series) -> pd.Series:
    return (
        series.astype("string").fillna("").str.strip()
        .str.replace(r"\s+", " ", regex=True).str.upper()
    )


def normalize_pt(series: pd.Series) -> pd.Series:
    return series.astype("string").fillna("").str.strip().str.replace(r"\s+", " ", regex=True)


def parse_dates(series: pd.Series) -> pd.Series:
    text = normalize_ids(series)
    return pd.to_datetime(text.where(text.str.fullmatch(r"\d{8}")), format="%Y%m%d", errors="coerce")


def load_pt_rules() -> list[PTRule]:
    path = ROOT / "dictionaries/full_spectrum_pt_classification_rules.csv"
    rules: list[PTRule] = []
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            rules.append(PTRule(
                rule_id=row["rule_id"],
                analysis_stratum=row["analysis_stratum"],
                priority=int(row["priority"]),
                eligible=row["novel_candidate_eligible"].lower() in {"1", "true", "yes"},
                note=row["note"],
                compiled=re.compile(row["regex_pattern"], re.IGNORECASE),
            ))
    return sorted(rules, key=lambda item: (item.priority, item.rule_id))


def classify_pt(pt_name: str, rules: list[PTRule]) -> tuple[str, str, int, str]:
    normalized = re.sub(r"\s+", " ", pt_name.strip().upper())
    for rule in rules:
        if rule.compiled.search(normalized):
            return rule.analysis_stratum, rule.rule_id, int(rule.eligible), rule.note
    return (
        "clinical_ae", "default_clinical_ae", 1,
        "No special-situation or label-control rule matched",
    )


def ror(a: int, b: int, c: int, d: int) -> tuple[float, float, float, int, int]:
    corrected = int(any(value == 0 for value in (a, b, c, d)))
    if corrected:
        aa, bb, cc, dd = (value + 0.5 for value in (a, b, c, d))
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    estimate = (aa * dd) / (bb * cc)
    standard_error = math.sqrt(1 / aa + 1 / bb + 1 / cc + 1 / dd)
    lower = math.exp(math.log(estimate) - 1.96 * standard_error)
    upper = math.exp(math.log(estimate) + 1.96 * standard_error)
    signal = int(a >= 3 and lower > 1)
    return estimate, lower, upper, corrected, signal


def effect_row(a: int, c: int, n_exposed: int, n_comparator: int) -> dict[str, object]:
    b, d = n_exposed - a, n_comparator - c
    if a == 0 and c == 0:
        return {
            "b_exposed_without_pt": b, "d_comparator_without_pt": d,
            "exposed_report_pct": 0.0, "comparator_report_pct": 0.0,
            "ROR": None, "ROR_95CI_lower": None, "ROR_95CI_upper": None,
            "continuity_corrected": None, "signal": 0,
            "threshold_state": "not_observed",
        }
    estimate, lower, upper, corrected, signal = ror(a, b, c, d)
    if signal:
        state = "positive"
    elif a == 0:
        state = "zero_exposed"
    elif a <= 2:
        state = "insufficient_exposed_cases"
    elif estimate <= 1:
        state = "estimate_not_above_one"
    else:
        state = "interval_crosses_one"
    return {
        "b_exposed_without_pt": b,
        "d_comparator_without_pt": d,
        "exposed_report_pct": 100.0 * a / n_exposed,
        "comparator_report_pct": 100.0 * c / n_comparator,
        "ROR": estimate,
        "ROR_95CI_lower": lower,
        "ROR_95CI_upper": upper,
        "continuity_corrected": corrected,
        "signal": signal,
        "threshold_state": state,
    }


def init_database(database: Path, output_dir: Path) -> sqlite3.Connection:
    if database.exists() or output_dir.exists():
        raise FileExistsError("Refusing to overwrite an existing S1-S5 database or result directory")
    output_dir.mkdir(parents=True)
    connection = sqlite3.connect(database)
    connection.execute("PRAGMA journal_mode=WAL")
    connection.execute("PRAGMA synchronous=NORMAL")
    connection.execute("PRAGMA temp_store=FILE")
    connection.execute("PRAGMA cache_size=-400000")
    connection.executescript(
        """
        CREATE TABLE report_flags(
          primaryid TEXT PRIMARY KEY,
          female INTEGER NOT NULL,
          init_in INTEGER NOT NULL,
          fda_in INTEGER NOT NULL,
          has_target INTEGER NOT NULL,
          has_psss INTEGER NOT NULL,
          has_ps INTEGER NOT NULL,
          has_vms INTEGER NOT NULL DEFAULT 0
        ) WITHOUT ROWID;
        CREATE TABLE vms_reports(primaryid TEXT PRIMARY KEY) WITHOUT ROWID;
        CREATE TABLE report_pt(
          primaryid TEXT NOT NULL,
          pt_name TEXT NOT NULL,
          PRIMARY KEY(primaryid, pt_name),
          FOREIGN KEY(primaryid) REFERENCES report_flags(primaryid)
        ) WITHOUT ROWID;
        """
    )
    return connection


def build_report_flags(
    connection: sqlite3.Connection,
    demo_files: list[Path],
    target: set[str],
    psss: set[str],
    ps: set[str],
    profile: dict[str, int],
) -> None:
    sql = "INSERT OR IGNORE INTO report_flags(primaryid,female,init_in,fda_in,has_target,has_psss,has_ps) VALUES (?,?,?,?,?,?,?)"
    for path in demo_files:
        parquet = pq.ParquetFile(path)
        for batch in parquet.iter_batches(
            columns=["PRIMARYID", "INIT_FDA_DT", "FDA_DT", "SEX"], batch_size=250_000
        ):
            frame = batch.to_pandas()
            profile["demo_rows_scanned"] += len(frame)
            ids = normalize_ids(frame["PRIMARYID"])
            init = parse_dates(frame["INIT_FDA_DT"])
            fda = parse_dates(frame["FDA_DT"])
            init_in = init.between(START_DATE, END_DATE, inclusive="both")
            fda_in = fda.between(START_DATE, END_DATE, inclusive="both")
            female = normalize_text(frame["SEX"]).isin(FEMALE_VALUES)
            has_target = ids.isin(target)
            has_psss = ids.isin(psss)
            has_ps = ids.isin(ps)
            any_member = (
                (init_in & (has_psss | ~has_target))
                | (female & init_in & has_target)
                | (female & fda_in & (has_psss | ~has_target))
            ) & ids.ne("")
            selected = pd.DataFrame({
                "primaryid": ids.loc[any_member],
                "female": female.loc[any_member].astype(int),
                "init_in": init_in.loc[any_member].astype(int),
                "fda_in": fda_in.loc[any_member].astype(int),
                "has_target": has_target.loc[any_member].astype(int),
                "has_psss": has_psss.loc[any_member].astype(int),
                "has_ps": has_ps.loc[any_member].astype(int),
            })
            before = connection.total_changes
            connection.executemany(sql, selected.itertuples(index=False, name=None))
            inserted = connection.total_changes - before
            profile["report_flags_inserted"] += inserted
            profile["duplicate_demo_primaryids"] += len(selected) - inserted
            connection.commit()
        print(f"DEMO complete: {path.name}", flush=True)
    if profile["duplicate_demo_primaryids"]:
        raise RuntimeError(f"Duplicate DEMO PRIMARYIDs detected: {profile['duplicate_demo_primaryids']}")


def add_vms_flags(connection: sqlite3.Connection, indi_files: list[Path], profile: dict[str, int]) -> None:
    sql = "INSERT OR IGNORE INTO vms_reports(primaryid) VALUES (?)"
    for path in indi_files:
        parquet = pq.ParquetFile(path)
        for batch in parquet.iter_batches(columns=["PRIMARYID", "INDI_PT"], batch_size=300_000):
            frame = batch.to_pandas()
            profile["indi_rows_scanned"] += len(frame)
            ids = normalize_ids(frame["PRIMARYID"])
            terms = normalize_text(frame["INDI_PT"])
            selected = pd.DataFrame({"primaryid": ids.loc[terms.isin(VMS_TERMS) & ids.ne("")]})
            selected = selected.drop_duplicates()
            before = connection.total_changes
            connection.executemany(sql, selected.itertuples(index=False, name=None))
            profile["unique_vms_report_ids"] += connection.total_changes - before
            connection.commit()
        print(f"INDI complete: {path.name}", flush=True)
    connection.execute(
        "UPDATE report_flags SET has_vms=1 WHERE primaryid IN (SELECT primaryid FROM vms_reports)"
    )
    connection.commit()


def spec_totals(connection: sqlite3.Connection) -> dict[str, dict[str, int]]:
    totals: dict[str, dict[str, int]] = {}
    for spec_id, spec in SPECIFICATIONS.items():
        exposed = int(connection.execute(
            f"SELECT COUNT(*) FROM report_flags WHERE {spec['exposed']}"
        ).fetchone()[0])
        comparator = int(connection.execute(
            f"SELECT COUNT(*) FROM report_flags WHERE {spec['comparator']}"
        ).fetchone()[0])
        overlap = int(connection.execute(
            f"SELECT COUNT(*) FROM report_flags WHERE ({spec['exposed']}) AND ({spec['comparator']})"
        ).fetchone()[0])
        contaminated = int(connection.execute(
            f"SELECT COUNT(*) FROM report_flags WHERE ({spec['comparator']}) AND has_target=1"
        ).fetchone()[0])
        if overlap or contaminated:
            raise RuntimeError(f"{spec_id} membership QC failed: overlap={overlap}, contaminated={contaminated}")
        totals[spec_id] = {"exposed": exposed, "comparator": comparator}
    return totals


def load_reactions(
    connection: sqlite3.Connection, reac_files: list[Path], profile: dict[str, int]
) -> None:
    report_ids = {str(row[0]) for row in connection.execute("SELECT primaryid FROM report_flags")}
    sql = "INSERT OR IGNORE INTO report_pt(primaryid,pt_name) VALUES (?,?)"
    for path in reac_files:
        parquet = pq.ParquetFile(path)
        for batch in parquet.iter_batches(columns=["PRIMARYID", "PT"], batch_size=250_000):
            frame = batch.to_pandas()
            profile["reac_rows_scanned"] += len(frame)
            ids = normalize_ids(frame["PRIMARYID"])
            pts = normalize_pt(frame["PT"])
            valid = ids.ne("") & pts.ne("")
            profile["reac_rows_nonempty"] += int(valid.sum())
            joined = valid & ids.isin(report_ids)
            pairs = pd.DataFrame({
                "primaryid": ids.loc[joined], "pt_name": pts.loc[joined]
            }).drop_duplicates()
            profile["reac_rows_joined_before_dedup"] += int(joined.sum())
            profile["within_batch_duplicate_pairs"] += int(joined.sum()) - len(pairs)
            before = connection.total_changes
            connection.executemany(sql, pairs.itertuples(index=False, name=None))
            inserted = connection.total_changes - before
            profile["unique_report_pt_pairs"] += inserted
            profile["cross_batch_duplicate_pairs"] += len(pairs) - inserted
            connection.commit()
        print(f"REAC complete: {path.name}", flush=True)
    del report_ids
    connection.execute("CREATE INDEX report_pt_pt_idx ON report_pt(pt_name)")
    connection.execute("CREATE TABLE reports_with_pt(primaryid TEXT PRIMARY KEY) WITHOUT ROWID")
    connection.execute("INSERT INTO reports_with_pt SELECT DISTINCT primaryid FROM report_pt")
    connection.commit()


def aggregate_pt_counts(connection: sqlite3.Connection) -> list[tuple]:
    columns: list[str] = []
    for spec_id, spec in SPECIFICATIONS.items():
        columns.append(f"SUM(CASE WHEN {spec['exposed']} THEN 1 ELSE 0 END) AS a_{spec_id}")
        columns.append(f"SUM(CASE WHEN {spec['comparator']} THEN 1 ELSE 0 END) AS c_{spec_id}")
    sql = (
        "SELECT rp.pt_name, " + ", ".join(columns)
        + " FROM report_pt rp JOIN report_flags f ON f.primaryid=rp.primaryid"
        + " GROUP BY rp.pt_name ORDER BY rp.pt_name"
    )
    return list(connection.execute(sql))


def build_pt_results(
    count_rows: list[tuple], totals: dict[str, dict[str, int]], rules: list[PTRule]
) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for values in count_rows:
        pt_name = str(values[0])
        stratum, rule_id, eligible, note = classify_pt(pt_name, rules)
        counts = values[1:]
        for index, spec_id in enumerate(SPEC_IDS):
            a, c = int(counts[index * 2]), int(counts[index * 2 + 1])
            effect = effect_row(a, c, totals[spec_id]["exposed"], totals[spec_id]["comparator"])
            rows.append({
                "analysis_id": ANALYSIS_ID,
                "plan_id": PLAN_ID,
                "specification_id": spec_id,
                "specification_label": SPECIFICATIONS[spec_id]["label"],
                "pt_name": pt_name,
                "analysis_stratum": stratum,
                "classification_rule": rule_id,
                "novel_candidate_eligible": eligible,
                "classification_note": note,
                "pt_in_specification_universe": int(a + c > 0),
                "a_exposed_with_pt": a,
                "c_comparator_with_pt": c,
                "exposed_reports": totals[spec_id]["exposed"],
                "comparator_reports": totals[spec_id]["comparator"],
                **effect,
                "interpretation_boundary": "reporting disproportionality only; not incidence risk causality or comparative safety",
            })
    return pd.DataFrame(rows).sort_values(["specification_id", "pt_name"]).reset_index(drop=True)


def stability_label(n: int) -> str:
    if n == 6:
        return "invariant_positive"
    if n == 5:
        return "near_invariant_positive"
    if 2 <= n <= 4:
        return "variable_positive"
    if n == 1:
        return "specification_specific_positive"
    return "not_positive_in_any_specification"


def build_signal_outputs(results: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    summary_rows: list[dict[str, object]] = []
    for spec_id in SPEC_IDS:
        work = results[results["specification_id"] == spec_id]
        layers = {
            "clinical_ae": work["analysis_stratum"].eq("clinical_ae"),
            "special_situations_all": work["analysis_stratum"].str.startswith("special_"),
            "label_control_liver": work["analysis_stratum"].eq("label_control_liver"),
            "all_PTs": pd.Series(True, index=work.index),
        }
        for layer, mask in layers.items():
            subset = work.loc[mask]
            summary_rows.append({
                "specification_id": spec_id,
                "specification_label": SPECIFICATIONS[spec_id]["label"],
                "analysis_layer": layer,
                "pt_universe_count": int(subset["pt_in_specification_universe"].sum()),
                "positive_descriptor_count": int(subset["signal"].sum()),
            })
    summary = pd.DataFrame(summary_rows)

    positive_sets = {
        spec_id: set(results.loc[
            results["specification_id"].eq(spec_id)
            & results["analysis_stratum"].eq("clinical_ae")
            & results["signal"].eq(1), "pt_name"
        ]) for spec_id in SPEC_IDS
    }
    jaccard_rows: list[dict[str, object]] = []
    for left, right in itertools.combinations(SPEC_IDS, 2):
        intersection = positive_sets[left] & positive_sets[right]
        union = positive_sets[left] | positive_sets[right]
        jaccard_rows.append({
            "specification_1": left,
            "specification_2": right,
            "positive_count_1": len(positive_sets[left]),
            "positive_count_2": len(positive_sets[right]),
            "intersection_count": len(intersection),
            "union_count": len(union),
            "jaccard_similarity": (len(intersection) / len(union)) if union else None,
            "both_sets_empty": int(not union),
        })
    jaccard = pd.DataFrame(jaccard_rows)

    union_positive = set().union(*positive_sets.values())
    lookup = results.set_index(["pt_name", "specification_id"])
    status_rows: list[dict[str, object]] = []
    for pt_name in sorted(union_positive):
        row: dict[str, object] = {"pt_name": pt_name}
        n_positive = 0
        for spec_id in SPEC_IDS:
            value = lookup.loc[(pt_name, spec_id)]
            row[f"{spec_id}_state"] = value["threshold_state"]
            row[f"{spec_id}_a"] = int(value["a_exposed_with_pt"])
            row[f"{spec_id}_c"] = int(value["c_comparator_with_pt"])
            row[f"{spec_id}_ROR"] = value["ROR"]
            row[f"{spec_id}_lower95CI"] = value["ROR_95CI_lower"]
            row[f"{spec_id}_positive"] = int(value["signal"])
            n_positive += int(value["signal"])
        row["n_positive_specifications"] = n_positive
        row["stability_label"] = stability_label(n_positive)
        status_rows.append(row)
    status = pd.DataFrame(status_rows).sort_values(
        ["n_positive_specifications", "S0_positive", "pt_name"],
        ascending=[False, False, True],
    )
    return summary, jaccard, status


def transition_class(s0: str, comparison: str) -> str:
    if s0 == "positive" and comparison == "positive":
        return "retained_positive"
    if s0 == "positive":
        return {
            "not_observed": "lost_absent_from_spec_universe",
            "zero_exposed": "lost_zero_exposed_case",
            "insufficient_exposed_cases": "lost_case_threshold",
            "estimate_not_above_one": "lost_direction_threshold",
            "interval_crosses_one": "lost_interval_threshold",
        }.get(comparison, "qc_stop")
    if comparison == "positive":
        return "gained_positive"
    valid = {
        "not_observed", "zero_exposed", "insufficient_exposed_cases",
        "estimate_not_above_one", "interval_crosses_one",
    }
    return "nonpositive_both" if s0 in valid and comparison in valid else "qc_stop"


def build_transitions(results: pd.DataFrame) -> pd.DataFrame:
    lookup = results.set_index(["pt_name", "specification_id"])
    meta = results.drop_duplicates("pt_name").set_index("pt_name")
    rows: list[dict[str, object]] = []
    positive = set(results.loc[results["signal"].eq(1), "pt_name"])
    for pt_name in sorted(meta.index):
        base = lookup.loc[(pt_name, "S0")]
        in_positive_union = int(
            pt_name in positive
            and meta.loc[pt_name, "analysis_stratum"] == "clinical_ae"
        )
        for spec_id in SPEC_IDS[1:]:
            comp = lookup.loc[(pt_name, spec_id)]
            classification = transition_class(str(base["threshold_state"]), str(comp["threshold_state"]))
            rows.append({
                "pt_name": pt_name,
                "analysis_stratum": meta.loc[pt_name, "analysis_stratum"],
                "comparison": f"S0_to_{spec_id}",
                "comparison_specification": spec_id,
                "s0_state": base["threshold_state"],
                "comparison_state": comp["threshold_state"],
                "transition_class": classification,
                "s0_a": int(base["a_exposed_with_pt"]),
                "comparison_a": int(comp["a_exposed_with_pt"]),
                "s0_ROR": base["ROR"],
                "comparison_ROR": comp["ROR"],
                "in_clinical_positive_union": in_positive_union,
                "interpretation_boundary": "descriptive threshold transition; not a formal interaction test",
            })
    return pd.DataFrame(rows)


def membership_summary(
    connection: sqlite3.Connection,
    totals: dict[str, dict[str, int]],
    results: pd.DataFrame,
) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for spec_id, spec in SPECIFICATIONS.items():
        with_pt_exposed = int(connection.execute(
            f"SELECT COUNT(*) FROM reports_with_pt r JOIN report_flags f ON f.primaryid=r.primaryid WHERE {spec['exposed']}"
        ).fetchone()[0])
        with_pt_comparator = int(connection.execute(
            f"SELECT COUNT(*) FROM reports_with_pt r JOIN report_flags f ON f.primaryid=r.primaryid WHERE {spec['comparator']}"
        ).fetchone()[0])
        subset = results[results["specification_id"].eq(spec_id)]
        rows.append({
            "specification_id": spec_id,
            "specification_label": spec["label"],
            "exposed_reports": totals[spec_id]["exposed"],
            "comparator_reports": totals[spec_id]["comparator"],
            "total_reports": totals[spec_id]["exposed"] + totals[spec_id]["comparator"],
            "exposed_reports_with_at_least_one_PT": with_pt_exposed,
            "comparator_reports_with_at_least_one_PT": with_pt_comparator,
            "exposed_reports_without_PT": totals[spec_id]["exposed"] - with_pt_exposed,
            "comparator_reports_without_PT": totals[spec_id]["comparator"] - with_pt_comparator,
            "report_PT_pairs": int((subset["a_exposed_with_pt"] + subset["c_comparator_with_pt"]).sum()),
            "PT_universe_count": int(subset["pt_in_specification_universe"].sum()),
        })
    return pd.DataFrame(rows)


def load_frozen_candidates() -> tuple[list[dict[str, str]], dict[str, list[str]]]:
    definitions_path = ROOT / "config/frozen_candidate_definitions.csv"
    pts_path = ROOT / "config/frozen_pt_sets.csv"
    with definitions_path.open(encoding="utf-8-sig", newline="") as handle:
        definitions = sorted(csv.DictReader(handle), key=lambda row: int(row["global_freeze_order"]))
        definitions = list(definitions)
    pt_sets: dict[str, list[str]] = defaultdict(list)
    with pts_path.open(encoding="utf-8-sig", newline="") as handle:
        for row in sorted(
            csv.DictReader(handle),
            key=lambda item: (int(item["global_freeze_order"]), int(item["pt_order_within_domain"])),
        ):
            pt_sets[row["candidate_id"]].append(row["pt_name"])
    if len(definitions) != 15 or sum(len(values) for values in pt_sets.values()) != 19:
        raise RuntimeError("Frozen 15-domain/19-PT structure not recovered")
    return definitions, dict(pt_sets)


def candidate_context(
    connection: sqlite3.Connection,
    results: pd.DataFrame,
    totals: dict[str, dict[str, int]],
) -> pd.DataFrame:
    definitions, pt_sets = load_frozen_candidates()
    lookup = results.set_index(["pt_name", "specification_id"])
    rows: list[dict[str, object]] = []
    for definition in definitions:
        candidate_id = definition["candidate_id"]
        pts = pt_sets[candidate_id]
        for pt_order, pt_name in enumerate(pts, start=1):
            for spec_id in SPEC_IDS:
                value = lookup.loc[(pt_name, spec_id)]
                rows.append({
                    "global_freeze_order": int(definition["global_freeze_order"]),
                    "candidate_id": candidate_id,
                    "candidate_domain": definition["candidate_domain"],
                    "frozen_role": definition["frozen_role"],
                    "context_level": "component_PT",
                    "component_order": pt_order,
                    "component_pts": pt_name,
                    "specification_id": spec_id,
                    "a_exposed_with_event": int(value["a_exposed_with_pt"]),
                    "b_exposed_without_event": int(value["b_exposed_without_pt"]),
                    "c_comparator_with_event": int(value["c_comparator_with_pt"]),
                    "d_comparator_without_event": int(value["d_comparator_without_pt"]),
                    "ROR": value["ROR"],
                    "ROR_95CI_lower": value["ROR_95CI_lower"],
                    "ROR_95CI_upper": value["ROR_95CI_upper"],
                    "positive_descriptor": int(value["signal"]),
                    "threshold_state": value["threshold_state"],
                    "interpretation_boundary": "secondary frozen-candidate context; cannot modify freeze",
                })
        placeholders = ",".join("?" for _ in pts)
        columns: list[str] = []
        for spec_id, spec in SPECIFICATIONS.items():
            columns.append(f"SUM(CASE WHEN {spec['exposed']} THEN 1 ELSE 0 END)")
            columns.append(f"SUM(CASE WHEN {spec['comparator']} THEN 1 ELSE 0 END)")
        query = (
            "SELECT " + ",".join(columns)
            + f" FROM (SELECT DISTINCT primaryid FROM report_pt WHERE pt_name IN ({placeholders})) e"
            + " JOIN report_flags f ON f.primaryid=e.primaryid"
        )
        counts = connection.execute(query, pts).fetchone()
        for index, spec_id in enumerate(SPEC_IDS):
            a, c = int(counts[index * 2] or 0), int(counts[index * 2 + 1] or 0)
            effect = effect_row(a, c, totals[spec_id]["exposed"], totals[spec_id]["comparator"])
            rows.append({
                "global_freeze_order": int(definition["global_freeze_order"]),
                "candidate_id": candidate_id,
                "candidate_domain": definition["candidate_domain"],
                "frozen_role": definition["frozen_role"],
                "context_level": "candidate_domain_union",
                "component_order": 0,
                "component_pts": "; ".join(pts),
                "specification_id": spec_id,
                "a_exposed_with_event": a,
                "b_exposed_without_event": effect["b_exposed_without_pt"],
                "c_comparator_with_event": c,
                "d_comparator_without_event": effect["d_comparator_without_pt"],
                "ROR": effect["ROR"],
                "ROR_95CI_lower": effect["ROR_95CI_lower"],
                "ROR_95CI_upper": effect["ROR_95CI_upper"],
                "positive_descriptor": effect["signal"],
                "threshold_state": effect["threshold_state"],
                "interpretation_boundary": "secondary frozen-candidate context; cannot modify freeze",
            })
    return pd.DataFrame(rows).sort_values(
        ["global_freeze_order", "context_level", "component_order", "specification_id"]
    )
