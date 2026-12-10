"""Reproduce principal tables from the public, de-identified study data."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "Data"
TABLES = ROOT / "Results" / "Tables"

DOMAINS = {
    "Signal": "Signal/feasibility",
    "Attribution-Validation": "Target attribution/validation",
    "Pharmacodynamics": "Pharmacodynamic modulation",
    "Treatment-Monitoring": "Treatment response/monitoring",
    "Prognostic-Association": "Prognostic/clinical association",
    "Clinical-Utility": "Clinical utility/decision impact",
}


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"No rows to write for {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def ratio(numerator: int, denominator: int) -> float | str:
    return numerator / denominator if denominator else "NE"


def wilson_interval(successes: int, total: int, z: float = 1.959963984540054) -> tuple[float | str, float | str]:
    if total == 0:
        return "NE", "NE"
    proportion = successes / total
    denominator = 1 + z * z / total
    center = (proportion + z * z / (2 * total)) / denominator
    margin = z * math.sqrt(
        proportion * (1 - proportion) / total + z * z / (4 * total * total)
    ) / denominator
    return max(0.0, center - margin), min(1.0, center + margin)


def build_cue_counts(cues: list[dict[str, str]]) -> list[dict[str, object]]:
    rows = []
    for field, label in DOMAINS.items():
        abstract_column = f"Title-Abstract::CLAIM_TERMS::{label}"
        indexed_column = f"Title-Abstract-Index::CLAIM_TERMS::{label}"
        rows.append(
            {
                "Domain": field,
                "Title-Abstract-N": sum(int(row[abstract_column]) for row in cues),
                "Title-Abstract-Index-N": sum(int(row[indexed_column]) for row in cues),
                "Corpus-N": len(cues),
            }
        )
    return rows


def build_performance(
    labels: list[dict[str, str]], cues_by_pmid: dict[str, dict[str, str]]
) -> list[dict[str, object]]:
    results = []
    for field, label in DOMAINS.items():
        cue_column = f"Title-Abstract::CLAIM_TERMS::{label}"
        reference_column = f"Reference-{field}"
        counts = {"TP": 0, "FP": 0, "FN": 0, "TN": 0, "U": 0}
        for record in labels:
            predicted = int(cues_by_pmid[record["PMID"]][cue_column])
            reference = record[reference_column]
            if reference == "U":
                counts["U"] += 1
            elif reference == "1":
                counts["TP" if predicted else "FN"] += 1
            elif reference == "0":
                counts["FP" if predicted else "TN"] += 1
            else:
                raise ValueError(f"Unexpected reference label {reference!r}")

        assessable = counts["TP"] + counts["FP"] + counts["FN"] + counts["TN"]
        positive_reference = counts["TP"] + counts["FN"]
        predicted_positive = counts["TP"] + counts["FP"]
        sensitivity = ratio(counts["TP"], positive_reference)
        specificity = ratio(counts["TN"], counts["TN"] + counts["FP"])
        precision = ratio(counts["TP"], predicted_positive)
        f1_denominator = 2 * counts["TP"] + counts["FP"] + counts["FN"]
        f1 = ratio(2 * counts["TP"], f1_denominator)
        sensitivity_lower, sensitivity_upper = wilson_interval(
            counts["TP"], positive_reference
        )
        precision_lower, precision_upper = wilson_interval(
            counts["TP"], predicted_positive
        )
        results.append(
            {
                "Field": field,
                "Sample-N": len(labels),
                "Assessable-N": assessable,
                "Excluded-U-N": counts["U"],
                **{name: counts[name] for name in ("TP", "FP", "FN", "TN")},
                "Reference-Positive-N": positive_reference,
                "Predicted-Positive-N": predicted_positive,
                "Sensitivity": sensitivity,
                "Sensitivity-Lower95": sensitivity_lower,
                "Sensitivity-Upper95": sensitivity_upper,
                "Specificity": specificity,
                "Precision": precision,
                "Precision-Lower95": precision_lower,
                "Precision-Upper95": precision_upper,
                "F1": f1,
            }
        )
    return results


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    cues = read_csv(DATA / "Frozen-Cue-Flags.csv")
    labels = read_csv(DATA / "Reference-Labels.csv")
    paired_audit = read_csv(DATA / "Full-Text-Paired-Audit.csv")

    cue_pmids = [row["PMID"] for row in cues]
    listed_pmids = (DATA / "PubMed-PMID-List.txt").read_text(
        encoding="utf-8-sig"
    ).splitlines()
    label_pmids = [row["PMID"] for row in labels]
    if len(cue_pmids) != 508 or len(set(cue_pmids)) != 508:
        raise ValueError("Expected 508 unique PMID-level cue records.")
    if set(listed_pmids) != set(cue_pmids) or len(listed_pmids) != len(cue_pmids):
        raise ValueError("The PMID list must match the frozen cue dataset.")
    if len(label_pmids) != 99 or len(set(label_pmids)) != 99:
        raise ValueError("Expected 99 unique retained reference records.")
    cues_by_pmid = {row["PMID"]: row for row in cues}
    if not set(label_pmids).issubset(cues_by_pmid):
        raise ValueError("Every reference record must be present in the cue dataset.")

    cue_counts = build_cue_counts(cues)
    performance = build_performance(labels, cues_by_pmid)
    write_csv(TABLES / "Reproduced-Cue-Counts.csv", cue_counts)
    write_csv(TABLES / "Reproduced-Rule-Performance.csv", performance)

    audit_changes = sum(row["Changed"] == "1" for row in paired_audit)
    summary = {
        "retrieval_records": len(cues),
        "retained_reference_records": len(labels),
        "targeted_full_text_paired_ratings": len(paired_audit),
        "paired_ratings_changed": audit_changes,
        "performance": {
            row["Field"]: {
                key: row[key]
                for key in (
                    "TP",
                    "FP",
                    "FN",
                    "TN",
                    "Precision",
                    "Sensitivity",
                )
            }
            for row in performance
        },
    }
    (TABLES / "Reproduced-Summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(
        f"Reproduced cue counts and performance for {len(cues)} retrieval "
        f"records and {len(labels)} reference records."
    )


if __name__ == "__main__":
    main()
