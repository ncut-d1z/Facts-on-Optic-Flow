#!/usr/bin/env python3
"""Post-hoc quality diagnostics. Does not change success or original metrics."""
from pathlib import Path
import argparse
import csv
import json
import math


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--audit-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--baseline-root", type=Path)
    args = parser.parse_args()
    audit = args.audit_dir.resolve()
    protocol = json.loads((audit / "protocol.json").read_text())
    baseline = args.baseline_root or Path(protocol["baseline_root"])
    rows = read_csv(audit / "summary.csv")
    output = []
    for row in rows:
        measured = read_csv(baseline / row["input_path"])
        truth = read_csv(baseline / row["truth_path"])
        assert len(measured) == len(truth) == 100
        assert all(a["id"] == b["id"] for a, b in zip(measured, truth))
        observed_energy = math.fsum(float(r["p_" + axis]) ** 2 for r in measured for axis in "xyz")
        truth_residual = math.fsum((float(a["p_" + axis]) - float(b["p_true_" + axis])) ** 2
                                   for a, b in zip(measured, truth) for axis in "xyz")
        true_objective = truth_residual / observed_energy
        estimated_objective = float(row["extended_candidate_objective_work"])
        entry = {key: row[key] for key in ("scan_index", "fov_deg", "trial_index", "extended_status")}
        entry.update(truth_parameters_objective_work=true_objective,
                     estimated_candidate_objective_work=estimated_objective,
                     estimated_candidate_minus_true_objective=estimated_objective - true_objective,
                     objective_comparison_margin=1e-8,
                     converged_objective_above_truth=(
                         row["extended_status"] == "Converged" and estimated_objective > true_objective + 1e-8))
        entry["success_has_negative_nearness"] = (
            row["extended_status"] == "Converged" and float(row["extended_negative_mu_count"]) > 0)
        output.append(entry)
    write_csv(audit / "quality_diagnostics.csv", output)
    counts = []
    for fov in protocol["fov_grid_deg"]:
        selected = [r for r in output if float(r["fov_deg"]) == fov]
        main_rows = [r for r in rows if float(r["fov_deg"]) == fov]
        converged = [r for r in main_rows if r["extended_status"] == "Converged"]
        failures = [r for r in main_rows if r["extended_status"] == "IterationLimit"]
        entry = dict(fov_deg=fov, n_success=len(converged),
                     success_has_negative_nearness=sum(r["success_has_negative_nearness"] for r in selected),
                     success_correlation_below_90pct=sum(float(r["extended_paper_nearness_correlation_pct"]) < 90 for r in converged),
                     success_negative_correlation=sum(float(r["extended_paper_nearness_correlation_pct"]) < 0 for r in converged),
                     success_objective_worse_than_truth=sum(r["converged_objective_above_truth"] for r in selected),
                     n_iteration_limit=len(failures))
        for name, threshold in (("e_E", 1e-10), ("e_t", 1e-10), ("e_R", 1e-10), ("e_mu", 1e-10), ("e_g", 1e-8)):
            entry["last_" + name + "_violations"] = sum(float(r["extended_candidate_" + name]) > threshold for r in failures)
        counts.append(entry)
    write_csv(audit / "quality_counts.csv", counts)
    print(json.dumps(counts, indent=2))


if __name__ == "__main__":
    main()
