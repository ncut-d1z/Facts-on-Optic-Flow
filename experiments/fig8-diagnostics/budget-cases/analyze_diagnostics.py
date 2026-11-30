#!/usr/bin/env python3
"""Recompute Fig. 8 diagnostic summaries; reads original data but never writes it."""
from pathlib import Path
import csv
import hashlib
import json
import math


ROOT = Path(__file__).resolve().parent


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    results = json.loads((ROOT / "results.json").read_text())
    protocol = json.loads((ROOT / "protocol.json").read_text())
    assert len(results) == 54
    checks = []
    shape = []
    for row in results:
        source = Path(row["source_dir"])
        output = Path(row["output_dir"])
        assert sha(Path(row["input_path"])) == row["input_sha256"]
        if row["noise_mode"] == "original_5pct" and row["max_iterations"] == 2000:
            check = {key: row[key] for key in ("fov_deg", "trial_index")}
            check["input_sha256_unchanged"] = True
            check["byte_identical_to_original"] = {
                name: (source / name).read_bytes() == (output / name).read_bytes()
                for name in ("estimate.csv", "features.csv", "iterations.csv")
            }
            assert all(check["byte_identical_to_original"].values())
            checks.append(check)
        truth = read_csv(source / "truth_features.csv")
        estimated = read_csv(output / "features.csv")
        assert len(truth) == len(estimated) == 100
        assert all(a["id"] == b["id"] for a, b in zip(truth, estimated))
        mu_true = [float(item["mu_true"]) for item in truth]
        mu_est = [float(item["mu_est"]) for item in estimated]
        # No points are discarded. Early failed candidates can have negative
        # nearness, and a negative ratio mean is explicitly marked below.
        assert all(value > 0 for value in mu_true)
        assert all(math.isfinite(value) and value != 0 for value in mu_est)
        ratio = [true / est for true, est in zip(mu_true, mu_est)]
        mean = math.fsum(ratio) / len(ratio)
        assert mean != 0
        stddev = math.sqrt(math.fsum((value - mean) ** 2 for value in ratio) / len(ratio))
        scale = math.fsum(t * e for t, e in zip(mu_true, mu_est)) / math.fsum(e * e for e in mu_est)
        scaled_rmse = 100 * math.sqrt(math.fsum(((scale * e - t) / t) ** 2 for t, e in zip(mu_true, mu_est)) / len(mu_est))
        entry = {key: row[key] for key in (
            "fov_deg", "trial_index", "noise_mode", "max_iterations", "status", "iterations", "candidate_only"
        )}
        entry.update(
            candidate_scatter_pct=100 * stddev / mean,
            candidate_scatter_status="Valid" if mean > 0 else "NonphysicalRatio",
            candidate_ratio_mean=mean,
            candidate_best_scale=scale,
            candidate_nearness_relative_rmse_after_best_scale_pct=scaled_rmse,
        )
        shape.append(entry)
    (ROOT / "baseline_consistency.json").write_text(json.dumps(checks, indent=2) + "\n")
    with (ROOT / "shape_diagnostics.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(shape[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(shape)
    counts = []
    for fov in (4, 8, 16):
        for noise in ("original_5pct", "no_noise"):
            for cap in (2000, 20000, 200000):
                selected = [r for r in results if (r["fov_deg"], r["noise_mode"], r["max_iterations"]) == (fov, noise, cap)]
                assert len(selected) == 3
                counts.append(dict(fov_deg=fov, noise_mode=noise, max_iterations=cap, attempted=3,
                                   converged=sum(r["status"] == "Converged" for r in selected),
                                   iteration_limit=sum(r["status"] == "IterationLimit" for r in selected)))
    with (ROOT / "success_counts.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(counts[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(counts)
    source = Path(protocol["source_manifest"]).parents[2] / "src/solver.cpp"
    assert sha(source) == protocol["solver_source_sha256"]
    print(json.dumps({"cases": len(results), "baseline_byte_identical_cases": len(checks),
                      "source_unchanged": True, "all_recorded_input_hashes_unchanged": True}))


if __name__ == "__main__":
    main()
