#!/usr/bin/env python3
"""Complete fixed-budget Fig. 8 audit using original C++ libraries and stdlib."""
from pathlib import Path
import argparse
import concurrent.futures
import configparser
import csv
import datetime
import hashlib
import io
import json
import math
import subprocess
import time

PROTOCOL = "fig8-budget-audit-v1"
FOV_GRID = [2, 4, 8, 16, 32, 64, 128, 180, 256, 360]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    assert rows
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def quantile(values, p):
    ordered = sorted(values)
    position = (len(ordered) - 1) * p
    lower = math.floor(position)
    upper = math.ceil(position)
    return ordered[lower] + (position - lower) * (ordered[upper] - ordered[lower])


def comparison(rows):
    result = []
    for scan, fov in enumerate(FOV_GRID):
        selected = [row for row in rows if row["scan_index"] == scan]
        assert len(selected) == 200
        for budget, maximum in (("baseline", 2000), ("extended", 200000)):
            n_success = sum(row[budget + "_status"] in ("Converged", "RotationOnlySolved") for row in selected)
            n_limit = sum(row[budget + "_status"] == "IterationLimit" for row in selected)
            entry = dict(budget=budget, max_iterations=maximum, scan_index=scan, fov_deg=fov,
                         n_attempted=200, n_success=n_success, n_iteration_limit=n_limit,
                         n_other_failed=200 - n_success - n_limit, success_rate_pct=n_success / 2)
            for short, metric in (("correlation", "paper_nearness_correlation_pct"),
                                  ("scatter", "paper_nearness_scatter_pct")):
                values = [float(row[budget + "_" + metric]) for row in selected
                          if row[budget + "_status"] in ("Converged", "RotationOnlySolved")
                          and row[budget + "_" + metric + "_status"] == "Valid"]
                entry.update({short + "_n_valid": len(values), short + "_n_excluded": 200 - len(values),
                              short + "_mean": math.fsum(values) / len(values) if values else "",
                              short + "_median": quantile(values, 0.5) if values else ""})
            iterations = [row[budget + "_iterations"] for row in selected]
            entry.update(iterations_median=quantile(iterations, 0.5),
                         iterations_p05=quantile(iterations, 0.05), iterations_p95=quantile(iterations, 0.95))
            result.append(entry)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--jobs", type=int, default=3)
    arguments = parser.parse_args()
    repo = arguments.repo_root.resolve()
    output = arguments.output_dir.resolve()
    baseline = repo / "results/paper-v1-final"
    driver = output / "budget_audit_driver"
    if (output / "protocol.json").exists() or (output / "runs").exists():
        raise SystemExit("Output already contains a run; select a fresh directory with the compiled driver.")
    assert driver.is_file()
    baseline_rows = read_csv(baseline / "fig08/trials.csv")
    assert len(baseline_rows) == 2000
    baseline_rows.sort(key=lambda r: (int(r["scan_index"]), int(r["trial_index"])))
    assert [(int(r["scan_index"]), int(r["trial_index"])) for r in baseline_rows] == [
        (scan, trial) for scan in range(10) for trial in range(200)
    ]
    original_manifest = configparser.ConfigParser()
    original_manifest.read(baseline / "manifest.ini")
    original_status = configparser.ConfigParser()
    original_status.read(baseline / "groups/g8/trials/s000/t000000/status.ini")
    inputs = []
    for original in baseline_rows:
        assert float(original["fov_deg"]) == FOV_GRID[int(original["scan_index"])]
        item = dict(scan_index=int(original["scan_index"]), fov_deg=float(original["fov_deg"]),
                    trial_index=int(original["trial_index"]), scene_seed=original["scene_seed"],
                    noise_seed=original["noise_seed"])
        for label, original_key in (("input", "observation_path"), ("truth", "truth_path"),
                                    ("truth_motion", "truth_motion_path")):
            item[label + "_path"] = original[original_key]
            item[label + "_sha256"] = sha(baseline / original[original_key])
        item["baseline_status"] = original["solver_status"]
        item["baseline_iterations"] = int(original["iterations"])
        inputs.append(item)
    write_csv(output / "inputs.csv", inputs)
    sources = sorted(list((repo / "src").glob("*.cpp")) + list((repo / "include/fof").glob("*.hpp")))
    frozen_sources = {path.relative_to(repo).as_posix(): sha(path) for path in sources}
    protocol = dict(
        protocol=PROTOCOL, purpose="Supplementary root-cause experiment; not a replacement of original Fig. 8",
        registered_at_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        baseline_root=str(baseline), source_revision=original_status["environment"]["source_revision"],
        source_dirty=original_status["environment"]["source_dirty"],
        baseline_manifest_sha256=sha(baseline / "manifest.ini"),
        baseline_fig08_trials_sha256=sha(baseline / "fig08/trials.csv"),
        baseline_file_index_sha256=sha(baseline / "file_index.csv"),
        input_index_sha256=sha(output / "inputs.csv"),
        frozen_source_sha256=frozen_sources,
        frozen_library_sha256={name: sha(repo / "build" / name) for name in ("libfof_core.a", "libfof_experiments.a")},
        driver_sha256=sha(driver), driver_source_sha256=sha(output / "budget_audit_driver.cpp"),
        runner_source_sha256=sha(Path(__file__).resolve()),
        build_environment=dict(original_status["environment"]),
        baseline_max_iterations=2000, extended_max_iterations=200000,
        solver_options=dict(original_status["solver_effective"]),
        fov_grid_deg=FOV_GRID, n_trials_per_fov=200, n_attempted=2000,
        initialization="Original default second-moment initialization independently rerun; no warm start",
        truth_access="Read only after solve() has returned; original evaluator is then used",
        raw_inputs="Relative to baseline_root; SHA-256 in inputs.csv and each input_reference.json; not duplicated",
        trace="record_trace=false; final_only", parallelism=arguments.jobs,
        aggregation="Only successful solver states AND metric_status=Valid; no failure or invalid-metric imputation",
        iteration_quantiles="All 200 attempts, including capped failures; linear interpolation at (n-1)*p",
        elapsed_budget_expectation_seconds=300,
    )
    protocol["solver_options"]["max_iterations"] = "200000"
    protocol["solver_options"]["record_trace"] = "false"
    (output / "protocol.json").write_text(json.dumps(protocol, indent=2) + "\n")
    started = time.monotonic()
    metrics = [key[:-7] for key in baseline_rows[0] if key.endswith("_status") and key not in ("solver_status", "orientation_status")]

    def run(index):
        original = baseline_rows[index]
        selected = inputs[index]
        source = (baseline / selected["input_path"]).parent
        destination = output / "runs" / f's{selected["scan_index"]:03}' / f't{selected["trial_index"]:06}'
        command = [str(driver), "--source-dir", str(source), "--output-dir", str(destination), "--max-iterations", "200000"]
        begin = time.monotonic()
        finished = subprocess.run(command, capture_output=True, text=True, timeout=45)
        if finished.returncode not in (0, 4, 5):
            raise RuntimeError(f"Driver failed: {command!r}\n{finished.stderr}")
        estimated = read_csv(destination / "estimate.csv")[0]
        status = configparser.ConfigParser()
        status.read(destination / "status.ini")
        metric_rows = {r["metric"]: r for r in read_csv(destination / "metrics.csv")}
        traces = read_csv(destination / "iterations.csv")
        timer = list(csv.DictReader(io.StringIO(finished.stdout)))[0]
        reference = dict(protocol=PROTOCOL, baseline_root_relative_to_repository="results/paper-v1-final",
                         **{k: selected[k] for k in selected if k.endswith("_path") or k.endswith("_sha256")})
        (destination / "input_reference.json").write_text(json.dumps(reference, indent=2) + "\n")
        result = dict(protocol=PROTOCOL, **selected)
        result["baseline_orientation_status"] = original["orientation_status"]
        result["extended_status"] = estimated["solver_status"]
        result["extended_orientation_status"] = estimated["orientation_status"]
        result["extended_iterations"] = int(estimated["iterations"])
        result["extended_solve_time_ms"] = 1000 * float(timer["solve_seconds"])
        result["extended_wall_seconds"] = time.monotonic() - begin
        result["extended_returncode"] = finished.returncode
        result["extended_candidate_only"] = estimated["candidate_only"]
        result["output_path"] = destination.relative_to(output).as_posix()
        result["geometry_rcond"] = original["geometry_rcond"]
        result["init_gap"] = original["init_gap"]
        for metric in metrics:
            result["baseline_" + metric] = original[metric]
            result["baseline_" + metric + "_status"] = original[metric + "_status"]
            result["extended_" + metric] = metric_rows[metric]["value"]
            result["extended_" + metric + "_status"] = metric_rows[metric]["metric_status"]
        for field in ("objective_work", "e_E", "e_t", "e_R", "e_mu", "e_g"):
            result["extended_candidate_" + field] = traces[-1][field] if traces else ""
        same = {}
        if original["solver_status"] != "IterationLimit":
            for filename in ("estimate.csv", "features.csv", "iterations.csv", "metrics.csv"):
                same[filename] = (source / filename).read_bytes() == (destination / filename).read_bytes()
            if not all(same.values()):
                raise RuntimeError(f"Changing cap changed an already-terminated baseline run: {source}, {same}")
        log = dict(scan_index=selected["scan_index"], trial_index=selected["trial_index"],
                   command=command, returncode=finished.returncode, stderr=finished.stderr,
                   unchanged_early_termination_files=same)
        return result, log

    results = []
    logs = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=arguments.jobs) as pool:
        futures = [pool.submit(run, index) for index in range(2000)]
        for future in concurrent.futures.as_completed(futures):
            result, log = future.result()
            results.append(result)
            logs.append(log)
            with (output / "progress.jsonl").open("a") as stream:
                stream.write(json.dumps(result) + "\n")
            if len(results) % 100 == 0:
                elapsed = time.monotonic() - started
                print(json.dumps(dict(completed=len(results), elapsed_seconds=elapsed,
                                      estimated_total_seconds=elapsed * 2000 / len(results),
                                      converged=sum(r["extended_status"] == "Converged" for r in results))), flush=True)
    results.sort(key=lambda row: (row["scan_index"], row["trial_index"]))
    logs.sort(key=lambda row: (row["scan_index"], row["trial_index"]))
    assert len(results) == 2000
    write_csv(output / "summary.csv", results)
    write_csv(output / "comparison.csv", comparison(results))
    (output / "commands.json").write_text(json.dumps(logs, indent=2) + "\n")
    for path, expected in frozen_sources.items():
        assert sha(repo / path) == expected
    for item in inputs:
        for label in ("input", "truth", "truth_motion"):
            assert sha(baseline / item[label + "_path"]) == item[label + "_sha256"]
    assert sha(baseline / "fig08/trials.csv") == protocol["baseline_fig08_trials_sha256"]
    completed = dict(completion="complete", protocol=PROTOCOL, baseline_max_iterations=2000,
                     extended_max_iterations=200000, n_attempted=2000,
                     baseline_source_revision=protocol["source_revision"], source_dirty=protocol["source_dirty"],
                     summary_sha256=sha(output / "summary.csv"), comparison_sha256=sha(output / "comparison.csv"),
                     protocol_sha256=sha(output / "protocol.json"),
                     extended_n_success=sum(r["extended_status"] == "Converged" for r in results),
                     extended_n_iteration_limit=sum(r["extended_status"] == "IterationLimit" for r in results),
                     extended_n_other_failed=sum(r["extended_status"] not in ("Converged", "IterationLimit") for r in results),
                     baseline_non_iteration_limit_cases_verified_byte_identical=sum(bool(log["unchanged_early_termination_files"]) for log in logs),
                     all_sources_and_original_inputs_unchanged=True, elapsed_seconds=time.monotonic() - started,
                     sum_solver_seconds=sum(r["extended_solve_time_ms"] for r in results) / 1000,
                     total_actual_iterations=sum(r["extended_iterations"] for r in results))
    (output / "COMPLETED.json").write_text(json.dumps(completed, indent=2) + "\n")
    print(json.dumps(completed), flush=True)


if __name__ == "__main__":
    main()
