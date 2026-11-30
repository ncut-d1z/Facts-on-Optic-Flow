#!/usr/bin/env python3
"""Render an independently labelled Fig.8 iteration-budget supplement.

Only stdlib and matplotlib are imported. The frozen paper-v1 results are read
without modification. This script requires the completed 2,000 paired trials
and independently checks the C++ evaluation aggregates before drawing.
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import platform
import statistics
import sys
from typing import Any


PROTOCOL = "fig8-budget-audit-v1"
FOVS = (2, 4, 8, 16, 32, 64, 128, 180, 256, 360)
BUDGETS = {"baseline": 2000, "extended": 200000}
METRICS = {
    "correlation": "paper_nearness_correlation_pct",
    "scatter": "paper_nearness_scatter_pct",
}
COLORS = {"baseline": "#22669E", "extended": "#CB6A20"}
LABELS = {
    "baseline": "Baseline: 2,000-iteration cap",
    "extended": "Supplement: 200,000-iteration cap",
}


class DataError(ValueError):
    pass


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def finite(value: str, context: str, *, optional: bool = False) -> float | None:
    if value == "" and optional:
        return None
    try:
        result = float(value)
    except (TypeError, ValueError) as error:
        raise DataError(f"{context}: invalid number {value!r}") from error
    if not math.isfinite(result):
        raise DataError(f"{context}: nonfinite values are not data")
    return result


def integer(value: str, context: str) -> int:
    number = finite(value, context)
    assert number is not None
    if number < 0 or number != int(number):
        raise DataError(f"{context}: expected a nonnegative integer")
    return int(number)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise DataError(f"{path}: missing or duplicate CSV header")
        rows = list(reader)
    if any(None in row or None in row.values() for row in rows):
        raise DataError(f"{path}: malformed CSV row")
    return rows


def quantile(values: list[float], p: float) -> float | None:
    if not values:
        return None
    ordered = sorted(values)
    index = (len(ordered) - 1) * p
    left, right = math.floor(index), math.ceil(index)
    fraction = index - left
    return ordered[left] * (1 - fraction) + ordered[right] * fraction


def values_stats(values: list[float]) -> dict[str, float | int | None]:
    return {
        "n": len(values),
        "mean": statistics.fmean(values) if values else None,
        "median": statistics.median(values) if values else None,
        "p05": quantile(values, 0.05),
        "p95": quantile(values, 0.95),
    }


def checked_relative_path(root: Path, text: str) -> Path:
    relative = Path(text)
    if relative.is_absolute() or ".." in relative.parts:
        raise DataError(f"Unsafe original input path: {text!r}")
    resolved = (root / relative).resolve()
    if not resolved.is_relative_to(root.resolve()):
        raise DataError(f"Input escapes baseline directory: {text!r}")
    if not resolved.is_file():
        raise DataError(f"Original input is missing: {resolved}")
    return resolved


def extract_metric(row: dict[str, str], budget: str, short: str) -> float | None:
    key = f"{budget}_{METRICS[short]}"
    status_key = key + "_status"
    if key not in row or status_key not in row:
        raise DataError(f"Missing paired metric fields: {key}")
    metric_status = row[status_key]
    if not metric_status:
        raise DataError(f"{status_key}: empty metric status")
    value = finite(row[key], key, optional=True)
    successful = row[f"{budget}_status"] == "Converged"
    if not successful:
        if value is not None or metric_status == "Valid":
            raise DataError(f"{key}: failed-solver measurement must be absent")
        return None
    if metric_status != "Valid":
        if value is not None and metric_status != "NonphysicalRatio":
            raise DataError(f"{key}: unexpected number with status {metric_status}")
        return None
    if value is None:
        raise DataError(f"{key}: Valid metric is blank")
    if short == "correlation" and not -100.000000001 <= value <= 100.000000001:
        raise DataError(f"{key}: Pearson correlation outside [-100,100]")
    if short == "scatter" and value < 0:
        raise DataError(f"{key}: negative scatter cannot be Valid")
    return value


def verify_completion(completed: dict[str, Any]) -> None:
    expected = {
        "completion": "complete",
        "protocol": PROTOCOL,
        "baseline_max_iterations": 2000,
        "extended_max_iterations": 200000,
        "n_attempted": 2000,
    }
    for key, value in expected.items():
        if completed.get(key) != value:
            raise DataError(f"COMPLETED.json: expected {key}={value!r}")


def close_value(actual: str, expected: float | int | None, context: str) -> None:
    value = finite(actual, context, optional=True)
    if expected is None:
        if value is not None:
            raise DataError(f"{context}: aggregate must remain blank")
    elif value is None or not math.isclose(value, expected, rel_tol=2e-11, abs_tol=2e-10):
        raise DataError(f"{context}: {value!r} disagrees with recomputed {expected!r}")


def load_and_validate(
    input_dir: Path, baseline_root: Path,
) -> tuple[dict[str, Any], dict[str, dict[int, dict[str, Any]]], list[dict[str, Any]]]:
    completed_path = input_dir / "COMPLETED.json"
    with completed_path.open(encoding="utf-8") as stream:
        completed = json.load(stream)
    verify_completion(completed)
    summary_path, comparison_path = input_dir / "summary.csv", input_dir / "comparison.csv"
    trials, comparison = read_csv(summary_path), read_csv(comparison_path)
    if len(trials) != 2000 or len(comparison) != 20:
        raise DataError("Expected exactly 2,000 paired trials and 20 aggregate rows")
    baseline_trials_path = baseline_root / "fig08" / "trials.csv"
    baseline_rows = read_csv(baseline_trials_path)
    baseline_index = {
        (integer(row["scan_index"], "baseline scan"),
         integer(row["trial_index"], "baseline trial")): row
        for row in baseline_rows
    }
    if len(baseline_rows) != 2000 or len(baseline_index) != 2000:
        raise DataError("Frozen baseline must contain 2,000 unique Fig.8 trials")
    grouped: dict[int, list[dict[str, str]]] = {scan: [] for scan in range(10)}
    seen = set()
    observation_digest = hashlib.sha256()
    for row in trials:
        scan = integer(row["scan_index"], "scan_index")
        trial = integer(row["trial_index"], "trial_index")
        fov = finite(row["fov_deg"], "fov_deg")
        if scan >= len(FOVS) or fov != FOVS[scan] or trial >= 200:
            raise DataError("Unexpected FOV/scan/trial index in paired trials")
        if (scan, trial) in seen:
            raise DataError("Duplicate paired scan/trial identifier")
        seen.add((scan, trial))
        frozen = baseline_index.get((scan, trial))
        if frozen is None or row["baseline_status"] != frozen["solver_status"]:
            raise DataError("Paired baseline status disagrees with frozen paper-v1")
        if row["input_path"] != frozen["observation_path"]:
            raise DataError("Paired input does not refer to its frozen baseline trial")
        close_value(row["baseline_iterations"], integer(frozen["iterations"], "frozen iterations"),
                    "baseline iterations")
        for metric in METRICS.values():
            if row[f"baseline_{metric}_status"] != frozen[f"{metric}_status"]:
                raise DataError(f"Paired baseline {metric} status disagrees with frozen paper-v1")
            close_value(row[f"baseline_{metric}"], finite(frozen[metric], metric, optional=True),
                        f"baseline {metric}")
        source = checked_relative_path(baseline_root, row["input_path"])
        input_hash = sha256(source)
        if input_hash != row["input_sha256"]:
            raise DataError(f"Saved input hash mismatch: {source}")
        observation_digest.update(f"{scan},{trial},{row['input_path']},{input_hash}\n".encode())
        for budget, maximum in BUDGETS.items():
            status = row[f"{budget}_status"]
            if not status or status == "RotationOnlySolved":
                raise DataError("Fig.8 requires the joint solver, not a rotation-only prior")
            iterations = integer(row[f"{budget}_iterations"], f"{budget}_iterations")
            if iterations > maximum:
                raise DataError(f"{budget}: recorded iterations exceed the declared cap")
            if status in {"IterationLimit", "MaxIterations"} and iterations != maximum:
                raise DataError(f"{budget}: iteration-limit record did not reach its cap")
            for short in METRICS:
                extract_metric(row, budget, short)
        grouped[scan].append(row)
    if len(seen) != 2000 or any(len(rows) != 200 for rows in grouped.values()):
        raise DataError("Incomplete or uneven paired scan data")

    aggregate: dict[str, dict[int, dict[str, Any]]] = {budget: {} for budget in BUDGETS}
    for budget in BUDGETS:
        for scan, rows in grouped.items():
            successes = sum(row[f"{budget}_status"] == "Converged" for row in rows)
            limits = sum(row[f"{budget}_status"] in {"IterationLimit", "MaxIterations"} for row in rows)
            result: dict[str, Any] = {
                "budget": budget, "max_iterations": BUDGETS[budget],
                "scan_index": scan, "fov_deg": FOVS[scan], "n_attempted": len(rows),
                "n_success": successes, "n_iteration_limit": limits,
                "n_other_failed": len(rows) - successes - limits,
                "success_rate_pct": 100.0 * successes / len(rows),
            }
            for short in METRICS:
                values = [value for row in rows
                          if (value := extract_metric(row, budget, short)) is not None]
                stats = values_stats(values)
                result[f"{short}_values"] = values
                result[f"{short}_n_valid"] = len(values)
                result[f"{short}_n_excluded"] = len(rows) - len(values)
                for key in ("mean", "median", "p05", "p95"):
                    result[f"{short}_{key}"] = stats[key]
                result[f"{short}_n_nonphysical"] = sum(
                    row[f"{budget}_status"] == "Converged" and
                    row[f"{budget}_{METRICS[short]}_status"] == "NonphysicalRatio"
                    for row in rows)
            iteration_values = [float(integer(row[f"{budget}_iterations"], "iterations")) for row in rows]
            iteration_stats = values_stats(iteration_values)
            for key in ("median", "p05", "p95"):
                result[f"iterations_{key}"] = iteration_stats[key]
            aggregate[budget][scan] = result

    check_fields = (
        "max_iterations", "scan_index", "fov_deg", "n_attempted", "n_success",
        "n_iteration_limit", "n_other_failed", "success_rate_pct",
        "correlation_n_valid", "correlation_n_excluded", "correlation_mean",
        "correlation_median", "scatter_n_valid", "scatter_n_excluded",
        "scatter_mean", "scatter_median", "iterations_median",
        "iterations_p05", "iterations_p95",
    )
    comparison_seen = set()
    for row in comparison:
        budget = row["budget"]
        scan = integer(row["scan_index"], "comparison scan_index")
        if budget not in BUDGETS or scan not in aggregate[budget] or (budget, scan) in comparison_seen:
            raise DataError("Unexpected/duplicate comparison row")
        comparison_seen.add((budget, scan))
        for field in check_fields:
            close_value(row[field], aggregate[budget][scan][field], f"{budget}/{scan}/{field}")
    if len(comparison_seen) != 20:
        raise DataError("Comparison table does not cover both budgets")

    source_files = [
        {"path": str(path), "size_bytes": path.stat().st_size, "sha256": sha256(path)}
        for path in (completed_path, summary_path, comparison_path, baseline_trials_path)
    ]
    for filename, key in (("summary.csv", "summary_sha256"), ("comparison.csv", "comparison_sha256")):
        if key in completed and completed[key] != sha256(input_dir / filename):
            raise DataError(f"COMPLETED.json: {filename} hash mismatch")
    baseline_manifest = baseline_root / "manifest.ini"
    if baseline_manifest.exists():
        source_files.append({
            "path": str(baseline_manifest),
            "size_bytes": baseline_manifest.stat().st_size,
            "sha256": sha256(baseline_manifest),
        })
    validation = {
        "status": "Passed",
        "paired_trial_count": 2000,
        "original_observations_verified": 2000,
        "ordered_observation_index_sha256": observation_digest.hexdigest(),
        "all_20_aggregate_rows_recomputed": True,
        "failure_values_not_imputed": True,
        "iterations_include_all_attempts": True,
        "metric_statistics_conditional_on_solver_and_metric_validity": True,
        "scope": "Data consistency only; not a proof of correct recovery or global optimality.",
        "completed_record": completed,
    }
    return validation, aggregate, source_files


def point(value: float | int | None) -> float:
    return float(value) if value is not None else math.nan


def render(
    output_dir: Path, aggregate: dict[str, dict[int, dict[str, Any]]], dpi: int,
) -> tuple[list[Path], str]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import NullFormatter, ScalarFormatter

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 11.5,
        "axes.labelsize": 10, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": "#E0E4E8", "grid.linewidth": 0.6,
        "svg.fonttype": "none", "svg.hashsalt": PROTOCOL,
    })
    fig = plt.figure(figsize=(15, 12.4))
    grid = fig.add_gridspec(3, 2, height_ratios=(1, 1, 0.55),
                           left=0.07, right=0.97, top=0.855, bottom=0.115,
                           hspace=0.43, wspace=0.24)
    axes = [fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1]),
            fig.add_subplot(grid[1, 0]), fig.add_subplot(grid[1, 1])]
    completion_ax, correlation_ax, scatter_ax, iterations_ax = axes

    for axis in axes:
        axis.set_xscale("log")
        axis.set_xlim(1.7, 430)
        axis.set_xticks(FOVS)
        axis.xaxis.set_major_formatter(ScalarFormatter())
        axis.xaxis.set_minor_formatter(NullFormatter())
        axis.tick_params(axis="x", labelrotation=35, labelsize=8.8)
        axis.set_xlabel("Field-of-view diameter (degrees)")
    titles = (
        "A  Solver completion, all attempts",
        "B  Nearness correlation, valid completed trials",
        "C  Nearness scatter, valid completed trials",
        "D  Iterations at termination, all attempts",
    )
    for axis, title in zip(axes, titles):
        axis.set_title(title, loc="left", pad=10, fontweight="semibold")

    for budget in BUDGETS:
        rows = [aggregate[budget][scan] for scan in range(10)]
        color = COLORS[budget]
        marker_style = {
            "markersize": 6.0 if budget == "baseline" else 4.3,
            "markerfacecolor": "white" if budget == "baseline" else color,
            "markeredgecolor": color,
            "markeredgewidth": 1.3 if budget == "baseline" else 1.0,
        }
        completion_ax.plot(FOVS, [row["success_rate_pct"] for row in rows],
                           color=color, marker="o", linewidth=1.8, **marker_style)
        correlation_ax.plot(FOVS, [point(row["correlation_mean"]) for row in rows],
                            color=color, marker="o", linewidth=1.8, **marker_style)
        correlation_ax.fill_between(
            FOVS, [point(row["correlation_p05"]) for row in rows],
            [point(row["correlation_p95"]) for row in rows], color=color, alpha=0.12,
            linewidth=0)
        scatter_ax.plot(FOVS, [point(row["scatter_mean"]) for row in rows],
                        color=color, marker="o", linewidth=1.8, **marker_style)
        scatter_ax.plot(FOVS, [point(row["scatter_median"]) for row in rows],
                        color=color, marker="s", linestyle="--", linewidth=1.4, **marker_style)
        iterations_ax.plot(FOVS, [point(row["iterations_median"]) for row in rows],
                           color=color, marker="o", linewidth=1.8, **marker_style)
        iterations_ax.fill_between(
            FOVS, [point(row["iterations_p05"]) for row in rows],
            [point(row["iterations_p95"]) for row in rows], color=color, alpha=0.12,
            linewidth=0)
        iterations_ax.axhline(BUDGETS[budget], color=color, linestyle=":", linewidth=1.0)

    completion_ax.set_ylabel("Reported Converged / all attempts (%)")
    completion_ax.set_ylim(-4, 106)
    completion_ax.set_yticks([0, 25, 50, 75, 100])
    correlation_ax.set_ylabel("Mean nearness Pearson correlation (%)")
    correlation_ax.set_ylim(-105, 105)
    correlation_ax.set_yticks([-100, -50, 0, 50, 100])
    correlation_ax.axhline(0, color="#999999", linewidth=0.7)
    correlation_ax.axhline(100, color="#999999", linestyle=":", linewidth=0.7)
    scatter_ax.set_ylabel("Nearness scatter (%)")
    scatter_ax.set_yscale("symlog", linthresh=1, linscale=1)
    scatter_ax.set_ylim(bottom=0)
    scatter_ax.text(0.02, 0.04, "Symlog scale; linear below 1%", transform=scatter_ax.transAxes,
                    ha="left", va="bottom", fontsize=8.5, color="#555555")
    scatter_ax.legend(handles=[
        Line2D([], [], color="#444444", marker="o", linewidth=1.5, label="Mean"),
        Line2D([], [], color="#444444", marker="s", linestyle="--", label="Median"),
    ], fontsize=9, loc="upper right", framealpha=0.9)
    iterations_ax.set_ylabel("Completed iterations (median; 5–95% interval)")
    iterations_ax.set_yscale("symlog", linthresh=1, linscale=1)
    iterations_ax.set_ylim(bottom=0.8, top=280000)
    iterations_ax.text(0.98, 0.06, "Includes capped failures; dotted lines show each cap.",
                       transform=iterations_ax.transAxes, ha="right", va="bottom",
                       fontsize=8.4, color="#555555",
                       bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.8, "pad": 2})

    table_ax = fig.add_subplot(grid[2, :])
    table_ax.axis("off")
    table_rows = []
    row_colors = []
    for field, wording in (("completion", "Completed / failed"),
                           ("correlation", "Correlation: valid / excluded"),
                           ("scatter", "Scatter: valid / excluded")):
        for budget in BUDGETS:
            tag = "2,000" if budget == "baseline" else "200,000"
            values = []
            for scan in range(10):
                row = aggregate[budget][scan]
                count = row["n_success"] if field == "completion" else row[f"{field}_n_valid"]
                values.append(f"{count} / {row['n_attempted'] - count}")
            table_rows.append([f"{wording} · cap {tag}"] + values)
            row_colors.append(COLORS[budget])
    table = table_ax.table(
        cellText=table_rows, colLabels=["Counts out of 200 at each FOV"] + [f"{x}°" for x in FOVS],
        colWidths=[0.28] + [0.072] * 10, cellLoc="center", loc="center",
    )
    table.auto_set_font_size(False)
    table.set_fontsize(8.6)
    table.scale(1.0, 1.5)
    for (row, col), cell in table.get_celld().items():
        cell.set_linewidth(0.45)
        cell.set_edgecolor("#D4DCE3")
        if row == 0:
            cell.set_facecolor("#E8EEF3")
            cell.get_text().set_fontweight("semibold")
        elif col == 0:
            cell.get_text().set_ha("left")
            cell.get_text().set_color(row_colors[row - 1])
            cell.set_facecolor("#F5F7F9")

    fig.text(0.07, 0.975, "Fig.8 supplementary diagnostic: iteration-budget sensitivity",
             ha="left", va="top", fontsize=19, fontweight="semibold")
    fig.text(0.07, 0.94,
             "Same 2,000 saved inputs · same initialization and tolerances · independent restarts",
             ha="left", va="top", fontsize=11, color="#444444")
    fig.text(0.07, 0.916,
             "Pure translation; 100 points; distance 10–100; relative noise 5%; view centre at 45°",
             ha="left", va="top", fontsize=10, color="#555555")
    fig.legend(handles=[
        Line2D([], [], color=COLORS[budget], marker="o", linewidth=1.8, label=LABELS[budget])
        for budget in BUDGETS
    ], loc="upper left", bbox_to_anchor=(0.065, 0.896), ncol=2, frameon=False, fontsize=10)
    footer = (
        "Supplement fig8-budget-audit-v1; the frozen 2,000-iteration paper-v1 baseline is unchanged.\n"
        "Completion means the solver stopping conditions were met, not correct recovery or global optimality.\n"
        "B/C exclude solver failures and undefined/nonphysical metrics. Gaps mean no valid data; no values are imputed.\n"
        "Shading is the trial 5–95% interval (not a confidence interval). D uses all attempts, including capped failures."
    )
    fig.text(0.07, 0.03, footer, ha="left", va="bottom", fontsize=9,
             color="#444444", linespacing=1.45)
    paths = []
    for extension in ("png", "svg"):
        path = output_dir / f"fig8_budget_comparison.{extension}"
        metadata = {"Creator": PROTOCOL} if extension == "svg" else {"Software": PROTOCOL}
        fig.savefig(path, dpi=dpi, metadata=metadata)
        paths.append(path)
    plt.close(fig)
    return paths, matplotlib.__version__


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--baseline-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--dpi", type=int, default=240)
    args = parser.parse_args()
    if args.dpi < 100 or args.dpi > 600:
        parser.error("--dpi must be between 100 and 600")
    try:
        validation, aggregate, sources = load_and_validate(
            args.input_dir.resolve(), args.baseline_root.resolve())
        args.output_dir.mkdir(parents=True, exist_ok=True)
        outputs, matplotlib_version = render(args.output_dir, aggregate, args.dpi)
        statistics_rows = [
            {key: value for key, value in aggregate[budget][scan].items() if not key.endswith("_values")}
            for budget in BUDGETS for scan in range(10)
        ]
        manifest = {
            "schema_version": 1, "protocol": PROTOCOL,
            "render_status": "RenderedReviewRequired", "formal_paper_figure_replacement": False,
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "python_version": platform.python_version(), "matplotlib_version": matplotlib_version,
            "command": sys.argv, "baseline_root": str(args.baseline_root.resolve()),
            "input_dir": str(args.input_dir.resolve()), "sources": sources,
            "plot_script_sha256": sha256(Path(__file__)),
            "validation": validation, "statistics": statistics_rows,
            "outputs": [{"path": str(path.resolve()), "size_bytes": path.stat().st_size,
                         "sha256": sha256(path)} for path in outputs],
        }
        manifest_path = args.output_dir / "fig8_budget_audit_manifest.json"
        manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
        print("status,paired_trials,aggregate_rows,figures,manifest")
        writer = csv.writer(sys.stdout)
        writer.writerow(["RenderedReviewRequired", 2000, 20, len(outputs), str(manifest_path)])
        return 0
    except (OSError, ValueError, KeyError, TypeError, AssertionError) as error:
        print(f"fig8 budget comparison: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
