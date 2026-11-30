#!/usr/bin/env python3
"""Validate C++ experiment tables and render the eight paper figures.

Only the Python standard library and matplotlib are directly imported.
Missing/failed estimates never become zero-valued measurements.
"""

from __future__ import annotations

import argparse
import configparser
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import platform
import statistics
import sys
import textwrap
from typing import Any


SCHEMA_VERSION = "1"
SUCCESS = {"Converged", "RotationOnlySolved"}
COUNTS = (
    "n_attempted", "n_solver_success", "n_solver_failed",
    "n_nonconverged", "n_geometry_failed", "n_init_failed", "n_other_failed",
    "n_valid", "n_undefined", "n_nonphysical",
)
NOISE_GRID = (1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2,
              3e-2, 1e-1, 3e-1, 1.0, 3.0, 10.0)
POINT_GRID = (5, 10, 30, 100, 300, 1000, 3000, 10000)
ROTATION_GRID = (0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0)
FOV_GRID = (2, 4, 8, 16, 32, 64, 128, 180, 256, 360)
ORIENTED_METRICS = {
    "translation_angle_deg", "translation_vector_error_pct",
    "paper_nearness_scatter_pct", "paper_nearness_correlation_pct",
    "nearness_relative_rmse_pct", "nearness_ratio_mean",
}


class DataError(ValueError):
    """An experiment file violates the published protocol."""


@dataclass(frozen=True)
class SeriesSpec:
    metric: str
    label: str
    aggregate: str
    color: str
    marker: str = "o"
    right_axis: bool = False


@dataclass(frozen=True)
class FigureSpec:
    number: int
    group: int
    title: str
    xlabel: str
    ylabel: str
    series: tuple[SeriesSpec, ...]
    grid: tuple[float, ...]
    log_y: bool = False
    right_ylabel: str = ""
    subtitle: str = ""


BLUE, ORANGE, TEAL = "#2463A0", "#C46A21", "#24796C"
SPECS = {
    1: FigureSpec(1, 123, "Best-fit residual", "Optic-flow perturbation (%)",
                  "Relative fit RMS (%)",
                  (SeriesSpec("fit_rms_relative_pct", "Fit RMS", "rms", BLUE),),
                  NOISE_GRID, True,
                  subtitle="Pure translation; 100 points; distance 10–11; full sphere"),
    2: FigureSpec(2, 123, "Translation direction", "Optic-flow perturbation (%)",
                  "Translation angle RMS (degrees)",
                  (SeriesSpec("translation_angle_deg", "Direction RMS", "rms", BLUE),),
                  NOISE_GRID, True,
                  subtitle="Pure translation; 100 points; distance 10–11; full sphere"),
    3: FigureSpec(3, 123, "Nearness correlation", "Optic-flow perturbation (%)",
                  "Nearness Pearson correlation (%)",
                  (SeriesSpec("paper_nearness_correlation_pct", "Correlation", "mean", TEAL, "8"),),
                  NOISE_GRID,
                  subtitle="Pure translation; 100 points; distance 10–11; full sphere"),
    4: FigureSpec(4, 4, "Rotation estimation", "Optic-flow perturbation (%)",
                  "Rotation-vector error RMS (%)",
                  (SeriesSpec("rotation_vector_error_pct", "Rotation RMS", "rms", BLUE),),
                  NOISE_GRID[2:11], True,
                  subtitle="Rotation-only prior; R = (0, 0, 1) rad/s; 100 points; full sphere"),
    5: FigureSpec(5, 5, "Number of fiducial points", "Number of fiducial points",
                  "Motion-vector error RMS (%)",
                  (SeriesSpec("rotation_vector_error_pct", "Rotation RMS", "rms", BLUE, "^"),
                   SeriesSpec("translation_vector_error_pct", "Translation RMS", "rms", ORANGE, "*"),
                   SeriesSpec("paper_nearness_scatter_pct", "Nearness scatter", "mean", TEAL, "8", True)),
                  POINT_GRID, True, "Nearness scatter (%)",
                  "T = (1, 0, 0); R = (0, 0.001, 0.005); distance 10–100; noise 5%"),
    6: FigureSpec(6, 67, "Rotation–translation interaction", "Rotation modulus (rad/s)",
                  "Translation-vector error RMS (%)",
                  (SeriesSpec("translation_vector_error_pct", "Translation RMS", "rms", ORANGE, "*"),),
                  ROTATION_GRID, True,
                  subtitle="T = (1, 0, 0); R = (r, 0, 0); 100 points; distance 10–100; noise 5%"),
    7: FigureSpec(7, 67, "Structure under increasing rotation", "Rotation modulus (rad/s)",
                  "Nearness Pearson correlation (%)",
                  (SeriesSpec("paper_nearness_correlation_pct", "Correlation", "mean", TEAL, "8"),),
                  ROTATION_GRID,
                  subtitle="T = (1, 0, 0); R = (r, 0, 0); 100 points; distance 10–100; noise 5%"),
    8: FigureSpec(8, 8, "Field of view", "Field-of-view diameter (degrees)",
                  "Nearness scatter (%)",
                  (SeriesSpec("paper_nearness_scatter_pct", "Nearness scatter", "mean", ORANGE, "*"),
                   SeriesSpec("paper_nearness_correlation_pct", "Correlation", "mean", TEAL, "8", True)),
                  FOV_GRID, False, "Nearness Pearson correlation (%)",
                  "Pure translation; 100 points; distance 10–100; noise 5%; centre at 45°"),
}


@dataclass
class FigureData:
    spec: FigureSpec
    trials: list[dict[str, str]]
    summaries: dict[tuple[int, str], dict[str, str]]
    by_scan: dict[int, list[dict[str, str]]]
    source_files: set[Path]
    trials_per_scan: int


def finite_number(value: str, context: str, *, nullable: bool = False) -> float | None:
    if value == "" and nullable:
        return None
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise DataError(f"{context}: expected a finite number, got {value!r}") from exc
    if not math.isfinite(result):
        raise DataError(f"{context}: non-finite numbers must be empty with a status")
    return result


def integer(value: str, context: str, *, positive: bool = False) -> int:
    try:
        result = int(value)
    except (TypeError, ValueError) as exc:
        raise DataError(f"{context}: expected an integer") from exc
    if result < (1 if positive else 0) or str(result) != value:
        raise DataError(f"{context}: invalid nonnegative integer {value!r}")
    return result


def close(actual: float | None, expected: float | None, context: str) -> None:
    if actual is None or expected is None:
        if actual is not expected:
            raise DataError(f"{context}: expected {expected!r}, found {actual!r}")
    elif not math.isclose(actual, expected, rel_tol=2e-9, abs_tol=1e-11):
        raise DataError(f"{context}: expected {expected:.17g}, found {actual:.17g}")


def read_csv(path: Path, required: set[str]) -> list[dict[str, str]]:
    try:
        with path.open("r", encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream)
            fields = reader.fieldnames or []
            if len(fields) != len(set(fields)) or not required.issubset(fields):
                raise DataError(f"{path}: duplicate or missing CSV columns; required {sorted(required)}")
            rows = list(reader)
    except (OSError, csv.Error, UnicodeError) as exc:
        raise DataError(f"{path}: {exc}") from exc
    for number, row in enumerate(rows, 2):
        if None in row or any(value is None for value in row.values()):
            raise DataError(f"{path}:{number}: malformed CSV row")
    if not rows:
        raise DataError(f"{path}: empty table")
    return rows


def read_manifest(path: Path) -> configparser.ConfigParser:
    parser = configparser.ConfigParser(interpolation=None, strict=True)
    try:
        with path.open(encoding="utf-8") as stream:
            parser.read_file(stream)
    except (OSError, configparser.Error) as exc:
        raise DataError(f"{path}: {exc}") from exc
    for section, keys in {
        "run": ("schema_version", "preset", "trials", "seed", "status", "completion"),
        "protocol": ("algorithm", "noise", "random", "init"),
    }.items():
        if not parser.has_section(section):
            raise DataError(f"{path}: missing [{section}]")
        for key in keys:
            if not parser.has_option(section, key):
                raise DataError(f"{path}: missing [{section}] {key}")
    if parser["run"]["schema_version"] != SCHEMA_VERSION:
        raise DataError(f"{path}: unsupported schema_version")
    if parser["run"]["preset"] != "paper-v1":
        raise DataError(f"{path}: this renderer supports the frozen paper-v1 protocol")
    if parser["run"]["completion"].lower() not in {"complete", "completed", "true", "1"}:
        raise DataError(f"{path}: experiment batch is incomplete")
    expected = {
        "algorithm": "paper-fixed-point-v1",
        "noise": "relative-tangent-gaussian-v1",
        "random": "mt19937-64-midpoint52-boxmuller-v1",
        "init": "second-moment",
    }
    for key, value in expected.items():
        if parser["protocol"][key] != value:
            raise DataError(f"{path}: unsupported {key}={parser['protocol'][key]!r}")
    integer(parser["run"]["trials"], "manifest trials", positive=True)
    integer(parser["run"]["seed"], "manifest seed")
    return parser


def source_path(root: Path, relative: str, context: str) -> Path:
    if not relative:
        raise DataError(f"{context}: empty provenance path")
    candidate = Path(relative)
    if candidate.is_absolute():
        raise DataError(f"{context}: provenance paths must be relative to the run root")
    resolved = (root / candidate).resolve()
    try:
        resolved.relative_to(root.resolve())
    except ValueError as exc:
        raise DataError(f"{context}: provenance path escapes the run root") from exc
    if not resolved.is_file():
        raise DataError(f"{context}: referenced source file is missing: {relative}")
    return resolved


def percentile(values: list[float], probability: float) -> float | None:
    if not values:
        return None
    ordered = sorted(values)
    location = (len(ordered) - 1) * probability
    lower, upper = math.floor(location), math.ceil(location)
    weight = location - lower
    return ordered[lower] * (1.0 - weight) + ordered[upper] * weight


def stable_rms(values: list[float]) -> float | None:
    if not values:
        return None
    scale = max(abs(value) for value in values)
    if scale == 0.0:
        return 0.0
    return scale * math.sqrt(math.fsum((value / scale) ** 2 for value in values) / len(values))


def stable_mean(values: list[float]) -> float | None:
    if not values:
        return None
    scale = max(abs(value) for value in values)
    if scale == 0.0:
        return 0.0
    return math.fsum(value / scale for value in values) / len(values) * scale


def failure_bucket(status: str) -> str:
    if status in {"NotConverged", "MaxIterations", "NonConverged", "IterationLimit"}:
        return "n_nonconverged"
    if status in {"DegenerateGeometry", "NearnessUnobservable"}:
        return "n_geometry_failed"
    if status == "InitAmbiguous":
        return "n_init_failed"
    return "n_other_failed"


def recompute(rows: list[dict[str, str]], metric: str, aggregate: str) -> dict[str, Any]:
    result: dict[str, Any] = {name: 0 for name in COUNTS}
    values: list[float] = []
    for row in rows:
        result["n_attempted"] += 1
        solver_status = row["solver_status"]
        metric_status = row[metric + "_status"]
        value = finite_number(row[metric], metric, nullable=True)
        if solver_status not in SUCCESS:
            result["n_solver_failed"] += 1
            result[failure_bucket(solver_status)] += 1
            if value is not None or metric_status != "NotEvaluatedSolverFailure":
                raise DataError(f"{metric}: failed solver must have empty value and NotEvaluatedSolverFailure")
            continue
        result["n_solver_success"] += 1
        if row.get("orientation_status") == "SignAmbiguous" and metric in ORIENTED_METRICS:
            if metric_status != "UndefinedOrientation" or value is not None:
                raise DataError(f"{metric}: ambiguous orientation cannot produce an oriented metric")
        if metric_status == "Valid":
            if value is None:
                raise DataError(f"{metric}: Valid requires a finite value")
            if metric == "paper_nearness_correlation_pct" and not -100.0000000001 <= value <= 100.0000000001:
                raise DataError(f"{metric}: Pearson percentage outside [-100, 100]")
            if metric.endswith("_error_pct") or metric in {
                "fit_rms_relative_pct", "translation_angle_deg",
                "translation_axis_angle_deg", "paper_nearness_scatter_pct",
            }:
                if value < 0:
                    raise DataError(f"{metric}: negative value cannot have status Valid")
            result["n_valid"] += 1
            values.append(value)
        elif metric_status == "NonphysicalRatio":
            if value is None:
                raise DataError(f"{metric}: NonphysicalRatio must preserve the finite raw value")
            result["n_nonphysical"] += 1
        else:
            if value is not None:
                raise DataError(f"{metric}: undefined metric must be empty, got {metric_status}")
            if not metric_status:
                raise DataError(f"{metric}: missing metric status")
            result["n_undefined"] += 1
    mean = stable_mean(values)
    result.update(value=stable_rms(values) if aggregate == "rms" else mean,
                  mean=mean, median=percentile(values, 0.5),
                  q05=percentile(values, 0.05), q95=percentile(values, 0.95),
                  values=values)
    return result


def load_figure(root: Path, spec: FigureSpec, manifest: configparser.ConfigParser) -> FigureData:
    folder = root / f"fig{spec.number:02d}"
    trial_path, summary_path = folder / "trials.csv", folder / "summary.csv"
    required = {
        "schema_version", "figure_id", "group_id", "scan_index", "scan_value",
        "trial_index", "solver_status", "orientation_status", "observation_path",
        "truth_path", "estimate_path", "scene_seed", "noise_seed",
    }
    for series in spec.series:
        required.update((series.metric, series.metric + "_status"))
    trials = read_csv(trial_path, required)
    summary_rows = read_csv(summary_path, {
        "schema_version", "figure_id", "scan_index", "scan_value", "metric",
        "aggregate_kind", "value", "mean", "median", "q05", "q95", *COUNTS,
    })
    repeats = integer(manifest["run"]["trials"], "manifest trials", positive=True)
    by_scan: dict[int, list[dict[str, str]]] = {}
    seen: set[tuple[int, int]] = set()
    sources = {trial_path.resolve(), summary_path.resolve()}
    checked_paths: set[str] = set()
    for row in trials:
        if row["schema_version"] != SCHEMA_VERSION or integer(row["figure_id"], "figure_id") != spec.number:
            raise DataError(f"{trial_path}: schema or figure ID mismatch")
        if integer(row["group_id"], "group_id") != spec.group:
            raise DataError(f"{trial_path}: incorrect shared experiment group")
        scan = integer(row["scan_index"], "scan_index")
        trial = integer(row["trial_index"], "trial_index")
        if scan >= len(spec.grid) or trial >= repeats or (scan, trial) in seen:
            raise DataError(f"{trial_path}: duplicate or out-of-range scan/trial")
        close(finite_number(row["scan_value"], "scan_value"), float(spec.grid[scan]), "scan grid")
        seen.add((scan, trial))
        by_scan.setdefault(scan, []).append(row)
        for name in ("scene_seed", "noise_seed"):
            integer(row[name], name)
        for name in ("observation_path", "truth_path", "estimate_path", "truth_motion_path"):
            if name not in row:
                continue
            relative = row[name]
            if relative not in checked_paths:
                sources.add(source_path(root, relative, f"{trial_path} {name}"))
                checked_paths.add(relative)
    expected_scans = set(range(len(spec.grid)))
    if set(by_scan) != expected_scans:
        raise DataError(f"{trial_path}: missing scan points")
    for scan, rows in by_scan.items():
        if len(rows) != repeats:
            raise DataError(f"{trial_path}: scan {scan} has {len(rows)} attempts; expected {repeats}")
    summaries: dict[tuple[int, str], dict[str, str]] = {}
    for row in summary_rows:
        if row["schema_version"] != SCHEMA_VERSION or integer(row["figure_id"], "figure_id") != spec.number:
            raise DataError(f"{summary_path}: schema or figure ID mismatch")
        scan = integer(row["scan_index"], "summary scan_index")
        metric = row["metric"]
        key = (scan, metric)
        if scan not in by_scan or key in summaries:
            raise DataError(f"{summary_path}: duplicate or unknown scan/metric")
        if metric not in trials[0] or metric + "_status" not in trials[0]:
            raise DataError(f"{summary_path}: metric missing from trials: {metric}")
        if row["aggregate_kind"] not in {"rms", "mean"}:
            raise DataError(f"{summary_path}: unknown aggregate_kind")
        close(finite_number(row["scan_value"], "summary scan"), float(spec.grid[scan]), "summary grid")
        calculated = recompute(by_scan[scan], metric, row["aggregate_kind"])
        for name in COUNTS:
            if integer(row[name], name) != calculated[name]:
                raise DataError(f"{summary_path}: {key} count {name} disagrees with trials")
        for name in ("value", "mean", "median", "q05", "q95"):
            close(finite_number(row[name], name, nullable=True), calculated[name],
                  f"{summary_path} {key} {name}")
        summaries[key] = row
    for scan in expected_scans:
        for series in spec.series:
            row = summaries.get((scan, series.metric))
            if row is None or row["aggregate_kind"] != series.aggregate:
                raise DataError(f"{summary_path}: missing/wrong required aggregate {scan}, {series.metric}")
    return FigureData(spec, trials, summaries, by_scan, sources, repeats)


def verify_shared_groups(figures: dict[int, FigureData]) -> None:
    """The same source experiment must not change between figure views."""
    for group in ((1, 2, 3), (6, 7)):
        available = [figures[number] for number in group if number in figures]
        if len(available) < 2:
            continue
        def canonical(data: FigureData) -> dict[tuple[str, str], dict[str, str]]:
            return {(row["scan_index"], row["trial_index"]):
                    {key: value for key, value in row.items() if key != "figure_id"}
                    for row in data.trials}
        reference = canonical(available[0])
        for other in available[1:]:
            if canonical(other) != reference:
                raise DataError(f"fig{other.spec.number:02d}: shared experiment rows disagree")


def displayed_scans(spec: FigureSpec) -> list[int]:
    return [index for index, value in enumerate(spec.grid)
            if not ((spec.number == 1 and value > 1)
                    or (spec.number in (2, 4) and not 1e-4 <= value <= 1))]


def display_x(spec: FigureSpec, raw: float) -> float:
    return raw * 100.0 if spec.number in (1, 2, 3, 4) else raw


def log_slope(xs: list[float], ys: list[float]) -> float | None:
    if len(xs) < 3 or any(x <= 0 or y <= 0 for x, y in zip(xs, ys)):
        return None
    lx, ly = [math.log(x) for x in xs], [math.log(y) for y in ys]
    mx, my = statistics.fmean(lx), statistics.fmean(ly)
    variance = math.fsum((x - mx) ** 2 for x in lx)
    return math.fsum((x - mx) * (y - my) for x, y in zip(lx, ly)) / variance if variance else None


def scientific_checks(data: FigureData) -> dict[str, Any]:
    """Report the predeclared engineering checks, without inventing paper guarantees."""
    spec = data.spec
    checks: list[dict[str, Any]] = []
    formal = data.trials_per_scan == 200
    checks.append({"check": "formal_attempt_count", "status": "Passed" if formal else "Failed",
                   "actual": data.trials_per_scan, "required": 200})
    if spec.number in (1, 2, 4, 5):
        series_to_check = spec.series if spec.number != 5 else spec.series[:2]
        for series in series_to_check:
            indices = [i for i, value in enumerate(spec.grid)
                       if (value >= 100 if spec.number == 5 else 1e-4 <= value <= 1e-2)]
            rows = [data.summaries[i, series.metric] for i in indices]
            valid_ratios = [int(row["n_valid"]) / int(row["n_attempted"]) for row in rows]
            pairs = [(float(spec.grid[i]), finite_number(row["value"], "value", nullable=True))
                     for i, row in zip(indices, rows)]
            slope = log_slope([x for x, y in pairs if y is not None],
                              [y for x, y in pairs if y is not None])
            bounds = (-0.8, -0.2) if spec.number == 5 else (0.7, 1.3)
            passed = (slope is not None and bounds[0] <= slope <= bounds[1]
                      and min(valid_ratios, default=0.0) >= 0.95)
            checks.append({"check": "predeclared_log_slope", "metric": series.metric,
                           "status": "Passed" if passed else "Failed",
                           "slope": slope, "reference_band": list(bounds),
                           "minimum_valid_fraction": min(valid_ratios, default=0.0),
                           "required_valid_fraction": 0.95,
                           "note": "Engineering acceptance target; not a theorem of the paper."})
    else:
        checks.append({"check": "qualitative_paper_trend", "status": "NotRun",
                       "note": "Review the plotted values and failures; no undisclosed numerical threshold is imposed."})
    status = ("Failed" if any(check["status"] == "Failed" for check in checks) else
              "NotRun" if any(check["status"] == "NotRun" for check in checks) else "Passed")
    return {"status": status, "checks": checks}


def render_figure(data: FigureData, output: Path, dpi: int) -> dict[str, Any]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator, ScalarFormatter

    spec = data.spec
    indices = displayed_scans(spec)
    xs = [display_x(spec, float(spec.grid[index])) for index in indices]
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9,
        "axes.labelsize": 10, "axes.titlesize": 12,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.alpha": 0.18, "grid.linewidth": 0.65,
        "savefig.facecolor": "white", "svg.hashsalt": "fof-paper-v1",
    })
    fig = plt.figure(figsize=(9.1, 6.7 + 0.8 * (len(spec.series) - 1)))
    grid = fig.add_gridspec(len(spec.series) + 1, 1,
                           height_ratios=[4.0] + [0.72] * len(spec.series))
    axis = fig.add_subplot(grid[0])
    axis.set_xscale("log")
    if spec.log_y:
        axis.set_yscale("log")
    axis.set_ylabel(spec.ylabel)
    right = axis.twinx() if spec.right_ylabel else None
    if right is not None:
        right.set_ylabel(spec.right_ylabel)
        right.spines["right"].set_visible(True)
        right.grid(False)
        if spec.log_y:
            right.set_yscale("log")
    axis.tick_params(axis="x", labelbottom=False)
    result: dict[str, Any] = {
        "figure_id": spec.number, "render_status": "Rendered",
        "data_status": "Complete", "data_validation_status": "Passed",
        "validation_status": "NotRun", "series": [],
        "trials_per_scan": data.trials_per_scan,
        "run_class": "formal" if data.trials_per_scan == 200 else "smoke_or_exploratory",
    }
    plotted_count = 0
    diagnostics = []
    handles, labels = [], []
    for series_index, series in enumerate(spec.series):
        target = right if series.right_axis else axis
        assert target is not None
        summaries = [data.summaries[index, series.metric] for index in indices]
        valid_values = [recompute(data.by_scan[index], series.metric, series.aggregate)["values"]
                        for index in indices]
        centers = [finite_number(row["value"], "value", nullable=True) for row in summaries]
        q05 = [finite_number(row["q05"], "q05", nullable=True) for row in summaries]
        q95 = [finite_number(row["q95"], "q95", nullable=True) for row in summaries]

        def plotted(value: float | None) -> float:
            return value if value is not None and (not spec.log_y or value > 0) else math.nan

        center_points = [plotted(value) for value in centers]
        plotted_count += sum(math.isfinite(value) for value in center_points)
        if any(math.isfinite(value) for value in center_points):
            line, = target.plot(xs, center_points, color=series.color, marker=series.marker,
                                markersize=5.7, linewidth=1.55, label=series.label)
            handles.append(line)
            labels.append(series.label)
            target.fill_between(xs, [plotted(value) for value in q05],
                                [plotted(value) for value in q95],
                                color=series.color, alpha=0.11, linewidth=0)
        else:
            target.plot([], [], color=series.color, marker=series.marker,
                        label=series.label + " (no plottable values)")
        point_x, point_y = [], []
        omitted_counts = []
        for x, values in zip(xs, valid_values):
            shown = [value for value in values if not spec.log_y or value > 0]
            point_x.extend([x] * len(shown))
            point_y.extend(shown)
            omitted_counts.append(len(values) - len(shown))
        if point_y:
            target.scatter(point_x, point_y, s=6, alpha=0.12, color=series.color,
                           linewidths=0, rasterized=True, zorder=1)
        diagnostic = fig.add_subplot(grid[series_index + 1], sharex=axis)
        diagnostics.append(diagnostic)
        diagnostic.set_ylim(-3, 103)
        diagnostic.set_yticks([0, 100])
        diagnostic.set_ylabel("Excluded\n(%)", fontsize=7)
        diagnostic.tick_params(labelsize=7)
        diagnostic.grid(axis="x", visible=False)
        diagnostic.text(0.99, 0.77, series.label, ha="right", va="top",
                        transform=diagnostic.transAxes, fontsize=7.5, color=series.color,
                        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.7, "pad": 1})
        for key, label, color, style in (
            ("n_solver_failed", "Solver failed", "#A53B44", "-"),
            ("n_undefined", "Metric undefined", "#6B5CA5", "--"),
            ("n_nonphysical", "Nonphysical", "#9B791A", ":"),
        ):
            values = [100.0 * int(row[key]) / int(row["n_attempted"]) for row in summaries]
            diagnostic.plot(xs, values, style, color=color, marker=".", markersize=3,
                            linewidth=1.0, label=label)
        if any(omitted_counts):
            omitted = [100.0 * count / int(row["n_attempted"])
                       for count, row in zip(omitted_counts, summaries)]
            diagnostic.plot(xs, omitted, color="#333333", marker="x", markersize=3,
                            linewidth=0.8, label="Valid <= 0 (log omitted)")
        if series_index + 1 < len(spec.series):
            diagnostic.tick_params(axis="x", labelbottom=False)
        result["series"].append({
            "metric": series.metric, "aggregate_kind": series.aggregate,
            "n_displayed_scans": len(indices),
            "n_valid_trials": sum(int(row["n_valid"]) for row in summaries),
            "n_failed_trials": sum(int(row["n_solver_failed"]) for row in summaries),
            "n_undefined_trials": sum(int(row["n_undefined"]) for row in summaries),
            "n_nonphysical_trials": sum(int(row["n_nonphysical"]) for row in summaries),
            "n_nonpositive_log_omitted": sum(omitted_counts),
        })
    if spec.number == 1:
        ref, = axis.plot(xs, [x / math.sqrt(2) for x in xs], "--", color="#555555",
                         linewidth=1.2, label=r"Reference: $\alpha/\sqrt{2}$")
        handles.append(ref)
        labels.append(ref.get_label())
    elif spec.number == 2:
        ref, = axis.plot(xs, [180 * (x / 100) / (math.pi * math.sqrt((2 / 3) * 100))
                             for x in xs], "--", color="#555555", linewidth=1.2,
                         label="Reference: wide-field approximation")
        handles.append(ref)
        labels.append(ref.get_label())
    if spec.number in (3, 7):
        axis.axhline(100, color="#777777", linestyle=":", linewidth=0.9)
        axis.axhline(0, color="#AAAAAA", linewidth=0.7)
    if spec.number in (6, 7):
        axis.axvline(1 / math.sqrt(1000), color="#666666", linestyle="--", linewidth=0.8)
        axis.text(1 / math.sqrt(1000), 0.98, r" $\psi=1$ reference",
                  transform=axis.get_xaxis_transform(), va="top", fontsize=8,
                  bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.7, "pad": 1})
    if spec.number == 8 and right is not None:
        right.axhline(100, color=TEAL, linestyle=":", linewidth=0.8, alpha=0.6)
    # The original dual axes are both percentages. Use identical limits so a
    # nearly constant scatter series is not visually expanded into a large band.
    if right is not None:
        left_limits, right_limits = axis.get_ylim(), right.get_ylim()
        common = (min(left_limits[0], right_limits[0]), max(left_limits[1], right_limits[1]))
        axis.set_ylim(*common)
        right.set_ylim(*common)
    if plotted_count == 0:
        axis.text(0.5, 0.5, "NO VALID PLOTTABLE ESTIMATES\nSee exclusions and raw trial records.",
                  transform=axis.transAxes, ha="center", va="center", fontsize=13,
                  color="#97313D", bbox={"facecolor": "white", "edgecolor": "#D8B3B9", "pad": 10})
        result.update(render_status="DiagnosticOnly", data_status="NoValidData",
                      validation_status="Failed")
    if handles:
        axis.legend(handles, labels, loc="best", fontsize=8, framealpha=0.9)
    diagnostic_handles, diagnostic_labels = [], []
    for diagnostic in diagnostics:
        for handle, label in zip(*diagnostic.get_legend_handles_labels()):
            if label not in diagnostic_labels:
                diagnostic_handles.append(handle)
                diagnostic_labels.append(label)
    diagnostics[0].legend(diagnostic_handles, diagnostic_labels, loc="lower left",
                          bbox_to_anchor=(0, 1.03), ncol=4, fontsize=6.9,
                          borderaxespad=0, frameon=False)
    diagnostics[-1].set_xlabel(spec.xlabel)
    if spec.number in (5, 8):
        diagnostics[-1].set_xticks(xs)
        diagnostics[-1].xaxis.set_major_formatter(ScalarFormatter())
        diagnostics[-1].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axis.set_xlim(min(xs) / 1.25, max(xs) * 1.25)
    if not spec.log_y:
        axis.yaxis.set_major_locator(MaxNLocator(nbins=6))
        if right is not None:
            right.yaxis.set_major_locator(MaxNLocator(nbins=6))
    fig.suptitle(f"Fig. {spec.number}  |  {spec.title}", x=0.10, ha="left",
                 y=0.98, fontsize=14, fontweight="semibold")
    fig.text(0.10, 0.935, spec.subtitle, ha="left", fontsize=8.6, color="#444444")
    protocol_note = ("rotation-only prior" if spec.number == 4
                     else "joint fixed-point; second-moment initialization interpretation")
    footer = (
        f"paper-v1 | {data.trials_per_scan} attempts per point | {protocol_note} | local tangent Gaussian noise.\n"
        "Lines: valid-trial RMS/mean; shading: trial 5–95% interval (not a confidence interval); faint marks: valid trials.\n"
        "Exclusion panels use all attempts as denominator. Engineering choices and paper ambiguities are documented."
    )
    if data.trials_per_scan != 200:
        footer += "\nSMOKE / EXPLORATORY RUN — not the formal 200-trial reproduction."
    fig.text(0.10, 0.035, "\n".join(textwrap.fill(line, 135) for line in footer.splitlines()),
             ha="left", va="bottom", fontsize=6.9, color="#555555", linespacing=1.5)
    fig.subplots_adjust(left=0.10, right=0.88 if right is not None else 0.96,
                        top=0.88, bottom=0.20, hspace=0.35)
    paths = []
    for extension in ("png", "svg"):
        path = output / f"fig{spec.number:02d}.{extension}"
        metadata = {"Creator": "Facts-on-Optic-Flow"} if extension == "svg" else {
            "Software": "Facts-on-Optic-Flow"}
        fig.savefig(path, dpi=dpi, metadata=metadata)
        paths.append(path)
    plt.close(fig)
    result["outputs"] = [file_record(path, output) for path in paths]
    return result


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def file_record(path: Path, relative_to: Path) -> dict[str, Any]:
    return {"path": str(path.relative_to(relative_to)), "size_bytes": path.stat().st_size,
            "sha256": sha256(path)}


def build_file_index(root: Path) -> Path:
    destination = root / "file_index.csv"
    temporary = root / "file_index.csv.tmp"
    files = sorted(path for path in root.rglob("*")
                   if path.is_file() and path not in {destination, temporary}
                   and not path.name.endswith(".tmp"))
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=("path", "size_bytes", "sha256"),
                                lineterminator="\n")
        writer.writeheader()
        for path in files:
            writer.writerow(file_record(path, root))
    temporary.replace(destination)
    return destination


def write_json(path: Path, document: dict[str, Any]) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="\n") as stream:
        json.dump(document, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")
    temporary.replace(path)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--figure", default="all", choices=["all"] + list("12345678"))
    parser.add_argument("--dpi", type=int, default=300)
    parser.add_argument("--validate", action="store_true",
                        help="also evaluate the predeclared statistical checks and return nonzero on failed checks")
    args = parser.parse_args(argv)
    if args.dpi < 40 or args.dpi > 1200:
        parser.error("--dpi must be between 40 and 1200")
    root, output = args.input_dir.resolve(), args.output_dir.resolve()
    requested = list(range(1, 9)) if args.figure == "all" else [int(args.figure)]
    report: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION, "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "input_dir": str(root), "output_dir": str(output), "requested_figures": requested,
        "command": [str(value) for value in (argv if argv is not None else sys.argv[1:])],
        "python": platform.python_version(), "platform": platform.platform(),
        "errors": [], "figures": [], "status": "Failed",
        "validation_scope": "Input/summary integrity, plus explicitly requested statistical checks; not a claim of author-code equivalence.",
    }
    try:
        output.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        print(f"Cannot create output directory: {exc}", file=sys.stderr)
        return 3
    manifest = None
    figures: dict[int, FigureData] = {}
    try:
        manifest = read_manifest(root / "manifest.ini")
        report["run_manifest"] = file_record(root / "manifest.ini", root)
        report["protocol"] = dict(manifest["protocol"])
        report["source_run"] = dict(manifest["run"])
        for number in requested:
            try:
                figures[number] = load_figure(root, SPECS[number], manifest)
            except (DataError, OSError) as exc:
                report["errors"].append(f"Fig. {number}: {exc}")
                report["figures"].append({
                    "figure_id": number, "render_status": "Failed", "data_status": "Incomplete",
                    "data_validation_status": "Failed", "validation_status": "Failed",
                    "error": str(exc), "outputs": [],
                })
        verify_shared_groups(figures)
    except (DataError, OSError) as exc:
        report["errors"].append(str(exc))
        figures.clear()
    no_data = False
    validation_failed = False
    try:
        import matplotlib
        report["matplotlib"] = matplotlib.__version__
        for number, data in sorted(figures.items()):
            try:
                entry = render_figure(data, output, args.dpi)
                entry["inputs"] = [
                    file_record(root / f"fig{number:02d}" / name, root)
                    for name in ("trials.csv", "summary.csv")
                ]
                entry["referenced_source_files"] = len(data.source_files)
                if args.validate:
                    checks = scientific_checks(data)
                    entry["statistical_validation"] = checks
                    entry["validation_status"] = checks["status"]
                    if entry["render_status"] == "DiagnosticOnly":
                        entry["validation_status"] = "Failed"
                    validation_failed |= entry["validation_status"] == "Failed"
                no_data |= entry["render_status"] == "DiagnosticOnly"
                report["figures"].append(entry)
                print(f"Fig. {number}: {entry['render_status']}; "
                      f"data={entry['data_status']}; validation={entry['validation_status']}",
                      file=sys.stderr)
            except (OSError, ValueError, RuntimeError) as exc:
                report["errors"].append(f"Fig. {number}: render failed: {exc}")
                report["figures"].append({
                    "figure_id": number, "render_status": "Failed", "data_status": "Complete",
                    "data_validation_status": "Passed", "validation_status": "Failed",
                    "error": str(exc), "outputs": [],
                })
        if figures and not report["errors"]:
            index = build_file_index(root)
            report["source_file_index"] = file_record(index, root)
    except (ImportError, OSError, ValueError) as exc:
        report["errors"].append(str(exc))
    report["figures"].sort(key=lambda entry: entry["figure_id"])
    if report["errors"]:
        exit_code = 2
    elif no_data:
        exit_code = 4
    elif validation_failed:
        exit_code = 6
    else:
        exit_code = 0
    report["status"] = ("Failed" if exit_code else
                        "Rendered" if not args.validate else
                        "RenderedChecksPassed" if all(entry["validation_status"] == "Passed"
                                                     for entry in report["figures"])
                        else "RenderedReviewRequired")
    report["exit_code"] = exit_code
    try:
        write_json(output / "figures_manifest.json", report)
    except (OSError, ValueError) as exc:
        print(f"Cannot write figures manifest: {exc}", file=sys.stderr)
        return 3
    for error in report["errors"]:
        print(error, file=sys.stderr)
    print(json.dumps({"status": report["status"], "exit_code": exit_code,
                      "manifest": str(output / "figures_manifest.json")}, allow_nan=False))
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
