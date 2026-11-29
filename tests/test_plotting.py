"""Semantic checks for the renderer using labelled, temporary synthetic fixtures.

These fixtures test file/plot behaviour; they are not scientific experiments.
"""

from __future__ import annotations

import csv
import importlib.util
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "plot_figures.py"
SPEC = importlib.util.spec_from_file_location("fof_plot_figures", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
plot = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = plot
SPEC.loader.exec_module(plot)


def write_table(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def fixture(root: Path, *, all_failed: bool = False) -> None:
    """Use analytically known pairs [100*x, 200*x], not solver-like fake data."""
    (root / "fig04").mkdir(parents=True)
    (root / "manifest.ini").write_text(
        "[run]\nschema_version=1\npreset=paper-v1\ntrials=2\nseed=1\n"
        "status=CompletedWithFailures\ncompletion=complete\nrequested_figures=4\n"
        "[protocol]\nalgorithm=paper-fixed-point-v1\nnoise=relative-tangent-gaussian-v1\n"
        "random=mt19937-64-midpoint52-boxmuller-v1\ninit=second-moment\n",
        encoding="utf-8",
    )
    trials, summaries = [], []
    metric = "rotation_vector_error_pct"
    for scan, x in enumerate(plot.SPECS[4].grid):
        for trial in range(2):
            folder = root / "groups" / "g4" / "trials" / f"s{scan:03}" / f"t{trial:06}"
            folder.mkdir(parents=True)
            paths = {}
            for field, name in (
                ("observation_path", "observations.csv"),
                ("truth_path", "truth_features.csv"),
                ("estimate_path", "estimate.csv"),
            ):
                path = folder / name
                path.write_text("synthetic_fixture_only\n", encoding="utf-8")
                paths[field] = str(path.relative_to(root))
            trials.append({
                "schema_version": 1, "figure_id": 4, "group_id": 4,
                "scan_index": scan, "scan_value": x, "trial_index": trial,
                "solver_status": "MaxIterations" if all_failed else "RotationOnlySolved",
                "orientation_status": "NotApplicable", **paths,
                "scene_seed": scan * 2 + trial, "noise_seed": scan * 2 + trial + 1000,
                metric: "" if all_failed else x * (100 if trial == 0 else 200),
                metric + "_status": "NotEvaluatedSolverFailure" if all_failed else "Valid",
            })
        summaries.append({
            "schema_version": 1, "figure_id": 4, "scan_index": scan, "scan_value": x,
            "metric": metric, "aggregate_kind": "rms",
            "value": "" if all_failed else 100 * x * math.sqrt(2.5),
            "mean": "" if all_failed else 150 * x,
            "median": "" if all_failed else 150 * x,
            "q05": "" if all_failed else 105 * x,
            "q95": "" if all_failed else 195 * x,
            "n_attempted": 2, "n_solver_success": 0 if all_failed else 2,
            "n_solver_failed": 2 if all_failed else 0,
            "n_nonconverged": 2 if all_failed else 0,
            "n_geometry_failed": 0, "n_init_failed": 0, "n_other_failed": 0,
            "n_valid": 0 if all_failed else 2, "n_undefined": 0, "n_nonphysical": 0,
        })
    write_table(root / "fig04" / "trials.csv", trials)
    write_table(root / "fig04" / "summary.csv", summaries)


class PlotSemanticsTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temp = tempfile.TemporaryDirectory(prefix="fof-plot-fixture-")
        self.root = Path(self.temp.name) / "synthetic_run"
        self.output = Path(self.temp.name) / "synthetic_plots"

    def tearDown(self) -> None:
        self.temp.cleanup()

    def load(self):
        return plot.load_figure(self.root, plot.SPECS[4],
                                plot.read_manifest(self.root / "manifest.ini"))

    def test_known_rms_quantiles_and_counts_are_accepted(self) -> None:
        fixture(self.root)
        loaded = self.load()
        self.assertEqual(len(loaded.by_scan), 9)
        self.assertEqual(len(loaded.trials), 18)
        self.assertEqual(loaded.trials_per_scan, 2)
        checks = plot.scientific_checks(loaded)
        self.assertEqual(checks["status"], "Failed")  # two trials cannot pass formal validation
        self.assertAlmostEqual(checks["checks"][1]["slope"], 1.0)

    def test_summary_cannot_be_manually_replaced_by_a_theory_curve(self) -> None:
        fixture(self.root)
        path = self.root / "fig04" / "summary.csv"
        rows = plot.read_csv(path, {"value"})
        rows[0]["value"] = str(float(rows[0]["value"]) * 0.95)
        write_table(path, rows)
        with self.assertRaisesRegex(plot.DataError, "expected"):
            self.load()

    def test_failed_trial_cannot_be_filled_with_zero(self) -> None:
        fixture(self.root, all_failed=True)
        path = self.root / "fig04" / "trials.csv"
        rows = plot.read_csv(path, {"rotation_vector_error_pct"})
        rows[0]["rotation_vector_error_pct"] = "0"
        write_table(path, rows)
        with self.assertRaisesRegex(plot.DataError, "failed solver"):
            self.load()

    def test_missing_attempt_is_not_silently_dropped(self) -> None:
        fixture(self.root)
        path = self.root / "fig04" / "trials.csv"
        rows = plot.read_csv(path, {"trial_index"})
        write_table(path, rows[:-1])
        with self.assertRaisesRegex(plot.DataError, "attempts"):
            self.load()

    def test_ambiguous_sign_is_excluded_without_becoming_zero(self) -> None:
        rows = [{
            "solver_status": "Converged", "orientation_status": "SignAmbiguous",
            "translation_angle_deg": "", "translation_angle_deg_status": "UndefinedOrientation",
        }]
        result = plot.recompute(rows, "translation_angle_deg", "rms")
        self.assertIsNone(result["value"])
        self.assertEqual(result["n_solver_success"], 1)
        self.assertEqual(result["n_undefined"], 1)
        self.assertEqual(result["n_valid"], 0)

    def test_negative_correlation_is_preserved(self) -> None:
        rows = [{
            "solver_status": "Converged", "orientation_status": "Oriented",
            "paper_nearness_correlation_pct": "-75",
            "paper_nearness_correlation_pct_status": "Valid",
        }]
        result = plot.recompute(rows, "paper_nearness_correlation_pct", "mean")
        self.assertEqual(result["value"], -75)

    def test_provenance_cannot_escape_run_root(self) -> None:
        fixture(self.root)
        path = self.root / "fig04" / "trials.csv"
        rows = plot.read_csv(path, {"observation_path"})
        rows[0]["observation_path"] = "../../outside.csv"
        write_table(path, rows)
        with self.assertRaisesRegex(plot.DataError, "escapes"):
            self.load()

    def test_all_failures_make_diagnostic_plot_and_nonzero_exit(self) -> None:
        fixture(self.root, all_failed=True)
        code = plot.main(["--input-dir", str(self.root), "--output-dir", str(self.output),
                          "--figure", "4", "--dpi", "50"])
        self.assertEqual(code, 4)
        manifest = json.loads((self.output / "figures_manifest.json").read_text())
        entry = manifest["figures"][0]
        self.assertEqual(entry["render_status"], "DiagnosticOnly")
        self.assertEqual(entry["data_status"], "NoValidData")
        self.assertEqual(entry["validation_status"], "Failed")
        self.assertEqual(entry["series"][0]["n_valid_trials"], 0)
        self.assertEqual(entry["series"][0]["n_failed_trials"], 18)
        self.assertEqual({item["path"] for item in entry["outputs"]}, {"fig04.png", "fig04.svg"})
        for item in entry["outputs"]:
            self.assertEqual(item["sha256"], plot.sha256(self.output / item["path"]))
        self.assertTrue((self.root / "file_index.csv").is_file())


if __name__ == "__main__":
    unittest.main()
