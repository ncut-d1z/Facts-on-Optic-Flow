#!/usr/bin/env python3
"""Exercise the public CLI and persisted protocol, using only the standard library."""
import csv
import pathlib
import subprocess
import sys
import tempfile

binary = pathlib.Path(sys.argv[1]).resolve()


def invoke(*args, code=0):
    result = subprocess.run([str(binary), *map(str, args)], text=True,
                            capture_output=True, check=False)
    assert result.returncode == code, (args, result.returncode, result.stdout, result.stderr)
    if args and str(args[0]) not in ("--help", "--version"):
        rows = list(csv.DictReader(result.stdout.splitlines()))
        assert len(rows) == 1, result.stdout
        assert rows[0]["schema_version"] == "1"
    return result


def read_row(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return next(csv.DictReader(stream))


with tempfile.TemporaryDirectory(prefix="fof-cli-") as raw:
    root = pathlib.Path(raw)
    assert "source_revision=" in invoke("--version").stdout
    assert "noise-relative" in invoke("--help").stdout
    invoke("simulate", "--points", "-1", "--output-dir", root / "bad", code=2)
    invoke("simulate", "--noise-relative", "nan", "--output-dir", root / "bad", code=2)
    invoke("simulate", "--points", "10x", "--output-dir", root / "bad", code=2)
    invoke("simulate", "--seed", "-1", "--output-dir", root / "bad", code=2)
    invoke("simulate", "--points", "10", "--points", "20", "--output-dir", root / "bad", code=2)
    invoke("solve", "--input", root / "missing.csv", "--output-dir", root / "missing", code=3)
    invoke("reproduce", "--figure", "9", "--output-dir", root / "bad", code=2)
    limited = root / "iteration-limit"
    invoke("simulate", "--noise-relative", "0", "--max-iterations", "1",
           "--output-dir", limited, code=5)
    assert read_row(limited / "estimate.csv")["solver_status"] == "IterationLimit"

    simulation = root / "rotation"
    invoke("simulate", "--model", "rotation-only", "--rotation", "0.1,-0.2,0.3",
           "--noise-relative", "0", "--points", "20", "--output-dir", simulation)
    original = read_row(simulation / "estimate.csv")
    assert original["solver_status"] == "RotationOnlySolved"
    for key, expected in (("R_x", .1), ("R_y", -.2), ("R_z", .3)):
        assert abs(float(original[key]) - expected) < 1e-12
    assert original["t_x"] == "" and original["t_y"] == "" and original["t_z"] == ""

    replay = root / "replay"
    invoke("solve", "--model", "rotation-only", "--input", simulation / "observations.csv",
           "--output-dir", replay)
    replay_row = read_row(replay / "estimate.csv")
    for key in ("R_x", "R_y", "R_z"):
        assert original[key] == replay_row[key], (original, replay_row)
    before = (simulation / "estimate.csv").read_bytes()
    invoke("simulate", "--output-dir", simulation, code=3)
    assert (simulation / "estimate.csv").read_bytes() == before

    malformed = root / "radial.csv"
    malformed.write_text("id,d_x,d_y,d_z,p_x,p_y,p_z\n1,0,0,1,0,0,1\n"
                         "2,1,0,0,0,1,0\n", encoding="utf-8")
    invoke("solve", "--model", "rotation-only", "--input", malformed,
           "--output-dir", root / "radial-result", code=2)

    config = root / "invalid.ini"
    config.write_text("[solver]\nmade_up_parameter=1\n", encoding="utf-8")
    invoke("solve", "--input", simulation / "observations.csv", "--config", config,
           "--output-dir", root / "badconfig", code=2)

    config.write_text("[solver]\nmodel=rotation-only\n", encoding="utf-8")
    invoke("solve", "--input", simulation / "observations.csv", "--config", config,
           "--output-dir", root / "configured")
    configured = read_row(root / "configured" / "estimate.csv")
    assert configured["solver_status"] == "RotationOnlySolved"

    batch = root / "batch"
    invoke("reproduce", "--figure", "4", "--trials", "2",
           "--failure-policy", "strict", "--output-dir", batch)
    with (batch / "fig04" / "trials.csv").open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) > 2 and all(r["solver_status"] == "RotationOnlySolved" for r in rows)
    assert (batch / "manifest.ini").is_file()

print("CLI integration tests passed")
