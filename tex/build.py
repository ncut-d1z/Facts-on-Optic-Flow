#!/usr/bin/env python3
"""Build the unchanged-paper transcription with XeLaTeX.

Run from any directory: python3 tex/build.py
Only a successful compilation replaces the checked-in PDF.
"""

from __future__ import annotations

import os
from pathlib import Path
import shutil
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parent
JOB = "facts-on-optic-flow"


def tex_environment() -> dict[str, str]:
    env = os.environ.copy()
    kpsewhich = shutil.which("kpsewhich")
    if not kpsewhich:
        return env

    def locate(name: str) -> str:
        result = subprocess.run(
            [kpsewhich, name], env=env, text=True, capture_output=True, check=False
        )
        return result.stdout.strip() if result.returncode == 0 else ""

    # Some minimal Debian containers retain TeX Live files but omit /var/lib
    # filename databases and prebuilt formats. Search the installed trees
    # directly and create a private format; no system files are modified.
    distro = Path("/usr/share/texlive/texmf-dist")
    if not locate("article.cls") and (distro / "tex/latex/base/article.cls").is_file():
        env["TEXMF"] = "{/etc/texmf,/usr/share/texlive/texmf-dist,/usr/share/texmf}"
    if not locate("xelatex.fmt") and locate("xelatex.ini"):
        xetex = shutil.which("xetex")
        if not xetex:
            raise RuntimeError("XeTeX is required to initialize the XeLaTeX format.")
        cache = ROOT / ".build/texmf"
        cache.mkdir(parents=True, exist_ok=True)
        if not (cache / "xelatex.fmt").is_file():
            command = [
                xetex, "-ini", "-etex", "-jobname=xelatex", "-progname=xelatex",
                "-interaction=nonstopmode", "-halt-on-error", "xelatex.ini",
            ]
            result = subprocess.run(
                command, cwd=cache, env=env, text=True,
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False,
            )
            (cache / "format-build.txt").write_text(result.stdout, encoding="utf-8")
            if result.returncode:
                raise RuntimeError(f"XeLaTeX format initialization failed: {cache}")
        env["TEXFORMATS"] = str(cache) + os.pathsep + env.get("TEXFORMATS", "")
    return env


def main() -> None:
    engine = shutil.which("xelatex")
    if not engine:
        raise SystemExit("Install XeLaTeX (TeX Live or MiKTeX) and put xelatex on PATH.")
    (ROOT / "output").mkdir(exist_ok=True)
    (ROOT / ".build").mkdir(exist_ok=True)
    env = tex_environment()
    version = subprocess.check_output([engine, "--version"], env=env, text=True)
    with tempfile.TemporaryDirectory(prefix="xelatex-", dir=ROOT / ".build") as tmp:
        command = [
            engine, "-interaction=nonstopmode", "-halt-on-error", "-file-line-error",
            f"-output-directory={tmp}", f"{JOB}.tex",
        ]
        result = subprocess.run(
            command, cwd=ROOT, env=env, text=True, encoding="utf-8", errors="replace",
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False,
        )
        log = version.splitlines()[0] + "\n\n" + result.stdout
        log_path = ROOT / "output/build-console.txt"
        log_path.write_text(log, encoding="utf-8")
        pdf = Path(tmp) / f"{JOB}.pdf"
        if result.returncode or not pdf.is_file():
            raise SystemExit(f"XeLaTeX failed; see {log_path}. The previous PDF is retained.")
        if any(x in result.stdout for x in ["Missing character:", "Overfull ", "LaTeX Font Warning"]):
            raise SystemExit(f"Typesetting diagnostics need review; see {log_path}.")
        shutil.copy2(pdf, ROOT / "output" / pdf.name)
    print(f"Built {ROOT / 'output' / (JOB + '.pdf')}")
    print(version.splitlines()[0])


if __name__ == "__main__":
    main()
