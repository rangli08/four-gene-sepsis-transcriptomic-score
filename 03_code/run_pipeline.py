#!/usr/bin/env python3
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

from pipeline.io import ensure_inputs

CODE = Path(__file__).resolve().parent
LARGE_INPUTS = (
    (
        "01_raw_data/development/GSE134347/expression_matrix.txt",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE134nnn/GSE134347/matrix/GSE134347_series_matrix.txt.gz",
        "f1c91d4b994aba70ee01c65c07d78a60925da495f96372e69b4dbb2fe589d5f8",
        True,
    ),
    (
        "01_raw_data/validation/GSE236713/expression_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE236nnn/GSE236713/matrix/GSE236713_series_matrix.txt.gz",
        "b0ba144f690538f08196fa9584b91a009272e2a67650d07073faac21ecc70276",
        False,
    ),
)


def command(label, args, env, log):
    line = f"\n[{label}] {' '.join(map(str, args))}\n"; print(line, end=""); log.write(line)
    process = subprocess.Popen(args, env=env, cwd=CODE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    for output in process.stdout:
        print(output, end=""); log.write(output); log.flush()
    if process.wait(): raise subprocess.CalledProcessError(process.returncode, args)


def runtime_environment(input_root: Path, output_root: Path) -> dict[str, str]:
    temporary_root = Path(tempfile.gettempdir())
    return {
        **os.environ,
        "RANG_INPUT_ROOT": str(input_root),
        "RANG_OUTPUT_ROOT": str(output_root),
        "PYTHONPATH": str(CODE),
        "PYTHONPYCACHEPREFIX": str(temporary_root / "rang_lab_pycache"),
        "MPLCONFIGDIR": str(temporary_root / "rang_lab_mpl"),
        "R_LIBS_USER": str(input_root / "00_config/environment/r_library"),
    }


def main():
    parser = argparse.ArgumentParser(description="Reproduce the final 44-to-four-gene analysis from public inputs.")
    parser.add_argument("--input-root", type=Path, default=CODE.parent)
    parser.add_argument("--output-root", type=Path, default=CODE.parent)
    parser.add_argument("--external-bootstrap", type=int, default=5000)
    parser.add_argument("--development-bootstrap", type=int, default=2000)
    args = parser.parse_args()
    input_root = args.input_root.resolve()
    output = args.output_root.resolve(); (output / "09_logs").mkdir(parents=True, exist_ok=True)
    ensure_inputs(input_root, LARGE_INPUTS)
    timestamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    log_path = output / "09_logs" / f"pipeline_{timestamp}.log"
    env = runtime_environment(input_root, output)
    rscript = shutil.which("Rscript")
    if not rscript: raise FileNotFoundError("Rscript is required for limma and GO enrichment")
    def py(code):
        return [sys.executable, "-c", code]
    with log_path.open("w", encoding="utf-8") as log:
        command("tests", [sys.executable, "-m", "unittest", "discover", "-s", str(CODE / "tests"), "-v"], env, log)
        command("prepare", py("from pipeline.development import prepare_development; prepare_development()"), env, log)
        command("limma", [rscript, str(CODE / "R/differential_analysis.R"), f"--input-root={input_root}", f"--output-root={output}"], env, log)
        command("development", py(f"from pipeline.development import meta_analyse,select_high_confidence,build_four_gene_model; meta_analyse(); select_high_confidence(); build_four_gene_model({args.development_bootstrap})"), env, log)
        command("GO", [rscript, str(CODE / "R/go_enrichment.R"), f"--output-root={output}"], env, log)
        command("external", py(f"from pipeline.external import validate_external; validate_external({args.external_bootstrap})"), env, log)
        command("figures_and_tables", py("from pipeline.reporting import build_all; build_all()"), env, log)
        command("verification", [sys.executable, str(CODE / "verify.py")], env, log)
    print(f"Workflow complete: {log_path}")


if __name__ == "__main__": main()
