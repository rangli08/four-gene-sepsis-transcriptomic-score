from __future__ import annotations

import os
from pathlib import Path

DEFAULT_ROOT = Path(__file__).resolve().parents[2]
INPUT_ROOT = Path(os.environ.get("RANG_INPUT_ROOT", DEFAULT_ROOT)).resolve()
OUTPUT_ROOT = Path(os.environ.get("RANG_OUTPUT_ROOT", DEFAULT_ROOT)).resolve()

DEVELOPMENT_COHORTS = ("GSE131761", "GSE134347", "GSE74224")
PRIMARY_EXTERNAL_COHORTS = ("GSE236713", "GSE189400", "GSE32707", "GSE9960")
RELATED_COHORT_CROSS_PLATFORM_SENSITIVITY_COHORTS = ("GSE28750",)
EXTERNAL_COHORTS = PRIMARY_EXTERNAL_COHORTS + RELATED_COHORT_CROSS_PLATFORM_SENSITIVITY_COHORTS

SEPTICYTE_COEFFICIENTS = {"PLAC8": 1, "PLA2G7": -1, "LAMP1": 1, "CEACAM4": -1}

BASE_BOOTSTRAP = 2_000
EXTERNAL_BOOTSTRAP = 5_000
BASE_SEED = 20_260_825

RAW = INPUT_ROOT / "01_raw_data"
PROCESSED = OUTPUT_ROOT / "02_processed_data"
RESULTS = OUTPUT_ROOT / "04_results"
FIGURES = OUTPUT_ROOT / "05_figures"
TABLES = OUTPUT_ROOT / "06_tables"
REPRODUCIBILITY = OUTPUT_ROOT / "08_reproducibility"
LOGS = OUTPUT_ROOT / "09_logs"


def development_dir(cohort: str) -> Path:
    return RAW / "development" / cohort


def validation_dir(cohort: str) -> Path:
    return RAW / "validation" / cohort
