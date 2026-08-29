#!/usr/bin/env python3
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from pipeline.config import (
    DEVELOPMENT_COHORTS,
    EXTERNAL_COHORTS,
    FIGURES,
    INPUT_ROOT,
    OUTPUT_ROOT,
    PRIMARY_EXTERNAL_COHORTS,
    PROCESSED,
    RAW,
    REPRODUCIBILITY,
    RESULTS,
    TABLES,
)
from pipeline.io import ensure_dir, read_table, sha256, write_table
from scipy import stats
from scipy.special import expit, logit
from sklearn.metrics import roc_auc_score
from statsmodels.stats.meta_analysis import combine_effects

CHECKS = []


def independent_auc(labels, scores):
    labels, scores = np.asarray(labels, int), np.asarray(scores, float)
    ranks = stats.rankdata(scores, method="average"); n1, n0 = labels.sum(), (labels == 0).sum()
    return float((ranks[labels == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def independent_average_precision(labels, scores):
    frame = pd.DataFrame({"score": scores, "positive": np.asarray(labels, int) == 1})
    grouped = frame.groupby("score").positive.agg([("positive", "sum"), ("total", "size")]).sort_index(ascending=False)
    recall = grouped.positive.cumsum().to_numpy(float) / np.sum(labels)
    precision = grouped.positive.cumsum().to_numpy(float) / grouped.total.cumsum().to_numpy(float)
    return float(np.sum(np.diff(np.r_[0, recall]) * precision))


def check(name, observed, expected, passed=None):
    passed = observed == expected if passed is None else bool(passed)
    CHECKS.append({"check": name, "observed": observed, "expected": expected, "passed": passed})


def main():
    qc = read_table(RESULTS / "expression_qc/expression_qc_summary.csv")
    check("development_case_count", int(qc.n_case.sum()), 311)
    check("development_control_count", int(qc.n_control.sum()), 123)
    check("development_auto_exclusions", int(qc.n_qc_auto_excluded.sum()), 0)
    for cohort in DEVELOPMENT_COHORTS:
        check(f"{cohort}_processed_expression", (PROCESSED / f"{cohort}_gene_expression.csv.gz").exists(), True)
        check(f"{cohort}_limma", (RESULTS / f"differential_expression/{cohort}_gene_limma.tsv").exists(), True)

    common = read_table(RESULTS / "meta_analysis/complete_case_random_effects.tsv")
    strict = read_table(RESULTS / "meta_analysis/strict_reproducible_candidates.tsv")
    panel = read_table(RESULTS / "high_confidence_genes/high_confidence_44_genes.tsv")
    check("common_genes", len(common), 13_213)
    check("strict_candidates", len(strict), 397)
    check("high_confidence_genes", len(panel), 44)
    check("higher_lower_split", (int((panel.expected_sign == 1).sum()), int((panel.expected_sign == -1).sum())), (38, 6))

    pairs = read_table(RESULTS / "four_gene_model/four_gene_pairs.csv")
    check("four_gene_pairs", list(map(tuple, pairs[["up_gene", "down_gene"]].to_numpy())), [("PRR11", "GARRE1"), ("FIG4", "PLA2G7")])
    development = read_table(RESULTS / "four_gene_model/development_performance.csv")
    expected_development = {"GSE131761": .875795, "GSE134347": .862777, "GSE74224": .938535}
    for cohort, expected in expected_development.items():
        observed = development.loc[(development.cohort == cohort) & (development.model == "four_gene_apparent"), "auroc"].iloc[0]
        check(f"{cohort}_development_auroc", float(observed), expected, abs(observed - expected) < 5e-7)

    scores = read_table(RESULTS / "external_validation/subject_scores.csv")
    performance = read_table(RESULTS / "external_validation/cohort_performance.csv")
    expected_auc = {"GSE236713": .8734358974358974, "GSE189400": .7861476238624874, "GSE32707": .6625,
                    "GSE9960": .7413194444444444, "GSE28750": .8727272727272727}
    check("all_scored_evaluation_rows_including_sensitivity", len(scores), 544)
    check("all_scored_cases_controls_including_sensitivity", (int(scores.label.sum()), int((scores.label == 0).sum())), (366, 178))
    primary_scores = scores.loc[scores.cohort.isin(PRIMARY_EXTERNAL_COHORTS)]
    check("independent_external_subjects", len(primary_scores), 523)
    check("independent_external_cases_controls", (int(primary_scores.label.sum()), int((primary_scores.label == 0).sum())), (356, 167))
    check("unique_score_rows_within_dataset", int(scores.duplicated(["cohort", "sample_id"]).sum()), 0)
    for cohort in EXTERNAL_COHORTS:
        frame = scores.loc[scores.cohort.eq(cohort)]
        independent = roc_auc_score(frame.label, frame.four_gene_score)
        reported = performance.loc[(performance.cohort == cohort) & (performance.model == "four_gene"), "auroc"].iloc[0]
        check(f"{cohort}_external_auroc", float(reported), expected_auc[cohort], abs(reported - expected_auc[cohort]) < 1e-12)
        check(f"{cohort}_independent_auc_recalculation", float(independent), float(reported), abs(independent - reported) < 1e-15)
        check(f"{cohort}_rank_formula_auc", independent_auc(frame.label, frame.four_gene_score), float(reported),
              abs(independent_auc(frame.label, frame.four_gene_score) - reported) < 1e-15)
        reported_ap = performance.loc[(performance.cohort == cohort) & (performance.model == "four_gene"), "ap"].iloc[0]
        check(f"{cohort}_grouped_average_precision", independent_average_precision(frame.label, frame.four_gene_score), float(reported_ap),
              abs(independent_average_precision(frame.label, frame.four_gene_score) - reported_ap) < 1e-15)
    directions = read_table(RESULTS / "external_validation/four_gene_directions.csv")
    primary_directions = directions.loc[directions.cohort.isin(PRIMARY_EXTERNAL_COHORTS)]
    sensitivity_directions = directions.loc[directions.cohort.eq("GSE28750")]
    check("independent_external_direction_concordance", int(primary_directions.direction_concordant.astype(bool).sum()), 16)
    check("independent_external_direction_rows", len(primary_directions), 16)
    check("related_cohort_cross_platform_sensitivity_direction_concordance", int(sensitivity_directions.direction_concordant.astype(bool).sum()), 4)

    pooled = read_table(RESULTS / "external_validation/random_effects_auroc.csv").set_index("model")
    primary_performance = performance.loc[performance.cohort.isin(PRIMARY_EXTERNAL_COHORTS)]
    for model, frame in primary_performance.groupby("model"):
        independent = combine_effects(logit(frame.auroc.clip(1e-6, 1 - 1e-6)), frame.logit_auroc_bootstrap_variance, method_re="chi2")
        check(f"{model}_statsmodels_random_effects", float(expit(independent.mean_effect_re)), float(pooled.loc[model, "pooled_auroc"]),
              abs(expit(independent.mean_effect_re) - pooled.loc[model, "pooled_auroc"]) < 1e-12)
    differences = read_table(RESULTS / "external_validation/paired_differences.csv")
    pooled_difference = read_table(RESULTS / "external_validation/random_effects_paired_difference.csv").iloc[0]
    primary_differences = differences.loc[differences.cohort.isin(PRIMARY_EXTERNAL_COHORTS)]
    independent = combine_effects(primary_differences.auroc_difference, primary_differences.auroc_bootstrap_variance, method_re="chi2")
    check("paired_difference_statsmodels_random_effects", float(independent.mean_effect_re), float(pooled_difference.pooled_effect),
          abs(independent.mean_effect_re - pooled_difference.pooled_effect) < 1e-12)
    check("GSE28750_excluded_from_primary_pool", "GSE28750" in set(differences.cohort) and "GSE28750" not in set(primary_differences.cohort), True)

    for index in range(1, 7):
        check(f"Figure{index}", bool(list((FIGURES / "main_figures").glob(f"Figure{index}_*.pdf"))), True)
    for index in range(1, 5):
        check(f"Table{index}", bool(list((TABLES / "main_tables").glob(f"Table{index}_*.csv"))), True)

    checks = pd.DataFrame(CHECKS)
    ensure_dir(REPRODUCIBILITY); write_table(checks, REPRODUCIBILITY / "verification_checks.csv")
    files = [path for root in (PROCESSED, RESULTS, FIGURES, TABLES) for path in root.rglob("*") if path.is_file()]
    manifest = pd.DataFrame({"path": [str(path.relative_to(OUTPUT_ROOT)) for path in files], "sha256": [sha256(path) for path in files],
                             "size_bytes": [path.stat().st_size for path in files]})
    write_table(manifest, REPRODUCIBILITY / "artifact_manifest.csv")
    code_root = Path(__file__).resolve().parent
    sources = [
        *[path for root in (RAW / "development", RAW / "validation", RAW / "supporting_data") for path in root.rglob("*") if path.is_file()],
        *[path for path in code_root.rglob("*") if path.is_file() and path.suffix in {".py", ".R"}],
        INPUT_ROOT / "00_config/analysis_parameters.json",
        INPUT_ROOT / "00_config/cohorts.tsv",
        INPUT_ROOT / "00_config/environment/requirements-python.txt",
        INPUT_ROOT / "00_config/environment/requirements-r.txt",
    ]
    sources = sorted(set(sources))
    source_manifest = pd.DataFrame({
        "path": [str(path.relative_to(INPUT_ROOT)) for path in sources],
        "sha256": [sha256(path) for path in sources],
        "size_bytes": [path.stat().st_size for path in sources],
    })
    write_table(source_manifest, REPRODUCIBILITY / "input_and_code_manifest.csv")
    failed = checks.loc[~checks.passed]
    report = {"checks": len(checks), "passed": len(checks) - len(failed), "failed": len(failed),
              "status": "PASS" if failed.empty else "FAIL", "failed_checks": failed.to_dict("records")}
    (REPRODUCIBILITY / "verification_report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    if not failed.empty: raise SystemExit(1)


if __name__ == "__main__": main()
