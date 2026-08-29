from __future__ import annotations

import re

import numpy as np
import pandas as pd
from scipy import stats

from .config import (
    BASE_BOOTSTRAP,
    BASE_SEED,
    DEVELOPMENT_COHORTS,
    PROCESSED,
    RESULTS,
    development_dir,
)
from .io import (
    aggregate_features,
    ensure_dir,
    percentile_ranks,
    read_geo_matrix,
    read_table,
    write_table,
)
from .statistics import auc, bh_adjust, dl_random_effects, stratified_bootstrap


def _batch_proxy(cohort: str, titles: pd.Series) -> np.ndarray:
    if cohort != "GSE131761":
        return np.repeat("not_available", len(titles))
    values = []
    for title in titles.astype(str):
        if re.search(r"^Control", title, re.IGNORECASE): value = "reference_control"
        elif re.search(r"^REA15", title, re.IGNORECASE): value = "REA15"
        elif re.search(r"^REA16", title, re.IGNORECASE): value = "REA16"
        elif re.search(r"^REA17", title, re.IGNORECASE): value = "REA17"
        elif re.search(r"(?:exp2|expII|esp2)$", title, re.IGNORECASE): value = "experiment_2"
        elif re.search(r"(?:exp1|expI)$", title, re.IGNORECASE): value = "experiment_1"
        else: value = "other"
        values.append(value)
    return np.asarray(values)


def _robust_abs_z(values: np.ndarray) -> np.ndarray:
    centre = np.nanmedian(values)
    spread = 1.4826 * np.nanmedian(np.abs(values - centre))
    return np.zeros(len(values)) if not np.isfinite(spread) or spread == 0 else np.abs(values - centre) / spread


def prepare_development() -> None:
    qc_dir = ensure_dir(RESULTS / "expression_qc")
    ensure_dir(PROCESSED)
    summaries = []
    for cohort in DEVELOPMENT_COHORTS:
        source = development_dir(cohort)
        features, samples, expression = read_geo_matrix(source / "expression_matrix.txt")
        metadata = read_table(source / "sample_metadata.tsv", dtype=str).set_index("gsm").loc[samples].reset_index()
        if metadata.gsm.duplicated().any() or len(np.unique(samples)) != len(samples):
            raise ValueError(f"{cohort}: duplicated sample identifiers")
        finite = np.isfinite(expression)
        nonfinite = (~finite).sum(axis=0)
        quantiles = np.nanquantile(expression, [.01, .25, .5, .75, .99], axis=0).T
        iqr = quantiles[:, 3] - quantiles[:, 1]
        variance = np.nanvar(expression, axis=1)
        complete = np.flatnonzero(np.isfinite(variance) & finite.all(axis=1))
        top = complete[np.argsort(variance[complete], kind="mergesort")[::-1]]
        pca_input = expression[top[:2_000]].T
        pca_input -= pca_input.mean(axis=0)
        u, singular, _ = np.linalg.svd(pca_input, full_matrices=False)
        pca = u[:, :5] * singular[:5]
        pca_fraction = singular**2 / np.sum(singular**2)
        correlation = np.corrcoef(expression[top[:5_000]], rowvar=False)
        np.fill_diagonal(correlation, np.nan)
        connectivity = np.nanmedian(correlation, axis=0)
        cutoff = np.nanmedian(connectivity) - 5 * 1.4826 * np.nanmedian(np.abs(connectivity - np.nanmedian(connectivity)))
        distribution_flag = (_robust_abs_z(quantiles[:, 2]) > 5) | (_robust_abs_z(iqr) > 5)
        connectivity_flag = connectivity < cutoff
        missing_flag = nonfinite / expression.shape[0] > .01
        auto_exclude = missing_flag | (distribution_flag & connectivity_flag)
        metadata["batch_proxy"] = _batch_proxy(cohort, metadata.title)
        qc = metadata.copy()
        for name, values in {
            "nonfinite_fraction": nonfinite / expression.shape[0], "q01": quantiles[:, 0], "median": quantiles[:, 2],
            "q99": quantiles[:, 4], "iqr": iqr, "top5000_median_correlation": connectivity,
            "flag_distribution": distribution_flag, "flag_low_connectivity": connectivity_flag,
            "flag_missing": missing_flag, "qc_auto_exclude": auto_exclude,
        }.items(): qc[name] = values
        qc["primary_analysis_included"] = metadata.primary_included_metadata.eq("yes") & ~auto_exclude
        write_table(qc, qc_dir / f"{cohort}_sample_qc.csv")
        pca_table = pd.DataFrame({"gsm": samples, **{f"PC{i + 1}": pca[:, i] for i in range(5)}})
        write_table(pca_table, qc_dir / f"{cohort}_pca_scores.csv")

        keep = qc.primary_analysis_included.to_numpy(bool)
        mapping = read_table(source / "platform_annotation.tsv", dtype=str)
        genes, gene_expression = aggregate_features(features, expression[:, keep], mapping)
        sample_ids = samples[keep]
        matrix = pd.DataFrame(gene_expression, index=genes, columns=sample_ids)
        matrix.index.name = "gene_symbol"
        matrix.to_csv(
            PROCESSED / f"{cohort}_gene_expression.csv.gz",
            compression={"method": "gzip", "mtime": 0},
            float_format="%.10g",
        )
        processed_metadata = qc.loc[keep].reset_index(drop=True)
        write_table(processed_metadata, PROCESSED / f"{cohort}_metadata.csv")
        summaries.append({
            "cohort": cohort, "n_features": len(features), "n_mapped_genes": len(genes), "n_samples": len(samples),
            "n_case": int((processed_metadata.primary_label == "1").sum()),
            "n_control": int((processed_metadata.primary_label == "0").sum()),
            "n_qc_auto_excluded": int(auto_exclude.sum()), "pc1_variance_fraction": pca_fraction[0],
            "median_connectivity": float(np.nanmedian(connectivity)),
        })
    write_table(pd.DataFrame(summaries), qc_dir / "expression_qc_summary.csv")


def load_processed(cohort: str) -> dict[str, object]:
    matrix = pd.read_csv(PROCESSED / f"{cohort}_gene_expression.csv.gz", index_col=0)
    metadata = read_table(PROCESSED / f"{cohort}_metadata.csv", dtype=str)
    if not np.array_equal(matrix.columns.astype(str), metadata.gsm.to_numpy(str)):
        raise ValueError(f"{cohort}: processed expression/metadata mismatch")
    labels = pd.to_numeric(metadata.primary_label, errors="raise").to_numpy(int)
    return {"expression": matrix.to_numpy(float), "genes": matrix.index.astype(str).to_numpy(),
            "sample_ids": matrix.columns.astype(str).to_numpy(), "metadata": metadata, "labels": labels}


def meta_analyse() -> None:
    output = ensure_dir(RESULTS / "meta_analysis")
    tables = []
    for cohort in DEVELOPMENT_COHORTS:
        frame = read_table(RESULTS / "differential_expression" / f"{cohort}_gene_limma.tsv")
        frame["cohort"] = cohort
        tables.append(frame)
    long = pd.concat([
        frame[["cohort", "gene_symbol", "logFC", "P.Value", "adj.P.Val", "adjusted_standardized_effect", "adjusted_standardized_se"]]
        .rename(columns={"adjusted_standardized_effect": "effect", "adjusted_standardized_se": "se"})
        for frame in tables
    ], ignore_index=True)
    rows = []
    for gene, group in long.groupby("gene_symbol", sort=True):
        group = group.sort_values("cohort")
        by_cohort = group.set_index("cohort")
        if len(group) == 1:
            estimate, se = float(group.effect.iloc[0]), float(group.se.iloc[0])
            meta = {"ci_low": estimate - 1.96 * se, "ci_high": estimate + 1.96 * se,
                    "tau2": 0.0, "q": 0.0, "q_df": 0, "i2_percent": 0.0}
        else:
            meta = dl_random_effects(group.effect, group.se.astype(float) ** 2)
            estimate, se = meta["pooled_effect"], meta["pooled_se"]
        rows.append({
            "gene_symbol": gene, "effect_random": estimate, "se_random": se, "ci_low": meta["ci_low"], "ci_high": meta["ci_high"],
            "z": estimate / se, "p_random": 2 * stats.norm.sf(abs(estimate / se)), "tau2_dl": meta["tau2"],
            "q": meta["q"], "q_df": meta["q_df"], "i2_percent": meta["i2_percent"], "n_cohorts": len(group),
            "min_cohort_p": float(group["P.Value"].min()), "max_cohort_p": float(group["P.Value"].max()),
            "max_cohort_fdr": float(group["adj.P.Val"].max()),
            "direction_concordant": bool(len(np.unique(np.sign(group.effect))) == 1),
            **{f"{cohort}_effect": float(by_cohort.loc[cohort, "effect"]) for cohort in by_cohort.index},
            **{f"{cohort}_p": float(by_cohort.loc[cohort, "P.Value"]) for cohort in by_cohort.index},
        })
    meta = pd.DataFrame(rows)
    meta["fdr_random"] = bh_adjust(meta.p_random)
    meta = meta.assign(_abs=meta.effect_random.abs()).sort_values(["fdr_random", "_abs"], ascending=[True, False]).drop(columns="_abs")
    # Preserve the locked multiplicity family: BH is applied to every gene
    # with at least one cohort estimate, then the three-cohort complete cases
    # are used for screening.  This ordering is reported explicitly.
    complete = meta.loc[meta.n_cohorts.eq(3)].copy()
    strict = complete.loc[
        complete.fdr_random.lt(.01) & complete.direction_concordant & complete.i2_percent.lt(50)
        & complete.effect_random.abs().ge(.3) & complete.max_cohort_p.lt(.05)
    ].copy()
    write_table(complete, output / "complete_case_random_effects.tsv")
    write_table(strict, output / "strict_reproducible_candidates.tsv")


def select_high_confidence() -> pd.DataFrame:
    output = ensure_dir(RESULTS / "high_confidence_genes")
    strict = read_table(RESULTS / "meta_analysis" / "strict_reproducible_candidates.tsv")
    data = load_processed("GSE131761")
    metadata, labels = data["metadata"], data["labels"]
    counts = pd.crosstab(metadata.batch_proxy, labels).reindex(columns=[0, 1], fill_value=0)
    strata = counts.loc[counts.min(axis=1).ge(5)].index
    if len(strata) != 3:
        raise ValueError(f"Expected three comparable GSE131761 strata, observed {len(strata)}")
    expression = pd.DataFrame(data["expression"], index=data["genes"])
    genes = strict.gene_symbol.astype(str).tolist()
    rows = []
    for stratum in strata:
        case = metadata.batch_proxy.eq(stratum).to_numpy() & (labels == 1)
        control = metadata.batch_proxy.eq(stratum).to_numpy() & (labels == 0)
        selected = expression.loc[genes].to_numpy(float)
        difference = selected[:, case].mean(1) - selected[:, control].mean(1)
        pooled = np.sqrt((selected[:, case].var(1, ddof=1) + selected[:, control].var(1, ddof=1)) / 2)
        rows.extend({"gene_symbol": gene, "stratum": stratum, "n_case": int(case.sum()), "n_control": int(control.sum()),
                     "raw_log2_difference": delta, "standardized_difference": delta / sd}
                    for gene, delta, sd in zip(genes, difference, pooled))
    stratum_effects = pd.DataFrame(rows)
    write_table(stratum_effects, output / "GSE131761_internal_stratum_effects.tsv")
    expected = strict.copy()
    expected["expected_sign"] = np.sign(expected.effect_random).astype(int)
    concordance = stratum_effects.merge(expected[["gene_symbol", "expected_sign"]])
    concordance["direction_concordant"] = np.sign(concordance.raw_log2_difference) == concordance.expected_sign
    stable = concordance.groupby("gene_symbol").direction_concordant.agg([("n_strata", "size"), ("n_concordant", "sum"), ("all_strata_concordant", "all")]).reset_index()
    panel = expected.merge(stable)
    cohort_p = [f"{cohort}_p" for cohort in DEVELOPMENT_COHORTS]
    panel["all_cohort_p_lt_001"] = panel[cohort_p].lt(.01).all(axis=1)
    panel["high_confidence"] = (
        panel.all_strata_concordant & panel.all_cohort_p_lt_001 & panel.i2_percent.lt(30)
        & panel.fdr_random.lt(1e-10) & panel.effect_random.abs().ge(.6)
    )
    panel = panel.sort_values(["high_confidence", "fdr_random", "effect_random"], ascending=[False, True, False])
    shortlist = panel.loc[panel.high_confidence].copy()
    write_table(panel, output / "candidate_stability.tsv")
    write_table(shortlist, output / "high_confidence_44_genes.tsv")
    return shortlist


def _score_pairs(ranks: pd.DataFrame, pairs: pd.DataFrame) -> np.ndarray:
    return sum((ranks.loc[row.up_gene] - ranks.loc[row.down_gene]).to_numpy(float) for row in pairs.itertuples())


def build_four_gene_model(n_boot: int = BASE_BOOTSTRAP) -> None:
    output = ensure_dir(RESULTS / "four_gene_model")
    panel = read_table(RESULTS / "high_confidence_genes" / "high_confidence_44_genes.tsv")
    if (len(panel), int(panel.expected_sign.eq(1).sum()), int(panel.expected_sign.eq(-1).sum())) != (44, 38, 6):
        raise ValueError("High-confidence panel is not 44 genes with a 38/6 direction split")
    cohort_data = {}
    for cohort in DEVELOPMENT_COHORTS:
        data = load_processed(cohort)
        ranks = pd.DataFrame(percentile_ranks(data["expression"]), index=data["genes"])
        missing = sorted(set(panel.gene_symbol) - set(ranks.index))
        if missing: raise ValueError(f"{cohort}: missing high-confidence genes: {missing}")
        cohort_data[cohort] = {**data, "ranks": ranks}
    pairs = enumerate_pairs(cohort_data, panel, DEVELOPMENT_COHORTS)
    selected = select_nonoverlapping_pairs(pairs)
    write_table(pairs.assign(selected=pairs.set_index(["up_gene", "down_gene"]).index.isin(selected.set_index(["up_gene", "down_gene"]).index)), output / "all_direction_compatible_pairs.csv")
    write_table(selected, output / "four_gene_pairs.csv")

    metrics, scores, loco_rows = [], [], []
    for index, cohort in enumerate(DEVELOPMENT_COHORTS):
        data = cohort_data[cohort]
        labels, ranks = data["labels"], data["ranks"]
        score4 = _score_pairs(ranks, selected)
        score44 = (ranks.loc[panel.gene_symbol].to_numpy(float) * panel.expected_sign.to_numpy(float)[:, None]).mean(0)
        for model, score in (("four_gene_apparent", score4), ("high_confidence_44", score44)):
            metrics.append({"cohort": cohort, "evaluation": "apparent", "model": model,
                            **stratified_bootstrap(labels, score, n_boot, BASE_SEED + 10 * index + len(metrics))})
        training = tuple(item for item in DEVELOPMENT_COHORTS if item != cohort)
        loco_pairs = select_nonoverlapping_pairs(enumerate_pairs(cohort_data, panel, training))
        loco_score = _score_pairs(ranks, loco_pairs)
        metrics.append({"cohort": cohort, "evaluation": "leave_one_cohort_out", "model": "four_gene_selection_algorithm",
                        **stratified_bootstrap(labels, loco_score, n_boot, BASE_SEED + 100 + index)})
        loco_pairs.insert(0, "held_out_cohort", cohort)
        loco_pairs.insert(1, "training_cohorts", ";".join(training))
        loco_rows.append(loco_pairs)
        scores.append(pd.DataFrame({"cohort": cohort, "sample_id": data["sample_ids"], "label": labels,
                                    "four_gene_score": score4, "high_confidence_44_score": score44,
                                    "leave_one_cohort_out_score": loco_score}))
    write_table(pd.DataFrame(metrics), output / "development_performance.csv")
    write_table(pd.concat(scores, ignore_index=True), output / "development_sample_scores.csv")
    write_table(pd.concat(loco_rows, ignore_index=True), output / "leave_one_cohort_out_pairs.csv")


def enumerate_pairs(cohort_data: dict, panel: pd.DataFrame, cohorts) -> pd.DataFrame:
    up = sorted(panel.loc[panel.expected_sign.eq(1), "gene_symbol"].astype(str))
    down = sorted(panel.loc[panel.expected_sign.eq(-1), "gene_symbol"].astype(str))
    rows = []
    for up_gene in up:
        for down_gene in down:
            values = {
                cohort: auc(cohort_data[cohort]["labels"], cohort_data[cohort]["ranks"].loc[up_gene] - cohort_data[cohort]["ranks"].loc[down_gene])
                for cohort in cohorts
            }
            rows.append({
                "up_gene": up_gene, "down_gene": down_gene, **{f"{cohort}_auroc": value for cohort, value in values.items()},
                "minimum_training_auroc": min(values.values()), "mean_training_auroc": float(np.mean(list(values.values()))),
            })
    return pd.DataFrame(rows).sort_values(
        ["minimum_training_auroc", "mean_training_auroc", "up_gene", "down_gene"],
        ascending=[False, False, True, True], kind="mergesort",
    ).reset_index(drop=True)


def select_nonoverlapping_pairs(pair_table: pd.DataFrame, count: int = 2) -> pd.DataFrame:
    chosen, used = [], set()
    for row in pair_table.itertuples(index=False):
        genes = {row.up_gene, row.down_gene}
        if genes.isdisjoint(used):
            chosen.append(row._asdict())
            used.update(genes)
            if len(chosen) == count:
                break
    if len(chosen) != count:
        raise RuntimeError(f"Could not select {count} non-overlapping pairs")
    result = pd.DataFrame(chosen)
    result.insert(0, "pair_order", np.arange(1, count + 1))
    return result
