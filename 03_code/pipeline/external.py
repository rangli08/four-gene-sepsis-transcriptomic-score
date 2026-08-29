from __future__ import annotations

import csv
import gzip
import io
import re
from collections import defaultdict
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats

from .config import (
    BASE_SEED,
    EXTERNAL_BOOTSTRAP,
    EXTERNAL_COHORTS,
    PRIMARY_EXTERNAL_COHORTS,
    RAW,
    RESULTS,
    SEPTICYTE_COEFFICIENTS,
    validation_dir,
)
from .io import (
    aggregate_features,
    ensure_dir,
    percentile_ranks,
    read_geo_matrix,
    read_table,
    write_table,
)
from .statistics import (
    dl_random_effects,
    paired_bootstrap,
    pool_auc,
    stratified_bootstrap,
)


@dataclass
class ExternalData:
    cohort: str
    sample_id: np.ndarray
    group: np.ndarray
    label: np.ndarray
    gene_id: np.ndarray
    expression: np.ndarray
    symbol_to_id: dict[str, str]
    panel_coverage: str


def _stable_symbol_map(symbols, id_column):
    source = read_table(RAW / "supporting_data/platform_annotations/GSE131761_probe_to_gene_accession_validated.tsv", dtype=str)
    use = source.loc[source.gene_symbol.isin(symbols) & source[id_column].ne(""), ["gene_symbol", id_column]].drop_duplicates()
    counts = use.groupby("gene_symbol")[id_column].nunique()
    if set(counts.index) != set(symbols) or not counts.eq(1).all():
        raise ValueError(f"Symbols do not map uniquely to {id_column}")
    return use.drop_duplicates("gene_symbol").set_index("gene_symbol")[id_column].to_dict()


def _parse_gse189400_soft(path):
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        blocks = handle.read().split("^SAMPLE = ")[1:]
    rows = []
    for block in blocks:
        lines, characteristics = block.splitlines(), {}
        title = next(
            (line.split(" = ", 1)[1].strip() for line in lines if line.startswith("!Sample_title = ")),
            "",
        )
        for line in lines:
            if line.startswith("!Sample_characteristics_ch1 = ") and ": " in line:
                key, value = line.split(" = ", 1)[1].split(": ", 1); characteristics[key.lower()] = value
        rows.append({"gsm": lines[0].strip(), "participant_id": "_".join(title.split("_")[:2]),
                     "disease_state": characteristics.get("disease state", "")})
    metadata = pd.DataFrame(rows)
    metadata["label"] = metadata.disease_state.map({"No-Sepsis": 0, "SepsisBSI": 1, "Sepsisperiph": 1})
    if len(metadata) != 221 or metadata.gsm.duplicated().any() or metadata.participant_id.duplicated().any() or metadata.label.isna().any():
        raise ValueError("Unexpected GSE189400 official metadata")
    return metadata


def load_gse189400() -> ExternalData:
    source = validation_dir("GSE189400")
    metadata = _parse_gse189400_soft(source / "source_metadata.soft.gz")
    with (source / "expression_matrix.csv").open(encoding="utf-8-sig", newline="") as handle:
        raw_header = next(csv.reader(handle))[1:]
    frame = pd.read_csv(source / "expression_matrix.csv", index_col=0, low_memory=False)
    values = frame.to_numpy(float)
    if not np.all(np.isfinite(values)) or (values < 0).any() or not np.array_equal(values, np.floor(values)):
        raise ValueError("GSE189400 count matrix is invalid")
    keep = np.char.count(frame.index.to_numpy(dtype=str), ".") == 1
    frame = frame.iloc[keep].copy(); frame.index = frame.index.astype(str).str.split(".").str[0]
    if frame.index.duplicated().any(): raise ValueError("Duplicated GSE189400 Ensembl IDs")
    groups = defaultdict(list)
    for column in frame.columns.astype(str): groups[re.sub(r"\.\d+$", "", column)].append(column)
    if any(participant not in groups for participant in metadata.participant_id):
        raise ValueError("Eligible GSE189400 participant absent from count matrix")
    counts = np.column_stack([frame[groups[participant]].sum(axis=1).to_numpy(float) for participant in metadata.participant_id])
    if sum(len(groups[p]) == 2 for p in metadata.participant_id) != 20 or sum(raw_header.count(p) == 2 for p in metadata.participant_id) != 20:
        raise ValueError("GSE189400 duplicate-column audit changed")
    library = counts.sum(0)
    if np.any(library <= 0): raise ValueError("GSE189400 contains an empty count library")
    expression = np.log2(counts / library * 1_000_000 + 1)
    panel = read_table(RESULTS / "high_confidence_genes/high_confidence_44_genes.tsv")
    symbols = set(panel.gene_symbol) | set(SEPTICYTE_COEFFICIENTS)
    return ExternalData("GSE189400", metadata.participant_id.to_numpy(str), metadata.disease_state.to_numpy(str),
                        metadata.label.to_numpy(int), frame.index.to_numpy(str), expression,
                        _stable_symbol_map(symbols, "ensembl_id"), "44/44")


def _parse_gse32707_soft(path):
    platform_lines, samples, current, in_platform = [], [], None, False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if line == "!platform_table_begin": in_platform = True; continue
            if line == "!platform_table_end": in_platform = False; continue
            if in_platform: platform_lines.append(line); continue
            if line.startswith("^SAMPLE = "):
                if current: samples.append(current)
                current = {"gsm": line.split(" = ", 1)[1], "source_name": "", "subject_id": "", "descriptions": []}
            elif current and line.startswith("!Sample_source_name_ch1 = "): current["source_name"] = line.split(" = ", 1)[1]
            elif current and line.startswith("!Sample_description = "): current["descriptions"].append(line.split(" = ", 1)[1])
            elif current and line.lower().startswith("!sample_characteristics_ch1 = subject id: "): current["subject_id"] = line.rsplit(": ", 1)[1]
    if current: samples.append(current)
    metadata = pd.DataFrame([{**{k: v for k, v in row.items() if k != "descriptions"}, "raw_array_key": row["descriptions"][1]} for row in samples])
    platform = pd.read_csv(io.StringIO("\n".join(platform_lines)), sep="\t", dtype=str, keep_default_na=False)
    if len(metadata) != 144 or metadata.gsm.duplicated().any(): raise ValueError("Unexpected GSE32707 SOFT metadata")
    return platform, metadata


def _quantile_normalize(matrix):
    order = np.argsort(matrix, axis=0, kind="mergesort")
    sorted_values = np.take_along_axis(matrix, order, axis=0); target = sorted_values.mean(1)
    normalized = np.empty_like(matrix)
    for column in range(matrix.shape[1]):
        values = sorted_values[:, column]; starts = np.r_[0, np.flatnonzero(np.diff(values)) + 1]; stops = np.r_[starts[1:], len(values)]
        normalized[order[:, column], column] = np.repeat(np.add.reduceat(target, starts) / (stops - starts), stops - starts)
    return normalized


def load_gse32707() -> ExternalData:
    source = validation_dir("GSE32707")
    platform, metadata = _parse_gse32707_soft(source / "source_metadata.soft.gz")
    raw = pd.read_csv(source / "expression_matrix.txt", sep="\t", low_memory=False)
    signal_columns = [column for column in raw.columns if column.endswith(".AVG_Signal")]
    expected = (metadata.raw_array_key + ".AVG_Signal").tolist()
    if len(raw) != 47220 or len(signal_columns) != 144 or set(signal_columns) != set(expected):
        raise ValueError("Unexpected GSE32707 raw matrix")
    signals = raw[signal_columns].to_numpy(float)
    if not np.all(np.isfinite(signals)) or (signals <= 0).any(): raise ValueError("Invalid GSE32707 signals")
    normalized = _quantile_normalize(np.log2(signals))
    valid = platform.loc[platform.Entrez_Gene_ID.str.fullmatch(r"\d+", na=False), ["ID", "Entrez_Gene_ID"]]
    if valid.ID.duplicated().any() or raw.PROBE_ID.astype(str).duplicated().any():
        raise ValueError("GSE32707 contains duplicated probe identifiers")
    position = {probe: i for i, probe in enumerate(raw.PROBE_ID.astype(str))}
    valid = valid.loc[valid.ID.isin(position)].copy(); valid["row"] = valid.ID.map(position)
    if (len(valid), valid.Entrez_Gene_ID.nunique()) != (43_950, 30_492):
        raise ValueError("GSE32707 platform mapping audit changed")
    genes = pd.DataFrame(normalized[valid.row], index=valid.Entrez_Gene_ID).groupby(level=0, sort=True).mean()
    metadata["signal_column"] = metadata.raw_array_key + ".AVG_Signal"; column_position = {name: i for i, name in enumerate(signal_columns)}
    primary = metadata.loc[metadata.source_name.isin({"Sepsis Day 0", "se/ARDS Day 0", "SIRS Day 0"})]
    if primary.subject_id.eq("").any(): raise ValueError("GSE32707 Day 0 subject identifier is missing")
    matrices, rows = [], []
    for subject, group in primary.groupby("subject_id", sort=False):
        indices = [column_position[name] for name in group.signal_column]
        matrices.append(genes.to_numpy(float)[:, indices].mean(1))
        source_name = group.source_name.unique()
        if len(source_name) != 1: raise ValueError("Inconsistent duplicate-subject labels")
        rows.append({"sample_id": subject, "group": source_name[0], "label": int(source_name[0] != "SIRS Day 0"), "n_arrays": len(group)})
    subjects = pd.DataFrame(rows)
    if (len(primary), len(subjects), int(subjects.label.sum()), int((subjects.n_arrays == 2).sum())) != (69, 68, 48, 1):
        raise ValueError("GSE32707 Day 0 accounting changed")
    panel = read_table(RESULTS / "high_confidence_genes/high_confidence_44_genes.tsv")
    symbols = set(panel.gene_symbol) | set(SEPTICYTE_COEFFICIENTS)
    return ExternalData("GSE32707", subjects.sample_id.to_numpy(str), subjects.group.to_numpy(str), subjects.label.to_numpy(int),
                        genes.index.astype(str).to_numpy(), np.column_stack(matrices), _stable_symbol_map(symbols, "entrez_id"), "44/44")


def load_gse236713() -> ExternalData:
    source = validation_dir("GSE236713")
    probes, samples, expression = read_geo_matrix(source / "expression_matrix.txt.gz")
    metadata = read_table(source / "sample_metadata.tsv", dtype=str)
    if metadata.gsm.duplicated().any(): raise ValueError("GSE236713 metadata contains duplicated GSM identifiers")
    metadata = metadata.set_index("gsm").loc[samples].reset_index()
    keep = metadata.timepoint.eq("day1") & metadata.primary_label.isin(["0", "1"])
    metadata = metadata.loc[keep].reset_index(drop=True); expression = expression[:, keep]
    if metadata.subject_id_candidate.duplicated().any() or (len(metadata), int((metadata.primary_label == "1").sum())) != (164, 125):
        raise ValueError("GSE236713 Day 1 accounting changed")
    mapping = read_table(RAW / "supporting_data/platform_annotations/GSE236713_probe_to_gene_accession_validated.tsv", dtype=str)
    if mapping.probe_id.isin(set(probes)).mean() < .99:
        raise ValueError("GSE236713 validated mapping overlap fell below 99%")
    genes, gene_expression = aggregate_features(probes, expression, mapping)
    return ExternalData("GSE236713", metadata.gsm.to_numpy(str), metadata.group_harmonised.to_numpy(str),
                        metadata.primary_label.to_numpy(int), genes, gene_expression,
                        {gene: gene for gene in genes}, "44/44")


def _series_metadata(path, cohort):
    fields = defaultdict(list)
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.rstrip() == "!series_matrix_table_begin": break
            if line.startswith("!Sample_"):
                row = next(csv.reader([line.rstrip()], delimiter="\t", quotechar='"')); fields[row[0]].append(row[1:])
    gsm, title = fields["!Sample_geo_accession"][0], fields["!Sample_title"][0]
    characteristics = fields["!Sample_characteristics_ch1"]
    if cohort == "GSE9960": status = characteristics[0]
    else: status = [value.split(":", 1)[1].strip() for value in characteristics[1]]
    return pd.DataFrame({"gsm": gsm, "sample_id": title, "status": status})


def _gpl570_annotation(path):
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        skip = next(i + 1 for i, line in enumerate(handle) if line.rstrip() == "!platform_table_begin")
    table = pd.read_csv(path, sep="\t", skiprows=skip, dtype=str, keep_default_na=False, compression="gzip", low_memory=False)
    table = table.loc[table.ID.ne("!platform_table_end")]
    if table.ID.duplicated().any(): raise ValueError("GPL570 annotation contains duplicated probe identifiers")
    rows = []
    for probe, ids in table[["ID", "Gene ID"]].itertuples(index=False):
        unique = list(dict.fromkeys(token.strip() for token in ids.split("///") if token.strip().isdigit()))
        if len(unique) == 1: rows.append((probe, unique[0]))
    valid = pd.DataFrame(rows, columns=["probe_id", "entrez_id"])
    if (len(table), len(valid), valid.entrez_id.nunique()) != (54675, 42904, 20848): raise ValueError("GPL570 annotation audit changed")
    return valid


def load_gpl570(cohort) -> ExternalData:
    source = validation_dir(cohort); matrix_path = source / "expression_matrix.txt"
    metadata = _series_metadata(matrix_path, cohort)
    probes, samples, expression = read_geo_matrix(matrix_path)
    if len(np.unique(probes)) != len(probes): raise ValueError(f"{cohort}: duplicated expression probes")
    if not np.array_equal(samples, metadata.gsm): raise ValueError(f"{cohort}: metadata order mismatch")
    valid = _gpl570_annotation(source / "platform_annotation.gz"); position = {probe: i for i, probe in enumerate(probes)}
    valid = valid.loc[valid.probe_id.isin(position)].copy(); valid["row"] = valid.probe_id.map(position)
    if len(valid) != 42_904: raise ValueError(f"{cohort}: incomplete GPL570 probe coverage")
    genes = pd.DataFrame(expression[valid.row], index=valid.entrez_id).groupby(level=0, sort=True).mean()
    if cohort == "GSE9960": keep = metadata.status.isin(["Sepsis", "Control"]); label = metadata.status.eq("Sepsis")
    else: keep = metadata.status.isin(["SEPSIS", "POST_SURGICAL"]); label = metadata.status.eq("SEPSIS")
    metadata = metadata.loc[keep].reset_index(drop=True); gene_expression = genes.to_numpy(float)[:, keep]
    expected = (54, 16) if cohort == "GSE9960" else (10, 11)
    if (int(label[keep].sum()), int((~label[keep]).sum())) != expected: raise ValueError(f"{cohort}: primary counts changed")
    panel = read_table(RESULTS / "high_confidence_genes/high_confidence_44_genes.tsv")
    symbols = set(panel.gene_symbol) | set(SEPTICYTE_COEFFICIENTS)
    symbol_map = _stable_symbol_map(symbols, "entrez_id")
    if [gene for gene in panel.gene_symbol if symbol_map[gene] not in genes.index] != ["ANKRD34B"]:
        raise ValueError(f"{cohort}: unexpected 44-gene coverage")
    return ExternalData(cohort, metadata.gsm.to_numpy(str), metadata.status.to_numpy(str), label[keep].to_numpy(int),
                        genes.index.astype(str).to_numpy(), gene_expression, symbol_map, "43/44")


def _score(data: ExternalData, panel: pd.DataFrame, pairs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    position = {gene: i for i, gene in enumerate(data.gene_id.astype(str))}
    ranks = percentile_ranks(data.expression)
    if len(pairs) != 2 or len(set(pairs.up_gene) | set(pairs.down_gene)) != 4:
        raise ValueError("Development output is not a two-pair four-gene formula")
    required4 = {**{gene: 1 for gene in pairs.up_gene}, **{gene: -1 for gene in pairs.down_gene}}
    if any(data.symbol_to_id[gene] not in position for gene in set(required4) | set(SEPTICYTE_COEFFICIENTS)):
        raise ValueError(f"{data.cohort}: incomplete four-gene or SeptiCyte mapping")
    rank_by_symbol = {gene: ranks[position[data.symbol_to_id[gene]]] for gene in required4}
    # Preserve the two-pair arithmetic in the stated formula.  Algebraically
    # equivalent summation orders can differ at machine precision and split
    # theoretical score ties, changing a small-cohort AUROC.
    four = sum(rank_by_symbol[row.up_gene] - rank_by_symbol[row.down_gene] for row in pairs.itertuples())
    measured = panel.loc[panel.gene_symbol.map(data.symbol_to_id).isin(position)].copy()
    if len(measured) != int(data.panel_coverage.split("/")[0]): raise ValueError(f"{data.cohort}: panel coverage mismatch")
    panel_score = np.mean([row.expected_sign * ranks[position[data.symbol_to_id[row.gene_symbol]]] for row in measured.itertuples()], axis=0)
    expression_by_symbol = {gene: data.expression[position[data.symbol_to_id[gene]]] for gene in SEPTICYTE_COEFFICIENTS}
    septicyte = (expression_by_symbol["PLAC8"] - expression_by_symbol["PLA2G7"]) + (expression_by_symbol["LAMP1"] - expression_by_symbol["CEACAM4"])
    scores = pd.DataFrame({"cohort": data.cohort, "sample_id": data.sample_id, "group": data.group, "label": data.label,
                           "four_gene_score": four, "high_confidence_gene_score": panel_score,
                           "high_confidence_gene_coverage": data.panel_coverage, "septicyte_reconstructed_score": septicyte,
                           **{f"rank_{gene}": values for gene, values in rank_by_symbol.items()}})
    directions = []
    for gene, sign in required4.items():
        delta = float(rank_by_symbol[gene][data.label == 1].mean() - rank_by_symbol[gene][data.label == 0].mean())
        directions.append({"cohort": data.cohort, "gene_symbol": gene, "expected_sign": sign,
                           "case_minus_control_mean_rank": delta, "direction_concordant": delta * sign > 0})
    return scores, pd.DataFrame(directions)


def validate_external(n_boot: int = EXTERNAL_BOOTSTRAP) -> None:
    output = ensure_dir(RESULTS / "external_validation")
    panel = read_table(RESULTS / "high_confidence_genes/high_confidence_44_genes.tsv")
    pairs = read_table(RESULTS / "four_gene_model/four_gene_pairs.csv")
    loaders = {"GSE236713": load_gse236713, "GSE189400": load_gse189400, "GSE32707": load_gse32707,
               "GSE9960": lambda: load_gpl570("GSE9960"), "GSE28750": lambda: load_gpl570("GSE28750")}
    score_frames, direction_frames = zip(*[_score(loaders[cohort](), panel, pairs) for cohort in EXTERNAL_COHORTS])
    scores, directions = pd.concat(score_frames, ignore_index=True), pd.concat(direction_frames, ignore_index=True)
    performance, differences, correlations = [], [], []
    models = {"four_gene": "four_gene_score", "high_confidence_genes": "high_confidence_gene_score",
              "SeptiCyte_reconstructed": "septicyte_reconstructed_score"}
    for cohort_index, cohort in enumerate(EXTERNAL_COHORTS):
        frame = scores.loc[scores.cohort.eq(cohort)]; labels = frame.label.to_numpy(int)
        for model_index, (model, column) in enumerate(models.items()):
            performance.append({"cohort": cohort, "model": model, **stratified_bootstrap(
                labels, frame[column], n_boot, BASE_SEED + 1000 + 10 * cohort_index + model_index)})
        differences.append({"cohort": cohort, "comparison": "four_gene_minus_SeptiCyte", **paired_bootstrap(
            labels, frame.four_gene_score, frame.septicyte_reconstructed_score, n_boot, BASE_SEED + 2000 + cohort_index)})
        rho, p = stats.spearmanr(frame.four_gene_score, frame.septicyte_reconstructed_score)
        correlations.append({"cohort": cohort, "n": len(frame), "spearman_rho": rho, "spearman_p": p})
    performance, differences = pd.DataFrame(performance), pd.DataFrame(differences)
    primary_performance = performance.loc[performance.cohort.isin(PRIMARY_EXTERNAL_COHORTS)]
    primary_differences = differences.loc[differences.cohort.isin(PRIMARY_EXTERNAL_COHORTS)]
    pooled = []
    for model, frame in primary_performance.groupby("model", sort=False):
        result = pool_auc(frame.auroc, frame.logit_auroc_bootstrap_variance)
        pooled.append({"model": model, **result})
    pooled_difference = {"comparison": "four_gene_minus_SeptiCyte", **dl_random_effects(
        primary_differences.auroc_difference, primary_differences.auroc_bootstrap_variance)}
    pooled_all = []
    for model, frame in performance.groupby("model", sort=False):
        pooled_all.append({"model": model, **pool_auc(frame.auroc, frame.logit_auroc_bootstrap_variance)})
    pooled_difference_all = {"comparison": "four_gene_minus_SeptiCyte", **dl_random_effects(
        differences.auroc_difference, differences.auroc_bootstrap_variance)}
    write_table(scores, output / "subject_scores.csv")
    write_table(performance, output / "cohort_performance.csv")
    write_table(differences, output / "paired_differences.csv")
    write_table(pd.DataFrame(correlations), output / "score_correlations.csv")
    write_table(directions, output / "four_gene_directions.csv")
    write_table(pd.DataFrame(pooled), output / "random_effects_auroc.csv")
    write_table(pd.DataFrame([pooled_difference]), output / "random_effects_paired_difference.csv")
    write_table(pd.DataFrame(pooled_all), output / "random_effects_auroc_including_related_cohort_cross_platform_sensitivity.csv")
    write_table(pd.DataFrame([pooled_difference_all]), output / "random_effects_paired_difference_including_related_cohort_cross_platform_sensitivity.csv")
