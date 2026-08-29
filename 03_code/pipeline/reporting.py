from __future__ import annotations

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .config import (
    DEVELOPMENT_COHORTS,
    EXTERNAL_COHORTS,
    FIGURES,
    INPUT_ROOT,
    PRIMARY_EXTERNAL_COHORTS,
    RESULTS,
    TABLES,
)
from .io import ensure_dir, read_table, write_table

COLORS = {"four": "#C44E52", "panel": "#4C78A8", "septi": "#59A14F", "loco": "#2A9D8F", "neutral": "#777777"}
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 8, "legend.fontsize": 6.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7,
    "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "rang-lab-four-gene", "savefig.dpi": 600,
})


def _save(figure, name):
    output = ensure_dir(FIGURES / "main_figures")
    figure.savefig(output / f"{name}.pdf", bbox_inches="tight",
                   metadata={"Creator": "rang_lab reproducible workflow", "CreationDate": None, "ModDate": None})
    figure.savefig(output / f"{name}.svg", bbox_inches="tight",
                   metadata={"Creator": "rang_lab reproducible workflow", "Date": None})
    figure.savefig(output / f"{name}.png", bbox_inches="tight", dpi=600,
                   metadata={"Software": "rang_lab reproducible workflow"})
    figure.savefig(output / f"{name}.tiff", bbox_inches="tight", dpi=600,
                   pil_kwargs={"compression": "tiff_lzw"})
    plt.close(figure)


def _panel(axis, label):
    axis.text(-.12, 1.05, label, transform=axis.transAxes, fontsize=8, fontweight="bold", va="top")


def figure1():
    fig, ax = plt.subplots(figsize=(7.2, 3.2)); ax.axis("off")
    boxes = [
        (.02, .55, .19, .30, "Development\n3 cohorts\nn = 434"),
        (.28, .55, .19, .30, "Cohort-wise limma\nRandom-effects\nmeta-analysis\n13,213 common genes"),
        (.54, .55, .19, .30, "397 strict candidates\n44 high-confidence genes\n38 higher / 6 lower"),
        (.80, .55, .18, .30, "228 compatible pairs\n2 non-overlapping pairs\nfixed four-gene score"),
        (.28, .08, .19, .25, "Algorithm check\nleave one cohort out"),
        (.54, .08, .19, .25, "External evaluation\n4 non-overlapping cohorts\nn = 523"),
        (.80, .08, .18, .25, "Paired comparison\n44-gene score\nSeptiCyte reconstruction"),
    ]
    for x, y, width, height, text in boxes:
        ax.add_patch(plt.Rectangle((x, y), width, height, facecolor="#F3F5F7", edgecolor="#4C566A", linewidth=.8))
        ax.text(x + width / 2, y + height / 2, text, ha="center", va="center", linespacing=1.3, fontsize=6)
    arrows = [((.21, .70), (.28, .70)), ((.47, .70), (.54, .70)), ((.73, .70), (.80, .70)),
              ((.895, .55), (.635, .33)), ((.73, .205), (.80, .205)), ((.375, .55), (.375, .33))]
    for start, end in arrows: ax.annotate("", end, start, arrowprops={"arrowstyle": "->", "color": "#4C566A", "lw": 1})
    _save(fig, "Figure1_study_design")


def figure2():
    meta = read_table(RESULTS / "meta_analysis/complete_case_random_effects.tsv")
    panel = read_table(RESULTS / "high_confidence_genes/high_confidence_44_genes.tsv").sort_values("effect_random")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 5.5), gridspec_kw={"width_ratios": [1.05, 1.65]})
    counts = np.asarray([13_213, int(((meta.fdr_random < .05) & meta.direction_concordant).sum()), 397, 368, 44])
    labels = ["Common genes", "FDR < 0.05 + direction", "Strict candidates", "Stratum-concordant", "High confidence"]
    if counts.min() <= 0: raise ValueError("Log-scale gene counts must be positive")
    y = np.arange(len(counts))[::-1]
    axes[0].scatter(counts, y, color=COLORS["panel"], s=28, zorder=2)
    axes[0].set_xscale("log"); axes[0].set_xlim(30, 30_000); axes[0].set_ylim(-.6, 4.6)
    axes[0].tick_params(axis="x", labelsize=8)
    axes[0].set_yticks(y, labels); axes[0].set_xlabel("Number of genes (log scale)")
    for ypos, value in zip(y, counts):
        axes[0].annotate(f"{value:,}", (value, ypos), xytext=(6, 0), textcoords="offset points", va="center", fontsize=6.5)
    matrix = panel[[f"{cohort}_effect" for cohort in DEVELOPMENT_COHORTS]].to_numpy(float)
    bound = np.quantile(np.abs(matrix), .98)
    image = axes[1].imshow(matrix, aspect="auto", cmap="RdBu_r", vmin=-bound, vmax=bound)
    axes[1].set_xticks(range(3), DEVELOPMENT_COHORTS, rotation=25, ha="right", rotation_mode="anchor")
    axes[1].set_yticks(range(len(panel)), panel.gene_symbol, fontsize=5.5)
    axes[1].set_title("Standardized effects of the 44 genes")
    fig.colorbar(image, ax=axes[1], fraction=.045, label="Adjusted standardized effect")
    _panel(axes[0], "a"); _panel(axes[1], "b"); fig.subplots_adjust(wspace=.45)
    _save(fig, "Figure2_reproducible_gene_selection")


def figure3():
    table = read_table(RESULTS / "pathway_enrichment/go_bp_overrepresentation.tsv")
    table = table.loc[(table.direction == "up_in_sepsis") & (table.fdr < .05)].head(12).iloc[::-1]
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    if table.empty or table.fdr.le(0).any(): raise ValueError("Significant GO terms must have positive adjusted P values")
    size = 20 + 80 * table.overlap_size / table.overlap_size.max()
    neglog10_fdr = -np.log10(np.maximum(table.fdr, np.finfo(float).tiny))
    points = ax.scatter(neglog10_fdr, range(len(table)), s=size, c=table.overlap_size, cmap="Blues", edgecolor="#3C5488", lw=.4)
    ax.set_yticks(range(len(table)), table.term); ax.set_xlabel("−log10(BH-adjusted P)")
    fig.colorbar(points, ax=ax, label="Overlapping genes", fraction=.035)
    _save(fig, "Figure3_go_enrichment")


def figure4():
    table = read_table(RESULTS / "four_gene_model/development_performance.csv")
    fig, ax = plt.subplots(figsize=(7.2, 3.5)); x = np.arange(3); offset_size = .12
    specs = [("high_confidence_44", "apparent", "44 high-confidence genes", COLORS["panel"], -offset_size),
             ("four_gene_apparent", "apparent", "Four-gene apparent", COLORS["four"], 0),
             ("four_gene_selection_algorithm", "leave_one_cohort_out", "Selection algorithm, held-out cohort", COLORS["loco"], offset_size)]
    for model, evaluation, label, color, offset in specs:
        frame = table.loc[(table.model == model) & (table.evaluation == evaluation)].set_index("cohort").loc[list(DEVELOPMENT_COHORTS)]
        values = frame.auroc.to_numpy(); low, high = frame.auroc_ci_low.to_numpy(), frame.auroc_ci_high.to_numpy()
        ax.errorbar(x + offset, values, yerr=[values - low, high - values], fmt="o", color=color,
                    ecolor=color, capsize=2, lw=1, label=label)
    ax.axhline(.5, ls="--", color=COLORS["neutral"], lw=.7); ax.set_ylim(.5, 1.01)
    ax.set_xticks(x, DEVELOPMENT_COHORTS); ax.set_ylabel("AUROC (95% bootstrap CI)")
    ax.legend(ncol=3, loc="lower center", bbox_to_anchor=(.5, 1.01))
    _save(fig, "Figure4_development_performance")


def _forest(axis, table, model_a, model_b, labels, colors, cohorts=EXTERNAL_COHORTS):
    y = np.arange(len(cohorts), 0, -1)
    for model, label, color, offset in zip((model_a, model_b), labels, colors, (.09, -.09)):
        frame = table.loc[table.model.eq(model)].set_index("cohort").loc[list(cohorts)]
        axis.errorbar(frame.auroc, y + offset, xerr=[frame.auroc - frame.auroc_ci_low, frame.auroc_ci_high - frame.auroc],
                      fmt="o", color=color, ecolor=color, capsize=2, lw=1, label=label)
    axis.axvline(.5, ls="--", color=COLORS["neutral"], lw=.7); axis.set_xlim(.35, 1.01)
    labels_y = [f"{cohort} (n={int(table[(table.cohort == cohort) & (table.model == model_a)].n.iloc[0])})" for cohort in cohorts]
    if "GSE28750" in cohorts:
        labels_y[-1] += "\n(related-cohort cross-platform\nsensitivity analysis)"
    axis.set_yticks(y, labels_y)
    axis.set_xlabel("AUROC (95% bootstrap CI)"); axis.legend(loc="lower center", bbox_to_anchor=(.5, -.24), ncol=2)
    if "GSE28750" in cohorts: axis.axhline(1.5, color="#BBBBBB", lw=.7)


def figure5():
    table = read_table(RESULTS / "external_validation/cohort_performance.csv")
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    _forest(ax, table, "four_gene", "high_confidence_genes", ["Four-gene score", "44/43 high-confidence genes"], [COLORS["four"], COLORS["panel"]])
    fig.subplots_adjust(bottom=.24); _save(fig, "Figure5_external_validation")


def figure6():
    performance = read_table(RESULTS / "external_validation/cohort_performance.csv")
    differences = read_table(RESULTS / "external_validation/paired_differences.csv").set_index("cohort").loc[list(EXTERNAL_COHORTS)]
    pooled = read_table(RESULTS / "external_validation/random_effects_paired_difference.csv").iloc[0]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.8), gridspec_kw={"width_ratios": [1.15, 1]})
    _forest(axes[0], performance, "four_gene", "SeptiCyte_reconstructed", ["Four-gene score", "SeptiCyte reconstruction"], [COLORS["four"], COLORS["septi"]])
    y = np.arange(len(EXTERNAL_COHORTS), 0, -1)
    primary = differences.loc[list(PRIMARY_EXTERNAL_COHORTS)]
    sensitivity = differences.loc[["GSE28750"]]
    axes[1].errorbar(primary.auroc_difference, y[:len(PRIMARY_EXTERNAL_COHORTS)],
                     xerr=[primary.auroc_difference - primary.auroc_difference_ci_low,
                           primary.auroc_difference_ci_high - primary.auroc_difference],
                     fmt="o", color=COLORS["four"], ecolor=COLORS["four"], capsize=2, lw=1)
    sensitivity_effect = sensitivity.auroc_difference.to_numpy(float)
    axes[1].errorbar(sensitivity_effect, y[-1:],
                     xerr=[sensitivity_effect - sensitivity.auroc_difference_ci_low.to_numpy(float),
                           sensitivity.auroc_difference_ci_high.to_numpy(float) - sensitivity_effect],
                     fmt="o", mfc="white", color=COLORS["four"], ecolor=COLORS["four"], capsize=2, lw=1)
    axes[1].errorbar(pooled.pooled_effect, 0, xerr=[[pooled.pooled_effect - pooled.ci_low], [pooled.ci_high - pooled.pooled_effect]],
                     fmt="D", color="#222222", capsize=2)
    axes[1].axvline(0, ls="--", color=COLORS["neutral"], lw=.7); axes[1].set_xlim(-.3, .3)
    axes[1].axhline(1.5, color="#BBBBBB", lw=.7)
    axes[1].set_yticks(
        [*y, 0],
        [
            *PRIMARY_EXTERNAL_COHORTS,
            "GSE28750\n(related-cohort cross-platform\nsensitivity analysis)",
            "Random-effects summary\n(4 cohorts)",
        ],
    )
    axes[1].set_xlabel("Paired AUROC difference\n(four-gene − SeptiCyte)")
    _panel(axes[0], "a"); _panel(axes[1], "b"); fig.subplots_adjust(wspace=.58, bottom=.25)
    _save(fig, "Figure6_head_to_head")


def tables():
    main = ensure_dir(TABLES / "main_tables"); supplementary = ensure_dir(TABLES / "supplementary_tables")
    cohort_table = read_table(INPUT_ROOT / "00_config/cohorts.tsv")
    cohort_table["n_total"] = cohort_table.case_n + cohort_table.control_n
    write_table(cohort_table, main / "Table1_cohorts.csv")
    pairs = read_table(RESULTS / "four_gene_model/four_gene_pairs.csv")
    loco = read_table(RESULTS / "four_gene_model/leave_one_cohort_out_pairs.csv")
    performance = read_table(RESULTS / "four_gene_model/development_performance.csv")
    rows = []
    for row in pairs.itertuples(): rows.append({"analysis": "Final formula", "cohort_or_pair": f"{row.up_gene} − {row.down_gene}",
                                                **{cohort: getattr(row, f"{cohort}_auroc") for cohort in DEVELOPMENT_COHORTS},
                                                "held_out_auroc": ""})
    for cohort in DEVELOPMENT_COHORTS:
        selected = loco.loc[loco.held_out_cohort.eq(cohort)]
        auc_value = performance.loc[(performance.cohort == cohort) & (performance.evaluation == "leave_one_cohort_out"), "auroc"].iloc[0]
        rows.append({"analysis": "Leave-one-cohort-out selection algorithm", "cohort_or_pair": cohort,
                     "selected_pairs": "; ".join(f"{row.up_gene} − {row.down_gene}" for row in selected.itertuples()),
                     "held_out_auroc": auc_value})
    write_table(pd.DataFrame(rows), main / "Table2_four_gene_development.csv")
    external = read_table(RESULTS / "external_validation/cohort_performance.csv")
    write_table(external.loc[external.model.isin(["four_gene", "high_confidence_genes"])], main / "Table3_external_performance.csv")
    difference = read_table(RESULTS / "external_validation/paired_differences.csv")
    correlations = read_table(RESULTS / "external_validation/score_correlations.csv")
    comparison = external.loc[external.model.isin(["four_gene", "SeptiCyte_reconstructed"]), ["cohort", "model", "auroc"]].pivot(index="cohort", columns="model", values="auroc").reset_index()
    comparison = comparison.merge(difference, on="cohort").merge(correlations, on="cohort")
    comparison = comparison.set_index("cohort").loc[list(EXTERNAL_COHORTS)].reset_index()
    write_table(comparison, main / "Table4_four_gene_vs_SeptiCyte.csv")
    write_table(read_table(RESULTS / "four_gene_model/all_direction_compatible_pairs.csv"), supplementary / "all_228_gene_pairs.csv")
    write_table(read_table(RESULTS / "high_confidence_genes/high_confidence_44_genes.tsv"), supplementary / "high_confidence_44_genes.csv")
    write_table(read_table(RESULTS / "external_validation/four_gene_directions.csv"), supplementary / "four_gene_direction_transport.csv")
    write_table(external[["cohort", "model", "n", "n_case", "n_control", "ap", "ap_ci_low", "ap_ci_high"]],
                supplementary / "Supplementary_Table_S4_external_AP.csv")


def build_all():
    tables(); figure1(); figure2(); figure3(); figure4(); figure5(); figure6()
