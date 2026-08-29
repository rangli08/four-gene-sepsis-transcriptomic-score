# GPL13497 accession-first 探针映射验证（自动生成）

主映射使用官方样本 Feature Extraction 文件的 `ProbeName → SystematicName`，再由 `org.Hs.eg.db` 将 RefSeq/Ensembl transcript/GenBank accession 映射到基因。只有无直接 accession 映射的探针才允许使用旧版 Agilent 包补充，且不能覆盖直接映射。

判定：通过，可继续 GSE131761 基因级分析。

预设条件：直接映射≥60%，合并映射≥65%，直接映射与旧包在共同探针上的基因符号一致率≥90%，SeptiCyte 4/4 基因可映射，原研究六基因至少5/6可映射。

| 指标 | 数值 |
|---|---:|
| expression_feature_count | 34127 |
| raw_noncontrol_unique_probe_count | 34127 |
| direct_unique_accession_mapped_probes | 27010 |
| direct_mapping_fraction | 0.791455 |
| legacy_only_fallback_probes | 374 |
| combined_unique_mapped_probes | 27384 |
| combined_mapping_fraction | 0.802415 |
| direct_legacy_overlap_probes_tested | 16609 |
| direct_legacy_symbol_agreement_fraction | 0.994822 |
| septicyte_genes_present_of_4 | 4 |
| postsurgical_published_genes_present_of_6 | 6 |

不完整的 GEO 动态平台下载文件未参与任何映射。

