# GPL13497 备用探针映射验证（自动生成）

验证对象：Bioconductor `hgug4112a.db` 的 Agilent ProbeName 映射；交叉依据：GSE131761 官方单样本 Feature Extraction 文件中的 `ProbeName ↔ SystematicName`。

判定：未通过，禁止用于基因级分析。

预设通过条件：唯一基因映射覆盖率≥70%，可核验原始 accession 精确一致率≥80%，10个关键/已发表基因中至少8个可映射。

| 指标 | 数值 |
|---|---:|
| expression_feature_count | 34127 |
| raw_noncontrol_unique_probe_count | 34127 |
| expression_ids_present_in_package_keys | 18561 |
| unique_one_symbol_mapped_expression_features | 16983 |
| unique_symbol_mapping_fraction | 0.497641 |
| raw_accession_probes_tested | 30240 |
| raw_accession_exact_match_count | 16424 |
| raw_accession_exact_match_fraction | 0.543122 |
| critical_genes_present | 9 |
| critical_genes_expected | 10 |

动态 GEO 平台表下载不稳定，未将其不完整文件用于任何映射；后续如取得完整 GPL13497 表，应再做二次一致性校验。

