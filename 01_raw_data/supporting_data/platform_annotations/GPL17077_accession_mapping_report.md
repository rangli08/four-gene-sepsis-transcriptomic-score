# GPL17077 accession-first 探针映射验证（自动生成）

映射来源为 GSE236713 的一个官方 Agilent Feature Extraction 原始文件。使用设计内 `ProbeName → SystematicName`，再由 `org.Hs.eg.db` 将 RefSeq、Ensembl transcript 或 GenBank accession 映射到基因；多符号探针不纳入。该原始文件只提供平台设计映射，不参与外部结局分析。

判定：通过，可在 series matrix 完整性核验后继续。

预设技术条件：非对照探针唯一映射率≥60%，SeptiCyte 4/4、已发表术后集合至少5/6、锁定元分析集合至少40/44可映射。

| 指标 | 数值 |
|---|---:|
| raw_total_features | 62976 |
| raw_noncontrol_unique_probes | 50599 |
| unique_accession_mapped_probes | 30768 |
| unique_accession_mapping_fraction | 0.608075 |
| septicyte_genes_present_of_4 | 4 |
| postsurgical_genes_present_of_6 | 6 |
| locked_meta_genes_present_of_44 | 44 |

series matrix 下载完成后仍需逐项核对矩阵探针 ID 与本映射表；本报告不能替代表达文件完整性检查。

