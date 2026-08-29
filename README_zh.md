# 脓毒症四基因转录组评分复现项目

本目录从3个开发队列中获得44个高置信度基因，按完全确定的规则选择两个互不重叠的方向性基因对，并在4个无受试者重叠的外部队列中评价四基因样本内秩评分。GSE28750与开发队列GSE74224存在受试者重叠，因此另行作为相关队列跨平台敏感性分析：

`rank(PRR11) - rank(GARRE1) + rank(FIG4) - rank(PLA2G7)`

主要外部队列固定按 GSE236713、GSE189400、GSE32707、GSE9960 排列；GSE28750作为单独标识的敏感性分析置于其后。

## 一键复现

先安装 `00_config/environment/requirements-python.txt` 中的Python包，并将所需R包安装到流程使用的本地R库：

```bash
python -m pip install -r 00_config/environment/requirements-python.txt
mkdir -p 00_config/environment/r_library
R_LIBS_USER="$PWD/00_config/environment/r_library" R -e 'install.packages(c("data.table", "BiocManager"), lib=Sys.getenv("R_LIBS_USER")); BiocManager::install(c("limma", "GO.db", "org.Hs.eg.db"), lib=Sys.getenv("R_LIBS_USER"), ask=FALSE, update=FALSE)'
```

随后在当前目录执行：

```bash
python 03_code/run_pipeline.py \
  --input-root . \
  --output-root reproduction_run \
  --development-bootstrap 2000 \
  --external-bootstrap 5000
```

使用新的 `reproduction_run` 输出目录可以避免覆盖已发布结果。
预期关键结果为：13,213个三平台共有基因、397个严格候选基因、44个高置信度基因（38个病例升高、6个病例降低），以及 PRR11-GARRE1 和 FIG4-PLA2G7 两个最终配对。

## 大型公开输入数据

GSE134347和GSE236713的表达矩阵不存储在Git仓库中。完整流程启动时会从NCBI GEO下载这两个文件，并使用锁定的SHA-256校验和验证。首次运行需要网络连接；后续运行会复用本地已验证的文件。本仓库不需要Git LFS。

MIT License仅适用于本仓库的分析代码；公开数据集仍遵循其来源数据库及原始研究的使用条款。

## 统计解释

随机效应汇总用于描述性分析。当汇总配对差异接近0，且候选评分在各队列中未显示一致性劣势时，在所分析的数据集中，将其解释为与参照评分表现相当。
