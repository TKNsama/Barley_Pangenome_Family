# Pan-Barley Gene Family Evolutionary Analysis Workflow

本仓库包含了一套完整的生物信息学流水线，用于在大麦（Pan-Barley）基因组数据集中鉴定特定基因家族（如 WRKY），并进行直系同源群（Orthogroups）鉴定、序列清洗、密码子比对以及分子进化压力分析（$Ka/Ks$, $Pi$, $Tajima's D$, $Fst$）。

## 📁 流程概览

该流程分为四个主要阶段：

### 阶段 I：候选基因鉴定与提取
1.  **HMM Search (`1.hmmer.bash`)**: 使用 HMMER 在全基因组蛋白数据库中搜索特定结构域（如 PF03106）。
2.  **Sequence Extraction (`2.hmmer2seq.bash`)**: 提取命中的蛋白质序列（PEP）及其对应的核苷酸序列（CDS）。

### 阶段 II：直系同源分析与分类
3.  **OrthoFinder (`3.orthofinder.sbatch`)**: 鉴定不同品种间的直系同源群（Orthogroups）。
4.  **Genotype Classification (`4.classify_panbarley.py`)**: 根据样本信息（Region/Type）对 OG 序列进行分类重组。
5.  **CDS Retrieval (`5.OGaa_to_OGcds.bash`)**: 根据蛋白质 Orthogroups 提取对应的 CDS 序列。

### 阶段 III：数据清洗与多序列比对
6.  **Sequence Cleaning (`6.cds2pep_clean_v2.bash`)**: 翻译检查、去重并剔除无法正常翻译的序列。
7.  **Codon Alignment (`7.run_alignment.bash`)**: 使用 MAFFT 进行蛋白比对，并通过 `pal2nal` 反向翻译回密码子比对格式。

### 阶段 IV：群体遗传与进化计算
8.  **Selection Pressure (`8.kaks.py`)**: 计算成对序列的 $Ka$、$Ks$ 及 $Ka/Ks$ 比值。
9.  **Nucleotide Diversity (`9.Pi_TajimasD.py`)**: 计算 $Pi$、$\theta_w$ 和 $Tajima's D$ 指标。
10. **Population Differentiation (`10.Fst.py`)**: 基于地域或驯化类型计算群体间的 $Fst$ 分化指数。

---

## 🚀 快速开始

### 数据库需求
需要poaceae_database_ensembl数据库，已由 Kenan Tan 整理

### 依赖环境
- **Software**: HMMER, SeqKit, OrthoFinder, MAFFT, PAL2NAL, KaKs_Calculator.
- **Python Libraries**: `biopython`, `numpy`, `pandas`.

### 运行建议
建议按编号顺序执行脚本。对于大规模计算任务（如 HMMER 和 OrthoFinder），脚本已配置好 SLURM 调度参数：
```bash
sbatch 3.orthofinder.sbatch
# 交互式 Python 脚本运行
python 4.classify_panbarley.py
```

### 作者信息

**Kenan Tan** IPK Gatersleben,PBP


