# Option 1 部署交付

已提供 Struct2SL 数据审计和准备、完整模型与结构消融训练、配对评价和绘图代码，以及 Singularity 环境脚本和 V100 PBS 脚本。HPC 提交命令与回传清单见 [code/README.md](code/README.md)。

部署目录采用同级的 `code/` 和 `data/`，从服务器的 `ai4bio/code/` 执行环境搭建、数据准备和 PBS 提交命令。

本地核对了作者入口、数据格式、实际特征维度和冲突计数。HPC 冒烟测试和正式训练均已完成，正式训练结果已回传。

镜像构建临时目录和 OCI 缓存已移到项目盘，支持通过环境变量切换到 scratch。


## 中文报告

- [报告 PDF](report/cn/main.pdf) 和 [LaTeX 入口](report/cn/main.tex) 已更新。中文版详稿为 15 页，包含 8 幅图和 16 条参考文献，并纳入 1:10 不平衡测试实验。引用由 `report/cn/references.bib` 管理。
- 报告采用正式作业 `11589396.node1` 的结果。已根据十份逐样本预测独立复算 AUROC、AP 和 F1，并核对均值、标准差和逐折配对差值。
- 新增按负例来源比较误报率的分析。可用 `python report/cn/make_figures.py` 重新生成图表并打印负例来源统计（需要 NumPy、Matplotlib 和 scikit-learn）。
- 在 `report/cn/` 中运行 `latexmk main.tex`，由项目配置选用 XeLaTeX 并自动运行 BibTeX。手动编译时，依次运行 `xelatex main.tex`、`bibtex main`、`xelatex main.tex`、`xelatex main.tex`。
- HPC 上的数据快照和环境校验文件仍待回传，清单见 [code/README.md](code/README.md)。

## 补充实验：128 维序列 PCA 的结构消融

在原正式作业 `11589396.node1` 的相同样本、折分配和外层测试集上，比较 128 维序列 PCA 下的完整模型和无结构模型。作者公开材料中未找到 Table 4 使用的 128 维向量或降维实现，因此本实验采用自定义 PCA。每折用训练基因对中出现的去重基因拟合一次 PCA，两组共用同一变换和训练设置。

将 `code/project_ai4bio.pbs` 和 `code/src/sequence_pca.py` 上传到 HPC 的原有项目位置。从 `ai4bio/code/` 提交，复用上次的 Singularity 镜像和数据快照。

```bash
qsub -l walltime=00:30:00 -v STUDY=sequence_pca,STAGE=smoke project_ai4bio.pbs
```

确认 `outputs/sequence_pca/smoke/<JOBID>/results/comparison/summary.csv` 生成后，再提交正式作业。

```bash
qsub -l walltime=06:00:00 -v STUDY=sequence_pca,STAGE=train project_ai4bio.pbs
```

补充作业 `11591203.node1` 已完成并回传。已复算两次正式作业的 20 份逐样本预测，核对了相同的外层测试集，并把 128 维与原 1,024 维的配对结果及对照图写入中文版报告。

## Bonus：1:10 不平衡测试集

保留原正式作业 `11589396.node1` 的外层测试集（4,736 个正例、4,732 个负例），补抽 42,628 个假定负例，得到 4,736 个正例和 47,360 个负例。候选池由具备结构、序列及 PPI 特征的基因构成，排除自配对、原始 SL 和 non-SL 表中的基因对及原快照全部基因对。使用种子 2026，对规范化的无序基因对均匀无放回采样。基因可以在训练和测试中重复出现。通路、复合物、同源性等信息不参与赋标签。

复用原 1,024 维设置下的十个模型检查点、标准化参数和原测试集预测，只对新增基因对做推理。以共同的 1:10 测试集计算 AUROC、AP、F1@0.5 和逐折配对差值。

上传 `code/project_ai4bio.pbs` 和 `code/src/bonus_imbalance.py` 到原项目位置。从 HPC 上的 `ai4bio/code/` 运行：

```bash
qsub -l walltime=00:30:00 -v STUDY=imbalance project_ai4bio.pbs
```

作业读取 HPC 上的原数据快照、标签表和 `outputs/train/11589396.node1/results/`。完成后回传 `code/outputs/imbalance/<JOBID>/`。结果目录含 `test_pairs.csv`、`test_genes.csv`、运行清单、各折预测及 `comparison/` 指标和图。

### 128 维 PCA 对照

在同一项 Bonus 中补齐 128 维下的配对结果。脚本复用 `11591203.node1` 的折内 PCA、标准化参数和十个检查点，并逐行比对已归档的 `11594544.node1` 测试集。样本或标签有差异时停止运行，便于直接比较两种序列表示在 1:10 条件下的结构增量。

上传更新后的 `code/project_ai4bio.pbs` 和 `code/src/bonus_imbalance.py`，在 HPC 的 `ai4bio/code/` 运行：

```bash
qsub -l walltime=00:30:00 -v STUDY=imbalance_pca project_ai4bio.pbs
```

两种序列设置的结果均已回传，分别位于 `code/outputs/imbalance/11594544.node1/` 和 `code/outputs/imbalance_pca/11594577.node1/`。已核对两者使用相同的 52,096 个测试基因对及标签，并从 20 份逐样本预测复算指标。完整版结果写入中文版报告。

## 提交版与普通 Linux 复现

- [英文提交报告](report/en/main.pdf) 按评分表压缩到 7 页，包含房仕章的个人反思、代码来源和 AI 工具使用说明。[中文版详稿](report/cn/main.pdf) 也加入了反思和说明。
- [英文 README](README.md)、[中文 README](README-cn.md) 和 [复现指南](code/README.md) 记录数据构建、实验顺序、输出目录和普通 Linux 命令。PCA 入口可指定与基线共用的新快照，并支持 CPU；既有 PBS 默认调用仍可使用。

## 第 4 步　不同融合方式下的结构消融

实验复用正式作业 `11589396.node1` 的 1,024 维序列向量、数据快照、五折划分和 9,468 个外层测试基因对。每种融合方式各训练五折有结构模型和五折无结构模型，使用与原实验相同的折内标准化、优化和验证集选模流程。

| 融合方式 | 模型如何组合模态 |
| --- | --- |
| 门控融合 `gated` | 各模态独立编码。模型针对每个基因对计算模态权重，对 64 维表示加权求和，再预测单个 logit。 |
| 后期融合 `late_mean` | 各模态独立编码并输出 logit。模型等权平均这些 logit，再经 sigmoid 得到概率。 |
| 拼接基线 `concat` | 读取原作业的逐样本预测，在同一测试集上重算指标。 |

`full_minus_no_structure` 衡量同一融合方式加入结构后的分数变化。`delta_vs_concat` 从该差值中减去同折拼接基线的结构差值。运行清单记录新模型的参数量，便于结合模型容量解读结果。

上传 `code/project_ai4bio.pbs`、`code/src/experiment.py` 和 `code/src/modality_fusion.py` 到 HPC 原项目位置。复用已有的 Singularity 镜像和数据快照。从 `ai4bio/code/` 先提交一轮冒烟作业。

```bash
qsub -l walltime=00:30:00 -v STUDY=fusion,STAGE=smoke project_ai4bio.pbs
```

确认 `outputs/fusion/smoke/<JOBID>/results/comparison/summary.csv` 已生成后，提交正式作业。正式作业默认读取服务器上的 `outputs/train/11589396.node1/results/`，并在训练前核对快照和十份基线预测。一个作业申请一张 V100、8 核 CPU 和 64 GB 内存，时限 30 小时，顺序训练 20 个模型。

```bash
qsub -v STUDY=fusion,STAGE=train project_ai4bio.pbs
```

基线归档移到其他位置时，可在 `qsub -v` 中加入 `FUSION_REFERENCE=基线结果目录`。

完成后回传 `code/outputs/fusion/train/<JOBID>/`。`results/comparison/` 包含 AUROC、AP、F1@0.5 的逐折结果、配对差值及五折均值和标准差。各模型目录保留逐样本预测、检查点和标准化参数。结果回传后可据此补充报告。

## 基因对换序验证

换序验证比较原拼接基线 `concat`、门控融合 `gated` 和后期融合 `late_mean`。每种方法都复用有结构与无结构各五折的检查点，共 30 个模型。在同一外层测试集上，按原始 `(A, B)` 和交换后的 `(B, A)` 分别推理。交换发生在折内标准化之前，基因对 ID、标签和行顺序保持一致。评估直接送入两种顺序的特征，跳过数据准备阶段的基因名排序，以测量模型对输入顺序的敏感程度。

将更新后的 `code/project_ai4bio.pbs` 和新增的 `code/src/verify_pair_symmetry.py` 上传到 HPC 原项目位置。等正式融合实验完成后，在 `ai4bio/code/` 运行以下命令，把 `fusion_job` 换成实际的融合训练作业号。此作业只做推理，复用同一 Singularity 镜像和数据快照。

```bash
fusion_job=FUSION_TRAIN_JOB_ID
qsub -l walltime=00:30:00 \
  -v "STUDY=fusion_symmetry,FUSION_RESULTS=outputs/fusion/train/${fusion_job}/results" \
  project_ai4bio.pbs
```

脚本从融合训练清单读取拼接基线的位置，默认对应作业 `11589396.node1`。若归档已移动，在 `qsub -v` 中追加 `FUSION_REFERENCE=拼接基线结果目录`。作业会核对基线清单、共同快照和逐折测试样本。

作业完成后回传 `code/outputs/fusion_symmetry/<JOBID>/`。`results/fold_metrics.csv` 记录每折的平均与最大概率差、差值超过 `1e-6` 的比例，以及分类阈值为 0.5 时的翻转率。`results/summary.csv` 汇总每种融合方式及其消融版本，并记录原顺序预测与归档预测的最大重放差异。`results/predictions/` 保存两种顺序的逐样本概率，可用于复算和补写报告。
