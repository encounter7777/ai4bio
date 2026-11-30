# Option 1 部署交付

已提供 Struct2SL 数据审计和准备、完整模型与结构消融训练、配对评价和绘图代码，以及 Singularity 环境脚本和 V100 PBS 脚本。HPC 提交命令与回传清单见 [code/README.md](code/README.md)。

部署目录采用同级的 `code/` 和 `data/`，从服务器的 `ai4bio/code/` 执行环境搭建、数据准备和 PBS 提交命令。

本地核对了作者入口、数据格式、实际特征维度和冲突计数。HPC 冒烟测试和正式训练均已完成，正式训练结果已回传。

镜像构建临时目录和 OCI 缓存已移到项目盘，支持通过环境变量切换到 scratch。


## 中文报告

- [报告 PDF](report/cn/main.pdf) 和 [LaTeX 入口](report/cn/main.tex) 已交付。正文分为引言、相关工作、方法、实验和结论。修订版为 11 页，包含 6 幅图和 16 条参考文献，引用由 `report/cn/references.bib` 管理。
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

作业完成后回传 `code/outputs/imbalance_pca/<JOBID>/`。HPC 需保有上述两次作业的结果目录和原数据快照。
