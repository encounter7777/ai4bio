# Option 1 部署交付

已提供 Struct2SL 数据审计和准备、完整模型与结构消融训练、配对评价和绘图代码，以及 Singularity 环境脚本和 V100 PBS 脚本。HPC 提交命令与回传清单见 [code/README.md](code/README.md)。

部署目录采用同级的 `code/` 和 `data/`，从服务器的 `ai4bio/code/` 执行环境搭建、数据准备和 PBS 提交命令。

本地核对了作者入口、数据格式、实际特征维度和冲突计数。HPC 冒烟测试和正式训练均已完成，正式训练结果已回传。

镜像构建临时目录和 OCI 缓存已移到项目盘，支持通过环境变量切换到 scratch。


## 中文报告

- [报告 PDF](report/cn/main.pdf) 和 [LaTeX 入口](report/cn/main.tex) 已交付。正文分为引言、相关工作、方法、实验和结论。扩充版为 10 页，包含 5 幅图和 16 条参考文献，引用由 `report/cn/references.bib` 管理。
- 报告采用正式作业 `11589396.node1` 的结果。已根据十份逐样本预测独立复算 AUROC、AP 和 F1，并核对均值、标准差和逐折配对差值。
- 新增按负例来源比较误报率的分析。可用 `python report/cn/make_figures.py` 重新生成图表并打印负例来源统计（需要 NumPy、Matplotlib 和 scikit-learn）。
- 在 `report/cn/` 中依次运行 `xelatex main.tex`、`bibtex main`、`xelatex main.tex`、`xelatex main.tex` 可重新编译。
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

将 `code/outputs/sequence_pca/train/<JOBID>/` 回传到本地对应路径。正式目录包含运行清单、逐折 PCA 参数、训练日志、检查点、逐样本预测及配对比较。分析时将按折比较 128 维和原 1,024 维设置下的「完整模型减无结构模型」指标差值。
