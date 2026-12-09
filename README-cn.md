# Struct2SL 复现与蛋白质结构特征消融

[English README](README.md) · [英文课程报告](report/en/main.pdf) · [中文版详稿](report/cn/main.pdf)

本项目选做 CS290Y Option 1。我们复现 Struct2SL 的多层感知机，在保留序列和蛋白质相互作用网络特征的条件下，对蛋白质结构特征做配对消融。实验比较发布的 1,024 维序列向量与折内拟合的 128 维 PCA 表示，并将同一批模型用于共享的 1:10 不平衡测试集。

在近均衡测试集上，1,024 维组加入结构后三项指标均值均降低。128 维 PCA 组的平均排序收益较小，各折方向不同。在 1:10 测试集上，PCA 组加入结构后的平均 AP 提高 0.044 个百分点，阈值为 0.5 时 F1 降低 2.166 个百分点。

| 路径 | 内容 |
| --- | --- |
| [code/](code/) | 数据准备、训练、PCA 和不平衡测试脚本，以及 PBS 和 Singularity 配置 |
| `data/Struct2SL_process_data/Struct2SL/` | 作者发布的标签表和特征向量，由项目数据包单独提供 |
| `code/outputs/` | 归档的模型、预测、运行清单和指标，由项目结果包单独提供 |
| [report/](report/) | 中英文报告、LaTeX 源文件、参考文献和图表 |

普通 Linux 环境的安装、CPU 冒烟检查、正式训练和不平衡测试的命令见[复现指南](code/README.md#普通-linux-复现)。指南也说明了如何找到报告各项结果和重新绘图。

项目复用了 Struct2SL 作者发布的 MLP 类和处理后特征。OpenAI Codex 协助实现与检查实验脚本、核对指标、绘制图表并编辑报告和文档。 [上游固定版本](https://github.com/hyr-hit/Struct2SL/tree/ac6a825e1d8bd297ece53dcdf31f9c00cfb5456f) · [处理后数据第 2 版](https://doi.org/10.6084/m9.figshare.33439123.v2)
