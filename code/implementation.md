# Option 1 实现说明：Struct2SL 复现与结构消融

本项目复用 Struct2SL 作者发布的 MLP 类和处理后特征。主实验比较有无结构特征，补充实验改变序列表征，Bonus 则用同一批模型评价扩展后的 1:10 测试集。运行命令及详细的数据构建过程见 [code/README.md](README.md)。 [上游固定版本](https://github.com/hyr-hit/Struct2SL/tree/ac6a825e1d8bd297ece53dcdf31f9c00cfb5456f) · [处理后数据第 2 版](https://doi.org/10.6084/m9.figshare.33439123.v2)

## 1. 实际入口与依赖关系

| 入口 | 读取 | 产出 |
| --- | --- | --- |
| [src/prepare.py](src/prepare.py) | 原始 SL 与 non-SL 标签表、三类基因特征、上游代码版本记录 | 样本池、外层划分、五折分配、特征矩阵、数据清单 |
| [src/experiment.py](src/experiment.py) | 固定数据快照、上游 `Struct2SL.py` | 1,024 维序列设置下的两组五折模型和预测 |
| [src/sequence_pca.py](src/sequence_pca.py) | 同一快照、上游 MLP、匹配的基线记录 | 折内 PCA 参数、两组五折模型和预测 |
| [src/bonus_imbalance.py](src/bonus_imbalance.py) | 固定快照、原始标签、正式训练产物 | 1:10 测试表、测试基因清单、逐折预测和指标 |
| [report/cn/make_figures.py](../report/cn/make_figures.py) | 四项正式实验的归档预测、指标和训练记录 | 报告图表与按负例来源统计的误报 |

[project_ai4bio.pbs](project_ai4bio.pbs) 根据 `STUDY` 选择 `original`、`sequence_pca`、`imbalance` 或 `imbalance_pca`。正式 HPC 实验使用一张 V100、Python 3.10、PyTorch 2.3.1 和 CUDA 11.8。普通 Linux 可直接运行 Python 入口，训练和评价可传 `--device cpu`。两项训练各支持 `--smoke`，每个版本每折训练一轮，用于检查流程。

## 2. 数据快照

1. 对 `Human_SL.csv`、`Human_SL_ff.csv` 和 `Human_nonSL.csv` 的基因符号去首尾空白，保留大小写，跳过缺失端点和自配对。按字典序排列两端，将无序对序列化为唯一 `pair_id`。
2. 取结构、序列和 PPI 三组特征的基因交集，得到 17,180 个可用基因。以过滤后的 SL 表提供正例，并排除完整 SL 表与 non-SL 表中标签冲突的基因对。
3. 保留 23,668 个正例和 2,651 个已报告 non-SL 对。以种子 42 从可用基因的无序对中补抽 21,017 个假定负例，避开两个完整标签表中的对。最终样本池共 47,336 对，正负各半。
4. 用种子 42 做 20% 无分层外层测试划分，保留 9,468 对（4,736 正、4,732 负）。对余下 37,868 对做洗牌五折，`validation_fold=0` 为外层测试对，其余值指定验证折。

快照默认位于 `data/processed/struct2sl/`，包含 `pairs.csv`、`outer_split.csv`、`fold_assignments.csv`、`gene_features.npz`、`feature_schema.json` 和 `data_manifest.json` 等文件。加载时核对已记录的文件哈希、基因对 ID 和划分一致性。训练与测试可以共享基因，同一无序基因对只出现一次。假定负例在源数据中未标注，可能包含尚未发现的 SL 对。

## 3. 模型输入与训练

| 设置 | 单基因序列维度 | `full` 每对输入维度 | `no_structure` 每对输入维度 |
| --- | ---: | ---: | ---: |
| 发布的原始向量 | 1,024 | 2,560 | 2,304 |
| 折内 PCA | 128 | 768 | 512 |

每对按 A、B 的顺序拼接，每个基因依次提供结构、序列、PPI 特征。消融移除两端共 256 个结构特征列，保留序列和 PPI 的相对顺序。PCA 对照使用原始序列向量，在每折训练对的不同端点基因上拟合 128 个主成分，使用固定种子 42 的随机化 SVD，关闭白化。同一折的两个模型共享 PCA 参数。基因清单、均值、主成分及解释方差比例保存在 `sequence_pca/fold_*.npz`。对新快照复跑时，`--reference` 指向使用同一快照及同一训练阶段的 1,024 维结果目录。

两种输入均使用隐藏层宽度 256、128、64 的上游 MLP，前两个隐藏层后使用 ReLU 和 0.5 的 dropout。每折重置随机种子，先在训练对上拟合 `StandardScaler`。训练时将输出端 sigmoid 替换为恒等映射，把 logits 传给 `BCEWithLogitsLoss`；推理时应用 sigmoid。训练配置为批大小 64、Adam 初始学习率 0.004、权重衰减 0.001、参数范数惩罚系数 0.001、梯度范数裁剪上限 1.0。验证损失调度的衰减系数为 0.5，耐心值为 5。正式训练最多 10,000 轮，连续 15 轮验证损失未改善时早停。每折用最低验证损失选出的检查点在共同外层测试集上预测。

每个设置训练 10 个模型。训练产物按 `full/fold_*` 和 `no_structure/fold_*` 保存 `checkpoint.pt`、`scaler.npz`、`train.jsonl`、`selection.json` 和 `test_predictions.csv`。

## 4. 1:10 Bonus 评价

保留原外层测试集的 9,468 对。目标负例数为 4,736 × 10 = 47,360，因此补抽 42,628 个假定负例。从具备三类特征且两端不同的无序基因对中，排除完整 SL 表、non-SL 表和原快照的全部基因对，得到 147,511,900 个候选对。脚本以种子 2026 均匀无放回抽样，将新增对标记为 `bonus_assumed_negative`，按基因符号排序后追加到原测试集。扩展后的测试集共 52,096 对，涉及 17,125 个基因。

评价沿用原测试对的预测值。新增对使用原检查点和每折缩放参数推理，PCA 设置还读取训练时保存的投影。PCA 评价通过 `--cohort` 读取 1,024 维评价的归档，检查快照哈希和测试表哈希，并逐行比对基因对、标签、来源和顺序。通路、蛋白复合体、旁系同源或共致死关系均未参与负标签构建。

## 5. 评价与复现核对

- `compare()` 检查逐样本预测的测试 ID、顺序、标签和概率范围，再计算 AUROC、scikit-learn AP 和固定阈值 0.5 下的 F1。每折以完整模型减无结构模型，汇总五折均值和总体标准差（`ddof=0`）。五折的训练子集不同，外层测试集共享。
- 每次运行的 `comparison/` 保存 `fold_metrics.csv`、`paired_metrics.csv` 和 `summary.csv`。1:10 归档也保存 `test_pairs.csv`、`test_genes.csv` 及记录采样规则和校验值的 `run_manifest.json`。
- 当前工作区含原始数据和正式结果归档。重新准备数据时可按 README 从原始特征生成新快照，再训练匹配的模型。直接复用原 HPC 检查点时，需要原快照及对应的哈希。
- [英文提交稿](../report/en/main.pdf)和[中文版详稿](../report/cn/main.pdf)解释了本项目与原论文表 3、表 4 在数据处理和训练流程上的差异。运行索引和各项结果见[项目计划与进度](plan.md)。
