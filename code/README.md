# Struct2SL 复现与结构特征消融

## 数据集构建与划分

### 原始文件与纳入规则

[数据准备脚本](src/prepare.py) 使用 Struct2SL 作者发布的第 2 版处理后数据，默认读取 `../data/Struct2SL_process_data/Struct2SL/`。正例来自制表符分隔的 `Human_SL_ff.csv`。这份预先生成的表剔除了 `source` 含 `Computational Prediction` 的记录，保留来源字段为空的记录。逗号分隔的 `Human_SL.csv` 和 `Human_nonSL.csv` 分别提供完整的已记录 SL 和 non-SL 对，用于检查标签冲突和限定负例候选池。 [作者数据说明](https://doi.org/10.6084/m9.figshare.33439123.v2)

1. **规范化基因对。** 去掉 `n1.name` 和 `n2.name` 首尾空白，保留原有大小写。跳过基因符号缺失的行和自配对，再按字典序排列两端，使 `(A, B)` 与 `(B, A)` 使用同一个 `pair_id`，每张表内只保留一个无序对。脚本还检查过滤后的 SL 对是否全部出现在完整 SL 表中。
2. **确定可用基因。** 对结构、序列和 PPI 特征的基因集合取交集，得到 17,180 个基因。三类特征分别为 128、1,024 和 128 维。脚本检查各组向量维度是否一致以及是否包含非有限值。只有两端基因都具备三类特征的对才能进入样本池，各种消融使用相同的基因范围。
3. **清理冲突标签。** 完整 SL 表与 non-SL 表相交得到 98 个冲突对，双方均排除这些对。过滤后的 SL 表有 26,699 个规范化基因对，23,749 对的两端均有完整特征，其中 81 对与 non-SL 标签冲突，最终保留 23,668 个正例。符合特征要求且与完整 SL 表无冲突的已报告 non-SL 对共 2,651 个。

### 1:1 样本池和固定划分

保留全部 2,651 个已报告 non-SL 对。用固定种子 42 从上述 17,180 个基因中随机抽取两个不同的基因，排序成无序对，跳过完整 SL 表或 non-SL 表中已出现的对，以及已抽到的对。无放回补足 21,017 个未标注对，作为假定负例。完整 SL 表中的记录即使因来源或其他条件未进入最终正例，也会在负例抽样时排除。

| 来源字段 `source` | 标签 | 1:1 样本池 | 原外层测试集 |
| --- | ---: | ---: | ---: |
| `filtered_sl` 过滤并去除冲突的 SL 对 | 1 | 23,668 | 4,736 |
| `reported_non_sl` 已报告的 non-SL 对 | 0 | 2,651 | 512 |
| `assumed_negative` 随机抽取的未标注对 | 0 | 21,017 | 4,220 |
| 合计 | | 47,336 | 9,468 |

用 `train_test_split(test_size=0.2, random_state=42)` 按基因对做无分层随机划分。外层测试集保留 9,468 对，其中 4,736 个正例、4,732 个负例。其余 37,868 对用 `KFold(5, shuffle=True, random_state=42)` 划分，每次以一折验证、其余四折训练。`validation_fold=0` 表示外层测试样本，编号 1 至 5 表示该对作为验证样本的折。所有特征设置共享相同的基因对和划分。同一基因可以通过不同的基因对出现在训练和测试中。

快照保存到 `../data/processed/struct2sl/`。`pairs.csv` 记录全部对的标签和来源，`sampled_pairs.csv` 同时记录已报告和随机抽取的负例，`outer_split.csv` 和 `fold_assignments.csv` 记录测试划分、顺序和验证折，`excluded_conflicts.csv` 保存冲突对清单。`gene_features.npz` 保存三组特征及其基因索引，`feature_schema.json` 记录输入列顺序，`data_manifest.json` 保存输入审计计数和 SHA-256。训练和评价加载快照时会核对文件校验值及划分 ID。

### 1:10 不平衡测试集

[不平衡评价脚本](src/bonus_imbalance.py) 从同一份快照构造扩展外层测试集。训练集、验证集及原测试集的样本和标签保持原样。具体过程如下。

1. **保留原测试集。** 按原顺序保留 9,468 对，包括全部 4,736 个正例及 4,732 个负例。目标为每个正例对应 10 个负例，因此需要 `4,736 × 10 − 4,732 = 42,628` 个新增负例。
2. **生成候选范围。** 17,180 个有完整特征的基因可组成 147,567,610 个两端不同的无序对。从中排除完整 SL 表、已报告 non-SL 表和原快照全部 47,336 对的并集，按相同的基因对规则去重。原快照的排除范围覆盖训练、验证和测试，包括此前抽取的假定负例。并集中符合完整特征条件的排除项有 55,710 对，剩余 147,511,900 个候选对。
3. **补抽并追加。** 以种子 2026 从完整特征基因列表等概率抽取两个不同的基因，规范化后跳过排除项和已经抽到的对。重复至取得 42,628 个不同的候选对，相当于在候选池中均匀无放回抽样。将新增对按基因符号排序后追加至原测试集，标签设为 `0`，来源记为 `bonus_assumed_negative`。脚本检查合并后 `pair_id` 唯一。

| 来源字段 `source` | 标签 | 原外层测试集 | 扩展后的 1:10 测试集 |
| --- | ---: | ---: | ---: |
| `filtered_sl` | 1 | 4,736 | 4,736 |
| `reported_non_sl` | 0 | 512 | 512 |
| `assumed_negative` | 0 | 4,220 | 4,220 |
| `bonus_assumed_negative` | 0 | 0 | 42,628 |
| 合计 | | 9,468 | 52,096 |

扩展后的测试集有 47,360 个负例，正例占比约 9.09%，共覆盖 17,125 个不同基因。`assumed_negative` 和 `bonus_assumed_negative` 都是依据未标注状态抽出的假定负例，可能包含尚未记录的 SL 对。共同通路、复合物、旁系同源或共致死关系均未用于判定负标签。新增基因对与原快照不重叠，基因本身仍可跨划分出现。

在原始 1,024 维与 128 维 PCA 设置下，评价均复用各折的正式检查点和训练时的缩放参数，PCA 设置也复用各折的训练期投影。脚本核对并保留原测试对的预测，只对新增对做推理。PCA 评价通过 `--cohort` 指定 1,024 维评价归档，核对快照哈希、测试表校验值及逐行基因对、标签、来源和顺序。两次归档的 `test_pairs.csv` 内容完全一致。各评价目录的 `test_genes.csv` 保存入选基因清单，`run_manifest.json` 记录候选数、种子、样本构成和文件校验值。

## 模型与训练协议

每个基因按结构、序列和 PPI 的顺序拼接，再合并基因 A 和 B 的向量。原始设置下完整模型有 2,560 列，消融去掉两端的 256 个结构特征列，保留 2,304 列。

复用上游 MLP 类与默认初始化。保留隐藏层 256、128、64、Dropout 0.5、Adam 学习率 0.004、批大小 64、显式参数范数惩罚、梯度裁剪、验证损失调度与早停。每折独立拟合训练集 StandardScaler。模型训练将 logits 交给 BCEWithLogitsLoss，预测阶段应用 sigmoid。按最低验证损失复制并保存该轮参数，早停耐心 15，正式上限 10,000 轮。每折选定模型后才预测测试集。 [Struct2SL 源码](https://github.com/hyr-hit/Struct2SL/blob/main/Struct2SL.py)

## HPC 运行

将 `code/` 和 `data/` 并列上传到 `/home_data/home/sist/weifs2024/Codes/fsz/ai4bio/`。从 `ai4bio/code/` 执行下列命令并提交 PBS。容器将 `ai4bio/` 挂载到 `/mnt`，从 `/mnt/code` 运行。数据目录应包含 `data/Struct2SL_process_data/Struct2SL/` 下的原始数据文件，包括嵌套的 `struct_features.zip`。项目读取作者发布的 pickle 特征文件，请使用随项目附带的可信副本。

在能访问 Docker Hub、GitHub 和 PyPI 的节点执行一次环境搭建。脚本下载本地 SIF、安装 Python 依赖、检出上游并记录 commit、镜像 SHA-256 和依赖清单。重建时可通过 `UPSTREAM_REVISION=<已记录的完整提交号>` 固定上游版本。PyTorch 使用 CUDA 11.8，计算节点需要可用的 NVIDIA 驱动和 Singularity/Apptainer GPU 透传。

```bash
cd /home_data/home/sist/weifs2024/Codes/fsz/ai4bio/code
bash environment/setup.sh
source environment/runtime.sh
USE_GPU=0 container python src/prepare.py
qsub -v STAGE=smoke project_ai4bio.pbs
```

镜像构建临时文件和 OCI 缓存默认位于 `environment/.build-tmp/` 与 `environment/.build-cache/`。如果项目盘配额不足，把两者指定到空间充足的可写目录。`df -h` 显示文件系统剩余空间，账户配额需以集群查询结果为准。

```bash
STRUCT2SL_BUILD_TMP=/path/to/scratch/struct2sl-tmp \
STRUCT2SL_BUILD_CACHE=/path/to/scratch/struct2sl-cache \
bash environment/setup.sh
```

检查 `outputs/smoke/<PBS_JOBID>/results/comparison/summary.csv` 生成后，再提交正式实验。

```bash
qsub -v STAGE=train project_ai4bio.pbs
```

PBS 每次申请一张 V100、8 核 CPU、64 GB 内存及 30 小时。每个作业顺序运行两个版本各五折。Smoke 使用同一份数据，每折仅训练一轮，输出独立目录。相同快照直接复用，准备脚本会拒绝覆盖已有快照。

## 回传

- `../data/processed/struct2sl/` 下的清单、样本表、划分表、冲突表和特征清单。完整复现可加带 `gene_features.npz`。
- `environment/upstream-revision.txt`、`environment/upstream-script.sha256`、`environment/image.sha256`、`environment/resolved-packages.txt`。
- `outputs/train/<PBS_JOBID>/` 整个目录，含硬件记录、运行清单、十折检查点、缩放参数、训练日志、逐样本预测及比较结果。

`comparison/` 汇总 AUROC、sklearn AP、F1@0.5、测试集正负计数、逐折完整减消融差值以及均值和标准差（ddof=0）。五个折模型共用同一个外层测试集，基因可跨划分重复出现。论文 Table 3 的 Struct2SL 分数为 AUROC 0.9812、AUPR 0.9798、F1 0.9399。撰写报告时应结合冲突排除、负样本去重、折内缩放和验证集选模解释协议差异。 [Huang 等，Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12800370/#tbl3)

## 普通 Linux 复现

以下步骤从仓库的 `code/` 目录执行，无需 PBS 或容器。正式结果使用 Python 3.10.14、PyTorch 2.3.1、CUDA 11.8 和 V100。复跑可选择 NVIDIA GPU 或 CPU。若仅需检查程序入口，使用下面的 CPU 冒烟命令。更换设备和依赖版本可能改变末位分数。

### 1. 安装依赖并记录上游版本

用 Python 3.10 建立虚拟环境。以下默认安装 CPU 版 PyTorch。GPU 环境把最后一个索引中的 `cpu` 改为 `cu118`，并确认宿主机驱动可用和 `torch.cuda.is_available()` 为真。

```bash
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install -r environment/requirements.txt
python -m pip install torch==2.3.1 --index-url https://download.pytorch.org/whl/cpu

git clone https://github.com/hyr-hit/Struct2SL environment/upstream
git -C environment/upstream checkout --detach ac6a825e1d8bd297ece53dcdf31f9c00cfb5456f
git -C environment/upstream rev-parse HEAD > environment/upstream-revision.txt
sha256sum environment/upstream/Struct2SL.py | cut -d ' ' -f 1 > environment/upstream-script.sha256
```

已有上游检出时，核对版本并执行后面三行即可。复用的上游组件是 `Struct2SL.py` 中的 MLP 类。数据准备、折内训练、评估与绘图由本项目脚本实现。 [上游实现](https://github.com/hyr-hit/Struct2SL/blob/ac6a825e1d8bd297ece53dcdf31f9c00cfb5456f/Struct2SL.py)

### 2. 准备数据并生成快照

从项目数据包或作者发布的第 2 版数据中取得以下文件，放在 `../data/Struct2SL_process_data/Struct2SL/`。完整 SL 表和非 SL 表用于检查标签冲突和排除已知对，正例由过滤表提供。具有 `.npz` 扩展名的两个发布特征文件实际由 pickle 序列化，请使用可信副本。 [作者数据第 2 版](https://doi.org/10.6084/m9.figshare.33439123.v2)

| 文件 | 用途 |
| --- | --- |
| `Human_SL_ff.csv` | 过滤后的正例表，制表符分隔 |
| `Human_SL.csv`、`Human_nonSL.csv` | 检查冲突，保留已报告非 SL 对，排除负例抽样中的已知对 |
| `sequence_features.npz`、`ppi_features.npz` | 1,024 维序列向量和 128 维 PPI 向量 |
| `struct_features.zip` | 每个基因的 128 维结构向量，ZIP 内条目为 `struct_features/<gene>.txt` |

如果数据包已展开结构向量，用下面的命令重建 ZIP。项目展开版是双层 `struct_features/`。若本地只有一层，把最后一个路径改为 `struct_features`。如果已有原始 ZIP，跳过这一步。

```bash
(
  cd ../data/Struct2SL_process_data/Struct2SL
  python -m zipfile -c struct_features.zip struct_features/struct_features
)
python src/prepare.py
```

样本筛选、划分和快照文件见[数据集构建与划分](#数据集构建与划分)。重新打包可能改变文件哈希。要在新快照上跑完整流程，使用下文生成的 baseline 作为参考。复用已归档检查点时，需要它所对应的原始快照。

### 3. 训练 1,024 维模型和 128 维 PCA 模型

为每次运行指定新的结果目录，脚本会拒绝覆盖。冒烟运行在同一数据上训练每个版本的五折，每折一轮。

```bash
OMP_NUM_THREADS=4 python src/experiment.py --device cpu --smoke --output outputs/local/smoke
OMP_NUM_THREADS=4 python src/sequence_pca.py --device cpu --smoke \
  --reference outputs/local/smoke --output outputs/local/pca-smoke
```

正式运行提高训练上限，仍按验证损失早停。PCA 在每折从训练对提取去重后的基因，保留前 128 个主成分。同折有结构与无结构模型共用 PCA 和划分。两个命令中按安装的 PyTorch 和可用硬件选择 `device`。

```bash
device=cuda
export OMP_NUM_THREADS=4
python src/experiment.py --device "$device" --output outputs/local/baseline
python src/sequence_pca.py --device "$device" --reference outputs/local/baseline \
  --output outputs/local/pca
```

### 4. 复现 1:10 测试

先用正式 baseline 生成[1:10 不平衡测试集](#110-不平衡测试集)，再把它的结果目录作为 PCA 评价的 `--cohort`。两次评价使用同一快照。

```bash
python src/bonus_imbalance.py --device "$device" --reference outputs/local/baseline \
  --output outputs/local/imbalance
python src/bonus_imbalance.py --device "$device" --reference outputs/local/pca \
  --cohort outputs/local/imbalance --output outputs/local/imbalance-pca
```

### 5. 查找表格、预测和绘图来源

| 实验 | 归档目录（相对 `code/`） |
| --- | --- |
| 1,024 维近均衡 | `outputs/train/11589396.node1/results/` |
| 128 维 PCA 近均衡 | `outputs/sequence_pca/train/11591203.node1/results/` |
| 1,024 维 1:10 | `outputs/imbalance/11594544.node1/results/` |
| 128 维 PCA 1:10 | `outputs/imbalance_pca/11594577.node1/results/` |

各目录的 `comparison/summary.csv` 对应报告汇总表，`fold_metrics.csv` 和 `paired_metrics.csv` 提供逐折分数与差值。`full/fold_*/test_predictions.csv` 与 `no_structure/fold_*/test_predictions.csv` 可用于从预测复算指标。1:10 目录还包含用于核对构成的 `test_pairs.csv` 和 `test_genes.csv`。

从仓库根目录运行 `python report/cn/make_figures.py` 可用归档结果重绘全部图并打印分来源的误报统计。用本地复跑结果绘图时，可传 `--results code/outputs/local/baseline --pca-results code/outputs/local/pca --imbalance-results code/outputs/local/imbalance --imbalance-pca-results code/outputs/local/imbalance-pca`。中文版脚本将图写到 `report/cn/figures/`。英文报告使用其目录中同名 PDF 图的副本。

报告可在各自目录运行 `latexmk main.tex`，或依次运行 `xelatex main.tex`、`bibtex main`、`xelatex main.tex`、`xelatex main.tex`。
