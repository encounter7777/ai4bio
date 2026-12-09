# Struct2SL reproduction and protein structure ablation

[中文说明](README-cn.md) · [English course report](report/en/main.pdf) · [Detailed Chinese report](report/cn/main.pdf)

This CS290Y Option 1 project reproduces the Struct2SL MLP for synthetic lethality prediction and compares matched models with and without protein structure features. Both variants retain sequence and protein–protein interaction features. We compare the released 1,024-dimensional sequence vectors with a 128-dimensional PCA projection fitted inside each training fold, then evaluate the same checkpoints on a shared 1:10 test set.

On the nearly balanced test set, adding structure to the released sequence vectors lowered all three mean metrics. With PCA, the ranking gains were small and varied across folds. In the 1:10 PCA evaluation, adding structure increased mean AP by 0.044 percentage points and decreased F1 at threshold 0.5 by 2.166 points.

| Path | Contents |
| --- | --- |
| [code/](code/) | Data preparation, training, PCA and imbalanced evaluation, plus PBS and Singularity configuration |
| `data/Struct2SL_process_data/Struct2SL/` | Released label tables and feature vectors, supplied separately from Git |
| `code/outputs/` | Archived checkpoints, predictions, manifests, and metrics, supplied separately from Git |
| [report/](report/) | Reports, LaTeX sources, references, and figures |

## Reproduce on Linux

Use Python 3.10, the dependencies in `code/environment/requirements.txt`, and PyTorch 2.3.1. The published runs used CUDA 11.8. From `code/`, place the released label tables and feature files in `../data/Struct2SL_process_data/Struct2SL/`. The [reproduction guide](code/README.md#普通-linux-复现) lists the required filenames, the ZIP layout, and the commands for installing dependencies and recording the pinned upstream revision.

After setup, run the following from `code/`. Set `device=cpu` for a CPU build of PyTorch. To check the training entry points in one epoch per fold, add `--smoke` to both training commands and use separate output paths for the smoke results.

```bash
device=cuda
python src/prepare.py
python src/experiment.py --device "$device" --output outputs/local/baseline
python src/sequence_pca.py --device "$device" --reference outputs/local/baseline \
  --output outputs/local/pca
python src/bonus_imbalance.py --device "$device" --reference outputs/local/baseline \
  --output outputs/local/imbalance
python src/bonus_imbalance.py --device "$device" --reference outputs/local/pca \
  --cohort outputs/local/imbalance --output outputs/local/imbalance-pca
```

Each run writes aggregate tables and paired differences to `comparison/`, with per-fold predictions in `full/` and `no_structure/`. The guide lists the exact archived result directories used for the report and explains how to regenerate the figures.

The project reuses the authors' published MLP class and processed features. OpenAI Codex assisted with implementing and reviewing the scripts, checking metrics, producing figures, and editing the documentation and report. [Struct2SL source at the pinned revision](https://github.com/hyr-hit/Struct2SL/tree/ac6a825e1d8bd297ece53dcdf31f9c00cfb5456f) · [Processed data, v2](https://doi.org/10.6084/m9.figshare.33439123.v2)
