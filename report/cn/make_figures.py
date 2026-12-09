"""Generate report figures from the archived training predictions and logs."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from sklearn.metrics import confusion_matrix, precision_recall_curve, roc_curve

REPORT = Path(__file__).resolve().parent
PROJECT = REPORT.parents[1]
DEFAULT_NON_SL = PROJECT / "data/Struct2SL_process_data/Struct2SL/Human_nonSL.csv"
DEFAULT_RESULTS = PROJECT / "code/outputs/train/11589396.node1/results"
DEFAULT_PCA_RESULTS = PROJECT / "code/outputs/sequence_pca/train/11591203.node1/results"
DEFAULT_IMBALANCE_RESULTS = PROJECT / "code/outputs/imbalance/11594544.node1/results"
DEFAULT_IMBALANCE_PCA_RESULTS = PROJECT / "code/outputs/imbalance_pca/11594577.node1/results"
DEFAULT_FUSION_RESULTS = PROJECT / "code/outputs/fusion/train/11653629.node1/results"
VARIANTS = ("full", "no_structure")
LABELS = ("Full features", "Without structure")
COLORS = ("#1E6091", "#C5542D")
FOLDS = range(1, 6)


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def save(fig, name):
    fig.savefig(REPORT / "figures" / f"{name}.pdf", bbox_inches="tight")
    plt.close(fig)


def data_composition():
    # Training-pool counts from the archived project data audit.
    categories = ("Filtered SL", "Reported non-SL", "Assumed negative")
    counts = (23668, 2651, 21017)
    fig, ax = plt.subplots(figsize=(7, 2.45), layout="constrained")
    ax.barh(categories, counts, color=("#1E6091", "#8294A3", "#DE9B4D"), height=0.62)
    for index, count in enumerate(counts):
        ax.text(count + 400, index, f"{count:,}", va="center")
    ax.invert_yaxis()
    ax.set(xlim=(0, 27000), xlabel="Number of unordered gene pairs")
    ax.grid(axis="x", alpha=0.15)
    ax.set_axisbelow(True)
    save(fig, "data_composition")


def paired_deltas(results):
    rows = read_csv(results / "comparison/paired_metrics.csv")
    fig, ax = plt.subplots(figsize=(7, 3.1), layout="constrained")
    for metric, label, color, marker in zip(
        ("auroc", "ap", "f1_at_05"), ("AUROC", "AP", "F1 at 0.5"),
        ("#1E6091", "#6A528F", "#C5542D"), ("o", "s", "^"),
    ):
        deltas = [100 * float(row[f"{metric}_delta"]) for row in rows]
        ax.plot(list(FOLDS), deltas, marker=marker, label=label, color=color)
    ax.axhline(0, color="#54636D", linestyle="--", linewidth=1)
    ax.set(xlabel="Training fold", ylabel="Full minus ablated (pp)", xticks=list(FOLDS),
           ylim=(-1.04, 0.14))
    ax.legend(loc="lower right", ncol=3)
    save(fig, "paired_deltas")


def sequence_representation_deltas(original, compressed, name="sequence_representation_deltas"):
    rows_by_setting = [
        read_csv(path / "comparison/paired_metrics.csv") for path in (original, compressed)
    ]
    if any([int(row["fold"]) for row in rows] != list(FOLDS) for rows in rows_by_setting):
        raise ValueError("Both sequence settings must contain the same five folds.")
    fig, axes = plt.subplots(1, 3, figsize=(8.5, 3.2), layout="constrained")
    for ax, metric, title in zip(axes, ("auroc", "ap", "f1_at_05"), ("AUROC", "AP", "F1 at 0.5")):
        ax.axhline(0, color="#54636D", linestyle="--", linewidth=1)
        for rows, label, color, marker in zip(
            rows_by_setting, ("Original 1,024-d", "128-d PCA"), COLORS, ("o", "s"),
        ):
            deltas = [100 * float(row[f"{metric}_delta"]) for row in rows]
            ax.plot(list(FOLDS), deltas, color=color, marker=marker, label=label)
        ax.set(title=title, xlabel="Training fold", xticks=list(FOLDS))
    axes[0].set_ylabel("Full minus ablated (pp)")
    axes[2].legend(loc="lower right", fontsize=8)
    save(fig, name)


def modality_fusion_deltas(results):
    rows = read_csv(results / "comparison/paired_metrics.csv")
    deltas = {(row["fusion"], row["metric"], int(row["fold"])):
              100 * float(row["full_minus_no_structure"]) for row in rows}
    methods = (
        ("concat", "Concatenation", "#526779", "o"),
        ("gated", "Gated fusion", "#1E6091", "s"),
        ("late_mean", "Late logit mean", "#C5542D", "^"),
    )
    fig, axes = plt.subplots(1, 3, figsize=(8.5, 3.25), sharey=True, layout="constrained")
    for ax, metric, title in zip(axes, ("auroc", "ap", "f1_at_05"), ("AUROC", "AP", "F1 at 0.5")):
        ax.axhline(0, color="#54636D", linestyle="--", linewidth=1)
        for method, label, color, marker in methods:
            ax.plot(list(FOLDS), [deltas[method, metric, fold] for fold in FOLDS],
                    label=label, color=color, marker=marker)
        ax.set(title=title, xlabel="Training fold", xticks=list(FOLDS))
    axes[0].set_ylabel("Full minus ablated (pp)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=3)
    save(fig, "modality_fusion_deltas")


def read_predictions(results):
    runs = {}
    shared_labels = None
    for variant in VARIANTS:
        runs[variant] = []
        for fold in FOLDS:
            rows = read_csv(results / variant / f"fold_{fold}" / "test_predictions.csv")
            ids_and_labels = [(row["pair_id"], int(row["label"])) for row in rows]
            if shared_labels is None:
                shared_labels = ids_and_labels
            if ids_and_labels != shared_labels:
                raise ValueError(f"Unexpected test IDs or labels in {variant}, fold {fold}")
            y = np.array([label for _, label in ids_and_labels])
            p = np.array([float(row["probability"]) for row in rows])
            runs[variant].append((y, p))
    return runs, shared_labels


def ranking_curves(runs):
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.2), layout="constrained")
    for variant, label, color in zip(VARIANTS, LABELS, COLORS):
        for fold, (y, p) in enumerate(runs[variant], 1):
            fpr, tpr, _ = roc_curve(y, p)
            precision, recall, _ = precision_recall_curve(y, p)
            axes[0].plot(fpr, tpr, color=color, alpha=0.5, label=label if fold == 1 else None)
            axes[1].step(recall, precision, where="post", color=color, alpha=0.5)
    axes[0].set(xlabel="False positive rate", ylabel="True positive rate", title="A  ROC",
                xlim=(0, 0.18), ylim=(0.67, 1.01))
    axes[1].set(xlabel="Recall", ylabel="Precision", title="B  Precision–recall",
                xlim=(0.67, 1.005), ylim=(0.72, 1.01))
    axes[0].legend(loc="lower right")
    save(fig, "ranking_curves")


def validation_curves(results):
    fig, axes = plt.subplots(1, 2, figsize=(7.8, 3.05), sharey=True, layout="constrained")
    for ax, variant, label, color in zip(axes, VARIANTS, LABELS, COLORS):
        for fold in FOLDS:
            directory = results / variant / f"fold_{fold}"
            rows = [json.loads(line) for line in (directory / "train.jsonl").read_text().splitlines()]
            selected = json.loads((directory / "selection.json").read_text())
            ax.plot([row["epoch"] for row in rows], [row["validation_loss"] for row in rows],
                    color=color, alpha=0.43, linewidth=0.95)
            ax.scatter(selected["epoch"], selected["validation_loss"], color=color, s=18, zorder=3)
        ax.set(xlabel="Training epoch", title=label, xlim=(0, 225))
    axes[0].set_ylabel("Validation loss")
    save(fig, "validation_curves")


def classification_errors(runs):
    fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.1), layout="constrained")
    for variant, label, color, offset in zip(VARIANTS, LABELS, COLORS, (-0.17, 0.17)):
        counts = np.array([confusion_matrix(y, p >= 0.5).ravel() for y, p in runs[variant]])
        print(variant, "mean TN, FP, FN, TP:", counts.mean(axis=0))
        positions = np.array(list(FOLDS)) + offset
        axes[0].bar(positions, counts[:, 1], width=0.32, color=color, label=label)
        axes[1].bar(positions, counts[:, 2], width=0.32, color=color)
    for ax, title in zip(axes, ("A  False positives", "B  False negatives")):
        ax.set(xlabel="Training fold", ylabel="Number of test pairs", title=title, xticks=list(FOLDS))
        ax.set_ylim(0, 410)
    axes[0].legend(loc="upper right")
    save(fig, "classification_errors")


def report_errors_by_negative_source(runs, shared_labels, non_sl_path):
    reported = {
        tuple(sorted((row["n1.name"].strip(), row["n2.name"].strip())))
        for row in read_csv(non_sl_path)
    }
    negatives = np.array([label == 0 for _, label in shared_labels])
    in_source = np.array([tuple(json.loads(pair_id)) in reported for pair_id, _ in shared_labels])
    for label, mask in (
        ("Reported non-SL", negatives & in_source),
        ("Assumed negative", negatives & ~in_source),
    ):
        print(f"{label}: {mask.sum()} test pairs")
        for variant in VARIANTS:
            errors = np.array([(p[mask] >= 0.5).sum() for _, p in runs[variant]])
            print(f"  {variant}: {errors.mean():.1f} mean FP ({errors.mean() / mask.sum():.2%})")


def imbalance_false_positives(original, compressed, original_labels):
    full_runs, test_labels = read_predictions(original)
    pca_runs, pca_labels = read_predictions(compressed)
    original_ids = {pair for pair, _ in original_labels}
    original_mask = np.array([pair in original_ids for pair, _ in test_labels])
    if test_labels != pca_labels or [
        row for row, kept in zip(test_labels, original_mask) if kept
    ] != original_labels:
        raise ValueError("The imbalance runs and original test subset must share IDs and labels.")

    fig, axes = plt.subplots(1, 2, figsize=(8.2, 3.25), sharey=True, layout="constrained")
    for ax, title, runs in zip(axes, ("1,024-d sequence", "128-d PCA"), (full_runs, pca_runs)):
        counts = []
        for variant in VARIANTS:
            errors = [(y == 0) & (p >= 0.5) for y, p in runs[variant]]
            counts.append([np.mean([error[mask].sum() for error in errors])
                           for mask in (original_mask, ~original_mask)])
        old, added = np.array(counts).T
        for index, name in enumerate(LABELS):
            ax.barh(name, old[index], color="#53788E",
                    label="Original test negatives" if index == 0 else None)
            ax.barh(name, added[index], left=old[index], color="#DD9B53",
                    label="Added assumed negatives" if index == 0 else None)
            ax.text(old[index] + added[index] + 65, index,
                    f"{old[index] + added[index]:,.0f}", va="center", fontsize=9)
        ax.set(title=title, xlabel="Mean false positives", xlim=(0, 3300))
        ax.grid(axis="x", alpha=0.15)
        ax.set_axisbelow(True)
    axes[0].invert_yaxis()
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=2)
    save(fig, "imbalance_false_positives")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=DEFAULT_RESULTS)
    parser.add_argument("--pca-results", type=Path, default=DEFAULT_PCA_RESULTS)
    parser.add_argument("--imbalance-results", type=Path, default=DEFAULT_IMBALANCE_RESULTS)
    parser.add_argument("--imbalance-pca-results", type=Path, default=DEFAULT_IMBALANCE_PCA_RESULTS)
    parser.add_argument("--fusion-results", type=Path, default=DEFAULT_FUSION_RESULTS)
    parser.add_argument("--non-sl", type=Path, default=DEFAULT_NON_SL)
    args = parser.parse_args()
    results = args.results
    plt.rcParams.update({
        "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
        "legend.frameon": False, "pdf.fonttype": 42,
    })
    runs, shared_labels = read_predictions(results)
    data_composition()
    paired_deltas(results)
    sequence_representation_deltas(results, args.pca_results)
    modality_fusion_deltas(args.fusion_results)
    sequence_representation_deltas(args.imbalance_results, args.imbalance_pca_results,
                                   "imbalance_paired_deltas")
    imbalance_false_positives(args.imbalance_results, args.imbalance_pca_results, shared_labels)
    ranking_curves(runs)
    validation_curves(results)
    classification_errors(runs)
    report_errors_by_negative_source(runs, shared_labels, args.non_sl)


if __name__ == "__main__":
    main()
