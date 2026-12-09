"""Compare paired structure ablations with gated and late modality fusion."""
import argparse
import importlib.metadata
import json
import os
import platform
import time
from functools import partial
from pathlib import Path

import pandas as pd
import torch
from torch import nn

from experiment import (
    MAX_EPOCHS, METRICS, MODALITIES, SEED, VARIANTS, collect_fold_metrics, load_snapshot, pair_matrix, train_fold,
)
from prepare import checksum

METHODS = ("gated", "late_mean")
STRUCTURE_DELTA = "full_minus_no_structure"
CONCAT_DELTA = "delta_vs_concat"


class FusionMLP(nn.Module):
    def __init__(self, input_size, hidden_sizes, output_size, dropout, *, widths, method):
        super().__init__()
        if input_size != 2 * sum(widths):
            raise ValueError("Input size does not match the modality layout.")
        self.widths = widths
        self.method = method
        self.encoders = nn.ModuleList()
        for width in widths:
            layers = []
            for in_size, out_size in zip([2 * width, *hidden_sizes[:-1]], hidden_sizes):
                layers.extend((nn.Linear(in_size, out_size), nn.ReLU(), nn.Dropout(dropout)))
            self.encoders.append(nn.Sequential(*layers))

        embedding_size = hidden_sizes[-1]
        if method == "gated":
            self.gates = nn.ModuleList(nn.Linear(embedding_size, 1) for _ in widths)
            self.classifier = nn.Linear(embedding_size, output_size)
        else:
            self.heads = nn.ModuleList(nn.Linear(embedding_size, output_size) for _ in widths)

    def forward(self, inputs):
        # Unpack the baseline's column layout. Each encoder sees just one modality.
        groups = inputs.reshape(inputs.shape[0], 2, -1).split(self.widths, dim=2)
        embeddings = [encoder(group.flatten(start_dim=1))
                      for encoder, group in zip(self.encoders, groups)]
        if self.method == "gated":
            scores = torch.stack([gate(z) for gate, z in zip(self.gates, embeddings)], dim=1)
            fused = (scores.softmax(dim=1) * torch.stack(embeddings, dim=1)).sum(dim=1)
            return self.classifier(fused)
        logits = torch.stack([head(z) for head, z in zip(self.heads, embeddings)], dim=1)
        return logits.mean(dim=1)


def write_comparison(output, fold_metrics):
    scores = pd.concat(fold_metrics, names=["fusion"]).reset_index(level="fusion")
    paired = (
        scores.melt(id_vars=["fusion", "variant", "fold", "positive", "negative"],
                    value_vars=list(METRICS), var_name="metric", value_name="score")
        .pivot(index=["fusion", "fold", "metric", "positive", "negative"], columns="variant", values="score")
        .reset_index()
        .rename_axis(columns=None)
    )
    paired[STRUCTURE_DELTA] = paired["full"] - paired["no_structure"]
    comparisons = [*VARIANTS, STRUCTURE_DELTA]
    if "concat" in fold_metrics:
        baseline = paired.loc[paired.fusion == "concat", ["fold", "metric", STRUCTURE_DELTA]]
        paired = paired.merge(baseline.rename(columns={STRUCTURE_DELTA: "concat_delta"}),
                              on=["fold", "metric"], validate="many_to_one")
        paired[CONCAT_DELTA] = paired[STRUCTURE_DELTA] - paired.pop("concat_delta")
        comparisons.append(CONCAT_DELTA)

    summary = (paired.melt(id_vars=["fusion", "metric", "positive", "negative"],
                           value_vars=comparisons, var_name="comparison", value_name="score")
               .groupby(["fusion", "comparison", "metric", "positive", "negative"], as_index=False)
               .agg(mean=("score", "mean"), std_ddof_0=("score", lambda values: values.std(ddof=0))))
    directory = output / "comparison"
    directory.mkdir()
    scores.to_csv(directory / "fold_metrics.csv", index=False)
    paired.to_csv(directory / "paired_metrics.csv", index=False)
    summary.to_csv(directory / "summary.csv", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, default=Path("../data/processed/struct2sl"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--reference", type=Path, help="Results of the original concatenation run.")
    parser.add_argument("--device", choices=("cuda", "cpu"), default="cuda")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()

    started = time.monotonic()
    manifest, pairs = load_snapshot(args.snapshot)
    snapshot_hash = checksum(args.snapshot / "data_manifest.json")
    epochs = 1 if args.smoke else MAX_EPOCHS
    fold_metrics = {}
    reference_info = None
    if args.reference is not None:
        path = args.reference / "run_manifest.json"
        reference = json.loads(path.read_text())
        if (reference["snapshot_manifest_sha256"] != snapshot_hash or reference.get("sequence") is not None
                or reference["smoke"] != args.smoke or reference["epochs"] != epochs or reference["seed"] != SEED):
            raise ValueError("Use an original concatenation run with the same snapshot, stage, and seed.")
        fold_metrics["concat"] = collect_fold_metrics(args.reference, pairs)
        reference_info = {"results": str(args.reference), "job_id": reference.get("job_id"),
                          "run_manifest_sha256": checksum(path)}

    os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", "1")))
    torch.use_deterministic_algorithms(True)
    device = torch.device(args.device)
    if device.type == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA is unavailable inside the container.")

    args.output.mkdir(parents=True)
    run = {
        "job_id": os.environ.get("PBS_JOBID"), "snapshot": str(args.snapshot),
        "snapshot_manifest_sha256": snapshot_hash, "upstream_revision": manifest["revision"],
        "reference": reference_info, "seed": SEED, "epochs": epochs, "smoke": args.smoke,
        "device": torch.cuda.get_device_name(device) if device.type == "cuda" else "cpu",
        "python": platform.python_version(), "cuda": torch.version.cuda,
        "software": {name: importlib.metadata.version(name)
                     for name in ("torch", "numpy", "pandas", "scikit-learn", "scipy")},
        "modalities_by_variant": MODALITIES, "per_gene_widths": manifest["widths"],
        "encoder_sizes": [256, 128, 64], "parameter_counts": {},
        "test_threshold": 0.5,
        "training": "experiment.train_fold; per-column scaling on the training fold only",
        "implementation_sha256": {name: checksum(Path(__file__).with_name(name))
                                  for name in ("modality_fusion.py", "experiment.py", "prepare.py")},
    }
    run_path = args.output / "run_manifest.json"
    run_path.write_text(json.dumps(run, indent=2) + "\n")
    for variant in VARIANTS:
        matrix = pair_matrix(args.snapshot, pairs, variant)
        widths = [manifest["widths"][group] for group in MODALITIES[variant]]
        for method in METHODS:
            model_class = partial(FusionMLP, widths=widths, method=method)
            model = model_class(matrix.shape[1], run["encoder_sizes"], 1, dropout=0.5)
            params = sum(parameter.numel() for parameter in model.parameters())
            run["parameter_counts"].setdefault(method, {})[variant] = params
            del model
            for fold in range(1, 6):
                train_fold(model_class, matrix, pairs, fold,
                           args.output / method / variant / f"fold_{fold}", device, epochs)
        del matrix

    for method in METHODS:
        fold_metrics[method] = collect_fold_metrics(args.output / method, pairs)
    write_comparison(args.output, fold_metrics)
    run["seconds"] = time.monotonic() - started
    run_path.write_text(json.dumps(run, indent=2) + "\n")


if __name__ == "__main__":
    main()
