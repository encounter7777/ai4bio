"""Compare gene-order sensitivity in the concatenation baseline and the fusion models."""
import argparse
import json
import os
import sys
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from bonus_imbalance import predict_added as predict_checkpoint
from experiment import MODALITIES, VARIANTS, load_snapshot, pair_matrix
from modality_fusion import METHODS, FusionMLP
from prepare import checksum

ATOL = 1e-6
THRESHOLD = 0.5


def load_concat_baseline(directory, upstream, snapshot_manifest, fusion_run):
    manifest_path = directory / "run_manifest.json"
    baseline = json.loads(manifest_path.read_text())
    digest = checksum(manifest_path)
    match_fields = ("snapshot_manifest_sha256", "upstream_revision", "smoke", "epochs", "seed")
    if ("seconds" not in baseline or baseline.get("sequence") is not None
            or baseline.get("hidden_sizes") != [256, 128, 64]
            or any(baseline.get(key) != fusion_run[key] for key in match_fields)):
        raise ValueError("Use a completed original concatenation run with the same snapshot, stage, and seed.")
    recorded = fusion_run.get("reference")
    if recorded is not None and digest != recorded["run_manifest_sha256"]:
        raise ValueError("The baseline does not match the reference recorded by the fusion run.")
    if checksum(upstream / "Struct2SL.py") != snapshot_manifest["upstream_script_sha256"]:
        raise ValueError("Upstream MLP source differs from the snapshot.")
    sys.path.insert(0, str(upstream.resolve()))
    from Struct2SL import MLP

    return MLP, {"results": str(directory), "job_id": baseline.get("job_id"), "run_manifest_sha256": digest}


def evaluate_fold(model_class, directory, test, matrix_ab, matrix_ba, device, destination):
    archived = pd.read_csv(directory / "test_predictions.csv", keep_default_na=False).set_index("pair_id")
    if not archived[test.columns].equals(test):
        raise ValueError(f"Archived test rows do not match the snapshot: {directory}")
    if not archived.probability.between(0, 1).all():
        raise ValueError(f"Invalid archived probabilities: {directory}")

    ab = np.asarray(predict_checkpoint(model_class, directory, matrix_ab, device))
    ba = np.asarray(predict_checkpoint(model_class, directory, matrix_ba, device))
    if not (np.isfinite(ab).all() and np.isfinite(ba).all()):
        raise ValueError(f"Non-finite replayed probabilities: {directory}")
    difference = np.abs(ab - ba)
    flips = (ab >= THRESHOLD) != (ba >= THRESHOLD)
    over_atol = difference > ATOL

    destination.parent.mkdir(parents=True, exist_ok=True)
    test.assign(probability_ab=ab, probability_ba=ba, abs_probability_diff=difference,
                class_flipped=flips).to_csv(destination)
    return {
        "n_pairs": len(test), "mean_abs_diff": difference.mean(), "max_abs_diff": difference.max(),
        "n_over_atol": int(over_atol.sum()), "fraction_over_atol": over_atol.mean(),
        "n_flips": int(flips.sum()), "flip_rate": flips.mean(),
        "max_abs_diff_vs_saved_ab": np.max(np.abs(ab - archived.probability.to_numpy())),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, default=Path("../data/processed/struct2sl"))
    parser.add_argument("--results", type=Path, required=True, help="Completed modality_fusion.py results directory.")
    parser.add_argument("--baseline", type=Path, help="Concatenation results; defaults to the fusion run's reference.")
    parser.add_argument("--upstream", type=Path, default=Path("environment/upstream"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--device", choices=("cuda", "cpu"), default="cuda")
    args = parser.parse_args()

    manifest, pairs = load_snapshot(args.snapshot)
    snapshot_digest = checksum(args.snapshot / "data_manifest.json")
    reference_path = args.results / "run_manifest.json"
    reference = json.loads(reference_path.read_text())
    if reference.get("snapshot_manifest_sha256") != snapshot_digest:
        raise ValueError("The fusion results were trained on a different snapshot.")
    if "seconds" not in reference or set(reference.get("parameter_counts", {})) != set(METHODS):
        raise ValueError("Use a completed modality fusion run.")

    baseline = args.baseline
    if baseline is None and reference.get("reference") is not None:
        baseline = Path(reference["reference"]["results"])
    if baseline is None and not reference["smoke"]:
        raise ValueError("Specify --baseline for a formal fusion run without a recorded concatenation reference.")
    sources = {}
    concat_model = baseline_info = None
    if baseline is not None:
        concat_model, baseline_info = load_concat_baseline(baseline, args.upstream, manifest, reference)
        sources["concat"] = baseline
    sources.update({method: args.results / method for method in METHODS})

    test = pairs.loc[pairs.validation_fold == 0, ["gene_a", "gene_b", "label"]]
    if test.empty or not test.gene_a.lt(test.gene_b).all():
        raise ValueError("The outer test set must contain canonical gene pairs.")
    # Keep the canonical pair ID and row order while exchanging raw feature lookups.
    swapped = test.rename(columns={"gene_a": "gene_b", "gene_b": "gene_a"})

    os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", "1")))
    torch.use_deterministic_algorithms(True)
    device = torch.device(args.device)
    if device.type == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA is unavailable inside the container.")

    args.output.mkdir(parents=True)
    rows = []
    for variant in VARIANTS:
        matrix_ab = pair_matrix(args.snapshot, test, variant)
        matrix_ba = pair_matrix(args.snapshot, swapped, variant)
        widths = [manifest["widths"][group] for group in MODALITIES[variant]]
        for method, source in sources.items():
            model_class = concat_model if method == "concat" else partial(FusionMLP, widths=widths, method=method)
            for fold in range(1, 6):
                relative = Path(variant) / f"fold_{fold}"
                destination = args.output / "predictions" / method / relative.with_suffix(".csv.gz")
                metrics = evaluate_fold(model_class, source / relative, test, matrix_ab, matrix_ba,
                                        device, destination)
                rows.append({"fusion": method, "variant": variant, "fold": fold, **metrics})
                print(f"{method}/{relative}: {metrics['n_over_atol']}/{len(test)} pairs exceed {ATOL:g}; "
                      f"{metrics['n_flips']} class flips", flush=True)

    folds = pd.DataFrame(rows)
    summary = folds.groupby(["fusion", "variant"], as_index=False).agg(
        folds=("fold", "size"), n_pairs_per_fold=("n_pairs", "first"),
        mean_abs_diff=("mean_abs_diff", "mean"), max_abs_diff=("max_abs_diff", "max"),
        fraction_over_atol=("fraction_over_atol", "mean"), flip_rate=("flip_rate", "mean"),
        max_abs_diff_vs_saved_ab=("max_abs_diff_vs_saved_ab", "max"),
    )
    run = {
        "job_id": os.environ.get("PBS_JOBID"), "source_results": str(args.results),
        "source_job_id": reference.get("job_id"), "source_smoke": reference["smoke"],
        "source_manifest_sha256": checksum(reference_path),
        "concat_reference": baseline_info,
        "snapshot_manifest_sha256": snapshot_digest, "test_pairs": len(test),
        "absolute_tolerance": ATOL, "classification_threshold": THRESHOLD,
        "protocol": "swap raw endpoint features before applying the saved fold scaler; evaluate both orders",
        "device": torch.cuda.get_device_name(device) if device.type == "cuda" else "cpu",
        "torch": torch.__version__, "cuda": torch.version.cuda,
        "implementation_sha256": {name: checksum(Path(__file__).with_name(name)) for name in (
            "verify_pair_symmetry.py", "modality_fusion.py", "experiment.py", "bonus_imbalance.py",
        )},
    }
    (args.output / "run_manifest.json").write_text(json.dumps(run, indent=2) + "\n")
    folds.to_csv(args.output / "fold_metrics.csv", index=False)
    summary.to_csv(args.output / "summary.csv", index=False)


if __name__ == "__main__":
    main()
