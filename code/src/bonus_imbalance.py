"""Evaluate archived Struct2SL checkpoints on a shared 1:10 test set."""
import argparse
import json
import math
import os
import random
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.preprocessing import StandardScaler

from experiment import BATCH_SIZE, VARIANTS, compare, load_snapshot, pair_matrix
from prepare import RAW, checksum, read_pairs

NEGATIVES_PER_POSITIVE = 10
SAMPLING_SEED = 2026
REFERENCE_RESULTS = Path("outputs/train/11589396.node1/results")
PAIR_COLUMNS = ["gene_a", "gene_b", "label", "source"]


def build_test_set(pairs, genes, raw):
    """Preserve the original test rows and sample only unseen unordered pairs."""
    original_test = pairs.loc[pairs.validation_fold == 0, PAIR_COLUMNS]
    positives = int(original_test.label.sum())
    original_negatives = len(original_test) - positives
    needed = NEGATIVES_PER_POSITIVE * positives - original_negatives

    known_sl, _ = read_pairs(raw / "Human_SL.csv", ",")
    known_non_sl, _ = read_pairs(raw / "Human_nonSL.csv", ",")
    old_pairs = set(pairs[["gene_a", "gene_b"]].itertuples(index=False, name=None))
    eligible_genes = set(genes)
    excluded = {
        pair for pair in known_sl | known_non_sl | old_pairs
        if pair[0] in eligible_genes and pair[1] in eligible_genes
    }
    pool_size = math.comb(len(genes), 2) - len(excluded)
    if not positives or not 0 <= needed <= pool_size:
        raise ValueError("The eligible pool cannot support the requested test ratio.")

    rng = random.Random(SAMPLING_SEED)
    sampled = set()
    while len(sampled) < needed:
        pair = tuple(sorted(rng.sample(genes, 2)))
        if pair not in excluded:
            sampled.add(pair)
    added = pd.DataFrame(
        [(json.dumps([a, b], separators=(",", ":")), a, b, 0, "bonus_assumed_negative")
         for a, b in sorted(sampled)],
        columns=["pair_id", *PAIR_COLUMNS],
    ).set_index("pair_id")
    test = pd.concat((original_test, added), verify_integrity=True)
    test["validation_fold"] = 0
    return original_test, added, test, pool_size


def inputs_by_fold(snapshot, pairs, added, pca_dir):
    if pca_dir is None:
        for variant in VARIANTS:
            matrix = pair_matrix(snapshot, added, variant)
            for fold in range(1, 6):
                yield variant, fold, matrix
        return

    with np.load(snapshot / "gene_features.npz") as source:
        features = dict(source)
    genes = pd.Index(features["genes"])
    left, right = (genes.get_indexer(added[side]) for side in ("gene_a", "gene_b"))
    if (left < 0).any() or (right < 0).any():
        raise ValueError("An evaluation pair is missing gene features.")
    for fold in range(1, 6):
        train = pairs.loc[~pairs.validation_fold.isin((0, fold)), ["gene_a", "gene_b"]]
        with np.load(pca_dir / f"fold_{fold}.npz") as saved:
            if not np.array_equal(saved["training_genes"], np.unique(train.to_numpy())):
                raise ValueError(f"Saved PCA training genes do not match fold {fold}.")
            mean, components = saved["mean"], saved["components"]
            width = features["sequence"].shape[1]
            if mean.shape != (width,) or components.shape != (128, width):
                raise ValueError(f"Unexpected PCA dimensions for fold {fold}.")
        sequence = (features["sequence"] - mean) @ components.T
        structure, ppi = features["structure"], features["ppi"]
        yield "full", fold, np.concatenate(
            (structure[left], sequence[left], ppi[left],
             structure[right], sequence[right], ppi[right]), axis=1
        )
        yield "no_structure", fold, np.concatenate(
            (sequence[left], ppi[left], sequence[right], ppi[right]), axis=1
        )


def predict_added(model_class, directory, matrix, device):
    checkpoint = torch.load(directory / "checkpoint.pt", map_location="cpu", weights_only=True)
    width = matrix.shape[1]
    if checkpoint["input_size"] != width:
        raise ValueError(f"Feature width does not match checkpoint at {directory}.")
    with np.load(directory / "scaler.npz") as saved:
        scaler = StandardScaler()
        scaler.mean_ = saved["mean"]
        scaler.scale_ = saved["scale"]
        scaler.n_features_in_ = width

    model = model_class(width, [256, 128, 64], 1, dropout=0.5)
    model.sigmoid = torch.nn.Identity()
    model.load_state_dict(checkpoint["state_dict"])
    model.to(device).eval()
    probabilities = []
    with torch.inference_mode():
        for start in range(0, len(matrix), BATCH_SIZE):
            features = scaler.transform(matrix[start:start + BATCH_SIZE])
            logits = model(torch.from_numpy(features).to(device))
            probabilities.extend(logits.sigmoid().flatten().cpu().tolist())
    return probabilities


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, default=Path("../data/processed/struct2sl"))
    parser.add_argument("--raw", type=Path, default=RAW)
    parser.add_argument("--upstream", type=Path, default=Path("environment/upstream"))
    parser.add_argument("--reference", type=Path, default=REFERENCE_RESULTS)
    parser.add_argument("--cohort", type=Path, help="Results directory of the archived 1:10 cohort.")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--device", choices=("cuda", "cpu"), default="cuda")
    args = parser.parse_args()

    started = time.monotonic()
    manifest, pairs = load_snapshot(args.snapshot)
    reference = json.loads((args.reference / "run_manifest.json").read_text())
    snapshot_hash = checksum(args.snapshot / "data_manifest.json")
    if (reference["smoke"] or reference["snapshot_manifest_sha256"] != snapshot_hash
            or reference["upstream_revision"] != manifest["revision"]):
        raise ValueError("Use a formal reference run and its unchanged data snapshot.")
    sequence_config = reference.get("sequence")
    pca_dir = args.reference / "sequence_pca" if sequence_config is not None else None
    if pca_dir is not None and args.cohort is None:
        parser.error("The PCA reference requires the existing 1:10 test set via --cohort.")
    if checksum(args.upstream / "Struct2SL.py") != manifest["upstream_script_sha256"]:
        raise ValueError("Upstream model source differs from the snapshot.")
    for name in ("Human_SL.csv", "Human_nonSL.csv"):
        if checksum(args.raw / name) != manifest["sha256"][name]:
            raise ValueError(f"Raw label file differs from the original snapshot: {name}")
    sys.path.insert(0, str(args.upstream.resolve()))
    from Struct2SL import MLP

    os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", "1")))
    device = torch.device(args.device)
    if device.type == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA is unavailable inside the container.")
    with np.load(args.snapshot / "gene_features.npz") as features:
        genes = features["genes"].tolist()
    original, added, test, pool_size = build_test_set(pairs, genes, args.raw)
    cohort_job_id = None
    if args.cohort is not None:
        cohort = json.loads((args.cohort / "run_manifest.json").read_text())
        cohort_file = args.cohort / "test_pairs.csv"
        if (cohort["snapshot_manifest_sha256"] != snapshot_hash
                or checksum(cohort_file) != cohort["test_pairs_sha256"]):
            raise ValueError("The archived cohort does not match its snapshot or recorded checksum.")
        archived_test = pd.read_csv(cohort_file, keep_default_na=False).set_index("pair_id")
        if not archived_test.equals(test[PAIR_COLUMNS]):
            raise ValueError("The reconstructed test set differs from the archived 1:10 cohort.")
        cohort_job_id = cohort["job_id"]

    args.output.mkdir(parents=True)
    test_file = args.output / "test_pairs.csv"
    test[PAIR_COLUMNS].to_csv(test_file)
    evaluated = sorted(set(test.gene_a) | set(test.gene_b))
    gene_file = args.output / "test_genes.csv"
    pd.DataFrame({"gene": evaluated}).to_csv(gene_file, index=False)

    identity = ["gene_a", "gene_b", "label"]
    for variant, fold, matrix in inputs_by_fold(args.snapshot, pairs, added, pca_dir):
        directory = args.reference / variant / f"fold_{fold}"
        archived = pd.read_csv(directory / "test_predictions.csv",
                               keep_default_na=False).set_index("pair_id")
        if not archived[identity].equals(original[identity]):
            raise ValueError(f"Original test predictions do not match the snapshot: {directory}")
        added_probabilities = predict_added(MLP, directory, matrix, device)
        predictions = pd.concat((archived, added[identity].assign(probability=added_probabilities)))
        destination = args.output / variant / f"fold_{fold}"
        destination.mkdir(parents=True)
        predictions.to_csv(destination / "test_predictions.csv")
        print(f"{variant} fold {fold}: evaluated {len(predictions):,} pairs.", flush=True)

    compare(args.output, test)
    run = {
        "job_id": os.environ.get("PBS_JOBID"),
        "reference_job_id": reference.get("job_id"),
        "reference_results": str(args.reference),
        "cohort_job_id": cohort_job_id,
        "sequence": sequence_config,
        "snapshot_manifest_sha256": snapshot_hash,
        "upstream_revision": manifest["revision"],
        "sampling_seed": SAMPLING_SEED,
        "candidate_rule": "unordered distinct genes with all feature groups; "
                          "exclude both raw label tables and every pair in the original snapshot",
        "eligible_genes": len(genes),
        "eligible_new_negative_pairs": pool_size,
        "test_genes": len(evaluated),
        "test_pairs_by_source": {source: int(n) for source, n in test.source.value_counts().items()},
        "test_positive": int(test.label.sum()),
        "test_negative": int((test.label == 0).sum()),
        "test_positive_fraction": float(test.label.mean()),
        "negatives_per_positive": NEGATIVES_PER_POSITIVE,
        "labels": "new unobserved pairs are assumed negatives",
        "evaluation": "reuse original test predictions; score only the added pairs using "
                      "the original per-fold checkpoints and scalers; F1 threshold 0.5",
        "device": str(device),
        "test_pairs_sha256": checksum(test_file),
        "test_genes_sha256": checksum(gene_file),
        "seconds": time.monotonic() - started,
    }
    (args.output / "run_manifest.json").write_text(json.dumps(run, indent=2) + "\n")


if __name__ == "__main__":
    main()
