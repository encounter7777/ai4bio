"""Compare matched structure ablations at 128 PCA sequence dimensions."""
import argparse
import importlib.metadata
import json
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np
import torch
from sklearn.decomposition import PCA

from experiment import MAX_EPOCHS, SEED, compare, load_snapshot, train_fold
from prepare import checksum

N_COMPONENTS = 128
# Data and splits used by the original 1,024-dimensional experiment.
REFERENCE_SNAPSHOT = "7a98b193c97b3c557882958caefcbb2af3fd8c4b0e7dcd5934bd51f2731c34f7"


def fold_inputs(features, endpoints, assignments, fold, pca_file):
    train = (assignments != 0) & (assignments != fold)
    train_genes = np.unique(endpoints[train])
    pca = PCA(n_components=N_COMPONENTS, svd_solver="randomized", random_state=SEED)
    pca.fit(features["sequence"][train_genes])
    sequence = pca.transform(features["sequence"])
    np.savez(pca_file, mean=pca.mean_, components=pca.components_,
             explained_variance_ratio=pca.explained_variance_ratio_,
             training_genes=features["genes"][train_genes])

    structure, ppi = features["structure"], features["ppi"]
    left, right = endpoints.T
    ablated = np.concatenate((sequence[left], ppi[left], sequence[right], ppi[right]), axis=1)
    middle = N_COMPONENTS + ppi.shape[1]
    full = np.concatenate((structure[left], ablated[:, :middle],
                           structure[right], ablated[:, middle:]), axis=1)
    return full, ablated


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, default=Path("../data/processed/struct2sl"))
    parser.add_argument("--upstream", type=Path, default=Path("environment/upstream"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--reference", type=Path, help="Results directory of a matching baseline run.")
    parser.add_argument("--device", choices=("cuda", "cpu"), default="cuda")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()

    started = time.monotonic()
    snapshot_hash = checksum(args.snapshot / "data_manifest.json")
    reference = None
    if args.reference is not None:
        reference = json.loads((args.reference / "run_manifest.json").read_text())
        if (reference["snapshot_manifest_sha256"] != snapshot_hash
                or reference.get("sequence") is not None
                or reference["smoke"] != args.smoke):
            raise ValueError("Use a baseline run with the same snapshot and training stage.")
    elif snapshot_hash != REFERENCE_SNAPSHOT:
        raise ValueError("Use the unchanged data snapshot from job 11589396.node1.")
    manifest, pairs = load_snapshot(args.snapshot)
    if checksum(args.upstream / "Struct2SL.py") != manifest["upstream_script_sha256"]:
        raise ValueError("Upstream model source differs from the snapshot.")
    sys.path.insert(0, str(args.upstream.resolve()))
    from Struct2SL import MLP

    os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", "1")))
    torch.use_deterministic_algorithms(True)
    device = torch.device(args.device)
    if device.type == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA is unavailable inside the container.")
    epochs = 1 if args.smoke else MAX_EPOCHS
    args.output.mkdir(parents=True)
    pca_dir = args.output / "sequence_pca"
    pca_dir.mkdir()
    run = {
        "reference_job_id": reference.get("job_id") if reference is not None else "11589396.node1",
        "job_id": os.environ.get("PBS_JOBID"),
        "snapshot": str(args.snapshot),
        "snapshot_manifest_sha256": snapshot_hash,
        "upstream_revision": manifest["revision"],
        "seed": SEED,
        "epochs": epochs,
        "smoke": args.smoke,
        "sequence": {
            "method": "PCA on the released sequence features",
            "input_dimensions": 1024,
            "output_dimensions": N_COMPONENTS,
            "fit_samples": "distinct endpoint genes in each training fold",
            "solver": "randomized",
            "whiten": False,
        },
        "input_dimensions": {"full": 768, "no_structure": 512},
        "training": "experiment.train_fold, including fold-specific StandardScaler",
        "test_protocol": "original shared outer test set; matched model variants per fold",
        "device": torch.cuda.get_device_name(device) if device.type == "cuda" else "cpu",
        "cuda": torch.version.cuda,
        "python": platform.python_version(),
        "software": {name: importlib.metadata.version(name)
                     for name in ("torch", "numpy", "pandas", "scikit-learn", "scipy")},
        "implementation_sha256": {
            name: checksum(Path(__file__).with_name(name))
            for name in ("sequence_pca.py", "experiment.py", "prepare.py")
        },
    }
    run_path = args.output / "run_manifest.json"
    run_path.write_text(json.dumps(run, indent=2) + "\n")
    with np.load(args.snapshot / "gene_features.npz") as source:
        features = dict(source)
    if {name: features[name].shape[1] for name in manifest["widths"]} != {
        "sequence": 1024, "structure": 128, "ppi": 128
    }:
        raise ValueError("Unexpected original feature dimensions.")
    pair_genes = pairs[["gene_a", "gene_b"]].to_numpy()
    gene_names = features["genes"]
    genes = np.searchsorted(gene_names, pair_genes)
    if np.any(genes == len(gene_names)) or not np.array_equal(gene_names[genes], pair_genes):
        raise ValueError("Pair endpoints do not match the feature table.")
    assignments = pairs.validation_fold.to_numpy()
    for fold in range(1, 6):
        matrices = fold_inputs(features, genes, assignments, fold, pca_dir / f"fold_{fold}.npz")
        for variant, matrix in zip(("full", "no_structure"), matrices):
            train_fold(MLP, matrix, pairs, fold, args.output / variant / f"fold_{fold}", device, epochs)
    compare(args.output, pairs)
    run["seconds"] = time.monotonic() - started
    run_path.write_text(json.dumps(run, indent=2) + "\n")


if __name__ == "__main__":
    main()
