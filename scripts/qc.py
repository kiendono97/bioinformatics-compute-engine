#!/usr/bin/env python3
"""QC of raw count matrices. QC transforms are not used for differential testing."""
import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.linalg import svd


def load_counts(path):
    path = Path(path)
    if not path.is_file() or path.stat().st_size > 100 * 1024**2:
        raise ValueError("Input must exist and be <=100 MiB")
    sep = "," if path.suffix == ".csv" else "\t"
    with path.open(newline="") as stream:
        header = next(csv.reader(stream, delimiter=sep))
    if len(header) != len(set(header)) or any(not x.strip() for x in header):
        raise ValueError("Duplicate or empty column IDs")
    d = pd.read_csv(path, sep=sep, index_col=0)
    if not 4 <= d.shape[1] <= 100 or not 2 <= d.shape[0] <= 60000 or d.size > 5_000_000:
        raise ValueError("Expected 2..60000 features, 4..100 samples, <=5M cells")
    if d.index.has_duplicates or d.index.isna().any() or any(not str(x).strip() for x in d.index):
        raise ValueError("Invalid feature IDs")
    x = d.to_numpy(dtype=float)
    if not np.isfinite(x).all() or (x < 0).any() or (x != np.floor(x)).any():
        raise ValueError("Use finite nonnegative raw integer counts")
    if (x.sum(axis=0) == 0).any():
        raise ValueError("Empty library")
    return d


def run_qc(matrix, out):
    d = load_counts(matrix)
    x = d.to_numpy(dtype=float)
    lib = x.sum(axis=0)
    z = np.log2(x / lib * 1e6 + 1)
    z = z[z.var(axis=1) > 0]
    if len(z) < 2 or (z.std(axis=0) == 0).any():
        raise ValueError("QC requires variable expression")
    centered = z.T - z.T.mean(axis=0)
    u, s, _ = svd(centered, full_matrices=False)
    pcs = u[:, :2] * s[:2]
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"sample": d.columns, "library_size": lib,
                  "detected_features": (x > 0).sum(axis=0),
                  "low_library_review": lib < np.median(lib) * 0.2}).to_csv(out / "library_qc.tsv", sep="\t", index=False)
    pd.DataFrame(pcs, index=d.columns, columns=["PC1", "PC2"]).rename_axis("sample").to_csv(out / "pca.tsv", sep="\t")
    pd.DataFrame(np.corrcoef(z.T), index=d.columns, columns=d.columns).rename_axis("sample").to_csv(out / "correlation.tsv", sep="\t")
    report = {"input_sha256": hashlib.sha256(Path(matrix).read_bytes()).hexdigest(),
              "features": len(d), "samples": len(d.columns),
              "transform": "log2(CPM+1), unscaled PCA on variable features",
              "explained_variance_ratio": (s[:2]**2 / (s**2).sum()).tolist(),
              "python": platform.python_version(), "numpy": np.__version__,
              "pandas": pd.__version__, "scipy": scipy.__version__,
              "note": "Review flags manually; no samples are automatically removed."}
    (out / "qc.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    run_qc(args.matrix, args.out)
