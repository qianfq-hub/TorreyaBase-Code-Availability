"""Shared input checks and plotting conventions. No project-specific paths."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ORDER = ["TG_DEV_MICROSPORE", "TG_DEV_MEGASPORE", "TG_DEV_SEED_KERNEL",
         "TG_TISSUE_PANEL", "TG_PHENO_YELLOW_GREEN", "TG_TREAT_ETHYLENE",
         "TG_TREAT_N_GR24", "TG_STRESS_DROUGHT", "TG_COMP_TAXACEAE"]
TITLES = ["Male cone / pollen", "Female cone development", "Seed kernel development",
          "Tissue panel", "Yellow / green leaves", "Ethylene treatment",
          "Nitrogen / GR24", "Drought", "Comparative-study samples"]
LABEL = dict(zip(ORDER, TITLES))
COLORS = dict(zip(ORDER, ["#307AA1", "#B87942", "#4B8D73", "#8C71A8",
                          "#BD667E", "#469BA3", "#9B8050", "#7D9044", "#7B818A"]))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"})

def inputs(tpm_path, metadata_path):
    tpm = pd.read_csv(tpm_path, index_col=0)
    meta = pd.read_csv(metadata_path, sep="\t").set_index("expression_column")
    if not tpm.index.is_unique or not tpm.columns.is_unique:
        raise ValueError("Duplicate gene or sample IDs")
    if set(tpm.columns) != set(meta.index):
        raise ValueError("Expression and metadata samples do not match")
    meta = meta.loc[tpm.columns]
    if meta.dataset_id.isna().any() or not set(meta.dataset_id).issubset(ORDER):
        raise ValueError("Unknown/missing dataset_id")
    if not np.isfinite(tpm.to_numpy()).all() or (tpm.to_numpy() < 0).any():
        raise ValueError("TPM values must be finite and nonnegative")
    return tpm, meta

def study_log(tpm, meta, code):
    samples = meta.index[meta.dataset_id == code].tolist()
    sub = tpm.loc[:, samples]
    keep = (sub >= 1).sum(axis=1) >= 2
    return samples, np.log2(sub.loc[keep].to_numpy() + 1)

def pca(log):
    variance = np.var(log, axis=1)
    ix = np.argsort(variance, kind="stable")[::-1]
    ix = ix[variance[ix] > 0][:2000]
    x = log[ix].T
    x -= x.mean(axis=0)
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    return u[:, :2] * s[:2], s[:2]**2 / np.sum(s**2) * 100, len(ix)

def save(fig, output_dir, stem):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(output_dir / f"{stem}.{ext}", dpi=400 if ext == "png" else None,
                    bbox_inches="tight", pad_inches=.12)
    plt.close(fig)
