"""Shared input validation and plotting conventions for four metabolomics QC panels."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

QC = [f"QC{i:02d}" for i in range(1, 8)]
MODES = (
    ("T3_positive", "Positive-ion", "#287C8E"),
    ("T3_negative", "Negative-ion", "#D88A3D"),
)
EXPECTED_RAW = {"T3_positive": 3926, "T3_negative": 1521}
EXPECTED_FINAL = {"T3_positive": 3597, "T3_negative": 1231}

plt.rcParams.update({
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "font.family": "DejaVu Sans",
    "savefig.facecolor": "white",
})


def arguments(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--data-root", type=Path, required=True,
                        help="Directory containing the three input Excel files")
    parser.add_argument("--output", type=Path, required=True,
                        help="New or empty output directory")
    args = parser.parse_args()

    for name in ("all_sample_data_raw.xlsx", "all_sample_data.xlsx", "sample_info.xlsx"):
        path = args.data_root / name
        if not path.is_file():
            parser.error(f"Missing input: {path}")

    if args.output.exists() and (not args.output.is_dir() or any(args.output.iterdir())):
        parser.error("Output path must be a new or empty directory; existing results will not be overwritten")
    args.output.mkdir(parents=True, exist_ok=True)
    return args


def _read_matrix(path, label):
    frame = pd.read_excel(path)
    frame.columns = frame.columns.astype(str).str.strip()
    if not frame.columns.is_unique:
        raise ValueError(f"Duplicate column names in {label} matrix")

    missing_ids = {"Mode", "Index"} - set(frame.columns)
    if missing_ids:
        raise ValueError(f"Missing identifier columns in {label} matrix: {sorted(missing_ids)}")

    for column in ("Mode", "Index"):
        if frame[column].isna().any():
            raise ValueError(f"Missing {column} identifiers in {label} matrix")
        frame[column] = frame[column].astype(str).str.strip()
        if frame[column].eq("").any():
            raise ValueError(f"Empty {column} identifiers in {label} matrix")
    return frame.set_index(["Mode", "Index"])


def _validate_matrix(matrix, label, required_samples, expected_counts, allow_missing):
    if not matrix.columns.is_unique:
        raise ValueError(f"Duplicate sample column names in {label} matrix")

    missing = set(required_samples) - set(matrix.columns)
    if missing:
        raise ValueError(f"Missing columns in {label} matrix: {sorted(missing)}")

    if matrix.index.has_duplicates:
        raise ValueError(f"Duplicate Mode/Index feature identifiers in {label} matrix")

    observed_counts = matrix.index.get_level_values("Mode").value_counts().to_dict()
    if observed_counts != expected_counts:
        raise ValueError(f"Unexpected {label} feature counts: {observed_counts}; expected {expected_counts}")

    matrix = matrix.loc[:, required_samples].copy()
    for sample in required_samples:
        original = matrix[sample]
        numeric = pd.to_numeric(original, errors="coerce")
        invalid_text = original.notna() & numeric.isna()
        if invalid_text.any():
            examples = original.loc[invalid_text].astype(str).head(3).tolist()
            raise ValueError(f"Non-numeric peak-area values in {label} matrix, sample {sample}: {examples}")
        matrix[sample] = numeric

    values = matrix.to_numpy(dtype=float)
    if np.isinf(values).any():
        raise ValueError(f"Infinite peak-area values in {label} matrix")
    finite_values = values[np.isfinite(values)]
    if (finite_values < 0).any():
        raise ValueError(f"Negative peak-area values in {label} matrix")
    if not allow_missing and np.isnan(values).any():
        raise ValueError("Missing values detected in final matrix; the final matrix is expected to be complete after supplier preprocessing and imputation")
    return matrix


def load(args):
    raw = _read_matrix(args.data_root / "all_sample_data_raw.xlsx", "raw")
    final = _read_matrix(args.data_root / "all_sample_data.xlsx", "final")

    info = pd.read_excel(args.data_root / "sample_info.xlsx")
    info.columns = info.columns.astype(str).str.strip()
    if not info.columns.is_unique:
        raise ValueError("Duplicate column names in sample_info.xlsx")
    if "Sample" not in info.columns:
        raise ValueError("sample_info.xlsx must contain a 'Sample' column")
    if info["Sample"].isna().any():
        raise ValueError("Missing sample IDs in sample_info.xlsx")

    study = info["Sample"].astype(str).str.strip().tolist()
    if any(sample == "" for sample in study):
        raise ValueError("Empty sample IDs in sample_info.xlsx")
    if len(study) != 71 or len(set(study)) != 71:
        raise ValueError(f"Expected 71 unique study samples; found {len(study)}")
    if set(study) & set(QC):
        raise ValueError("Study sample IDs overlap with QC IDs")

    required_samples = study + QC
    raw = _validate_matrix(raw, "raw", required_samples, EXPECTED_RAW, allow_missing=True)
    final = _validate_matrix(final, "final", required_samples, EXPECTED_FINAL, allow_missing=False)

    mapping = pd.DataFrame({"Sample": study})
    return raw, final, mapping, study


def ecdf(values):
    values = np.asarray(values, dtype=float)
    x = np.sort(values[np.isfinite(values)])
    if x.size == 0:
        return x, x.copy()
    return x, np.arange(1, len(x) + 1) / len(x) * 100


def axis():
    fig, ax = plt.subplots(figsize=(6.4, 4.8), layout="constrained")
    ax.grid(axis="y", color="#D9DEE3", lw=0.65, alpha=0.65)
    ax.set_axisbelow(True)
    return fig, ax


def save(fig, out, stem, table, summary):
    for ext in ("svg", "pdf", "png"):
        fig.savefig(out / f"{stem}.{ext}", dpi=350)
    plt.close(fig)
    table.to_csv(out / f"{stem}.csv", index=False, encoding="utf-8-sig")
    (out / f"{stem}.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))
