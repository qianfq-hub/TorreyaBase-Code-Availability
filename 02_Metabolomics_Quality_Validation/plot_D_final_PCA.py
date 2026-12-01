"""Panel D: PCA of all final positive/negative features across 71 study + 7 QC."""

import numpy as np
import pandas as pd
from common import QC, arguments, axis, load, save


def main():
    args = arguments(__doc__)
    _, final, mapping, study = load(args)
    x = np.log2(final[study + QC].to_numpy(dtype=float).T + 1)
    if not np.isfinite(x).all():
        raise ValueError("Final log2 matrix contains invalid values")

    # Population standard deviation (ddof=0), matching StandardScaler.
    sd = x.std(axis=0, ddof=0)
    valid = sd > 0
    if int(valid.sum()) < 2:
        raise ValueError("Fewer than two variable features remain for PCA")

    z = (x[:, valid] - x[:, valid].mean(axis=0)) / sd[valid]
    u, singular_values, _ = np.linalg.svd(z, full_matrices=False)
    if singular_values.size < 2:
        raise ValueError("PCA produced fewer than two principal components")

    scores = u[:, :2] * singular_values[:2]
    explained = 100 * singular_values**2 / np.sum(singular_values**2)
    n = len(study)
    fig, ax = axis()
    ax.scatter(scores[:n, 0], scores[:n, 1], s=30, color="#6E86A6", alpha=0.7,
               edgecolor="white", lw=0.45, label=f"Study samples (n={n})")
    ax.scatter(scores[n:, 0], scores[n:, 1], s=58, color="#D34E4E", marker="D",
               edgecolor="white", lw=0.65, label="Pooled QC (n=7)", zorder=4)
    ax.axhline(0, color="#C8CED4", lw=0.7)
    ax.axvline(0, color="#C8CED4", lw=0.7)
    ax.set(title="PCA of the final retained matrix",
           xlabel=f"PC1 ({explained[0]:.2f}%)", ylabel=f"PC2 ({explained[1]:.2f}%)")
    ax.text(0.03, 0.96, f"PC1 + PC2 = {explained[:2].sum():.2f}% of total variance",
            transform=ax.transAxes, va="top", fontsize=8)
    ax.legend(frameon=False, loc="best", fontsize=8)

    table = pd.DataFrame({
        "Original_ID": study + QC,
        "Display_ID": mapping["Sample"].tolist() + QC,
        "Type": ["Study"] * n + ["QC"] * len(QC),
        "PC1": scores[:, 0],
        "PC2": scores[:, 1],
    })
    summary = {
        "panel": "D",
        "PC1_percent": float(explained[0]),
        "PC2_percent": float(explained[1]),
        "features_used": int(valid.sum()),
        "method": "log2(area+1), feature mean-centering, unit-variance scaling using population SD (ddof=0), SVD",
    }
    save(fig, args.output, "D_final_PCA", table, summary)


if __name__ == "__main__":
    main()
