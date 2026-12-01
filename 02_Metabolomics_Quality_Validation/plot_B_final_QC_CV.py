"""Panel B: QC-CV cumulative distributions in the final retained matrix."""

import numpy as np
import pandas as pd
from common import MODES, QC, arguments, axis, ecdf, load, save


def main():
    args = arguments(__doc__)
    _, final, _, _ = load(args)
    fig, ax = axis()
    rows = []
    all_cv = []
    summary = {
        "panel": "B",
        "note": "QC-CV recalculated from the supplier-delivered final matrix",
        "reference_threshold_percent": 50,
        "standard_deviation": "sample standard deviation (ddof=1)",
    }

    for mode, label, color in MODES:
        q = final.loc[mode, QC].astype(float)
        if not np.isfinite(q.to_numpy(dtype=float)).all():
            raise ValueError(f"Invalid final QC peak areas detected for {mode}")
        means = q.mean(axis=1)
        if (means <= 0).any():
            raise ValueError(f"Zero or negative mean QC peak area detected for {mode}")

        cv = q.std(axis=1, ddof=1) / means * 100
        if not np.isfinite(cv.to_numpy(dtype=float)).all():
            raise ValueError(f"Non-finite final QC-CV values detected for {mode}")

        x, y = ecdf(cv)
        ax.step(x, y, where="post", lw=2, color=color, label=f"{label} (n={len(cv):,})")
        rows.extend((mode, feature_id, value) for feature_id, value in cv.items())
        below_50 = int((cv < 50).sum())
        at_or_above_50 = int((cv >= 50).sum())
        all_cv.extend(cv.to_numpy(dtype=float).tolist())
        summary[mode] = {
            "features": int(len(cv)),
            "median_QC_CV_percent": float(cv.median()),
            "maximum_QC_CV_percent": float(cv.max()),
            "features_below_50_percent": below_50,
            "features_at_or_above_50_percent": at_or_above_50,
            "all_features_below_50_percent": bool(at_or_above_50 == 0),
        }

    for threshold in (20, 30, 50):
        ax.axvline(threshold, color="#8A9197", ls="--", lw=0.8)

    maximum_cv = max(all_cv)
    x_max = max(50.0, float(np.ceil(maximum_cv / 10.0) * 10.0))
    total_at_or_above_50 = sum(
        value["features_at_or_above_50_percent"]
        for key, value in summary.items() if isinstance(value, dict)
    )
    if total_at_or_above_50 == 0:
        annotation = "All retained features: QC-CV <50%"
    else:
        annotation = f"{total_at_or_above_50:,} retained features have QC-CV >=50%"

    ax.set(title="QC-CV in the final retained matrix",
           xlabel="Final-matrix QC-CV (%)", ylabel="Cumulative proportion (%)",
           xlim=(0, x_max), ylim=(0, 102))
    ax.text(0.04, 0.96, annotation, transform=ax.transAxes, va="top", fontsize=8)
    ax.legend(frameon=False, loc="lower right")
    table = pd.DataFrame(rows, columns=["Mode", "Index", "QC_CV_percent"])
    save(fig, args.output, "B_final_QC_CV", table, summary)


if __name__ == "__main__":
    main()
