"""Panel A: QC-CV before supplier imputation and QC-SVR correction."""

import numpy as np
import pandas as pd
from common import MODES, QC, arguments, axis, ecdf, load, save


def main():
    args = arguments(__doc__)
    raw, _, _, _ = load(args)
    fig, ax = axis()
    rows = []
    summary = {
        "panel": "A",
        "population": "features positive in all seven raw QC columns",
        "standard_deviation": "sample standard deviation (ddof=1)",
    }

    for mode, label, color in MODES:
        q = raw.loc[mode, QC]
        q = q.loc[q.gt(0).all(axis=1)]
        if q.empty:
            raise ValueError(f"No features have positive values in all seven raw QC injections for {mode}")

        cv = q.std(axis=1, ddof=1) / q.mean(axis=1) * 100
        if not np.isfinite(cv.to_numpy(dtype=float)).all():
            raise ValueError(f"Non-finite QC-CV values detected for {mode}")

        x, y = ecdf(cv)
        ax.step(x, y, where="post", lw=2, color=color, label=f"{label} (n={len(cv):,})")
        rows.extend((mode, feature_id, value) for feature_id, value in cv.items())
        summary[mode] = {
            "eligible_features": int(len(cv)),
            "median_QC_CV_percent": float(cv.median()),
        }

    for threshold in (20, 30, 50):
        ax.axvline(threshold, color="#8A9197", ls="--", lw=0.8)
    ax.set(title="QC-CV before imputation and QC-SVR correction",
           xlabel="Pre-processing QC-CV (%)", ylabel="Cumulative proportion (%)",
           xlim=(0, 100), ylim=(0, 102))
    ax.legend(frameon=False, loc="lower right")
    table = pd.DataFrame(rows, columns=["Mode", "Index", "QC_CV_percent"])
    save(fig, args.output, "A_preprocessing_QC_CV", table, summary)


if __name__ == "__main__":
    main()
