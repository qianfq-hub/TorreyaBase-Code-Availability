"""Panel C: robust D-ratio (QC MAD / study-sample MAD) of the final matrix."""

import numpy as np
import pandas as pd
from common import MODES, QC, arguments, axis, ecdf, load, save


def main():
    args = arguments(__doc__)
    _, final, _, study = load(args)
    values = np.log2(final[study + QC].to_numpy(float) + 1)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Final log2 matrix contains invalid values")
    n = len(study)
    bio = values[:, :n]
    qc = values[:, n:]
    bio_mad = np.median(np.abs(bio - np.median(bio, axis=1)[:, None]), axis=1)
    qc_mad = np.median(np.abs(qc - np.median(qc, axis=1)[:, None]), axis=1)
    ratio = np.divide(qc_mad, bio_mad, out=np.full_like(qc_mad, np.nan), where=bio_mad > 0) * 100
    table = pd.DataFrame({"Mode": final.index.get_level_values("Mode"),
                          "Index": final.index.get_level_values("Index"),
                          "study_MAD_log2": bio_mad, "QC_MAD_log2": qc_mad,
                          "robust_D_ratio_percent": ratio})
    fig, ax = axis()
    summary = {"panel": "C", "formula": "MAD(QC) / MAD(study) * 100 on log2(area+1)"}
    for mode, label, color in MODES:
        selected = table.loc[table.Mode == mode, "robust_D_ratio_percent"].to_numpy(float)
        finite = selected[np.isfinite(selected)]
        x, y = ecdf(finite)
        ax.step(x, y, where="post", lw=2, color=color, label=f"{label} (n={len(finite):,})")
        summary[mode] = {"calculable_features": len(finite),
                         "study_MAD_zero": int((~np.isfinite(selected)).sum()),
                         "below_50_percent_among_calculable": float((finite < 50).mean() * 100)}
    ax.axvline(50, color="#747B82", ls="--", lw=1)
    ax.set(title="Robust D-ratio in the final retained matrix",
           xlabel="MAD(QC) / MAD(study samples) (%)", ylabel="Cumulative proportion (%)",
           xlim=(0, 100), ylim=(0, 102))
    ax.legend(frameon=False, loc="lower right")
    save(fig, args.output, "C_robust_D_ratio", table, summary)


if __name__ == "__main__":
    main()
