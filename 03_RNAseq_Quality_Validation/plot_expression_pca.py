"""Main C/E and the nine Supplementary S2 experiment-level PCA panels."""
import argparse
import numpy as np
import matplotlib.pyplot as plt
from common import ORDER, LABEL, COLORS, inputs, study_log, pca, save

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tpm", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    tpm, meta = inputs(a.tpm, a.metadata)
    detection = (tpm >= 1).sum(axis=0)
    fig, ax = plt.subplots(figsize=(9, 5.8))
    rng = np.random.default_rng(20261012)
    for i, code in enumerate(ORDER):
        vals = detection.loc[meta.index[meta.dataset_id == code]].to_numpy()
        bp = ax.boxplot([vals], positions=[i], vert=False, widths=.47,
                        patch_artist=True, showfliers=False,
                        medianprops={"color": "#273440", "linewidth": 1.6})
        bp["boxes"][0].set(facecolor=COLORS[code], alpha=.2)
        ax.scatter(vals, i + rng.uniform(-.13, .13, len(vals)), s=29,
                   color=COLORS[code], edgecolors="white", linewidths=.4)
    ax.set_yticks(range(9), [f"{LABEL[c]} (n={sum(meta.dataset_id == c)})" for c in ORDER])
    ax.invert_yaxis(); ax.set(xlabel="Detected genes (TPM >=1)",
                              title="Gene expression detection by experiment")
    ax.grid(axis="x", alpha=.18)
    save(fig, a.outdir, "08_geneTPM_detected_genes_ge1_by_experiment")

    global_log = np.log2(tpm.loc[(tpm >= 1).sum(axis=1) >= 2].to_numpy() + 1)
    xy, pct, n = pca(global_log)
    fig, ax = plt.subplots(figsize=(8, 5.8))
    for code in ORDER:
        ix = np.where(meta.dataset_id.to_numpy() == code)[0]
        ax.scatter(xy[ix, 0], xy[ix, 1], c=COLORS[code], s=35,
                   label=f"{LABEL[code]} (n={len(ix)})", edgecolors="white", linewidths=.5)
    ax.set(xlabel=f"PC1 ({pct[0]:.1f}%)", ylabel=f"PC2 ({pct[1]:.1f}%)",
           title="Global gene-TPM PCA: exploratory sample structure")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, fontsize=8)
    ax.axhline(0, color="#DEE3E8", lw=.7); ax.axvline(0, color="#DEE3E8", lw=.7)
    save(fig, a.outdir, "16_geneTPM_global_PCA_by_experiment")
    print(f"GLOBAL samples={len(meta)} genes={n} PC1={pct[0]:.6f} PC2={pct[1]:.6f}")
    for i, code in enumerate(ORDER, 17):
        samples, log = study_log(tpm, meta, code)
        xy, pct, n = pca(log)
        m = meta.loc[samples]
        fig, ax = plt.subplots(figsize=(8.5, 6))
        keys = m.Condition_key.drop_duplicates().tolist()
        cmap = plt.get_cmap("tab20")
        for j, key in enumerate(keys):
            ix = np.where(m.Condition_key.to_numpy() == key)[0]
            label = str(m.iloc[ix[0]].Condition)
            if label == "User-confirmed replicate group": label = "Replicate group"
            ax.scatter(xy[ix, 0], xy[ix, 1], c=[cmap(j % 20)], s=48,
                       label=f"{label} (n={len(ix)})", edgecolors="white", linewidths=.5)
        ax.set(xlabel=f"PC1 ({pct[0]:.1f}%)", ylabel=f"PC2 ({pct[1]:.1f}%)",
               title=f"{LABEL[code]}: gene-TPM PCA (n={len(samples)})")
        ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, fontsize=8)
        ax.axhline(0, color="#DEE3E8", lw=.7); ax.axvline(0, color="#DEE3E8", lw=.7)
        save(fig, a.outdir, f"{i:02d}_geneTPM_PCA_{code}")
        print(f"{code} samples={len(samples)} filtered={log.shape[0]} genes={n} PC1={pct[0]:.6f} PC2={pct[1]:.6f}")

if __name__ == "__main__": main()
