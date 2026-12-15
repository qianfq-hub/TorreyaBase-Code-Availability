"""Sequencing quality and alignment rates (Fig. 4a,b and Supplementary Fig. S2)."""
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from common import ORDER, LABEL, COLORS, save

def group_plot(q, meta, column, title, xlabel, stem, out, limits=None):
    fig, ax = plt.subplots(figsize=(9, 5.8))
    rng = np.random.default_rng(20261012)
    for i, code in enumerate(ORDER):
        v = q.loc[meta.index[meta.dataset_id == code], column].to_numpy(float)
        box = ax.boxplot([v], vert=False, positions=[i], widths=.47,
                         patch_artist=True, showfliers=False,
                         medianprops={"color": "#273440", "linewidth": 1.6})
        box["boxes"][0].set(facecolor=COLORS[code], alpha=.2, edgecolor=COLORS[code])
        ax.scatter(v, i + rng.uniform(-.13, .13, len(v)), s=29,
                   color=COLORS[code], edgecolors="white", linewidths=.4)
    ax.set_yticks(range(9), [f"{LABEL[c]} (n={sum(meta.dataset_id == c)})" for c in ORDER])
    ax.invert_yaxis(); ax.set(xlabel=xlabel, title=title)
    if limits: ax.set_xlim(*limits)
    ax.grid(axis="x", alpha=.18)
    save(fig, out, stem)

def global_plot(q, columns, labels, colors, title, ylabel, stem, out, ymin, violin=False):
    rng = np.random.default_rng(20261012)
    fig, ax = plt.subplots(figsize=(6.6, 5.7))
    values = [q[c].to_numpy(float) for c in columns]
    if violin:
        vp = ax.violinplot(values, positions=[1, 2], widths=.72, showextrema=False)
        for body, color in zip(vp["bodies"], colors):
            body.set_facecolor(color); body.set_edgecolor("none"); body.set_alpha(.23)
    bp = ax.boxplot(values, positions=[1, 2], widths=.28 if violin else .4,
                    patch_artist=True, showfliers=False,
                    medianprops={"color": "#25323B", "linewidth": 1.8})
    for pos, value, color, box in zip([1, 2], values, colors, bp["boxes"]):
        box.set_facecolor("white" if violin else color)
        box.set_alpha(1 if violin else .27)
        ax.scatter(pos + rng.uniform(-.115, .115, len(value)), value, s=24,
                   color=color, alpha=.75, edgecolors="white", linewidths=.25)
        ax.text(pos, 100, f"Mean: {np.mean(value):.2f}%", ha="center", va="bottom", fontsize=11)
    ax.set_xticks([1, 2], labels); ax.set(xlim=(.5, 2.5), ylim=(ymin, 101.7),
                                          ylabel=ylabel, title=title)
    ax.grid(axis="y", alpha=.18)
    fig.text(.51, .012, f"n = {len(q)} samples per metric; each point represents one sample",
             ha="center", fontsize=8)
    save(fig, out, stem)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--qc", required=True, help="QC CSV indexed by sample ID")
    p.add_argument("--metadata", required=True, help="RNAseq_analysis_groups.tsv")
    p.add_argument("--outdir", required=True)
    a = p.parse_args()
    q = pd.read_csv(a.qc, index_col=0)
    meta = pd.read_csv(a.metadata, sep="\t").set_index("expression_column")
    if not q.index.is_unique or set(q.index) != set(meta.index): raise ValueError("Sample mismatch")
    meta = meta.loc[q.index]
    specs = [
        ("Clean Q30 (%)", "Post-filter base quality by experiment", "Bases with Phred quality >=30 (%)", "01_QC_clean_Q30_by_experiment", (85, 100)),
        ("Read retention (%)", "Read retention after filtering", "Retained reads (%)", "03_QC_read_retention_by_experiment", (97, 100)),
        ("Clean read pairs", "Post-filter sequencing yield", "Clean read pairs (million)", "04_QC_clean_read_pairs_by_experiment", None),
        ("Overall alignment (%)", "Overall alignment by experiment", "Mapped individual reads (%)", "05_Mapping_overall_alignment_by_experiment", (75, 100)),
        ("Concordant unique (%)", "Concordant unique alignment by experiment", "Uniquely concordant read pairs (%)", "06_Mapping_unique_concordant_pairs_by_experiment", (60, 100)),
        ("Clean GC (%)", "Post-filter GC composition", "GC bases (%)", "07_QC_clean_GC_by_experiment", None),
    ]
    for col, title, xlabel, stem, limits in specs:
        temp = q.copy()
        if col == "Clean read pairs": temp[col] /= 1e6
        group_plot(temp, meta, col, title, xlabel, stem, a.outdir, limits)
    global_plot(q, ["Clean Q20 (%)", "Clean Q30 (%)"], ["Q20", "Q30"],
                ["#6891B2", "#78A78F"], "Post-filter base-call quality",
                "Bases meeting quality threshold (%)", "44_QC_global_Q20_Q30_114_samples", a.outdir, 88)
    global_plot(q, ["Overall alignment (%)", "Concordant unique (%)"],
                ["Overall\n(individual reads)", "Unique concordant\n(read pairs)"],
                ["#79A6B8", "#A092BE"], "Reference-genome alignment", "Alignment rate (%)",
                "45_Mapping_global_alignment_114_samples", a.outdir, 60, True)
    print("QC n=", len(q), "Q30 mean=", round(q["Clean Q30 (%)"].mean(), 4),
          "overall mean=", round(q["Overall alignment (%)"].mean(), 4),
          "unique mean=", round(q["Concordant unique (%)"].mean(), 4))

if __name__ == "__main__": main()
