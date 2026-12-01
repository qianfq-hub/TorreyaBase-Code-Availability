"""Main D: within-condition Pearson agreement, computed from TPM and metadata."""
import argparse
import itertools
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from common import ORDER, LABEL, COLORS, inputs, study_log, save

def natural(value):
    return [int(x) if x.isdigit() else x.lower() for x in re.split(r"(\d+)", str(value))]

def short_condition(value, n):
    replacements = {"User-confirmed replicate group": "Replicate group",
                    "Yellow leaf / Mutant": "Yellow leaf (mutant)",
                    "Green leaf / Wild type": "Green leaf (wild type)",
                    "Nitrogen deposition + GR24 / 24 h": "N + GR24, 24 h",
                    "Nitrogen deposition + GR24 / 72 h": "N + GR24, 72 h",
                    "Nitrogen deposition / 24 h": "N, 24 h",
                    "Nitrogen deposition / 72 h": "N, 72 h",
                    "GR24 / 24 h": "GR24, 24 h", "GR24 / 72 h": "GR24, 72 h",
                    "Drought 40 d": "Drought, 40 d", "Drought 60 d": "Drought, 60 d"}
    return f"{replacements.get(str(value), value)}  (n={n})"

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tpm", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    tpm, meta = inputs(a.tpm, a.metadata)
    rows = []
    for code in ORDER:
        samples, log = study_log(tpm, meta, code)
        corr = np.corrcoef(log.T)
        m = meta.loc[samples]
        for key, group in m.groupby("Condition_key", sort=False):
            members = group.index.tolist()
            if len(members) < 2: continue
            ids = [samples.index(s) for s in members]
            values = np.array([corr[i, j] for i, j in itertools.combinations(ids, 2)])
            rows.append(dict(dataset_id=code, condition=str(group.Condition.iloc[0]),
                             condition_key=key, n_samples=len(members), n_pairs=len(values),
                             median_r=np.median(values), min_r=np.min(values), max_r=np.max(values)))
    stats = pd.DataFrame(rows)
    stats = pd.concat([stats.loc[stats.dataset_id == c].iloc[
        sorted(range(sum(stats.dataset_id == c)), key=lambda j: natural(stats.loc[stats.dataset_id == c].iloc[j].condition))]
        for c in ORDER if c != "TG_TISSUE_PANEL"], ignore_index=True)
    codes = [c for c in ORDER if c != "TG_TISSUE_PANEL"]
    fig = plt.figure(figsize=(14.6, 9.1))
    gs = fig.add_gridspec(1, 2, width_ratios=[4.8, 1.65], wspace=.025)
    ax = fig.add_subplot(gs[0, 0]); lab = fig.add_subplot(gs[0, 1], sharey=ax)
    centres = []; cursor = 0.; gap = .85
    for gi, code in enumerate(codes):
        block = stats.loc[stats.dataset_id == code]
        ys = cursor + np.arange(len(block))
        low, high = ys[0] - .55, ys[-1] + .55
        centres.append(float(np.mean(ys)))
        if gi % 2 == 0:
            ax.axhspan(low, high, color="#F4F6F8", zorder=0)
            lab.axhspan(low, high, color="#F4F6F8", zorder=0)
        ax.hlines(ys, block.min_r, block.max_r, color=COLORS[code], lw=2.2, alpha=.7)
        ax.scatter(block.median_r, ys, color=COLORS[code], s=47,
                   edgecolor="white", linewidth=.65, zorder=3)
        lab.vlines(.025, low + .1, high - .1, color=COLORS[code], lw=3, alpha=.82)
        for y, row in zip(ys, block.itertuples()):
            lab.text(.07, y, short_condition(row.condition, row.n_samples),
                     va="center", fontsize=7.6, color="#253642")
        cursor = float(ys[-1] + 1 + gap)
    ax.set_yticks(centres, [LABEL[c] for c in codes]); ax.set_ylim(cursor - gap + .15, -.6)
    ax.set_xlim(.84, 1.003); ax.set_xticks(np.arange(.85, 1.001, .025))
    ax.set_xlabel("Within-condition Pearson r: median and pairwise range")
    ax.grid(axis="x", alpha=.2)
    lab.set_xlim(0, 1); lab.set_xticks([]); lab.tick_params(axis="y", left=False, labelleft=False)
    for spine in lab.spines.values(): spine.set_visible(False)
    lab.text(.07, -1.08, "Condition", fontsize=9.5, weight="bold")
    fig.suptitle("Within-condition replicate expression agreement", fontsize=15, y=.975)
    fig.text(.5, .025, "Dot = median Pearson r; line = minimum–maximum across sample pairs (not a confidence interval). Gene expression: log2(TPM + 1).", ha="center", fontsize=8.2)
    fig.subplots_adjust(left=.205, right=.985, top=.925, bottom=.105)
    save(fig, a.outdir, "50_geneTPM_replicate_agreement_right_condition_labels")
    print(f"conditions={len(stats)} samples={stats.n_samples.sum()} pairs={stats.n_pairs.sum()} min_r={stats.min_r.min():.6f}")

if __name__ == "__main__": main()
