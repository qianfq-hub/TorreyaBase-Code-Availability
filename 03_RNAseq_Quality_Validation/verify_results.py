"""Compare recalculated statistics with the original figure source tables."""
import argparse
import itertools
import json
import numpy as np
import pandas as pd
from common import ORDER, inputs, study_log, pca

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tpm", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--qc", required=True)
    ap.add_argument("--reference-figure", required=True)
    a = ap.parse_args()
    from pathlib import Path
    ref = Path(a.reference_figure)
    tpm, meta = inputs(a.tpm, a.metadata)
    qc = pd.read_csv(a.qc, index_col=0).loc[tpm.columns]
    old_qc = json.loads((ref / "00_global_QC_mapping_methods.json").read_text(encoding="utf-8"))
    for name in ["Clean Q20 (%)", "Clean Q30 (%)", "Overall alignment (%)", "Concordant unique (%)"]:
        np.testing.assert_allclose(qc[name].mean(), old_qc["metrics"][name]["mean"], atol=1e-8)
    old_pca = pd.read_csv(ref / "00_geneTPM_PCA_coordinates.tsv", sep="\t").groupby("dataset_id").first()
    old_rep = pd.read_csv(ref / "00_geneTPM_replicate_condition_statistics.tsv", sep="\t")
    old_heat = pd.read_csv(ref / "00_geneTPM_clustered_heatmap_statistics.tsv", sep="\t").set_index("dataset_id")
    checked = 0
    for code in ORDER:
        samples, log = study_log(tpm, meta, code)
        _, pct, n = pca(log)
        np.testing.assert_allclose(pct, old_pca.loc[code, ["PC1_variance_pct", "PC2_variance_pct"]].to_numpy(float), atol=1e-7)
        assert n == old_pca.loc[code, "PCA_genes"]
        corr = np.corrcoef(log.T)
        off = corr[np.triu_indices_from(corr, 1)]
        np.testing.assert_allclose([off.min(), np.median(off), off.max()],
            old_heat.loc[code, ["min_r", "median_r", "max_r"]].to_numpy(float), atol=1e-10)
        m = meta.loc[samples]
        for key, group in m.groupby("Condition_key", sort=False):
            members = group.index.tolist()
            if len(members) < 2: continue
            ids = [samples.index(x) for x in members]
            vals = np.array([corr[i, j] for i, j in itertools.combinations(ids, 2)])
            previous = old_rep[(old_rep.dataset_id == code) & (old_rep.condition_key == key)]
            assert len(previous) == 1
            np.testing.assert_allclose([np.median(vals), vals.min(), vals.max()],
                previous[["median_r", "min_r", "max_r"]].iloc[0].to_numpy(float), atol=1e-10)
            checked += 1
    print(f"PASS: QC means (4), PCA panels (9), clustered heatmap correlations (9), replicate conditions ({checked})")

if __name__ == "__main__": main()
