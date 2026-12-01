# RNA-seq Data Quality and Expression Analysis

This module contains scripts for reproducing the RNA-seq data quality assessment, expression-level analyses, sample reproducibility assessment, and expression correlation visualizations used in TorreyaBase.

The analysis covers 114 RNA-seq samples grouped into nine datasets. The scripts generate publication-quality figures and provide a statistical verification workflow for comparing recalculated results with the original figure-source statistics.

This module focuses on downstream quality assessment and expression analysis. The upstream RNA-seq processing workflow is documented separately in `04_RNAseq_Processing_Pipeline/`.

## 1. Analysis Components

| Script | Main function |
|---|---|
| `common.py` | Shared data input validation, expression filtering, PCA calculation, and figure export functions |
| `plot_qc.py` | Sequencing quality and reference-genome alignment visualization |
| `plot_expression_pca.py` | Gene expression detection and global/experiment-level PCA |
| `plot_replicates.py` | Within-condition sample expression correlation analysis |
| `plot_heatmaps.R` | Sample correlation heatmaps and hierarchical clustering |
| `verify_results.py` | Statistical verification against original figure-source tables |

## 2. Dataset Organization

The analysis uses nine predefined dataset categories:

| Dataset ID | Description |
|---|---|
| `TG_DEV_MICROSPORE` | Microspore / pollen |
| `TG_DEV_MEGASPORE` | Megaspore development |
| `TG_DEV_FRUIT` | Fruit development |
| `TG_TISSUE_PANEL` | Tissue panel |
| `TG_PHENO_YELLOW_GREEN` | Yellow / green leaves |
| `TG_TREAT_ETHYLENE` | Aril development (DASP) |
| `TG_TREAT_N_GR24` | Nitrogen / GR24 |
| `TG_STRESS_DROUGHT` | Drought |
| `TG_COMP_TAXACEAE` | Comparative-study samples |

The sample metadata file is used to assign each expression column to its corresponding dataset and experimental condition.

## 3. Input Data

Three main input files are required.

### 3.1 Gene expression matrix

A CSV file containing gene-level TPM values.

- Rows represent genes.
- Columns represent RNA-seq samples.
- The first column contains gene identifiers.
- Sample column names must match `expression_column` in the metadata file.
- TPM values must be finite and nonnegative.

For the current TorreyaBase dataset, the expression matrix contains 46,762 genes and 114 samples.

### 3.2 Sample metadata

A tab-delimited metadata file, such as `sample_metadata_checked.tsv`.

Required columns:

| Column | Description |
|---|---|
| `expression_column` | Sample identifier matching the expression matrix |
| `dataset_id` | One of the nine predefined dataset identifiers |
| `Condition_key` | Condition identifier used for grouping biological replicates |
| `Condition` | Experimental condition label |

### 3.3 RNA-seq quality-control metrics

A CSV file containing sample-level sequencing and alignment statistics.

The first column contains sample identifiers. The following columns are required:

- `Clean Q20 (%)`
- `Clean Q30 (%)`
- `Read retention (%)`
- `Clean read pairs`
- `Overall alignment (%)`
- `Concordant unique (%)`
- `Clean GC (%)`

The sample identifiers must match those in the metadata file.

## 4. Software Requirements

### Python

- Python 3
- NumPy
- pandas
- Matplotlib

### R

- R
- Rscript

The heatmap script uses base R and its standard statistical and graphics functions. No additional R packages are explicitly required by the script.

## 5. Analysis Procedures

### 5.1 Sequencing Quality and Alignment

Script: `plot_qc.py`

This script visualizes sample-level sequencing quality, read retention, sequencing yield, GC composition, and reference-genome alignment statistics.

The main analyses include:

- Post-filter Q30 distribution.
- Read retention after filtering.
- Clean read-pair yield.
- Overall alignment rate.
- Uniquely concordant read-pair alignment rate.
- Post-filter GC composition.
- Global Q20/Q30 quality comparison.
- Global alignment comparison.

Samples are grouped according to the nine predefined datasets.

### 5.2 Gene Expression Detection and PCA

Script: `plot_expression_pca.py`

Gene expression detection is calculated using TPM >= 1.

For global PCA, genes detected at TPM >= 1 in at least two samples are retained.

For experiment-level PCA, genes detected at TPM >= 1 in at least two samples within the corresponding dataset are retained.

Expression values are transformed using:

`log2(TPM + 1)`

PCA is performed using singular value decomposition (SVD) on the 2,000 most variable genes with nonzero variance, or fewer if fewer than 2,000 genes are available.

The script generates:

- Gene detection distributions across nine datasets.
- Global gene-expression PCA.
- Nine dataset-specific PCA plots.

### 5.3 Within-condition Replicate Agreement

Script: `plot_replicates.py`

This analysis evaluates the consistency of gene expression profiles among samples belonging to the same experimental condition.

The procedure includes:

1. Filtering genes detected at TPM >= 1 in at least two samples within each dataset.
2. Transforming expression values using `log2(TPM + 1)`.
3. Calculating pairwise Pearson correlation coefficients between samples.
4. Summarizing the median, minimum, and maximum correlation within each condition.

The visualization displays the median Pearson correlation and the corresponding minimum-to-maximum range.

The tissue-panel dataset (`TG_TISSUE_PANEL`) is excluded from this replicate-agreement figure.

The displayed range represents observed pairwise variation, not a confidence interval.

### 5.4 Expression Correlation Heatmaps

Script: `plot_heatmaps.R`

This R script generates sample correlation heatmaps for all nine datasets.

For each dataset:

1. Retain genes with TPM >= 1 in at least two samples.
2. Calculate pairwise Pearson correlations using `log2(TPM + 1)` expression values.
3. Convert correlations into distances using `1 - Pearson r`.
4. Perform hierarchical clustering using average linkage.
5. Generate a clustered correlation heatmap with sample-condition annotations.

A shared correlation color scale is used across all nine datasets to facilitate comparison.

The tissue-panel sample identifiers are converted into readable tissue names in the corresponding heatmap.

**Input constraint:** The current script explicitly checks for 46,762 genes and 114 samples. It is designed for the current TorreyaBase expression matrix and requires modification before use with a dataset of a different size.

### 5.5 Statistical Result Verification

Script: `verify_results.py`

This script recalculates selected statistics and compares them with the original figure-source tables.

It verifies:

- Four global RNA-seq QC and mapping metrics.
- PCA explained variance and the number of genes used in nine datasets.
- Minimum, median, and maximum sample correlations in nine clustered heatmap datasets.
- Within-condition replicate correlation statistics.

The verification uses numerical tolerances to assess agreement between the recalculated and original statistics.

The script requires the following files in the reference figure-source directory:

- `00_global_QC_mapping_methods.json`
- `00_geneTPM_PCA_coordinates.tsv`
- `00_geneTPM_replicate_condition_statistics.tsv`
- `00_geneTPM_clustered_heatmap_statistics.tsv`

These files are reference inputs and are not generated by `verify_results.py`.

The script prints a verification summary after successful comparison.

## 6. Running the Analysis

Run the following commands from the `03_RNAseq_Quality_Validation` directory.

### 6.1 Sequencing Quality and Alignment

```bash
python plot_qc.py \
  --qc /path/to/qc_metrics.csv \
  --metadata /path/to/sample_metadata_checked.tsv \
  --outdir /path/to/output/qc
```

### 6.2 Gene Expression Detection and PCA

```bash
python plot_expression_pca.py \
  --tpm /path/to/gene_TPM.csv \
  --metadata /path/to/sample_metadata_checked.tsv \
  --outdir /path/to/output/expression_pca
```

### 6.3 Replicate Agreement

```bash
python plot_replicates.py \
  --tpm /path/to/gene_TPM.csv \
  --metadata /path/to/sample_metadata_checked.tsv \
  --outdir /path/to/output/replicate_agreement
```

### 6.4 Correlation Heatmaps

```bash
Rscript plot_heatmaps.R \
  /path/to/gene_TPM.csv \
  /path/to/sample_metadata_checked.tsv \
  /path/to/output/heatmaps
```

### 6.5 Statistical Verification

```bash
python verify_results.py \
  --tpm /path/to/gene_TPM.csv \
  --metadata /path/to/sample_metadata_checked.tsv \
  --qc /path/to/qc_metrics.csv \
  --reference-figure /path/to/original_figure_source_tables
```

Replace the example paths with the actual input and output locations.

## 7. Output Files

All Python plotting scripts export figures in PNG, PDF, and SVG formats.

- PNG figures are exported at 400 dpi.
- PDF and SVG files are provided for vector-based figure editing and publication preparation.

### 7.1 QC and Alignment Figures

| Output prefix | Description |
|---|---|
| `01_QC_clean_Q30_by_experiment` | Q30 distribution |
| `03_QC_read_retention_by_experiment` | Read retention |
| `04_QC_clean_read_pairs_by_experiment` | Clean read-pair yield |
| `05_Mapping_overall_alignment_by_experiment` | Overall alignment |
| `06_Mapping_unique_concordant_pairs_by_experiment` | Unique concordant alignment |
| `07_QC_clean_GC_by_experiment` | GC composition |
| `44_QC_global_Q20_Q30_114_samples` | Global Q20/Q30 comparison |
| `45_Mapping_global_alignment_114_samples` | Global alignment comparison |

### 7.2 Expression and PCA Figures

| Output prefix | Description |
|---|---|
| `08_geneTPM_detected_genes_ge1_by_experiment` | Gene detection distribution |
| `16_geneTPM_global_PCA_by_experiment` | Global expression PCA |
| `17–25_geneTPM_PCA_*` | Nine dataset-specific PCA plots |

### 7.3 Replicate Agreement

- `50_geneTPM_replicate_agreement_right_condition_labels`

### 7.4 Correlation Heatmaps

Nine dataset-specific heatmaps are generated:

- `52_geneTPM_clustered_correlation_heatmap_*`
- Through `60_geneTPM_clustered_correlation_heatmap_*`

Each heatmap is exported in PNG, PDF, and SVG formats.

The following summary table is also generated:

- `00_geneTPM_clustered_heatmap_statistics.tsv`

It records the sample number, genes used, and correlation statistics for each dataset.

## 8. Repository Structure

```text
03_RNAseq_Quality_Validation/
├── README.md
├── common.py
├── plot_qc.py
├── plot_expression_pca.py
├── plot_replicates.py
├── plot_heatmaps.R
└── verify_results.py
```

## 9. Reproducibility Notes

- Input data are supplied externally and are not embedded in the analysis scripts.
- Sample identifiers must be consistent between the TPM matrix, QC metrics, and metadata.
- The nine dataset identifiers are predefined in the shared Python module and R heatmap script.
- The heatmap script is configured for the current 46,762-gene, 114-sample TorreyaBase expression matrix.
- Statistical verification requires the original figure-source reference files.
- All output directories are created automatically by the corresponding plotting scripts.
- This module provides downstream analysis and visualization scripts; raw FASTQ processing and transcript quantification are covered by the separate RNA-seq processing pipeline.
