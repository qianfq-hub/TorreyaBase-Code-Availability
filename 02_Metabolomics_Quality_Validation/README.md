# Metabolomics Quality Validation

## 1. Overview

This directory contains the Python scripts and reproducibility instructions used to reproduce the metabolomics quality assessment analyses for the *Torreya grandis* dataset in TorreyaBase.

The dataset comprises **71 independent biological samples**, all obtained from *T. grandis* seed kernels, together with **seven pooled quality control (QC) injections** (QC01–QC07).

Metabolite extraction, UPLC–MS/MS acquisition, peak detection, data preprocessing, signal correction, metabolite annotation, and initial feature filtering were performed by Wuhan Metware Biotechnology Co., Ltd.

The scripts provided here independently assess quality characteristics of the supplier-delivered raw and final peak-area matrices. They do not repeat the original mass spectrometry data-processing or metabolite-annotation pipeline.

## 2. Input Data

The analyses require three Excel workbooks:

| File | Description |
|---|---|
| `sample_info.xlsx` | Metadata containing the identifiers of the 71 independent seed-kernel samples |
| `all_sample_data_raw.xlsx` | Raw peak-area matrix provided by the supplier |
| `all_sample_data.xlsx` | Final processed and retained peak-area matrix |

The three workbooks are maintained in `TorreyaBase_Data_Availability/03_Metabolomics/`. Set `DATA_DIR` to this directory when running the scripts. The data files are not duplicated in this code-only repository.

The scripts identify biological samples using the `Sample` column of `sample_info.xlsx`. Sample identifiers in the current metadata and peak-area matrices have been standardized to English. Thirteen biological sample identifiers previously recorded in Chinese were converted to their English forms. This is intentional ID harmonization, not sample loss or sample mismatch. Comparison with the previous dataset confirmed that all 78 study/QC columns were matched, with no unmatched samples. No additional sample-ID mapping file is required.

Seven pooled QC injection columns (QC01–QC07) are required in both peak-area matrices.

### Feature counts

| Ionization mode | Raw features | Final retained features |
|---|---:|---:|
| Positive (ESI+) | 3,926 | 3,597 |
| Negative (ESI−) | 1,521 | 1,231 |
| **Total** | **5,447** | **4,828** |

The final 4,828 records represent retained metabolomic features, not necessarily 4,828 uniquely and definitively identified chemical compounds.

The input validation checks expected feature counts, unique feature identifiers, sample identifiers, QC columns, and peak-area values. Missing values are permitted in the raw matrix because Panel A evaluates only features with positive values in all seven raw QC injections. The final matrix is expected to be complete following supplier preprocessing and imputation.

## 3. Software Requirements

- Python 3
- NumPy
- pandas
- Matplotlib
- openpyxl

Install the required packages using:

```bash
pip install numpy pandas matplotlib openpyxl
```

The plotting scripts use Matplotlib's noninteractive `Agg` backend and can run on Linux servers without a graphical desktop environment. DejaVu Sans is configured as the default font.

## 4. Directory Structure

```text
02_Metabolomics_Quality_Validation/
├── README.md
├── common.py
├── plot_A_raw_QC_CV.py
├── plot_B_final_QC_CV.py
├── plot_C_robust_D_ratio.py
└── plot_D_final_PCA.py
```

The three input Excel workbooks are read directly from `TorreyaBase_Data_Availability/03_Metabolomics/` using the `DATA_DIR` variable defined in Section 7. The source workbooks are not duplicated in this code repository. Analysis outputs are generated when the scripts are executed and are not included in the code package.

## 5. Analysis Scripts

### 5.1 Panel A — Raw QC-CV Distribution

**Script:** `plot_A_raw_QC_CV.py`

This script evaluates QC variation before the supplier's missing-value imputation and QC-based signal correction.

Only features with positive peak areas in all seven raw QC injections are included.

For each eligible feature, the coefficient of variation is calculated as:

\[
QC\text{-}CV(\%)=\frac{SD(QC)}{Mean(QC)}\times100
\]

The sample standard deviation is used (`ddof=1`). The empirical cumulative distribution of QC-CV values is plotted separately for positive- and negative-ion features.

Reference thresholds of 20%, 30%, and 50% are indicated. Features with incomplete or zero raw QC signals are not included in the Panel A QC-CV distribution.

### 5.2 Panel B — Final QC-CV Distribution

**Script:** `plot_B_final_QC_CV.py`

This script evaluates the QC-CV distribution of the supplier-delivered final retained feature matrix.

QC-CV is recalculated using the seven QC injections for each retained feature, with separate cumulative distributions for the two ionization modes. The sample standard deviation is used (`ddof=1`).

The script reports the number of retained features below and at or above the 50% reference threshold. It also checks whether all retained features satisfy QC-CV <50%, rather than assuming this condition in the plotting annotation.

The results describe variation in the final processed matrix. The script does not independently repeat the supplier's preprocessing or feature-retention procedure.

### 5.3 Panel C — Robust D-ratio

**Script:** `plot_C_robust_D_ratio.py`

This script measures the relative variability of QC and biological samples using the median absolute deviation (MAD).

Peak areas are transformed using:

\[
x'=\log_2(x+1)
\]

The robust D-ratio is defined as:

\[
D\text{-}ratio(\%)=\frac{MAD(QC)}{MAD(Study)}\times100
\]

where MAD is the median absolute deviation, calculated separately for the seven QC injections and 71 biological samples.

Features with zero biological-sample MAD have an undefined D-ratio and are excluded from the cumulative distribution of calculable values. They remain recorded in the exported feature-level statistics as missing values.

A D-ratio threshold of 50% is displayed as a reference.

### 5.4 Panel D — Principal Component Analysis

**Script:** `plot_D_final_PCA.py`

PCA is performed using the final retained metabolomics feature matrix, combining positive- and negative-ion feature records.

The analysis includes:

- 71 independent seed-kernel biological samples.
- Seven pooled QC injections.
- All 4,828 final retained feature records.

Peak areas are transformed using `log2(area + 1)`, followed by feature-wise mean-centering and unit-variance scaling. Population standard deviation (`ddof=0`) is used for scaling, consistent with the standardization convention of `StandardScaler`.

Features with zero standard deviation are excluded. Principal components are calculated using singular value decomposition (SVD).

The resulting scatter plot distinguishes biological samples from pooled QC injections and reports the variance explained by PC1 and PC2.

## 6. Shared Module

**Script:** `common.py`

This module provides shared functions for:

- Loading the three input Excel workbooks.
- Identifying the 71 biological samples from `sample_info.xlsx`.
- Checking the presence of QC01–QC07.
- Validating expected feature counts and unique feature identifiers.
- Checking sample identifiers, numeric peak-area values, and invalid negative or infinite values.
- Allowing missing values in the raw matrix while requiring a complete final matrix.
- Selecting the study and QC columns for analysis.
- Applying consistent plotting conventions.
- Exporting figures and corresponding statistical outputs.

The workflow does not require a separate sample ID mapping CSV or the original 73-sample exclusion procedure.

## 7. Running the Analyses

The three source workbooks are stored in `TorreyaBase_Data_Availability/03_Metabolomics/`. Set the `DATA_DIR` variable to the local path of this directory before running the analyses. The directory structure and filenames should be preserved.

Run all commands below from the `02_Metabolomics_Quality_Validation` directory. The relative path assumes the current project directory structure is maintained.

Run the four analyses separately, using the source data directory:

```bash
# Adjust the relative path if the data directory is stored elsewhere.
DATA_DIR="../../../../TorreyaBase_Data_Availability/03_Metabolomics"

python plot_A_raw_QC_CV.py \
  --data-root "$DATA_DIR" \
  --output ./results/A

python plot_B_final_QC_CV.py \
  --data-root "$DATA_DIR" \
  --output ./results/B

python plot_C_robust_D_ratio.py \
  --data-root "$DATA_DIR" \
  --output ./results/C

python plot_D_final_PCA.py \
  --data-root "$DATA_DIR" \
  --output ./results/D
```

Each output directory must be new or empty before execution. Existing results are not overwritten.

The scripts do not modify the input Excel workbooks.

## 8. Generated Output Files

Each script generates a figure in three formats:

- SVG
- PDF
- PNG (350 dpi)

It also generates:

- A CSV file containing the numerical values used in the analysis.
- A JSON file summarizing the analysis results.

Expected output prefixes are:

| Analysis | Output prefix |
|---|---|
| Panel A | `A_preprocessing_QC_CV` |
| Panel B | `B_final_QC_CV` |
| Panel C | `C_robust_D_ratio` |
| Panel D | `D_final_PCA` |

These files are generated during execution and are not distributed as part of this code-only repository.

## 9. Reproducibility and Quality Checks

The scripts validate the expected biological sample count, QC injection identifiers, raw and final feature counts, feature identifiers, and peak-area values.

The current PCA implementation uses population standard deviation (`ddof=0`) for feature scaling, consistent with the standardization convention of `StandardScaler`. Compared with the previous implementation using sample standard deviation (`ddof=1`), the coordinates of the 78 observations differ only by a uniform scaling factor of `sqrt(78/77)`. The PC directions, relative sample arrangement, and explained-variance percentages remain unchanged. The current `ddof=0` implementation is retained.

The following dataset characteristics should be confirmed when reproducing the original analysis:

| Characteristic | Expected value |
|---|---:|
| Biological samples | 71 |
| Pooled QC injections | 7 |
| Total samples in PCA | 78 |
| Raw feature records | 5,447 |
| Final feature records | 4,828 |

The number of features with undefined robust D-ratios should also be examined in the generated analysis summary.

The checks embedded in the scripts verify input structure and selected dataset properties. They do not independently validate the supplier's raw mass spectra, feature identification, or complete preprocessing pipeline.

## 10. Interpretation Notes

The four panels evaluate complementary aspects of metabolomics data quality.

Panel A characterizes QC variation in the original peak-area matrix. Panel B characterizes variation after supplier preprocessing and feature filtering. Panel C compares QC and biological-sample dispersion, while Panel D examines multivariate sample patterns and pooled QC clustering.

These quality metrics support assessment of the analytical dataset but do not independently establish the chemical identity of every retained feature.

The supplier-delivered raw and final peak-area matrices should be preserved together with the relevant sample metadata to facilitate independent reanalysis.
