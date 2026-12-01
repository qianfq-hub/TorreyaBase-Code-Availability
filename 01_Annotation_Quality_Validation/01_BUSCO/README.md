# BUSCO Assessment of Gene Annotation Completeness

## 1. Overview

The completeness of three *Torreya grandis* gene annotation versions (NC, NCC, and TGA_V5.1) was assessed using BUSCO v6.0.0 (Benchmarking Universal Single-Copy Orthologs).

Four protein sequence datasets were evaluated:

1. NC annotation
2. NCC annotation
3. TGA_V5.1 annotation containing all predicted protein isoforms
4. TGA_V5.1 annotation containing one representative protein isoform per gene, selected based on the longest coding sequence (CDS)

All analyses were performed in protein mode using the gymnosperm-specific BUSCO lineage dataset `Gymnosperm_odb10`.

## 2. Software and Reference Dataset

| Item | Description |
|---|---|
| Software | BUSCO |
| Version | 6.0.0 |
| Analysis mode | `proteins` |
| Lineage dataset | `Gymnosperm_odb10` |
| Number of BUSCO groups | 1,603 |
| Execution mode | Offline (`--offline`) |
| CPU threads | 8 (`-c 8`) |

### Gymnosperm_odb10 reference dataset

The gymnosperm-specific BUSCO lineage dataset `Gymnosperm_odb10` was developed by Wu et al. (2023) to assess genome and gene annotation completeness in gymnosperms.

The dataset contains 1,603 conserved orthologous groups and was used in all four analyses.

- **Dataset repository:** https://github.com/jjwujay/Gymnosperm_odb10
- **Dataset archive:** https://github.com/jjwujay/Gymnosperm_odb10/blob/main/Gymnosperm_odb10.tar.gz
- **Reference publication:** Wu J.-J. et al. (2023). Benchmarking gene set of gymnosperms for assessing genome and annotation completeness in BUSCO. *Horticulture Research*, 10, uhad165. https://doi.org/10.1093/hr/uhad165

The lineage dataset was downloaded before analysis and supplied as a local directory using the `-l` option. All analyses were performed with `--offline`.

## 3. Input Datasets

| Dataset | Input protein FASTA | Description |
|---|---|---|
| NC | `Tgra_nc.pep` | Predicted protein sequences from the NC annotation |
| NCC | `Tgra_ncc_pep.fa` | Predicted protein sequences from the NCC annotation |
| TGA_V5.1_all | `TGA_V5.1.pep.fa` | All predicted protein isoforms from TGA_V5.1 |
| TGA_V5.1_longest | `TGA_V5.1_longest.pep.fa` | One representative protein isoform per gene, selected according to the longest CDS |

The annotation datasets and corresponding protein sequences are available through the TorreyaBase download center.

### Selection of representative protein isoforms

For TGA_V5.1, one representative transcript per gene was selected using `agat_sp_keep_longest_isoform.pl` from AGAT, based on the longest CDS.

The corresponding CDS and protein sequences were subsequently extracted using `gffread` with the `-x` and `-y` options, respectively.

The representative protein dataset was evaluated separately from the complete protein isoform dataset to assess BUSCO completeness while reducing the influence of alternative transcript isoforms on duplicated BUSCO counts.

The extraction workflow is provided in `extract_longest_cds.sh`. Run `bash extract_longest_cds.sh TGA_V5.1.Chr.gff3 genome.fa ./input` from the `01_BUSCO` directory to generate the representative GFF3, CDS FASTA, and protein FASTA files.

## 4. BUSCO Commands

All four analyses were performed with BUSCO v6.0.0 using identical analysis parameters.

The commands below reproduce the original analyses. Absolute paths have been replaced with configurable relative paths for portability.

```bash
#!/usr/bin/env bash
set -euo pipefail

# BUSCO v6.0.0
# Lineage dataset: Gymnosperm_odb10

INPUT_DIR="${1:-./input}"
LINEAGE_DIR="${2:-./Gymnosperm_odb10}"
OUTPUT_DIR="${3:-./results/BUSCO}"

mkdir -p "$OUTPUT_DIR"

# NC annotation
busco -i "$INPUT_DIR/Tgra_nc.pep" -m proteins -l "$LINEAGE_DIR" -o NC_busco6 --out_path "$OUTPUT_DIR" --offline -c 8

# NCC annotation
busco -i "$INPUT_DIR/Tgra_ncc_pep.fa" -m proteins -l "$LINEAGE_DIR" -o NCC_busco6 --out_path "$OUTPUT_DIR" --offline -c 8

# TGA_V5.1: all predicted protein isoforms
busco -i "$INPUT_DIR/TGA_V5.1.pep.fa" -m proteins -l "$LINEAGE_DIR" -o TGA_V5.1_Gymnosperm_odb10 --out_path "$OUTPUT_DIR" --offline -c 8

# TGA_V5.1: longest-CDS representative protein isoforms
busco -i "$INPUT_DIR/TGA_V5.1_longest.pep.fa" -m proteins -l "$LINEAGE_DIR" -o TGA_V5.1_longest_Gymnosperm_odb10 --out_path "$OUTPUT_DIR" --offline -c 8
```

### Command-line parameters

| Parameter | Description |
|---|---|
| `-i` | Input protein FASTA file |
| `-m proteins` | Protein sequence assessment mode |
| `-l` | Path to the local `Gymnosperm_odb10` lineage dataset |
| `-o` | Name of the BUSCO output directory |
| `--out_path` | Parent directory for BUSCO results |
| `--offline` | Disable online lineage dataset retrieval |
| `-c 8` | Use eight CPU threads |

The original analyses used the same parameters, but different absolute input paths and output directories. Only paths and output names were standardized in the reproducible commands above.

## 5. Output Files

Each BUSCO analysis generates a directory containing the completeness summary and sequence-level assessment results.

The principal output files include:

| File | Description |
|---|---|
| `short_summary.txt` | Human-readable summary of BUSCO completeness |
| `short_summary.json` | Machine-readable summary of BUSCO statistics |
| `full_table.tsv` | Detailed BUSCO classification and matching information |
| `missing_busco_list.tsv` | BUSCO groups classified as missing |
| `logs/busco.log` | Execution log, software version, and runtime parameters |

### BUSCO classification

BUSCO results are classified into the following categories:

- C — Complete BUSCOs:** conserved orthologous groups recovered as complete sequences.
- S — Complete and single-copy BUSCOs:** complete BUSCOs detected in a single copy.
- D — Complete and duplicated BUSCOs:** complete BUSCOs detected in multiple copies.
- F — Fragmented BUSCOs:** partially recovered BUSCO sequences.
- M — Missing BUSCOs:** BUSCO groups not detected.

Complete BUSCOs comprise single-copy and duplicated BUSCOs:

C = S + D

The sum of complete, fragmented, and missing BUSCO percentages is approximately 100%, allowing for rounding.

## 6. Interpretation

BUSCO completeness provides an independent assessment of the recovery of evolutionarily conserved orthologous groups in predicted protein sequences.

The NC, NCC, and TGA_V5.1 annotations were evaluated against the same gymnosperm-specific reference dataset.

For TGA_V5.1, both the complete protein isoform dataset and the longest-CDS representative protein dataset were analyzed. Including multiple transcript isoforms from the same gene may increase the number of duplicated BUSCO matches, even when those isoforms do not represent distinct genomic gene copies.

The representative protein analysis therefore provides a complementary gene-level assessment of annotation completeness.

BUSCO completeness should be interpreted as a measure of conserved gene recovery rather than a comprehensive measure of gene model structural accuracy.

## 7. Reproducibility

The original BUSCO analyses were performed on the following dates:

| Dataset | BUSCO version | Execution date |
|---|---|---|
| NC | 6.0.0 | 2026-08-24 |
| NCC | 6.0.0 | 2026-08-24 |
| TGA_V5.1_all | 6.0.0 | 2026-10-10 |
| TGA_V5.1_longest | 6.0.0 | 2026-10-10 |

Earlier BUSCO v5.4.7 analyses were also performed during preliminary annotation evaluation. The commands documented here correspond specifically to the subsequent BUSCO v6.0.0 analyses.

For reproducibility, users should employ the same protein FASTA files, BUSCO version, and `Gymnosperm_odb10` lineage dataset.

The original input files and lineage dataset were stored locally on the analysis server. The commands presented in this repository use standardized paths to facilitate reuse on other systems.

## 8. References

1. Wu, J.-J., Han, Y.-W., Lin, C.-F., Cai, J. & Zhao, Y.-P. (2023). Benchmarking gene set of gymnosperms for assessing genome and annotation completeness in BUSCO. *Horticulture Research*, 10, uhad165. https://doi.org/10.1093/hr/uhad165

2. Manni, M., Berkeley, M. R., Seppey, M., Simão, F. A. & Zdobnov, E. M. (2021). BUSCO update: novel and streamlined workflows along with broader and deeper phylogenetic coverage for scoring of eukaryotic, prokaryotic, and viral genomes. *Molecular Biology and Evolution*, 38, 4647–4654. https://doi.org/10.1093/molbev/msab199

