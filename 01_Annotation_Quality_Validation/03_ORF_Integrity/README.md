# ORF Integrity Assessment of *Torreya grandis* Gene Annotations

## 1. Overview

This module evaluates the open reading frame (ORF) integrity of predicted coding sequences (CDSs) from three *Torreya grandis* gene annotation versions: NC, NCC, and TGA_V5.1.

All CDS sequences were assessed using identical sequence-level criteria, without prior completeness filtering. The workflow evaluates ORF completeness at both the transcript and gene levels and applies an additional minimum protein length threshold of 30 amino acids.

The module contains two scripts:

- `check_strict_ORF.py`: Performs strict ORF sequence validation and generates transcript- and gene-level statistics.
- `run_ORF_validation.sh`: Executes the analysis for all three annotation versions using user-specified input file paths.

Input GFF3 and FASTA files are not duplicated in this repository and can be obtained from the TorreyaBase download center.

## 2. Software Requirements

| Software | Purpose |
|---|---|
| Python 3 | ORF sequence validation and statistical summarization |
| Bash | Execution of the complete validation workflow |
| gffread | Extraction of unfiltered CDS sequences from genome annotations |

The Python script uses only standard-library modules and does not require additional Python packages.

## 3. Input Data

The workflow requires one GFF3 annotation file and one unfiltered CDS FASTA file for each annotation version.

| Dataset | GFF3 annotation | CDS FASTA |
|---|---|---|
| NC | `NC.seqid_fixed.gff3` | `NC.all_CDS.fa` |
| NCC | `NCC.seqid_fixed.gff3` | `NCC.all_CDS.fa` |
| TGA_V5.1 | `TGA_V5.1.Chr.gff3` | `TGA_V5.1.all_CDS.fa` |

The CDS FASTA files must contain all predicted CDS sequences, including potentially incomplete coding sequences.

### 3.1 CDS sequence extraction

Unfiltered CDS sequences were extracted from the corresponding reference genome and GFF3 annotation using gffread:

```bash
gffread annotation.gff3 -g genome.fa -x all_CDS.fa
```

The `-J` option was not applied during CDS extraction because it performs completeness-related filtering that would exclude sequences required for independent ORF integrity assessment.

The extracted CDS sequences were then evaluated using the strict sequence-level criteria described below.

### 3.2 Sequence identifier normalization

For the NC and NCC annotations, minor inconsistencies in sequence identifier capitalization were corrected before CDS extraction.

These inconsistencies involved scaffold or contig identifiers corresponding to sequences not assigned to chromosomes. The capitalization of these sequence identifiers differed between the original GFF3 annotation and the corresponding reference genome FASTA files.

The sequence identifiers in the first column of the GFF3 files were standardized to match the reference genome FASTA headers, producing:

- `NC.seqid_fixed.gff3`
- `NCC.seqid_fixed.gff3`

This normalization was limited to sequence identifier capitalization. Gene structures, genomic coordinates, CDS features, and gene/transcript relationships were not modified.

Users reproducing the analysis from the original annotation files should verify that GFF3 sequence identifiers match the corresponding reference genome FASTA identifiers, including case sensitivity.

For example:

```bash
# Inspect reference genome sequence identifiers
grep '^>' genome.fa | head

# Inspect GFF3 chromosome and scaffold identifiers
awk -F '\t' '!/^#/ {print $1}' annotation.gff3 | sort -u | head
```

If capitalization differs, the affected GFF3 sequence identifiers should be corrected using the corresponding reference genome identifiers before CDS extraction.

The correction should be restricted to the affected sequence identifiers and should not alter gene coordinates, feature types, or GFF3 attributes.

For the ORF validation script, CDS FASTA transcript identifiers must also correspond to the transcript IDs defined in the associated GFF3 file.

## 4. Complete ORF Definition

A predicted CDS was classified as containing a complete ORF when all the following criteria were satisfied:

1. The sequence begins with the initiation codon `ATG`.
2. The sequence ends with a canonical stop codon (`TAA`, `TAG`, or `TGA`).
3. The CDS length is divisible by three.
4. No internal in-frame stop codons are present.
5. The sequence contains only unambiguous nucleotides (`A`, `C`, `G`, and `T`).

An additional minimum encoded protein length of 30 amino acids was applied as a supplementary criterion.

For a complete ORF, protein length was calculated as:

`Protein length (aa) = CDS length (nt) / 3 - 1`

The terminal stop codon was excluded from the translated protein length.

The minimum length threshold was applied separately and was not included in the primary definition of ORF completeness.

## 5. Workflow

### 5.1 `check_strict_ORF.py`

This script performs the primary ORF integrity assessment.

It reads gene–transcript relationships from a GFF3 annotation and evaluates each unfiltered CDS sequence against the five strict ORF criteria.

The script subsequently applies the minimum protein length threshold and identifies genes containing at least one qualifying transcript.

Example:

```bash
python3 check_strict_ORF.py \
  --gff annotation.gff3 \
  --cds all_CDS.fa \
  --name DatasetName \
  --outdir results \
  --min-aa 30
```

| Parameter | Description |
|---|---|
| `--gff` | Input GFF3 gene annotation |
| `--cds` | Unfiltered CDS sequences in FASTA format |
| `--name` | Dataset identifier |
| `--outdir` | Output directory |
| `--min-aa` | Minimum encoded protein length (default: 30 aa) |

The script also verifies that CDS FASTA identifiers correspond to CDS-containing transcripts in the GFF3 annotation.

### 5.2 `run_ORF_validation.sh`

The Bash script executes the same strict ORF validation procedure for NC, NCC, and TGA_V5.1.

Six input file paths are required, corresponding to the GFF3 and CDS FASTA files for the three annotation versions.

Example:

```bash
bash run_ORF_validation.sh \
  /path/to/NC.seqid_fixed.gff3 \
  /path/to/NC.all_CDS.fa \
  /path/to/NCC.seqid_fixed.gff3 \
  /path/to/NCC.all_CDS.fa \
  /path/to/TGA_V5.1.Chr.gff3 \
  /path/to/TGA_V5.1.all_CDS.fa \
  ./results
```

The final argument specifies the output directory and is optional.

All analyses use the same ORF completeness criteria and a minimum protein length of 30 amino acids.

No original server-specific paths are required.

## 6. Output Files

Each annotation version generates two TSV files.

### 6.1 Transcript-level classification

`<Dataset>_strict_ORF_by_transcript.tsv`

This file contains the individual CDS validation results.

| Column | Description |
|---|---|
| `transcript_id` | Transcript identifier |
| `CDS_length` | CDS length in nucleotides |
| `first3` | First three nucleotides |
| `last3` | Last three nucleotides |
| `length_mod3` | CDS length modulo three |
| `internal_stop_count` | Number of internal in-frame stop codons |
| `only_ACGT` | Whether only unambiguous nucleotides are present |
| `start_ATG` | Presence of an ATG initiation codon |
| `terminal_STOP` | Presence of a canonical terminal stop codon |
| `strict_sequence_check` | Whether all strict ORF criteria are satisfied |
| `predicted_aa_length` | Predicted protein length for complete ORFs |
| `strict_ORF_ge_min_aa` | Whether the complete ORF satisfies the length threshold |

Boolean values are represented by `1` (pass) and `0` (fail).

### 6.2 Summary statistics

`<Dataset>_strict_ORF_summary.tsv`

This file reports:

- Total annotated genes and protein-coding genes.
- Total CDS-containing transcripts.
- Number and percentage of complete ORFs.
- Number and percentage of complete ORFs encoding at least 30 amino acids.
- Number and percentage of genes with at least one qualifying transcript.

Transcript-level proportions use the total number of CDS-containing transcripts as the denominator.

Gene-level proportions use the number of annotated protein-coding genes as the denominator. A gene is classified as qualifying when at least one transcript satisfies both the strict ORF criteria and the minimum protein length threshold.

## 7. ORF Integrity Results

| Metric | NC | NCC | TGA_V5.1 |
|---|---:|---:|---:|
| Protein-coding genes | 47,089 | 32,056 | 46,762 |
| CDS-containing transcripts | 47,089 | 32,056 | 65,512 |
| Complete ORFs | 31,736 | 31,736 | 65,416 |
| Complete ORF rate (%) | 67.40 | 99.00 | 99.85 |
| Complete ORFs ≥30 aa | 31,733 | 31,733 | 64,976 |
| Complete ORF ≥30 aa rate (%) | 67.39 | 98.99 | 99.18 |
| Genes with ≥1 qualifying transcript | 31,733 | 31,733 | 46,231 |
| Gene-level qualifying rate (%) | 67.39 | 98.99 | 98.86 |

The results indicate that TGA_V5.1 maintains a high proportion of complete predicted ORFs while providing a larger collection of annotated transcript isoforms.

These statistics describe predicted CDS sequence integrity and do not constitute experimental verification of protein expression or biological function.

## 8. Comparison with gffread Completeness Filtering

During the original analysis, strict ORF classifications were also compared with CDS completeness filtering performed using `gffread -J`.

The strict sequence-level evaluation identified differences between the two approaches.

For NC, 19 CDS sequences passed the gffread-based filtering but failed the strict ORF criteria. All 19 sequences lacked canonical termination codons and had CDS lengths that were not divisible by three.

For TGA_V5.1, one transcript, `TGAF05G12090-mRNA1`, passed the gffread-based filtering but failed the strict ORF criteria because its CDS contained an ambiguous nucleotide (`N`).

These discrepancies support the use of explicit, uniform sequence-level criteria for comparing ORF integrity among annotation versions.

The gffread-based comparison was used as a supplementary diagnostic assessment and does not form part of the primary strict ORF classification workflow.

## 9. Reproducibility Verification

The unified validation pipeline was successfully executed for all three annotation versions using the corresponding GFF3 annotation and unfiltered CDS FASTA files.

The independently regenerated results matched all core ORF statistics reported in the manuscript.

Specifically, the workflow reproduced:

- 31,736, 31,736, and 65,416 complete ORFs for NC, NCC, and TGA_V5.1, respectively.
- 31,733, 31,733, and 64,976 complete ORFs after applying the 30-amino-acid threshold.
- 31,733, 31,733, and 46,231 genes containing at least one qualifying transcript.

The reproduced summary files are included in the `results/` directory.

For consistent reproduction, the same annotation versions, CDS sequences, transcript identifiers, and ORF classification criteria must be used.

## 10. Directory Structure

```text
03_ORF_Integrity/
├── README.md
├── run_ORF_validation.sh
├── check_strict_ORF.py
└── results/
    ├── NC_strict_ORF_summary.tsv
    ├── NCC_strict_ORF_summary.tsv
    └── TGA_V5.1_strict_ORF_summary.tsv
```

The detailed transcript-level classifications can be regenerated using the provided scripts.

The repository does not redistribute the original genome sequences, full gene annotations, or CDS FASTA datasets. These data can be downloaded separately from TorreyaBase.

## ORF Length Threshold Analysis

The `summarize_ORF.py` script performs CDS-level ORF length threshold analysis using the transcript-level TSV files generated by `check_strict_ORF.py`.

### Requirements

- Python 3
- NumPy
- pandas

### Input Files

- `NC_strict_ORF_by_transcript.tsv`
- `NCC_strict_ORF_by_transcript.tsv`
- `TGA_V5.1_strict_ORF_by_transcript.tsv`

### Running the Analysis

Run the following command from the `03_ORF_Integrity` directory:

    python summarize_ORF.py --data-dir ./results --out-dir ./results/statistics

### Statistical Criteria

A CDS passes the threshold if it satisfies all strict ORF criteria and its translated amino-acid length is greater than or equal to the specified minimum length.

Protein length is calculated as CDS length divided by three minus one, excluding the terminal stop codon.

The denominator includes all CDS records in each dataset, including sequences that fail the strict ORF criteria.

Length thresholds range from 0 to 500 amino acids at intervals of two amino acids. The zero threshold represents strict ORF completeness without an additional minimum protein length requirement. Figure 2d displays thresholds from 30 to 500 amino acids.

### Representative CDS Selection

For TGA_V5.1, one representative CDS per gene is selected directly from the transcript-level ORF assessment table according to CDS length.

Gene identifiers are derived from transcript identifiers by removing the -mRNA suffix and subsequent characters. When multiple transcripts have the same maximum CDS length, the lexicographically first transcript identifier is selected.

This tie-breaking rule reproduces the original ORF length threshold analysis and may differ from the representative isoform selection performed by AGAT for BUSCO and PSAURON assessments.

### Output Files

- `ORF_CDS_threshold_all_points.tsv`
- `ORF_CDS_threshold_selected_values.tsv`
- `TGA_V5.1_longest_CDS_representatives.tsv`

All statistics are calculated from external input files. No experimental data or precomputed statistical results are embedded in the script.
