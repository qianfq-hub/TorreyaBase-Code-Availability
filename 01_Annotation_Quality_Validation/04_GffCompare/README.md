# RNA-seq-Based Structural Validation of *Torreya grandis* Gene Annotations

## 1. Overview

This module evaluates the structural consistency of three *Torreya grandis* gene annotation versions (NC, NCC, and TGA_V5.1) against an independently assembled RNA-seq transcript dataset.

A total of 114 genome-aligned RNA-seq samples were assembled using StringTie without reference gene annotation guidance. Seven tissue-derived samples were excluded from the subsequent merging step based on the sample descriptions in the supplementary materials of the published *Torreya grandis* reference genome study.

The remaining 107 transcript assemblies were merged into a single RNA-seq transcript set containing 118,869 transcript models.

GffCompare v0.12.10 was used to compare the merged RNA-seq assembly with the NC, NCC, and TGA_V5.1 annotations.

## 2. Software Requirements

| Software | Version | Purpose |
|---|---|---|
| StringTie | 2.2.1 | Transcript assembly and merging |
| GffCompare | 0.12.10 | Transcript structure comparison |
| Bash | - | Workflow execution |

RNA-seq reads were previously aligned to the *T. grandis* reference genome to produce the BAM inputs. The alignment procedure is documented separately in the transcriptome analysis workflow.

## 3. Input Data

The complete workflow requires:

- 114 genome-aligned RNA-seq BAM files.
- GTF annotations for NC, NCC, and TGA_V5.1.

The original reference annotation inputs were:

| Dataset | GTF file |
|---|---|
| NC | `NC.gtf` |
| NCC | `NCC.gtf` |
| TGA_V5.1 | `TGA_V5.1.Chr.gtf` |

For the comparison-only mode, the previously merged `merged_107.gtf` can be supplied instead of the individual BAM files.

The original BAM, GTF, and genome files are not redistributed in this code repository.

The reference genome and annotation data are available through the TorreyaBase download center. Reproduction of the complete workflow also requires access to the corresponding RNA-seq alignment files.

### 3.1 RNA-seq sample selection

All 114 RNA-seq samples were individually assembled before sample selection.

Based on the supplementary sample information in the published *Torreya grandis* reference genome study, the following seven tissue-derived samples were excluded from the transcript set used for annotation validation:

`gen`, `jing`, `qingguo`, `qingpi`, `ye`, `zhongke`, and `zhongren`.

The remaining 107 sample assemblies were included in the merging step.

The workflow expects exactly 114 BAM files directly inside the input directory. The seven excluded samples must have BAM basenames matching the identifiers above (for example, `gen.bam`). Use the matching reference GTF annotations for the same genome assembly.

The excluded samples were omitted according to the study design, not because of failed transcript assembly.

## 4. Reference-Annotation-Free Transcript Assembly

Individual transcript assembly was performed using StringTie v2.2.1.

The standardized command is:

```bash
stringtie sample.bam -p 10 -a 10 -j 1 -o sample.gtf
```

| Parameter | Description |
|---|---|
| `-p 10` | Ten CPU threads per assembly |
| `-a 10` | Minimum splice junction anchor length of 10 |
| `-j 1` | Minimum junction coverage of 1 |
| `-o` | Output transcript assembly in GTF format |

No reference annotation was provided using the `-G` option.

The original batch-processing workflow ran up to four StringTie processes concurrently.

Five samples were initially processed using eight CPU threads, while the remaining samples used ten threads. The same `-a 10` and `-j 1` settings were used. The public workflow standardizes the thread count to ten per sample.

Reference-annotation-free assembly means that known gene models were not supplied to guide transcript reconstruction. The RNA-seq reads were nevertheless aligned to the reference genome before assembly.

## 5. Merging of RNA-seq Transcript Assemblies

The 107 selected transcript assemblies were merged using StringTie v2.2.1:

```bash
stringtie --merge -p 20 -o merged_107.gtf assemblies_107.txt
```

The `assemblies_107.txt` file lists the paths to the 107 selected sample-level GTF files.

The merging process was performed without a reference gene annotation file.

The resulting `merged_107.gtf` contained 118,869 transcript models, as recorded in the GffCompare reports.

This merged transcript set was used as the query dataset for all subsequent structural comparisons.

## 6. GffCompare Structural Comparison

Structural annotation comparisons were performed using GffCompare v0.12.10.

For each analysis:

- The NC, NCC, or TGA_V5.1 annotation was supplied as the reference using `-r`.
- The independently merged RNA-seq transcript set (`merged_107.gtf`) was supplied as the query.
- GffCompare default comparison settings were otherwise used.

The three comparison commands, expressed with portable paths, are:

```bash
gffcompare -r NC.gtf -o NC_107 merged_107.gtf

gffcompare -r NCC.gtf -o NCC_107 merged_107.gtf

gffcompare -r TGA_V5.1.Chr.gtf \
  -o TGA_V5.1.Chr_107 merged_107.gtf
```

GffCompare reports sensitivity and precision at several structural levels, including base, exon, intron, intron chain, transcript, and locus.

Because the gene annotations are supplied as references and the RNA-seq assembly is supplied as the query, the reported sensitivity and precision must be interpreted according to this comparison direction.

These statistics quantify agreement between the predicted annotations and RNA-seq-derived transcript structures. They do not independently establish the accuracy of every predicted gene model.

## 7. Running the Workflow

### 7.1 Complete workflow

To perform the full analysis from the 114 BAM files:

```bash
bash run_gffcompare_validation.sh full \
  /path/to/BAM_directory \
  /path/to/NC.gtf \
  /path/to/NCC.gtf \
  /path/to/TGA_V5.1.Chr.gtf \
  ./working_results
```

This command performs individual transcript assembly, excludes the seven predefined samples, merges the remaining 107 assemblies, and executes all three GffCompare analyses.

### 7.2 Comparison-only workflow

If the merged RNA-seq transcript set is already available, the StringTie assembly and merging steps can be skipped:

```bash
bash run_gffcompare_validation.sh compare \
  /path/to/merged_107.gtf \
  /path/to/NC.gtf \
  /path/to/NCC.gtf \
  /path/to/TGA_V5.1.Chr.gtf \
  ./working_results
```

The comparison-only workflow generates the three GffCompare result sets.

All file paths are provided by the user. No original server-specific directory names are required.

## 8. Expected Structural Validation Results

The reported structural comparison results are summarized below.

All values represent sensitivity or precision percentages extracted from GffCompare v0.12.10 reports.

| Structural level | NC S/P (%) | NCC S/P (%) | TGA_V5.1 S/P (%) |
|---|---|---|---|
| Base | 72.4 / 34.9 | 73.8 / 26.8 | 71.1 / 54.0 |
| Exon | 44.0 / 27.5 | 43.0 / 20.0 | 57.8 / 43.2 |
| Intron | 65.7 / 44.3 | 65.2 / 33.8 | 79.2 / 58.3 |
| Intron chain | 17.1 / 6.6 | 20.7 / 6.3 | 34.6 / 18.2 |
| Transcript | 15.1 / 6.0 | 20.3 / 5.5 | 31.7 / 17.5 |
| Locus | 15.1 / 14.8 | 20.3 / 13.6 | 37.0 / 36.0 |

S: Sensitivity. P: Precision.

At the exon, intron, intron-chain, and transcript levels, TGA_V5.1 showed higher reference-relative sensitivity than NC and NCC.

These comparisons support improved structural agreement with RNA-seq-derived evidence, while acknowledging that sensitivity and precision depend on the annotation used as the reference and the composition of the query transcript set.

## 9. Output Files

The workflow produces the following major outputs:

| File | Description |
|---|---|
| `assemblies/*.gtf` | Sample-level StringTie transcript assemblies |
| `merged/assemblies_107.txt` | List of 107 selected GTF inputs |
| `merged/merged_107.gtf` | Merged RNA-seq transcript assembly |
| `comparison/NC_107.stats` | NC structural comparison statistics |
| `comparison/NCC_107.stats` | NCC structural comparison statistics |
| `comparison/TGA_V5.1.Chr_107.stats` | TGA_V5.1 all-transcript comparison statistics |

GffCompare also generates additional matching and tracking files, including `.tracking`, `.loci`, `.annotated.gtf`, `.tmap`, and `.refmap` files.

The Code Availability repository contains only analysis code and documentation. Output files are generated by running the workflow and are not included in the code repository.

## 10. Reproducibility Notes

The StringTie assembly and merging commands, sample exclusion list, and three GffCompare commands were recovered from the original scripts, analysis files, execution history, and GffCompare reports.

The original structural validation was conducted using:

- StringTie v2.2.1.
- A 107-sample merged RNA-seq transcript set.
- GffCompare v0.12.10.
- Three complete annotation versions (NC, NCC, and TGA_V5.1).

The expected results listed above are the original reported GffCompare statistics for the three retained annotation datasets.

The portable workflow implements the documented settings but has not yet been independently rerun end-to-end against the archived inputs. Exact reproduction requires the corresponding original BAM files, reference annotation GTFs, and software environments.

## 11. Repository Structure

```text
04_GffCompare/
├── README.md
└── run_gffcompare_validation.sh
```

Analysis results and intermediate files are not included in the code repository.
