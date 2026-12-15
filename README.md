# TorreyaBase: Code Availability

This repository contains the computational workflows and analysis scripts used for data processing, quality assessment, and technical validation in the **TorreyaBase** project, an integrated genomic, transcriptomic, and metabolomic resource for *Torreya grandis*.

The repository is organized into four independent modules covering genome annotation quality assessment, metabolomics quality assessment, RNA-seq quality assessment and visualization, and RNA-seq data processing.

## Repository Structure

```text
TorreyaBase_Code_Availability/
├── README.md
├── 01_Annotation_Quality_Validation/
├── 02_Metabolomics_Quality_Validation/
├── 03_RNAseq_Quality_Validation/
└── 04_RNAseq_Processing_Pipeline/
```

## Modules

| Directory | Description |
|---|---|
| `01_Annotation_Quality_Validation/` | Scripts for evaluating the quality and transcriptomic support of the TGA_V5.1 genome annotation |
| `02_Metabolomics_Quality_Validation/` | Scripts for metabolomics quality assessment, including QC-based signal reproducibility, D-ratio analysis, and PCA |
| `03_RNAseq_Quality_Validation/` | Python and R scripts for RNA-seq quality assessment, gene expression detection, PCA, biological replicate correlations, and hierarchical clustering heatmaps |
| `04_RNAseq_Processing_Pipeline/` | Containerized workflows for RNA-seq read quality control, reference-genome alignment, and gene expression quantification |

Each module contains its own documentation describing the required inputs, software dependencies, execution commands, and generated outputs.

## Usage

The four modules can be used independently according to the analysis required.

For detailed instructions, refer to the corresponding module README:

- [Annotation Quality Validation](01_Annotation_Quality_Validation/README.md)
- [Metabolomics Quality Validation](02_Metabolomics_Quality_Validation/README.md)
- [RNA-seq Quality Validation](03_RNAseq_Quality_Validation/README.md)
- [RNA-seq Processing Pipeline](04_RNAseq_Processing_Pipeline/README.md)

Software requirements and execution procedures are provided within each module. The RNA-seq processing workflow uses containerized tools, while the downstream visualization scripts use Python and R.

## Input Data

The analyses use the published *T. grandis* reference genome and associated annotation resources, together with transcriptomic and metabolomic datasets described in the TorreyaBase Data Descriptor.

The transcriptomic resource includes **114 RNA-seq samples**, and the metabolomic resource includes **71 independent seed-kernel samples**, with seven pooled quality-control injections.

The RNA-seq and metabolomics datasets are independent and are not assumed to have one-to-one sample correspondence.

Processed data required to execute the analysis scripts, including the gene-level TPM expression matrix, RNA-seq quality-control statistics, metabolite abundance matrices, and relevant sample metadata, are provided through the associated data repository or included within the relevant module.

Large sequencing and mass spectrometry datasets are not duplicated in this code repository.

Refer to the Data Availability section of the accompanying manuscript for information on accessing the datasets and reference resources.

## Outputs

Depending on the module, the workflows generate quality-control statistics, analysis summaries, intermediate data tables, and publication figures.

Visualization scripts support standard output formats, including PNG, PDF, and SVG, where applicable.

Details of the output files and their interpretation are provided in the module-specific README files.

## Related Resources

- [TorreyaBase database](https://www.gymnogenomics.org.cn/TorreyaBase/)
- **Companion dataset:** TorreyaBase: Genomic, transcriptomic and metabolomic resources for *Torreya grandis*. Figshare (reserved DOI: `10.6084/m9.figshare.35183113`).

## Citation

If you use these workflows or scripts, cite the [TorreyaBase code repository](https://github.com/qianfq-hub/TorreyaBase-Code-Availability) and include the commit hash of the version you used. If you also use the companion dataset, cite its Figshare record separately.

## License

No repository-wide license has been specified. Third-party software is subject to its respective licenses.
