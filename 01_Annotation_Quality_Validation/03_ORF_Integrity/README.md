# ORF integrity assessment and length-threshold analysis

This module reproduces the strict open reading frame (ORF) assessment and the CDS length-threshold statistics used in Figure 2d. The workflow regenerates the ORF results directly from the released GFF/GFF3 annotation and CDS FASTA files. The resulting tables are also provided in the companion data release for comparison; they are not required as input.

## Requirements

- Bash and sed
- Python 3
- NumPy and pandas (required by `summarize_ORF.py`)

The released CDS FASTA files are the sequence inputs for this analysis.
There is no need to extract CDS sequences again from the reference genome.

## Run the analysis

The example below assumes that `TorreyaBase_Code_Availability/` and
`TorreyaBase_Data_Availability/` are located in the same parent directory.
Run the commands from that parent directory. Use a new output directory
to avoid overwriting earlier results.

```bash
set -eu

CODE="TorreyaBase_Code_Availability/01_Annotation_Quality_Validation/03_ORF_Integrity"
DATA="TorreyaBase_Data_Availability/01_Genome_and_Annotation"
OUT="orf_reproduction"

mkdir "$OUT"

# In NCC, 620 transcript identifiers use the prefix Tgra_ptg in the CDS
# FASTA and Tgra_PTG in the GFF. Match the GFF spelling in a working copy.
# This command changes only FASTA headers, not nucleotide sequences.
sed 's/^>Tgra_ptg/>Tgra_PTG/' \
  "$DATA/NCC/Tgra_ncc_cds.fa" > "$OUT/NCC.cds.idmatched.fa"

# Generate the per-transcript assessments and summaries for all three versions.
bash "$CODE/run_ORF_validation.sh" \
  "$DATA/NC/Tgra.chr.gff"        "$DATA/NC/Tgra.nc_chr.cds" \
  "$DATA/NCC/Tgra_ncc.gff"       "$OUT/NCC.cds.idmatched.fa" \
  "$DATA/TGA_V5.1/TGA_V5.1.Chr.gff3" "$DATA/TGA_V5.1/TGA_V5.1.cds.fa" \
  "$OUT/results"

# Calculate the counts and percentages used for Figure 2d.
python3 "$CODE/summarize_ORF.py" \
  --data-dir "$OUT/results" \
  --out-dir "$OUT/statistics"
```

## Analysis criteria

`check_strict_ORF.py` classifies a CDS as containing a complete ORF if it
starts with ATG, ends with TAA, TAG, or TGA, has a length divisible by
three, contains no internal in-frame stop codons, and contains only A, C,
G, and T. The completeness assessment itself has no minimum protein-length
threshold. For the length-threshold analysis, the terminal stop codon is
excluded from the encoded protein length.

`summarize_ORF.py` evaluates four sets: NC, NCC, all TGA_V5.1 CDSs, and
one representative CDS per TGA_V5.1 gene. Representatives are selected
from all isoforms before ORF filtering. The longest CDS is retained; ties
are resolved by ascending transcript identifier. At each threshold, the
denominator is the total number of CDSs in the corresponding set, not
just the number with complete ORFs.

## Outputs

- `results/`: per-transcript ORF assessments and summary tables generated
  by `check_strict_ORF.py`.
- `statistics/ORF_CDS_threshold_all_points.tsv`: source data for the
  Figure 2d curves. To plot the panel, use thresholds from 30 to 500 aa,
  with `minimum_length_aa` on the x-axis, `passing_percent` on the y-axis,
  and one curve per `annotation`.
- `statistics/ORF_CDS_threshold_selected_values.tsv`: counts and
  percentages at selected thresholds.
- `statistics/TGA_V5.1_longest_CDS_representatives.tsv`: identifiers of
  the selected representative transcripts.

The scripts produce the numerical source data for Figure 2d, not the
assembled publication figure.