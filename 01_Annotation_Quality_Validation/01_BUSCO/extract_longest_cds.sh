
#!/usr/bin/env bash
set -euo pipefail

# Extract the longest-CDS representative transcript per gene.
# Required tools: AGAT and gffread.

TGA_GFF="${1:?Usage: bash extract_longest_cds.sh annotation.gff3 genome.fa [output_dir]}"
GENOME="${2:?Please provide the reference genome FASTA}"
EXTRACT_DIR="${3:-./results/Longest_CDS}"

mkdir -p "$EXTRACT_DIR"

# Step 1. Retain the transcript with the longest CDS per gene.
agat_sp_keep_longest_isoform.pl \
  --gff "$TGA_GFF" \
  -o "$EXTRACT_DIR/TGA_V5.1_longest.gff3"

# Step 2. Extract the corresponding CDS and protein sequences.
gffread "$EXTRACT_DIR/TGA_V5.1_longest.gff3" \
  -g "$GENOME" \
  -x "$EXTRACT_DIR/TGA_V5.1_longest.cds.fa" \
  -y "$EXTRACT_DIR/TGA_V5.1_longest.pep.fa"

