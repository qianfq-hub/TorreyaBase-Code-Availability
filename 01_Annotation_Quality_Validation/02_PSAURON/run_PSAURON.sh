#!/usr/bin/env bash
set -euo pipefail

INPUT_DIR="./input"
OUTPUT_DIR="./results/PSAURON"
mkdir -p "$OUTPUT_DIR"

psauron -i "$INPUT_DIR/Tgra.nc_chr.cds" \
  -o "$OUTPUT_DIR/NC_psauron.csv" -c -v

psauron -i "$INPUT_DIR/Tgra_ncc_cds.fa" \
  -o "$OUTPUT_DIR/NCC_psauron.csv" -c -v

psauron -i "$INPUT_DIR/TGA_V5.1.cds.fa" \
  -o "$OUTPUT_DIR/TGA_V5.1_psauron.csv" -c -v

psauron -i "$INPUT_DIR/TGA_V5.1_longest.cds.fa" \
  -o "$OUTPUT_DIR/TGA_V5.1_longest_psauron.csv" -c -v
