
#!/usr/bin/env bash
set -euo pipefail

# BUSCO v6.0.0
# Lineage: Gymnosperm_odb10
# Mode: proteins

INPUT_DIR="${1:-./input}"
LINEAGE_DIR="${2:-./Gymnosperm_odb10}"
OUTPUT_DIR="${3:-./results/BUSCO}"

mkdir -p "$OUTPUT_DIR"

busco -i "$INPUT_DIR/Tgra_nc.pep" \
  -m proteins -l "$LINEAGE_DIR" \
  -o NC_busco6 --out_path "$OUTPUT_DIR" --offline -c 8

busco -i "$INPUT_DIR/Tgra_ncc_pep.fa" \
  -m proteins -l "$LINEAGE_DIR" \
  -o NCC_busco6 --out_path "$OUTPUT_DIR" --offline -c 8

busco -i "$INPUT_DIR/TGA_V5.1.pep.fa" \
  -m proteins -l "$LINEAGE_DIR" \
  -o TGA_V5.1_Gymnosperm_odb10 --out_path "$OUTPUT_DIR" --offline -c 8

busco -i "$INPUT_DIR/TGA_V5.1_longest.pep.fa" \
  -m proteins -l "$LINEAGE_DIR" \
  -o TGA_V5.1_longest_Gymnosperm_odb10 --out_path "$OUTPUT_DIR" --offline -c 8

