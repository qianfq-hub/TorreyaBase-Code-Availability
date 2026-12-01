
#!/usr/bin/env bash
set -euo pipefail

# Usage:
# bash run_ORF_validation.sh NC.gff3 NC.cds.fa NCC.gff3 NCC.cds.fa TGA.gff3 TGA.cds.fa [output_dir]

if (( $# < 6 )); then
    echo "Usage: bash $0 NC.gff3 NC.cds.fa NCC.gff3 NCC.cds.fa TGA.gff3 TGA.cds.fa [output_dir]"
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_DIR="${7:-$SCRIPT_DIR/results}"
mkdir -p "$OUT_DIR"

python3 "$SCRIPT_DIR/check_strict_ORF.py" \
  --gff "$1" --cds "$2" --name NC --outdir "$OUT_DIR" --min-aa 30

python3 "$SCRIPT_DIR/check_strict_ORF.py" \
  --gff "$3" --cds "$4" --name NCC --outdir "$OUT_DIR" --min-aa 30

python3 "$SCRIPT_DIR/check_strict_ORF.py" \
  --gff "$5" --cds "$6" --name TGA_V5.1 --outdir "$OUT_DIR" --min-aa 30

echo "All strict ORF assessments completed."

