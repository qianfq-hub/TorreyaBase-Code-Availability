#!/usr/bin/env bash
set -euo pipefail

# StringTie v2.2.1 + GffCompare v0.12.10
# Usage:
# bash run_gffcompare_validation.sh full BAM_DIR NC.gtf NCC.gtf TGA.gtf OUT_DIR
# bash run_gffcompare_validation.sh compare MERGED_107.gtf NC.gtf NCC.gtf TGA.gtf OUT_DIR

if (( $# != 6 )); then
    echo "Usage: bash $0 {full|compare} BAM_DIR_OR_MERGED NC.gtf NCC.gtf TGA.gtf OUT_DIR" >&2
    exit 1
fi

MODE="$1"
SOURCE="$2"
NC="$3"
NCC="$4"
TGA="$5"
OUT="$6"

mkdir -p "$OUT"/{assemblies,merged,comparison,logs}

for f in "$NC" "$NCC" "$TGA"; do
    [[ -s "$f" ]] || { echo "Missing reference GTF: $f" >&2; exit 1; }
done

if [[ "$MODE" == "full" ]]; then
    [[ -d "$SOURCE" ]] || { echo "Missing BAM directory: $SOURCE" >&2; exit 1; }

    mapfile -d '' BAMS < <(find "$SOURCE" -maxdepth 1 -name '*.bam' -type f -print0 | sort -z)
    (( ${#BAMS[@]} == 114 )) || {
        echo "Expected 114 BAM files; found ${#BAMS[@]}" >&2
        exit 1
    }

    # Step 1. Reference-annotation-free transcript assembly.
    # Four parallel processes; 10 threads per process.
    export OUT
    printf '%s\0' "${BAMS[@]}" | xargs -0 -r -P 4 -n 1 bash -c '
        set -euo pipefail
        bam="$1"
        sample=$(basename "$bam" .bam)
        gtf="$OUT/assemblies/$sample.gtf"
        tmp="$OUT/assemblies/$sample.partial.gtf"
        log="$OUT/logs/$sample.log"

        if [[ -s "$gtf" ]]; then
            echo "SKIP: $sample"
            exit 0
        fi

        if [[ -e "$gtf" || -e "$tmp" ]]; then
            echo "Incomplete output exists: $sample" >&2
            exit 1
        fi

        stringtie "$bam" -p 10 -a 10 -j 1 -o "$tmp" 2>"$log"

        if [[ ! -s "$tmp" ]] || ! grep -qm1 $'\''\ttranscript\t'\'' "$tmp"; then
            echo "Invalid GTF: $sample" >&2
            exit 1
        fi

        mv "$tmp" "$gtf"
        echo "DONE: $sample"
    ' _

    # Step 2. Exclude seven predefined tissue samples.
    EXCLUDE=(gen jing qingguo qingpi ye zhongke zhongren)
    LIST="$OUT/merged/assemblies_107.txt"
    : > "$LIST"

    for bam in "${BAMS[@]}"; do
        sample=$(basename "$bam" .bam)
        skip=0
        for excluded in "${EXCLUDE[@]}"; do
            if [[ "$sample" == "$excluded" ]]; then
                skip=1
                break
            fi
        done
        if (( !skip )); then
            gtf="$OUT/assemblies/$sample.gtf"
            [[ -s "$gtf" ]] || { echo "Missing assembly: $gtf" >&2; exit 1; }
            printf '%s\n' "$gtf" >> "$LIST"
        fi
    done

    [[ $(wc -l < "$LIST") -eq 107 ]] || {
        echo "Expected 107 selected GTF files" >&2
        exit 1
    }

    # Step 3. Merge 107 independent transcript assemblies.
    MERGED="$OUT/merged/merged_107.gtf"
    if [[ ! -s "$MERGED" ]]; then
        stringtie --merge -p 20 -o "$MERGED" "$LIST"
    fi

elif [[ "$MODE" == "compare" ]]; then
    MERGED="$SOURCE"
else
    echo "Unknown mode: $MODE" >&2
    exit 1
fi

[[ -s "$MERGED" ]] || { echo "Missing merged GTF: $MERGED" >&2; exit 1; }

# Step 4. Compare each reference annotation with the merged RNA-seq assembly.
gffcompare -r "$NC" -o "$OUT/comparison/NC_107" "$MERGED"
gffcompare -r "$NCC" -o "$OUT/comparison/NCC_107" "$MERGED"
gffcompare -r "$TGA" -o "$OUT/comparison/TGA_V5.1.Chr_107" "$MERGED"

echo "GffCompare structural validation completed."
echo "Results: $OUT/comparison"
