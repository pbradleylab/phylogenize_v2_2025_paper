#!/bin/bash
set -euo pipefail

BASE=$1
OUTDIR=$2

echo "Scanning for GFF3 files under: $BASE"
echo

find "$BASE" -type f -name "*.gff.gz" | while read -r gff; do
    fname=$(basename "$gff" .gff.gz)
    out_fa=$OUTDIR/"${fname}.fna"

    if [[ -s "$out_fa" ]]; then
        echo "[skip]   $out_fa already exists"
        continue
    fi
    
    echo "[extract] $gff → $out_fa"
    gunzip -c "$gff" \
        | awk '/##FASTA/{flag=1; next} flag' \
        > "$out_fa"
    if [[ ! -s "$out_fa" ]]; then
        echo "  [warning] Extracted FASTA is empty for $gff"
        rm -f "$out_fa"
    fi
done

echo "" && echo "Done extracting FASTA from all GFF3 genomes."
