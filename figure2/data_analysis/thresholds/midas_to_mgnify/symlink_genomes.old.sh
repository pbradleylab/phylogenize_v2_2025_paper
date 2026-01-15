#!/bin/bash
set -euo pipefail

BASE=$1
OUTDIR=$2

echo "Scanning for fasta files under: $BASE"
echo

mkdir -p "$OUTDIR"
find "$BASE" -type f -name "*.fna" | while read -r genome; do
    fname=$(basename "$genome")
    out_fa="$OUTDIR/$fname"

    # If file already exists, skip
    if [[ -e "$out_fa" ]]; then
        echo "[skip] $out_fa exists"
        continue
    fi

    ln -s "$genome" "$out_fa"
    echo "[link] $genome → $out_fa"
done

echo "" && echo "Done symlinking from '$BASE'"
