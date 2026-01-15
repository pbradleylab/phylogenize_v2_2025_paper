#!/bin/bash
set -euo pipefail

BASE=$1
OUTDIR=$2

echo "Scanning for fasta files under: $BASE"
echo

mkdir -p "$OUTDIR"
find "$BASE" -type f -name "*.fna" | while read -r genome; do
    fname=$(basename "$genome" .fna)   # remove .fna extension
    out_sig="$OUTDIR/${fname}.sig.gz"

    # If file already exists, skip
    if [[ -e "$out_sig" ]]; then
        echo "[skip] $out_sig exists"
        continue
    fi

    echo "[sketch] $genome → $out_sig"

    sourmash sketch dna "$genome" \
        -p k=31,scaled=1000 \
        -o "$out_sig"
done

echo
echo "Done sketching from '$BASE'"
