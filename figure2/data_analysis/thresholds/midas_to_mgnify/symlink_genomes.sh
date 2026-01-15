#!/bin/bash
set -euo pipefail

BASE=$1
OUTDIR=$2

echo "Linking genomes from: $BASE"
echo "Skipping existing links; excluding pan-genomes"
echo

mkdir -p "$OUTDIR"

find "$BASE" -type f -name "*.fna" \
  ! -iname "*pan*genome*.fna" \
| while read -r genome; do
    id=$(basename "$genome" .fna)
    out="$OUTDIR/$id.fna"

    if [[ -e "$out" ]]; then
        # Already linked → skip quietly
        continue
    fi

    ln -s "$genome" "$out"
done

echo
echo "Total genomes linked: $(ls "$OUTDIR" | wc -l)"
echo "Done."
