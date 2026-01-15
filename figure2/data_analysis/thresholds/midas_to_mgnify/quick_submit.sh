#!/bin/bash

SIGDIR="midas_2.1/sigs30"
OUTDIR="midas_1.2/smp/pig-gut"
DB="pig-gut/species_catalogue_k31.sigs.gz"

mkdir -p "$OUTDIR"

for sig in "$SIGDIR"/*.sig.gz; do
    base=$(basename "$sig" .sig.gz)
    outfile="$OUTDIR/${base}.csv"

    # Skip if result already exists
    if [[ -s "$outfile" ]]; then
        echo "[skip] $outfile exists"
        continue
    fi

    echo "[submit] $base"

    sbatch --job-name="$base" --cpus-per-task=1 --mem=4G --time=2-00:00:00 <<EOF
#!/bin/bash
set -euo pipefail

echo "Running sourmash for $sig"

sourmash search \
    --threshold 0.0 \
    --estimate-anicli \
    "$sig" \
    "$DB" \
    -o "$outfile"

EOF

done
