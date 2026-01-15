#!/bin/bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <db_name> <db_sig_dir>"
    echo "Example: $0 db db/sigs31/"
    echo "Example: $0 db db/sigs31/"
    exit 1
fi

DBNAME="$1"
MIDAS_DIR="$2"
OUTDIR="$3"

mkdir -p "$OUTDIR"

DBFILE="${DBNAME}/all_genomes_k31.sigs.gz"

if [[ ! -e "$DBFILE" ]]; then
    echo "ERROR: Database file not found: $DBFILE"
    exit 1
fi

mkdir -p "${OUTDIR}/$DBNAME/"
echo "Using database: $DBFILE"
echo "Searching each MIDAS signature in: $MIDAS_DIR"
echo

for sig in ${MIDAS_DIR}/*.sig.gz; do
    sig_name=$(basename "$sig" .sig.gz)
    OUTFILE="${OUTDIR}/$DBNAME/${sig_name}__vs__${DBNAME}.txt"

    if [[ -s "$OUTFILE" ]]; then
        echo "[skip] $OUTFILE exists"
        continue
    fi

    echo "[search] $sig_name → $DBNAME"
    sourmash search --estimate-ani --threshold 0.00 "$sig" "$DBFILE" -o "$OUTFILE"
done

echo
echo "Done. Output stored in $OUTDIR/"
