#!/bin/bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 <db_name> <midas_sig_dir>"
    echo "Example: $0 marine midas_1.2/sigs31/"
    exit 1
fi

DBNAME="$1"
MIDAS_DIR="$2"
OUTDIR="smp/"$(dirname ${MIDAS_DIR})

mkdir -p "$OUTDIR"

DBFILE="${DBNAME}/species_catalogue_k31.sigs.gz"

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
    sourmash search --estimate-ani-ci --threshold 0.000 -k 31 "$sig" "$DBFILE" -o "$OUTFILE"
done

echo
echo "Done. Output stored in $OUTDIR/"
