#!/bin/bash
set -euo pipefail

BASEDIR="$1"      # e.g., /fs/project/bradley.720/db/midas/midas_db_v1.2/rep_genomes/
OUTDIR="$2"       # e.g., midas/fasta/

mkdir -p "$OUTDIR"

echo "Symlinking MIDAS rep_genomes from: $BASEDIR"
echo

find "$BASEDIR" -mindepth 1 -maxdepth 1 -type d | while read -r speciesdir; do
    dirname=$(basename "$speciesdir")
    infile="$speciesdir/genome.fna.gz"
    outfile="$OUTDIR/${dirname}.fna.gz"

    if [[ ! -f "$infile" ]]; then
        echo "[skip] No genome.fna.gz inside $speciesdir"
        continue
    fi

    if [[ -e "$outfile" ]]; then
        echo "[skip] $outfile already exists"
        continue
    fi

    echo "[link] $infile → $outfile"
    ln -s "$infile" "$outfile"
done

echo "" && echo "Done."

