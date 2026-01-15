#!/bin/bash
# set -euo pipefail

# Make sketches of mgnify individually
sourmash sig split human-gut/species_catalogue_k31.sigs.gz human-gut/sigs31/
sourmash sig split mouse-gut/species_catalogue_k31.sigs.gz mouse-gut/sigs31/
sourmash sig split marine/species_catalogue_k31.sigs.gz marine/sigs31/

# Get similarity
for sig in $(ls human-gut/sigs31/*.sig.gz)
do
    base=$(basename "$sig" .sig.gz)
    out="smp/human-gut/${base}__vs__human-gut.txt"
    [[ -e "$out" ]] && echo "[skip] $base" && continue
    sbatch -c 1 --mem=32G --time=0:30:00  --job-name="$base" --wrap="sourmash search --threshold 0.0 --estimate-ani $sig globdb/species_catalogue_k31.sigs.gz -o $out"
done
for sig in $(ls mouse-gut/sigs31/*.sig.gz)
do
    base=$(basename "$sig" .sig.gz)
    out="smp/mouse-gut/${base}__vs__mouse-gut.txt"
    [[ -e "$out" ]] && echo "[skip] $base" && continue
    sbatch -c 1 --mem=32G --time=0:30:00  --job-name="$base" --wrap="sourmash search --threshold 0.0 --estimate-ani $sig globdb/species_catalogue_k31.sigs.gz -o $out"
done
for sig in $(ls marine/sigs31/*.sig.gz)
do
    base=$(basename "$sig" .sig.gz)
    out="smp/marine/${base}__vs__marine.txt"
    [[ -e "$out" ]] && echo "[skip] $base" && continue
    sbatch -c 1 --mem=32G --time=0:30:00  --job-name="$base" --wrap="sourmash search --threshold 0.0 --estimate-ani $sig globdb/species_catalogue_k31.sigs.gz -o $out"
done

#bash midas_search_single_db.sh globdb human-gut/sigs31/
#bash midas_search_single_db.sh globdb mouse-gut/sigs31/
#bash midas_search_single_db.sh globdb marine/sigs31/


