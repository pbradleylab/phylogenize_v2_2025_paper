#!/usr/bin/env bash
set -euo pipefail

# Environment setup.
cd scripts/MIDAS
conda activate midas
# Replace with paths that are for your working directory not these.
export MIDAS_DB="/fs/project/user/db/midas_db_v1.2"
export PYTHONPATH="${PYTHONPATH}:/home/user/scripts/MIDAS"
export PATH="${PATH}:/home/user/scripts/MIDAS/scripts"
# Fix a annoying samtools binary mismatch on mixed HPC partitions.
mv /home/user/scripts/MIDAS/bin/Linux/samtools \
       /home/user/scripts/MIDAS/bin/Linux/samtools.openssl10
ln -sf "${CONDA_PREFIX}/bin/samtools" \
       /home/user/scripts/MIDAS/bin/Linux/samtools

run_midas_species_pe () {
    local sample="$1"
    local outdir="$2"
    local r1="$3"
    local r2="$4"
    local threads="$5"
    python scripts/run_midas.py species \
        "${outdir}/${sample}" \
        -1 "${r1}" -2 "${r2}" \
        -t "${threads}"
}

run_midas_species_se () {
    local sample="$1"
    local outdir="$2"
    local r1="$3"
    local threads="$4"
    python scripts/run_midas.py species \
        "${outdir}/${sample}" \
        -1 "${r1}" \
        -t "${threads}"
}

summarize_kraken () {
    local indir="$1"
    local outfile="$2"
    : > "${outfile}"
    for f in "${indir}"/*.kreport; do
        sample=$(basename "${f}" .kreport)
        unmapped=$(awk '$4=="U" {print $2}' "${f}")
        species=$(awk '$4=="S" || $4=="R7" {sum+=$3} END {print sum+0}' "${f}")
        mapped=$(awk '$4!="U" && $4!="R" {sum+=$3} END {print sum+0}' "${f}")
        total=$(( unmapped + mapped ))
        pct=$(awk -v m="${species}" -v t="${total}" \
            'BEGIN { if (t>0) printf "%.2f", (m/t)*100; else print "NA" }')
        printf "%s\t%d\t%d\t%d\t%s\n" \
            "${sample}" "${total}" "${unmapped}" "${species}" "${pct}" \
            >> "${outfile}"
    done
}

merge_kraken_midas () {
    local kraken_file="$1"
    local midas_dir="$2"
    local outfile="$3"

    echo -e "sample\ttotal_reads\tkraken2_unmapped\tkraken2_mapped\tkraken2_pct\tmidas1_mapped\tmidas1_pct" \
        > "${outfile}"
    while read -r sample total unmapped kraken_mapped kraken_pct; do
        midas_file="${midas_dir}/${sample}/species/species_profile.txt"
        if [[ -f "${midas_file}" ]]; then
            midas_mapped=$(awk 'NR>1 {sum+=$2} END {print sum+0}' "${midas_file}")
            midas_pct=$(awk -v m="${midas_mapped}" -v t="${total}" \
                'BEGIN { if (t>0) printf "%.6f", (m/t)*100; else print "NA" }')
        else
            midas_mapped="NA"
            midas_pct="NA"
        fi
        printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
            "${sample}" "${total}" "${unmapped}" \
            "${kraken_mapped}" "${kraken_pct}" \
            "${midas_mapped}" "${midas_pct}" \
            >> "${outfile}"
    done < "${kraken_file}"
}

# Ocean (paired-end, single-threaded)
for r1 in ocean/*_1.fastq.gz; do
    sample=$(basename "${r1}" _1.fastq.gz)
    run_midas_species_pe \
        "${sample}" tran_midas1_ocean \
        "ocean/${sample}_1.fastq.gz" \
        "ocean/${sample}_2.fastq.gz" \
        40
done
# Mouse MetaPhlAn redo (paired-end). Some of the fastq files were originally truncated so we ensure 
# that we are using complete files for this analysis post trimming.
for r1 in mouse/metaphlan_redo_trimm/*_1.fastq.gz; do
    sample=$(basename "${r1}" _1.fastq.gz)
    run_midas_species_pe \
        "${sample}" tran_midas1_mice_metaphlan \
        "mouse/metaphlan_redo_trimm/${sample}_1.fastq.gz" \
        "mouse/metaphlan_redo_trimm/${sample}_2.fastq.gz" \
        40
done

# Generate Kraken2 summaries.
summarize_kraken pb_kraken_cirrhosis kraken2_summary_cirrhosis.tsv
summarize_kraken tran_kraken_ocean      kraken2_summary_ocean.tsv
summarize_kraken tran_kraken_mice       kraken2_summary_mouse.tsv

# Merge the Kraken2 and MIDAS data.
merge_kraken_midas \
    kraken2_summary_cirrhosis.tsv \
    pb_midas1_cirrhosis \
    kraken2_midas1_summary_cirrhosis.tsv
merge_kraken_midas \
    kraken2_summary_ocean.tsv \
    tran_midas1_ocean \
    kraken2_midas1_summary_ocean.tsv
merge_kraken_midas \
    kraken2_summary_mouse.tsv \
    tran_midas1_mice \
    kraken2_midas1_summary_mouse.tsv
