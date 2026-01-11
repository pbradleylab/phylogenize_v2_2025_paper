cd scripts/MIDAS/
conda activate midas
export PYTHONPATH=$PYTHONPATH:/home/user/scripts/MIDAS
export PATH=$PATH:/home/user/scripts/MIDAS/scripts
export MIDAS_DB=/fs/project/user/db/midas_db_v1.2
# Weird samtools error fix between HPC partitions...
mv /home/user/scripts/MIDAS/bin/Linux/samtools \
   /home/user/scripts/MIDAS/bin/Linux/samtools.openssl10
ln -s "$CONDA_PREFIX/bin/samtools" \
      /home/kananen.13/scripts/MIDAS/bin/Linux/samtools
for f in $(ls ocean/*_1.fastq.gz);
do
	name=$(basename $f | sed 's/_1.fastq.gz//g')
	echo $name
	echo python scripts/run_midas.py species tran_midas1_ocean/$name -1 ocean/$name"_1.fastq.gz" -2 ocean/$name"_2.fastq.gz" -t 1
done
for f in $(ls mouse/fasting/*.fastq.gz);
do
	name=$(basename $f | sed 's/.fastq.gz//g')
	echo $name
	python scripts/run_midas.py species tran_midas1_mice_fasting/$name -1 mouse/fasting/$name".fastq.gz" -t 40
done
for f in $(ls mouse/metaphlan_redo_trimm/*_1.fastq.gz);
do
	name=$(basename $f | sed 's/_1.fastq.gz//g')
	echo $name
	python scripts/run_midas.py species tran_midas1_mice_metaphlan/$name -1 mouse/metaphlan_redo_trimm/$name"_1.fastq.gz" -2 mouse/metaphlan_redo_trimm/$name"_2.fastq.gz" -t 40
done
for f in $(ls mouse/metaphlan/*_1.fastq.gz);
do
	name=$(basename $f | sed 's/_1.fastq.gz//g')
	echo $name
	echo python scripts/run_midas.py species tran_midas1_mice_metaphlan/$name -1 mouse/metaphlan/$name"_1.fastq.gz" -2 mouse/metaphlan/$name"_2.fastq.gz" -t 40 >> metaphlan.sh
done

for f in pb_kraken_cirrhosis/*.kreport; do
    name=$(basename "$f" .kreport)
    unmapped=$(awk '$4=="U" {print $2}' "$f")
    mapped=$(awk '$4!="U" && $4!="R" {sum+=$3} END {print sum+0}' "$f")
    total=$(( unmapped + mapped ))
    pct=$(awk -v m="$mapped" -v t="$total" \
        'BEGIN { if (t>0) printf "%.2f", (m/t)*100; else print "NA" }')

    echo -e "$name\t$total\t$unmapped\t$mapped\t$pct" \
    >> kraken2_summary_cirrhosis.tsv
done

INPUT="kraken2_summary_cirrhosis.tsv"
MIDAS_DIR="pb_midas1_cirrhosis"
OUTPUT="kraken2_midas1_summary_cirrhosis.tsv"
echo -e "sample\ttotal_reads\tkraken2_unmapped\tkraken2_mapped\tkraken2_pct\tmidas1_mapped\tmidas1_pct" \
> "$OUTPUT"
while read -r sample total unmapped kraken_mapped kraken_pct; do
    midas_file="${MIDAS_DIR}/${sample}/species/species_profile.txt"
    if [[ -f "$midas_file" ]]; then
        # sum MIDAS species reads
        midas1=$(awk 'NR>1 {sum += $2} END {print sum+0}' "$midas_file")

        # MIDAS % of total reads
        midas_pct=$(awk -v m="$midas1" -v t="$total" \
            'BEGIN { printf "%.6f", (m/t)*100 }')

    else
        midas1="NA"
        midas_pct="NA"
    fi

    echo -e "${sample}\t${total}\t${unmapped}\t${kraken_mapped}\t${kraken_pct}\t${midas1}\t${midas_pct}" \
    >> "$OUTPUT"
done < "$INPUT"


for f in tran_kraken_ocean/*.kreport; do
    name=$(basename "$f" .kreport)
    if [[ "$name" =~ [0-9]+$ ]]; then
        unmapped=$(awk '$4=="U" {print $2}' "$f")
        mapped=$(awk '$4!="U" && $4!="R" {sum += $3} END {print sum+0}' "$f")
        total=$(( unmapped + mapped ))
        pct=$(awk -v m="$mapped" -v t="$total" \
            'BEGIN { if (t>0) printf "%.2f", (m/t)*100; else print "NA" }')
        echo -e "$name\t$total\t$unmapped\t$mapped\t$pct" \
        >> kraken2_summary_ocean.tsv
    fi
done


INPUT="kraken2_summary_ocean.tsv"
MIDAS_DIR="tran_midas1_ocean"
OUTPUT="kraken2_midas1_summary_ocean.tsv"

echo -e "sample\ttotal_reads\tkraken2_unmapped\tkraken2_mapped\tkraken2_pct\tmidas1_mapped\tmidas1_pct" \
> "$OUTPUT"
while read -r sample total unmapped kraken_mapped kraken_pct; do
    midas_file="${MIDAS_DIR}/${sample}/species/species_profile.txt"
    if [[ -f "$midas_file" ]]; then
        # sum MIDAS species reads
        midas1=$(awk 'NR>1 {sum += $2} END {print sum+0}' "$midas_file")

        # MIDAS % of total reads
        midas_pct=$(awk -v m="$midas1" -v t="$total" \
            'BEGIN { printf "%.6f", (m/t)*100 }')

    else
        midas1="NA"
        midas_pct="NA"
    fi

    echo -e "${sample}\t${total}\t${unmapped}\t${kraken_mapped}\t${kraken_pct}\t${midas1}\t${midas_pct}" \
    >> "$OUTPUT"
done < "$INPUT"


for f in tran_kraken_mice/*.kreport; do
    name=$(basename "$f" .kreport)
    if [[ "$name" =~ [0-9]+$ ]]; then
        unmapped=$(awk '$4=="U" {print $2}' "$f")
        mapped=$(awk '$4!="U" && $4!="R" {sum += $3} END {print sum+0}' "$f")
        total=$(( unmapped + mapped ))
        pct=$(awk -v m="$mapped" -v t="$total" 'BEGIN { if (t>0) printf "%.2f", (m/t)*100; else print "NA" }')
        echo -e "$name\t$total\t$unmapped\t$mapped\t$pct" >> kraken2_summary_mouse.tsv
    fi
done

INPUT="kraken2_summary_mouse.tsv"
MIDAS_DIR="tran_midas1_mice"
OUTPUT="kraken2_midas1_summary_mouse.tsv"

echo -e "sample\ttotal_reads\tkraken2_unmapped\tkraken2_mapped\tkraken2_pct\tmidas1_mapped\tmidas1_pct" \
> "$OUTPUT"
while read -r sample total unmapped kraken_mapped kraken_pct; do
    midas_file="${MIDAS_DIR}/${sample}/species/species_profile.txt"
    if [[ -f "$midas_file" ]]; then
        # sum MIDAS species reads
        midas1=$(awk 'NR>1 {sum += $2} END {print sum+0}' "$midas_file")

        # MIDAS % of total reads
        midas_pct=$(awk -v m="$midas1" -v t="$total" \
            'BEGIN { printf "%.6f", (m/t)*100 }')

    else
        midas1="NA"
        midas_pct="NA"
    fi

    echo -e "${sample}\t${total}\t${unmapped}\t${kraken_mapped}\t${kraken_pct}\t${midas1}\t${midas_pct}" \
    >> "$OUTPUT"
done < "$INPUT"
