# This script is designed to run braken for cirrhosis samples after running the kraken2.sh
# via slurm. dropped.txt are samples identified as poor quality and were removed from the 
# analysis due to low read counts.
while IFS= read -r sample; do
          echo "Submitting Bracken job for $sample"

            sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=bracken_${sample}
#SBATCH --account=pas2276
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1:00:00
#SBATCH --output=bracken/${sample}.out
#SBATCH --error=bracken/${sample}.err

module load bracken 2>/dev/null || true

bracken \
  -d uhgg/v2.0/kraken2_db_uhgg_v2 \
  -i kraken2/${sample}.kreport \
  -o bracken/${sample}_bracken_species.tsv \
  -r 150 \
  -l S \
  -t 8

EOF

done < kraken.samples

cut -f1 filt_read_counts/dropped.txt -d' ' | sed 's/_1//g' | sed 's/_2//g' > dropped.txt
for f in $(cat dropped.txt)
do
        mv bracken/$f* do_not_use_bracken/
        mv kraken2/$f* do_not_use_kraken/
done

# Merge the bracken results after removing low read files above.
python map.py
