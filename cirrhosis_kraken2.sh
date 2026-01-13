for f in $(ls bbduk/*_1.fastq.gz); do
        basename $f | sed 's/_1.fastq.gz//g' >> kraken.samples
done

mkdir kraken2
mkdir bracken

while IFS= read -r sample; do
        echo "Submitting Kraken job for $sample"
        sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=kraken_${sample}
#SBATCH --account=pas2276
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=kraken2/${sample}.out
#SBATCH --error=kraken2/${sample}.err

module load kraken2 2>/dev/null || true

kraken2 \
  --db /fs/ess/PAS2276/db/uhgg/v2.0/kraken2_db_uhgg_v2 \
  --paired \
  bbduk/${sample}_1.fastq.gz \
  bbduk/${sample}_2.fastq.gz \
  --threads 8 \
  --memory-mapping \
  --output kraken2/${sample}.kraken2 \
  --report kraken2/${sample}.kreport

EOF

done < kraken.samples
