#!/bin/bash
set -euo pipefail

# Extract fasta from all the representative genomes
bash extract_fasta_from_gff3.sh /fs/project/bradley.720/db/uhgp/v2.0.2/all_genomes/ human-gut/fasta/
bash extract_fasta_from_gff3.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/mouse-gut/v1.0/all_genomes/ mouse-gut/fasta/
bash extract_fasta_from_gff3.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/marine/v2.0/all_genomes/ marine/fasta/

# Make one large sig.gz file for the fasta files in each of the use case organisms - human-gut, mouse-gut, marine
# Sourmash recommends k=31 for species level resolution so that is what we do
sourmash sketch dna mouse-gut/fasta/*.fna -p k=31,scaled=1000 -o mouse-gut/all_genomes_k31.sigs.gz
sourmash sketch dna marine/fasta/*.fna -p k=31,scaled=1000 -o marine/all_genomes_k31.sigs.gz
# Too many to sketch at one time due to ls
sourmash sketch dna human-gut/fasta/*0.fna -p k=31,scaled=1000 -o human-gut/all_genomes_k31_0.sigs.gz
sourmash sketch dna human-gut/fasta/*1.fna -p k=31,scaled=1000 -o human-gut/all_genomes_k31_1.sigs.gz
sourmash sketch dna human-gut/fasta/*2.fna -p k=31,scaled=1000 -o human-gut/all_genomes_k31_2.sigs.gz
sourmash sketch dna human-gut/fasta/*3.fna -p k=31,scaled=1000 -o human-gut/all_genomes_k31_3.sigs.gz
sourmash sketch dna human-gut/fasta/*4.fna -p k=31,scaled=1000 -o human-gut/all_genomes_k31_4.sigs.gz
sourmash sketch dna human-gut/fasta/*5.fna -p k=31,scaled=1000 -o human-gut/all_genomes_k31_5.sigs.gz
sourmash sketch dna human-gut/fasta/*6.fna -p k=31,scaled=1000 -o human-gut/all_genomes_k31_6.sigs.gz
sourmash sketch dna human-gut/fasta/*7.fna -p k=31,scaled=1000 -o human-gut/all_genomes_k31_7.sigs.gz
sourmash sketch dna human-gut/fasta/*8.fna -p k=31,scaled=1000 -o human-gut/all_genomes_k31_8.sigs.gz
sourmash sketch dna human-gut/fasta/*9.fna -p k=31,scaled=1000 -o human-gut/all_genomes_k31_9.sigs.gz

# Merge keeps dying or getting killed so doing this in a slightly less effecient way and checking it against 
# the 10 chunks individually.
sourmash sig split human-gut/all_genomes_k31_0.sigs.gz human-gut/sigs31/
sourmash sig split human-gut/all_genomes_k31_1.sigs.gz human-gut/sigs31/
sourmash sig split human-gut/all_genomes_k31_2.sigs.gz human-gut/sigs31/
sourmash sig split human-gut/all_genomes_k31_3.sigs.gz human-gut/sigs31/
sourmash sig split human-gut/all_genomes_k31_4.sigs.gz human-gut/sigs31/
sourmash sig split human-gut/all_genomes_k31_5.sigs.gz human-gut/sigs31/
sourmash sig split human-gut/all_genomes_k31_6.sigs.gz human-gut/sigs31/
sourmash sig split human-gut/all_genomes_k31_7.sigs.gz human-gut/sigs31/
sourmash sig split human-gut/all_genomes_k31_8.sigs.gz human-gut/sigs31/
sourmash sig split human-gut/all_genomes_k31_9.sigs.gz human-gut/sigs31/
for f in *.sig*; do
    base=$(echo "$f" | sed -E 's/^[^.]+\.[^.]+\.[^.]+\.[^.]+\.dup=[0-9]+\.//')
    base=$(echo "$base" | sed 's/\.fna\.gz//')
    new="${base}.gz"
    mv "$f" human-gut/sigs31/"$new"
done
sig cat human-gut/*sigs.gz -o human-gut/all_genomes_k31.sigs.gz

bash downsample_by_completness.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/marine/v2.0/genomes-all_metadata.tsv marine/marine_subsamples-taxonomy.csv
bash downsample_by_completness.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/mouse-gut/v1.0/genomes-all_metadata.tsv mouse-gut/mouse-gut_subsamples-taxonomy.csv
bash downsample_by_completness.sh /fs/project/bradley.720/db/uhgp/v2.0.2/genomes-all_metadata.tsv human-gut/human-gut_subsamples-taxonomy.csv

bash symlink_downsampled_sigs.sh mouse-gut/mouse-gut_subsamples-taxonomy.csv /fs/project/bradley.720/users/kananen.13/analysis/250915/sourmash/species/current_analysis/mgnify_to_self/mouse-gut/sigs31 /fs/project/bradley.720/users/kananen.13/analysis/250915/sourmash/species/current_analysis/mgnify_to_self/mouse-gut/downsampled_sigs31
bash symlink_downsampled_sigs.sh marine/marine_subsamples-taxonomy.csv /fs/project/bradley.720/users/kananen.13/analysis/250915/sourmash/species/current_analysis/mgnify_to_self/marine/sigs31 /fs/project/bradley.720/users/kananen.13/analysis/250915/sourmash/species/current_analysis/mgnify_to_self/marine/downsampled_sigs31
 This run was changed in the script to be 10 instead of 50 like the others
bash symlink_downsampled_sigs.sh human-gut/human-gut_subsamples-taxonomy.csv /fs/project/bradley.720/users/kananen.13/analysis/250915/sourmash/species/current_analysis/mgnify_to_self/human-gut/sigs31 /fs/project/bradley.720/users/kananen.13/analysis/250915/sourmash/species/current_analysis/mgnify_to_self/human-gut/downsampled10_sigs31

bash self_search_single_db.sh human-gut human-gut/downsampled_sigs31/ human-gut/smp/
bash self_search_single_db.sh marine marine/downsampled_sigs31/ marine/smp/
bash self_search_single_db.sh mouse-gut mouse-gut/downsampled_sigs31/ mouse-gut/smp/

cut -f1,14 /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/marine/v2.0/genomes-all_metadata.tsv | sort -k2,2 > marine/marine_species_map.txt
cut -f1,14 /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/mouse-gut/v1.0/genomes-all_metadata.tsv | sort -k2,2 > mouse-gut/mouse-gut_species_map.txt
cut -f1,14 /fs/project/bradley.720/db/uhgp/v2.0.2/genomes-all_metadata.tsv | sort -k2,2 > human-gut/human-gut_species_map.txt

( head -n 1 marine/smp/*.txt | head -n 1;   tail -n +2 -q marine/smp/*.txt; ) > marine/marine".smp"
( head -n 1 mouse-gut/smp/*.txt | head -n 1;   tail -n +2 -q mouse-gut/smp/*.txt; ) > mouse-gut/mouse-gut".smp"
( head -n 1 human-gut/smp/*.txt | head -n 1;   tail -n +2 -q human-gut/smp/*.txt; ) > human-gut/human-gut".smp"

sourmash sig describe marine/all_genomes_k31.sigs.gz | awk '
  /^md5:/ { md5 = $2 }
  /^source file:/ { source = $3 }
  (md5 && source) { print md5 "\t" source; md5=""; source="" }
' > marine/marine_k31_md5_source.tsv

sourmash sig describe human-gut/all_genomes_k31.sigs.gz | awk '
  /^md5:/ { md5 = $2 }
  /^source file:/ { source = $3 }
  (md5 && source) { print md5 "\t" source; md5=""; source="" }
' > human-gut/human-gut_k31_md5_source.tsv

sourmash sig describe mouse-gut/all_genomes_k31.sigs.gz | awk '
  /^md5:/ { md5 = $2 }
  /^source file:/ { source = $3 }
  (md5 && source) { print md5 "\t" source; md5=""; source="" }
' > mouse-gut/mouse-gut_k31_md5_source.tsv
