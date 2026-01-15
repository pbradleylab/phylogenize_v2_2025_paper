#!/bin/bash
# set -euo pipefail

# Extract fasta from all the representative genomes
#bash symlink_genomes.sh /fs/project/bradley.720/db/uhgp/v2.0.2/species_catalogue/ human-gut/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/barley-rhizosphere/v1.0/species_catalogue barley-rhizosphere/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/chicken-gut/v1.0.1/species_catalogue chicken-gut/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/cow-rumen/v1.0.1/species_catalogue cow-rumen/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/honeybee-gut/v1.0.1/species_catalogue honeybee-gut/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/human-oral/v1.0.1/species_catalogue human-oral/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/human-skin/v1.0/species_catalogue human-skin/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/human-vaginal/v1.0/species_catalogue human-vaginal/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/maize-rhizosphere/v1.0/species_catalogue maize-rhizosphere/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/marine/v2.0/species_catalogue marine/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/mouse-gut/v1.0/species_catalogue mouse-gut/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/non-model-fish-gut/v2.0/species_catalogue non-model-fish-gut/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/pig-gut/v1.0/species_catalogue pig-gut/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/sheep-gut/v1.0/species_catalogue sheep-gut/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/soil/v1.0/species_catalogue soil/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/tomato-rhizosphere/v1.0/species_catalogue tomato-rhizosphere/fasta/
#bash symlink_genomes.sh /fs/project/bradley.720/db/mgnify_dbs/mgnify_genomes/zebrafish-fecal/v1.0/species_catalogue zebrafish-fecal/fasta/
#bash symlink_midas.sh /fs/project/bradley.720/db/midas/midas_db_v1.2/rep_genomes/ midas_1.2/fasta/

# Make one large sig.gz file for the fasta files in each of the use case organisms - human-gut, mouse-gut, marine
# Sourmash recommends k=31 for species level resolution so that is what we do
#sourmash sketch dna human-gut/fasta/*.fna \
#    -p k=31,scaled=1000 \
#    -o human-gut/species_catalogue_k31.sigs.gz
#sourmash sketch dna midas_1.2/fasta/*.fna \
#    -p k=31,scaled=1000 \
#    -o midas_1.2/species_catalogue_k31.sigs.gz
# sourmash sketch dna barley-rhizosphere/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o barley-rhizosphere/species_catalogue_k31.sigs.gz
# sourmash sketch dna chicken-gut/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o chicken-gut/species_catalogue_k31.sigs.gz
# sourmash sketch dna cow-rumen/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o cow-rumen/species_catalogue_k31.sigs.gz
# sourmash sketch dna honeybee-gut/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o honeybee-gut/species_catalogue_k31.sigs.gz
# sourmash sketch dna human-oral/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o human-oral/species_catalogue_k31.sigs.gz
# sourmash sketch dna human-skin/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o human-skin/species_catalogue_k31.sigs.gz
# sourmash sketch dna human-vaginal/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o human-vaginal/species_catalogue_k31.sigs.gz
# sourmash sketch dna maize-rhizosphere/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o maize-rhizosphere/species_catalogue_k31.sigs.gz
# sourmash sketch dna marine/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o marine/species_catalogue_k31.sigs.gz
# sourmash sketch dna mouse-gut/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o mouse-gut/species_catalogue_k31.sigs.gz
#sourmash sketch dna non-model-fish-gut/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o non-model-fish-gut/species_catalogue_k31.sigs.gz
# sourmash sketch dna pig-gut/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o pig-gut/species_catalogue_k31.sigs.gz
# sourmash sketch dna sheep-gut/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o sheep-gut/species_catalogue_k31.sigs.gz
# sourmash sketch dna soil/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o soil/species_catalogue_k31.sigs.gz
# sourmash sketch dna tomato-rhizosphere/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o tomato-rhizosphere/species_catalogue_k31.sigs.gz
# sourmash sketch dna zebrafish-fecal/fasta/*.fna \
#     -p k=31,scaled=1000 \
#     -o zebrafish-fecal/species_catalogue_k31.sigs.gz

# Make sketches of midas v1.2 individually
#sourmash sig split midas_1.2/all_genomes_k31.sigs.gz midas_1.2/sigs31/
#for f in *.sig*; do
#    base=$(echo "$f" | sed -E 's/^[^.]+\.[^.]+\.[^.]+\.[^.]+\.dup=[0-9]+\.//')
#    base=$(echo "$base" | sed 's/\.fna\.gz//')
#    new="${base}.sig.gz"
#    mv "$f" midas_1.2/"$new"
#done

# Get similarity
#bash midas_search_single_db.sh barley-rhizosphere midas_1.2/sigs31/
#bash midas_search_single_db.sh chicken-gut       midas_1.2/sigs31/
#bash midas_search_single_db.sh cow-rumen         midas_1.2/sigs31/
#bash midas_search_single_db.sh honeybee-gut      midas_1.2/sigs31/
#bash midas_search_single_db.sh human-oral        midas_1.2/sigs31/
#bash midas_search_single_db.sh human-skin        midas_1.2/sigs31/
#bash midas_search_single_db.sh human-vaginal     midas_1.2/sigs31/
#bash midas_search_single_db.sh maize-rhizosphere midas_1.2/sigs31/
#bash midas_search_single_db.sh marine            midas_1.2/sigs31/
#bash midas_search_single_db.sh mouse-gut         midas_1.2/sigs31/
#bash midas_search_single_db.sh non-model-fish-gut midas_1.2/sigs31/
#bash midas_search_single_db.sh pig-gut           midas_1.2/sigs31/
#bash midas_search_single_db.sh sheep-gut         midas_1.2/sigs31/
#bash midas_search_single_db.sh soil              midas_1.2/sigs31/
#bash midas_search_single_db.sh tomato-rhizosphere midas_1.2/sigs31/
#bash midas_search_single_db.sh zebrafish-fecal   midas_1.2/sigs31/
#bash midas_search_single_db.sh human-gut   midas_1.2/sigs31/

# Get list of representative species in midas_1.2
#ls midas_1.2/fasta/ | sed 's/.fna.gz//g' > midas_1.2/species.txt

for f in $(ls midas_1.2/smp/); do ( head -n 1 midas_1.2/smp/$f/*.txt | head -n 1;   tail -n +2 -q midas_1.2/smp/$f/*.txt; ) > midas_1.2/smp/$f".smp"; done
