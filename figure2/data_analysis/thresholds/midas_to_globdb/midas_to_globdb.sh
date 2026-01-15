#!/bin/bash
set -euo pipefail

#for f in $(ls /fs/project/bradley.720/db/globdb/v226/globdb_r226_genome_fasta/)
#do
#	sourmash sketch dna /fs/project/bradley.720/db/globdb/v226/globdb_r226_genome_fasta/$f/*.fa.gz \
#		-p k=31,scaled=1000 \
#		-o globdb/chunks/$f"_species_catalogue_k31.sigs.gz"
#done
#sourmash sig cat globdb/chunks/*sigs.gz -o globdb/species_catalogue_k31.sigs.gz

#bash ../midas_to_mgnify/midas_search_single_db.sh globdb   midas_1.2/sigs31/
( head -n 1 midas_1.2/smp/globdb/*.txt | head -n 1;   tail -n +2 -q midas_1.2/smp/globdb/*.txt; ) > midas_1.2/smp/glodb.smp
