for DIR in pb_midas1_cirrhosis tran_midas1_fasting tran_midas1_ocean; do

  OUT="${DIR}_species_resolution.logged.tsv"

  echo -e "sample\tpass_species\ttotal_species\tpass_fraction\tcommunity_mass_fraction\tlog10_pass_species" \
  > "$OUT"

  for f in $DIR/*/species/species_profile.txt; do
    sample=$(basename "$(dirname "$(dirname "$f")")")

    awk -v sample="$sample" '
    BEGIN {
      pass_species = 0
      total_species = 0
      pass_mass = 0
      total_mass = 0
    }
    NR>1 {
      total_mass += $4
      total_species++
      if ($2>=5 && $4>1e-5) {
        pass_species++
        pass_mass += $4
      }
    }
    END {
      if (total_species>0) {
        pass_fraction = pass_species / total_species
        log_species = log(pass_species+1)/log(10)
        printf "%s\t%d\t%d\t%.6f\t%.6f\t%.6f\n",
               sample,
               pass_species,
               total_species,
               pass_fraction,
               pass_mass/total_mass,
               log_species
      }
    }
    ' "$f" >> "$OUT"

  done
done

for DIR in pb_kraken_cirrhosis tran_kraken_fasting tran_kraken_ocean; do

  OUT="${DIR}_species_resolution.logged.tsv"

  echo -e "sample\tpass_species\ttotal_species\tpass_fraction\tcommunity_mass_fraction\tlog10_pass_species" \
  > "$OUT"

  for f in $DIR/*.kreport; do
    [[ "$f" =~ [0-9]\.kreport$ ]] || continue
    sample=$(basename "$f" .kreport)

    awk -v sample="$sample" '
    BEGIN {
      pass_species = 0
      total_species = 0
      pass_mass = 0
    }
    ($4=="S" || $4=="R7") {
      total_species++
      if ($2>=5 && ($1/100)>1e-5) {
        pass_species++
        pass_mass += $1
      }
    }
    END {
      if (total_species>0) {
        pass_fraction = pass_species / total_species
        log_species = log(pass_species+1)/log(10)
        printf "%s\t%d\t%d\t%.6f\t%.6f\t%.6f\n",
               sample,
               pass_species,
               total_species,
               pass_fraction,
               pass_mass/100,
               log_species
      }
    }
    ' "$f" >> "$OUT"

  done
done

echo -e "sample\tmethod\tenvironment\tpass_species\ttotal_species\tpass_fraction\tcommunity_mass_fraction\tlog10_pass_species" \
> species_resolution_all_methods.tsv
for f in pb_kraken_cirrhosis_species_resolution.logged.tsv \
         tran_kraken_fasting_species_resolution.logged.tsv \
         tran_kraken_ocean_species_resolution.logged.tsv; do

  env=$(echo "$f" | sed 's/.*_\(cirrhosis\|mice\|ocean\).*/\1/')
  method="Kraken2"

  awk -v method="$method" -v env="$env" '
  NR>1 {
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n",
           $1, method, env, $2, $3, $4, $5, $6
  }
  ' "$f" >> species_resolution_all_methods.tsv
done
for f in pb_midas1_cirrhosis_species_resolution.logged.tsv \
         tran_midas1_fasting_species_resolution.logged.tsv \
         tran_midas1_ocean_species_resolution.logged.tsv; do

  env=$(echo "$f" | sed 's/.*_\(cirrhosis\|fasting\|ocean\).*/\1/')
  method="MIDAS"

  awk -v method="$method" -v env="$env" '
  NR>1 {
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n",
           $1, method, env, $2, $3, $4, $5, $6
  }
  ' "$f" >> species_resolution_all_methods.tsv
done

