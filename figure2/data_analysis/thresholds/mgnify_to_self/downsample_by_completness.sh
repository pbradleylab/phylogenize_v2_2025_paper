#!/usr/bin/env bash

input=$1
output=$2

head -n1 "$input" > "$output"

tail -n +2 "$input" \
| sort -t$'\t' -k14,14 -k7,7nr -k8,8n \
| awk -F'\t' -v OFS='\t' '
{
    species=$14                    # Species_rep
    comp=$7                         # Completeness
    cont=$8                         # Contamination
    counts[species]++
    line[species, counts[species]]=$0
}
END {
    for (s in counts) {
        if (counts[s] <= 10) {
            for (i=1; i<=counts[s]; i++)
                print line[s,i]
        } else {
            tmp="/tmp/species_" s ".txt"
            for (i=1; i<=counts[s]; i++)
                print line[s,i] > tmp
            close(tmp)
            system("head -n 200 " tmp " | shuf -n 10")
            system("rm -f " tmp)
        }
    }
}' >> "$output"

