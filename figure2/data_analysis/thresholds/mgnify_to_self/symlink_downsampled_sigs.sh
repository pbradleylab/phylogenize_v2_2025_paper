#!/usr/bin/env bash

csv=$1
src=$2
dst=$3

mkdir -p "$dst"
tail -n +2 "$csv" | awk -F'\t' '{print $1}' | while read -r genome; do
    src_file="${src}/${genome}.sig.gz"
    dst_file="${dst}/${genome}.sig.gz"
    if [[ -f "$src_file" ]]; then
        ln -sf "$src_file" "$dst_file"
        echo "Linked: $genome"
    else
        echo "⚠️  Missing: $genome"
    fi
done

