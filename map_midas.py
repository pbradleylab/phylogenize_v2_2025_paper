"""
Merge MIDAS species_profile.txt files across replicate runs
for the same patient using cirrhosis_meta.tsv.
"""

import polars as pl
from pathlib import Path


meta = pl.read_csv(
    "cirrhosis_meta.tsv",
    separator="\t",
    infer_schema_length=1000
)

sample_map = (
    meta
    .select([
        pl.col("Run").alias("sample"),
        pl.col("Sample Name").alias("sample_name"),
    ])
    .with_columns(
        pl.col("sample_name")
        .str.replace(r"_Run[0-9]+$", "")
        .alias("patient")
    )
    .select(["sample", "patient"])
)

dfs = []
for f in Path("pb_midas1_cirrhosis_unmerged").glob("*/species/species_profile.txt"):
    sample = f.parents[1].name
    df = (
        pl.read_csv(f, separator="\t")
        .select([
            pl.lit(sample).alias("sample"),
            pl.col("species_id").alias("species"),
            pl.col("count_reads").alias("count"),
        ])
    )

    dfs.append(df)
midas = pl.concat(dfs)
midas = midas.join(sample_map, on="sample")


merged = (
    midas
    .group_by(["patient", "species"])
    .agg(pl.sum("count").alias("count"))
)

# recompute relative abundance
merged = merged.with_columns(
    (pl.col("count") / pl.col("count").sum().over("patient"))
    .alias("rel_abundance")
)


base_outdir = Path("pb_midas1_cirrhosis_merge")
base_outdir.mkdir(exist_ok=True)

# create pb_midas1_cirrhosis_merge/<patient>/species/
for patient in merged.select("patient").unique().to_series():
    patient_dir = base_outdir / patient / "species"
    patient_dir.mkdir(parents=True, exist_ok=True)

# write species_profile.txt per patient
for patient in merged.select("patient").unique().to_series():
    (
        merged
        .filter(pl.col("patient") == patient)
        .sort("count", descending=True)
        .write_csv(
            base_outdir / patient / "species" / "species_profile.txt",
            separator="\t"
        )
    )
