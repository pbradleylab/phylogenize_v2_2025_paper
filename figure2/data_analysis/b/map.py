""" This script is designed to take in cirrhosis_meta.tsv taken from NCBI for 
the cirrhosis data used in the phylogenize v2 paper. Because there are replicates
for the same patient, they must be merged. Braken's files must thus be processed
as is done below.
"""
import polars as pl
from pathlib import Path

meta = pl.read_csv("cirrhosis_meta.tsv", separator="\t", infer_schema_length=1000)
sample_map = (meta.select([pl.col("Run").alias("sample"), pl.col("Sample Name").alias("sample_name")])
                    .with_columns(pl.col("sample_name")
                        .str.replace(r"_Run[0-9]+$", "")
                            .alias("patient"))
                    .select(["sample", "patient"]))

dfs = []
for f in Path("bracken").glob("*_bracken_species.tsv"):
    sample = f.name.replace("_bracken_species.tsv", "")
    df = (
        pl.read_csv(f, separator="\t")
        .select([
            pl.lit(sample).alias("sample"),
            pl.col("name").alias("species"),
            pl.col("new_est_reads").alias("count"),
        ])
    )
    dfs.append(df)
bracken = pl.concat(dfs).join(sample_map, on="sample")

dfs = []
for f in Path("kraken2").glob("*_bracken_species.kreport"):
    sample = f.name.replace("_bracken_species.kreport", "")
    df = pl.read_csv(
        f,
        separator="\t",
        has_header=False,
        new_columns=[
            "percent",
            "clade_reads",
            "taxon_reads",
            "rank",
            "taxid",
            "name",
        ],
        dtypes={
            "percent": pl.Float64,
            "clade_reads": pl.Int64,
            "taxon_reads": pl.Int64,
            "rank": pl.Utf8,
            "taxid": pl.Int64,
            "name": pl.Utf8,
        },
    ).with_columns(pl.lit(sample).alias("sample"))
    dfs.append(df)
kraken = pl.concat(dfs)
kraken = kraken.join(sample_map, left_on="sample", right_on="sample")
merged = (
    bracken
    .group_by(["patient", "species"])
    .agg(pl.sum("count").alias("count"))
    .with_columns(
        (pl.col("count") / pl.col("count").sum().over("patient"))
        .alias("rel_abundance")
    )
)
for patient in merged.select("patient").unique().to_series():
    (
        merged
        .filter(pl.col("patient") == patient)
        .write_csv(f"bracken_merge/{patient}_bracken_species.tsv", separator="\t")
    )

merged = (
    kraken
    .group_by(["patient", "rank", "taxid", "name"])
    .agg([
        pl.sum("clade_reads").alias("clade_reads"),
        pl.sum("taxon_reads").alias("taxon_reads"),
    ])
)
# recompute percentages per patient
merged = merged.with_columns(
    (
        pl.col("clade_reads")
        / pl.col("clade_reads").sum().over("patient")
        * 100
    ).alias("percent")
)
for patient in merged.select("patient").unique().to_series():
    (
        merged
        .filter(pl.col("patient") == patient)
        .select([
            "percent",
            "clade_reads",
            "taxon_reads",
            "rank",
            "taxid",
            "name",
        ])
        .sort("clade_reads", descending=True)
        .write_csv("bracken_merge/"+patient+"_bracken_species.kreport",separator="\t", include_header=False)
    )
