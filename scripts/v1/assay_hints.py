"""Assay assignment per v1 BioProject from its title and description (sra.assay_from_text) and manual
overrides (results/assay_overrides.tsv). Output: results/bioproject_assay.tsv (bioproject, assay, source, excluded)."""
import polars as pl

from loganome.sra import EXCLUDED_ASSAYS, assay_from_text

t = pl.read_csv("results/bioproject_titles.tsv.gz", separator="\t", infer_schema=False)
t = t.with_columns(pl.struct("title", "description").map_elements(lambda r: assay_from_text(r["title"], r["description"]),
                                                                   return_dtype=pl.Utf8).alias("assay"))
o = pl.read_csv("results/assay_overrides.tsv", separator="\t", comment_prefix="#", infer_schema=False)
t = t.join(o.select("bioproject", pl.col("assay").alias("manual")), on="bioproject", how="left").with_columns(
    pl.when(pl.col("manual").is_not_null()).then(pl.lit("manual")).when(pl.col("assay").is_not_null()).then(pl.lit("text"))
      .otherwise(None).alias("source"),
    pl.coalesce("manual", "assay").alias("assay"))
t = t.with_columns(pl.col("assay").is_in(list(EXCLUDED_ASSAYS)).fill_null(False).alias("excluded"))
t.select("bioproject", "assay", "source", "excluded").write_csv("results/bioproject_assay.tsv", separator="\t")
print(t.group_by("assay", "excluded").len().sort("len", descending=True))
