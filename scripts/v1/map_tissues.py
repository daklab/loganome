"""Map free-text tissue labels of all v1 runs to UBERON / CL terms and broad tissue groups.

Inputs: data/v1/agg/<prod>/runs.parquet, data/ontology/{uberon-basic,cl-basic}.obo,
results/tissue_overrides.tsv (manual label -> term_id corrections, optional).
Outputs: data/v1/tissue_map.parquet (label -> term), data/v1/agg/<prod>/runs_tissue.parquet
(acc, tissue_label, term_id, term_name, tissue_group), results/tissue_unmapped_top.tsv,
results/species_tissue_group_counts.tsv.
"""
from pathlib import Path

import polars as pl

from loganome import ontology as O

D = Path("data/v1")
terms = O.parse_obo("data/ontology/uberon-basic.obo")
terms.update({t: d for t, d in O.parse_obo("data/ontology/cl-basic.obo").items() if t.startswith("CL:")})
M = O.Matcher(terms)

runs = {p.parent.name: pl.read_parquet(p, columns=["acc", "tissue_label", "qc_pass"]) for p in sorted(D.glob("agg/*/runs.parquet"))}
counts = pl.concat([r.select("tissue_label") for r in runs.values()]).group_by("tissue_label").len().sort("len", descending=True)
labels = [l for l in counts["tissue_label"].to_list() if l != "unknown"]
tm = M.match(labels)
ov = Path("results/tissue_overrides.tsv")
if ov.exists():  # term_id "none" marks a label as deliberately unmapped; an optional group column forces the group
    o = pl.read_csv(ov, separator="\t", comment_prefix="#", infer_schema=False)
    if "group" not in o.columns:
        o = o.with_columns(pl.lit(None, dtype=pl.Utf8).alias("group"))
    o = o.select("label", pl.col("term_id").alias("ov"), pl.col("group").alias("ov_group"))
    tm = tm.join(o, on="label", how="left").with_columns(
        pl.when(pl.col("ov") == "none").then(pl.lit(None)).otherwise(pl.coalesce("ov", "term_id")).alias("term_id"),
        pl.when(pl.col("ov").is_not_null()).then(pl.lit("manual")).otherwise(pl.col("method")).alias("method"))
    tm = tm.with_columns(pl.col("term_id").replace_strict({t: d["name"] for t, d in terms.items()}, default=None).alias("term_name"),
                         pl.coalesce(pl.col("ov_group"), pl.col("term_id").replace_strict(M.group_of, default=None)).alias("group")) \
           .drop("ov", "ov_group")
tm = tm.join(counts.rename({"tissue_label": "label", "len": "runs"}), on="label", how="left") \
       .with_columns(pl.col("label").map_elements(O.sample_type, return_dtype=pl.Utf8).alias("sample_type"))
tm.write_parquet(D / "tissue_map.parquet")

lab_runs = counts.filter(pl.col("tissue_label") != "unknown")["len"].sum()
mapped = tm.filter(pl.col("term_id").is_not_null())
print(f"labels: {len(labels):,}; mapped {mapped.height:,} ({mapped.height / len(labels):.0%}); "
      f"runs with a label: {lab_runs:,} of {counts['len'].sum():,}; labelled runs mapped: {mapped['runs'].sum() / lab_runs:.1%}; "
      f"with a group: {tm.filter(pl.col('group').is_not_null())['runs'].sum() / lab_runs:.1%}")
print(tm.group_by("method").agg(pl.len(), pl.col("runs").sum()).sort("runs", descending=True))
print(tm.group_by("sample_type").agg(pl.len().alias("labels"), pl.col("runs").sum()).sort("runs", descending=True))
tm.filter(pl.col("term_id").is_null()).sort("runs", descending=True).head(300).select("label", "runs", "score") \
  .write_csv("results/tissue_unmapped_top.tsv", separator="\t")

per = []
for prod, r in runs.items():
    rt = r.join(tm.select(pl.col("label").alias("tissue_label"), "term_id", "term_name", pl.col("group").alias("tissue_group"),
                          "sample_type"), on="tissue_label", how="left") \
          .with_columns(pl.col("sample_type").fill_null("unknown"))
    rt.drop("qc_pass").write_parquet(D / "agg" / prod / "runs_tissue.parquet")
    per.append(rt.with_columns(pl.lit(prod).alias("prod")))
allr = pl.concat(per)
(allr.with_columns(pl.col("tissue_group").fill_null(pl.when(pl.col("tissue_label") == "unknown").then(pl.lit("no label")).otherwise(pl.lit("unmapped"))))
     .group_by("prod", "tissue_group").agg(pl.len().alias("runs"), pl.col("qc_pass").sum().alias("runs_qc_pass"))
     .sort("prod", "runs", descending=[False, True]).write_csv("results/species_tissue_group_counts.tsv", separator="\t"))
