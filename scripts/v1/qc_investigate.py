"""Compare v1 QC flags with artifact-robust QC (v2) and attribute failures to causes.

v2 replaces junction counts and the annotated fraction, which STAR short-unitig artifacts inflate,
with signal-based measures from runs_annot_junc.parquet (annot_junction_stats.py):
  flag_low_alignment: under 30% of abundance-weighted sequence aligned (as v1);
  flag_few_annot_junctions: under 1,000 annotated introns with weight >= 5;
  flag_low_annot_density: annotated junction weight per aligned abundance-weighted base under a tenth of the species median.
Assay hints come from BioProject text (results/bioproject_assay_hint.tsv).
Outputs in results/qc_investigation/: qc_v1_v2_by_species.tsv, failure_causes.tsv, runs_qc_v2.parquet
"""
from pathlib import Path

import polars as pl

D = Path("data/v1/agg")
OUT = Path("results/qc_investigation")
OUT.mkdir(parents=True, exist_ok=True)
hint = pl.read_csv("results/bioproject_assay_hint.tsv", separator="\t", infer_schema=False)
cols = ["acc", "bioproject", "mbases", "avgspotlen", "librarylayout", "frac_kabp_aligned", "kabp_aligned", "n_junc_w5",
        "frac_junc_w_annotated", "junc_w_total", "flag_low_alignment", "flag_few_junctions", "flag_low_annotated",
        "flag_low_splicing", "qc_pass"]
rs = []
for p in sorted(D.glob("*/runs_annot_junc.parquet")):
    prod = p.parent.name
    r = pl.read_parquet(p.parent / "runs.parquet", columns=cols).join(pl.read_parquet(p), on="acc", how="left") \
          .with_columns(pl.lit(prod).alias("prod"))
    r = r.with_columns([pl.col(c).fill_null(0) for c in ["n_annot", "n_annot_w5", "junc_w_annot", "junc_w_long_novel"]])
    dens = pl.col("junc_w_annot") / pl.col("kabp_aligned")
    r = r.with_columns((dens / dens.median()).alias("rel_annot_density"),
                       (pl.col("junc_w_long_novel") / pl.col("junc_w_total")).alias("frac_long_novel"))
    r = r.with_columns(pl.col("flag_low_alignment").alias("v2_low_alignment"),
                       (pl.col("n_annot_w5") < 1000).alias("v2_few_annot_junctions"),
                       (pl.col("rel_annot_density").fill_null(0) < 0.1).alias("v2_low_annot_density"))
    r = r.with_columns((~pl.any_horizontal("v2_low_alignment", "v2_few_annot_junctions", "v2_low_annot_density")).alias("qc_pass_v2"))
    rs.append(r)
R = pl.concat(rs, how="diagonal_relaxed").join(hint, on="bioproject", how="left")
R.write_parquet(OUT / "runs_qc_v2.parquet")

by = (R.group_by("prod").agg(pl.len().alias("runs"), pl.col("qc_pass").mean().round(3).alias("pass_v1"),
                             pl.col("qc_pass_v2").mean().round(3).alias("pass_v2"),
                             (~pl.col("qc_pass") & pl.col("qc_pass_v2")).sum().alias("rescued"),
                             (pl.col("qc_pass") & ~pl.col("qc_pass_v2")).sum().alias("newly_failed"),
                             pl.col("frac_long_novel").median().round(3).alias("median_frac_long_novel"))
      .sort("pass_v2"))
by.write_csv(OUT / "qc_v1_v2_by_species.tsv", separator="\t")
print(by)
print("overall pass v1", round(R["qc_pass"].mean(), 3), "v2", round(R["qc_pass_v2"].mean(), 3))

# causes of v2 failure: assay hint first, then depth, then the flag pattern
cause = (pl.when(pl.col("assay_hint").is_not_null()).then(pl.col("assay_hint"))
         .when(pl.col("mbases") < 100).then(pl.lit("shallow (<100 Mbases), no assay hint"))
         .when(pl.col("v2_low_alignment")).then(pl.lit("low alignment, no assay hint"))
         .otherwise(pl.lit("few or sparse annotated junctions, other")))
F = R.filter(~pl.col("qc_pass_v2")).with_columns(cause.alias("cause"))
fc = F.group_by("prod", "cause").agg(pl.len().alias("runs"), pl.col("bioproject").n_unique().alias("projects")) \
      .sort("prod", "runs", descending=[False, True])
fc.write_csv(OUT / "failure_causes.tsv", separator="\t")
allc = F.group_by("cause").agg(pl.len().alias("runs"), pl.col("bioproject").n_unique().alias("projects")).sort("runs", descending=True)
print(allc.with_columns((pl.col("runs") / F.height).round(3).alias("share")))
for prod in ["rattus_norvegicus", "danio_rerio", "macaca_mulatta"]:
    x = fc.filter(pl.col("prod") == prod)
    print(prod, x.with_columns((pl.col("runs") / x["runs"].sum()).round(3).alias("share")).drop("prod"))
# assay hint among passing runs (would need filtering for splicing use)
print(R.filter(pl.col("qc_pass_v2")).group_by("assay_hint").len().sort("len", descending=True))
