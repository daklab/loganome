"""Convert recount3 GTEx junction counts into the Loganome per-species layout, so that the same aggregation,
profile, expression and splicing code applies to human.

Inputs: data/evo/recount3/gtex/gtex.junctions.<T>.ALL.{MM,RR,ID}.gz and gtex.gtex.<T>.MD.gz per GTEx tissue project.
Outputs (species homo_sapiens):
  data/v1/out/homo_sapiens/b_<T>/junctions.parquet   acc (GTEx sample id), chrom (Ensembl names), start (0-based), end, w, n_seq
  data/v1/agg/homo_sapiens/runs.parquet               per sample: tissue (SMTSD), UBERON id, RIN, read totals, QC
  data/v1/agg/homo_sapiens/runs_tissue.parquet        acc, tissue_label, term_id, term_name, tissue_group, sample_type
  data/v1/ref/homo_sapiens -> data/evo/ref/homo_sapiens
usage: gtex_to_loganome.py <tissue project | all>
"""
import sys
from pathlib import Path

import polars as pl

R3 = Path("data/evo/recount3/gtex")
OUT = Path("data/v1/out/homo_sapiens")
AGG = Path("data/v1/agg/homo_sapiens")


def chrom_name(c: pl.Expr) -> pl.Expr:
    c = c.str.replace(r"^chr", "")
    return pl.when(c == "M").then(pl.lit("MT")).otherwise(c)


def convert(t: str):
    out = OUT / f"b_{t}" / "junctions.parquet"
    if out.exists():
        return
    rr = pl.read_csv(R3 / f"gtex.junctions.{t}.ALL.RR.gz", separator="\t", columns=["chromosome", "start", "end"],
                     schema_overrides={"chromosome": pl.Utf8})
    rr = rr.with_row_index("ji", offset=1).with_columns(chrom_name(pl.col("chromosome")).alias("chrom"), (pl.col("start") - 1).alias("start"))
    ids = pl.read_csv(R3 / f"gtex.junctions.{t}.ALL.ID.gz", separator="\t").with_row_index("si", offset=1)
    md = pl.read_csv(R3 / f"gtex.gtex.{t}.MD.gz", separator="\t", columns=["rail_id", "SAMPID"], infer_schema_length=0) \
           .with_columns(pl.col("rail_id").cast(pl.Int64))
    ids = ids.join(md, on="rail_id", how="left")
    mm = pl.read_csv(R3 / f"gtex.junctions.{t}.ALL.MM.gz", separator="\t", has_header=False, skip_rows=3,
                     new_columns=["ji", "si", "w"], schema_overrides={"ji": pl.UInt32, "si": pl.UInt32, "w": pl.Int64})
    j = mm.join(rr.select(pl.col("ji").cast(pl.UInt32), "chrom", "start", "end"), on="ji") \
          .join(ids.select(pl.col("si").cast(pl.UInt32), pl.col("SAMPID").alias("acc")), on="si") \
          .filter(~pl.col("chrom").str.starts_with("ERCC")) \
          .select("acc", "chrom", pl.col("start").cast(pl.Int64), pl.col("end").cast(pl.Int64), pl.col("w").cast(pl.Float64), pl.lit(1).cast(pl.Int64).alias("n_seq"))
    out.parent.mkdir(parents=True, exist_ok=True)
    j.write_parquet(out, compression="zstd")
    (out.parent / "DONE").touch()
    print(t, j.height, "junction rows", j["acc"].n_unique(), "samples", flush=True)


def runs_table():
    from loganome import ontology as O
    md = pl.concat([pl.read_csv(f, separator="\t", infer_schema_length=0) for f in sorted(R3.glob("gtex.gtex.*.MD.gz"))], how="diagonal_relaxed")
    md = md.select(pl.col("SAMPID").alias("acc"), pl.col("SUBJID").alias("bioproject"), "SMTS", "SMTSD", "SMUBRID",
                   pl.col("SMRIN").cast(pl.Float64, strict=False).alias("rin"), pl.col("SMMAPRT").cast(pl.Float64, strict=False).alias("frac_kabp_aligned"),
                   pl.col("SMRDTTL").cast(pl.Float64, strict=False).alias("reads"), pl.col("SMAFRZE").alias("freeze")).unique("acc")
    tot = pl.concat([pl.read_parquet(p, columns=["acc", "w"]).group_by("acc").agg(pl.col("w").sum().alias("junc_w"))
                     for p in sorted(OUT.glob("b_*/junctions.parquet"))])
    md = md.join(tot, on="acc")
    terms = O.parse_obo("data/ontology/uberon-basic.obo")
    M = O.Matcher(terms)
    md = md.with_columns(("UBERON:" + pl.col("SMUBRID").str.zfill(7)).alias("term_id"))
    md = md.with_columns(pl.col("term_id").replace_strict(M.group_of, default=None).alias("tissue_group"),
                         pl.col("term_id").replace_strict({t: d["name"] for t, d in terms.items()}, default=None).alias("term_name"),
                         pl.col("SMTSD").str.to_lowercase().alias("tissue_label"))
    # cell lines in GTEx (EBV lymphocytes, cultured fibroblasts) are not tissues
    cl = pl.col("SMTSD").str.contains("(?i)cells -")
    md = md.with_columns(pl.when(cl).then(pl.lit("cell line")).otherwise(pl.lit("tissue")).alias("sample_type"),
                         (pl.col("rin").fill_null(10) >= 5).alias("qc_pass"), pl.lit(False).alias("excluded"),
                         pl.col("junc_w").alias("kabp_aligned"), pl.lit("homo_sapiens").alias("organism"))
    AGG.mkdir(parents=True, exist_ok=True)
    md.write_parquet(AGG / "runs.parquet")
    md.select("acc", "tissue_label", "term_id", "term_name", "tissue_group", "sample_type").write_parquet(AGG / "runs_tissue.parquet")
    print(md.group_by("tissue_group").agg(pl.len(), pl.col("SMTSD").unique().str.join("; ").str.slice(0, 90)).sort("len", descending=True))
    ref = Path("data/v1/ref/homo_sapiens")
    if not ref.exists():
        ref.symlink_to(Path("data/evo/ref/homo_sapiens").resolve())


if __name__ == "__main__":
    arg = sys.argv[1]
    if arg == "runs":
        runs_table()
    else:
        ts = sorted(p.name.split(".")[2] for p in R3.glob("gtex.junctions.*.ALL.MM.gz")) if arg == "all" else [arg]
        for t in ts:
            convert(t)
