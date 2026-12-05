"""Aggregate one species' v1 batch outputs into data/v1/agg/<prod>/.

Outputs: junctions_pooled.parquet, gene_sums.parquet, runs.parquet (metadata + QC + flags + UMAP),
spliceai2_sites.parquet, spliceai2_junctions.parquet, figwig_index.parquet, tissue_counts.parquet.
usage: aggregate_species.py <prod> [<tmp_dir>]
"""
import os
import sys
import time
from pathlib import Path

import polars as pl

from loganome import aggregate as A
from loganome import spliceai2_targets as T

prod = sys.argv[1]
D = Path("data/v1")
out = D / "agg" / prod
out.mkdir(parents=True, exist_ok=True)
tmp = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(f"/scratch/{Path.home().name}_loganome_agg/{prod}")
t0 = time.time()

man = pl.read_csv(D / "manifest.tsv", separator="\t").filter(pl.col("prod") == prod)
sup = {int(x) for x in (D / "superseded_tasks.txt").read_text().split()}
bdirs = [D / "out" / prod / f"b{b:05d}" for t, b in man.select("task", "batch").iter_rows() if t not in sup]
bdirs = [b for b in bdirs if (b / "DONE").exists()]
jfiles = [b / "junctions.parquet" for b in bdirs]
print(f"{prod}: {len(bdirs)} batches", flush=True)

con = A.connect(tmp, memory=os.environ.get("AGG_MEM", "100GB"))
A.pool_junctions(con, jfiles, out / "junctions_pooled.parquet")
print(f"pooled junctions {time.time() - t0:.0f}s", flush=True)

exons = pl.read_parquet(D / "ref" / prod / "exons.parquet")
annot = A.gene_junction_sums(con, jfiles, exons, out / "gene_sums.parquet")
print(f"gene sums {time.time() - t0:.0f}s", flush=True)

# SpliceAI2-style targets from pooled junction weights (gene-max threshold left to the user; gmax stored)
pooled = pl.read_parquet(out / "junctions_pooled.parquet").select("chrom", "start", "end", pl.col("w").alias("count"))
spans, ends = T.gene_tables(exons)
sites, junc = T.usage_targets(T.assign_genes(pooled, spans, ends), min_gene_max=0)
sites.write_parquet(out / "spliceai2_sites.parquet")
junc.write_parquet(out / "spliceai2_junctions.parquet")

# per-run table: QC from batches, annotation stats, metadata, flags
qc = pl.concat([pl.read_parquet(b / "qc.parquet").with_columns(pl.lit(b.name).alias("batch")) for b in bdirs],
               how="diagonal_relaxed").with_columns(pl.col(pl.Decimal).cast(pl.Float64))
pl.DataFrame({"acc": qc["acc"], "figwig": [str(D / "out" / prod / b / "coverage.fw") for b in qc["batch"]]}) \
  .write_parquet(out / "figwig_index.parquet")
meta = pl.read_parquet("results/loganome_v1_runs.parquet").select(
    "acc", "organism", "bioproject", "sra_study", "biosample", "tissue", "cell_type", "dev_stage", "source_name",
    "librarylayout", "libraryselection", "instrument", "mbases", "avgspotlen", "releasedate")
runs = qc.join(annot, on="acc", how="left").join(meta, on="acc", how="left")
runs = runs.with_columns(A.tissue_label(runs).alias("tissue_label"))
runs = A.qc_flags(runs)

# expression embedding on QC-pass runs (needs enough runs)
passing = runs.filter(pl.col("qc_pass"))["acc"].to_list()
if len(passing) >= 50:
    emb = A.expression_embedding(con, out / "gene_sums.parquet", passing)
    runs = runs.join(emb, on="acc", how="left")
print(f"embedding {time.time() - t0:.0f}s", flush=True)
runs.write_parquet(out / "runs.parquet")

(runs.group_by("tissue_label").agg(pl.len().alias("runs"), pl.col("qc_pass").sum().alias("runs_qc_pass"),
                                   pl.col("bioproject").n_unique().alias("bioprojects"))
     .sort("runs", descending=True).write_parquet(out / "tissue_counts.parquet"))
(out / "DONE").touch()
print(f"done {prod}: {runs.height} runs, {len(passing)} QC pass, {time.time() - t0:.0f}s", flush=True)
