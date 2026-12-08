"""Apply the revised QC (annotated-junction based), assay assignments and filtered SpliceAI2 targets to an
existing per-species aggregate, without re-pooling junctions. Equivalent to the corresponding steps of
aggregate_species.py. The previous runs.parquet and SpliceAI2 tables are moved to <trash>/.
usage: update_runs_qc.py <prod> [trash_dir]
"""
import os
import shutil
import sys
import time
from pathlib import Path

import polars as pl

from loganome import aggregate as A
from loganome import junction_qc as J

prod = sys.argv[1]
trash = Path(sys.argv[2] if len(sys.argv) > 2 else "/scratch/trash/loganome_v1_qc1") / prod
trash.mkdir(parents=True, exist_ok=True)
D = Path("data/v1")
out = D / "agg" / prod
t0 = time.time()
con = A.connect(Path(f"/scratch/{Path.home().name}_loganome_upd/{prod}"), memory=os.environ.get("AGG_MEM", "100GB"))
exons = pl.read_parquet(D / "ref" / prod / "exons.parquet")
introns = J.annotated_introns(exons)
if not (out / "runs_annot_junc.parquet").exists():
    A.annotated_junction_stats(con, sorted((D / "out" / prod).glob("b*/junctions.parquet")), introns, out / "runs_annot_junc.parquet")

old = ["flag_low_alignment", "flag_few_junctions", "flag_low_annotated", "flag_low_splicing", "rel_junction_density",
       "qc_pass", "umap1", "umap2", "pc1", "pc2", "assay", "excluded", "n_annot", "n_annot_w5", "junc_w_annot",
       "junc_w_long_novel", "rel_annot_density", "flag_few_annot_junctions", "flag_low_annot_density"]
runs = pl.read_parquet(out / "runs.parquet")
runs = runs.drop([c for c in old if c in runs.columns]).join(pl.read_parquet(out / "runs_annot_junc.parquet"), on="acc", how="left")
runs = A.add_assay(runs, pl.read_csv("results/bioproject_assay.tsv", separator="\t", infer_schema=False))
runs = A.qc_flags(runs)
passing = runs.filter(pl.col("qc_pass") & ~pl.col("excluded"))["acc"].to_list()
if len(passing) >= 50:
    runs = runs.join(A.expression_embedding(con, out / "gene_sums.parquet", passing), on="acc", how="left")
print(f"{prod}: embedding of {len(passing)} runs {time.time() - t0:.0f}s", flush=True)
for f in ["runs.parquet", "tissue_counts.parquet", "spliceai2_sites.parquet", "spliceai2_junctions.parquet"]:
    if (out / f).exists() and not (trash / f).exists():  # keep the original from the first update
        shutil.move(out / f, trash / f)
runs.write_parquet(out / "runs.parquet")
(runs.filter(~pl.col("excluded")).group_by("tissue_label")
     .agg(pl.len().alias("runs"), pl.col("qc_pass").sum().alias("runs_qc_pass"), pl.col("bioproject").n_unique().alias("bioprojects"))
     .sort("runs", descending=True).write_parquet(out / "tissue_counts.parquet"))
A.spliceai2_targets(con, out / "junctions_pooled.parquet", exons, introns, str(D / "ref" / prod / "genome.fa"), out)
print(f"done {prod}: {runs.height} runs, {runs['excluded'].sum()} excluded assay, {len(passing)} bulk QC pass; "
      f"{time.time() - t0:.0f}s", flush=True)
