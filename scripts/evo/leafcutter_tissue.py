"""Leafcutter intron clusters and tissue-level intron PSI for one species (junction-centric splicing comparisons).

Runs: bulk, QC-passing tissue samples of tissue groups with >= 10 runs from >= 2 projects (as tissue_expression.py).
Junctions pooled over these runs (leafcutter.candidate_junctions; unannotated junctions in >= max(10, 1% of) runs);
clusters at a 1% intron ratio (leafcutter -p 0.01), >= 2 introns, pooled weight >= 30, >= 1 annotated intron.
Tissue PSI of an intron: its pooled weight in the tissue group / the cluster's, reported when the cluster weight is >= 20.
usage: leafcutter_tissue.py <prod>
Outputs: data/evo/leafcutter/<prod>.introns.parquet (iid, chrom, start, end, strand, cluster, annotated, w),
         data/evo/leafcutter/<prod>.psi.parquet (iid, tissue_group, w, cluster_w, psi)
"""
import sys
from pathlib import Path

import polars as pl

from loganome import aggregate as A
from loganome import leafcutter as LC

MIN_RUNS_T, MIN_PROJECTS, MIN_CLU_T = 10, 2, 20.0
prod = sys.argv[1]
D = Path("data/v1")
OUT = Path("data/evo/leafcutter")
OUT.mkdir(parents=True, exist_ok=True)
runs = pl.read_parquet(D / "agg" / prod / "runs.parquet", columns=["acc", "bioproject", "qc_pass", "excluded"]) \
         .join(pl.read_parquet(D / "agg" / prod / "runs_tissue.parquet", columns=["acc", "tissue_group", "sample_type"]), on="acc")
runs = runs.filter(pl.col("qc_pass") & ~pl.col("excluded") & pl.col("tissue_group").is_not_null() & (pl.col("sample_type") == "tissue"))
grp = runs.group_by("tissue_group").agg(pl.len().alias("n"), pl.col("bioproject").n_unique().alias("np")) \
          .filter((pl.col("n") >= MIN_RUNS_T) & (pl.col("np") >= MIN_PROJECTS))
runs = runs.join(grp.select("tissue_group"), on="tissue_group")
files = sorted((D / "out" / prod).glob("b*/junctions.parquet"))
exons = pl.read_parquet(D / "ref" / prod / "exons.parquet")
con = A.connect(Path(f"/scratch/{Path.home().name}_loganome_lct/{prod}"), threads=8, memory="100GB")
pooled = LC.candidate_junctions(con, files, runs["acc"].to_list(), exons, str(D / "ref" / prod / "genome.fa"), max(10, int(0.01 * runs.height)))
introns = LC.cluster_introns(pooled, 0.01, 30.0, require_annotated=True).with_row_index("iid")
introns.write_parquet(OUT / f"{prod}.introns.parquet")
con.register("intr", introns.select("iid", "chrom", "start", "end", "cluster").to_arrow())
con.register("r", runs.select("acc", "tissue_group").to_arrow())
w = pl.from_arrow(con.execute(f"""
    SELECT i.iid, i.cluster, r.tissue_group, sum(j.w) AS w
    FROM read_parquet({[str(f) for f in files]}) j JOIN r USING (acc) JOIN intr i USING (chrom, start, "end") GROUP BY ALL""").to_arrow_table())
w = w.with_columns(pl.col("w").sum().over("cluster", "tissue_group").alias("cluster_w")).filter(pl.col("cluster_w") >= MIN_CLU_T) \
     .with_columns((pl.col("w") / pl.col("cluster_w")).alias("psi"))
# introns of a covered cluster that are absent in a tissue have PSI 0
cov = w.select("cluster", "tissue_group", "cluster_w").unique()
full = introns.select("iid", "cluster").join(cov, on="cluster").join(w.select("iid", "tissue_group", "w", "psi"), on=["iid", "tissue_group"], how="left") \
              .with_columns(pl.col("w").fill_null(0.0), pl.col("psi").fill_null(0.0))
full.select("iid", "tissue_group", "w", "cluster_w", "psi").write_parquet(OUT / f"{prod}.psi.parquet")
alt = full.filter((pl.col("psi") >= 0.05) & (pl.col("psi") <= 0.95))
print(f"{prod}: {introns.height} introns in {introns['cluster'].n_unique()} clusters; {grp.height} tissues; "
      f"{alt['iid'].n_unique()} introns with PSI 0.05-0.95 in some tissue", flush=True)
