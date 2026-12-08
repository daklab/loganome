"""Define genome-browser profiles for one species: bulk runs passing QC, grouped by tissue group and
sample class (tissue vs cultured cells, cell lines, organoids, stem cell-derived), large groups split
into expression clusters, and outlier runs removed.

usage: browser_profiles.py <prod>
Outputs in data/v1/browser/<prod>/: members.parquet (acc, profile, cluster, outlier, dist),
profiles.parquet (profile, tissue_group, sample_class, cluster, n_runs, n_outliers, n_projects,
kabp_aligned, top_labels, name).
"""
import sys
from pathlib import Path

import numpy as np
import polars as pl

from loganome import aggregate as A
from loganome import browser as B

MIN_RUNS, CLUSTER_MIN_GROUP, CLUSTER_MIN_SIZE = 10, 100, 30
prod = sys.argv[1]
D = Path("data/v1")
agg, out = D / "agg" / prod, D / "browser" / prod
out.mkdir(parents=True, exist_ok=True)

runs = pl.read_parquet(agg / "runs.parquet", columns=["acc", "bioproject", "qc_pass", "excluded", "kabp_aligned", "tissue_label"]) \
         .join(pl.read_parquet(agg / "runs_tissue.parquet", columns=["acc", "term_name", "tissue_group", "sample_type"]), on="acc")
runs = runs.filter(pl.col("qc_pass") & ~pl.col("excluded") & pl.col("tissue_group").is_not_null())
runs = runs.with_columns(pl.when(pl.col("sample_type").is_in(["tissue", "whole organism", "unknown"])).then(pl.lit("tissue"))
                         .otherwise(pl.col("sample_type")).alias("sample_class"))
sizes = runs.group_by("tissue_group", "sample_class").len().filter(pl.col("len") >= MIN_RUNS)
runs = runs.join(sizes.select("tissue_group", "sample_class"), on=["tissue_group", "sample_class"])
print(f"{prod}: {runs.height} runs in {sizes.height} groups", flush=True)

con = A.connect(Path(f"/scratch/{Path.home().name}_loganome_gb/{prod}"), threads=8, memory="60GB")
accs = runs["acc"].to_list()
X, _ = A.expression_matrix(con, agg / "gene_sums.parquet", accs)
row = {a: i for i, a in enumerate(accs)}

mem = []
for (tg, sc), g in runs.group_by("tissue_group", "sample_class", maintain_order=True):
    idx = np.array([row[a] for a in g["acc"]])
    pcs = B.group_pcs(X[idx])
    lab = B.cluster_group(pcs, min_size=CLUSTER_MIN_SIZE) if len(idx) >= CLUSTER_MIN_GROUP else np.zeros(len(idx), dtype=int)
    out_, d = B.outliers(pcs, lab)
    mem.append(g.select("acc", "bioproject", "kabp_aligned", "tissue_label", "term_name", "tissue_group", "sample_class")
                .with_columns(pl.Series("cluster", lab.astype(np.int64)), pl.Series("outlier", out_), pl.Series("dist", d)))
M = pl.concat(mem)

# profiles: clusters with >= MIN_RUNS non-outlier runs
keep = M.filter(~pl.col("outlier"))
prof = (keep.group_by("tissue_group", "sample_class", "cluster")
            .agg(pl.len().alias("n_runs"), pl.col("bioproject").n_unique().alias("n_projects"),
                 pl.col("kabp_aligned").sum().alias("kabp_aligned"))
            .filter(pl.col("n_runs") >= MIN_RUNS))
nout = M.filter(pl.col("outlier")).group_by("tissue_group", "sample_class", "cluster").len().rename({"len": "n_outliers"})
top = (keep.group_by("tissue_group", "sample_class", "cluster", "tissue_label").len()
           .sort("len", descending=True)
           .group_by("tissue_group", "sample_class", "cluster", maintain_order=True)
           .agg(pl.struct("tissue_label", "len").head(3).alias("top")))
prof = prof.join(nout, on=["tissue_group", "sample_class", "cluster"], how="left").join(top, on=["tissue_group", "sample_class", "cluster"]) \
           .with_columns(pl.col("n_outliers").fill_null(0))
ncl = prof.group_by("tissue_group", "sample_class").len().rename({"len": "n_clusters"})
prof = prof.join(ncl, on=["tissue_group", "sample_class"]).sort("tissue_group", "sample_class", "n_runs", descending=[False, False, True])


def name(r):
    labs = ", ".join(f"{t['tissue_label']} {round(100 * t['len'] / r['n_runs'])}%" for t in r["top"])
    base = r["tissue_group"] + ("" if r["sample_class"] == "tissue" else f" ({r['sample_class']})")
    return f"{base}{'' if r['n_clusters'] == 1 else ' · cluster ' + str(r['rank'])}: {labs}"


prof = prof.with_columns(pl.col("n_runs").rank("ordinal", descending=True).over("tissue_group", "sample_class").cast(pl.Int32).alias("rank"))
prof = prof.with_columns(pl.Series("top_labels", ["; ".join(f"{t['tissue_label']} ({t['len']})" for t in r["top"]) for r in prof.iter_rows(named=True)]),
                         pl.Series("name", [name(r) for r in prof.iter_rows(named=True)])) \
           .with_row_index("profile").drop("top")
M = M.join(prof.select("tissue_group", "sample_class", "cluster", "profile"), on=["tissue_group", "sample_class", "cluster"], how="left")
M.select("acc", "profile", "tissue_group", "sample_class", "cluster", "outlier", "dist").write_parquet(out / "members.parquet")
prof.write_parquet(out / "profiles.parquet")
print(f"{prod}: {prof.height} profiles from {keep.filter(pl.col('acc').is_in(M.filter(pl.col('profile').is_not_null())['acc'].implode())).height} runs; "
      f"{M['outlier'].sum()} outliers; {(ncl['n_clusters'] > 1).sum()} groups split", flush=True)
