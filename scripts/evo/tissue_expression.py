"""Tissue-group mean expression per gene for one species (input to the cross-species expression comparisons).

Expression: log(1 + CPM) of per-gene junction sums (protein-coding genes; the measure used in the portal), averaged
over bulk, QC-passing tissue samples (not cell lines or cultured cells) of each tissue group. Groups need
>= MIN_RUNS runs from >= MIN_PROJECTS projects.
usage: tissue_expression.py <prod>
Output: data/evo/tissue_expr/<prod>.parquet (gene_id, tissue_group, mean, sd, n_runs, n_projects)
"""
import sys
from pathlib import Path

import polars as pl

from loganome import aggregate as A

MIN_RUNS, MIN_PROJECTS = 10, 2
prod = sys.argv[1]
D = Path("data/v1")
OUT = Path("data/evo/tissue_expr")
OUT.mkdir(parents=True, exist_ok=True)
runs = pl.read_parquet(D / "agg" / prod / "runs.parquet", columns=["acc", "bioproject", "qc_pass", "excluded"]) \
         .join(pl.read_parquet(D / "agg" / prod / "runs_tissue.parquet", columns=["acc", "tissue_group", "sample_type"]), on="acc")
runs = runs.filter(pl.col("qc_pass") & ~pl.col("excluded") & pl.col("tissue_group").is_not_null() & (pl.col("sample_type") == "tissue"))
grp = runs.group_by("tissue_group").agg(pl.len().alias("n_runs"), pl.col("bioproject").n_unique().alias("n_projects")) \
          .filter((pl.col("n_runs") >= MIN_RUNS) & (pl.col("n_projects") >= MIN_PROJECTS))
runs = runs.join(grp.select("tissue_group"), on="tissue_group")
pc = pl.read_parquet(D / "ref" / prod / "exons.parquet", columns=["gene_id", "gene_biotype"]).filter(pl.col("gene_biotype") == "protein_coding") \
       .select("gene_id").unique()
con = A.connect(Path(f"/scratch/{Path.home().name}_loganome_te/{prod}"), threads=8, memory="40GB")
con.register("r", runs.select("acc", "tissue_group").to_arrow())
con.register("pc", pc.to_arrow())
con.register("g", grp.to_arrow())
res = pl.from_arrow(con.execute(f"""
    WITH s AS (SELECT gs.acc, gs.gene_id, gs.w FROM read_parquet('{D / "agg" / prod / "gene_sums.parquet"}') gs SEMI JOIN r USING (acc) SEMI JOIN pc USING (gene_id)),
         t AS (SELECT acc, sum(w) AS tot FROM s GROUP BY 1),
         x AS (SELECT s.acc, r.tissue_group, s.gene_id, ln(1 + 1e6 * s.w / t.tot) AS x FROM s JOIN t USING (acc) JOIN r USING (acc))
    SELECT x.gene_id, x.tissue_group, sum(x.x) / any_value(g.n_runs) AS mean,
           sqrt(greatest(sum(x.x * x.x) / any_value(g.n_runs) - pow(sum(x.x) / any_value(g.n_runs), 2), 0)) AS sd,
           any_value(g.n_runs) AS n_runs, any_value(g.n_projects) AS n_projects
    FROM x JOIN g USING (tissue_group) GROUP BY 1, 2""").to_arrow_table())
res.write_parquet(OUT / f"{prod}.parquet")
print(prod, res["gene_id"].n_unique(), "genes;", grp.height, "tissue groups:", ", ".join(grp.sort("n_runs", descending=True)["tissue_group"].head(12)), flush=True)
