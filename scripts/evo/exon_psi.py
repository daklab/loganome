"""Tissue-level inclusion (PSI) of orthologous exons in one species (input to the splicing comparisons).

Junction weights of the exon's two inclusion junctions and its skipping junction (data/evo/exon_map/<prod>.parquet) are
pooled over bulk, QC-passing tissue samples of each tissue group (same groups as tissue_expression.py);
PSI = mean(inc1, inc2) / (mean(inc1, inc2) + skip), reported when the pooled total is >= MIN_TOTAL. psi_se: standard error
from replicate-level PSI (projects, or pseudo-replicates when a tissue has < 3 projects; evo.replicate_se).
usage: exon_psi.py <prod>   Output: data/evo/exon_psi/<prod>.parquet
"""
import sys
from pathlib import Path

import polars as pl

from loganome import aggregate as A
from loganome import evo

MIN_TOTAL, MIN_RUNS, MIN_PROJECTS = 20.0, 10, 2
prod = sys.argv[1]
D = Path("data/v1")
OUT = Path("data/evo/exon_psi")
OUT.mkdir(parents=True, exist_ok=True)
ex = pl.read_parquet(f"data/evo/exon_map/{prod}.parquet")
if "gene" not in ex.columns:  # human table
    ex = ex.with_columns(pl.col("human_gene").alias("gene"), pl.col("human_exon").alias("exon"))
ex = ex.with_row_index("eid")
J = pl.concat([ex.select("eid", "chrom", pl.col(f"{k}_s").alias("start"), pl.col(f"{k}_e").alias("end"), pl.lit(k).alias("kind"))
               for k in ("inc1", "inc2", "skip")])
runs = pl.read_parquet(D / "agg" / prod / "runs.parquet", columns=["acc", "bioproject", "qc_pass", "excluded"]) \
         .join(pl.read_parquet(D / "agg" / prod / "runs_tissue.parquet", columns=["acc", "tissue_group", "sample_type"]), on="acc")
runs = runs.filter(pl.col("qc_pass") & ~pl.col("excluded") & pl.col("tissue_group").is_not_null() & (pl.col("sample_type") == "tissue"))
grp = runs.group_by("tissue_group").agg(pl.len().alias("n_runs"), pl.col("bioproject").n_unique().alias("n_projects")) \
          .filter((pl.col("n_runs") >= MIN_RUNS) & (pl.col("n_projects") >= MIN_PROJECTS))
runs = runs.join(grp.select("tissue_group"), on="tissue_group")
files = sorted(str(p) for p in (D / "out" / prod).glob("b*/junctions.parquet"))
con = A.connect(Path(f"/scratch/{Path.home().name}_loganome_psi/{prod}"), threads=8, memory="50GB")
con.register("r", evo.replicate_groups(runs).to_arrow())
con.register("jx", J.select("chrom", "start", "end").unique().to_arrow())
w = pl.from_arrow(con.execute(f"""
    SELECT r.tissue_group, r.rep, j.chrom, j.start, j."end", sum(j.w) AS w
    FROM read_parquet({files}) j SEMI JOIN jx USING (chrom, start, "end") JOIN r USING (acc) GROUP BY ALL""").to_arrow_table())
xr = J.join(w, on=["chrom", "start", "end"]).pivot(on="kind", index=["eid", "tissue_group", "rep"], values="w", aggregate_function="sum").fill_null(0)
for k in ("inc1", "inc2", "skip"):
    if k not in xr.columns:
        xr = xr.with_columns(pl.lit(0.0).alias(k))
xr = xr.with_columns(((pl.col("inc1") + pl.col("inc2")) / 2).alias("inc")).with_columns((pl.col("inc") + pl.col("skip")).alias("total"))
se = evo.replicate_se(xr, ["eid"], "tissue_group", "inc", "total")
x = xr.group_by("eid", "tissue_group").agg(pl.col("inc").sum(), pl.col("skip").sum())
x = x.with_columns((pl.col("inc") + pl.col("skip")).alias("total")).filter(pl.col("total") >= MIN_TOTAL) \
     .with_columns((pl.col("inc") / pl.col("total")).alias("psi"))
x = x.join(se, on=["eid", "tissue_group"], how="left")
res = x.join(ex.select("eid", "human_gene", "human_exon", "gene", "exon", "length"), on="eid").join(grp, on="tissue_group") \
       .select("human_gene", "human_exon", "gene", "exon", "length", "tissue_group", "inc", "skip", "psi", pl.col("se").alias("psi_se"), "n_rep", "n_runs", "n_projects")
res.write_parquet(OUT / f"{prod}.parquet")
alt = res.filter((pl.col("psi") > 0.1) & (pl.col("psi") < 0.9))
print(prod, f"{res.select('human_gene', 'human_exon').n_unique()} exons with PSI; {alt.select('human_gene', 'human_exon').n_unique()} alternative (0.1-0.9) in some tissue", flush=True)
