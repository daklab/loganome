"""Loganome v1 progress and runtime projection from finished batches."""
from pathlib import Path

import polars as pl

D = Path("data/v1")
m = pl.read_csv(D / "manifest.tsv", separator="\t")
runs_per_sp = pl.read_parquet("results/loganome_v1_runs.parquet").join(
    pl.read_csv("results/loganome_v1_species.tsv", separator="\t").select("species_taxid", "ensembl_production_name"),
    on="species_taxid").group_by("ensembl_production_name").agg(
    pl.len().alias("runs"), (pl.col("mbases").sum() / 1e6).alias("read_tbp"))
rows = []
for d in D.glob("out/*/b*/DONE"):
    b = d.parent
    t = dict(l.split("\t") for l in (b / "timing_sh.tsv").read_text().split("\n") if l)
    rows.append({"prod": b.parent.name, "batch": int(b.name[1:]), **{k: int(v) for k, v in t.items()},
                 "n_ok": pl.read_parquet(b / "qc.parquet").height,
                 "unitig_gb": int((b / "download_bytes.txt").read_text()) / 1e9,
                 "fw_mb": (b / "coverage.fw").stat().st_size / 1e6})
refs = len(list(D.glob("ref/*/DONE")))
print(f"references built: {refs}/38; batches done: {len(rows)}/{m.height}")
if rows:
    df = pl.DataFrame(rows).with_columns(pl.sum_horizontal("download", "split", "minimap2", "star", "process").alias("wall_s"))
    print(df.group_by("prod").agg(pl.len().alias("batches"), pl.col("wall_s").mean().alias("mean_wall_s"),
                                  (pl.col("wall_s").sum() / pl.col("n_ok").sum()).alias("s_per_run"),
                                  (pl.col("unitig_gb").sum() / pl.col("n_ok").sum()).alias("gb_per_run"),
                                  (pl.col("fw_mb").sum() / pl.col("n_ok").sum()).alias("fw_mb_per_run")))
    print(df.select([pl.col(c).sum() / pl.col("n_ok").sum() for c in ["download", "split", "minimap2", "star", "process"]]))
