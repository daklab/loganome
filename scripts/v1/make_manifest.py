"""Split Loganome v1 runs into batches of up to 100 runs from one species; write run lists and manifest."""
from pathlib import Path

import polars as pl

BATCH = 100
D = Path("data/v1")
sp = pl.read_csv("results/loganome_v1_species.tsv", separator="\t").select("species_taxid", "ensembl_production_name")
runs = pl.read_parquet("results/loganome_v1_runs.parquet").join(sp, on="species_taxid").sort("ensembl_production_name", "acc")
rows = []
for (prod,), g in runs.group_by(["ensembl_production_name"], maintain_order=True):
    (D / "batches" / prod).mkdir(parents=True, exist_ok=True)
    accs = g["acc"].to_list()
    for b in range(0, len(accs), BATCH):
        f = D / "batches" / prod / f"b{b // BATCH:05d}.txt"
        f.write_text("\n".join(accs[b:b + BATCH]) + "\n")
        rows.append((len(rows), prod, b // BATCH, str(f.resolve()), len(accs[b:b + BATCH])))
pl.DataFrame(rows, orient="row", schema=["task", "prod", "batch", "runs_file", "n_runs"]).write_csv(
    D / "manifest.tsv", separator="\t")
print(len(rows), "batches,", runs.height, "runs")
