"""Pairwise divergence times (TimeTree 5 API, median of studies) for the 38 Loganome species plus human and mouse.
Output: results/evo/divergence_times.tsv (taxid_a, taxid_b, species_a, species_b, mya)."""
import io
import itertools
import time
import urllib.request

import polars as pl

sp = pl.read_csv("results/loganome_v1_species.tsv", separator="\t").select(pl.col("ensembl_production_name").alias("prod"), pl.col("species_taxid").alias("taxid"))
sp = pl.concat([sp, pl.DataFrame({"prod": ["homo_sapiens", "mus_musculus"], "taxid": [9606, 10090]})])
rows = []
for (pa, ta), (pb, tb) in itertools.combinations(sp.iter_rows(), 2):
    for attempt in range(4):
        try:
            txt = urllib.request.urlopen(f"https://timetree.org/api/pairwise/{ta}/{tb}", timeout=60).read().decode()
            r = pl.read_csv(io.StringIO(txt))
            age = r["precomputed_age"][0] if r.height else None
            break
        except Exception as e:
            age = None
            time.sleep(3 * (attempt + 1))
    rows.append({"species_a": pa, "species_b": pb, "taxid_a": ta, "taxid_b": tb, "mya": age})
    time.sleep(0.3)
out = pl.DataFrame(rows)
out.write_csv("results/evo/divergence_times.tsv", separator="\t")
print(out.height, "pairs;", out["mya"].null_count(), "missing")
