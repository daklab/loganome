"""Size and write time of per-run unitig coverage figwigs for the pilot species.

usage: figwig_test.py <pilot_dir> <runs_tsv> <out_dir>
"""
import sys
import time
from pathlib import Path

import polars as pl

from loganome.tracks import write_species_figwig

pilot_dir, runs_tsv, out_dir = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
out_dir.mkdir(parents=True, exist_ok=True)
SP = {"Drosophila melanogaster": "dmel", "Danio rerio": "drer"}
runs = pl.read_csv(runs_tsv, separator="\t")
rows = []
for org, sp in SP.items():
    ref = pilot_dir / sp / "ref"
    sizes = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(ref / "genome.fa.fai")}
    blocks = {a: pl.read_parquet(pilot_dir / sp / a / "intermediate" / "blocks.parquet")
              for a in runs.filter(pl.col("organism") == org)["acc"]}
    for round_int in (False, True):
        p = out_dir / f"{sp}_unitig_cov_{'int' if round_int else 'f32'}.fw"
        t = time.time()
        write_species_figwig(p, blocks, sizes, round_int=round_int)
        rows.append({"species": sp, "values": "int" if round_int else "float32", "tracks": len(blocks),
                     "genome_mb": sum(sizes.values()) / 1e6, "bytes": p.stat().st_size,
                     "mb_per_track": p.stat().st_size / len(blocks) / 1e6, "write_s": time.time() - t})
        print(rows[-1], flush=True)
pl.DataFrame(rows).write_csv(out_dir / "figwig_sizes.tsv", separator="\t")
