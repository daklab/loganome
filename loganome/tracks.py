"""Coverage tracks from Logan aligned blocks (ka-weighted, unstranded) and figwig output."""
from pathlib import Path

import numpy as np
import polars as pl


def coverage_intervals(blocks: pl.DataFrame, chrom_sizes: dict, round_int: bool = False):
    """Piecewise-constant coverage as non-overlapping intervals: yields (chrom, starts, ends, values)."""
    for (chrom,), b in blocks.group_by(["chrom"]):
        n = chrom_sizes[chrom]
        d = np.zeros(n + 1, dtype=np.float64)
        np.add.at(d, b["start"].to_numpy(), b["ka"].to_numpy())
        np.add.at(d, b["end"].to_numpy(), -b["ka"].to_numpy())
        c = np.cumsum(d[:-1])
        c[np.abs(c) < 1e-6] = 0.0
        if round_int:
            c = np.rint(c)
        brk = np.flatnonzero(np.diff(c)) + 1
        starts = np.concatenate([[0], brk])
        ends = np.concatenate([brk, [n]])
        vals = c[starts]
        keep = vals != 0
        yield chrom, starts[keep], ends[keep], vals[keep].astype(np.float32 if not round_int else np.uint32)


def write_species_figwig(path: str | Path, runs: dict, chrom_sizes: dict, round_int: bool = False,
                         n_jobs: int = 8) -> None:
    """One figwig per species, one track per run. runs: {acc: blocks DataFrame (chrom, start, end, ka)}."""
    from figwig import FigWigWriter
    names = list(runs)
    with FigWigWriter(str(path), chrom_sizes, names, n_jobs=n_jobs, groups=1) as w:
        for t, acc in enumerate(names):
            for chrom, s, e, v in sorted(coverage_intervals(runs[acc], chrom_sizes, round_int), key=lambda x: x[0]):
                if len(s):
                    w.write([chrom] * len(s), s, v.reshape(-1, 1), ends=e, tracks=acc)
