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


def write_species_figwig(path: str | Path, runs: dict, chrom_sizes: dict, group_size: int = 32,
                         n_jobs: int = 8) -> None:
    """One figwig per species, one integer track per run, runs grouped `group_size` per group.

    runs: {acc: blocks DataFrame (chrom, start, end, ka)}. Chromosomes are written in `chrom_sizes`
    order: figwig 0.3.1 wrote unreadable multi-track files (no error at write time) when chromosomes
    were written in name-sorted order, so callers should verify with a read afterwards.
    """
    from figwig import FigWigWriter
    names = list(runs)
    groups = [names[i:i + group_size] for i in range(0, len(names), group_size)]
    with FigWigWriter(str(path), chrom_sizes, names, groups=groups, n_jobs=n_jobs) as w:
        for chrom, n in chrom_sizes.items():
            for g in groups:
                cov = np.zeros((len(g), n), dtype=np.float64)
                for i, acc in enumerate(g):
                    b = runs[acc].filter(pl.col("chrom") == chrom)
                    if b.height == 0:
                        continue
                    d = np.zeros(n + 1)
                    np.add.at(d, b["start"].to_numpy(), b["ka"].to_numpy())
                    np.add.at(d, b["end"].to_numpy(), -b["ka"].to_numpy())
                    cov[i] = np.rint(np.cumsum(d[:-1]))
                if not cov.any():
                    continue
                brk = np.flatnonzero(np.any(np.diff(cov, axis=1) != 0, axis=0)) + 1
                s = np.concatenate([[0], brk])
                e = np.concatenate([brk, [n]])
                v = cov[:, s].T
                k = v.any(1)
                w.write([chrom] * int(k.sum()), s[k], v[k].astype(np.uint32), ends=e[k], tracks=g)
