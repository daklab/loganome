"""Orthology and cross-species utilities for the evolutionary comparisons.

Orthologs are anchored on human genes (Ensembl Compara 116 protein homologies). Species not in Compara
(Ensembl Rapid Release) are mapped by protein best hits (MMseqs2) to a close relative that is in Compara,
and inherit that relative's human orthologs.
"""
import gzip
import re
import subprocess
from pathlib import Path

import numpy as np
import polars as pl

COMPARA_COLS = ["gene_stable_id", "species", "identity", "homology_type", "homology_gene_stable_id", "homology_species",
                "homology_identity", "is_high_confidence"]


def read_compara(path: str | Path, species: list | None = None) -> pl.DataFrame:
    """Pairwise homologies of one Compara species file: gene, other_gene, other_species, type, identities."""
    df = pl.read_csv(path, separator="\t", columns=COMPARA_COLS, null_values="NULL", infer_schema_length=0)
    if species is not None:
        df = df.filter(pl.col("homology_species").is_in(species))
    return df.select(pl.col("gene_stable_id").alias("gene"), pl.col("homology_gene_stable_id").alias("other_gene"),
                     pl.col("homology_species").alias("other_species"), pl.col("homology_type").alias("type"),
                     pl.col("identity").cast(pl.Float64), pl.col("homology_identity").cast(pl.Float64).alias("other_identity"),
                     pl.col("is_high_confidence").cast(pl.Int8, strict=False).alias("high_conf"))


def longest_proteins(pep_fa_gz: str | Path, out_fa: str | Path) -> pl.DataFrame:
    """Write the longest protein per gene from an Ensembl pep FASTA; return protein -> gene (and chromosome)."""
    best, cur, seq = {}, None, []

    def flush():
        if cur:
            pid, gid, chrom = cur
            s = "".join(seq)
            if gid not in best or len(s) > len(best[gid][1]):
                best[gid] = (pid, s, chrom)
    with gzip.open(pep_fa_gz, "rt") as f:
        for line in f:
            if line.startswith(">"):
                flush()
                pid = line[1:].split()[0]
                g = re.search(r"gene:(\S+)", line)
                c = re.search(r"(?:chromosome|primary_assembly|scaffold):[^:]+:([^:]+):", line)
                cur, seq = (pid, g.group(1).split(".")[0] if g else pid, c.group(1) if c else ""), []
            else:
                seq.append(line.strip())
        flush()
    with open(out_fa, "w") as o:
        for gid, (pid, s, _) in best.items():
            o.write(f">{gid}\n{s}\n")
    return pl.DataFrame({"gene": list(best), "chrom": [v[2] for v in best.values()]})


def best_hits(query_fa: str, target_fa: str, tmp: str | Path, threads: int = 8) -> pl.DataFrame:
    """MMseqs2 easy-search best hit per query (bitscore): query, target, pident, bits."""
    tmp = Path(tmp)
    tmp.mkdir(parents=True, exist_ok=True)
    out = tmp / "hits.m8"
    subprocess.run(["bash", "-lc", f"module load mmseqs2 >/dev/null 2>&1; mmseqs easy-search {query_fa} {target_fa} {out} {tmp}/mm "
                    f"--threads {threads} -s 7.5 -e 1e-5 --format-output query,target,pident,bits >/dev/null"], check=True)
    h = pl.read_csv(out, separator="\t", has_header=False, new_columns=["query", "target", "pident", "bits"])
    return h.sort("bits", descending=True).unique("query", keep="first")


def reciprocal_best_hits(a_fa: str, b_fa: str, tmp: str | Path, threads: int = 8) -> pl.DataFrame:
    """Gene pairs that are each other's best hit: a, b, pident."""
    ab = best_hits(a_fa, b_fa, Path(tmp) / "ab", threads)
    ba = best_hits(b_fa, a_fa, Path(tmp) / "ba", threads)
    return ab.join(ba.select(pl.col("query").alias("target"), pl.col("target").alias("query")), on=["query", "target"]) \
             .select(pl.col("query").alias("a"), pl.col("target").alias("b"), "pident")


def tau(x: np.ndarray, axis: int = -1) -> np.ndarray:
    """Tissue specificity tau (Yanai et al. 2005) of non-negative expression along `axis`: 0 broad, 1 specific."""
    mx = x.max(axis=axis, keepdims=True)
    n = x.shape[axis]
    with np.errstate(invalid="ignore", divide="ignore"):
        t = (1 - x / mx).sum(axis=axis) / (n - 1)
    return np.where(mx.squeeze(axis) > 0, t, np.nan)
