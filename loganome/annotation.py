"""GTF-derived annotation tables: transcript BED12, annotated introns, collapsed gene exons."""
import gzip
import re
from collections import defaultdict
from pathlib import Path

import polars as pl

_ATTR = re.compile(r'(\S+) "([^"]*)"')


def read_exons(gtf: str | Path) -> pl.DataFrame:
    """Exon records (0-based half-open) with gene_id, gene_biotype, transcript_id."""
    rows = []
    op = gzip.open if str(gtf).endswith(".gz") else open
    with op(gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[2] != "exon":
                continue
            a = dict(_ATTR.findall(p[8]))
            rows.append((p[0], int(p[3]) - 1, int(p[4]), p[6], a.get("gene_id"),
                         a.get("gene_biotype", a.get("gene_type")), a.get("transcript_id")))
    return pl.DataFrame(rows, orient="row",
                        schema=["chrom", "start", "end", "strand", "gene_id", "gene_biotype", "transcript_id"])


def write_bed12(exons: pl.DataFrame, out: str | Path) -> None:
    """Transcript models as BED12 (for minimap2 --junc-bed)."""
    with open(out, "w") as f:
        for (tx,), g in exons.sort("start").group_by(["transcript_id"], maintain_order=True):
            s, e = g["start"].to_list(), g["end"].to_list()
            t0, t1 = s[0], max(e)
            sizes = ",".join(str(b - a) for a, b in zip(s, e))
            starts = ",".join(str(a - t0) for a in s)
            f.write(f"{g['chrom'][0]}\t{t0}\t{t1}\t{tx}\t0\t{g['strand'][0]}\t{t0}\t{t1}\t0\t"
                    f"{len(s)}\t{sizes}\t{starts}\n")


def introns(exons: pl.DataFrame) -> pl.DataFrame:
    """Annotated introns (chrom, start, end) as 0-based half-open intron coordinates."""
    out = (exons.sort("transcript_id", "start")
           .with_columns(pl.col("end").alias("istart"),
                         pl.col("start").shift(-1).over("transcript_id").alias("iend"))
           .drop_nulls("iend")
           .select("chrom", pl.col("istart").alias("start"), pl.col("iend").alias("end"), "strand"))
    return out.unique()


def collapsed_gene_exons(exons: pl.DataFrame) -> pl.DataFrame:
    """Union of exons per gene: chrom, start, end, gene_id (non-overlapping within gene)."""
    rows = []
    for (gid,), g in exons.sort("start").group_by(["gene_id"], maintain_order=True):
        chrom = g["chrom"][0]
        cs, ce = None, None
        for a, b in zip(g["start"].to_list(), g["end"].to_list()):
            if cs is None:
                cs, ce = a, b
            elif a <= ce:
                ce = max(ce, b)
            else:
                rows.append((chrom, cs, ce, gid))
                cs, ce = a, b
        rows.append((chrom, cs, ce, gid))
    return pl.DataFrame(rows, orient="row", schema=["chrom", "start", "end", "gene_id"]).sort("chrom", "start")
