"""Annotation-free pilot: junction and cassette-exon recovery when neither reads nor Logan alignments use a GTF.

usage: analyze_noannot.py <pilot_dir> <runs_tsv> <out_tsv>
"""
import sys
from pathlib import Path

import polars as pl

from loganome import pilot as P

pilot_dir, runs_tsv, out_tsv = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
SP = {"Drosophila melanogaster": "dmel", "Danio rerio": "drer"}
key = ["chrom", "start", "end"]
rows = []
for r in pl.read_csv(runs_tsv, separator="\t").iter_rows(named=True):
    sp, acc = SP[r["organism"]], r["acc"]
    ref, d = pilot_dir / sp / "ref", pilot_dir / sp / r["acc"]
    n = d / "noannot"
    annot = pl.read_parquet(ref / "introns.parquet").select(key).unique().with_columns(pl.lit(True).alias("is_annot"))
    reads = P.read_star_sj(n / "star_reads" / "SJ.out.tab")
    reads = reads.join(annot, on=key, how="left").with_columns(pl.col("is_annot").fill_null(False))
    events = P.cassette_events(reads)
    for kind in ("contigs", "unitigs"):
        ka = P.load_ka(d / "logan" / f"{kind}.ka.tsv")
        J1, _, _ = P.parse_logan_bam(n / f"{kind}.bam", ka)
        J2, _, _ = P.parse_logan_bam(n / f"{kind}.short.bam", ka)
        lj = P.junction_table(pl.concat([J1, J2]))
        m = {"species": sp, "acc": acc, "kind": kind, "annotation": "none"}
        m |= P.junction_metrics(lj, reads, annot.drop("is_annot"))
        rj = reads.filter(pl.col("uniq") >= 10).join(lj.select(*key, "w"), on=key, how="left")
        for lab, sel in (("annot", rj.filter(pl.col("is_annot"))), ("novel", rj.filter(~pl.col("is_annot")))):
            m[f"recall_reads10_{lab}"] = sel["w"].is_not_null().mean()
            m[f"n_reads10_{lab}"] = sel.height
        m |= P.cassette_recovery(events, lj)[0]
        rows.append(m)
        print(acc, kind, {k: round(v, 3) if isinstance(v, float) else v for k, v in m.items()}, flush=True)
pl.DataFrame(rows).write_csv(out_tsv, separator="\t")
