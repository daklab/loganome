"""Diagnostics for the junctions of a run: how much junction weight is at annotated introns, at
novel combinations of annotated splice sites, or at unannotated sites, and the splice-site motifs.

Junction coordinates follow the batch outputs: an intron spans [start, end) on the genome (0-based),
so the donor dinucleotide (plus strand) is genome[start:start+2] and the acceptor genome[end-2:end].
"""
import polars as pl
import pysam

CANONICAL = {("GT", "AG"): "GT-AG", ("CT", "AC"): "GT-AG", ("GC", "AG"): "GC-AG", ("CT", "GC"): "GC-AG",
             ("AT", "AC"): "AT-AC", ("GT", "AT"): "AT-AC"}


def annotated_introns(exons: pl.DataFrame) -> pl.DataFrame:
    """chrom, start, end of introns between consecutive exons of each transcript (all biotypes)."""
    return (exons.sort("transcript_id", "start")
            .with_columns(pl.col("end").alias("s"), pl.col("start").shift(-1).over("transcript_id").alias("e"))
            .drop_nulls("e").select("chrom", pl.col("s").alias("start"), pl.col("e").alias("end")).unique())


def classify(junctions: pl.DataFrame, introns: pl.DataFrame, fasta: str | None = None) -> pl.DataFrame:
    """Add columns: cls (annotated, known sites, one known site, novel sites), motif (GT-AG, GC-AG, AT-AC,
    other; needs fasta) and intron length. junctions needs chrom, start, end, w."""
    sites = pl.concat([introns.select("chrom", pl.col("start").alias("pos")), introns.select("chrom", pl.col("end").alias("pos"))]).unique()
    j = (junctions.join(introns.with_columns(pl.lit(True).alias("ann")), on=["chrom", "start", "end"], how="left")
         .join(sites.with_columns(pl.lit(True).alias("k1")), left_on=["chrom", "start"], right_on=["chrom", "pos"], how="left")
         .join(sites.with_columns(pl.lit(True).alias("k2")), left_on=["chrom", "end"], right_on=["chrom", "pos"], how="left")
         .with_columns(pl.when(pl.col("ann")).then(pl.lit("annotated"))
                       .when(pl.col("k1") & pl.col("k2")).then(pl.lit("known sites"))
                       .when(pl.col("k1") | pl.col("k2")).then(pl.lit("one known site"))
                       .otherwise(pl.lit("novel sites")).alias("cls"),
                       (pl.col("end") - pl.col("start")).alias("ilen")).drop("ann", "k1", "k2"))
    if fasta:
        fa = pysam.FastaFile(fasta)
        mot = [CANONICAL.get((fa.fetch(c, s, s + 2).upper(), fa.fetch(c, e - 2, e).upper()), "other")
               for c, s, e in j.select("chrom", "start", "end").iter_rows()]
        j = j.with_columns(pl.Series("motif", mot))
    return j


def summarize(j: pl.DataFrame) -> dict:
    """Weight fractions by class and motif, and the median intron length of unannotated weight."""
    tot = j["w"].sum()
    out = {f"w_{k}": float(v) / tot for k, v in j.group_by("cls").agg(pl.col("w").sum()).iter_rows()}
    if "motif" in j.columns:
        out.update({f"w_{k}": float(v) / tot for k, v in j.group_by("motif").agg(pl.col("w").sum()).iter_rows()})
        un = j.filter(pl.col("cls") != "annotated")
        out["unannot_canonical"] = float(un.filter(pl.col("motif") != "other")["w"].sum() / max(un["w"].sum(), 1e-9))
    un = j.filter(pl.col("cls") == "novel sites")
    out["novel_median_ilen"] = float(un["ilen"].median()) if un.height else float("nan")
    out["n_junc"] = j.height
    return out
