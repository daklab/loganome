"""SpliceAI2-style splice site and junction usage targets (Jaganathan et al., SpliceAI2 preprint).

Junction counts are pooled across runs per species. Junctions are kept if both ends fall in the same
annotated protein-coding gene and at least one end is an annotated donor/acceptor. Per gene,
donor (acceptor) usage of a position = summed counts of junctions using it as donor (acceptor),
divided by the largest such site count in the gene; junction usage = count / the same value.
SpliceAI2 applies a cube root to all usage values and keeps genes whose maximum count is >= 1000.
"""
import polars as pl


def gene_tables(exons: pl.DataFrame, biotype: str = "protein_coding"):
    ex = exons.filter(pl.col("gene_biotype") == biotype)
    spans = ex.group_by("gene_id").agg(pl.col("chrom").first(), pl.col("strand").first(),
                                       pl.col("start").min().alias("gstart"), pl.col("end").max().alias("gend"))
    intr = (ex.sort("transcript_id", "start")
            .with_columns(pl.col("end").alias("istart"), pl.col("start").shift(-1).over("transcript_id").alias("iend"))
            .drop_nulls("iend"))
    ends = pl.concat([intr.select("chrom", pl.col("istart").alias("pos"), "gene_id"),
                      intr.select("chrom", pl.col("iend").alias("pos"), "gene_id")]).unique()
    return spans, ends


def assign_genes(junc: pl.DataFrame, spans: pl.DataFrame, ends: pl.DataFrame) -> pl.DataFrame:
    """junc: chrom, start, end, count. Adds gene_id and strand; keeps junctions inside one annotated gene."""
    a = junc.join(ends.rename({"pos": "start"}), on=["chrom", "start"], how="left").rename({"gene_id": "g1"})
    a = a.join(ends.rename({"pos": "end"}), on=["chrom", "end"], how="left").rename({"gene_id": "g2"})
    a = a.with_columns(pl.coalesce("g1", "g2").alias("gene_id")).drop_nulls("gene_id").drop("g1", "g2")
    a = a.join(spans, on=["gene_id", "chrom"])
    a = a.filter((pl.col("start") >= pl.col("gstart")) & (pl.col("end") <= pl.col("gend")))
    extra = [c for c in junc.columns if c not in ("chrom", "start", "end", "count")]
    return a.unique(["chrom", "start", "end", "gene_id"]).select("gene_id", "strand", "chrom", "start", "end", "count", *extra)


PLUS = {("GT", "AG"), ("GC", "AG"), ("AT", "AC")}
MINUS = {("CT", "AC"), ("CT", "GC"), ("GT", "AT")}


def filter_novel(junc_g: pl.DataFrame, introns: pl.DataFrame, fasta: str, max_len: int) -> pl.DataFrame:
    """Keep annotated introns, and unannotated junctions with a canonical splice motif (GT-AG, GC-AG, AT-AC)
    on the gene's strand and length <= max_len. Annotation-free alignment of short unitigs yields spurious
    junctions with short anchors and lengths up to the aligner maximum; in the pilot (read-supported truth)
    motif + length raised the read support of unannotated junctions with one annotated end from 0.8 to 0.9."""
    import pysam
    j = junc_g.join(introns.with_columns(pl.lit(True).alias("annotated")), on=["chrom", "start", "end"], how="left") \
              .with_columns(pl.col("annotated").fill_null(False))
    nov = j.filter(~pl.col("annotated") & (pl.col("end") - pl.col("start") <= max_len))
    fa = pysam.FastaFile(fasta)
    ok = [((fa.fetch(c, s, s + 2).upper(), fa.fetch(c, e - 2, e).upper()) in (PLUS if st == "+" else MINUS))
          for c, s, e, st in nov.select("chrom", "start", "end", "strand").iter_rows()]
    nov = nov.filter(pl.Series(ok, dtype=pl.Boolean))
    return pl.concat([j.filter(pl.col("annotated")), nov])


def usage_targets(junc_g: pl.DataFrame, min_gene_max: float = 1000.0, cube_root: bool = True):
    """Return (site_usage, junction_usage) per gene, SpliceAI2 definition."""
    j = junc_g.with_columns(
        pl.when(pl.col("strand") == "+").then(pl.col("start")).otherwise(pl.col("end")).alias("donor"),
        pl.when(pl.col("strand") == "+").then(pl.col("end")).otherwise(pl.col("start")).alias("acceptor"))
    sites = pl.concat([
        j.group_by("gene_id", "chrom", pl.col("donor").alias("pos")).agg(pl.col("count").sum()).with_columns(pl.lit("donor").alias("type")),
        j.group_by("gene_id", "chrom", pl.col("acceptor").alias("pos")).agg(pl.col("count").sum()).with_columns(pl.lit("acceptor").alias("type"))])
    gmax = sites.group_by("gene_id").agg(pl.col("count").max().alias("gmax")).filter(pl.col("gmax") >= min_gene_max)
    f = (lambda e: e.pow(1 / 3)) if cube_root else (lambda e: e)
    sites = sites.join(gmax, on="gene_id").with_columns(f(pl.col("count") / pl.col("gmax")).alias("usage"))
    junc = j.join(gmax, on="gene_id").with_columns(f(pl.col("count") / pl.col("gmax")).alias("usage"))
    return sites, junc
