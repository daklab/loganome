"""Leafcutter-style intron clustering (Li et al. 2018) on pooled junction weights.

Introns sharing a splice site (same chromosome and strand) are linked into clusters; introns with less than `min_ratio` of
their cluster's pooled weight are removed and the rest re-clustered until stable. Clusters need >= 2 introns, a pooled
weight >= `min_clu` and, optionally, at least one annotated intron.
"""
import numpy as np
import polars as pl


def components(df: pl.DataFrame) -> np.ndarray:
    """Connected components of introns linked by a shared start or end (same chrom and strand)."""
    n = df.height
    parent = np.arange(n)

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for key in (["chrom", "strand", "start"], ["chrom", "strand", "end"]):
        g = df.with_row_index("i").group_by(key).agg(pl.col("i"))
        for idx in g["i"]:
            if len(idx) > 1:
                r = find(idx[0])
                for x in idx[1:]:
                    rx = find(x)
                    if rx != r:
                        parent[rx] = r
    return np.array([find(i) for i in range(n)])


def cluster_introns(df: pl.DataFrame, min_ratio: float = 0.01, min_clu: float = 30.0, require_annotated: bool = True) -> pl.DataFrame:
    """df: chrom, start, end, strand, w (pooled weight), annotated. Returns the clustered introns with an integer `cluster`."""
    df = df.select("chrom", "start", "end", "strand", "w", "annotated")
    while True:
        df = df.with_columns(pl.Series("clu", components(df)))
        df = df.with_columns((pl.col("w") / pl.col("w").sum().over("clu")).alias("ratio"))
        keep = df.filter(pl.col("ratio") >= min_ratio)
        if keep.height == df.height:
            break
        df = keep.drop("clu", "ratio")
    f = (pl.len().over("clu") >= 2) & (pl.col("w").sum().over("clu") >= min_clu)
    if require_annotated:
        f = f & pl.col("annotated").any().over("clu")
    df = df.filter(f)
    ids = {c: i for i, c in enumerate(df.select("clu").unique(maintain_order=True)["clu"])}
    return df.with_columns(pl.col("clu").replace_strict(ids, return_dtype=pl.Int32).alias("cluster")).drop("clu", "ratio") \
             .sort("cluster", "start", "end")


def candidate_junctions(con, junction_files: list, accs: list, exons: pl.DataFrame, fasta: str, min_runs: int) -> pl.DataFrame:
    """Pooled junctions over `accs`: kept if annotated, or with a canonical motif, length <= the 99th-percentile protein-coding
    intron and seen in >= min_runs runs. Strand from the motif, else from the annotation. Columns: chrom, start, end, w, n_runs,
    annotated, strand, motif."""
    from loganome import browser as B
    from loganome import junction_qc as J
    con.register("keep_runs", pl.DataFrame({"acc": accs}).to_arrow())
    files = [str(f) for f in junction_files]
    pooled = pl.from_arrow(con.execute(f"""
        SELECT j.chrom, j.start, j."end", sum(j.w) AS w, count(*) AS n_runs
        FROM read_parquet({files}) j SEMI JOIN keep_runs USING (acc) GROUP BY ALL""").to_arrow_table())
    # junctions on contigs absent from the genome (e.g. recount3 alt/random contigs) cannot be strand-typed
    chroms = [l.split("\t")[0] for l in open(fasta + ".fai")]
    pooled = pooled.filter(pl.col("chrom").is_in(chroms))
    intr = J.annotated_introns(exons)
    pc = J.annotated_introns(exons.filter(pl.col("gene_biotype") == "protein_coding"))
    max_len = int(pc.select((pl.col("end") - pl.col("start")).quantile(0.99)).item())
    pooled = pooled.join(intr.with_columns(pl.lit(True).alias("annotated")), on=["chrom", "start", "end"], how="left") \
                   .with_columns(pl.col("annotated").fill_null(False))
    pooled = pooled.filter(pl.col("annotated") | ((pl.col("n_runs") >= min_runs) & (pl.col("end") - pl.col("start") <= max_len)))
    pooled = B.junction_motifs(pooled, fasta).filter(pl.col("annotated") | (pl.col("motif") != "non-canonical"))
    strand_of = dict(zip(zip(exons["chrom"], exons["start"]), exons["strand"]))
    return pooled.with_columns(pl.when(pl.col("strand") == ".").then(
        pl.struct("chrom", "end").map_elements(lambda r: strand_of.get((r["chrom"], r["end"]), "."), return_dtype=pl.Utf8))
        .otherwise(pl.col("strand")).alias("strand")).filter(pl.col("strand") != ".")


def key_introns(introns: pl.DataFrame, exon_labels: pl.DataFrame) -> pl.DataFrame:
    """Match clustered introns to human exon pairs. exon_labels: human_gene, human_exon, chrom, start, end of the species'
    exons mapped to human exons. An intron's left end is an exon end and its right end an exon start; when both map to exons
    i < j of the same human gene the key is "gene:i-j" and span = j - i (1 = adjacent, >= 2 = exon skipping)."""
    e = exon_labels
    left = e.select("chrom", pl.col("end").alias("start"), pl.col("human_gene").alias("g_l"), pl.col("human_exon").alias("k_l")).unique(["chrom", "start"])
    right = e.select("chrom", pl.col("start").alias("end"), pl.col("human_gene").alias("g_r"), pl.col("human_exon").alias("k_r")).unique(["chrom", "end"])
    I = introns.join(left, on=["chrom", "start"], how="left").join(right, on=["chrom", "end"], how="left")
    ok = pl.col("g_l").is_not_null() & (pl.col("g_l") == pl.col("g_r")) & (pl.col("k_l") != pl.col("k_r"))
    lo, hi = pl.min_horizontal("k_l", "k_r"), pl.max_horizontal("k_l", "k_r")
    return I.with_columns(pl.when(ok).then(pl.format("{}:{}-{}", "g_l", lo, hi)).alias("key"), pl.when(ok).then(hi - lo).alias("span")) \
            .drop("g_l", "k_l", "g_r", "k_r")
