"""Per-species aggregation of Loganome batch outputs: pooled junctions, per-run gene junction sums,
QC tables and expression embeddings.

Batch outputs (one directory per batch of up to 100 runs): junctions.parquet (acc, chrom, start, end,
w = summed k-mer abundance, n_seq), qc.parquet (one row per run), coverage.fw (one track per run).
"""
from pathlib import Path

import duckdb
import numpy as np
import polars as pl

from loganome import junction_qc as J
from loganome import spliceai2_targets as T


def connect(tmp: Path, threads: int = 16, memory: str = "100GB") -> duckdb.DuckDBPyConnection:
    tmp.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    con.execute(f"SET threads={threads}; SET memory_limit='{memory}'; SET temp_directory='{tmp}'; "
                "SET preserve_insertion_order=false")
    return con


def pool_junctions(con, junction_files: list, out: Path) -> None:
    """Sum junction weights over runs: chrom, start, end, w, n_runs, n_seq."""
    con.execute(f"""COPY (SELECT chrom, start, "end", sum(w) AS w, count(*) AS n_runs, sum(n_seq) AS n_seq
                          FROM read_parquet({[str(f) for f in junction_files]}) GROUP BY ALL)
                    TO '{out}' (FORMAT parquet, COMPRESSION zstd)""")


def gene_junction_sums(con, junction_files: list, exons: pl.DataFrame, out: Path) -> pl.DataFrame:
    """Per run and protein-coding gene, the summed weight of junctions with an end at an annotated
    intron boundary of that gene (both ends inside the gene span). Also returns per-run annotation stats:
    junction weight total and the fraction at exactly annotated introns."""
    spans, ends = T.gene_tables(exons)
    intr = (exons.filter(pl.col("gene_biotype") == "protein_coding").sort("transcript_id", "start")
            .with_columns(pl.col("end").alias("s"), pl.col("start").shift(-1).over("transcript_id").alias("e"))
            .drop_nulls("e").select("chrom", pl.col("s").alias("start"), pl.col("e").alias("end")).unique())
    con.register("ends", ends.to_arrow())
    con.register("spans", spans.to_arrow())
    con.register("annot", intr.to_arrow())
    files = [str(f) for f in junction_files]
    con.execute(f"""COPY (
        WITH j AS (SELECT * FROM read_parquet({files})),
        g AS (SELECT j.acc, j.w, coalesce(e1.gene_id, e2.gene_id) AS gene_id, j.start, j."end", j.chrom
              FROM j LEFT JOIN ends e1 ON e1.chrom = j.chrom AND e1.pos = j.start
                     LEFT JOIN ends e2 ON e2.chrom = j.chrom AND e2.pos = j."end"
              WHERE coalesce(e1.gene_id, e2.gene_id) IS NOT NULL)
        SELECT g.acc, g.gene_id, sum(g.w)::FLOAT AS w FROM g JOIN spans s USING (gene_id)
        WHERE g.chrom = s.chrom AND g.start >= s.gstart AND g."end" <= s.gend
        GROUP BY ALL) TO '{out}' (FORMAT parquet, COMPRESSION zstd)""")
    return con.sql(f"""
        SELECT j.acc, sum(j.w) AS junc_w_total,
               sum(CASE WHEN a.start IS NOT NULL THEN j.w ELSE 0 END) / sum(j.w) AS frac_junc_w_annotated
        FROM read_parquet({files}) j LEFT JOIN annot a ON a.chrom = j.chrom AND a.start = j.start AND a."end" = j."end"
        GROUP BY 1""").pl()


def annotated_junction_stats(con, junction_files: list, introns: pl.DataFrame, out: Path) -> pl.DataFrame:
    """Per-run junction statistics that alignment artifacts do not inflate. Annotation-free STAR alignment of
    short unitigs produces many spurious long junctions with short anchors; they dominate junction counts and
    the annotated fraction in short-unitig libraries. Returns acc, n_annot (annotated introns detected),
    n_annot_w5 (with weight >= 5), junc_w_annot (their weight) and junc_w_long_novel (weight of junctions
    over 50 kb with neither end at an annotated splice site, a measure of artifact load).
    introns: chrom, start, end of annotated introns (junction_qc.annotated_introns)."""
    sites = pl.concat([introns.select("chrom", pl.col("start").alias("pos")),
                       introns.select("chrom", pl.col("end").alias("pos"))]).unique()
    con.register("intr", introns.to_arrow())
    con.register("asites", sites.to_arrow())
    files = [str(f) for f in junction_files]
    con.execute(f"""COPY (
        WITH j AS (SELECT acc, chrom, start, "end", w FROM read_parquet({files})),
        a AS (SELECT j.acc, count(*) AS n_annot, count(*) FILTER (WHERE j.w >= 5) AS n_annot_w5, sum(j.w) AS junc_w_annot
              FROM j SEMI JOIN intr USING (chrom, start, "end") GROUP BY 1),
        l AS (SELECT j.acc, sum(j.w) AS junc_w_long_novel FROM j
              ANTI JOIN asites s1 ON s1.chrom = j.chrom AND s1.pos = j.start
              ANTI JOIN asites s2 ON s2.chrom = j.chrom AND s2.pos = j."end"
              WHERE j."end" - j.start > 50000 GROUP BY 1)
        SELECT coalesce(a.acc, l.acc) AS acc, coalesce(n_annot, 0) AS n_annot, coalesce(n_annot_w5, 0) AS n_annot_w5,
               coalesce(junc_w_annot, 0) AS junc_w_annot, coalesce(junc_w_long_novel, 0) AS junc_w_long_novel
        FROM a FULL JOIN l USING (acc)) TO '{out}' (FORMAT parquet)""")
    return pl.read_parquet(out)


QC_FLAGS = {"flag_low_alignment": "under 30% of abundance aligned",
            "flag_few_annot_junctions": "under 1,000 annotated introns with weight ≥ 5",
            "flag_low_annot_density": "annotated junction density under a tenth of the species median"}


def qc_flags(runs: pl.DataFrame) -> pl.DataFrame:
    """Add QC flags and qc_pass. Needs frac_kabp_aligned, kabp_aligned and the annotated_junction_stats
    columns. The density reference is the median over runs not from excluded assays (column `excluded`,
    if present). Thresholds are deliberately simple and recorded with the data."""
    runs = runs.with_columns([pl.col(c).fill_null(0) for c in ["n_annot", "n_annot_w5", "junc_w_annot"]])
    dens = pl.col("junc_w_annot") / pl.col("kabp_aligned")
    ref = runs.filter(~pl.col("excluded")) if "excluded" in runs.columns else runs
    med = ref.select(dens.median()).item()
    runs = runs.with_columns((dens / med).alias("rel_annot_density"))
    flags = {"flag_low_alignment": pl.col("frac_kabp_aligned") < 0.3,
             "flag_few_annot_junctions": pl.col("n_annot_w5") < 1000,
             "flag_low_annot_density": pl.col("rel_annot_density") < 0.1}
    runs = runs.with_columns([e.fill_null(True).alias(k) for k, e in flags.items()])
    return runs.with_columns((~pl.any_horizontal(list(flags))).alias("qc_pass"))


def add_assay(runs: pl.DataFrame, assay: pl.DataFrame) -> pl.DataFrame:
    """Join the per-BioProject assay assignment (bioproject, assay, excluded) onto runs."""
    a = assay.select("bioproject", "assay", (pl.col("excluded").cast(pl.Utf8) == "true").alias("excluded"))
    return runs.drop([c for c in ("assay", "excluded") if c in runs.columns]).join(a, on="bioproject", how="left") \
               .with_columns(pl.col("excluded").fill_null(False))


def spliceai2_targets(con, pooled: Path, exons: pl.DataFrame, introns: pl.DataFrame, fasta: str, out: Path) -> None:
    """SpliceAI2-style site and junction usage from pooled junction weights, after filtering unannotated
    junctions (canonical motif on the gene strand, length <= the 99th percentile of annotated protein-coding
    intron length). Writes spliceai2_sites.parquet and spliceai2_junctions.parquet; gmax is stored so that a
    gene-level count threshold can be applied later."""
    spans, ends = T.gene_tables(exons)
    con.register("gends", ends.select("chrom", "pos").unique().to_arrow())
    cand = pl.from_arrow(con.execute(f"""
        SELECT chrom, start, "end", w AS count, n_runs FROM read_parquet('{pooled}') j
          SEMI JOIN gends g ON g.chrom = j.chrom AND g.pos = j.start
        UNION
        SELECT chrom, start, "end", w AS count, n_runs FROM read_parquet('{pooled}') j
          SEMI JOIN gends g ON g.chrom = j.chrom AND g.pos = j."end" """).to_arrow_table())
    pc = exons.filter(pl.col("gene_biotype") == "protein_coding")
    max_len = int(J.annotated_introns(pc).select((pl.col("end") - pl.col("start")).quantile(0.99)).item())
    jg = T.filter_novel(T.assign_genes(cand, spans, ends), introns, fasta, max_len)
    sites, junc = T.usage_targets(jg.drop("annotated"), min_gene_max=0)
    sites.write_parquet(out / "spliceai2_sites.parquet")
    junc.write_parquet(out / "spliceai2_junctions.parquet")


def tissue_label(df: pl.DataFrame) -> pl.Expr:
    """Free-text tissue label: tissue, else cell type, else source name; lower case, trimmed."""
    lab = pl.coalesce(pl.col("tissue"), pl.col("cell_type"), pl.col("source_name")).str.to_lowercase().str.strip_chars()
    return pl.when(lab.is_null() | (lab == "") | lab.is_in(["missing", "not applicable", "na", "n/a", "unknown"])) \
             .then(pl.lit("unknown")).otherwise(lab)


def expression_matrix(con, gene_sums: Path, accs: list, n_hvg: int = 2000) -> tuple[np.ndarray, list]:
    """Runs x genes matrix of log(1 + CPM) of per-gene junction sums on the n_hvg most variable genes
    (detected in at least 1% of runs). Returns (X, gene_ids); rows follow accs."""
    con.register("keep", pl.DataFrame({"acc": accs}).to_arrow())
    n = len(accs)
    con.execute(f"""CREATE OR REPLACE TEMP TABLE lc AS
        WITH g AS (SELECT * FROM read_parquet('{gene_sums}') SEMI JOIN keep USING (acc)),
             t AS (SELECT acc, sum(w) AS tot FROM g GROUP BY 1)
        SELECT g.acc, g.gene_id, ln(1 + 1e6 * g.w / t.tot)::FLOAT AS x FROM g JOIN t USING (acc)""")
    hvg = con.sql(f"""SELECT gene_id, sum(x) / {n} AS mean, sum(x * x) / {n} - pow(sum(x) / {n}, 2) AS var
                      FROM lc GROUP BY 1 HAVING count(*) >= {max(10, n // 100)} ORDER BY var DESC LIMIT {n_hvg}""").pl()
    genes = hvg["gene_id"].to_list()
    # integer indices joined in DuckDB: string-keyed rows for ~10^8 entries exhausted memory for large species
    con.register("hv", pl.DataFrame({"gene_id": genes, "gi": np.arange(len(genes), dtype=np.int32)}).to_arrow())
    con.register("ai", pl.DataFrame({"acc": accs, "ai": np.arange(n, dtype=np.int32)}).to_arrow())
    m = con.sql("SELECT ai.ai, hv.gi, lc.x FROM lc JOIN hv USING (gene_id) JOIN ai USING (acc)").fetchnumpy()
    X = np.zeros((n, len(genes)), dtype=np.float32)
    X[m["ai"], m["gi"]] = m["x"]
    return X, genes


def expression_embedding(con, gene_sums: Path, accs: list, n_hvg: int = 2000, n_pcs: int = 30,
                         seed: int = 0) -> pl.DataFrame:
    """UMAP of runs from log CPM of per-gene junction sums, on the n_hvg most variable genes."""
    from sklearn.decomposition import PCA
    import umap
    X, genes = expression_matrix(con, gene_sums, accs, n_hvg)
    pcs = PCA(n_components=min(n_pcs, len(genes), len(accs) - 1), random_state=seed).fit_transform(X)
    emb = umap.UMAP(n_neighbors=15, min_dist=0.3, random_state=seed).fit_transform(pcs)
    return pl.DataFrame({"acc": accs, "umap1": emb[:, 0], "umap2": emb[:, 1], "pc1": pcs[:, 0], "pc2": pcs[:, 1]})


def cross_project_agreement(xy: np.ndarray, label: np.ndarray, project: np.ndarray, k: int = 30,
                            seed: int = 0) -> tuple[float, float, int]:
    """Among each run's k nearest neighbours (rows of xy, n x d) that come from a different project,
    the fraction with the same label, averaged over runs that have such neighbours. Returns
    (observed, expected under label permutation, number of runs scored)."""
    from sklearn.neighbors import NearestNeighbors
    k = min(k, len(xy) - 1)
    if k < 1:
        return float("nan"), float("nan"), 0
    idx = NearestNeighbors(n_neighbors=k + 1).fit(xy).kneighbors(xy, return_distance=False)[:, 1:]
    other = project[idx] != project[:, None]
    keep = other.any(1)

    def score(lab):
        same = (lab[idx] == lab[:, None]) & other
        return float((same.sum(1)[keep] / other.sum(1)[keep]).mean())
    perm = np.random.default_rng(seed).permutation(label)
    return score(label), score(perm), int(keep.sum())
