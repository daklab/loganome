"""Per-species aggregation of Loganome batch outputs: pooled junctions, per-run gene junction sums,
QC tables and expression embeddings.

Batch outputs (one directory per batch of up to 100 runs): junctions.parquet (acc, chrom, start, end,
w = summed k-mer abundance, n_seq), qc.parquet (one row per run), coverage.fw (one track per run).
"""
from pathlib import Path

import duckdb
import numpy as np
import polars as pl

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


def qc_flags(runs: pl.DataFrame) -> pl.DataFrame:
    """Add QC flags; thresholds are deliberately simple and recorded with the data."""
    rel = (pl.col("junc_w") / pl.col("kabp_aligned"))
    runs = runs.with_columns((rel / rel.median()).alias("rel_junction_density"))
    flags = {
        "flag_low_alignment": pl.col("frac_kabp_aligned") < 0.3,
        "flag_few_junctions": pl.col("n_junc_w5") < 1000,
        "flag_low_annotated": pl.col("frac_junc_w_annotated") < 0.5,
        "flag_low_splicing": pl.col("rel_junction_density") < 0.1,
    }
    runs = runs.with_columns([e.fill_null(True).alias(k) for k, e in flags.items()])
    return runs.with_columns((~pl.any_horizontal(list(flags))).alias("qc_pass"))


def tissue_label(df: pl.DataFrame) -> pl.Expr:
    """Free-text tissue label: tissue, else cell type, else source name; lower case, trimmed."""
    lab = pl.coalesce(pl.col("tissue"), pl.col("cell_type"), pl.col("source_name")).str.to_lowercase().str.strip_chars()
    return pl.when(lab.is_null() | (lab == "") | lab.is_in(["missing", "not applicable", "na", "n/a", "unknown"])) \
             .then(pl.lit("unknown")).otherwise(lab)


def expression_embedding(con, gene_sums: Path, accs: list, n_hvg: int = 2000, n_pcs: int = 30,
                         seed: int = 0) -> pl.DataFrame:
    """UMAP of runs from log CPM of per-gene junction sums, on the n_hvg most variable genes."""
    from sklearn.decomposition import PCA
    import umap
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
    del m
    pcs = PCA(n_components=min(n_pcs, len(genes), n - 1), random_state=seed).fit_transform(X)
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
