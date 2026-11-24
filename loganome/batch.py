"""Per-batch processing of Logan unitig alignments: junction tables, QC and coverage figwig.

Input: BED12 of primary MAPQ>=5 alignments (bedtools bamtobed -bed12, one line per unitig), and
per-run tables of unitig id, mean k-mer abundance (ka) and length. Unitig ids are '<acc>_<index>'.
"""
from pathlib import Path

import duckdb
import numpy as np
import polars as pl

BED12_COLS = {"chrom": "VARCHAR", "start": "BIGINT", "end": "BIGINT", "name": "VARCHAR", "score": "INTEGER",
              "strand": "VARCHAR", "ts": "BIGINT", "te": "BIGINT", "rgb": "VARCHAR", "bc": "INTEGER",
              "bsizes": "VARCHAR", "bstarts": "VARCHAR"}


def blocks_and_junctions(bed12_files: list, ka_files: list, tmp: Path, threads: int = 8,
                         memory: str = "32GB") -> duckdb.DuckDBPyConnection:
    """Load alignments into DuckDB: tables `ka`, `blocks` (acc, name, chrom, bstart, bend, ka) and `junc`."""
    con = duckdb.connect(str(tmp / "batch.duckdb"))
    con.execute(f"SET threads={threads}; SET memory_limit='{memory}'; SET temp_directory='{tmp / 'duck_tmp'}'")
    con.execute(f"""CREATE TABLE ka AS SELECT * FROM read_csv({[str(f) for f in ka_files]}, delim='\t',
                    header=false, columns={{'id': 'VARCHAR', 'ka': 'DOUBLE', 'len': 'INTEGER'}})""")
    con.execute(f"""
      CREATE TABLE blocks AS
      WITH a AS (
        SELECT chrom, start, name,
               list_transform(string_split(rtrim(bsizes, ','), ','), lambda x: CAST(x AS BIGINT)) AS sz,
               list_transform(string_split(rtrim(bstarts, ','), ','), lambda x: CAST(x AS BIGINT)) AS st
        FROM read_csv({[str(f) for f in bed12_files]}, delim='\t', header=false, columns={BED12_COLS}))
      SELECT split_part(a.name, '_', 1) AS acc, a.name, a.chrom,
             a.start + unnest(a.st) AS bstart, a.start + unnest(a.st) + unnest(a.sz) AS bend, k.ka
      FROM a JOIN ka k ON k.id = a.name""")
    con.execute("""
      CREATE TABLE junc AS
      SELECT acc, chrom, istart AS start, iend AS "end", sum(ka) AS w, count(*) AS n_seq FROM (
        SELECT acc, chrom, ka, lag(bend) OVER (PARTITION BY name ORDER BY bstart) AS istart, bstart AS iend
        FROM blocks) WHERE istart IS NOT NULL AND iend > istart
      GROUP BY ALL""")
    return con


def run_qc(con: duckdb.DuckDBPyConnection) -> pl.DataFrame:
    return con.sql("""
      WITH k AS (SELECT split_part(id, '_', 1) AS acc, count(*) AS n_seq, sum(len) AS seq_bp,
                        sum(ka * len) AS kabp, sum(CASE WHEN len < 100 THEN 1 ELSE 0 END) AS n_short
                 FROM ka GROUP BY 1),
           b AS (SELECT acc, count(DISTINCT name) AS n_aligned, sum(ka * (bend - bstart)) AS kabp_aligned
                 FROM blocks GROUP BY 1),
           j AS (SELECT acc, count(*) AS n_junc, sum(w) AS junc_w, sum(CASE WHEN w >= 5 THEN 1 ELSE 0 END) AS n_junc_w5
                 FROM junc GROUP BY 1)
      SELECT k.*, b.n_aligned, b.kabp_aligned, b.kabp_aligned / k.kabp AS frac_kabp_aligned,
             j.n_junc, j.n_junc_w5, j.junc_w
      FROM k LEFT JOIN b USING (acc) LEFT JOIN j USING (acc) ORDER BY acc""").pl()


def coverage_intervals_sparse(chrom_blocks: pl.DataFrame):
    """Rounded ka-weighted coverage of one run on one chromosome as (starts, ends, values), from block
    endpoints only (no genome-length arrays). Adjacent intervals with equal value are merged."""
    pos = np.concatenate([chrom_blocks["bstart"].to_numpy(), chrom_blocks["bend"].to_numpy()])
    # integer arithmetic (ka in thousandths, round half up) so the result does not depend on row order;
    # with floats, sums landing on x.5 rounded differently depending on summation order
    k = np.rint(chrom_blocks["ka"].to_numpy() * 1000).astype(np.int64)
    dlt = np.concatenate([k, -k])
    up, inv = np.unique(pos, return_inverse=True)
    acc = np.cumsum(np.bincount(inv, weights=dlt).round().astype(np.int64))[:-1]
    cov = (acc + 500) // 1000
    s, e = up[:-1], up[1:]
    if len(cov) == 0:
        return s, e, cov.astype(np.uint32)
    change = np.concatenate([[True], cov[1:] != cov[:-1]])
    idx = np.flatnonzero(change)
    s, cov = s[idx], cov[idx]
    e = np.concatenate([s[1:], [e[-1]]])
    keep = cov > 0
    return s[keep], e[keep], cov[keep].astype(np.uint32)


def write_batch_figwig(con: duckdb.DuckDBPyConnection, accs: list, chrom_sizes: dict, path: Path,
                       n_jobs: int = 8) -> None:
    """One track per run, integer coverage, written run by run with chromosomes in `chrom_sizes` order
    (figwig 0.3.1 wrote unreadable multi-track files when chromosomes came in name-sorted order)."""
    from figwig import FigWigWriter
    con.execute("CREATE OR REPLACE TEMP TABLE chrom_order AS SELECT * FROM (VALUES "
                + ",".join(f"('{c}', {i})" for i, c in enumerate(chrom_sizes)) + ") t(chrom, ord)")

    def flush(w, acc, chrom, parts):
        if parts:
            s, e, v = coverage_intervals_sparse(pl.concat(parts))
            if len(s):
                w.write([chrom] * len(s), s, v.reshape(-1, 1), ends=e, tracks=acc)

    with FigWigWriter(str(path), chrom_sizes, accs, groups=1, n_jobs=n_jobs) as w:
        for acc in accs:
            # stream one run's blocks chromosome by chromosome (deep runs have >10^8 blocks)
            reader = con.sql(f"SELECT b.chrom, b.bstart, b.bend, b.ka FROM blocks b JOIN chrom_order o USING (chrom) "
                             f"WHERE b.acc = '{acc}' ORDER BY o.ord").to_arrow_reader(1_000_000)
            cur, parts = None, []
            for rb in reader:
                df = pl.from_arrow(rb)
                for (chrom,), cb in df.group_by(["chrom"], maintain_order=True):
                    if chrom != cur:
                        flush(w, acc, cur, parts)
                        cur, parts = chrom, []
                    parts.append(cb)
            flush(w, acc, cur, parts)


def verify_figwig(con: duckdb.DuckDBPyConnection, path: Path, accs: list, width: int = 100_000) -> float:
    """Read back a window around each of up to 3 runs' highest-coverage block and compare with a dense
    recomputation. Returns the maximum absolute difference (0 when the file is correct)."""
    from figwig import FigWigReader
    fw = FigWigReader(str(path))
    names = [t["name"] for t in fw.tracks]
    worst = 0.0
    for acc in accs[:: max(1, len(accs) // 3)][:3]:
        top = con.execute("SELECT chrom, bstart FROM blocks WHERE acc = ? ORDER BY ka DESC LIMIT 1", [acc]).fetchone()
        if top is None:
            continue
        chrom, center = top
        s0 = max(0, center - width // 2)
        b = pl.from_arrow(con.execute("SELECT bstart, bend, ka FROM blocks WHERE acc = ? AND chrom = ? AND bend > ? AND bstart < ?",
                        [acc, chrom, s0, s0 + width]).to_arrow_table())
        cb = pl.from_arrow(con.execute("SELECT bstart, bend, ka FROM blocks WHERE acc = ? AND chrom = ?", [acc, chrom]).to_arrow_table())
        s, e, v = coverage_intervals_sparse(cb)
        dense = np.zeros(width)
        for a, z, x in zip(s, e, v):
            if z > s0 and a < s0 + width:
                dense[max(a, s0) - s0:min(z, s0 + width) - s0] = x
        got = np.asarray(fw.read([chrom], [s0], width=width))[0, names.index(acc)]
        worst = max(worst, float(np.abs(got - dense).max()))
    return worst
