"""Training-target features from Logan unitig alignments, and the same features from read alignments.

Features: base-level coverage, splice-site usage (SSU), poly(A) sites. Coordinates are 0-based.
Logan sequences are unstranded (canonical k-mers), so coverage is unstranded; poly(A) strand is
inferred from the clip (A-run after the alignment end = plus strand, T-run before the start = minus).
"""
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import polars as pl
import pysam
from scipy.stats import pearsonr, spearmanr

SSU_WIN = 5  # an unspliced alignment counts at site b if it covers [b - 5, b + 5)


def _run(cmd: str) -> str:
    return subprocess.run(["bash", "-lc", cmd], capture_output=True, text=True, check=True).stdout


def polya_clips(bam: str | Path, weights: dict | None = None, min_len: int = 6, min_frac: float = 0.9,
                min_mapq: int = 5, keep_ids=None) -> pl.DataFrame:
    """Poly(A) evidence from soft clips: A-run clipped after the end (+) or T-run clipped before the start (-)."""
    rows = []
    with pysam.AlignmentFile(str(bam)) as f:
        for r in f.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.mapping_quality < min_mapq:
                continue
            if keep_ids is not None and r.query_name not in keep_ids:
                continue
            ct = r.cigartuples
            if ct[0][0] != 4 and ct[-1][0] != 4:
                continue
            q = r.query_sequence
            w = weights.get(r.query_name, 0.0) if weights is not None else 1.0
            if ct[-1][0] == 4 and ct[-1][1] >= min_len:
                s = q[-ct[-1][1]:]
                if s.count("A") / len(s) >= min_frac:
                    rows.append((r.reference_name, r.reference_end, "+", w))
            if ct[0][0] == 4 and ct[0][1] >= min_len:
                s = q[:ct[0][1]]
                if s.count("T") / len(s) >= min_frac:
                    rows.append((r.reference_name, r.reference_start, "-", w))
    return pl.DataFrame(rows, orient="row", schema={"chrom": pl.Utf8, "pos": pl.Int64, "strand": pl.Utf8,
                                                    "w": pl.Float64})


def polya_sites(clips: pl.DataFrame, min_w: float) -> pl.DataFrame:
    return clips.group_by("chrom", "pos", "strand").agg(pl.col("w").sum()).filter(pl.col("w") >= min_w)


def _near(a: pl.DataFrame, b: pl.DataFrame, tol: int) -> pl.Series:
    """For each site in a, whether b has a site on the same chrom and strand within tol bp."""
    if a.height == 0:
        return pl.Series([], dtype=pl.Boolean)
    if b.height == 0:
        return pl.Series([False] * a.height)
    bb = b.select("chrom", "strand", pl.col("pos").alias("bpos")).sort("bpos")
    j = a.with_row_index("_i").sort("pos").join_asof(bb, left_on="pos", right_on="bpos", by=["chrom", "strand"],
                                                    strategy="nearest")
    return j.sort("_i").select(((pl.col("pos") - pl.col("bpos")).abs() <= tol).fill_null(False)).to_series()


def polya_metrics(logan_sites: pl.DataFrame, read_sites: pl.DataFrame, annot_ends: pl.DataFrame,
                  tol: int = 50) -> dict:
    return {"n_polya_logan": logan_sites.height, "n_polya_reads": read_sites.height,
            "polya_logan_near_annot": _near(logan_sites, annot_ends, tol).mean(),
            "polya_reads_near_annot": _near(read_sites, annot_ends, tol).mean(),
            "polya_logan_near_reads": _near(logan_sites, read_sites, tol).mean(),
            "polya_reads_recalled_by_logan": _near(read_sites, logan_sites, tol).mean()}


def annotated_3p_ends(exons: pl.DataFrame) -> pl.DataFrame:
    t = exons.group_by("transcript_id").agg(pl.col("chrom").first(), pl.col("strand").first(),
                                            pl.col("start").min(), pl.col("end").max())
    return t.select("chrom", "strand", pl.when(pl.col("strand") == "+").then(pl.col("end"))
                    .otherwise(pl.col("start")).alias("pos")).unique()


def read_unique_blocks_bed(bam: str | Path, out_bed: str | Path) -> None:
    """Aligned blocks of uniquely mapped reads (MAPQ 255 in STAR), split at N."""
    _run(f"module load samtools/1.21 bedtools/2.31.0-GCC-12.3.0 >/dev/null 2>&1; "
         f"samtools view -b -q 255 {bam} | bedtools bamtobed -split -i stdin | cut -f1-3 > {out_bed}")


def site_table(junc: pl.DataFrame, wcol: str) -> pl.DataFrame:
    """Splice sites from junctions: 'L' = intron start (exon end on the left), 'R' = intron end."""
    left = junc.group_by("chrom", pl.col("start").alias("pos")).agg(pl.col(wcol).sum().alias("J")) \
               .with_columns(pl.lit("L").alias("side"))
    right = junc.group_by("chrom", pl.col("end").alias("pos")).agg(pl.col(wcol).sum().alias("J")) \
                .with_columns(pl.lit("R").alias("side"))
    return pl.concat([left, right])


def spanning_weight(sites: pl.DataFrame, blocks_bed: str | Path, weighted: bool) -> pl.DataFrame:
    """Weight of unspliced blocks fully covering [pos - SSU_WIN, pos + SSU_WIN) for each site."""
    win = sites.select("chrom", (pl.col("pos") - SSU_WIN).clip(0).alias("s"), (pl.col("pos") + SSU_WIN).alias("e"),
                       "pos").unique()
    with tempfile.TemporaryDirectory() as d:
        wb = Path(d) / "win.bed"
        win.select("chrom", "s", "e", "pos").write_csv(wb, separator="\t", include_header=False)
        if weighted:  # blocks bed has ka in column 4
            out = _run(f"module load bedtools/2.31.0-GCC-12.3.0 >/dev/null 2>&1; "
                       f"bedtools intersect -a {wb} -b {blocks_bed} -f 1.0 -wa -wb | cut -f1,4,8")
            if not out:
                return win.select("chrom", "pos", pl.lit(0.0).alias("U"))
            df = pl.read_csv(out.encode(), separator="\t", has_header=False,
                             schema={"chrom": pl.Utf8, "pos": pl.Int64, "ka": pl.Float64})
            return df.group_by("chrom", "pos").agg(pl.col("ka").sum().alias("U"))
        out = _run(f"module load bedtools/2.31.0-GCC-12.3.0 >/dev/null 2>&1; "
                   f"bedtools intersect -a {wb} -b {blocks_bed} -f 1.0 -c | cut -f1,4,5")
        return pl.read_csv(out.encode(), separator="\t", has_header=False,
                           schema={"chrom": pl.Utf8, "pos": pl.Int64, "U": pl.Float64})


def ssu(sites: pl.DataFrame, span: pl.DataFrame) -> pl.DataFrame:
    return sites.join(span, on=["chrom", "pos"], how="left").with_columns(pl.col("U").fill_null(0.0)) \
                .with_columns((pl.col("J") / (pl.col("J") + pl.col("U"))).alias("ssu"))


def ssu_metrics(ssu_reads: pl.DataFrame, ssu_logan: pl.DataFrame, min_reads: int = 20) -> dict:
    key = ["chrom", "pos", "side"]
    r = ssu_reads.filter(pl.col("J") + pl.col("U") >= min_reads)
    m = r.join(ssu_logan.select(*key, pl.col("J").alias("Jl"), pl.col("U").alias("Ul"), pl.col("ssu").alias("ssu_l")),
               on=key, how="left")
    has = m.filter((pl.col("Jl").fill_null(0) + pl.col("Ul").fill_null(0)) > 0)
    alt = has.filter(pl.col("ssu") < 0.9)  # sites with appreciable non-usage in reads
    return {"n_sites_reads": r.height, "ssu_sites_covered": has.height / max(r.height, 1),
            "ssu_spearman": spearmanr(has["ssu"], has["ssu_l"]).statistic if has.height > 10 else np.nan,
            "ssu_mae": (has["ssu"] - has["ssu_l"]).abs().mean(),
            "ssu_spearman_lt0.9": spearmanr(alt["ssu"], alt["ssu_l"]).statistic if alt.height > 10 else np.nan,
            "n_sites_lt0.9": alt.height}


def _cov_array(n: int, starts, ends, vals) -> np.ndarray:
    d = np.zeros(n + 1, dtype=np.float64)
    np.add.at(d, starts, vals)
    np.add.at(d, ends, -np.asarray(vals))
    return np.cumsum(d[:-1]).astype(np.float32)


def coverage_metrics(logan_blocks: pl.DataFrame, read_bg: pl.DataFrame, chrom_sizes: dict,
                     genes: pl.DataFrame, bin_bp: int = 32, min_gene_len: int = 1000) -> tuple[dict, pl.DataFrame]:
    """Compare ka-weighted Logan coverage with unique-read coverage.

    genes: chrom, start, end, gene_id for expressed genes (gene span). Returns per-gene shape correlation
    of log1p coverage in bin_bp bins, plus pooled 128 bp bin correlation and exonic dropout.
    """
    per_gene, pooled_r, pooled_l = [], [], []
    for chrom, g in genes.filter((pl.col("end") - pl.col("start")) >= min_gene_len).group_by("chrom"):
        chrom = chrom[0]
        n = chrom_sizes[chrom]
        lb = logan_blocks.filter(pl.col("chrom") == chrom)
        rb = read_bg.filter(pl.col("chrom") == chrom)
        cl = _cov_array(n, lb["start"].to_numpy(), lb["end"].to_numpy(), lb["ka"].to_numpy())
        cr = _cov_array(n, rb["start"].to_numpy(), rb["end"].to_numpy(), rb["cov"].to_numpy())
        for gid, s, e in g.select("gene_id", "start", "end").iter_rows():
            nb = (e - s) // bin_bp
            xr = np.log1p(cr[s:s + nb * bin_bp].reshape(nb, bin_bp).mean(1))
            xl = np.log1p(cl[s:s + nb * bin_bp].reshape(nb, bin_bp).mean(1))
            if xr.std() > 0 and xl.std() > 0:
                per_gene.append((gid, pearsonr(xr, xl).statistic, (cl[s:e] > 0).mean()))
            n128 = (e - s) // 128
            pooled_r.append(cr[s:s + n128 * 128].reshape(n128, 128).mean(1))
            pooled_l.append(cl[s:s + n128 * 128].reshape(n128, 128).mean(1))
    pg = pl.DataFrame(per_gene, orient="row", schema=["gene_id", "shape_r", "frac_bp_logan"])
    pr, pll = np.concatenate(pooled_r), np.concatenate(pooled_l)
    out = {"n_genes_cov": pg.height, "cov_gene_shape_r_median": pg["shape_r"].median(),
           "cov_bins128_pearson_log": pearsonr(np.log1p(pr), np.log1p(pll)).statistic,
           "cov_bins128_spearman": spearmanr(pr, pll).statistic,
           "cov_read_bins_with_logan": (pll[pr >= 5] > 0).mean()}
    return out, pg
