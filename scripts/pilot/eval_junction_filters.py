"""Evaluate junction filters against read support in the pilot runs (annotation-free alignments).

For each pilot run, junctions are extracted from the annotation-free unitig alignments (minimap2 for
>=100 bp, STAR for shorter; primary, MAPQ >= 5) with their source aligner and minimum anchor. A
junction is read-supported if the run's read alignment (STAR) reports it with >= 1 unique read.
For unannotated junctions, the script reports precision (read-supported fraction) and recall of
filters that use only quantities stored in the v1 tables (weight, sequences, length, motif, and for
zebrafish the number of v1 runs with the junction).
Output: results/pilot/junction_filter_eval.tsv
"""
from pathlib import Path

import polars as pl
import pysam

from loganome import junction_qc as J

P = Path("data/pilot")


def bam_junctions(bam: str, source: str) -> pl.DataFrame:
    rows = []
    for r in pysam.AlignmentFile(bam):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.mapping_quality < 5:
            continue
        pos, anchors, introns = r.reference_start, [0], []
        for op, n in r.cigartuples:
            if op in (0, 7, 8):  # M = X
                anchors[-1] += n
                pos += n
            elif op == 2:  # D
                pos += n
            elif op == 3:  # N
                introns.append((pos, pos + n))
                anchors.append(0)
                pos += n
        for i, (s, e) in enumerate(introns):
            rows.append((r.reference_name, s, e, r.query_name, min(anchors[i], anchors[i + 1])))
    return pl.DataFrame(rows, orient="row", schema={"chrom": pl.Utf8, "start": pl.Int64, "end": pl.Int64, "name": pl.Utf8,
                                                    "anchor": pl.Int64}).with_columns(pl.lit(source).alias("source"))


out = []
for sp in ["drer", "dmel"]:
    intr = J.annotated_introns(pl.read_parquet(P / sp / "ref" / "exons.parquet"))
    pooled = None
    if sp == "drer":  # species-wide recurrence from the v1 pooled table
        pooled = pl.read_parquet("data/v1/agg/danio_rerio/junctions_pooled.parquet", columns=["chrom", "start", "end", "n_runs"])
    for d in sorted(p for p in (P / sp).iterdir() if p.name != "ref"):
        ka = pl.read_csv(d / "logan" / "unitigs.ka.tsv", separator="\t", schema_overrides={"id": pl.Utf8, "ka": pl.Float64}) \
               .rename({"id": "name"})
        j = pl.concat([bam_junctions(str(d / "noannot" / "unitigs.bam"), "minimap2"),
                       bam_junctions(str(d / "noannot" / "unitigs.short.bam"), "STAR")]).join(ka.select("name", "ka"), on="name")
        per = j.group_by("chrom", "start", "end").agg(pl.col("ka").sum().alias("w"), pl.len().alias("n_seq"),
                                                      pl.col("anchor").max().alias("max_anchor"),
                                                      (pl.col("source") == "minimap2").any().alias("mm2"))
        sj = pl.read_csv(d / "star" / "SJ.out.tab", separator="\t", has_header=False,
                         new_columns=["chrom", "s", "e", "strand", "motif", "annot", "uniq", "multi", "ovh"],
                         schema_overrides={"chrom": pl.Utf8})
        sj = sj.filter(pl.col("uniq") >= 1).select("chrom", (pl.col("s") - 1).alias("start"), pl.col("e").alias("end")) \
               .with_columns(pl.lit(True).alias("read"))
        c = J.classify(per, intr, str(P / sp / "ref" / "genome.fa")).join(sj, on=["chrom", "start", "end"], how="left") \
             .with_columns(pl.col("read").fill_null(False), pl.lit(sp).alias("sp"), pl.lit(d.name).alias("acc"))
        if pooled is not None:
            c = c.join(pooled, on=["chrom", "start", "end"], how="left").with_columns(pl.col("n_runs").fill_null(0))
        out.append(c)
        print(sp, d.name, c.height, flush=True)
A = pl.concat(out, how="diagonal_relaxed")
A.write_parquet("results/pilot/junction_filter_eval.parquet")

nov = A.filter(pl.col("cls") != "annotated")
canon = pl.col("motif") != "other"
filters = {
    "none": pl.lit(True),
    "canonical": canon,
    "length <= 50 kb": pl.col("ilen") <= 50_000,
    "canonical & length <= 50 kb": canon & (pl.col("ilen") <= 50_000),
    "n_seq >= 2": pl.col("n_seq") >= 2,
    "w >= 5": pl.col("w") >= 5,
    "canonical & length <= 50 kb & w >= 5": canon & (pl.col("ilen") <= 50_000) & (pl.col("w") >= 5),
    "one known site": pl.col("cls").is_in(["one known site", "known sites"]),
    "one known site & canonical": pl.col("cls").is_in(["one known site", "known sites"]) & canon,
    "one known site & canonical & length <= 50 kb": pl.col("cls").is_in(["one known site", "known sites"]) & canon & (pl.col("ilen") <= 50_000),
    "[oracle] minimap2 source": pl.col("mm2"),
    "[oracle] anchor >= 20": pl.col("max_anchor") >= 20,
}
if "n_runs" in A.columns:
    for k in [3, 10, 30]:
        filters[f"v1 runs >= {k} (zebrafish)"] = pl.col("n_runs") >= k
        filters[f"canonical & length <= 50 kb & v1 runs >= {k} (zebrafish)"] = canon & (pl.col("ilen") <= 50_000) & (pl.col("n_runs") >= k)
rows = []
for sp in ["drer", "dmel"]:
    x = nov.filter(pl.col("sp") == sp)
    real = x["read"].sum()
    for name, f in filters.items():
        if "zebrafish" in name and sp != "drer":
            continue
        k = x.filter(f)
        rows.append({"species": sp, "filter": name, "novel_kept": k.height, "precision": round(k["read"].mean(), 3) if k.height else None,
                     "recall": round(k["read"].sum() / real, 3), "weight_kept": round(k["w"].sum() / x["w"].sum(), 3)})
R = pl.DataFrame(rows)
R.write_csv("results/pilot/junction_filter_eval.tsv", separator="\t")
pl.Config.set_tbl_rows(60)
pl.Config.set_tbl_width_chars(200)
pl.Config.set_fmt_str_lengths(70)
print(R)
print(A.group_by("sp", "cls").agg(pl.len(), pl.col("read").mean().round(3)).sort("sp", "cls"))
