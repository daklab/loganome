"""Select mouse bulk RNA-seq runs from recount3 (SRA, GRCm38) for the cross-species comparisons.

Runs: TRANSCRIPTOMIC RNA-Seq, not from projects of other assays (sra.assay_from_text on study title and abstract),
tissue label (tissue, else cell type, else source name) mapped to UBERON / CL with the Loganome tissue map
(labels already curated for the 38 species), else exact or fuzzy ontology matching. Tissue samples only, plus
whole embryos for the developmental comparison. Per tissue group at most MAX_GROUP runs, at most MAX_STUDY per study, taken from the largest studies first.
Outputs: data/evo/mouse_runs_all.parquet (all parsed runs), data/evo/mouse_selected.parquet, data/evo/mouse_studies.txt
"""
import gzip
import re
from pathlib import Path

import polars as pl

from loganome import ontology as O
from loganome.sra import assay_from_text

MAX_GROUP, MAX_STUDY = 300, 30
META = Path("data/evo/recount3/mouse_meta")
cols = ["external_id", "study", "study_title", "study_abstract", "library_strategy", "library_source", "library_selection",
        "sample_attributes", "run_total_bases"]
rows = []
for f in sorted(META.glob("sra.sra.*.MD.gz")):
    try:
        d = pl.read_csv(f, separator="\t", infer_schema_length=0, quote_char='"', truncate_ragged_lines=True, columns=cols)
    except Exception:
        continue
    rows.append(d)
R = pl.concat(rows, how="diagonal_relaxed")


def attr(key_pat):
    return pl.col("sample_attributes").str.extract(rf"(?i)(?:^|\|)\s*{key_pat}\s*;;([^|]*)", 1).str.strip_chars().str.to_lowercase()


R = R.with_columns(attr("tissue(?: type)?").alias("tissue"), attr("cell[ _]type").alias("cell_type"), attr("source[ _]name").alias("source_name"),
                   attr("(?:dev(?:elopmental)?[ _]stage|age)").alias("dev_stage"),
                   pl.col("run_total_bases").cast(pl.Float64, strict=False).alias("bases"))
lab = pl.coalesce("tissue", "cell_type", "source_name")
R = R.with_columns(pl.when(lab.is_null() | lab.is_in(["", "missing", "not applicable", "na", "n/a", "unknown"])).then(pl.lit("unknown"))
                   .otherwise(lab).alias("tissue_label"))
R = R.with_columns(pl.struct("study_title", "study_abstract").map_elements(lambda r: assay_from_text(r["study_title"], r["study_abstract"]),
                                                                           return_dtype=pl.Utf8).alias("assay"))
R.write_parquet("data/evo/mouse_runs_all.parquet")

# tissue mapping: Loganome map first, then ontology matching for new labels
tm = pl.read_parquet("data/v1/tissue_map.parquet").select(pl.col("label").alias("tissue_label"), "term_id", "group", "sample_type")
known = R.select("tissue_label").unique().join(tm, on="tissue_label", how="inner")
new = [l for l in R.select("tissue_label").unique()["tissue_label"] if l != "unknown" and l not in set(known["tissue_label"])]
terms = O.parse_obo("data/ontology/uberon-basic.obo")
terms.update({t: d for t, d in O.parse_obo("data/ontology/cl-basic.obo").items() if t.startswith("CL:")})
M = O.Matcher(terms)
m = M.match(new).select(pl.col("label").alias("tissue_label"), "term_id", "group") \
     .with_columns(pl.col("tissue_label").map_elements(O.sample_type, return_dtype=pl.Utf8).alias("sample_type"))
maps = pl.concat([known, m.select(known.columns)])
R = R.join(maps, on="tissue_label", how="left")
ok = (pl.col("library_source") == "TRANSCRIPTOMIC") & (pl.col("library_strategy") == "RNA-Seq") & pl.col("assay").is_null() \
     & pl.col("group").is_not_null() & pl.col("sample_type").is_in(["tissue", "whole organism"]) \
     & ~pl.col("library_selection").fill_null("").str.contains("(?i)size|mirna|cage|race")
C = R.filter(ok)
print(f"{R.height} runs parsed; {C.height} eligible; groups:", C["group"].n_unique(), flush=True)
# at most MAX_STUDY runs per study within a group; fill each group to MAX_GROUP from its largest studies first, which
# keeps the number of projects whose junction files must be downloaded small
C = C.with_columns(pl.int_range(pl.len()).shuffle(seed=0).over("group", "study").alias("r"), pl.len().over("group", "study").alias("ns"))
C = C.filter(pl.col("r") < MAX_STUDY).sort("group", "ns", "study", "r", descending=[False, True, False, False])
C = C.with_columns(pl.int_range(pl.len()).over("group").alias("rr")).filter(pl.col("rr") < MAX_GROUP).drop("r", "rr", "ns")
C.write_parquet("data/evo/mouse_selected.parquet")
Path("data/evo/mouse_studies.txt").write_text("\n".join(sorted(C["study"].unique())) + "\n")
print(C.group_by("group").agg(pl.len(), pl.col("study").n_unique().alias("studies")).sort("len", descending=True))
print(C.height, "selected runs from", C["study"].n_unique(), "studies")
