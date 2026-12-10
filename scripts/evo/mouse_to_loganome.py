"""Fetch recount3 mouse junction counts for the selected studies and convert the selected runs into the Loganome
per-species layout (species mus_musculus, GRCm38 / Ensembl 102 coordinates).

usage: mouse_to_loganome.py <study | runs>
  <study>: data/v1/out/mus_musculus/b_<study>/junctions.parquet (selected runs only)
  runs:    data/v1/agg/mus_musculus/runs.parquet and runs_tissue.parquet; data/v1/ref/mus_musculus link
"""
import subprocess
import sys
from pathlib import Path

import polars as pl

S3 = "https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra"
RAW = Path("data/evo/recount3/mouse_junctions")
OUT = Path("data/v1/out/mus_musculus")
AGG = Path("data/v1/agg/mus_musculus")
sel = pl.read_parquet("data/evo/mouse_selected.parquet")


def get(url, out):
    if out.exists() and out.stat().st_size:
        return True
    out.parent.mkdir(parents=True, exist_ok=True)
    r = subprocess.run(["curl", "-sSfL", "--retry", "5", "-o", str(out) + ".part", url])
    if r.returncode:
        return False
    Path(str(out) + ".part").rename(out)
    return True


def convert(study: str):
    out = OUT / f"b_{study}" / "junctions.parquet"
    if out.exists():
        return
    base = f"{S3}/junctions/{study[-2:]}/{study}/sra.junctions.{study}.ALL"
    f = {k: RAW / f"sra.junctions.{study}.ALL.{k}.gz" for k in ("MM", "RR", "ID")}
    if not all(get(f"{base}.{k}.gz", p) for k, p in f.items()):
        print(study, "junction files not available", flush=True)
        return
    md = pl.read_csv(f"data/evo/recount3/mouse_meta/sra.sra.{study}.MD.gz", separator="\t", columns=["rail_id", "external_id"],
                     infer_schema_length=0, quote_char='"', truncate_ragged_lines=True).with_columns(pl.col("rail_id").cast(pl.Int64))
    keep = set(sel.filter(pl.col("study") == study)["external_id"])
    ids = pl.read_csv(f["ID"], separator="\t").with_row_index("si", offset=1).join(md, on="rail_id", how="left")
    ids = ids.filter(pl.col("external_id").is_in(list(keep)))
    rr = pl.read_csv(f["RR"], separator="\t", columns=["chromosome", "start", "end"], schema_overrides={"chromosome": pl.Utf8}) \
           .with_row_index("ji", offset=1).with_columns(pl.col("chromosome").str.replace(r"^chr", "").str.replace(r"^M$", "MT").alias("chrom"),
                                                        (pl.col("start") - 1).alias("start"))
    mm = pl.read_csv(f["MM"], separator="\t", has_header=False, skip_rows=3, new_columns=["ji", "si", "w"],
                     schema_overrides={"ji": pl.UInt32, "si": pl.UInt32, "w": pl.Int64})
    j = mm.join(ids.select(pl.col("si").cast(pl.UInt32), pl.col("external_id").alias("acc")), on="si") \
          .join(rr.select(pl.col("ji").cast(pl.UInt32), "chrom", "start", "end"), on="ji") \
          .filter(~pl.col("chrom").str.starts_with("ERCC")) \
          .select("acc", "chrom", pl.col("start").cast(pl.Int64), pl.col("end").cast(pl.Int64), pl.col("w").cast(pl.Float64), pl.lit(1).cast(pl.Int64).alias("n_seq"))
    out.parent.mkdir(parents=True, exist_ok=True)
    j.write_parquet(out, compression="zstd")
    (out.parent / "DONE").touch()
    print(study, j["acc"].n_unique(), "runs", j.height, "rows", flush=True)


def runs_table():
    tot = pl.concat([pl.read_parquet(p, columns=["acc", "w"]).group_by("acc").agg(pl.col("w").sum().alias("junc_w"))
                     for p in sorted(OUT.glob("b_*/junctions.parquet"))])
    r = sel.join(tot, on="acc", how="inner") if "acc" in sel.columns else sel.rename({"external_id": "acc"}).join(tot, on="acc")
    terms_name = {}
    from loganome import ontology as O
    terms = O.parse_obo("data/ontology/uberon-basic.obo")
    terms.update({t: d for t, d in O.parse_obo("data/ontology/cl-basic.obo").items() if t.startswith("CL:")})
    terms_name = {t: d["name"] for t, d in terms.items()}
    r = r.with_columns(pl.col("study").alias("bioproject"), pl.lit(True).alias("qc_pass"), pl.lit(False).alias("excluded"),
                       pl.col("junc_w").alias("kabp_aligned"), pl.col("group").alias("tissue_group"),
                       pl.col("term_id").replace_strict(terms_name, default=None).alias("term_name"), pl.lit("mus_musculus").alias("organism"))
    AGG.mkdir(parents=True, exist_ok=True)
    r.write_parquet(AGG / "runs.parquet")
    r.select("acc", "tissue_label", "term_id", "term_name", "tissue_group", "sample_type").write_parquet(AGG / "runs_tissue.parquet")
    ref = Path("data/v1/ref/mus_musculus")
    if not ref.exists():
        ref.symlink_to(Path("data/evo/ref/mus_musculus").resolve())
    print(r.height, "mouse runs;", r["tissue_group"].n_unique(), "tissue groups")


if __name__ == "__main__":
    runs_table() if sys.argv[1] == "runs" else convert(sys.argv[1])
