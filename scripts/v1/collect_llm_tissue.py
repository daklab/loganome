"""Collect and validate LLM tissue-label mappings into results/tissue_llm_map.tsv.

Inputs: data/v1/llm_tissue/in_<k>.tsv (labels given to the model) and out_<k>.tsv (label, term_id,
term_name, sample_type, confidence, note). Each proposed ID must exist in UBERON or CL. If the ID's
name disagrees with term_name, the name is resolved by exact match; rows that cannot be resolved are
set to none and reported.
"""
from pathlib import Path

import polars as pl

from loganome import ontology as O

D = Path("data/v1/llm_tissue")
TYPES = {"tissue", "cells", "organoid", "stem cell-derived", "cell line", "whole organism", "unknown"}
terms = O.parse_obo("data/ontology/uberon-basic.obo")
terms.update({t: d for t, d in O.parse_obo("data/ontology/cl-basic.obo").items() if t.startswith("CL:")})
M = O.Matcher(terms)

ins = pl.concat([pl.read_csv(f, separator="\t", infer_schema=False, quote_char=None) for f in sorted(D.glob("in_*.tsv"))])
outs = pl.concat([pl.read_csv(f, separator="\t", infer_schema=False, quote_char=None).select(
    "label", "term_id", "term_name", "sample_type", "confidence", "note") for f in sorted(D.glob("out_*.tsv"))])
outs = outs.unique("label", keep="first")
print(f"inputs {ins.height:,}, outputs {outs.height:,}, missing {ins.join(outs, on='label', how='anti').height}, "
      f"extra {outs.join(ins, on='label', how='anti').height}")
fixed, bad = 0, []
rows = []
for r in outs.iter_rows(named=True):
    t, name = (r["term_id"] or "none").strip(), (r["term_name"] or "").strip()
    if t != "none":
        ok = t in terms and (not name or O.normalize(terms[t]["name"]) == O.normalize(name)
                             or O.normalize(name) in {O.normalize(s) for s in terms[t]["syn"]})
        if not ok:
            k = O.normalize(name)
            alt = M.exact.get(k) or M.exact.get(O.singular(k))
            if alt:
                t, fixed = alt, fixed + 1
            elif t in terms:
                pass  # name paraphrased; keep the valid ID
            else:
                bad.append((r["label"], r["term_id"], name))
                t = "none"
    st = r["sample_type"] if r["sample_type"] in TYPES else "unknown"
    rows.append({"label": r["label"], "term_id": t, "term_name": terms[t]["name"] if t in terms else "",
                 "sample_type": st, "confidence": r["confidence"], "note": r["note"]})
res = pl.DataFrame(rows).join(ins.select("label", pl.col("runs").cast(pl.Int64), "species"), on="label", how="inner")
# harmonize label families (same main species, labels differing only by replicate/animal numbering) by majority vote,
# since chunks were mapped independently; "none" loses ties
res = res.with_columns(pl.col("label").map_elements(O.label_family, return_dtype=pl.Utf8).alias("family"),
                       pl.col("species").str.extract(r"^([a-z_0-9]+)", 1).alias("sp1"))
vote = (res.group_by("sp1", "family", "term_id").agg(pl.col("runs").sum().alias("w"), pl.len().alias("n"))
           .with_columns((pl.col("term_id") != "none").alias("named"))
           .sort("n", "named", "w", descending=True).group_by("sp1", "family", maintain_order=True)
           .agg(pl.col("term_id").first().alias("fam_term"), pl.col("n").sum().alias("fam_n")))
stv = (res.group_by("sp1", "family", "sample_type").len().sort("len", descending=True)
          .group_by("sp1", "family", maintain_order=True).agg(pl.col("sample_type").first().alias("fam_type")))
res = res.join(vote, on=["sp1", "family"]).join(stv, on=["sp1", "family"])
chg = res.filter((pl.col("fam_n") > 1) & (pl.col("fam_term") != pl.col("term_id")))
print(f"harmonized {chg.height} labels in {chg.select('sp1', 'family').unique().height} families")
res = res.with_columns(pl.when(pl.col("fam_n") > 1).then(pl.col("fam_term")).otherwise(pl.col("term_id")).alias("term_id"),
                       pl.when(pl.col("fam_n") > 1).then(pl.col("fam_type")).otherwise(pl.col("sample_type")).alias("sample_type"))
res = res.with_columns(pl.col("term_id").replace_strict({t: d["name"] for t, d in terms.items()}, default="").alias("term_name")) \
         .select("label", "term_id", "term_name", "sample_type", "confidence", "note", "runs", "family").sort("runs", descending=True)
res.write_csv("results/tissue_llm_map.tsv", separator="\t")
print(f"IDs re-resolved from name: {fixed}; invalid set to none: {len(bad)}")
for b in bad[:20]:
    print("  invalid:", b)
print(res.group_by(pl.col("term_id") == "none").agg(pl.len(), pl.col("runs").sum()))
print(res.group_by("confidence").agg(pl.len(), pl.col("runs").sum()))
