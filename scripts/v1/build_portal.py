"""Build the portal's data files from data/v1/agg/*: portal/data/summary.json and portal/data/sp_<prod>.json.

Each species file is one JSON array with a record per line:
acc, x, y (UMAP; null for runs failing QC), t (tissue label), p (BioProject), a (fraction aligned),
j (annotated introns with weight >= 5), q (1 if passing QC), g (tissue group), o (ontology term), s (sample type),
k (genome-browser profile, null if none), ol (1 if an outlier of its profile's cluster).
Only runs of bulk assays are included: runs from BioProjects assigned to single-cell, 3' end, targeted panel,
ribosome profiling, spatial, small RNA, metatranscriptomics or immune repertoire assays are counted separately.
usage: build_portal.py
"""
import json
from pathlib import Path

import polars as pl

from loganome import taxonomy
from loganome.aggregate import QC_FLAGS

D = Path("data/v1")
OUT = Path("portal/data")
OUT.mkdir(parents=True, exist_ok=True)
FLAGS = {**QC_FLAGS, "qc_pass": "pass all checks"}

sp = pl.read_csv("results/loganome_v1_species.tsv", separator="\t")
v1 = pl.read_parquet("results/loganome_v1_runs.parquet")
nodes = taxonomy.load_nodes("data/ncbi_taxonomy")
cls = taxonomy.vertebrate_class(nodes, sp["species_taxid"].to_list())

species, all_t, all_g = [], [], []
for r in sp.iter_rows(named=True):
    prod = r["ensembl_production_name"]
    vr = v1.filter(pl.col("species_taxid") == r["species_taxid"])
    rec = {"prod": prod, "name": r["species_name"], "common": r.get("ensembl_name") or "", "clade": cls.get(r["species_taxid"], "Other"),
           "assembly": r["assembly"], "runs": vr.height, "bioprojects": vr["bioproject"].n_unique(), "aggregated": False}
    agg = D / "agg" / prod
    if (agg / "DONE").exists():
        allruns = pl.read_parquet(agg / "runs.parquet")
        excl = allruns.filter(pl.col("excluded")).group_by("assay").len().sort("len", descending=True)
        runs = allruns.filter(~pl.col("excluded"))
        if (agg / "runs_tissue.parquet").exists():
            rt = pl.read_parquet(agg / "runs_tissue.parquet", columns=["acc", "term_name", "tissue_group", "sample_type"])
            runs = runs.join(rt, on="acc", how="left")
        else:
            runs = runs.with_columns(pl.lit(None, dtype=pl.Utf8).alias("term_name"), pl.lit(None, dtype=pl.Utf8).alias("tissue_group"),
                                     pl.lit("unknown").alias("sample_type"))
        bp = D / "browser" / prod
        if (bp / "members.parquet").exists():
            runs = runs.join(pl.read_parquet(bp / "members.parquet", columns=["acc", "profile", "outlier"]), on="acc", how="left")
            profs = pl.read_parquet(bp / "profiles.parquet")
            rec_profiles = [{"id": r["profile"], "name": r["name"], "group": r["tissue_group"], "sample_class": r["sample_class"],
                             "n_runs": r["n_runs"], "n_projects": r["n_projects"], "n_outliers": r["n_outliers"]}
                            for r in profs.sort("tissue_group", "sample_class", "rank").iter_rows(named=True)]
        else:
            runs = runs.with_columns(pl.lit(None, dtype=pl.UInt32).alias("profile"), pl.lit(None, dtype=pl.Boolean).alias("outlier"))
            rec_profiles = []
        runs = runs.with_columns(pl.col("tissue_group").fill_null(
            pl.when(pl.col("tissue_label") == "unknown").then(pl.lit("no label")).otherwise(pl.lit("unmapped"))))
        grp = runs.group_by("tissue_group").agg(pl.len().alias("runs"), pl.col("qc_pass").sum().alias("pass")).sort("runs", descending=True)
        st = runs.group_by("sample_type").agg(pl.len().alias("runs")).sort("runs", descending=True)
        tc = pl.read_parquet(agg / "tissue_counts.parquet")
        rec.update(aggregated=True, runs=runs.height, qc_pass=int(runs["qc_pass"].sum()), runs_all=allruns.height,
                   bioprojects=runs["bioproject"].n_unique(), profiles=rec_profiles,
                   excluded=[{"assay": a, "runs": n} for a, n in excl.iter_rows()],
                   tissues_labelled=int(tc.filter(pl.col("tissue_label") != "unknown").height),
                   tissue_top=[{"tissue": t, "runs": n, "pass": p, "bioprojects": b} for t, n, p, b in tc.head(60).iter_rows()],
                   flags=[{"label": lab, "n": int(runs[c].sum())} for c, lab in FLAGS.items()],
                   groups=[{"group": g, "runs": n, "pass": p} for g, n, p in grp.iter_rows()],
                   sample_types=[{"type": t, "runs": n} for t, n in st.iter_rows()])
        all_g.append(grp.with_columns(pl.lit(prod).alias("prod")))
        all_t.append(tc.select("tissue_label", "runs").with_columns(pl.lit(prod).alias("prod")))
        has = "umap1" in runs.columns
        cols = runs.select("acc", (pl.col("umap1").cast(pl.Float64).round(3) if has else pl.lit(None)).alias("x"),
                           (pl.col("umap2").cast(pl.Float64).round(3) if has else pl.lit(None)).alias("y"),
                           pl.col("tissue_label").alias("t"), pl.col("bioproject").fill_null("").alias("p"),
                           pl.col("frac_kabp_aligned").round(3).alias("a"), pl.col("n_annot_w5").cast(pl.Int64).alias("j"),
                           pl.col("qc_pass").cast(pl.Int8).alias("q"), pl.col("tissue_group").alias("g"),
                           pl.col("term_name").alias("o"), pl.col("sample_type").alias("s"),
                           pl.col("profile").alias("k"), pl.col("outlier").cast(pl.Int8).alias("ol"))
        with open(OUT / f"sp_{prod}.json", "w") as f:
            f.write("[\n" + ",\n".join(json.dumps(x, separators=(",", ":")) for x in cols.iter_rows(named=True)) + "\n]\n")
    species.append(rec)
species.sort(key=lambda s: -s["runs"])
tissues = []
if all_t:
    t = pl.concat(all_t).filter(pl.col("tissue_label") != "unknown").group_by("tissue_label").agg(
        pl.col("runs").sum(), pl.col("prod").n_unique().alias("species")).sort("runs", descending=True).head(200)
    tissues = [{"tissue": a, "runs": b, "species": c} for a, b, c in t.iter_rows()]
groups = []
if all_g:
    g = pl.concat(all_g).filter(~pl.col("tissue_group").is_in(["no label", "unmapped"])).group_by("tissue_group").agg(
        pl.col("pass").sum(), pl.col("prod").n_unique().alias("species")).sort("pass", descending=True)
    groups = [{"group": a, "pass": b, "species": c} for a, b, c in g.iter_rows()]
excluded = pl.DataFrame([e for s in species for e in s.get("excluded", [])], schema={"assay": pl.Utf8, "runs": pl.Int64})
excluded = [{"assay": a, "runs": n} for a, n in excluded.group_by("assay").agg(pl.col("runs").sum()).sort("runs", descending=True).iter_rows()]
json.dump({"species": species, "tissues": tissues, "groups": groups, "bioprojects": sum(s["bioprojects"] for s in species), "excluded": excluded},
          open(OUT / "summary.json", "w"), separators=(",", ":"))
print(f"{sum(s['aggregated'] for s in species)} of {len(species)} species summarised")
