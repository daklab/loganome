"""Figures and statistics for the QC and exploratory sections of the Loganome manuscript.

Reads the per-species aggregates (data/v1/agg/<species>/runs.parquet, runs_tissue.parquet) and the
v1 species table. Writes one PDF per panel to paper/figures/ and numbers to paper/stats_atlas.json.
usage: python scripts/paper/make_atlas_figures.py
"""
import json
from pathlib import Path

import numpy as np
import polars as pl
from plotnine import (aes, coord_flip, element_blank, element_line, element_text, facet_wrap, geom_bin2d, geom_col, geom_density, geom_line, geom_text,
                      geom_hline, geom_point, geom_segment, geom_tile, geom_vline, ggplot, guides, guide_legend, labs,
                      scale_color_manual, scale_fill_gradient, scale_fill_manual, scale_x_continuous, scale_x_log10,
                      scale_y_continuous, scale_y_log10, theme, theme_classic)

from loganome import taxonomy
from loganome.aggregate import cross_project_agreement

OUT = Path("paper/figures")
OUT.mkdir(parents=True, exist_ok=True)
AGG = Path("data/v1/agg")
CLS_COL = {"Mammal": "#1b9e77", "Bird": "#d95f02", "Ray-finned fish": "#7570b3", "Amphibian": "#e7298a"}
FLAG_LAB = {"flag_low_alignment": "Low alignment", "flag_few_annot_junctions": "Few annotated introns",
            "flag_low_annot_density": "Low annotated density"}
PAL = ["#2f5fd0", "#e0115f", "#14a38b", "#f29d0c", "#7a4fd6", "#d9480f", "#0b8bd9", "#9c27b0", "#5c940d", "#c2255c",
       "#1098ad", "#a87b05"]
THEME = (theme_classic(base_size=7)
         + theme(plot_title=element_text(weight="bold", size=9, ha="left"), legend_title=element_blank(),
                 legend_key_size=8, strip_background=element_blank(), strip_text=element_text(size=7, style="italic"),
                 axis_line=element_line(size=0.4), axis_ticks=element_line(size=0.4)))
stats = {}


def save(p, name, w, h):
    p.save(OUT / f"{name}.pdf", width=w, height=h, verbose=False)


sp = pl.read_csv("results/loganome_v1_species.tsv", separator="\t")
cls = taxonomy.vertebrate_class(taxonomy.load_nodes("data/ncbi_taxonomy"), sp["species_taxid"].to_list())
sp = sp.with_columns(pl.col("species_taxid").replace_strict(cls, default="Other").alias("class"),
                     pl.col("ensembl_production_name").alias("prod"))
cols = ["acc", "bioproject", "mbases", "frac_kabp_aligned", "n_junc_w5", "n_annot_w5", "frac_junc_w_annotated",
        "junc_w_long_novel", "junc_w_total", "rel_annot_density", *FLAG_LAB, "qc_pass", "assay", "excluded", "umap1", "umap2"]
R = pl.concat([pl.read_parquet(AGG / p / "runs.parquet", columns=cols)
               .join(pl.read_parquet(AGG / p / "runs_tissue.parquet", columns=["acc", "tissue_label", "term_id", "tissue_group", "sample_type"]), on="acc", how="left")
               .with_columns(pl.lit(p).alias("prod")) for p in sp["prod"]])
R = R.join(sp.select("prod", pl.col("species_name").alias("species"), "class"), on="prod")
R = R.with_columns(pl.col("tissue_group").fill_null(
    pl.when(pl.col("tissue_label") == "unknown").then(pl.lit("no label")).otherwise(pl.lit("unmapped"))))

# ---------------------------------------------------------------- QC
RA = R
stats["runs_all"] = RA.height
stats["excluded_by_assay"] = RA.filter(pl.col("excluded")).group_by("assay").agg(
    pl.len().alias("runs"), pl.col("bioproject").n_unique().alias("projects"), pl.col("qc_pass").mean().alias("would_pass")) \
    .sort("runs", descending=True).to_dicts()
stats["excluded_runs"] = int(RA["excluded"].sum())
stats["excluded_projects"] = int(RA.filter(pl.col("excluded"))["bioproject"].n_unique())
stats["pass_all_runs"] = float(RA["qc_pass"].mean())
R = RA.filter(~pl.col("excluded"))
n, npass = R.height, int(R["qc_pass"].sum())
stats["runs"] = n
stats["qc_pass"] = npass
stats["flags"] = {k: int(R[k].sum()) for k in FLAG_LAB}
stats["only_flag"] = {k: int(R.filter(pl.col(k) & (pl.sum_horizontal(list(FLAG_LAB)) == 1)).height) for k in FLAG_LAB}
stats["median_mbases_pass"] = float(R.filter(pl.col("qc_pass"))["mbases"].median())
stats["median_mbases_fail"] = float(R.filter(~pl.col("qc_pass"))["mbases"].median())
stats["median_frac_aligned_pass"] = float(R.filter(pl.col("qc_pass"))["frac_kabp_aligned"].median())
stats["median_frac_annot_pass"] = float(R.filter(pl.col("qc_pass"))["frac_junc_w_annotated"].median())
stats["median_n_annot_w5_pass"] = float(R.filter(pl.col("qc_pass"))["n_annot_w5"].median())
stats["median_frac_long_novel"] = float((R["junc_w_long_novel"] / R["junc_w_total"]).median())
stats["frac_annot_lt_0.5"] = float((R["frac_junc_w_annotated"] < 0.5).mean())
stats["frac_pass_by_class"] = R.group_by("class").agg(pl.col("qc_pass").mean()).sort("class").to_dicts()
proj = R.group_by("prod", "bioproject").agg(pl.len().alias("n"), pl.col("qc_pass").mean().alias("f"))
stats["projects_all_fail"] = {"projects": int(proj.filter(pl.col("f") == 0).height),
                              "runs": int(proj.filter(pl.col("f") == 0)["n"].sum())}
fails = R.filter(~pl.col("qc_pass"))
top = fails.group_by("bioproject").len().sort("len", descending=True)
stats["failing_runs_in_top10_projects"] = float(top.head(10)["len"].sum() / fails.height)

# a: pass fraction per species with counts of each flag
per = (R.group_by("species", "class").agg(pl.len().alias("n"), pl.col("qc_pass").mean().alias("pass"),
                                          *[pl.col(k).mean() for k in FLAG_LAB]).sort("pass")
       .join(RA.group_by("species").agg(pl.col("excluded").mean().alias("other_assay")), on="species").sort("pass"))
per = per.with_columns(pl.Series("order", range(per.height)))
stats["pass_by_species"] = per.select("species", "n", "pass").sort("pass").to_dicts()
FACETS = {"other_assay": "Other assay\n(of all runs)", "pass": "Pass QC\n(bulk)", **{k: v.replace(" ", "\n", 1) for k, v in FLAG_LAB.items()}}
fl = per.unpivot(index=["species", "class", "order"], on=list(FACETS), variable_name="m", value_name="frac") \
        .with_columns(pl.col("m").replace_strict(FACETS).cast(pl.Enum(list(FACETS.values()))))
p = (ggplot(fl, aes("reorder(species, order)", "frac", fill="class")) + geom_col(width=0.75)
     + facet_wrap("~m", nrow=1) + scale_fill_manual(values=CLS_COL)
     + scale_y_continuous(limits=(0, 1), breaks=[0, 0.5, 1], labels=["0", "0.5", "1"])
     + labs(x="", y="Fraction of runs", title="a") + coord_flip() + THEME
     + theme(axis_text_y=element_text(size=5.5, style="italic"), strip_text=element_text(style="normal", size=6),
             legend_position="top", panel_spacing_x=0.015))
save(p, "fig7a_qc", 5.6, 4.4)

# c: depth vs junctions (all runs), d: fraction aligned and annotated fraction by class
D = R.filter(pl.col("mbases") > 0).with_columns((pl.col("n_annot_w5") + 1).alias("nj"))
stats["spearman_mbases_njunc"] = float(D.select(pl.corr("mbases", "nj", method="spearman")).item())
p = (ggplot(D, aes("mbases", "nj")) + geom_bin2d(bins=70)
     + scale_fill_gradient(low="#deebf7", high="#08306b", trans="log10", name="Runs", breaks=[1, 100, 1e4], labels=["1", "10²", "10⁴"])
     + geom_hline(yintercept=1000, linetype="dashed", size=0.4, color="#e0115f")
     + scale_x_log10(breaks=[1, 10, 100, 1e3, 1e4, 1e5], labels=["1", "10", "100", "10³", "10⁴", "10⁵"])
     + scale_y_log10(breaks=[1, 10, 100, 1e3, 1e4, 1e5], labels=["0", "10", "100", "10³", "10⁴", "10⁵"])
     + labs(x="Sequencing depth (Mbases)", y="Annotated introns, weight ≥ 5", title="b") + THEME
     + theme(legend_position="right", legend_title=element_text(size=6), legend_key_size=12))
save(p, "fig7c_depth", 2.7, 2.2)
# c: read support of unannotated Logan junctions in the pilot runs, by intron length and motif
E = pl.read_parquet("results/pilot/junction_filter_eval.parquet").filter(pl.col("cls") != "annotated")
E = E.with_columns(pl.col("ilen").cut([1000, 10_000, 50_000, 100_000], labels=["<1", "1-10", "10-50", "50-100", ">100"]).alias("L"),
                   pl.when(pl.col("motif") != "other").then(pl.lit("Canonical")).otherwise(pl.lit("Non-canonical")).alias("Motif"),
                   pl.col("sp").replace_strict({"drer": "D. rerio", "dmel": "D. melanogaster"}).alias("species"))
EP = E.group_by("species", "L", "Motif").agg(pl.col("read").mean().alias("supported"), pl.len().alias("n"))
stats["pilot_unannotated_support"] = E.group_by("species").agg(pl.col("read").mean()).to_dicts()
stats["pilot_filter"] = pl.read_csv("results/pilot/junction_filter_eval.tsv", separator="\t").to_dicts()
p = (ggplot(EP, aes("L", "supported", color="Motif", group="Motif")) + geom_line(size=0.5) + geom_point(size=1)
     + facet_wrap("~species", ncol=1) + scale_color_manual(values={"Canonical": "#2166ac", "Non-canonical": "#b2182b"})
     + scale_y_continuous(limits=(0, 1), breaks=[0, 0.5, 1])
     + labs(x="Intron length (kb)", y="Read-supported fraction", title="c") + THEME
     + theme(legend_position="right"))
save(p, "fig7d_dist", 2.9, 2.4)

# d: runs from projects of other assays and the fraction that would pass QC
X = RA.filter(pl.col("excluded")).group_by("assay").agg(pl.len().alias("runs"), pl.col("qc_pass").mean().alias("pass")).sort("runs")
X = X.with_columns(pl.Series("order", range(X.height)))
p = (ggplot(X, aes("reorder(assay, order)", "runs")) + geom_col(fill="#969696", width=0.7)
     + geom_text(aes(label="pass"), format_string="{:.0%}", ha="left", nudge_y=600, size=5.5)
     + scale_y_continuous(limits=(0, X["runs"].max() * 1.25))
     + labs(x="", y="Runs (label: fraction passing QC)", title="d") + coord_flip() + THEME)
save(p, "fig7e_assays", 2.6, 2.0)

# ---------------------------------------------------------------- tissues
tm = pl.read_parquet("data/v1/tissue_map.parquet")
lab = R.filter(pl.col("tissue_label") != "unknown")
stats["tissue"] = {
    "labels": int(tm.height), "runs_labelled": int(lab.height),
    "runs_mapped": int(lab.filter(pl.col("term_id").is_not_null()).height),
    "runs_grouped": int(lab.filter(~pl.col("tissue_group").is_in(["no label", "unmapped"])).height),
    "labels_by_method": tm.group_by("method").agg(pl.len().alias("labels"), pl.col("runs").sum()).sort("method").to_dicts(),
    "n_terms": int(tm["term_id"].n_unique()),
    "sample_type_runs": R.group_by("sample_type").len().sort("len", descending=True).to_dicts()}
P = R.filter(pl.col("qc_pass"))  # bulk runs passing QC
G = P.filter(~pl.col("tissue_group").is_in(["no label", "unmapped"]))
gs = G.group_by("tissue_group").agg(pl.len().alias("n"), pl.col("prod").n_unique().alias("species"))
stats["tissue"]["groups"] = int(gs.height)
pairs = G.group_by("prod", "tissue_group").len()
stats["tissue"]["species_group_pairs_ge50"] = int(pairs.filter(pl.col("len") >= 50).height)
stats["tissue"]["groups_ge10_species_ge50"] = (pairs.filter(pl.col("len") >= 50).group_by("tissue_group").len()
                                               .filter(pl.col("len") >= 10).sort("len", descending=True).to_dicts())
stats["tissue"]["term_pairs_ge50"] = int(P.drop_nulls("term_id").group_by("prod", "term_id").len().filter(pl.col("len") >= 50).height)

# a: heatmap of runs passing QC, species x group (top groups)
topg = gs.sort("n", descending=True).head(25)["tissue_group"].to_list()
ordsp = P.group_by("species").len().sort("len")["species"].to_list()
H = pairs.filter(pl.col("tissue_group").is_in(topg)).join(sp.select("prod", pl.col("species_name").alias("species")), on="prod") \
         .with_columns(pl.col("tissue_group").cast(pl.Enum(topg)), pl.col("species").cast(pl.Enum(ordsp)))
p = (ggplot(H, aes("tissue_group", "species", fill="len")) + geom_tile(color="white", size=0.2)
     + scale_fill_gradient(low="#c6dbef", high="#08306b", trans="log10", name="Runs\npassing\nQC", breaks=[1, 10, 100, 1e3, 1e4],
                           labels=["1", "10", "10²", "10³", "10⁴"])
     + labs(x="", y="", title="a") + THEME
     + theme(axis_text_x=element_text(rotation=45, ha="right", size=5.5), axis_text_y=element_text(size=5.5, style="italic"),
             axis_line=element_blank(), legend_position="right", legend_title=element_text(size=6), legend_key_size=16))
save(p, "fig8a_heatmap", 4.6, 4.6)

# b, c: UMAPs coloured by tissue group
for name, prod, title in [("fig8b_umap_sheep", "ovis_aries", "b"), ("fig8c_umap_zebrafish", "danio_rerio", "c")]:
    U = P.filter(pl.col("prod") == prod).drop_nulls("umap1")
    gg = U.filter(~pl.col("tissue_group").is_in(["no label", "unmapped"])).group_by("tissue_group").len() \
          .sort("len", descending=True).head(10)["tissue_group"].to_list()
    U = U.with_columns(pl.when(pl.col("tissue_group").is_in(gg)).then(pl.col("tissue_group")).otherwise(pl.lit("other or none")).alias("g"))
    lev = gg + ["other or none"]
    U = U.with_columns(pl.col("g").cast(pl.Enum(lev))).sort(pl.col("g") != "other or none")  # grey first, below
    p = (ggplot(U, aes("umap1", "umap2", color="g")) + geom_point(size=0.3, alpha=0.6, stroke=0)
         + scale_color_manual(values=dict(zip(lev, PAL[:len(gg)] + ["#cfd3dc"])))
         + guides(color=guide_legend(override_aes={"size": 1.5, "alpha": 1}, ncol=1))
         + labs(x="UMAP 1", y="UMAP 2", title=f"{title}  {U['species'][0]}") + THEME
         + theme(axis_text=element_blank(), axis_ticks=element_blank(), plot_title=element_text(style="italic"),
                 legend_text=element_text(size=5.5), legend_key_size=6))
    save(p, name, 2.9, 2.3)

# d: cross-project neighbour agreement of tissue groups, per species
rows = []
for prod in sp["prod"]:
    U = G.filter(pl.col("prod") == prod).drop_nulls("umap1")
    if U["bioproject"].n_unique() < 3 or U.height < 100:
        continue
    obs, exp, m = cross_project_agreement(U.select("umap1", "umap2").to_numpy(), U["tissue_group"].to_numpy(),
                                          U["bioproject"].fill_null("none").to_numpy())
    rows.append({"species": U["species"][0], "class": U["class"][0], "observed": obs, "permuted": exp, "runs": m})
A = pl.DataFrame(rows).sort("observed")
A = A.with_columns(pl.Series("order", range(A.height)))
stats["agreement"] = {"species": A.height, "median_observed": float(A["observed"].median()),
                      "median_permuted": float(A["permuted"].median()), "per_species": A.to_dicts()}
p = (ggplot(A, aes(y="reorder(species, order)"))
     + geom_segment(aes(x="permuted", xend="observed", yend="reorder(species, order)"), color="#bdbdbd", size=0.4)
     + geom_point(aes(x="permuted"), color="#969696", size=0.9)
     + geom_point(aes(x="observed", color="class"), size=1.1) + scale_color_manual(values=CLS_COL)
     + scale_x_continuous(limits=(0, 1), breaks=[0, 0.5, 1], labels=["0", "50%", "100%"])
     + labs(x="Same-group neighbours\nfrom other projects", y="", title="d") + THEME
     + theme(axis_text_y=element_text(size=5.5, style="italic"), legend_position="none"))
save(p, "fig8d_agreement", 2.6, 4.0)

json.dump(stats, open("paper/stats_atlas.json", "w"), indent=1, default=float)
print(json.dumps({k: v for k, v in stats.items() if k not in ("pass_by_species", "agreement")}, indent=1, default=float)[:4000])
print(A)
