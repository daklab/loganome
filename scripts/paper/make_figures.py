"""Figures and summary statistics for the Loganome manuscript (contigs vs unitigs vs reads).

Reads the pilot outputs (8 runs, D. melanogaster and zebrafish), the curation tables and the v1 run
metadata. Writes one PDF per panel to paper/figures/ and key numbers to paper/stats.json.
usage: python scripts/paper/make_figures.py
"""
import json
import re
from pathlib import Path

import duckdb
import numpy as np
import polars as pl
import pysam
from plotnine import (after_stat, aes, annotate, coord_flip, element_blank, geom_area, geom_boxplot, geom_violin, position_jitter, element_line, element_text, facet_wrap,
                      geom_abline, geom_bin2d, geom_col, geom_hline, geom_line, geom_linerange, geom_path,
                      geom_point, geom_rect, geom_segment, geom_text, ggplot, labs, position_dodge,
                      scale_color_manual, scale_fill_gradient, scale_fill_manual, scale_x_continuous,
                      scale_x_log10, scale_y_continuous, scale_y_log10, theme, theme_classic)
from scipy.stats import pearsonr, spearmanr

from loganome import pilot as P
from loganome import spliceai2_targets as T
from loganome import taxonomy
from loganome.sra import classify_sql

OUT = Path("paper/figures")
OUT.mkdir(parents=True, exist_ok=True)
PIL = Path("data/pilot")
SP = {"dmel": "D. melanogaster", "drer": "D. rerio"}
COL = {"Reads": "#252525", "Contigs": "#969696", "Unitigs": "#2166ac"}
KIND_LAB = {"contigs": "Contigs", "unitigs": "Unitigs", "reads": "Reads"}
stats = {}

THEME = (theme_classic(base_size=7)
         + theme(plot_title=element_text(weight="bold", size=9, ha="left"), legend_title=element_blank(),
                 legend_key_size=8, strip_background=element_blank(), strip_text=element_text(size=7, style="italic"),
                 axis_line=element_line(size=0.4), axis_ticks=element_line(size=0.4)))


def save(p, name, w, h):
    p.save(OUT / f"{name}.pdf", width=w, height=h, verbose=False)


runs = pl.read_csv("scripts/pilot_runs.tsv", separator="\t").with_columns(
    pl.col("organism").replace({"Drosophila melanogaster": "dmel", "Danio rerio": "drer"}).alias("sp"))
met = pl.read_csv("results/pilot/pilot_metrics.tsv", separator="\t")
na = pl.read_csv("results/pilot/pilot_noannot_metrics.tsv", separator="\t")
met = met.with_columns(pl.col("kind").replace_strict(KIND_LAB).alias("Kind"))
na = na.with_columns(pl.col("kind").replace_strict(KIND_LAB).alias("Kind"))


def med(df, col, kind):
    return float(df.filter(pl.col("kind") == kind)[col].median())


# ---------------------------------------------------------------- Figure 1: data overview
lr = duckdb.sql(f"SELECT {classify_sql()} AS category, count(*) n FROM 'data/logan_runs_v1.2.parquet' "
                "WHERE librarysource IN ('TRANSCRIPTOMIC','TRANSCRIPTOMIC SINGLE CELL') GROUP BY 1").pl()
n_all = duckdb.sql("SELECT count(*) FROM 'data/logan_runs_v1.2.parquet'").fetchall()[0][0]
summ = pl.read_csv("results/species_rnaseq_summary.tsv.gz", separator="\t")
euk = summ.filter(~pl.col("clade").is_in(["bacterium", "archaeon", "virus"]))
loganome = pl.read_csv("results/loganome_species.tsv", separator="\t")
funnel = pl.DataFrame({
    "stage": ["All Logan runs", "Transcriptomic", "Bulk short-read RNA-seq", "Non-human, non-mouse",
              "Eukaryotic species", "Species with ≥30 runs", "Species with Ensembl genome"],
    "runs": [n_all, lr["n"].sum(), lr.filter(pl.col("category") == "bulk_short_read")["n"].item(),
             summ["n_bulk"].sum(), euk["n_bulk"].sum(), euk.filter(pl.col("n_bulk") >= 30)["n_bulk"].sum(),
             loganome["n_bulk"].sum()]})
funnel = funnel.with_columns(pl.Series("order", list(range(funnel.height))[::-1]))
stats["funnel"] = dict(zip(funnel["stage"].to_list(), funnel["runs"].to_list()))
stats["n_species_loganome"] = loganome.height
p = (ggplot(funnel, aes(x="reorder(stage, order)", y="runs"))
     + geom_col(fill="#9ecae1", width=0.7)
     + geom_text(aes(label="runs"), format_string="{:,}", ha="left", nudge_y=0.05, size=6)
     + scale_y_log10(limits=(1e5, 3e8), breaks=[1e5, 1e6, 1e7, 1e8], labels=["10⁵", "10⁶", "10⁷", "10⁸"])
     + coord_flip() + labs(x="", y="Runs", title="a") + THEME + theme(axis_text_y=element_text(size=6.5)))
save(p, "fig1a_funnel", 3.4, 2.2)

v1 = pl.read_parquet("results/loganome_v1_runs.parquet")
v1sp = pl.read_csv("results/loganome_v1_species.tsv", separator="\t")
nodes = taxonomy.load_nodes("data/ncbi_taxonomy")
cls = {}
for anc, lab in [(40674, "Mammals"), (8782, "Birds"), (7898, "Ray-finned fish"), (8292, "Amphibians")]:
    for t, hit in taxonomy.lineage_has(nodes, v1sp["species_taxid"].to_list(), anc).items():
        if hit:
            cls[t] = lab
cnt = (v1.group_by("species_taxid").len().join(v1sp.select("species_taxid", "species_name"), on="species_taxid")
       .with_columns(pl.col("species_taxid").replace_strict(cls, default="Other").alias("class"))
       .sort("len"))
cnt = cnt.with_columns(pl.Series("order", range(cnt.height)))
stats["v1"] = {"species": cnt.height, "runs": int(cnt["len"].sum()),
               "by_class": cnt.group_by("class").agg(pl.len().alias("n_species"), pl.col("len").sum().alias("n_runs")).sort("class").to_dicts()}
p = (ggplot(cnt, aes(x="reorder(species_name, order)", y="len", fill="class"))
     + geom_col(width=0.75)
     + scale_y_log10(breaks=[1e3, 1e4, 1e5], labels=["10³", "10⁴", "10⁵"])
     + scale_fill_manual(values={"Mammals": "#1b9e77", "Birds": "#d95f02", "Ray-finned fish": "#7570b3",
                                 "Amphibians": "#e7298a", "Other": "#666666"})
     + labs(x="", y="Runs", title="b") + THEME
     + coord_flip() + theme(axis_text_y=element_text(size=5.5, style="italic"), legend_position=(0.75, 0.25)))
save(p, "fig1b_v1_species", 3.4, 4.2)

# ---------------------------------------------------------------- Figure 2: junction recovery
bins = ["1-2", "3-9", "10-99", ">=100"]
rows = []
for df, mode in [(met, "With annotation"), (na, "Without annotation")]:
    for r in df.iter_rows(named=True):
        for b in bins:
            rows.append((mode, r["acc"], r["species"], r["Kind"], b, r[f"recall_reads_{b}"]))
rec = pl.DataFrame(rows, orient="row", schema=["mode", "acc", "species", "Kind", "bin", "recall"]).with_columns(
    pl.col("bin").replace({">=100": "≥100"}).alias("bin"))
rec_m = rec.group_by("mode", "Kind", "bin").agg(pl.col("recall").median())
binlev = ["1-2", "3-9", "10-99", "≥100"]
p = (ggplot(rec.with_columns(pl.col("bin").cast(pl.Enum(binlev))), aes(x="bin", y="recall", color="Kind"))
     + geom_point(position=position_dodge(width=0.4), size=0.9, alpha=0.6)
     + geom_line(rec_m.with_columns(pl.col("bin").cast(pl.Enum(binlev))), aes(group="Kind"), size=0.6)
     + facet_wrap("mode")
     + scale_color_manual(values=COL, name="") + scale_y_continuous(limits=(0, 1))
     + labs(x="Uniquely mapped reads supporting junction", y="Fraction of read junctions recovered", title="a")
     + THEME + theme(strip_text=element_text(style="normal"), legend_position=(0.92, 0.2)))
save(p, "fig2a_recall", 4.6, 2.2)
for mode, df in [("annot", met), ("noannot", na)]:
    for k in ("contigs", "unitigs"):
        for b in bins:
            stats[f"recall_{mode}_{k}_{b}"] = med(df, f"recall_reads_{b}", k)
        stats[f"precision_any_{mode}_{k}"] = med(df, "precision_any_read", k)
        stats[f"precision_w5_{mode}_{k}"] = med(df, "precision_w5", k)
        stats[f"cassette_both_{mode}_{k}"] = med(df, "cassette_both_forms", k)
        stats[f"psi_spearman_{mode}_{k}"] = med(df, "psi_spearman", k)
        stats[f"n_logan_junc_{mode}_{k}"] = med(df, "n_logan_junc", k)
for k in ("contigs", "unitigs"):
    stats[f"recall10_novel_{k}"] = med(na, "recall_reads10_novel", k)
    stats[f"recall10_annot_{k}"] = med(na, "recall_reads10_annot", k)
    stats[f"recall10_novel_range_{k}"] = [float(na.filter(pl.col("kind") == k)["recall_reads10_novel"].min()),
                                         float(na.filter(pl.col("kind") == k)["recall_reads10_novel"].max())]
stats["n_reads10_novel_median"] = float(na["n_reads10_novel"].median())

nov = na.select("acc", "species", "Kind", pl.col("recall_reads10_annot").alias("Annotated"),
                pl.col("recall_reads10_novel").alias("Unannotated")).unpivot(
    index=["acc", "species", "Kind"], variable_name="junction", value_name="recall")
nov_m = nov.group_by("Kind", "junction").agg(pl.col("recall").median())
p = (ggplot(nov, aes(x="junction", y="recall", color="Kind"))
     + geom_point(position=position_dodge(width=0.5), size=0.9, alpha=0.6)
     + geom_point(nov_m, position=position_dodge(width=0.5), shape="_", size=8)
     + scale_color_manual(values=COL, name="") + scale_y_continuous(limits=(0, 1))
     + labs(x="", y="Recovered (junctions with ≥10 reads)", title="b") + THEME + theme(legend_position="none"))
save(p, "fig2b_novel", 1.7, 2.2)

prec = pl.concat([met.select("acc", "Kind", pl.lit("All").alias("set"), pl.col("precision_any_read").alias("v")),
                  met.select("acc", "Kind", pl.lit("Weight ≥5").alias("set"), pl.col("precision_w5").alias("v"))])
prec_m = prec.group_by("Kind", "set").agg(pl.col("v").median())
p = (ggplot(prec, aes(x="set", y="v", color="Kind"))
     + geom_point(position=position_dodge(width=0.5), size=0.9, alpha=0.6)
     + geom_point(prec_m, position=position_dodge(width=0.5), shape="_", size=8)
     + scale_color_manual(values=COL, name="") + scale_y_continuous(limits=(0.5, 1))
     + labs(x="Logan junctions", y="Fraction supported by reads", title="c") + THEME + theme(legend_position="none"))
save(p, "fig2c_precision", 1.7, 2.2)

# ---------------------------------------------------------------- Figure 3: alternative splicing
cas = met.drop("tissue").join(runs.select("acc", "tissue", "sp"), on="acc").select(
    "acc", "kind", "Kind", "cassette_both_forms", "sp", "tissue")
cas = cas.with_columns((pl.col("tissue").str.to_lowercase() + " (" + pl.col("acc") + ")").alias("label"),
                       pl.col("sp").replace_strict(SP).alias("species"))
order = cas.filter(pl.col("kind") == "unitigs").sort("sp", "cassette_both_forms")["label"].to_list()
cas = cas.with_columns(pl.col("label").cast(pl.Enum(order)))
wide = cas.pivot(on="kind", index=["label", "species"], values="cassette_both_forms")
p = (ggplot(cas, aes(y="label", x="cassette_both_forms", color="Kind"))
     + geom_segment(wide, aes(x="contigs", xend="unitigs", y="label", yend="label"), color="#bdbdbd", inherit_aes=False)
     + geom_point(size=2)
     + scale_color_manual(values=COL, name="") + scale_x_continuous(limits=(0, 1), labels=lambda v: [f"{x:.0%}" for x in v])
     + facet_wrap("species", ncol=1, scales="free_y")
     + labs(y="", x="Both forms recovered", title="a")
     + THEME + theme(legend_position="top", legend_title=element_blank(), axis_text_y=element_text(size=6)))
save(p, "fig3a_cassette", 3.0, 2.8)

catcols = ["cassette_both_forms", "cassette_inclusion_only", "cassette_skip_only", "cassette_neither_complete"]
catlab = {"cassette_both_forms": "Both forms", "cassette_inclusion_only": "Inclusion only",
          "cassette_skip_only": "Skipping only", "cassette_neither_complete": "Neither complete"}
cat = met.group_by("kind").agg([pl.col(c).median() for c in catcols]).unpivot(index="kind", variable_name="cat", value_name="frac")
cat = cat.with_columns(pl.col("cat").replace_strict(catlab).cast(pl.Enum(list(catlab.values())[::-1])),
                       pl.col("kind").replace_strict(KIND_LAB))
p = (ggplot(cat, aes(x="kind", y="frac", fill="cat")) + geom_col(width=0.65)
     + scale_fill_manual(values={"Both forms": "#2166ac", "Inclusion only": "#92c5de", "Skipping only": "#f4a582",
                                 "Neither complete": "#d9d9d9"})
     + scale_y_continuous(labels=lambda v: [f"{x:.0%}" for x in v])
     + labs(x="", y="Cassette exons (median over runs)", title="b") + THEME)
save(p, "fig3b_categories", 2.2, 2.4)

ce = pl.read_parquet(PIL / "cassette_events.parquet").filter(pl.col("kind") == "unitigs").drop_nulls("psi_logan")
r_psi = spearmanr(ce["psi_reads"], ce["psi_logan"]).statistic
stats["psi_pooled_unitigs_spearman"] = float(r_psi)
stats["psi_pooled_unitigs_n"] = ce.height
p = (ggplot(ce, aes("psi_reads", "psi_logan")) + geom_bin2d(aes(fill=after_stat("np.log10(count)")), bins=40)
     + geom_abline(slope=1, intercept=0, linetype="dashed", size=0.3)
     + scale_fill_gradient(low="#deebf7", high="#08306b", name="log\u2081\u2080 count")
     + annotate("text", x=0.12, y=0.95, label=f"ρ = {r_psi:.2f}\nn = {ce.height:,}", size=6.5, ha="left")
     + scale_x_continuous(limits=(0, 1)) + scale_y_continuous(limits=(0, 1))
     + labs(x="PSI from reads", y="PSI from unitigs", title="c") + THEME + theme(legend_position="right"))
save(p, "fig3c_psi", 2.6, 2.4)

# ---------------------------------------------------------------- Figure 4: expression and coverage
ge = pl.read_parquet(PIL / "gene_expression.parquet")
ex_acc = "SRR19805443"
g1 = ge.filter((pl.col("acc") == ex_acc) & (pl.col("kind") == "unitigs") & ((pl.col("tpm_reads") > 0) | (pl.col("tpm_logan") > 0)))
g1 = g1.with_columns((pl.col("tpm_reads") + 1).log10().alias("x"), (pl.col("tpm_logan") + 1).log10().alias("y"))
rho = spearmanr(g1.filter(pl.col("unstranded") >= 10)["tpm_reads"], g1.filter(pl.col("unstranded") >= 10)["tpm_logan"]).statistic
p = (ggplot(g1, aes("x", "y")) + geom_bin2d(aes(fill=after_stat("np.log10(count)")), bins=60) + geom_abline(slope=1, intercept=0, linetype="dashed", size=0.3)
     + scale_fill_gradient(low="#deebf7", high="#08306b", name="log\u2081\u2080 count")
     + annotate("text", x=0.1, y=4.6, label=f"ρ = {rho:.2f}", size=6.5, ha="left")
     + labs(x="log₁₀(TPM + 1), reads", y="log₁₀(TPM + 1), unitigs", title="a") + THEME)
save(p, "fig4a_tpm", 2.5, 2.2)
stats["tpm_example"] = {"acc": ex_acc, "spearman": float(rho)}

ex = met.select("acc", "species", "Kind", "spearman_tpm")
ex_m = ex.group_by("Kind").agg(pl.col("spearman_tpm").median())
p = (ggplot(ex, aes(x="Kind", y="spearman_tpm", color="Kind"))
     + geom_point(position=position_jitter(width=0.12, height=0, random_state=1), size=1.1, alpha=0.7)
     + geom_point(ex_m, shape="_", size=10)
     + scale_color_manual(values=COL, name="") + scale_y_continuous(limits=(0.85, 1))
     + labs(x="", y="Spearman ρ with read TPM", title="b") + THEME + theme(legend_position="none"))
save(p, "fig4b_tpm_runs", 1.3, 2.2)
for k in ("contigs", "unitigs"):
    stats[f"tpm_spearman_{k}"] = med(met, "spearman_tpm", k)
    stats[f"tpm_spearman_range_{k}"] = [float(met.filter(pl.col("kind") == k)["spearman_tpm"].min()),
                                        float(met.filter(pl.col("kind") == k)["spearman_tpm"].max())]
    stats[f"detect_tpm10_{k}"] = med(met, "detect_tpm10", k)
    stats[f"frac_lt100_{k}"] = med(met, "frac_seq_lt100", k)
    stats[f"frac_kabp_aligned_{k}"] = med(met, "frac_kabp_mapped_mapq5", k)
    stats[f"n_seq_{k}"] = med(met, "n_seq", k)

# coverage-shape correlations per gene
shp = pl.concat([pl.read_parquet(PIL / sp / a / "coverage_shape.parquet").with_columns(pl.lit(a).alias("acc"), pl.lit(SP[sp]).alias("species"))
                 for sp, a in runs.select("sp", "acc").iter_rows()])
stats["coverage_shape_median"] = float(shp["shape_r"].median())
stats["coverage_shape_n_genes"] = shp.height
p = (ggplot(shp, aes(x="acc", y="shape_r", fill="species"))
     + geom_violin(size=0.2, scale="width")
     + geom_boxplot(width=0.15, outlier_shape="", size=0.25, fill="white")
     + scale_fill_manual(values={"D. melanogaster": "#a6cee3", "D. rerio": "#b2df8a"})
     + scale_y_continuous(limits=(0, 1)) + labs(x="", y="Gene-body coverage profile r", title="c")
     + THEME + theme(axis_text_x=element_text(rotation=45, ha="right", size=5.5), legend_position="top",
                     legend_text=element_text(style="italic")))
save(p, "fig4c_shape", 2.7, 2.2)
feats = pl.DataFrame([json.load(open(f)) for f in sorted(Path("results/pilot/features").glob("*.json"))])
for c in ("cov_gene_shape_r_median", "cov_bins128_pearson_log", "cov_read_bins_with_logan", "ssu_sites_covered",
          "ssu_spearman", "ssu_spearman_lt0.9", "ssu_mae", "n_sites_lt0.9", "intermediate_bytes"):
    stats[f"feat_{c}"] = float(feats[c].median())
stats["feat_ssu_spearman_lt0.9_range"] = [float(feats["ssu_spearman_lt0.9"].min()), float(feats["ssu_spearman_lt0.9"].max())]


# example locus: coverage of reads, contigs and unitigs around a cassette exon (fly ovary run)
def region_cov_reads(bam, chrom, s, e):
    with pysam.AlignmentFile(str(bam)) as f:
        a = np.array(f.count_coverage(chrom, s, e, quality_threshold=0,
                                      read_callback=lambda r: r.mapping_quality == 255 and not r.is_secondary)).sum(0)
    return a


def region_cov_blocks(blocks, chrom, s, e):
    b = blocks.filter((pl.col("chrom") == chrom) & (pl.col("end") > s) & (pl.col("start") < e))
    d = np.zeros(e - s + 1)
    np.add.at(d, np.clip(b["start"].to_numpy() - s, 0, e - s), b["ka"].to_numpy())
    np.add.at(d, np.clip(b["end"].to_numpy() - s, 0, e - s), -b["ka"].to_numpy())
    return np.cumsum(d)[:-1]


loc_acc, loc_sp = "SRR8515676", "dmel"
cev = pl.read_parquet(PIL / "cassette_events.parquet").filter(pl.col("acc") == loc_acc)
cu = cev.filter(pl.col("kind") == "unitigs").select("chrom", "s", "b", "c", "e", "inc", "n_skip", "n_i1", "n_i2", "psi_reads", pl.col("w_skip").alias("u_skip"), pl.col("w_i1").alias("u_i1"), pl.col("w_i2").alias("u_i2"))
cc = cev.filter(pl.col("kind") == "contigs").select("chrom", "s", "b", "c", "e", pl.col("w_skip").alias("c_skip"), pl.col("w_i1").alias("c_i1"), pl.col("w_i2").alias("c_i2"))
cand = (cu.join(cc, on=["chrom", "s", "b", "c", "e"])
        .filter(pl.col("u_skip").is_not_null() & pl.col("u_i1").is_not_null() & pl.col("u_i2").is_not_null()
                & pl.col("c_skip").is_null() & pl.col("psi_reads").is_between(0.3, 0.7) & ((pl.col("e") - pl.col("s")) < 6000)
                & (pl.min_horizontal("n_i1", "n_i2") >= 0.5 * pl.max_horizontal("n_i1", "n_i2")) & (pl.min_horizontal("n_i1", "n_i2") >= 20))
        .with_columns((pl.col("inc") + pl.col("n_skip")).alias("tot")).sort("tot", descending=True))
ev = cand.row(0, named=True)
chrom, s0, e0 = ev["chrom"], ev["s"] - 400, ev["e"] + 400
ka_c = P.load_ka(PIL / loc_sp / loc_acc / "logan" / "contigs.ka.tsv")
long_c = set(ka_c.filter(pl.col("len") >= 100)["id"].to_list())
_, Bc, _ = P.parse_logan_bam(PIL / loc_sp / loc_acc / "logan" / "contigs.bam", ka_c)
_, Bcs, _ = P.parse_logan_bam(PIL / loc_sp / loc_acc / "logan" / "contigs.short.bam", ka_c)
Bc = pl.concat([Bc.filter(pl.col("id").is_in(long_c)), Bcs])
Bu = pl.read_parquet(PIL / loc_sp / loc_acc / "intermediate" / "blocks.parquet").with_columns(pl.col("ka").cast(pl.Float64))
tracks = {"Reads": region_cov_reads(PIL / loc_sp / loc_acc / "star" / "Aligned.sortedByCoord.out.bam", chrom, s0, e0),
          "Unitigs": region_cov_blocks(Bu, chrom, s0, e0), "Contigs": region_cov_blocks(Bc, chrom, s0, e0)}
sj_r = P.read_star_sj(PIL / loc_sp / loc_acc / "star" / "SJ.out.tab").rename({"uniq": "w"})
sj_u = pl.read_parquet(PIL / loc_sp / loc_acc / "logan" / "unitigs.junctions.parquet")
sj_c = pl.read_parquet(PIL / loc_sp / loc_acc / "logan" / "contigs.junctions.parquet")
cov_rows, arc_rows, lab_rows = [], [], []
for i, (name, cov) in enumerate(tracks.items()):
    y = cov / max(cov.max(), 1e-9)
    cov_rows += [(name, j / 1e3, float(v)) for j, v in enumerate(y)]
    sj = {"Reads": sj_r, "Unitigs": sj_u, "Contigs": sj_c}[name]
    for js, je in [(ev["s"], ev["b"]), (ev["c"], ev["e"]), (ev["s"], ev["e"])]:
        hit = sj.filter((pl.col("chrom") == chrom) & (pl.col("start") == js) & (pl.col("end") == je))
        w = float(hit["w"].sum()) if hit.height else 0.0
        if w > 0:
            xs = np.linspace(js, je, 50)
            skip = je - js == ev["e"] - ev["s"]  # skipping junction above the track, inclusion junctions below
            base, h, sgn = (1.08, 0.3, 1) if skip else (-0.06, 0.2, -1)
            ys = base + sgn * h * np.sin(np.pi * (xs - js) / (je - js))
            arc_rows += [(name, f"{name}{js}{je}", float((x - s0) / 1e3), float(yv)) for x, yv in zip(xs, ys)]
            lab_rows.append((name, float(((js + je) / 2 - s0) / 1e3), float(base + sgn * (h + 0.04)), f"{w:,.0f}",
                             "bottom" if skip else "top"))
cov_df = pl.DataFrame(cov_rows, orient="row", schema=["track", "pos", "cov"]).with_columns(pl.col("track").cast(pl.Enum(list(tracks))))
arc_df = pl.DataFrame(arc_rows, orient="row", schema=["track", "id", "pos", "y"]).with_columns(pl.col("track").cast(pl.Enum(list(tracks))))
lab_df = pl.DataFrame(lab_rows, orient="row", schema=["track", "pos", "y", "lab", "va"]).with_columns(pl.col("track").cast(pl.Enum(list(tracks))))
exons = pl.read_parquet(PIL / loc_sp / "ref" / "exons.parquet").filter((pl.col("chrom") == chrom) & (pl.col("end") > s0) & (pl.col("start") < e0))
gene = exons["gene_id"].mode()[0] if exons.height else ""
stats["locus"] = {"acc": loc_acc, "chrom": chrom, "start": int(s0), "end": int(e0), "gene": gene,
                  "reads_inclusion": float(ev["inc"]), "reads_skip": int(ev["n_skip"]), "psi_reads": float(ev["psi_reads"])}
p = (ggplot(cov_df, aes("pos", "cov"))
     + geom_area(aes(fill="track"), alpha=0.85)
     + geom_path(arc_df, aes("pos", "y", group="id"), size=0.4, color="#444444")
     + geom_text(lab_df.filter(pl.col("va") == "top"), aes("pos", "y", label="lab"), size=5.5, va="top")
     + geom_text(lab_df.filter(pl.col("va") == "bottom"), aes("pos", "y", label="lab"), size=5.5, va="bottom")
     + facet_wrap("track", ncol=1)
     + scale_fill_manual(values=COL)
     + scale_y_continuous(breaks=[0, 0.5, 1], limits=(-0.62, 1.8))
     + labs(x=f"Position (kb from chr{chrom}:{s0:,})", y="Relative coverage", title="d")
     + THEME + theme(legend_position="none", strip_text=element_text(style="normal", ha="left")))
save(p, "fig4d_locus", 6.2, 3.5)

# ---------------------------------------------------------------- Figure 5: splice-site usage targets
ssu = pl.concat([pl.read_parquet(PIL / sp / a / "ssu.parquet").filter(pl.col("J") + pl.col("U") >= 20).with_columns(pl.lit(SP[sp]).alias("species"))
                 for sp, a in runs.select("sp", "acc").iter_rows()]).filter((pl.col("J_logan") + pl.col("U_logan")) > 0)
r_ssu = spearmanr(ssu["ssu"], ssu["ssu_logan"]).statistic
p = (ggplot(ssu, aes("ssu", "ssu_logan")) + geom_bin2d(aes(fill=after_stat("np.log10(count)")), bins=40)
     + geom_abline(slope=1, intercept=0, linetype="dashed", size=0.3)
     + scale_fill_gradient(low="#deebf7", high="#08306b", name="log\u2081\u2080 count")
     + annotate("text", x=0.05, y=0.97, label=f"ρ = {r_ssu:.2f}\nn = {ssu.height:,}", size=6.5, ha="left")
     + labs(x="Splice-site usage, reads", y="Splice-site usage, unitigs", title="a") + THEME)
save(p, "fig5a_ssu", 2.5, 2.2)
stats["ssu_pooled_spearman"] = float(r_ssu)

key = ["chrom", "start", "end"]
sa_rows = []
for sp in SP:
    ref = PIL / sp / "ref"
    spans, ends = T.gene_tables(pl.read_parquet(ref / "exons.parquet"))
    accs = runs.filter(pl.col("sp") == sp)["acc"].to_list()
    R = pl.concat([P.read_star_sj(PIL / sp / a / "star" / "SJ.out.tab").select(*key, pl.col("uniq").cast(pl.Float64).alias("count")) for a in accs]).group_by(key).agg(pl.col("count").sum())
    L = pl.concat([pl.read_parquet(PIL / sp / a / "logan" / "unitigs.junctions.parquet").select(*key, pl.col("w").alias("count")) for a in accs]).group_by(key).agg(pl.col("count").sum())
    rs, rj = T.usage_targets(T.assign_genes(R, spans, ends), min_gene_max=100)
    ls, lj = T.usage_targets(T.assign_genes(L, spans, ends), min_gene_max=0)
    s = rs.join(ls.select("gene_id", "pos", "type", pl.col("usage").alias("ul")), on=["gene_id", "pos", "type"], how="left").with_columns(pl.col("ul").fill_null(0.0))
    j = rj.join(lj.select("gene_id", *key, pl.col("usage").alias("ul")), on=["gene_id", *key], how="left").with_columns(pl.col("ul").fill_null(0.0))
    stats[f"spliceai2_{sp}"] = {"genes": int(rs["gene_id"].n_unique()), "sites": s.height,
                                "site_r": float(pearsonr(s["usage"], s["ul"]).statistic),
                                "junction_r": float(pearsonr(j["usage"], j["ul"]).statistic)}
    sa_rows.append(s.select("usage", "ul").with_columns(pl.lit(SP[sp]).alias("species")))
sa = pl.concat(sa_rows)
labs_df = pl.DataFrame({"species": list(SP.values()),
                        "lab": [f"r = {stats[f'spliceai2_{sp}']['site_r']:.2f}" for sp in SP]})
p = (ggplot(sa, aes("usage", "ul")) + geom_bin2d(aes(fill=after_stat("np.log10(count)")), bins=40)
     + geom_abline(slope=1, intercept=0, linetype="dashed", size=0.3)
     + geom_text(labs_df, aes(x=0.05, y=0.97, label="lab"), size=6.5, ha="left", inherit_aes=False)
     + facet_wrap("species") + scale_fill_gradient(low="#deebf7", high="#08306b", name="log\u2081\u2080 count")
     + labs(x="Site usage$^{1/3}$, reads (pooled)", y="Site usage$^{1/3}$, unitigs (pooled)", title="b") + THEME)
save(p, "fig5b_spliceai2", 4.2, 2.2)

# ---------------------------------------------------------------- Figure 6 / table: resources
sizes = pl.read_csv("results/pilot/pilot_sra_sizes.tsv", separator="\t")
res = []
for sp, a in runs.select("sp", "acc").iter_rows():
    d = PIL / sp / a
    res.append({"acc": a, "SRA reads": sizes.filter(pl.col("acc") == a)["mbytes"].item() * 1e6,
                "Unitigs": next((d / "logan").glob("*.unitigs.fa.zst")).stat().st_size,
                "Contigs": next((d / "logan").glob("*.contigs.fa.zst")).stat().st_size,
                "Alignment features": feats.filter(pl.col("acc") == a)["intermediate_bytes"].item()})
res = pl.DataFrame(res)
fw = {"dmel": Path("data/pilot/figwig/dmel_unitig_cov_int.fw").stat().st_size / 4,
      "drer": Path("data/pilot/figwig/drer_v1writer.fw").stat().st_size / 4}
res = res.join(runs.select("acc", "sp"), on="acc").with_columns(pl.col("sp").replace_strict(fw).alias("Coverage track"))
resl = res.drop("sp").unpivot(index="acc", variable_name="what", value_name="bytes")
lev = ["SRA reads", "Unitigs", "Contigs", "Alignment features", "Coverage track"]
resm = resl.group_by("what").agg(pl.col("bytes").median()).with_columns(pl.col("what").cast(pl.Enum(lev)))
stats["storage_median_mb"] = {r["what"]: r["bytes"] / 1e6 for r in resm.to_dicts()}
p = (ggplot(resl.with_columns(pl.col("what").cast(pl.Enum(lev))), aes("what", "bytes"))
     + geom_col(resm, fill="#9ecae1", width=0.65)
     + geom_point(position=position_jitter(width=0.12, height=0, random_state=2), size=0.8, color="#08519c")
     + scale_y_log10(breaks=[1e6, 1e7, 1e8, 1e9], labels=["1 MB", "10 MB", "100 MB", "1 GB"])
     + labs(x="", y="Size per run", title="a") + THEME + theme(axis_text_x=element_text(rotation=30, ha="right")))
save(p, "fig6a_storage", 2.6, 2.3)


def star_secs(logf):
    t = {l.split("|")[0].strip(): l.split("|")[1].strip() for l in open(logf) if "|" in l}
    from datetime import datetime
    f = lambda s: datetime.strptime(s, "%b %d %H:%M:%S")
    return (f(t["Finished on"]) - f(t["Started mapping on"])).total_seconds()


tim = []
for sp, a in runs.select("sp", "acc").iter_rows():
    d = PIL / sp / a
    mm = [float(m) for l in open(next(Path("logs").glob(f"pilot_{a}_*.out")), errors="ignore")
          for m in re.findall(r"Real time: ([0-9.]+) sec", l)]
    tim.append({"acc": a, "species": SP[sp], "Reads (STAR)": star_secs(d / "star" / "Log.final.out"),
                "Unitigs (minimap2 + STAR)": mm[-1] + star_secs(d / "logan" / "star_unitigs" / "Log.final.out")})
tim = pl.DataFrame(tim)
stats["align_seconds"] = tim.to_dicts()
stats["align_ratio_total"] = float(tim["Reads (STAR)"].sum() / tim["Unitigs (minimap2 + STAR)"].sum())
stats["align_ratio_drer"] = float(tim.filter(pl.col("species") == "D. rerio")["Reads (STAR)"].sum()
                                  / tim.filter(pl.col("species") == "D. rerio")["Unitigs (minimap2 + STAR)"].sum())
tl = tim.unpivot(index=["acc", "species"], variable_name="input", value_name="sec")
p = (ggplot(tl, aes("input", "sec", color="species"))
     + geom_line(aes(group="acc"), color="#cccccc", size=0.4) + geom_point(size=1.2)
     + scale_color_manual(values={"D. melanogaster": "#1f78b4", "D. rerio": "#33a02c"})
     + scale_y_log10() + labs(x="", y="Alignment wall time (s, 16 threads)", title="b")
     + THEME + theme(legend_text=element_text(style="italic"), legend_position="top"))
save(p, "fig6b_time", 2.2, 2.3)

# v1 totals: raw reads vs Logan unitigs
md = duckdb.sql("""SELECT sum(TRY_CAST(m.mbases AS DOUBLE)) / 1e6 AS read_tbp, sum(TRY_CAST(m.mbytes AS DOUBLE)) / 1e6 AS sra_tb,
                          sum(s.seqstats_unitigs_sumlen) / 1e12 AS unitig_tbp, sum(s.unitigs_after_compression_bytes) / 1e12 AS unitig_tb,
                          sum(s.seqstats_contigs_sumlen) / 1e12 AS contig_tbp, sum(s.contigs_after_compression_bytes) / 1e12 AS contig_tb, count(*) AS runs
                   FROM 'data/logan_v1_sra_metadata.parquet' m
                   LEFT JOIN 'data/logan_stats/logan-seqstats-contigs-v1.2.parquet' s ON s.accession = m.acc""").pl()
stats["v1_totals"] = md.to_dicts()[0]
json.dump(stats, open("paper/stats.json", "w"), indent=1, default=float)
print(json.dumps(stats, indent=1, default=float)[:3000])
