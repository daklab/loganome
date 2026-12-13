"""Conserved tissue-differential expression and splicing from OU fits of within-species tissue contrasts (ou_fit.py ... tissue).

Contrast d = y_t - mean over the species' other core tissues (log(1 + CPM) or logit PSI). Conserved: the OU optimum theta is
non-zero, D = 2 (ll_OU - ll_theta0), p = P(chi2_1 > D), Benjamini-Hochberg within trait type over all tissues, q < 0.05, and
a median contrast across species of |dPSI| >= 0.1 (splicing) or >= log(2) (expression, about 2-fold). Depth: contrasts measured
in >= 3 teleosts span the vertebrate tree; otherwise mostly tetrapods or mammals.
Outputs: results/evo/ou_tissue/{stats.json, by_tissue.tsv, conserved_<mode>.tsv.gz}, paper/figures/evo_ou_tissue_*.pdf
"""
import json
from pathlib import Path

import numpy as np
import polars as pl
from plotnine import aes, coord_flip, element_blank, element_line, element_text, geom_boxplot, geom_col, ggplot, labs, position_dodge, scale_fill_manual, scale_y_log10, theme, theme_classic
from scipy.stats import chi2

from loganome import evo

OUT = Path("results/evo/ou_tissue")
FIG = Path("paper/figures")
OUT.mkdir(parents=True, exist_ok=True)
H = 435.1
TELEOSTS = {"danio_rerio", "oryzias_latipes", "oreochromis_niloticus", "gasterosteus_aculeatus", "nothobranchius_furzeri", "dicentrarchus_labrax",
            "micropterus_salmoides_gca022435785v1", "cyprinus_carpio_carpio", "salmo_salar", "oncorhynchus_mykiss"}
MIN_EFFECT = {"expr": np.log(2), "exon": 0.1, "intron": 0.1}
LAB = {"expr": "expression", "exon": "exon PSI", "intron": "intron PSI (leafcutter)"}
THEME = theme_classic(base_size=7) + theme(plot_title=element_text(weight="bold", size=9), legend_title=element_blank(), axis_line=element_line(size=0.4),
                                           strip_background=element_blank())


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


names = evo.gene_names("data/v1/ref/homo_sapiens/genes.gtf.gz")
hl_ex = pl.read_parquet("data/evo/exon_map/homo_sapiens.parquet").select(pl.format("{}:{}", "human_gene", "human_exon").alias("trait"), "length")
R = []
for mode in ("expr", "exon", "intron"):
    fs = sorted(Path("data/evo/ou").glob(f"tissue_{mode}_*.parquet"))
    d = pl.concat([pl.read_parquet(f) for f in fs])
    D = (2 * (d["ll_ou"] - d["ll_theta0"])).clip(0, None).to_numpy()
    d = d.with_columns(pl.Series("p", chi2.sf(D, 1)), pl.lit(mode).alias("mode"))
    d = d.with_columns(pl.Series("q", bh(d["p"].to_numpy())))
    a = np.log(2) / d["half_life"].to_numpy()
    v = d["v"].to_numpy()
    tot = v * (1 - np.exp(-2 * a * H)) + d["mean_s2"].to_numpy() + d["tau2_ou"].to_numpy()
    for t in (29, 90, 320):
        d = d.with_columns(pl.Series(f"rho_{t}", v * (np.exp(-2 * a * t) - np.exp(-2 * a * H)) / tot))
    d = d.with_columns(pl.col("species").str.split(",").list.eval(pl.element().is_in(list(TELEOSTS))).list.sum().alias("n_teleosts"),
                       ((pl.col("q") < 0.05) & (pl.col("median_aux").abs() >= MIN_EFFECT[mode])).alias("conserved"),
                       pl.col("trait").str.split(":").list.first().replace_strict(names, default=None).alias("gene"))
    R.append(d)
R = pl.concat(R, how="diagonal_relaxed")
R = R.join(hl_ex, on="trait", how="left").with_columns(((pl.col("mode") == "exon") & (pl.col("length") <= 27)).alias("microexon"))
R.write_parquet(OUT / "fits.parquet")
for mode in ("expr", "exon", "intron"):
    R.filter((pl.col("mode") == mode) & pl.col("conserved")).sort("p").select(
        "trait", "gene", "tissue_group", "n", "n_teleosts", pl.col("median_aux").alias("median_contrast"), "theta", "theta_se", "frac_same_sign",
        "half_life", "q", *(["length"] if mode == "exon" else [])).write_csv(OUT / f"conserved_{mode}.tsv.gz", separator="\t", compression="gzip")

by = R.group_by("mode", "tissue_group").agg(pl.len().alias("tested"), pl.col("conserved").sum().alias("conserved"),
                                            (pl.col("conserved") & (pl.col("median_aux") > 0)).sum().alias("up_in_tissue"),
                                            (pl.col("conserved") & (pl.col("n_teleosts") >= 3)).sum().alias("conserved_with_teleosts"),
                                            pl.col("half_life").median().alias("median_half_life"), pl.col("rho_90").median(), pl.col("rho_320").median()) \
       .with_columns((pl.col("conserved") / pl.col("tested")).alias("frac_conserved")).sort("mode", "tissue_group")
by.write_csv(OUT / "by_tissue.tsv", separator="\t")
overall = R.group_by("mode").agg(pl.len().alias("tested"), pl.col("conserved").sum(), (pl.col("q") < 0.05).sum().alias("q05_any_effect"),
                                 (pl.col("conserved") & (pl.col("n_teleosts") >= 3)).sum().alias("conserved_with_teleosts"),
                                 pl.col("trait").filter(pl.col("conserved")).n_unique().alias("conserved_traits"),
                                 pl.col("gene").filter(pl.col("conserved")).n_unique().alias("conserved_genes"),
                                 pl.col("half_life").median().alias("median_half_life"), pl.col("rho_90").median(), pl.col("rho_320").median()).sort("mode")

# microexons in brain
b = R.filter((pl.col("mode") == "exon") & (pl.col("tissue_group") == "brain"))
micro = {"tested": int(b["microexon"].sum()), "conserved": int((b["microexon"] & b["conserved"]).sum()),
         "frac_conserved_micro": float(b.filter(pl.col("microexon"))["conserved"].mean()), "frac_conserved_other": float(b.filter(~pl.col("microexon"))["conserved"].mean()),
         "frac_up_among_conserved_micro": float((b.filter(pl.col("microexon") & pl.col("conserved"))["median_aux"] > 0).mean())}
# do genes with conserved tissue-differential splicing also have conserved tissue-differential expression in that tissue?
ex = R.filter(pl.col("mode") == "expr").select(pl.col("trait").alias("g"), "tissue_group", pl.col("conserved").alias("expr_conserved"), pl.col("median_aux").alias("expr_contrast"))
sp = R.filter(pl.col("mode") != "expr").with_columns(pl.col("trait").str.split(":").list.first().alias("g")).join(ex, on=["g", "tissue_group"], how="left")
overlap = sp.group_by("mode", "conserved").agg(pl.col("expr_conserved").fill_null(False).mean().alias("frac_gene_expr_conserved_same_tissue"), pl.len()).sort("mode", "conserved").to_dicts()
top = {f"{m}_{t}": R.filter((pl.col("mode") == m) & (pl.col("tissue_group") == t) & pl.col("conserved")).sort("p").head(12)
       .select("trait", "gene", "n", "n_teleosts", pl.col("median_aux").round(2).alias("median_contrast"), "q").to_dicts()
       for m in ("exon", "intron") for t in ("brain", "heart", "skeletal muscle", "testis", "liver")}
json.dump({"overall": overall.to_dicts(), "by_tissue": by.to_dicts(), "brain_microexons": micro, "expression_overlap": overlap, "top": top},
          open(OUT / "stats.json", "w"), indent=1, default=float)

P = by.with_columns(pl.col("mode").replace_strict(LAB).alias("trait type"))
p = (ggplot(P, aes("tissue_group", "frac_conserved", fill="trait type")) + geom_col(position=position_dodge(0.8), width=0.75) + coord_flip()
     + scale_fill_manual(values={"expression": "#2f5fd0", "exon PSI": "#e0115f", "intron PSI (leafcutter)": "#f29d0c"})
     + labs(x="", y="Fraction of tissue contrasts conserved (OU optimum, FDR 5%)", title="a") + THEME + theme(legend_position="top"))
p.save(FIG / "evo_ou_tissue_conserved.pdf", width=3.6, height=3.6, verbose=False)
Q = R.filter(pl.col("half_life") < 0.99 * 10 * H).with_columns(pl.col("mode").replace_strict(LAB).alias("trait type"))
p = (ggplot(Q, aes("trait type", "half_life", fill="trait type")) + geom_boxplot(outlier_size=0, outlier_alpha=0, size=0.3, width=0.6)
     + scale_y_log10() + coord_flip() + scale_fill_manual(values={"expression": "#2f5fd0", "exon PSI": "#e0115f", "intron PSI (leafcutter)": "#f29d0c"})
     + labs(x="", y="Half-life of tissue contrast (My)", title="b") + THEME + theme(legend_position="none"))
p.save(FIG / "evo_ou_tissue_half_life.pdf", width=3.0, height=1.6, verbose=False)
pl.Config.set_tbl_width_chars(220); pl.Config.set_tbl_rows(40)
print(overall); print(by); print(json.dumps(micro, indent=1)); print(overlap)
