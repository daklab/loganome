"""Summaries of OU / BM fits (ou_fit.py) for expression, exon PSI and leafcutter intron PSI.

OU vs BM: D = 2 (ll_OU - ll_BM), p = 0.5 P(chi2_1 > D) (boundary alpha = 0). Clade optimum shifts: D = 2 (ll_shift - ll_OU),
p = P(chi2_1 > D), Benjamini-Hochberg within mode and clade. Half-lives at the upper bound (10 x tree height) are BM-like.
Outputs: results/evo/ou/*, paper/figures/evo_ou_*.pdf
"""
import json
from pathlib import Path

import numpy as np
import polars as pl
from plotnine import aes, coord_flip, element_blank, element_line, element_text, geom_boxplot, ggplot, labs, position_dodge, scale_fill_manual, scale_y_log10, theme, theme_classic
from scipy.stats import chi2

from loganome import evo

OUT = Path("results/evo/ou")
FIG = Path("paper/figures")
OUT.mkdir(parents=True, exist_ok=True)
CLADES = ["primates", "rodents", "birds", "teleosts"]
H = 435.1
THEME = theme_classic(base_size=7) + theme(plot_title=element_text(weight="bold", size=9), legend_title=element_blank(), axis_line=element_line(size=0.4))


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


R = []
for mode in ("expr", "exon", "intron"):
    fs = sorted(Path("data/evo/ou").glob(f"{mode}_*.parquet"))
    if fs:
        R.append(pl.concat([pl.read_parquet(f) for f in fs], how="diagonal_relaxed").with_columns(pl.lit(mode).alias("mode")))
R = pl.concat(R, how="diagonal_relaxed")
D = (2 * (R["ll_ou"] - R["ll_bm"])).clip(0, None).to_numpy()
R = R.with_columns(pl.Series("p_ou", 0.5 * chi2.sf(D, 1)), (pl.col("half_life") >= 0.99 * 10 * H).alias("hl_at_bound"))
for c in CLADES:
    d = (2 * (R[f"ll_{c}"] - R["ll_ou"])).clip(0, None).to_numpy()
    R = R.with_columns(pl.Series(f"p_{c}", chi2.sf(d, 1)))
    q = np.full(R.height, np.nan)
    for m in R["mode"].unique():
        ix = np.where((R["mode"] == m).to_numpy() & ~np.isnan(R[f"p_{c}"].to_numpy()))[0]
        q[ix] = bh(R[f"p_{c}"].to_numpy()[ix])
    R = R.with_columns(pl.Series(f"q_{c}", q))
R.write_parquet(OUT / "fits.parquet")

summ = R.group_by("mode", "tissue_group").agg(
    pl.len().alias("traits"), (pl.col("p_ou") < 0.05).mean().alias("frac_ou_p05"), pl.col("half_life").median().alias("median_half_life"),
    pl.col("half_life").filter(pl.col("p_ou") < 0.05).median().alias("median_half_life_ou"), pl.col("hl_at_bound").mean().alias("frac_bm_like"),
    pl.col("phylo_share_ou").median().alias("median_phylo_share")).sort("mode", "tissue_group")
summ.write_csv(OUT / "summary_by_tissue.tsv", separator="\t")
overall = R.group_by("mode").agg(pl.len().alias("traits"), (pl.col("p_ou") < 0.05).mean().alias("frac_ou_p05"),
                                 pl.col("half_life").median().alias("median_half_life"),
                                 pl.col("half_life").filter(pl.col("p_ou") < 0.05).median().alias("median_half_life_ou"),
                                 pl.col("hl_at_bound").mean().alias("frac_bm_like"), pl.col("phylo_share_ou").median().alias("median_phylo_share"),
                                 *[(pl.col(f"q_{c}") < 0.05).sum().alias(f"shift_{c}") for c in CLADES]).sort("mode")
names = evo.gene_names("data/v1/ref/homo_sapiens/genes.gtf.gz")
top = {}
for c in CLADES:
    for m in ("expr", "exon", "intron"):
        t = R.filter((pl.col("mode") == m) & (pl.col(f"q_{c}") < 0.05)).sort(f"p_{c}").head(15)
        t = t.with_columns(pl.col("trait").str.split(":").list.first().replace_strict(names, default=None).alias("gene"))
        top[f"{m}_{c}"] = t.select("trait", "gene", "tissue_group", pl.col(f"delta_{c}").round(2).alias("delta"), pl.col(f"q_{c}").alias("q")).to_dicts()
json.dump({"overall": overall.to_dicts(), "by_tissue": summ.to_dicts(), "top_shifts": top}, open(OUT / "stats.json", "w"), indent=1, default=float)

lab = {"expr": "expression", "exon": "exon PSI", "intron": "intron PSI (leafcutter)"}
P = R.filter(~pl.col("hl_at_bound")).with_columns(pl.col("mode").replace_strict(lab).alias("trait type"))
p = (ggplot(P, aes("tissue_group", "half_life", fill="trait type")) + geom_boxplot(outlier_size=0, outlier_alpha=0, size=0.3, position=position_dodge(0.8), width=0.7)
     + scale_y_log10() + coord_flip() + scale_fill_manual(values={"expression": "#2f5fd0", "exon PSI": "#e0115f", "intron PSI (leafcutter)": "#f29d0c"})
     + labs(x="", y="OU phylogenetic half-life (My)", title="a") + THEME + theme(legend_position="top"))
p.save(FIG / "evo_ou_half_life.pdf", width=3.6, height=3.6, verbose=False)
pl.Config.set_tbl_width_chars(220)
print(overall); print(summ)
