"""Analysis 3: expression fates of duplicated genes after whole-genome duplications of different ages.

Pairs (data/evo/paralog_pairs.parquet): teleost 3R (~320 Mya), salmonid 4R (~90 Mya), carp 4R (~12 Mya), X. laevis L/S
(~18 Mya). Each pair is compared with a single-copy outgroup ortholog over the tissue groups shared by both species:
human for fish pairs (anchor = human gene for 3R; for 4R the zebrafish anchor's human ortholog), X. tropicalis for X. laevis.
Expression: tissue means of log(1 + CPM) (data/evo/tissue_expr). Expressed in a tissue: CPM >= EXPR_CPM.
Fate (expressed-tissue sets A, B, outgroup O): conserved (both Jaccard >= 0.6 with O); subfunctionalization (A u B covers
O at Jaccard >= 0.6 but A and B each < 0.6 and overlap < 0.5); neofunctionalization (one copy conserved, the other expressed
in >= 2 tissues outside O); else diverged.
Outputs: results/evo/dup/pairs.parquet, results/evo/dup/summary.tsv, paper/figures/evo_dup_*.pdf
"""
import json
from pathlib import Path

import numpy as np
import polars as pl
from plotnine import aes, coord_flip, element_blank, element_line, element_text, geom_boxplot, geom_col, ggplot, labs, position_fill, scale_fill_manual, theme, theme_classic

OUT = Path("results/evo/dup")
FIG = Path("paper/figures")
OUT.mkdir(parents=True, exist_ok=True)
EXPR_CPM = 2.0
AGE = {"carp_4R": 12, "xenopus_LS": 18, "salmonid_4R": 90, "teleost_3R": 320}
THEME = theme_classic(base_size=7) + theme(plot_title=element_text(weight="bold", size=9), legend_title=element_blank(),
                                           axis_line=element_line(size=0.4))

pairs = pl.read_parquet("data/evo/paralog_pairs.parquet")
orth = pl.read_parquet("data/evo/orthologs.parquet")
te = {}


def T(sp):
    if sp not in te:
        p = Path(f"data/evo/tissue_expr/{sp}.parquet")
        te[sp] = pl.read_parquet(p).pivot(on="tissue_group", index="gene_id", values="mean") if p.exists() else None
    return te[sp]


# outgroup gene per pair
z2h = orth.filter((pl.col("species") == "danio_rerio") & (pl.col("n_copies") == 1)).select(pl.col("gene").alias("anchor"), "human_gene")
xt = orth.filter((pl.col("species") == "xenopus_tropicalis") & (pl.col("n_copies") == 1)).select(pl.col("gene").alias("anchor"), pl.col("gene").alias("out_gene"))
p3 = pairs.filter(pl.col("event") == "teleost_3R").with_columns(pl.col("anchor").alias("out_gene"), pl.lit("homo_sapiens").alias("out_species"))
p4 = pairs.filter(pl.col("event").is_in(["salmonid_4R", "carp_4R"])).join(z2h, on="anchor").with_columns(pl.col("human_gene").alias("out_gene"), pl.lit("homo_sapiens").alias("out_species")).drop("human_gene")
px = pairs.filter(pl.col("event") == "xenopus_LS").join(xt, on="anchor").with_columns(pl.lit("xenopus_tropicalis").alias("out_species"))
P = pl.concat([p3, p4, px], how="diagonal_relaxed")

rows = []
for (sp, osp), g in P.group_by("species", "out_species"):
    A, O = T(sp), T(osp)
    if A is None or O is None:
        continue
    ts = [t for t in A.columns if t != "gene_id" and t in O.columns]
    if len(ts) < 4:
        continue
    Ai = {r[0]: np.array(r[1:], dtype=float) for r in A.select("gene_id", *ts).iter_rows()}
    Oi = {r[0]: np.array(r[1:], dtype=float) for r in O.select("gene_id", *ts).iter_rows()}
    for ga, gb, ev, og in g.select("gene_a", "gene_b", "event", "out_gene").iter_rows():
        if ga not in Ai or gb not in Ai or og not in Oi:
            continue
        a, b, o = Ai[ga], Ai[gb], Oi[og]
        if np.isnan(a).any() or np.isnan(b).any() or np.isnan(o).any():
            continue
        thr = np.log1p(EXPR_CPM)
        sa, sb, so = set(np.where(a >= thr)[0]), set(np.where(b >= thr)[0]), set(np.where(o >= thr)[0])
        if not so or (not sa and not sb):
            continue
        jac = lambda x, y: len(x & y) / len(x | y) if x | y else np.nan
        ja, jb, ju, jab = jac(sa, so), jac(sb, so), jac(sa | sb, so), jac(sa, sb)
        if ja >= 0.6 and jb >= 0.6:
            fate = "conserved"
        elif ju >= 0.6 and ja < 0.6 and jb < 0.6 and jab < 0.5:
            fate = "subfunctionalization"
        elif (ja >= 0.6 and len(sb - so) >= 2) or (jb >= 0.6 and len(sa - so) >= 2):
            fate = "neofunctionalization"
        else:
            fate = "diverged"
        cen = lambda v: v - v.mean()
        r_ab = np.corrcoef(cen(a), cen(b))[0, 1] if a.std() > 0 and b.std() > 0 else np.nan
        r_ao = np.corrcoef(cen(a), cen(o))[0, 1] if a.std() > 0 and o.std() > 0 else np.nan
        r_bo = np.corrcoef(cen(b), cen(o))[0, 1] if b.std() > 0 and o.std() > 0 else np.nan
        asym = abs(np.log2((np.expm1(a).mean() + 1) / (np.expm1(b).mean() + 1)))
        dosage = np.log2((np.expm1(a).mean() + np.expm1(b).mean() + 1) / (np.expm1(o).mean() + 1))
        rows.append((sp, ev, ga, gb, og, len(ts), r_ab, r_ao, r_bo, asym, dosage, fate))
R = pl.DataFrame(rows, orient="row", schema=["species", "event", "gene_a", "gene_b", "out_gene", "n_tissues", "r_copies", "r_a_out",
                                             "r_b_out", "abs_log2_asym", "log2_dosage_vs_out", "fate"])
R = R.with_columns(pl.col("event").replace_strict(AGE, return_dtype=pl.Int64).alias("age_my"))
R.write_parquet(OUT / "pairs.parquet")
S = R.group_by("event", "age_my").agg(pl.len().alias("pairs"), pl.col("species").n_unique().alias("species"), pl.col("r_copies").median(),
                                      pl.col("abs_log2_asym").median(), pl.col("log2_dosage_vs_out").median(),
                                      *[(pl.col("fate") == f).mean().alias(f) for f in ["conserved", "subfunctionalization", "neofunctionalization", "diverged"]]) \
     .sort("age_my")
S.write_csv(OUT / "summary.tsv", separator="\t")
json.dump({"summary": S.to_dicts(), "by_species": R.group_by("species", "event").agg(pl.len(), pl.col("r_copies").median()).sort("event", "species").to_dicts()},
          open(OUT / "stats.json", "w"), indent=1, default=float)
lab = {k: f"{k.replace('_', ' ')} (~{v} My)" for k, v in AGE.items()}
R2 = R.with_columns(pl.col("event").replace_strict(lab).alias("ev"), pl.col("age_my").rank("dense").alias("o"))
from plotnine import geom_bar  # noqa: E402
p = (ggplot(R2, aes("reorder(ev, o)", fill="fate")) + geom_bar(position="fill", width=0.7) + coord_flip()
     + scale_fill_manual(values={"conserved": "#2f5fd0", "subfunctionalization": "#14a38b", "neofunctionalization": "#f29d0c", "diverged": "#e0115f"})
     + labs(x="", y="Fraction of duplicate pairs", title="a") + THEME + theme(legend_position="top"))
p.save(FIG / "evo_dup_fates.pdf", width=3.4, height=2.2, verbose=False)
p = (ggplot(R2, aes("reorder(ev, o)", "r_copies")) + geom_boxplot(outlier_size=0.2, width=0.6, fill="#c6dbef") + coord_flip()
     + labs(x="", y="Tissue-profile correlation between copies", title="b") + THEME)
p.save(FIG / "evo_dup_corr.pdf", width=3.0, height=2.0, verbose=False)
print(S)
