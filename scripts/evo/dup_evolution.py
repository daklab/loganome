"""Analysis 3: expression fates of duplicated genes after whole-genome duplications of different ages.

Pairs (data/evo/paralog_pairs.parquet): teleost 3R (~320 Mya), salmonid 4R (~90 Mya), carp 4R (~12 Mya), X. laevis L/S
(~18 Mya). Each pair is compared with a single-copy outgroup ortholog over the tissue groups shared by both species:
human for fish pairs (anchor = human gene for 3R; for 4R the zebrafish anchor's human ortholog), X. tropicalis for X. laevis.
Expression: tissue means of log(1 + CPM) (data/evo/tissue_expr).
Fate (CDROM, Perry & Assis 2016): profiles are relative expression across tissues (CPM / sum over tissues); E_a, E_b, E_ab
are Euclidean distances of copy a, copy b and their summed expression from the outgroup. The cutoff is the median + half
the interquartile range of the distances of single-copy orthologs of the same species pair over the same tissues, so the
background divergence between the species is removed. conserved: E_a, E_b <= cut; neofunctionalization: exactly one copy
beyond cut; subfunctionalization: both beyond cut but E_ab <= cut; specialization: all three beyond cut.
Outputs: results/evo/dup/pairs.parquet, results/evo/dup/summary.tsv, paper/figures/evo_dup_*.pdf
"""
import json
from pathlib import Path

import numpy as np
import polars as pl
from plotnine import aes, coord_flip, element_blank, element_line, element_text, geom_bar, geom_boxplot, ggplot, labs, scale_fill_manual, theme, theme_classic

OUT = Path("results/evo/dup")
FIG = Path("paper/figures")
OUT.mkdir(parents=True, exist_ok=True)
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

def rel(v):
    e = np.expm1(v)
    return e / e.sum() if e.sum() > 0 else None


def single_copy_pairs(sp, osp):
    """(species gene, outgroup gene) for human genes with one copy in each."""
    s1 = orth.filter((pl.col("species") == sp) & (pl.col("n_copies") == 1)).select("human_gene", "gene")
    if osp == "homo_sapiens":
        return s1.select("gene", pl.col("human_gene").alias("og")).iter_rows()
    s2 = orth.filter((pl.col("species") == osp) & (pl.col("n_copies") == 1)).select("human_gene", pl.col("gene").alias("og"))
    return s1.join(s2, on="human_gene").select("gene", "og").iter_rows()


rows, cuts = [], {}
for (sp, osp), g in P.group_by("species", "out_species"):
    A, O = T(sp), T(osp)
    if A is None or O is None:
        continue
    ts = [t for t in A.columns if t != "gene_id" and t in O.columns]
    if len(ts) < 4:
        continue
    Ai = {r[0]: np.array(r[1:], dtype=float) for r in A.select("gene_id", *ts).iter_rows()}
    Oi = {r[0]: np.array(r[1:], dtype=float) for r in O.select("gene_id", *ts).iter_rows()}
    d0 = []
    for gs, go in single_copy_pairs(sp, osp):
        if gs in Ai and go in Oi and not (np.isnan(Ai[gs]).any() or np.isnan(Oi[go]).any()):
            x, y = rel(Ai[gs]), rel(Oi[go])
            if x is not None and y is not None:
                d0.append(np.linalg.norm(x - y))
    if len(d0) < 200:
        continue
    q1, q2, q3 = np.percentile(d0, [25, 50, 75])
    cut = q2 + (q3 - q1) / 2
    cuts[f"{sp}|{osp}"] = {"cut": float(cut), "single_copy_pairs": len(d0), "tissues": len(ts)}
    for ga, gb, ev, og in g.select("gene_a", "gene_b", "event", "out_gene").iter_rows():
        if ga not in Ai or gb not in Ai or og not in Oi:
            continue
        a, b, o = Ai[ga], Ai[gb], Oi[og]
        if np.isnan(a).any() or np.isnan(b).any() or np.isnan(o).any():
            continue
        ra, rb, ro = rel(a), rel(b), rel(o)
        if ro is None or ra is None or rb is None:
            continue
        ea, eb, eab = np.linalg.norm(ra - ro), np.linalg.norm(rb - ro), np.linalg.norm(rel(np.log1p(np.expm1(a) + np.expm1(b))) - ro)
        if ea <= cut and eb <= cut:
            fate = "conserved"
        elif (ea <= cut) != (eb <= cut):
            fate = "neofunctionalization"
        elif eab <= cut:
            fate = "subfunctionalization"
        else:
            fate = "specialization"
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
                                      *[(pl.col("fate") == f).mean().alias(f) for f in ["conserved", "neofunctionalization", "subfunctionalization", "specialization"]]) \
     .sort("age_my")
S.write_csv(OUT / "summary.tsv", separator="\t")
json.dump({"cutoffs": cuts, "summary": S.to_dicts(), "by_species": R.group_by("species", "event").agg(pl.len(), pl.col("r_copies").median()).sort("event", "species").to_dicts()},
          open(OUT / "stats.json", "w"), indent=1, default=float)
lab = {k: f"{k.replace('_', ' ')} (~{v} My)" for k, v in AGE.items()}
R2 = R.with_columns(pl.col("event").replace_strict(lab).alias("ev"), pl.col("age_my").rank("dense").alias("o"))
p = (ggplot(R2, aes("reorder(ev, o)", fill="fate")) + geom_bar(position="fill", width=0.7) + coord_flip()
     + scale_fill_manual(values={"conserved": "#2f5fd0", "subfunctionalization": "#14a38b", "neofunctionalization": "#f29d0c", "specialization": "#e0115f"})
     + labs(x="", y="Fraction of duplicate pairs", title="a") + THEME + theme(legend_position="top"))
p.save(FIG / "evo_dup_fates.pdf", width=3.4, height=2.2, verbose=False)
p = (ggplot(R2, aes("reorder(ev, o)", "r_copies")) + geom_boxplot(outlier_size=0.2, width=0.6, fill="#c6dbef") + coord_flip()
     + labs(x="", y="Tissue-profile correlation between copies", title="b") + THEME)
p.save(FIG / "evo_dup_corr.pdf", width=3.0, height=2.0, verbose=False)
print(S)
