"""Analysis 1: evolution of tissue expression across 40 vertebrates (38 Logan species, human and mouse from recount3).

Genes: human genes with a single-copy ortholog in a species (Compara one-to-one, or best-hit mapped). Expression: tissue-group
mean log(1 + CPM) of per-gene junction sums (data/evo/tissue_expr). Outputs in results/evo/expr/ and paper/figures/evo_*.
 (a) correlation of species x tissue profiles; nearest neighbour of each profile is the same tissue (another species) or the
     same species (another tissue), for raw and within-species gene-centred expression
 (b) expression distance (1 - Spearman) between species pairs per tissue against divergence time; per-tissue rate from a
     linear fit with a bootstrap over species
 (c) tissue specificity (tau) over core tissues; agreement of each gene's dominant tissue between species pairs against time
"""
import itertools
import json
from pathlib import Path

import numpy as np
import polars as pl
from plotnine import (aes, element_blank, element_line, element_text, facet_wrap, geom_line, geom_point, geom_smooth, geom_tile,
                      ggplot, labs, scale_color_manual, scale_fill_gradient2, theme, theme_classic)
from scipy.stats import spearmanr

from loganome import evo

OUT = Path("results/evo/expr")
FIG = Path("paper/figures")
OUT.mkdir(parents=True, exist_ok=True)
CORE = ["brain", "liver", "heart", "kidney", "skeletal muscle", "lung", "spleen", "testis", "ovary", "intestine", "skin", "blood"]
THEME = theme_classic(base_size=7) + theme(plot_title=element_text(weight="bold", size=9), legend_title=element_blank(),
                                           axis_line=element_line(size=0.4), strip_background=element_blank())
stats = {}

orth = pl.read_parquet("data/evo/orthologs.parquet").filter(pl.col("n_copies") == 1).select("human_gene", "species", "gene")
dt = pl.read_csv("results/evo/divergence_times.tsv", separator="\t")
T = {}
for a, b, m in dt.select("species_a", "species_b", "mya").iter_rows():
    T[(a, b)] = T[(b, a)] = m
species = [p.stem for p in sorted(Path("data/evo/tissue_expr").glob("*.parquet"))]
X = {}  # species -> DataFrame human_gene x tissue_group (mean)
for sp in species:
    te = pl.read_parquet(f"data/evo/tissue_expr/{sp}.parquet")
    if sp == "homo_sapiens":
        te = te.with_columns(pl.col("gene_id").alias("human_gene"))
    else:
        te = te.join(orth.filter(pl.col("species") == sp).select("human_gene", pl.col("gene").alias("gene_id")), on="gene_id")
    X[sp] = te.pivot(on="tissue_group", index="human_gene", values="mean")
avail = pl.DataFrame([(sp, t) for sp, d in X.items() for t in d.columns if t != "human_gene"], orient="row", schema=["species", "tissue"])
stats["tissue_species_counts"] = avail.group_by("tissue").len().sort("len", descending=True).to_dicts()
core = [t for t in CORE if avail.filter(pl.col("tissue") == t).height >= 8]
stats["core_tissues"] = core

# (a) correlation among species x tissue profiles (pairwise-complete genes)
cols = [(sp, t) for sp in species for t in core if t in X[sp].columns]
genes = sorted(set.intersection(*[set(X[sp]["human_gene"]) for sp in {c[0] for c in cols}])) if cols else []
stats["genes_shared_all"] = len(genes)
# use genes with orthologs in >= 75% of species, pairwise-complete correlation
cnt = pl.concat([X[sp].select("human_gene") for sp in species]).group_by("human_gene").len()
gset = cnt.filter(pl.col("len") >= 0.75 * len(species))["human_gene"].to_list()
stats["genes_75pct"] = len(gset)
idx = {g: i for i, g in enumerate(gset)}


def vec(sp, t, centred=False):
    d = X[sp]
    v = np.full(len(gset), np.nan)
    sub = d.filter(pl.col("human_gene").is_in(gset))
    if centred:
        tc = [c for c in core if c in d.columns]
        m = sub.select(pl.mean_horizontal(tc).alias("m"))["m"].to_numpy()
        vals = sub[t].to_numpy() - m
    else:
        vals = sub[t].to_numpy()
    v[[idx[g] for g in sub["human_gene"]]] = vals
    return v


res_a = {}
for mode in ("raw", "centred"):
    V = np.vstack([vec(sp, t, mode == "centred") for sp, t in cols])
    n = len(cols)
    C = np.eye(n)
    for i in range(n):
        for j in range(i + 1, n):
            ok = ~np.isnan(V[i]) & ~np.isnan(V[j])
            C[i, j] = C[j, i] = spearmanr(V[i, ok], V[j, ok])[0] if ok.sum() > 100 else np.nan
    np.save(OUT / f"corr_{mode}.npy", C)
    nn_same_tissue = 0
    for i in range(n):
        r = C[i].copy(); r[i] = -np.inf
        j = int(np.nanargmax(r))
        nn_same_tissue += cols[j][1] == cols[i][1]
    res_a[mode] = {"profiles": n, "nn_same_tissue": nn_same_tissue / n}
    # mean correlation same tissue/different species vs same species/different tissue, by divergence bin
    rows = []
    for i, j in itertools.combinations(range(n), 2):
        (a, ta), (b, tb) = cols[i], cols[j]
        if a != b and ta == tb:
            rows.append(("same tissue", T.get((a, b), np.nan), C[i, j]))
        elif a == b and ta != tb:
            rows.append(("same species", 0.0, C[i, j]))
    R = pl.DataFrame(rows, orient="row", schema=["pair", "mya", "r"])
    res_a[mode]["mean_r_same_species"] = float(R.filter(pl.col("pair") == "same species")["r"].mean())
    for lo, hi in [(0, 100), (100, 320), (320, 360), (360, 500)]:
        res_a[mode][f"mean_r_same_tissue_{lo}_{hi}mya"] = float(R.filter((pl.col("pair") == "same tissue") & (pl.col("mya") >= lo) & (pl.col("mya") < hi))["r"].mean())
    lab = [f"{a}|{t}" for a, t in cols]
    pl.DataFrame({"profile": lab}).write_csv(OUT / "corr_profiles.tsv", separator="\t")
stats["clustering"] = res_a

# (b) expression distance vs divergence time, per tissue
rows = []
for t in core:
    sps = [sp for sp in species if t in X[sp].columns]
    for a, b in itertools.combinations(sps, 2):
        m = X[a].select("human_gene", pl.col(t).alias("x")).join(X[b].select("human_gene", pl.col(t).alias("y")), on="human_gene").drop_nulls()
        m = m.filter((pl.col("x") > 1) | (pl.col("y") > 1))
        if m.height < 500:
            continue
        rows.append((t, a, b, T.get((a, b), np.nan), 1 - spearmanr(m["x"], m["y"])[0], m.height))
Dd = pl.DataFrame(rows, orient="row", schema=["tissue", "a", "b", "mya", "dist", "genes"]).drop_nulls("mya")
Dd.write_csv(OUT / "distance_vs_time.tsv", separator="\t")
rng = np.random.default_rng(0)
rates = []
for t in core:
    d = Dd.filter(pl.col("tissue") == t)
    if d.height < 10:
        continue
    k = np.polyfit(d["mya"].to_numpy(), d["dist"].to_numpy(), 1)[0]
    sps = sorted(set(d["a"]) | set(d["b"]))
    boots = []
    for _ in range(200):
        s = set(rng.choice(sps, len(sps), replace=True))
        e = d.filter(pl.col("a").is_in(list(s)) & pl.col("b").is_in(list(s)))
        if e.height >= 5 and e["mya"].n_unique() > 2:
            boots.append(np.polyfit(e["mya"].to_numpy(), e["dist"].to_numpy(), 1)[0])
    lo, hi = np.percentile(boots, [2.5, 97.5]) if boots else (np.nan, np.nan)
    rates.append({"tissue": t, "rate_per_100my": 100 * k, "lo": 100 * lo, "hi": 100 * hi, "pairs": d.height, "species": len(sps)})
Rt = pl.DataFrame(rates).sort("rate_per_100my")
Rt.write_csv(OUT / "rates.tsv", separator="\t")
stats["rates"] = Rt.to_dicts()

# (c) tissue specificity and dominant-tissue conservation (species with >= 6 of the core tissues; shared tissue sets per pair)
rows, tau_rows = [], []
for a, b in itertools.combinations(species, 2):
    ts = [t for t in core if t in X[a].columns and t in X[b].columns]
    if len(ts) < 5:
        continue
    m = X[a].select("human_gene", *ts).join(X[b].select("human_gene", *ts), on="human_gene", suffix="_b").drop_nulls()
    A = np.expm1(m.select(ts).to_numpy()); Bm = np.expm1(m.select([t + "_b" for t in ts]).to_numpy())
    ok = (A.max(1) > 5) & (Bm.max(1) > 5)  # expressed (CPM > 5) somewhere in both
    ta, tb = evo.tau(A[ok]), evo.tau(Bm[ok])
    spec = (ta > 0.6) & (tb > 0.6)
    agree = (A[ok].argmax(1) == Bm[ok].argmax(1))
    rows.append((a, b, T.get((a, b), np.nan), len(ts), int(ok.sum()), float(agree.mean()), float(agree[spec].mean()) if spec.any() else np.nan,
                 float(np.corrcoef(ta, tb)[0, 1])))
Cc = pl.DataFrame(rows, orient="row", schema=["a", "b", "mya", "n_tissues", "genes", "dominant_agree", "dominant_agree_specific", "tau_r"]).drop_nulls("mya")
Cc.write_csv(OUT / "dominant_tissue_conservation.tsv", separator="\t")
stats["dominant_agree_by_time"] = Cc.with_columns(pl.col("mya").cut([50, 100, 200, 320, 400], labels=["<50", "50-100", "100-200", "200-320", "320-400", ">400"]).alias("bin")) \
    .group_by("bin").agg(pl.col("dominant_agree").mean(), pl.col("dominant_agree_specific").mean(), pl.col("tau_r").mean(), pl.len()).sort("bin").to_dicts()
json.dump(stats, open(OUT / "stats.json", "w"), indent=1, default=str)

# figures
p = (ggplot(Dd, aes("mya", "dist")) + geom_point(size=0.4, alpha=0.4, color="#2f5fd0") + geom_smooth(method="lm", color="#e0115f", size=0.6, se=False)
     + facet_wrap("~tissue", ncol=4) + labs(x="Divergence time (Mya)", y="Expression distance (1 − Spearman)", title="b") + THEME)
p.save(FIG / "evo_expr_distance.pdf", width=6.5, height=4.4, verbose=False)
Rt2 = Rt.with_columns(pl.Series("order", range(Rt.height)))
from plotnine import coord_flip, geom_errorbar  # noqa: E402
p = (ggplot(Rt2, aes("reorder(tissue, order)", "rate_per_100my")) + geom_point(size=1.5, color="#2f5fd0")
     + geom_errorbar(aes(ymin="lo", ymax="hi"), width=0.2) + coord_flip()
     + labs(x="", y="Expression divergence per 100 My", title="c") + THEME)
p.save(FIG / "evo_expr_rates.pdf", width=2.8, height=2.6, verbose=False)
p = (ggplot(Cc, aes("mya", "dominant_agree")) + geom_point(size=0.5, alpha=0.4, color="#14a38b") + geom_smooth(method="lowess", color="#10183a", size=0.6, se=False)
     + labs(x="Divergence time (Mya)", y="Same dominant tissue (fraction of genes)", title="d") + THEME)
p.save(FIG / "evo_expr_dominant.pdf", width=2.8, height=2.4, verbose=False)
print(json.dumps({k: v for k, v in stats.items() if k in ("core_tissues", "genes_75pct", "clustering")}, indent=1, default=str))
print(Rt)
