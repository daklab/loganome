"""Analysis 2b: junction-centric (leafcutter) evolution of alternative splicing across 40 vertebrates.

Introns: leafcutter clusters per species (1% intron ratio) with tissue-level intron PSI (data/evo/leafcutter, from
leafcutter_tissue.py). Introns are matched across species through orthologous exon boundaries: the intron's left end is the end
of an exon and its right end the start of an exon; each is labelled with the human exon it maps to (data/evo/exon_map, human
internal coding exons). An intron whose two ends map to exons i < j of the same human gene has key (gene, i, j); j - i = 1 is
an adjacent (inclusion) intron, j - i >= 2 an exon-skipping intron. Matching needs no annotation, so unannotated junctions count.
An intron is alternative in a species when its PSI is in [0.05, 0.95] in at least one tissue group.
 (a) of human alternative keyed introns whose exons map to the species: fraction alternative there, fraction clustered but
     not alternative, fraction not clustered; against divergence time; inclusion and skipping introns separately
 (b) all species pairs: Jaccard overlap of alternative keyed introns (among keys whose exons map in both), and correlation
     of brain-specific usage (brain PSI - mean PSI over other core tissues); against divergence time
 (c) species x tissue profiles of keyed intron PSI: is the nearest neighbour the same tissue or the same species
 (d) per species, share of clustered junction reads (in clusters with >= 1 keyed intron) carried by introns without a
     human-matched key (species-specific splice sites or exon pairings)
Outputs: results/evo/splice_junction/*, paper/figures/evo_lc_*.pdf
"""
import itertools
import json
from pathlib import Path

import numpy as np
import polars as pl
from plotnine import aes, element_blank, element_line, element_text, geom_point, geom_smooth, ggplot, labs, scale_color_manual, theme, theme_classic
from scipy.stats import spearmanr

OUT = Path("results/evo/splice_junction")
FIG = Path("paper/figures")
OUT.mkdir(parents=True, exist_ok=True)
LC_DIR, EM = Path("data/evo/leafcutter"), Path("data/evo/exon_map")
CORE = ["brain", "liver", "heart", "kidney", "skeletal muscle", "lung", "spleen", "testis", "ovary", "intestine", "skin", "blood"]
LO, HI = 0.05, 0.95
THEME = theme_classic(base_size=7) + theme(plot_title=element_text(weight="bold", size=9), legend_title=element_blank(), axis_line=element_line(size=0.4))
dt = pl.read_csv("results/evo/divergence_times.tsv", separator="\t")
T = {}
for a, b, m in dt.select("species_a", "species_b", "mya").iter_rows():
    T[(a, b)] = T[(b, a)] = m
species = sorted(p.name.removesuffix(".introns.parquet") for p in LC_DIR.glob("*.introns.parquet"))


def exon_labels(sp):
    """exon coordinates -> human (gene, exon index)."""
    e = pl.read_parquet(EM / f"{sp}.parquet")
    if sp != "homo_sapiens":
        e = e.select("human_gene", "human_exon", "chrom", "start", "end")
    return e.select("human_gene", "human_exon", "chrom", "start", "end")


def keyed(sp):
    """clustered introns with their human key (null when unmatched)."""
    I = pl.read_parquet(LC_DIR / f"{sp}.introns.parquet")
    e = exon_labels(sp)
    left = e.select("chrom", pl.col("end").alias("start"), pl.col("human_gene").alias("g_l"), pl.col("human_exon").alias("k_l")).unique(["chrom", "start"])
    right = e.select("chrom", pl.col("start").alias("end"), pl.col("human_gene").alias("g_r"), pl.col("human_exon").alias("k_r")).unique(["chrom", "end"])
    I = I.join(left, on=["chrom", "start"], how="left").join(right, on=["chrom", "end"], how="left")
    ok = pl.col("g_l").is_not_null() & (pl.col("g_l") == pl.col("g_r")) & (pl.col("k_l") != pl.col("k_r"))
    lo, hi = pl.min_horizontal("k_l", "k_r"), pl.max_horizontal("k_l", "k_r")
    return I.with_columns(pl.when(ok).then(pl.format("{}:{}-{}", "g_l", lo, hi)).alias("key"),
                          pl.when(ok).then(hi - lo).alias("span")), set(zip(e["human_gene"], e["human_exon"]))


KI, LAB, PSI, W = {}, {}, {}, {}
for sp in species:
    I, LAB[sp] = keyed(sp)
    KI[sp] = I
    P = pl.read_parquet(LC_DIR / f"{sp}.psi.parquet").join(I.select("iid", "key"), on="iid").drop_nulls("key")
    # a key can match more than one intron only through duplicated coordinates; keep the most used
    P = P.sort("w", descending=True).unique(["key", "tissue_group"], keep="first")
    PSI[sp] = P
    W[sp] = P.pivot(on="tissue_group", index="key", values="psi")
    print(sp, f"{I.height} introns, {I['key'].is_not_null().sum()} keyed", flush=True)


def summary(sp):
    """key -> alternative (bool) for keys clustered in sp."""
    return dict(PSI[sp].group_by("key").agg(pl.col("psi").is_between(LO, HI).any().alias("alt")).iter_rows())


ALT = {sp: summary(sp) for sp in species}
span = dict(zip(KI["homo_sapiens"]["key"], KI["homo_sapiens"]["span"])) if "homo_sapiens" in KI else {}
stats = {}

# (a) human alternative introns in other species
rows = []
h_alt = {k for k, v in ALT["homo_sapiens"].items() if v}
stats["human_alternative_keyed_introns"] = len(h_alt)
for sp in species:
    if sp == "homo_sapiens":
        continue
    for kind, sel in (("all", lambda s: True), ("inclusion", lambda s: s == 1), ("skipping", lambda s: s >= 2)):
        ks = [k for k in h_alt if sel(span.get(k, 0))]
        mapped = [k for k in ks if (k.split(":")[0], int(k.split(":")[1].split("-")[0])) in LAB[sp]
                  and (k.split(":")[0], int(k.split(":")[1].split("-")[1])) in LAB[sp]]
        a = ALT[sp]
        n = max(len(mapped), 1)
        rows.append((sp, T.get(("homo_sapiens", sp)), kind, len(ks), len(mapped), sum(a.get(k) is True for k in mapped) / n,
                     sum(a.get(k) is False for k in mapped) / n, sum(k not in a for k in mapped) / n))
A = pl.DataFrame(rows, orient="row", schema=["species", "mya", "kind", "human_alt", "mapped", "frac_alternative", "frac_clustered_not_alt", "frac_not_clustered"])
A.write_csv(OUT / "human_alternative_in_species.tsv", separator="\t")
stats["human_alternative_in_species"] = A.filter(pl.col("kind") == "all").sort("mya").to_dicts()

# (b) species pairs
def dbrain(sp):
    w = W[sp]
    others = [t for t in CORE if t in w.columns and t != "brain"]
    if "brain" not in w.columns or len(others) < 3:
        return None
    return w.select("key", (pl.col("brain") - pl.mean_horizontal(others)).alias("d")).drop_nulls()


DB = {sp: dbrain(sp) for sp in species}
rows = []
for a, b in itertools.combinations(species, 2):
    if (a, b) not in T:
        continue
    both = {k for k in set(ALT[a]) | set(ALT[b])
            if all((k.split(":")[0], int(x)) in LAB[a] and (k.split(":")[0], int(x)) in LAB[b] for x in k.split(":")[1].split("-"))}
    alt_a = {k for k in both if ALT[a].get(k)}; alt_b = {k for k in both if ALT[b].get(k)}
    jac = len(alt_a & alt_b) / max(len(alt_a | alt_b), 1)
    r = np.nan; nb = 0
    if DB[a] is not None and DB[b] is not None:
        m = DB[a].join(DB[b], on="key", suffix="_b")
        nb = m.height
        if nb >= 100:
            r = float(np.corrcoef(m["d"], m["d_b"])[0, 1])
    rows.append((a, b, T[(a, b)], len(alt_a), len(alt_b), len(alt_a & alt_b), jac, nb, r))
Pp = pl.DataFrame(rows, orient="row", schema=["a", "b", "mya", "alt_a", "alt_b", "alt_both", "jaccard", "brain_keys", "r_dpsi_brain"])
Pp.write_csv(OUT / "pairs.tsv", separator="\t")
bins = pl.col("mya").cut([100, 320, 400], labels=["<100", "100-320", "320-400", ">400"]).alias("bin")
stats["pairs_by_time"] = Pp.with_columns(bins).group_by("bin").agg(pl.col("jaccard").mean(), pl.col("r_dpsi_brain").fill_nan(None).mean(), pl.col("r_dpsi_brain").is_not_nan().sum().alias("pairs_with_brain"), pl.len()).sort("bin").to_dicts()

# (c) species x tissue profiles
cols = [(sp, t) for sp in species for t in CORE if t in W[sp].columns]
cnt = pl.concat([W[sp].select("key") for sp in species]).group_by("key").len()
keys = cnt.filter(pl.col("len") >= 0.5 * len(species))["key"].to_list()
ix = {k: i for i, k in enumerate(keys)}
V = np.full((len(cols), len(keys)), np.nan)
for i, (sp, t) in enumerate(cols):
    w = W[sp].filter(pl.col("key").is_in(keys))
    V[i, [ix[k] for k in w["key"]]] = w[t].to_numpy()
V = V[:, np.nanstd(V, 0) > 0.05]
n = len(cols)
C = np.full((n, n), np.nan)
for i in range(n):
    for j in range(i + 1, n):
        ok = ~np.isnan(V[i]) & ~np.isnan(V[j])
        if ok.sum() > 100:
            C[i, j] = C[j, i] = spearmanr(V[i, ok], V[j, ok])[0]
nn_t = nn_s = m = 0
for i in range(n):
    if np.all(np.isnan(C[i])):
        continue
    j = int(np.nanargmax(C[i])); m += 1
    nn_t += cols[j][1] == cols[i][1]; nn_s += cols[j][0] == cols[i][0]
stats["profile_clustering"] = {"profiles": n, "introns": int(V.shape[1]), "nn_same_tissue": nn_t / max(m, 1), "nn_same_species": nn_s / max(m, 1)}
np.save(OUT / "psi_corr.npy", C)
pl.DataFrame(cols, orient="row", schema=["species", "tissue_group"]).write_csv(OUT / "psi_corr_cols.tsv", separator="\t")

# (d) species-specific junction usage
rows = []
for sp in species:
    I = KI[sp].with_columns(pl.col("key").is_not_null().any().over("cluster").alias("kc")).filter(pl.col("kc"))
    rows.append((sp, T.get(("homo_sapiens", sp), 0.0), I["cluster"].n_unique(), float(I.filter(pl.col("key").is_null())["w"].sum() / I["w"].sum()),
                 float((I["key"].is_null() & ~I["annotated"]).mean())))
U = pl.DataFrame(rows, orient="row", schema=["species", "mya", "clusters", "frac_reads_unmatched", "frac_introns_unmatched_unannotated"])
U.write_csv(OUT / "unmatched_usage.tsv", separator="\t")
stats["unmatched_usage"] = U.sort("mya").to_dicts()
json.dump(stats, open(OUT / "stats.json", "w"), indent=1, default=float)

L = A.filter(pl.col("kind") != "all").select("species", "mya", "frac_alternative", "kind")
p = (ggplot(L, aes("mya", "frac_alternative", color="kind")) + geom_point(size=0.9) + geom_smooth(method="lowess", se=False, size=0.5)
     + scale_color_manual(values={"inclusion": "#2f5fd0", "skipping": "#e0115f"})
     + labs(x="Divergence from human (Mya)", y="Human alternative introns\nalternative in species", title="a") + THEME + theme(legend_position="top"))
p.save(FIG / "evo_lc_human_alt.pdf", width=2.8, height=2.6, verbose=False)
p = (ggplot(Pp, aes("mya", "jaccard")) + geom_point(size=0.4, alpha=0.4, color="#14a38b") + geom_smooth(method="lowess", se=False, color="#10183a", size=0.5)
     + labs(x="Divergence time (Mya)", y="Overlap of alternative introns (Jaccard)", title="b") + THEME)
p.save(FIG / "evo_lc_pairs.pdf", width=2.8, height=2.6, verbose=False)
print(json.dumps({k: stats[k] for k in ("human_alternative_keyed_introns", "pairs_by_time", "profile_clustering")}, indent=1, default=float))
print(A.filter(pl.col("kind") == "all").sort("mya"))
