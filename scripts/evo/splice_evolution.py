"""Analysis 2: evolution of alternative splicing of orthologous exons across 40 vertebrates.

Exons: human internal coding exons matched to species exons by protein alignment (data/evo/exon_map), with tissue-level PSI
(data/evo/exon_psi). Outputs in results/evo/splice/ and paper/figures/evo_splice_*.
 (a) of exons alternative in human (PSI 0.1-0.9 in some tissue), the fraction mapped to the species and, when measured there,
     alternative (vs constitutive, all tissues >= 0.95) against divergence time
 (b) correlation of species x tissue PSI profiles; nearest neighbour same tissue vs same species (compare with expression)
 (c) brain-specific inclusion: dPSI = brain - mean(other tissues); its correlation between species pairs against time;
     microexons (<= 27 nt) separately
 (d) conservation of human intron positions in the aligned proteins against time
"""
import itertools
import json
from pathlib import Path

import numpy as np
import polars as pl
from plotnine import aes, element_blank, element_line, element_text, geom_point, geom_smooth, ggplot, labs, scale_color_manual, theme, theme_classic
from scipy.stats import spearmanr

OUT = Path("results/evo/splice")
FIG = Path("paper/figures")
OUT.mkdir(parents=True, exist_ok=True)
CORE = ["brain", "liver", "heart", "kidney", "skeletal muscle", "lung", "spleen", "testis", "ovary", "intestine", "skin", "blood"]
THEME = theme_classic(base_size=7) + theme(plot_title=element_text(weight="bold", size=9), legend_title=element_blank(), axis_line=element_line(size=0.4))
dt = pl.read_csv("results/evo/divergence_times.tsv", separator="\t")
T = {}
for a, b, m in dt.select("species_a", "species_b", "mya").iter_rows():
    T[(a, b)] = T[(b, a)] = m
psi = {p.stem: pl.read_parquet(p).with_columns(pl.concat_str(["human_gene", pl.col("human_exon").cast(pl.Utf8)], separator=":").alias("ex"))
       for p in sorted(Path("data/evo/exon_psi").glob("*.parquet"))}
species = [s for s in psi if s != "homo_sapiens"]
hum = psi["homo_sapiens"]
hexon = pl.read_parquet("data/evo/exon_map/homo_sapiens.parquet").with_columns(pl.concat_str(["human_gene", pl.col("human_exon").cast(pl.Utf8)], separator=":").alias("ex"))
length = dict(zip(hexon["ex"], hexon["length"]))
stats = {}

# (a)
alt_h = set(hum.filter((pl.col("psi") > 0.1) & (pl.col("psi") < 0.9))["ex"])
stats["human_alternative_exons"] = len(alt_h)
rows = []
for sp in species:
    mapped = set(pl.read_parquet(f"data/evo/exon_map/{sp}.parquet").with_columns(pl.concat_str(["human_gene", pl.col("human_exon").cast(pl.Utf8)], separator=":").alias("ex"))["ex"])
    d = psi[sp].filter(pl.col("ex").is_in(list(alt_h)))
    g = d.group_by("ex").agg(((pl.col("psi") > 0.1) & (pl.col("psi") < 0.9)).any().alias("alt"), (pl.col("psi") >= 0.95).all().alias("const"))
    rows.append((sp, T.get(("homo_sapiens", sp)), len(alt_h & mapped) / len(alt_h), g.height, float(g["alt"].mean()) if g.height else np.nan,
                 float(g["const"].mean()) if g.height else np.nan))
A = pl.DataFrame(rows, orient="row", schema=["species", "mya", "frac_mapped", "measured", "frac_alternative", "frac_constitutive"])
A.write_csv(OUT / "alternative_conservation.tsv", separator="\t")
stats["alternative_conservation"] = A.sort("mya").to_dicts()

# (b) species x tissue PSI profiles
cols = [(sp, t) for sp in psi for t in CORE if t in set(psi[sp]["tissue_group"])]
W = {sp: psi[sp].pivot(on="tissue_group", index="ex", values="psi", aggregate_function="mean") for sp in psi}
ex_count = pl.concat([W[sp].select("ex") for sp in psi]).group_by("ex").len()
eset = ex_count.filter(pl.col("len") >= 0.5 * len(psi))["ex"].to_list()
idx = {e: i for i, e in enumerate(eset)}
V = np.full((len(cols), len(eset)), np.nan)
for k, (sp, t) in enumerate(cols):
    w = W[sp].filter(pl.col("ex").is_in(eset))
    V[k, [idx[e] for e in w["ex"]]] = w[t].to_numpy()
var_ok = np.nanstd(V, 0) > 0.05
V = V[:, var_ok]
n = len(cols)
C = np.eye(n)
for i in range(n):
    for j in range(i + 1, n):
        ok = ~np.isnan(V[i]) & ~np.isnan(V[j])
        C[i, j] = C[j, i] = spearmanr(V[i, ok], V[j, ok])[0] if ok.sum() > 100 else np.nan
nn_tissue = 0
for i in range(n):
    r = C[i].copy(); r[i] = -np.inf
    if np.all(np.isnan(r[np.isfinite(r)])):
        continue
    j = int(np.nanargmax(np.where(np.isfinite(r), r, np.nan)))
    nn_tissue += cols[j][1] == cols[i][1]
stats["psi_clustering"] = {"profiles": n, "exons": int(var_ok.sum()), "nn_same_tissue": nn_tissue / n}
np.save(OUT / "psi_corr.npy", C)

# (c) brain-specific inclusion
def dbrain(sp):
    w = W[sp]
    if "brain" not in w.columns:
        return None
    others = [t for t in CORE if t in w.columns and t != "brain"]
    if len(others) < 3:
        return None
    return w.select("ex", (pl.col("brain") - pl.mean_horizontal(others)).alias("d")).drop_nulls()


DB = {sp: dbrain(sp) for sp in psi}
DB = {k: v for k, v in DB.items() if v is not None}
rows = []
for a, b in itertools.combinations(sorted(DB), 2):
    m = DB[a].join(DB[b], on="ex", suffix="_b")
    if m.height < 100:
        continue
    micro = m.filter(pl.col("ex").replace_strict(length, default=999) <= 27)
    rows.append((a, b, T.get((a, b)), m.height, float(np.corrcoef(m["d"], m["d_b"])[0, 1]),
                 float(np.corrcoef(micro["d"], micro["d_b"])[0, 1]) if micro.height >= 20 else np.nan, micro.height))
Bc = pl.DataFrame(rows, orient="row", schema=["a", "b", "mya", "exons", "r_dpsi_brain", "r_dpsi_brain_micro", "microexons"]).drop_nulls("mya")
Bc.write_csv(OUT / "brain_dpsi_conservation.tsv", separator="\t")
micro_brain = []
for sp, d in DB.items():
    mm = d.filter(pl.col("ex").replace_strict(length, default=999) <= 27)
    micro_brain.append((sp, mm.height, float((mm["d"] > 0.2).mean()) if mm.height else np.nan, float(mm["d"].median()) if mm.height else np.nan))
MB = pl.DataFrame(micro_brain, orient="row", schema=["species", "microexons", "frac_brain_up", "median_dpsi"])
MB.write_csv(OUT / "microexons_brain.tsv", separator="\t")
stats["microexons_brain"] = MB.sort("species").to_dicts()
stats["brain_dpsi_r_by_time"] = Bc.with_columns(pl.col("mya").cut([100, 320, 400], labels=["<100", "100-320", "320-400", ">400"]).alias("bin")) \
    .group_by("bin").agg(pl.col("r_dpsi_brain").fill_nan(None).mean(), pl.col("r_dpsi_brain_micro").fill_nan(None).mean(), pl.len()).sort("bin").to_dicts()

# (d) intron position conservation
ip = []
for sp in species:
    p = Path(f"data/evo/exon_map/{sp}.introns.parquet")
    if p.exists():
        I = pl.read_parquet(p)
        ip.append((sp, T.get(("homo_sapiens", sp)), float(I["conserved"].sum() / max(I["tested"].sum(), 1)), I.height))
IP = pl.DataFrame(ip, orient="row", schema=["species", "mya", "intron_positions_conserved", "gene_pairs"])
IP.write_csv(OUT / "intron_positions.tsv", separator="\t")
stats["intron_positions"] = IP.sort("mya").to_dicts()
json.dump(stats, open(OUT / "stats.json", "w"), indent=1, default=float)

L = pl.concat([A.select("species", "mya", pl.col("frac_mapped").alias("v"), pl.lit("exon present").alias("m")),
               A.select("species", "mya", pl.col("frac_alternative").alias("v"), pl.lit("still alternative (if measured)").alias("m")),
               IP.select("species", "mya", pl.col("intron_positions_conserved").alias("v"), pl.lit("intron position conserved").alias("m"))])
p = (ggplot(L, aes("mya", "v", color="m")) + geom_point(size=0.9) + geom_smooth(method="lowess", se=False, size=0.5)
     + scale_color_manual(values={"exon present": "#2f5fd0", "still alternative (if measured)": "#e0115f", "intron position conserved": "#14a38b"})
     + labs(x="Divergence from human (Mya)", y="Fraction of human exons / introns", title="a") + THEME + theme(legend_position="top"))
p.save(FIG / "evo_splice_conservation.pdf", width=3.4, height=2.8, verbose=False)
p = (ggplot(Bc, aes("mya", "r_dpsi_brain")) + geom_point(size=0.4, alpha=0.4, color="#7a4fd6") + geom_smooth(method="lowess", se=False, color="#10183a", size=0.5)
     + labs(x="Divergence time (Mya)", y="Correlation of brain ΔPSI", title="b") + THEME)
p.save(FIG / "evo_splice_brain.pdf", width=2.8, height=2.4, verbose=False)
print(json.dumps({k: stats[k] for k in ("human_alternative_exons", "psi_clustering")}, indent=1)); print(A.sort("mya")); print(IP.sort("mya"))
