"""OU and BM fits of expression and splicing traits on the 40-species time tree (loganome.ou).

Traits per core tissue:
  expr   log(1 + CPM) of each human gene (ortholog copies summed), per species-tissue offset removed (median difference from
         the cross-species median over genes with median > log(3)); known variance s^2 = sd^2 / n_projects (largest copy's sd).
         Genes measured in >= MIN_SP species and with log(1 + CPM) >= log(3) in at least half of them.
  exon   logit PSI (clipped to [0.02, 0.98]) of orthologous internal coding exons (data/evo/exon_psi).
  intron logit PSI of leafcutter introns matched through human exon pairs (data/evo/leafcutter).
  Splicing traits: measured in >= MIN_SP species and PSI range across species >= 0.1; s^2 from the replicate standard
  error of PSI (delta method on the logit scale, p clipped to [0.02, 0.98]); species-tissues without an SE are dropped.
Fits: BM, OU, and OU with an optimum shift on the stem of each clade in CLADES (>= 3 measured members and non-members).
Level "tissue": the trait is the within-species tissue contrast d = y_t - mean of y over the species' other core tissues
(>= 3 measured), on the log(1 + CPM) or PSI scale (s^2 = psi_se^2), so species-wide effects cancel. Species with the gene expressed
(max over tissues >= log(3)) or the exon/intron measured; traits in >= MIN_SP_T species; splicing contrasts need
|PSI_t - mean PSI_other| >= 0.05 in at least one species. Fits: OU with free optimum theta and OU with theta = 0; a
significant theta means the tissue difference is maintained across the tree (accounting for shared ancestry).
Level "eb": same tissue contrasts; profile log-likelihoods on the (half-life x noise ratio) grid of ou.profile_grid2 with
theta free and theta = 0, for the empirical-Bayes test in ou_eb_summary.py.
usage: ou_fit.py <mode> <task> <n_tasks> [species|tissue|eb]   (traits split into n_tasks chunks)
Output: data/evo/ou/<mode>_<task>.parquet, or tissue_<mode>_<task>.parquet
"""
import os
import sys
import time
from multiprocessing import Pool

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):  # one BLAS thread per worker: 40 x 40 matrices
    os.environ[v] = "1"
from pathlib import Path

import numpy as np
import polars as pl

from loganome import leafcutter as LC
from loganome import ou

MODE, TASK, NT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
LEVEL = sys.argv[4] if len(sys.argv) > 4 else "species"
OUT = Path("data/evo/ou")
OUT.mkdir(parents=True, exist_ok=True)
CORE = ["brain", "liver", "heart", "kidney", "skeletal muscle", "lung", "spleen", "testis", "ovary", "intestine", "skin", "blood"]
MIN_SP, MIN_SP_T = 15, 10
CLADES = {
    "primates": {"homo_sapiens", "pan_troglodytes", "chlorocebus_sabaeus", "macaca_fascicularis", "macaca_mulatta", "macaca_nemestrina", "papio_anubis", "callithrix_jacchus"},
    "rodents": {"mus_musculus", "rattus_norvegicus", "mesocricetus_auratus", "cricetulus_griseus_picr", "cavia_porcellus"},
    "birds": {"gallus_gallus", "meleagris_gallopavo", "anas_platyrhynchos", "taeniopygia_guttata"},
    "teleosts": {"danio_rerio", "oryzias_latipes", "oreochromis_niloticus", "gasterosteus_aculeatus", "nothobranchius_furzeri", "dicentrarchus_labrax",
                 "micropterus_salmoides_gca022435785v1", "cyprinus_carpio_carpio", "salmo_salar", "oncorhynchus_mykiss"},
}
dt = pl.read_csv("results/evo/divergence_times.tsv", separator="\t")
TIMES = {}
for a, b, m in dt.select("species_a", "species_b", "mya").iter_rows():
    TIMES[(a, b)] = TIMES[(b, a)] = m
SPECIES = sorted(set(dt["species_a"]) | set(dt["species_b"]))
TT, H = ou.divergence_matrix(SPECIES, TIMES)
STEM = {c: ou.stem_age(SPECIES, m, TIMES) for c, m in CLADES.items()}


def expr_traits():
    orth = pl.read_parquet("data/evo/orthologs.parquet").select("human_gene", "species", pl.col("gene").alias("gene_id"))
    parts = []
    for sp in SPECIES:
        p = Path(f"data/evo/tissue_expr/{sp}.parquet")
        if not p.exists():
            continue
        x = pl.read_parquet(p).filter(pl.col("tissue_group").is_in(CORE))
        x = x.join(orth.filter(pl.col("species") == sp), on="gene_id") if sp != "homo_sapiens" else x.with_columns(pl.col("gene_id").alias("human_gene"), pl.lit(sp).alias("species"))
        x = x.group_by("human_gene", "tissue_group").agg(pl.col("mean").exp().sub(1).sum().log1p().alias("y"),
                                                         (pl.col("sd").max() ** 2 / pl.col("n_projects").max()).alias("s2"))
        parts.append(x.with_columns(pl.lit(sp).alias("species")))
    return pl.concat(parts).rename({"human_gene": "trait"})


def expr_species(X):
    X = X.rename({"trait": "human_gene"})
    med = X.group_by("human_gene", "tissue_group").agg(pl.col("y").median().alias("m"), pl.len().alias("k"))
    X = X.join(med, on=["human_gene", "tissue_group"])
    off = X.filter(pl.col("m") > np.log(3)).group_by("species", "tissue_group").agg((pl.col("y") - pl.col("m")).median().alias("off"))
    X = X.join(off, on=["species", "tissue_group"]).with_columns(pl.col("y") - pl.col("off"))
    keep = X.group_by("human_gene", "tissue_group").agg(pl.len().alias("k"), (pl.col("y") >= np.log(3)).mean().alias("f")) \
            .filter((pl.col("k") >= MIN_SP) & (pl.col("f") >= 0.5))
    return X.join(keep.select("human_gene", "tissue_group"), on=["human_gene", "tissue_group"]).select(
        pl.col("human_gene").alias("trait"), "tissue_group", "species", "y", "s2")


def splice_raw(mode):
    parts = []
    for sp in SPECIES:
        if mode == "exon":
            p = Path(f"data/evo/exon_psi/{sp}.parquet")
            if not p.exists():
                continue
            x = pl.read_parquet(p).select(pl.format("{}:{}", "human_gene", "human_exon").alias("trait"), "tissue_group", "psi", "psi_se")
        else:
            p = Path(f"data/evo/leafcutter/{sp}.psi.parquet")
            if not p.exists():
                continue
            e = pl.read_parquet(f"data/evo/exon_map/{sp}.parquet").select("human_gene", "human_exon", "chrom", "start", "end")
            K = LC.key_introns(pl.read_parquet(f"data/evo/leafcutter/{sp}.introns.parquet"), e).drop_nulls("key")
            x = pl.read_parquet(p).join(K.select("iid", "key"), on="iid").sort("w", descending=True).unique(["key", "tissue_group"], keep="first") \
                  .select(pl.col("key").alias("trait"), "tissue_group", "psi", "psi_se")
        parts.append(x.filter(pl.col("tissue_group").is_in(CORE)).with_columns(pl.lit(sp).alias("species")))
    return pl.concat(parts).drop_nulls(["psi", "psi_se"])


def splice_species(X):
    keep = X.group_by("trait", "tissue_group").agg(pl.len().alias("k"), (pl.col("psi").max() - pl.col("psi").min()).alias("rng")) \
            .filter((pl.col("k") >= MIN_SP) & (pl.col("rng") >= 0.1))
    X = X.join(keep.select("trait", "tissue_group"), on=["trait", "tissue_group"])
    p = pl.col("psi").clip(0.02, 0.98)
    return X.select("trait", "tissue_group", "species", (p / (1 - p)).log().alias("y"), (pl.col("psi_se") / (p * (1 - p))).pow(2).alias("s2"))


def contrasts(X, value, aux):
    """within-species tissue-vs-rest contrasts of `value` (and of `aux`, reported only); X: trait, tissue_group, species, value, aux, s2."""
    X = X.with_columns(pl.len().over("trait", "species").alias("k"), pl.col(value).sum().over("trait", "species").alias("sv"),
                       pl.col(aux).sum().over("trait", "species").alias("sa"), pl.col("s2").sum().over("trait", "species").alias("ss")).filter(pl.col("k") >= 4)
    return X.select("trait", "tissue_group", "species",
                    (pl.col(value) - (pl.col("sv") - pl.col(value)) / (pl.col("k") - 1)).alias("y"),
                    (pl.col("s2") + (pl.col("ss") - pl.col("s2")) / (pl.col("k") - 1) ** 2).alias("s2"),
                    (pl.col(aux) - (pl.col("sa") - pl.col(aux)) / (pl.col("k") - 1)).alias("aux"))


def tissue_level(X):
    if MODE == "expr":
        X = X.filter(pl.col("y").max().over("trait", "species") >= np.log(3)).with_columns(pl.col("y").alias("a"))
        D = contrasts(X, "y", "a")
        keep = D.group_by("trait", "tissue_group").agg(pl.len().alias("n")).filter(pl.col("n") >= MIN_SP_T)
    else:
        X = X.with_columns(pl.col("psi").alias("y"), pl.col("psi_se").pow(2).alias("s2"))
        D = contrasts(X, "y", "psi")
        keep = D.group_by("trait", "tissue_group").agg(pl.len().alias("n"), pl.col("aux").abs().max().alias("m")) \
                .filter((pl.col("n") >= MIN_SP_T) & (pl.col("m") >= 0.05))
    return D.join(keep.select("trait", "tissue_group"), on=["trait", "tissue_group"])


def fit_contrast(args):
    trait, tissue, sps, y, s2, aux = args
    idx = [SPECIES.index(s) for s in sps]
    t = TT[np.ix_(idx, idx)]
    y, s2, aux = np.asarray(y), np.asarray(s2), np.asarray(aux)
    o = ou.fit(y, t, H, s2, "ou")
    z = ou.fit(y, t, H, s2, "ou", theta0=True)
    sgn = np.sign(o["theta"])
    return {"trait": trait, "tissue_group": tissue, "n": len(y), "ll_ou": o["loglik"], "ll_theta0": z["loglik"], "theta": o["theta"],
            "theta_se": o["theta_se"], "half_life": o["half_life"], "v": o["v"], "tau2_ou": o["tau2"], "mean_s2": float(s2.mean()),
            "var_y": float(np.var(y)), "median_aux": float(np.median(aux)), "frac_same_sign": float(np.mean(np.sign(y) == sgn)),
            "species": ",".join(sps)}


def fit_eb(args):
    trait, tissue, sps, y, s2, aux = args
    idx = [SPECIES.index(s) for s in sps]
    t = TT[np.ix_(idx, idx)]
    y, s2, aux = np.asarray(y), np.asarray(s2), np.asarray(aux)
    l1, _ = ou.profile_grid2(y, t, H, s2)
    l0, v0 = ou.profile_grid2(y, t, H, s2, theta0=True)
    return {"trait": trait, "tissue_group": tissue, "n": len(y), "species": ",".join(sps), "s2": s2.tolist(), "ll1": l1.tolist(),
            "ll0": l0.tolist(), "v0": v0.tolist(), "median_aux": float(np.median(aux)), "mean_y": float(y.mean())}


def fit_one(args):
    trait, tissue, sps, y, s2 = args
    idx = [SPECIES.index(s) for s in sps]
    t = TT[np.ix_(idx, idx)]
    y, s2 = np.asarray(y), np.asarray(s2)
    b = ou.fit(y, t, H, s2, "bm")
    o = ou.fit(y, t, H, s2, "ou")
    row = {"trait": trait, "tissue_group": tissue, "n": len(y), "ll_bm": b["loglik"], "ll_ou": o["loglik"], "half_life": o["half_life"],
           "v": o["v"], "sigma2_ou": o["sigma2"], "tau2_ou": o["tau2"], "phylo_share_ou": o["phylo_share"], "sigma2_bm": b["sigma2"],
           "mean_s2": float(s2.mean()), "var_y": float(np.var(y))}
    for c, mem in CLADES.items():
        cl = np.array([s in mem for s in sps])
        if 3 <= cl.sum() <= len(cl) - 3:
            r = ou.fit(y, t, H, s2, "ou", clade=cl, shift_age=STEM[c])
            row[f"ll_{c}"], row[f"delta_{c}"], row[f"delta_tip_{c}"] = r["loglik"], r["delta"], r["delta_tip"]
            row[f"meandiff_{c}"] = float(y[cl].mean() - y[~cl].mean())
        else:
            row[f"ll_{c}"], row[f"delta_{c}"], row[f"delta_tip_{c}"], row[f"meandiff_{c}"] = None, None, None, None
    return row


raw = expr_traits() if MODE == "expr" else splice_raw(MODE)
if LEVEL == "species":
    X = expr_species(raw) if MODE == "expr" else splice_species(raw)
    cols, func, name = ["species", "y", "s2"], fit_one, f"{MODE}_{TASK}"
else:
    X = tissue_level(raw)
    cols, func, name = ["species", "y", "s2", "aux"], (fit_contrast if LEVEL == "tissue" else fit_eb), f"{LEVEL}_{MODE}_{TASK}"
groups = X.sort("trait", "tissue_group", "species").group_by("trait", "tissue_group", maintain_order=True).agg(*cols).sort("trait", "tissue_group")
groups = groups.with_row_index("i").filter(pl.col("i") % NT == TASK)
jobs = list(groups.select("trait", "tissue_group", *cols).iter_rows())
print(MODE, LEVEL, TASK, f"{len(jobs)} traits; tree height {H:.0f} My; stems", {c: round(v, 1) for c, v in STEM.items()}, flush=True)
t0 = time.time()
with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 4))) as pool:
    rows = pool.map(func, jobs, chunksize=4)
print(f"fits {time.time() - t0:.0f} s", flush=True)
pl.DataFrame(rows, infer_schema_length=None).write_parquet(OUT / f"{name}.parquet")
print("done", len(rows), flush=True)
