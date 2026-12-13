"""OU and BM fits of expression and splicing traits on the 40-species time tree (loganome.ou).

Traits per core tissue:
  expr   log(1 + CPM) of each human gene (ortholog copies summed), per species-tissue offset removed (median difference from
         the cross-species median over genes with median > log(3)); known variance s^2 = sd^2 / n_projects (largest copy's sd).
         Genes measured in >= MIN_SP species and with log(1 + CPM) >= log(3) in at least half of them.
  exon   logit PSI (clipped to [0.02, 0.98]) of orthologous internal coding exons (data/evo/exon_psi).
  intron logit PSI of leafcutter introns matched through human exon pairs (data/evo/leafcutter).
  Splicing traits: measured in >= MIN_SP species and PSI range across species >= 0.1; s^2 = 0 (all noise in tau^2).
Fits: BM, OU, and OU with an optimum shift on the stem of each clade in CLADES (>= 3 measured members and non-members).
usage: ou_fit.py <mode> <task> <n_tasks>   (traits of all core tissues split into n_tasks chunks)
Output: data/evo/ou/<mode>_<task>.parquet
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
OUT = Path("data/evo/ou")
OUT.mkdir(parents=True, exist_ok=True)
CORE = ["brain", "liver", "heart", "kidney", "skeletal muscle", "lung", "spleen", "testis", "ovary", "intestine", "skin", "blood"]
MIN_SP = 15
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
    X = pl.concat(parts)
    med = X.group_by("human_gene", "tissue_group").agg(pl.col("y").median().alias("m"), pl.len().alias("k"))
    X = X.join(med, on=["human_gene", "tissue_group"])
    off = X.filter(pl.col("m") > np.log(3)).group_by("species", "tissue_group").agg((pl.col("y") - pl.col("m")).median().alias("off"))
    X = X.join(off, on=["species", "tissue_group"]).with_columns(pl.col("y") - pl.col("off"))
    keep = X.group_by("human_gene", "tissue_group").agg(pl.len().alias("k"), (pl.col("y") >= np.log(3)).mean().alias("f")) \
            .filter((pl.col("k") >= MIN_SP) & (pl.col("f") >= 0.5))
    return X.join(keep.select("human_gene", "tissue_group"), on=["human_gene", "tissue_group"]).select(
        pl.col("human_gene").alias("trait"), "tissue_group", "species", "y", "s2")


def splice_traits(mode):
    parts = []
    for sp in SPECIES:
        if mode == "exon":
            p = Path(f"data/evo/exon_psi/{sp}.parquet")
            if not p.exists():
                continue
            x = pl.read_parquet(p).select(pl.format("{}:{}", "human_gene", "human_exon").alias("trait"), "tissue_group", "psi")
        else:
            p = Path(f"data/evo/leafcutter/{sp}.psi.parquet")
            if not p.exists():
                continue
            e = pl.read_parquet(f"data/evo/exon_map/{sp}.parquet").select("human_gene", "human_exon", "chrom", "start", "end")
            K = LC.key_introns(pl.read_parquet(f"data/evo/leafcutter/{sp}.introns.parquet"), e).drop_nulls("key")
            x = pl.read_parquet(p).join(K.select("iid", "key"), on="iid").sort("w", descending=True).unique(["key", "tissue_group"], keep="first") \
                  .select(pl.col("key").alias("trait"), "tissue_group", "psi")
        parts.append(x.filter(pl.col("tissue_group").is_in(CORE)).with_columns(pl.lit(sp).alias("species")))
    X = pl.concat(parts).drop_nulls("psi")
    keep = X.group_by("trait", "tissue_group").agg(pl.len().alias("k"), (pl.col("psi").max() - pl.col("psi").min()).alias("rng")) \
            .filter((pl.col("k") >= MIN_SP) & (pl.col("rng") >= 0.1))
    X = X.join(keep.select("trait", "tissue_group"), on=["trait", "tissue_group"])
    p = pl.col("psi").clip(0.02, 0.98)
    return X.select("trait", "tissue_group", "species", (p / (1 - p)).log().alias("y"), pl.lit(0.0).alias("s2"))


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


X = expr_traits() if MODE == "expr" else splice_traits(MODE)
groups = X.sort("trait", "tissue_group", "species").group_by("trait", "tissue_group", maintain_order=True) \
          .agg("species", "y", "s2").sort("trait", "tissue_group")
groups = groups.with_row_index("i").filter(pl.col("i") % NT == TASK)
jobs = list(groups.select("trait", "tissue_group", "species", "y", "s2").iter_rows())
print(MODE, TASK, f"{len(jobs)} traits; tree height {H:.0f} My; stems", {c: round(v, 1) for c, v in STEM.items()}, flush=True)
t0 = time.time()
with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 4))) as pool:
    rows = pool.map(fit_one, jobs, chunksize=4)
print(f"fits {time.time() - t0:.0f} s", flush=True)
pl.DataFrame(rows, infer_schema_length=None).write_parquet(OUT / f"{MODE}_{TASK}.parquet")
print("done", len(rows), flush=True)
