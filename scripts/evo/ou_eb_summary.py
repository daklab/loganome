"""Empirical-Bayes OU test of conserved tissue differences (ou_fit.py <mode> ... eb).

Per trait type and tissue: prior w over the (half-life x noise ratio r = tau^2 / v) grid by nonparametric ML (ou.eb_prior on the
theta-free profiles); per trait S = 2 log [sum_k w_k L1_k / sum_k w_k L0_k] (only the scale v is fitted per trait).
Calibration: N_NULL null traits per trait type and tissue are simulated with theta = 0 from real species sets and measurement
errors, grid point k ~ w and the trait's theta = 0 scale v0_k; lambda = median(S_null) / median(chi2_1). p = P(chi2_1 > S / max(lambda,
1)); BH within trait type; conserved as in ou_tissue_summary.py (q < 0.05 and |median contrast| >= 0.1 PSI or log 2).
Outputs: results/evo/ou_eb/{stats.json, by_tissue.tsv, calibration.tsv, conserved_<mode>.tsv.gz}
"""
import json
import os
from multiprocessing import Pool
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
import numpy as np  # noqa: E402
import polars as pl  # noqa: E402
from scipy.stats import chi2  # noqa: E402

from loganome import evo, ou  # noqa: E402

OUT = Path("results/evo/ou_eb")
OUT.mkdir(parents=True, exist_ok=True)
N_NULL = 1500
MIN_EFFECT = {"expr": np.log(2), "exon": 0.1, "intron": 0.1}
TELEOSTS = {"danio_rerio", "oryzias_latipes", "oreochromis_niloticus", "gasterosteus_aculeatus", "nothobranchius_furzeri", "dicentrarchus_labrax",
            "micropterus_salmoides_gca022435785v1", "cyprinus_carpio_carpio", "salmo_salar", "oncorhynchus_mykiss"}
dt = pl.read_csv("results/evo/divergence_times.tsv", separator="\t")
TIMES = {}
for a, b, m in dt.select("species_a", "species_b", "mya").iter_rows():
    TIMES[(a, b)] = TIMES[(b, a)] = m
SPECIES = sorted(set(dt["species_a"]) | set(dt["species_b"]))
TT, H = ou.divergence_matrix(SPECIES, TIMES)
GRID = [(hl, r) for hl in ou.HL_GRID for r in ou.R_GRID]


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def null_stat(args):
    sps, s2, v0, w, seed = args
    rng = np.random.default_rng(seed)
    k = rng.choice(len(w), p=w)
    hl, r = GRID[k]
    idx = [SPECIES.index(s) for s in sps]
    t = TT[np.ix_(idx, idx)]
    y = ou.simulate(t, H, s2, hl, v0[k], r * v0[k], rng)
    l1, _ = ou.profile_grid2(y, t, H, s2)
    l0, _ = ou.profile_grid2(y, t, H, s2, theta0=True)
    return float(ou.integrated_stat(l1[None], l0[None], w)[0])


names = evo.gene_names("data/v1/ref/homo_sapiens/genes.gtf.gz")
res, calib, priors = [], [], {}
rng = np.random.default_rng(0)
with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 8))) as pool:
    for mode in ("expr", "exon", "intron"):
        fs = sorted(Path("data/evo/ou").glob(f"eb_{mode}_*.parquet"))
        if not fs:
            continue
        d = pl.concat([pl.read_parquet(f) for f in fs])
        for tissue in sorted(d["tissue_group"].unique()):
            g = d.filter(pl.col("tissue_group") == tissue)
            L1, L0 = np.array(g["ll1"].to_list()), np.array(g["ll0"].to_list())
            w = ou.eb_prior(L1)
            S = np.clip(ou.integrated_stat(L1, L0, w), 0, None)
            pick = rng.choice(g.height, min(N_NULL, g.height), replace=False)
            jobs = [(g["species"][int(i)].split(","), np.array(g["s2"][int(i)]), np.array(g["v0"][int(i)]), w, int(rng.integers(1 << 31))) for i in pick]
            Sn = np.clip(pool.map(null_stat, jobs, chunksize=8), 0, None)
            lam = float(np.median(Sn) / chi2.ppf(0.5, 1))
            pn = chi2.sf(Sn / max(lam, 1), 1)
            calib.append((mode, tissue, g.height, lam, float(np.mean(pn < 0.05)), float(np.mean(pn < 0.001))))
            priors[f"{mode}|{tissue}"] = {f"{hl:g}|{r:g}": float(x) for (hl, r), x in zip(GRID, w) if x > 1e-3}
            hl_post = np.array(ou.HL_GRID).repeat(len(ou.R_GRID))
            res.append(g.select("trait", "tissue_group", "n", "species", "median_aux", "mean_y").with_columns(
                pl.lit(mode).alias("mode"), pl.Series("S", S), pl.Series("p", chi2.sf(S / max(lam, 1), 1)), pl.lit(lam).alias("lambda"),
                pl.Series("prior_mean_log_hl", np.full(g.height, float(np.sum(w * np.log(hl_post)))))))
            print(mode, tissue, g.height, f"lambda {lam:.2f}", flush=True)
R = pl.concat(res)
R = pl.concat([x.with_columns(pl.Series("q", bh(x["p"].to_numpy()))) for x in R.partition_by("mode")])
R = R.with_columns(pl.col("species").str.split(",").list.eval(pl.element().is_in(list(TELEOSTS))).list.sum().alias("n_teleosts"),
                   pl.col("trait").str.split(":").list.first().replace_strict(names, default=None).alias("gene"))
R = R.with_columns(pl.struct("mode", "q", "median_aux").map_elements(lambda s: s["q"] < 0.05 and abs(s["median_aux"]) >= MIN_EFFECT[s["mode"]],
                                                                    return_dtype=pl.Boolean).alias("conserved"))
# compare with the free per-trait LRT (ou_tissue_summary.py)
prev = pl.read_parquet("results/evo/ou_tissue/fits.parquet").select("mode", "trait", "tissue_group", pl.col("conserved").alias("conserved_free"), pl.col("p").alias("p_free"))
R = R.join(prev, on=["mode", "trait", "tissue_group"], how="left")
R.drop("species").write_parquet(OUT / "fits.parquet")
C = pl.DataFrame(calib, orient="row", schema=["mode", "tissue_group", "traits", "lambda", "null_frac_p05", "null_frac_p001"])
C.write_csv(OUT / "calibration.tsv", separator="\t")
by = R.group_by("mode", "tissue_group").agg(pl.len().alias("tested"), pl.col("conserved").sum(), pl.col("conserved_free").sum(),
                                            (pl.col("conserved") & pl.col("conserved_free")).sum().alias("both"),
                                            (pl.col("conserved") & (pl.col("n_teleosts") >= 3)).sum().alias("conserved_with_teleosts")).sort("mode", "tissue_group")
by.write_csv(OUT / "by_tissue.tsv", separator="\t")
overall = R.group_by("mode").agg(pl.len().alias("tested"), pl.col("conserved").sum(), pl.col("conserved_free").sum(),
                                 (pl.col("conserved") & pl.col("conserved_free")).sum().alias("both"),
                                 pl.col("gene").filter(pl.col("conserved")).n_unique().alias("genes")).sort("mode")
for mode in ("expr", "exon", "intron"):
    R.filter((pl.col("mode") == mode) & pl.col("conserved")).sort("p").select("trait", "gene", "tissue_group", "n", "n_teleosts",
        pl.col("median_aux").alias("median_contrast"), "S", "lambda", "q", "conserved_free").write_csv(OUT / f"conserved_{mode}.tsv.gz", separator="\t", compression="gzip")
json.dump({"overall": overall.to_dicts(), "by_tissue": by.to_dicts(), "calibration": C.to_dicts(), "priors": priors}, open(OUT / "stats.json", "w"), indent=1, default=float)
pl.Config.set_tbl_width_chars(220); pl.Config.set_tbl_rows(40)
print(C); print(overall); print(by)
