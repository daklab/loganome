"""Analysis 4: conservation of associations between splicing-regulator expression and exon inclusion across tissues.

For each species with >= MIN_T tissue groups: expression of each regulator (sum of CPM over all copies orthologous to the human
gene) and PSI of each orthologous exon (data/evo/exon_psi) per tissue; Spearman correlation across tissues. An exon-regulator
association is conserved if |rho| >= R_MIN with the same sign in >= MIN_FRAC of the species where both are measured
(>= MIN_SP species). The null distribution comes from permuting tissue labels within each species (same counting).
Microexons: human exon length <= 27 nt.
Outputs: results/evo/regulators/associations.parquet, conserved.tsv, stats.json, paper/figures/evo_reg_*.pdf
"""
import json
from pathlib import Path

import numpy as np
import polars as pl
from plotnine import aes, coord_flip, element_blank, element_line, element_text, geom_col, geom_point, ggplot, labs, theme, theme_classic
from scipy.stats import rankdata

OUT = Path("results/evo/regulators")
FIG = Path("paper/figures")
OUT.mkdir(parents=True, exist_ok=True)
REG = ["RBFOX1", "RBFOX2", "RBFOX3", "NOVA1", "NOVA2", "PTBP1", "PTBP2", "SRRM3", "SRRM4", "ESRP1", "ESRP2", "CELF1", "CELF2", "CELF4",
       "MBNL1", "MBNL2", "MBNL3", "QKI", "ELAVL3", "ELAVL4", "RBM20", "RBM24", "MSI1", "KHDRBS3"]
MIN_T, R_MIN, MIN_FRAC, MIN_SP, NPERM = 6, 0.6, 0.7, 8, 20
THEME = theme_classic(base_size=7) + theme(plot_title=element_text(weight="bold", size=9), legend_title=element_blank(), axis_line=element_line(size=0.4))
rng = np.random.default_rng(0)

import gzip, re  # noqa: E401,E402
name2id = {}
with gzip.open("data/v1/ref/homo_sapiens/genes.gtf.gz", "rt") as f:
    for line in f:
        if "\tgene\t" in line:
            m = re.search(r'gene_id "([^"]+)".*?gene_name "([^"]+)"', line)
            if m and m.group(2) in REG:
                name2id[m.group(2)] = m.group(1)
orth = pl.read_parquet("data/evo/orthologs.parquet")


def rank_rows(M):
    return np.apply_along_axis(rankdata, 1, M)


per_species = {}
for p in sorted(Path("data/evo/exon_psi").glob("*.parquet")):
    sp = p.stem
    te_p = Path(f"data/evo/tissue_expr/{sp}.parquet")
    if not te_p.exists():
        continue
    psi = pl.read_parquet(p)
    te = pl.read_parquet(te_p)
    if sp == "homo_sapiens":
        reg = te.filter(pl.col("gene_id").is_in(list(name2id.values()))).with_columns(pl.col("gene_id").alias("human_gene"))
    else:
        o = orth.filter((pl.col("species") == sp) & pl.col("human_gene").is_in(list(name2id.values())))
        reg = te.join(o.select("human_gene", pl.col("gene").alias("gene_id")), on="gene_id")
    reg = reg.group_by("human_gene", "tissue_group").agg(pl.col("mean").exp().sub(1).sum().log1p().alias("x"))
    ts = sorted(set(psi["tissue_group"]) & set(reg["tissue_group"]))
    if len(ts) < MIN_T:
        continue
    E = reg.filter(pl.col("tissue_group").is_in(ts)).pivot(on="tissue_group", index="human_gene", values="x").select("human_gene", *ts)
    Pm = psi.filter(pl.col("tissue_group").is_in(ts)).with_columns(pl.concat_str(["human_gene", "human_exon"], separator=":").alias("ex")) \
            .pivot(on="tissue_group", index="ex", values="psi", aggregate_function="mean").select("ex", *ts)
    Pv = Pm.select(ts).to_numpy()
    keep = (np.isnan(Pv).sum(1) <= len(ts) // 3) & (np.nanmax(Pv, 1) - np.nanmin(Pv, 1) >= 0.1)  # variable, mostly measured
    Pm, Pv = Pm.filter(pl.Series(keep)), Pv[keep]
    Pv = np.where(np.isnan(Pv), np.nanmean(Pv, 1, keepdims=True), Pv)
    per_species[sp] = {"tissues": ts, "exons": Pm["ex"].to_list(), "P": Pv, "regs": E["human_gene"].to_list(), "E": E.select(ts).to_numpy()}
    print(sp, len(ts), "tissues", Pv.shape[0], "variable exons", flush=True)


def spearman_rows(A, B):  # rows of A vs rows of B across columns
    ra, rb = rank_rows(A), rank_rows(B)
    ra = (ra - ra.mean(1, keepdims=True)) / (ra.std(1, keepdims=True) + 1e-12)
    rb = (rb - rb.mean(1, keepdims=True)) / (rb.std(1, keepdims=True) + 1e-12)
    return ra @ rb.T / A.shape[1]


def count(perm=False):
    """per (regulator, exon): species measured, species with rho >= R_MIN, species with rho <= -R_MIN"""
    tot, pos, neg = {}, {}, {}
    for sp, d in per_species.items():
        E = d["E"]
        P = d["P"][:, rng.permutation(d["P"].shape[1])] if perm else d["P"]
        rho = spearman_rows(E, P)
        for i, g in enumerate(d["regs"]):
            for j, ex in enumerate(d["exons"]):
                k = (g, ex)
                tot[k] = tot.get(k, 0) + 1
                if rho[i, j] >= R_MIN:
                    pos[k] = pos.get(k, 0) + 1
                elif rho[i, j] <= -R_MIN:
                    neg[k] = neg.get(k, 0) + 1
    return tot, pos, neg


def conserved(tot, pos, neg):
    out = []
    for k, n in tot.items():
        if n < MIN_SP:
            continue
        p, q = pos.get(k, 0), neg.get(k, 0)
        if max(p, q) / n >= MIN_FRAC:
            out.append((k[0], k[1], n, p, q, "+" if p >= q else "-"))
    return out


tot, pos, neg = count()
obs = conserved(tot, pos, neg)
null = [len(conserved(*count(perm=True))) for _ in range(NPERM)]
id2name = {v: k for k, v in name2id.items()}
C = pl.DataFrame(obs, orient="row", schema=["regulator", "exon", "species", "pos", "neg", "sign"]) \
      .with_columns(pl.col("regulator").replace_strict(id2name, default=None).alias("regulator_name"))
hl = pl.read_parquet("data/evo/exon_map/homo_sapiens.parquet").with_columns(pl.concat_str(["human_gene", "human_exon"], separator=":").alias("exon")).select("exon", "length")
C = C.join(hl, on="exon", how="left").with_columns((pl.col("length") <= 27).alias("microexon"))
C.write_csv(OUT / "conserved.tsv", separator="\t")
by = C.group_by("regulator_name", "sign").agg(pl.len().alias("exons"), pl.col("microexon").sum().alias("microexons")).sort("exons", descending=True)
stats = {"species": list(per_species), "conserved_associations": len(obs), "null_mean": float(np.mean(null)), "null_max": int(np.max(null)),
         "fdr_estimate": float(np.mean(null) / max(len(obs), 1)), "by_regulator": by.to_dicts()}
json.dump(stats, open(OUT / "stats.json", "w"), indent=1, default=float)
by2 = by.with_columns(pl.concat_str(["regulator_name", "sign"], separator=" ").alias("lab"))
by2 = by2.with_columns(pl.Series("o", range(by2.height)[::-1]))
p = (ggplot(by2.head(20), aes("reorder(lab, o)", "exons")) + geom_col(fill="#2f5fd0", width=0.7) + coord_flip()
     + labs(x="", y=f"Exons with a conserved association (>= {MIN_SP} species)", title="a") + THEME)
p.save(FIG / "evo_reg_counts.pdf", width=3.0, height=2.6, verbose=False)
print(json.dumps({k: v for k, v in stats.items() if k != "by_regulator"}, indent=1)); print(by.head(15))
