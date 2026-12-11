"""Intron clusters (leafcutter-style) and PSI summaries for the portal's differential-splicing heatmap, one species.

Junctions: pooled weights over bulk, QC-passing, non-outlier runs of genome-browser profiles; kept if annotated, or
with a canonical motif, length <= the species' 99th-percentile protein-coding intron and seen in >= max(10, 1% of) runs.
Clusters: introns sharing a splice site (same strand) are linked; introns with < MIN_RATIO of their cluster's pooled
weight are removed and the rest re-clustered until stable (leafcutter's -p, here 1%); clusters need >= 2 introns
pooled weight >= MIN_CLU and at least one annotated intron.
PSI of an intron in a run: its weight / the cluster's weight in that run, defined when the cluster weight is >= MIN_RUN.
usage: browser_splicing.py <prod>
Output in data/v1/browser_release/<prod>/splice/:
  meta.json      introns (chrom, start, end, strand, cluster, gene, annotated), clusters, profiles, scale
  stats.bin      uint8: mean PSI [P][I], SD [P][I] (value = round(psi * 250); 255 = fewer than 3 covered runs),
                 then covered runs per cluster [P][C] (capped at 255)
  runs_p<k>.bin  uint8 [I][m_k] PSI of the subsampled runs (same runs as expr/), 255 = cluster not covered
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import polars as pl

from loganome import aggregate as A
from loganome import leafcutter as LC

prod = sys.argv[1]
D = Path("data/v1")
BR, REL = D / "browser" / prod, D / "browser_release" / prod
OUT = REL / "splice"
OUT.mkdir(parents=True, exist_ok=True)
MIN_RATIO, MIN_CLU, MIN_RUN, SCALE, MISS = 0.01, 30.0, 10.0, 250.0, 255

mem = pl.read_parquet(BR / "members.parquet").filter(~pl.col("outlier") & pl.col("profile").is_not_null()).select("acc", "profile")
prof = pl.read_parquet(BR / "profiles.parquet").sort("profile")
P = prof.height
exons = pl.read_parquet(D / "ref" / prod / "exons.parquet")
files = sorted(str(p) for p in (D / "out" / prod).glob("b*/junctions.parquet"))
con = A.connect(Path(f"/scratch/{Path.home().name}_loganome_splice/{prod}"), threads=8, memory="120GB")
con.register("mem", mem.to_arrow())

# ---- candidate junctions (pooled over profile runs; unannotated junctions must recur)
pooled = LC.candidate_junctions(con, files, mem["acc"].to_list(), exons, str(D / "ref" / prod / "genome.fa"), max(10, int(0.01 * mem.height)))


# ---- leafcutter-style clustering (loganome.leafcutter)
df = LC.cluster_introns(pooled, MIN_RATIO, MIN_CLU, require_annotated=True).with_row_index("ii")
cl_ids = range(df["cluster"].n_unique())
I, C = df.height, len(cl_ids)
print(f"{prod}: {I} introns in {C} clusters (from {pooled.height} junctions)", flush=True)

# genes: an intron takes the gene of an annotated intron end, else of the protein-coding gene span containing it
gname = {}
with gzip.open(D / "ref" / prod / "genes.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        x = line.split("\t")
        if x[2] != "gene":
            continue
        att = dict(kv.strip().split(" ", 1) for kv in x[8].strip().rstrip(";").split(";") if kv.strip())
        gname[att["gene_id"].strip('"')] = att.get("gene_name", att["gene_id"]).strip('"')
from loganome import spliceai2_targets as T  # noqa: E402
spans, ends = T.gene_tables(exons)
e1 = df.join(ends.rename({"pos": "start"}), on=["chrom", "start"], how="left").select("ii", pl.col("gene_id").alias("g1")).unique("ii")
e2 = df.join(ends.rename({"pos": "end"}), on=["chrom", "end"], how="left").select("ii", pl.col("gene_id").alias("g2")).unique("ii")
gg = e1.join(e2, on="ii").with_columns(pl.coalesce("g1", "g2").alias("gene_id"))
df = df.join(gg.select("ii", "gene_id"), on="ii").sort("ii")
cg = df.drop_nulls("gene_id").group_by("cluster").agg(pl.col("gene_id").mode().first().alias("cg"))
df = df.join(cg, on="cluster", how="left").with_columns(pl.coalesce("gene_id", "cg").alias("gene_id")).drop("cg").sort("ii")
names = [gname.get(g, "") if g else "" for g in df["gene_id"]]

# ---- per-run PSI, aggregated per profile
con.register("introns", df.select("ii", "chrom", "start", "end", "cluster").to_arrow())
con.execute(f"""CREATE OR REPLACE TEMP TABLE jr AS
    SELECT j.acc, m.profile, i.ii, i.cluster, j.w FROM read_parquet({files}) j
    JOIN mem m USING (acc) JOIN introns i USING (chrom, start, "end")""")
con.execute(f"""CREATE OR REPLACE TEMP TABLE ct AS
    SELECT acc, any_value(profile) AS profile, cluster, sum(w) AS tot FROM jr GROUP BY acc, cluster HAVING sum(w) >= {MIN_RUN}""")
cov = con.sql("SELECT profile, cluster, count(*) AS n FROM ct GROUP BY ALL").fetchnumpy()
st = con.sql("""SELECT jr.profile, jr.ii, sum(jr.w / ct.tot) AS s, sum((jr.w / ct.tot) ^ 2) AS ss
                FROM jr JOIN ct USING (acc, cluster) GROUP BY ALL""").fetchnumpy()
ncov = np.zeros((P, C)); ncov[cov["profile"], cov["cluster"]] = cov["n"]
S = np.zeros((P, I)); SS = np.zeros((P, I))
S[st["profile"], st["ii"]] = st["s"]; SS[st["profile"], st["ii"]] = st["ss"]
clu = df["cluster"].to_numpy()
n_i = ncov[:, clu]
mean = S / np.maximum(n_i, 1)
sd = np.sqrt(np.maximum(SS / np.maximum(n_i, 1) - mean ** 2, 0))
q = lambda a: np.clip(np.round(a * SCALE), 0, 250).astype(np.uint8)
qm, qs = q(mean), q(sd)
qm[n_i < 3] = MISS; qs[n_i < 3] = MISS
(OUT / "stats.bin").write_bytes(qm.tobytes() + qs.tobytes() + np.minimum(ncov, 255).astype(np.uint8).tobytes())

# ---- subsampled runs (the same as the expression heatmap)
emeta = json.load(open(REL / "expr" / "meta.json"))
sub = {int(p): accs for p, accs in emeta["runs"].items()}
con.register("sub", pl.DataFrame({"acc": [a for accs in sub.values() for a in accs]}).to_arrow())
pv = con.sql("SELECT jr.acc, jr.ii, jr.w / ct.tot AS psi FROM jr JOIN ct USING (acc, cluster) SEMI JOIN sub USING (acc)").pl()
cc = con.sql("SELECT acc, cluster FROM ct SEMI JOIN sub USING (acc)").pl()
for p, accs in sub.items():
    col = {a: i for i, a in enumerate(accs)}
    M = np.full((I, len(accs)), MISS, dtype=np.uint8)
    c = cc.filter(pl.col("acc").is_in(accs))
    covered = np.zeros((C, len(accs)), dtype=bool)
    covered[c["cluster"].to_numpy(), [col[a] for a in c["acc"]]] = True
    M[covered[clu]] = 0  # cluster covered, intron unseen: PSI 0
    v = pv.filter(pl.col("acc").is_in(accs))
    M[v["ii"].to_numpy(), [col[a] for a in v["acc"]]] = q(v["psi"].to_numpy())
    (OUT / f"runs_p{p}.bin").write_bytes(M.tobytes())

meta = {"scale": SCALE, "missing": MISS, "min_ratio": MIN_RATIO, "min_run_weight": MIN_RUN,
        "chrom": df["chrom"].to_list(), "start": df["start"].to_list(), "end": df["end"].to_list(),
        "strand": df["strand"].to_list(), "cluster": df["cluster"].to_list(), "gene": names,
        "annotated": [int(x) for x in df["annotated"]], "n_clusters": C,
        "profiles": [int(p) for p in prof["profile"]], "n": [int(x) for x in mem.group_by("profile").len().sort("profile")["len"]],
        "runs": {str(p): a for p, a in sub.items()}}
json.dump(meta, open(OUT / "meta.json", "w"), separators=(",", ":"))
tot = sum(f.stat().st_size for f in OUT.iterdir())
print(f"{prod}: {I} introns, {C} clusters, {P} profiles; {tot / 1e6:.1f} MB", flush=True)
