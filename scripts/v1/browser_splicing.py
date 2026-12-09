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
from loganome import browser as B
from loganome import junction_qc as J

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
intr_annot = J.annotated_introns(exons)
pc = exons.filter(pl.col("gene_biotype") == "protein_coding")
max_len = int(J.annotated_introns(pc).select((pl.col("end") - pl.col("start")).quantile(0.99)).item())
files = sorted(str(p) for p in (D / "out" / prod).glob("b*/junctions.parquet"))
con = A.connect(Path(f"/scratch/{Path.home().name}_loganome_splice/{prod}"), threads=8, memory="120GB")
con.register("mem", mem.to_arrow())

# ---- candidate junctions (pooled over profile runs)
pooled = pl.from_arrow(con.execute(f"""
    SELECT j.chrom, j.start, j."end", sum(j.w) AS w, count(*) AS n_runs
    FROM read_parquet({files}) j SEMI JOIN mem USING (acc) GROUP BY ALL""").to_arrow_table())
pooled = pooled.join(intr_annot.with_columns(pl.lit(True).alias("annotated")), on=["chrom", "start", "end"], how="left") \
               .with_columns(pl.col("annotated").fill_null(False))
min_runs = max(10, int(0.01 * mem.height))  # unannotated junctions must recur
pooled = pooled.filter(pl.col("annotated") | ((pl.col("n_runs") >= min_runs) & (pl.col("end") - pl.col("start") <= max_len)))
pooled = B.junction_motifs(pooled, str(D / "ref" / prod / "genome.fa"))
pooled = pooled.filter(pl.col("annotated") | (pl.col("motif") != "non-canonical"))
# strand of annotated non-canonical introns from the annotation
strand_of = dict(zip(zip(exons["chrom"], exons["start"]), exons["strand"]))
pooled = pooled.with_columns(pl.when(pl.col("strand") == ".").then(
    pl.struct("chrom", "end").map_elements(lambda r: strand_of.get((r["chrom"], r["end"]), "."), return_dtype=pl.Utf8))
    .otherwise(pl.col("strand")).alias("strand")).filter(pl.col("strand") != ".")


# ---- leafcutter-style clustering
def components(df: pl.DataFrame) -> np.ndarray:
    """Connected components of introns linked by a shared start or end (same chrom and strand)."""
    n = df.height
    parent = np.arange(n)

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for key in (["chrom", "strand", "start"], ["chrom", "strand", "end"]):
        g = df.with_row_index("i").group_by(key).agg(pl.col("i"))
        for idx in g["i"]:
            if len(idx) > 1:
                r = find(idx[0])
                for x in idx[1:]:
                    rx = find(x)
                    if rx != r:
                        parent[rx] = r
    return np.array([find(i) for i in range(n)])


df = pooled.select("chrom", "start", "end", "strand", "w", "annotated")
while True:
    df = df.with_columns(pl.Series("clu", components(df)))
    df = df.with_columns((pl.col("w") / pl.col("w").sum().over("clu")).alias("ratio"))
    keep = df.filter(pl.col("ratio") >= MIN_RATIO)
    if keep.height == df.height:
        break
    df = keep.drop("clu", "ratio")
df = df.filter((pl.len().over("clu") >= 2) & (pl.col("w").sum().over("clu") >= MIN_CLU) & pl.col("annotated").any().over("clu"))
cl_ids = {c: i for i, c in enumerate(df.select("clu").unique(maintain_order=True)["clu"])}
df = df.with_columns(pl.col("clu").replace_strict(cl_ids, return_dtype=pl.Int32).alias("cluster")).drop("clu", "ratio") \
       .sort("cluster", "start", "end").with_row_index("ii")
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
