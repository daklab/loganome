"""Expression summaries for the portal's differential-expression heatmap, for one species.

Expression is log(1 + CPM) of per-gene junction sums (the measure used for the embedding), for protein-coding
genes detected in at least 1% of profile runs. Outlier runs are excluded.
usage: browser_expression.py <prod>
Output in data/v1/browser_release/<prod>/expr/:
  meta.json     genes (id, name, locus), profiles (id, n runs), quantization scale, subsampled runs per profile
  stats.bin     uint8, profile-major: means [P][G] then standard deviations [P][G], value = round(x * SCALE)
  runs_p<k>.bin uint8, gene-major [G][m_k] for the m_k (<= MAX_RUNS) subsampled runs of profile k
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import polars as pl

from loganome import aggregate as A

prod = sys.argv[1]
D = Path("data/v1")
BR, OUT = D / "browser" / prod, D / "browser_release" / prod / "expr"
OUT.mkdir(parents=True, exist_ok=True)
SCALE, MAX_RUNS, MIN_DETECT = 18.0, 20, 0.01
rng = np.random.default_rng(0)

mem = pl.read_parquet(BR / "members.parquet").filter(~pl.col("outlier") & pl.col("profile").is_not_null()).select("acc", "profile")
prof = pl.read_parquet(BR / "profiles.parquet").sort("profile")
runs = pl.read_parquet(D / "agg" / prod / "runs.parquet", columns=["acc", "bioproject"])
mem = mem.join(runs, on="acc")

# gene names and loci from the annotation
names, loci = {}, {}
with gzip.open(D / "ref" / prod / "genes.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        x = line.split("\t")
        if x[2] != "gene" or 'gene_biotype "protein_coding"' not in x[8]:
            continue
        att = dict(kv.strip().split(" ", 1) for kv in x[8].strip().rstrip(";").split(";") if kv.strip())
        gid = att["gene_id"].strip('"')
        names[gid] = att.get("gene_name", gid).strip('"')
        loci[gid] = f"{x[0]}:{int(x[3])}-{int(x[4])}"

con = A.connect(Path(f"/scratch/{Path.home().name}_loganome_expr/{prod}"), threads=8, memory="40GB")
con.register("mem", mem.select("acc", "profile").to_arrow())
con.register("pc", pl.DataFrame({"gene_id": list(names)}).to_arrow())
n_runs = mem.height
# log CPM over protein-coding junction sums, per run
con.execute(f"""CREATE OR REPLACE TEMP TABLE lc AS
    WITH g AS (SELECT s.acc, s.gene_id, s.w FROM read_parquet('{D / "agg" / prod / "gene_sums.parquet"}') s
               SEMI JOIN mem USING (acc) SEMI JOIN pc USING (gene_id)),
         t AS (SELECT acc, sum(w) AS tot FROM g GROUP BY 1)
    SELECT g.acc, g.gene_id, ln(1 + 1e6 * g.w / t.tot)::FLOAT AS x FROM g JOIN t USING (acc)""")
genes = con.sql(f"SELECT gene_id FROM lc GROUP BY 1 HAVING count(*) >= {max(5, int(MIN_DETECT * n_runs))} ORDER BY 1").pl()["gene_id"].to_list()
G = len(genes)
con.register("gi", pl.DataFrame({"gene_id": genes, "gi": np.arange(G, dtype=np.int32)}).to_arrow())

# per-profile mean and SD (zeros for runs where the gene has no junctions)
P = prof.height
pn = mem.group_by("profile").len().sort("profile")
nvec = np.zeros(P)
nvec[pn["profile"].to_numpy()] = pn["len"].to_numpy()
st = con.sql("""SELECT m.profile, gi.gi, sum(lc.x) AS s, sum(lc.x * lc.x) AS ss
                FROM lc JOIN mem m USING (acc) JOIN gi USING (gene_id) GROUP BY ALL""").fetchnumpy()
S = np.zeros((P, G)); SS = np.zeros((P, G))
S[st["profile"], st["gi"]] = st["s"]; SS[st["profile"], st["gi"]] = st["ss"]
mean = S / np.maximum(nvec, 1)[:, None]
sd = np.sqrt(np.maximum(SS / np.maximum(nvec, 1)[:, None] - mean ** 2, 0))
q = lambda a: np.clip(np.round(a * SCALE), 0, 255).astype(np.uint8)
(OUT / "stats.bin").write_bytes(q(mean).tobytes() + q(sd).tobytes())

# subsampled runs per profile: round-robin over projects so that one project does not dominate
sub = {}
for (p,), g in mem.group_by("profile"):
    byproj = [list(rng.permutation(x["acc"].to_list())) for _, x in g.group_by("bioproject")]
    pick = []
    while len(pick) < min(MAX_RUNS, g.height):
        for lst in byproj:
            if lst and len(pick) < MAX_RUNS:
                pick.append(lst.pop())
    sub[int(p)] = pick
allsub = [(p, a) for p, accs in sub.items() for a in accs]
con.register("sub", pl.DataFrame({"acc": [a for _, a in allsub]}).to_arrow())
vals = con.sql("SELECT lc.acc, gi.gi, lc.x FROM lc SEMI JOIN sub USING (acc) JOIN gi USING (gene_id)").pl()
for p, accs in sub.items():
    col = {a: i for i, a in enumerate(accs)}
    v = vals.filter(pl.col("acc").is_in(accs))
    M = np.zeros((G, len(accs)), dtype=np.float32)
    M[v["gi"].to_numpy(), [col[a] for a in v["acc"]]] = v["x"].to_numpy()
    (OUT / f"runs_p{p}.bin").write_bytes(q(M).tobytes())

meta = {"scale": SCALE, "measure": "log(1 + CPM) of per-gene junction sums",
        "genes": genes, "names": [names[g] for g in genes], "loci": [loci[g] for g in genes],
        "profiles": [int(p) for p in prof["profile"]], "n": [int(x) for x in nvec],
        "runs": {str(p): accs for p, accs in sub.items()}}
json.dump(meta, open(OUT / "meta.json", "w"), separators=(",", ":"))
tot = sum(f.stat().st_size for f in OUT.iterdir())
print(f"{prod}: {G} genes x {P} profiles; {len(allsub)} subsampled runs; {tot / 1e6:.1f} MB", flush=True)
