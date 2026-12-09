"""Assemble the genome-browser release files for one species from the coverage tasks.

usage: browser_assemble.py <prod>
Output in data/v1/browser_release/<prod>/:
  coverage/p<profile>.bw       per-profile mean coverage (bigWig)
  junctions/p<profile>.bed.gz  per-profile junctions (igv.js splice-junction BED, bgzip + .tbi)
  genes.gtf.gz(.tbi)           Ensembl gene models; genes.json gene name/id -> locus for search
  genome.2bit, chrom.sizes     reference for igv.js
  manifest.json                profiles and file names
Units of coverage and junction depth: per 10^10 aligned abundance-weighted bases of the profile's runs
(roughly the depth expected in a 10-Gbase library).
"""
import gzip
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import polars as pl

from loganome import aggregate as A
from loganome import browser as B
from loganome import junction_qc as J

prod = sys.argv[1]
D = Path("data/v1")
BR = D / "browser" / prod
OUT = D / "browser_release" / prod
SCALE, J_MIN = 10.0, 0.5   # units per 10^10 bases; minimum junction depth shown
COV_MIN = 0.2              # coverage threshold per 10^9 bases applied here (tasks used 0.05): keeps ~99.5% of coverage mass
HTS = "module load HTSlib/1.21 >/dev/null 2>&1; "
KENT = "module load Kent_tools/461-GCC-12.2.0 >/dev/null 2>&1; "
for d in ["coverage", "junctions"]:
    (OUT / d).mkdir(parents=True, exist_ok=True)


def sh(cmd):
    subprocess.run(["bash", "-lc", cmd], check=True)


import figwig  # noqa: E402

prof = pl.read_parquet(BR / "profiles.parquet").sort("profile")
fai = pl.read_csv(D / "ref" / prod / "genome.fa.fai", separator="\t", has_header=False,
                  new_columns=["chrom", "len", "a", "b", "c"], schema_overrides={"chrom": pl.Utf8})
sizes = dict(fai.select("chrom", "len").iter_rows())
# .tbi indexes cannot address positions beyond 2^29 (e.g. opossum chromosomes); use CSI there (igv.js reads both)
IDX = ".csi" if max(sizes.values()) >= 2 ** 29 else ".tbi"
TABIX = "tabix -C" if IDX == ".csi" else "tabix"
order = {c: i for i, c in enumerate(fai["chrom"])}

# ---- coverage bigWigs
done = {int(f.stem[1:]) for f in (OUT / "coverage").glob("p*.bw")}
todo = set(prof["profile"].to_list()) - done
cov = pl.concat([pl.read_parquet(p) for p in sorted((BR / "cov").glob("task_*.parquet")) if "tmp" not in p.name]) \
        .filter((pl.col("val") >= COV_MIN) & pl.col("profile").is_in(list(todo))) if todo else pl.DataFrame(
        schema={"profile": pl.Int32, "chrom": pl.Utf8, "start": pl.Int64, "end": pl.Int64, "val": pl.Float32})
cov = cov.with_columns(pl.col("chrom").replace_strict(order, return_dtype=pl.Int64).alias("o"), (pl.col("val") * SCALE).alias("val"))
for (p,), g in cov.sort("profile", "o", "start").group_by("profile", maintain_order=True):
    figwig.write_bigwig(str(OUT / "coverage" / f"p{p}.bw"), sizes, g["chrom"].to_list(), g["start"].to_numpy(),
                        g["val"].to_numpy().astype(np.float32), ends=g["end"].to_numpy(), zooms=6, level=9, n_jobs=4)
print(f"{prod}: {cov['profile'].n_unique()} bigWigs written ({len(done)} already present)", flush=True)
del cov

# ---- junctions per profile
exons = pl.read_parquet(D / "ref" / prod / "exons.parquet")
intr = J.annotated_introns(exons)
pc = J.annotated_introns(exons.filter(pl.col("gene_biotype") == "protein_coding"))
max_len = int(pc.select((pl.col("end") - pl.col("start")).quantile(0.99)).item())
mem = pl.read_parquet(BR / "members.parquet").filter(~pl.col("outlier") & pl.col("profile").is_not_null()).select("acc", "profile")
norm = prof.select("profile", (pl.col("kabp_aligned") / 1e9 / SCALE).alias("norm"))
con = A.connect(Path(f"/scratch/{Path.home().name}_loganome_gba/{prod}"), threads=8, memory="100GB")
con.register("nrm", norm.to_arrow())
files = sorted(str(p) for p in (D / "out" / prod).glob("b*/junctions.parquet"))
# profiles in batches of about 8,000 runs: one query over all runs of large species (rat) exhausted memory
sizes_p = mem.group_by("profile").len().sort("profile")
batches, cur, n = [], [], 0
for pid, k in sizes_p.iter_rows():
    if cur and n + k > 8000:
        batches.append(cur); cur, n = [], 0
    cur.append(pid); n += k
batches.append(cur)
parts = []
for b in batches:
    con.register("mem", mem.filter(pl.col("profile").is_in(b)).to_arrow())
    parts.append(pl.from_arrow(con.execute(f"""
        SELECT m.profile, j.chrom, j.start, j."end", sum(j.w) / any_value(n.norm) AS depth, count(*) AS n_runs
        FROM read_parquet({files}) j JOIN mem m USING (acc) JOIN nrm n USING (profile)
        GROUP BY ALL HAVING sum(j.w) / any_value(n.norm) >= {J_MIN}""").to_arrow_table()))
jx = pl.concat(parts)
jx = jx.join(intr.with_columns(pl.lit(True).alias("annotated")), on=["chrom", "start", "end"], how="left") \
       .with_columns(pl.col("annotated").fill_null(False))
jx = jx.filter(pl.col("annotated") | ((pl.col("n_runs") >= 2) & (pl.col("end") - pl.col("start") <= max_len)))
uj = B.junction_motifs(jx.select("chrom", "start", "end").unique(), str(D / "ref" / prod / "genome.fa"))
jx = jx.join(uj, on=["chrom", "start", "end"]).filter(pl.col("annotated") | (pl.col("motif") != "non-canonical"))
jx = jx.with_columns(pl.col("chrom").replace_strict(order, return_dtype=pl.Int64).alias("o")).sort("profile", "o", "start", "end")
for (p,), g in jx.group_by("profile", maintain_order=True):
    path = OUT / "junctions" / f"p{p}.bed"
    with open(path, "w") as f:
        for c, s, e, dp, nr, an, st, mo in g.select("chrom", "start", "end", "depth", "n_runs", "annotated", "strand", "motif").iter_rows():
            d = max(1, int(round(dp)))
            f.write(f"{c}\t{s}\t{e}\t{B.junction_bed_name(mo, d, nr, an)}\t{d}\t{st}\n")
    sh(f"{HTS} bgzip -f -l 9 {path} && {TABIX} -f -p bed {path}.gz")
print(f"{prod}: junctions for {jx['profile'].n_unique()} profiles, {jx.height} rows", flush=True)

# ---- genes, search index, reference
gtf = D / "ref" / prod / "genes.gtf.gz"
sh(f"{HTS} zcat {gtf} | grep -v '^#' | awk -F'\\t' '$3==\"gene\"||$3==\"transcript\"||$3==\"exon\"||$3==\"CDS\"||$3==\"UTR\"||$3==\"five_prime_utr\"||$3==\"three_prime_utr\"' "
   f"| sort -t$'\\t' -k1,1 -k4,4n | bgzip -l 9 > {OUT}/genes.gtf.gz && {TABIX} -f -p gff {OUT}/genes.gtf.gz")
genes = {}
with gzip.open(gtf, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        x = line.split("\t")
        if x[2] != "gene":
            continue
        att = dict(kv.strip().split(" ", 1) for kv in x[8].strip().rstrip(";").split(";") if kv.strip())
        gid, gname = att["gene_id"].strip('"'), att.get("gene_name", "").strip('"')
        locus = f"{x[0]}:{int(x[3])}-{int(x[4])}"
        genes[gid] = locus
        if gname:
            genes.setdefault(gname.upper(), locus)
json.dump(genes, open(OUT / "genes.json", "w"), separators=(",", ":"))
if not (OUT / "genome.2bit").exists():
    sh(f"{KENT} faToTwoBit {D}/ref/{prod}/genome.fa {OUT}/genome.2bit")
fai.select("chrom", "len").write_csv(OUT / "chrom.sizes", separator="\t", include_header=False)

default = next((genes[g] for g in ["ACTB", "GAPDH", "EEF1A1", "ACTB1", "actb1", "ACTBA"] if g.upper() in genes), next(iter(genes.values())))
c, r = default.split(":")
s, e = map(int, r.split("-"))
pad = max(2000, (e - s) // 5)
have_cov = {int(p.stem[1:]) for p in (OUT / "coverage").glob("p*.bw")}
have_j = {int(p.name.split(".")[0][1:]) for p in (OUT / "junctions").glob("p*.bed.gz")}
manifest = {"prod": prod, "default_locus": f"{c}:{max(1, s - pad)}-{e + pad}", "units": "per 1e10 aligned bases", "index_ext": IDX,
            "profiles": [{"id": r["profile"], "name": r["name"], "tissue_group": r["tissue_group"], "sample_class": r["sample_class"],
                          "n_runs": r["n_runs"], "n_projects": r["n_projects"], "n_outliers": r["n_outliers"],
                          "coverage": f"coverage/p{r['profile']}.bw" if r["profile"] in have_cov else None,
                          "junctions": f"junctions/p{r['profile']}.bed.gz" if r["profile"] in have_j else None}
                         for r in prof.iter_rows(named=True)]}
json.dump(manifest, open(OUT / "manifest.json", "w"), indent=1)
tot = sum(f.stat().st_size for f in OUT.rglob("*") if f.is_file())
print(f"{prod}: release {tot / 1e9:.2f} GB", flush=True)
