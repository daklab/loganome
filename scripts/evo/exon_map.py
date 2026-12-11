"""Orthologous internal coding exons between human and one species (input to the splicing comparisons).

For each human gene with a single-copy ortholog, the canonical proteins are aligned and human internal CDS exons are matched
to species exons whose amino-acid boundaries align within 3 residues (loganome.evo.map_exons). Each matched exon is
recorded with its flanking canonical exons, which define its inclusion and skipping junctions:
  inc1 = (upstream exon end, exon start), inc2 = (exon end, downstream exon start), skip = (upstream end, downstream start)
in 0-based [start, end) intron coordinates of the species genome (strand-independent: start < end).
usage: exon_map.py <prod>   (homo_sapiens writes the human exon table)
Output: data/evo/exon_map/<prod>.parquet; data/evo/exon_map/<prod>.introns.parquet (intron position conservation per gene pair)
"""
import json
import pickle
import sys
from pathlib import Path

import polars as pl

from loganome import evo

prod = sys.argv[1]
D = Path("data/evo")
OUT = D / "exon_map"
OUT.mkdir(parents=True, exist_ok=True)


def canon(sp):
    cache = OUT / f"{sp}.canonical.pkl"
    if cache.exists():
        return pickle.load(open(cache, "rb"))
    ref = Path("data/v1/ref") / sp
    c = evo.canonical_cds(ref / "genes.gtf.gz", ref / "genome.fa")
    pickle.dump(c, open(cache, "wb"))
    return c


def junctions(c, k):
    """inclusion and skipping introns of CDS exon k (transcript order) as (start, end) genomic, start < end."""
    up, ex, dn = c["exons"][k - 1], c["exons"][k], c["exons"][k + 1]
    if c["strand"] == "+":
        return (up[1], ex[0]), (ex[1], dn[0]), (up[1], dn[0])
    return (ex[1], up[0]), (dn[1], ex[0]), (dn[1], up[0])


H = canon("homo_sapiens")
if prod == "homo_sapiens":
    rows = []
    for g, c in H.items():
        for k in range(1, len(c["cds"]) - 1):
            i1, i2, sk = junctions(c, k)
            s, e = c["exons"][k]
            rows.append((g, k, c["chrom"], c["strand"], s, e, e - s, i1[0], i1[1], i2[0], i2[1], sk[0], sk[1]))
    pl.DataFrame(rows, orient="row", schema=["human_gene", "human_exon", "chrom", "strand", "start", "end", "length",
                                             "inc1_s", "inc1_e", "inc2_s", "inc2_e", "skip_s", "skip_e"]).write_parquet(OUT / "homo_sapiens.parquet")
    print("human internal coding exons:", len(rows))
    sys.exit()

S = canon(prod)
orth = pl.read_parquet(D / "orthologs.parquet").filter((pl.col("species") == prod) & (pl.col("n_copies") == 1))
rows, intr = [], []
for hg, sg in orth.select("human_gene", "gene").iter_rows():
    if hg not in H or sg not in S:
        continue
    pairs, cons, tested = evo.map_exons(H[hg], S[sg])
    intr.append((hg, sg, cons, tested))
    c = S[sg]
    for kh, ks in pairs:
        i1, i2, sk = junctions(c, ks)
        s, e = c["exons"][ks]
        rows.append((hg, kh, sg, ks, c["chrom"], c["strand"], s, e, e - s, i1[0], i1[1], i2[0], i2[1], sk[0], sk[1]))
df = pl.DataFrame(rows, orient="row", schema={"human_gene": pl.Utf8, "human_exon": pl.Int64, "gene": pl.Utf8, "exon": pl.Int64, "chrom": pl.Utf8,
                                              "strand": pl.Utf8, "start": pl.Int64, "end": pl.Int64, "length": pl.Int64, "inc1_s": pl.Int64,
                                              "inc1_e": pl.Int64, "inc2_s": pl.Int64, "inc2_e": pl.Int64, "skip_s": pl.Int64, "skip_e": pl.Int64})
df.write_parquet(OUT / f"{prod}.parquet")
I = pl.DataFrame(intr, orient="row", schema={"human_gene": pl.Utf8, "gene": pl.Utf8, "conserved": pl.Int64, "tested": pl.Int64})
I.write_parquet(OUT / f"{prod}.introns.parquet")
print(prod, f"{I.height} gene pairs aligned; {df.height} orthologous internal exons; intron positions conserved "
      f"{(I['conserved'].sum() or 0) / max(I['tested'].sum() or 0, 1):.3f}", flush=True)
