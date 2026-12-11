"""Human-anchored orthologs for the 38 Loganome species plus mouse, and duplicate gene pairs.

Outputs in data/evo/:
  orthologs.parquet    human_gene, species, gene, type (Compara homology type, or 'via_<relative>' for species mapped
                       by MMseqs2 best hits to a Compara relative), n_copies (genes of that species for the human gene)
  paralog_pairs.parquet species, gene_a, gene_b, event, anchor
     teleost_3R    fish gene pairs that are the only two co-orthologs of one human gene (teleost genome duplication proxy)
     salmonid_4R / carp_4R   salmon, trout or carp pairs that are the only two co-orthologs of one zebrafish gene
     xenopus_LS    X. laevis genes with best hits to one X. tropicalis gene, one on an L and one on an S chromosome
"""
from pathlib import Path

import polars as pl

from loganome import evo

D = Path("data/evo")
species = Path("data/v1/species_list.txt").read_text().split()
# Compara's duck is a different assembly from ours, so duck is mapped by best hits like the Rapid Release species
via = {"xenopus_laevis_gca017654675v1": "xenopus_tropicalis", "bubalus_bubalis": "bos_taurus",
       "micropterus_salmoides_gca022435785v1": "oreochromis_niloticus", "anas_platyrhynchos": "gallus_gallus"}
compara_species = [s for s in species if s not in via] + ["mus_musculus"]

h = evo.read_compara(D / "compara" / "homo_sapiens.homologies.tsv.gz", compara_species)
orth = h.filter(pl.col("type").str.starts_with("ortholog")).select(
    pl.col("gene").alias("human_gene"), pl.col("other_species").alias("species"), pl.col("other_gene").alias("gene"), "type")
# mouse is not in the human file's default collection; take mouse-human orthologs from the mouse file
mm = evo.read_compara(D / "compara" / "mus_musculus.homologies.tsv.gz", ["homo_sapiens"]).filter(pl.col("type").str.starts_with("ortholog"))
orth = pl.concat([orth.filter(pl.col("species") != "mus_musculus"),
                  mm.select(pl.col("other_gene").alias("human_gene"), pl.lit("mus_musculus").alias("species"), "gene", "type")])

# best-hit species: proteins -> relative's genes -> relative's human orthologs
tmp = Path(f"/scratch/{Path.home().name}_loganome_orth")
pep = D / "pep"
fa = {}
chroms = {}
for sp in set(via) | set(via.values()):
    out = tmp / f"{sp}.fa"
    tmp.mkdir(parents=True, exist_ok=True)
    chroms[sp] = evo.longest_proteins(pep / f"{sp}.pep.fa.gz", out)
    fa[sp] = str(out)
hits = {}
rows = []
for sp, rel in via.items():
    bh = evo.best_hits(fa[sp], fa[rel], tmp / f"{sp}_vs_{rel}", threads=16)
    hits[sp] = bh
    m = bh.select(pl.col("query").alias("gene"), pl.col("target").alias("rel_gene")) \
          .join(orth.filter(pl.col("species") == rel).select("human_gene", pl.col("gene").alias("rel_gene")), on="rel_gene")
    rows.append(m.select("human_gene", pl.lit(sp).alias("species"), "gene", pl.lit(f"via_{rel}").alias("type")))
orth = pl.concat([orth] + rows).unique()
orth = orth.with_columns(pl.len().over("human_gene", "species").alias("n_copies"))
orth.write_parquet(D / "orthologs.parquet")
print(orth.group_by("species").agg(pl.col("human_gene").n_unique().alias("human_genes"),
                                   (pl.col("n_copies") == 1).sum().alias("single_copy")).sort("species"))

# duplicate pairs
pairs = []
fish = ["danio_rerio", "oryzias_latipes", "oreochromis_niloticus", "gasterosteus_aculeatus", "nothobranchius_furzeri",
        "dicentrarchus_labrax", "micropterus_salmoides_gca022435785v1", "cyprinus_carpio_carpio", "salmo_salar", "oncorhynchus_mykiss"]
z = evo.read_compara(D / "compara" / "danio_rerio.homologies.tsv.gz", ["salmo_salar", "oncorhynchus_mykiss", "cyprinus_carpio_carpio"])
z = z.filter(pl.col("type").str.starts_with("ortholog")).with_columns(pl.len().over("gene", "other_species").alias("n"))
zf = {}  # 4R-species gene -> zebrafish orthologs
for zg, og in z.select("gene", "other_gene").iter_rows():
    zf.setdefault(og, set()).add(zg)
two = orth.filter(pl.col("species").is_in(fish) & (pl.col("n_copies") == 2)).sort("gene")
for (sp, hg), g in two.group_by("species", "human_gene"):
    a, b = g["gene"].to_list()
    if sp in ("salmo_salar", "oncorhynchus_mykiss", "cyprinus_carpio_carpio"):
        # a 3R pair maps to two different zebrafish genes (the zebrafish 3R ohnologs); two copies of one zebrafish gene are 4R
        if not zf.get(a) or not zf.get(b) or zf[a] & zf[b]:
            continue
    pairs.append((sp, a, b, "teleost_3R", hg))
for (sp, zg), g in z.filter(pl.col("n") == 2).group_by("other_species", "gene"):
    a, b = sorted(g["other_gene"].to_list())
    pairs.append((sp, a, b, "carp_4R" if sp.startswith("cyprinus") else "salmonid_4R", zg))
xl = hits["xenopus_laevis_gca017654675v1"].join(chroms["xenopus_laevis_gca017654675v1"].rename({"gene": "query"}), on="query")
xl = xl.with_columns(pl.col("chrom").str.extract(r"([LS])$", 1).alias("sub")).drop_nulls("sub")
for tg, g in xl.group_by("target"):
    if g.height == 2 and set(g["sub"]) == {"L", "S"}:
        a, b = g.sort("sub")["query"].to_list()
        pairs.append(("xenopus_laevis_gca017654675v1", a, b, "xenopus_LS", tg[0]))
P = pl.DataFrame(pairs, orient="row", schema=["species", "gene_a", "gene_b", "event", "anchor"])
P = P.with_columns((pl.col("event") == "teleost_3R").alias("_o")).sort("_o").unique(["species", "gene_a", "gene_b"], keep="first", maintain_order=True).drop("_o")
P.write_parquet(D / "paralog_pairs.parquet")
print(P.group_by("species", "event").len().sort("species", "event"))
