"""Loganome v1 selection: vertebrate species with >= 1000 bulk runs, all runs, plus Ensembl FASTA/GTF URLs."""
import re
import urllib.request

import polars as pl

MIN_RUNS = 1000
# rhesus macaque projects with ~40 Gbases per run (10-20x typical bulk; possibly plate-based single cell),
# 48 TB of unitigs; excluded from v1 (2026-11-20)
EXCLUDE_BIOPROJECTS = ["PRJNA672212", "PRJNA1088112", "PRJNA640430", "PRJNA1031133"]
EV = "https://ftp.ensembl.org/pub/release-116"
RR = "https://ftp.ensembl.org/pub/rapid-release/species"


def listing(url):
    with urllib.request.urlopen(url, timeout=60) as f:
        return re.findall(r'href="([^"?/][^"]*)"', f.read().decode())


sp = pl.read_csv("results/loganome_species.tsv", separator="\t").filter(
    (pl.col("clade") == "vertebrate") & (pl.col("n_bulk") >= MIN_RUNS))
rows = []
for r in sp.iter_rows(named=True):
    prod, fa, gtf = r["ensembl_production_name"], None, None
    if r["ensembl_tier"] == "main":
        files = listing(f"{EV}/fasta/{prod}/dna/")
        pick = [f for f in files if f.endswith("dna.primary_assembly.fa.gz")] or \
               [f for f in files if f.endswith("dna.toplevel.fa.gz")]
        fa = f"{EV}/fasta/{prod}/dna/{pick[0]}" if pick else None
        g = [f for f in listing(f"{EV}/gtf/{prod}/") if re.search(r"\.\d+\.gtf\.gz$", f) and ".chr." not in f
             and "abinitio" not in f]
        gtf = f"{EV}/gtf/{prod}/{g[0]}" if g else None
    else:  # Rapid Release: species/<Genus_species>/<GCA>/<source>/{genome,geneset/<date>}/
        base = f"{RR}/{r['ensembl_name'].replace(' ', '_')}/{r['assembly_accession']}/"
        src = listing(base)[0].rstrip("/")
        gfiles = listing(f"{base}{src}/genome/")
        fa = f"{base}{src}/genome/" + next(f for f in gfiles if f.endswith("softmasked.fa.gz"))
        date = sorted(listing(f"{base}{src}/geneset/"))[-1].rstrip("/")
        gtf = f"{base}{src}/geneset/{date}/" + next(f for f in listing(f"{base}{src}/geneset/{date}/")
                                                   if f.endswith("genes.gtf.gz"))
    rows.append({"species_taxid": r["species_taxid"], "fasta_url": fa, "gtf_url": gtf})
    print(r["species_name"], fa, gtf, flush=True)
sp = sp.join(pl.DataFrame(rows), on="species_taxid")
sp.write_csv("results/loganome_v1_species.tsv", separator="\t")
runs = pl.read_parquet("results/loganome_runs.parquet").join(sp.select("species_taxid"), on="species_taxid") \
    .filter(~pl.col("bioproject").is_in(EXCLUDE_BIOPROJECTS).fill_null(False))  # keep runs with no BioProject
runs.write_parquet("results/loganome_v1_runs.parquet")
print(sp.height, "species,", runs.height, "runs")
