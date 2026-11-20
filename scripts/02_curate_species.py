"""Curate non-human, non-mouse RNA-seq species from Logan with an Ensembl genome.

Inputs: data/logan_runs_v1.2.parquet (01_extract_runs.py), Logan sra_taxid + contig seqstats,
NCBI taxdump, Ensembl species lists. Outputs in results/.
"""
from pathlib import Path

import duckdb
import polars as pl

from loganome import ensembl, taxonomy
from loganome.sra import classify_sql

D = Path("data")
R = Path("results")
R.mkdir(exist_ok=True)
MIN_RUNS = 30
EXCLUDE_SPECIES = {9606: "Homo sapiens", 10090: "Mus musculus"}
# species whose Ensembl reference is not picked by the name rules (dog ROS_Cfam_1.0; carp Cypcar_WagV4.0)
PREFERRED_GENOME = {9612: "canis_lupus_familiaris", 7962: "cyprinus_carpio_carpio"}
CLADES = [(7742, "vertebrate"), (33208, "invertebrate"), (33090, "plant"), (4751, "fungus"),
          (2, "bacterium"), (2157, "archaeon"), (10239, "virus")]

con = duckdb.connect()
con.execute("SET threads=8")

# 1. transcriptomic runs + category
con.execute(f"""
  CREATE TABLE runs AS
  SELECT *, {classify_sql()} AS category
  FROM '{D}/logan_runs_v1.2.parquet'
  WHERE librarysource IN ('TRANSCRIPTOMIC', 'TRANSCRIPTOMIC SINGLE CELL')
""")
n_all = con.execute(f"SELECT count(*) FROM '{D}/logan_runs_v1.2.parquet'").fetchone()[0]
print(f"all Logan runs in accession table: {n_all:,}")

# 2. taxid per run (sra_taxid has repeated rows; keep the one naming the run's organism)
con.execute(f"""
  CREATE TABLE tx AS
  SELECT acc, CASE WHEN count(DISTINCT tax_id) <= 2 THEN min(tax_id) END AS tax_id,
         count(DISTINCT tax_id) AS n_taxid
  FROM read_csv('{D}/logan_stats/sra_taxid.csv.zst')
  WHERE acc IN (SELECT acc FROM runs) AND organism = scientific_name
  GROUP BY acc
""")
print(con.sql("SELECT n_taxid, count(*) FROM tx GROUP BY 1 ORDER BY 1"))

# 3. contig stats
con.execute(f"""
  CREATE TABLE runs2 AS
  SELECT r.*, tx.tax_id, s.seqstats_contigs_nbseq AS contigs_n, s.seqstats_contigs_sumlen AS contigs_bp,
         s.seqstats_contigs_n50 AS contigs_n50
  FROM runs r
  LEFT JOIN tx USING (acc)
  LEFT JOIN '{D}/logan_stats/logan-seqstats-contigs-v1.2.parquet' s ON s.accession = r.acc
""")
runs = con.sql("SELECT * FROM runs2").pl()
print(runs.group_by("category").agg(
    pl.len().alias("n"), pl.col("tax_id").is_null().sum().alias("no_taxid"),
    pl.col("contigs_bp").is_null().sum().alias("no_contig_stats")).sort("n", descending=True))

# 4. roll taxids up to species; clade
nodes = taxonomy.load_nodes(D / "ncbi_taxonomy")
names = taxonomy.load_scientific_names(D / "ncbi_taxonomy")
ens_main = ensembl.load_species(D / "ensembl")
ens_rr = ensembl.load_rapid_release(D / "ensembl")
all_tax = set(runs["tax_id"].drop_nulls().to_list()) | set(ens_main["taxonomy_id"].to_list()) \
    | set(ens_rr["taxonomy_id"].to_list())
sp = taxonomy.species_map(nodes, all_tax)
clade_of = {}
for anc, label in CLADES:
    for t, hit in taxonomy.lineage_has(nodes, set(v for v in sp.values() if v), anc).items():
        if hit and t not in clade_of:
            clade_of[t] = label

def add_species(df, col):
    return df.with_columns(
        pl.col(col).replace_strict(sp, default=None, return_dtype=pl.Int64).alias("species_taxid"))

runs = add_species(runs, "tax_id")

# 5. one Ensembl genome per species: main release preferred (vertebrates first), else Rapid Release
div_rank = {"EnsemblVertebrates": 0, "EnsemblPlants": 1, "EnsemblMetazoa": 1, "EnsemblFungi": 1,
            "EnsemblProtists": 1, "RapidRelease": 2}
ens = add_species(pl.concat([ens_main, ens_rr]), "taxonomy_id").drop_nulls("species_taxid")
ens = (ens.with_columns(
            pl.col("division").replace_strict(div_rank).alias("_r"),
            # reference genome = production name equal to the binomial (sus_scrofa, not sus_scrofa_*)
            (pl.col("species") != pl.col("species_taxid").replace_strict(names, default="")
               .str.to_lowercase().str.replace_all(" ", "_")).alias("_noncanon"),
            (pl.col("taxonomy_id") != pl.col("species_taxid")).alias("_strain"),
            (pl.col("species") != pl.col("species_taxid").replace_strict(PREFERRED_GENOME, default="")
             ).alias("_notpreferred"))
       .sort("_r", "_notpreferred", "_noncanon", "_strain")
       .group_by("species_taxid", maintain_order=True)
       .agg(pl.col("division").first(), pl.col("name").first().alias("ensembl_name"),
            pl.col("species").first().alias("ensembl_production_name"),
            pl.col("assembly").first(), pl.col("assembly_accession").first(),
            pl.col("genebuild").first(), pl.len().alias("n_ensembl_genomes"),
            (pl.col("_r") < 2).any().alias("in_main_release")))

# 6. per-species summary over runs with contigs and a species-level taxid
ok = runs.filter(pl.col("species_taxid").is_not_null() & (pl.col("contigs_bp") > 0)
                 & ~pl.col("species_taxid").is_in(list(EXCLUDE_SPECIES)))
tissue = pl.coalesce(pl.col("tissue"), pl.col("cell_type"), pl.col("source_name")).str.to_lowercase()
summ = (ok.group_by("species_taxid").agg(
            (pl.col("category") == "bulk_short_read").sum().alias("n_bulk"),
            (pl.col("category") == "single_cell").sum().alias("n_single_cell"),
            pl.col("category").is_in(["long_read", "other_assay", "non_standard_selection"]).sum()
              .alias("n_other"),
            pl.col("bioproject").filter(pl.col("category") == "bulk_short_read").n_unique()
              .alias("n_bioprojects_bulk"),
            tissue.filter(pl.col("category") == "bulk_short_read").drop_nulls().n_unique()
              .alias("n_tissue_labels_bulk"),
            (pl.col("contigs_bp").filter(pl.col("category") == "bulk_short_read").sum() / 1e9)
              .alias("contig_gbp_bulk"),
            pl.col("mbases").filter(pl.col("category") == "bulk_short_read").median()
              .alias("median_mbases_bulk"))
        .with_columns(
            pl.col("species_taxid").replace_strict(names, default=None, return_dtype=pl.Utf8)
              .alias("species_name"),
            pl.col("species_taxid").replace_strict(clade_of, default="protist/other",
                                                   return_dtype=pl.Utf8).alias("clade"))
        .join(ens, on="species_taxid", how="left")
        .with_columns(pl.when(pl.col("in_main_release")).then(pl.lit("main"))
                      .when(pl.col("division").is_not_null()).then(pl.lit("rapid_release"))
                      .otherwise(pl.lit("none")).alias("ensembl_tier"))
        .sort("n_bulk", descending=True))
summ.write_csv(R / "species_rnaseq_summary.tsv.gz", separator="\t", compression="gzip")

loganome = summ.filter((pl.col("n_bulk") >= MIN_RUNS) & (pl.col("ensembl_tier") != "none"))
loganome.write_csv(R / "loganome_species.tsv", separator="\t")
(ok.filter(pl.col("species_taxid").is_in(loganome["species_taxid"].to_list())
           & (pl.col("category") == "bulk_short_read"))
   .write_parquet(R / "loganome_runs.parquet"))

# 7. headline numbers
print("excluded human/mouse bulk runs:",
      runs.filter(pl.col("species_taxid").is_in(list(EXCLUDE_SPECIES))
                  & (pl.col("category") == "bulk_short_read")).height)
print("species with any transcriptomic run:", summ.height)
for thr in (1, 10, 30, 100, 1000):
    s = summ.filter(pl.col("n_bulk") >= thr)
    print(f">= {thr} bulk runs: {s.height} species; with Ensembl main {s.filter(pl.col('ensembl_tier')=='main').height}, "
          f"rapid-only {s.filter(pl.col('ensembl_tier')=='rapid_release').height}")
print(loganome.group_by("clade", "ensembl_tier").agg(
    pl.len().alias("species"), pl.col("n_bulk").sum().alias("runs"),
    pl.col("contig_gbp_bulk").sum().alias("contig_gbp")).sort("clade", "ensembl_tier"))
with pl.Config(tbl_rows=40, tbl_cols=12, fmt_str_lengths=30):
    print(loganome.select("species_name", "clade", "n_bulk", "n_bioprojects_bulk", "n_tissue_labels_bulk",
                          "contig_gbp_bulk", "n_single_cell", "ensembl_tier", "division").head(40))
