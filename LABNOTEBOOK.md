# Loganome lab notebook

Goal: a cross-species atlas of expression, splice sites, junctions and exon usage from Logan RNA-seq contigs aligned to Ensembl genomes, for species other than human and mouse.

## Code layout

- `loganome/sra.py`: extracts per-run metadata from the Logan accession table (duckdb streaming over the zstd CSV), and classifies runs as `bulk_short_read`, `single_cell`, `other_assay`, `non_standard_selection` or `long_read`.
- `loganome/taxonomy.py`: rolls NCBI taxids up to species and tests clade membership.
- `loganome/ensembl.py`: loads the species lists for the Ensembl main release, Ensembl Genomes and Rapid Release.
- `scripts/01_extract_runs.py`: accession table → `data/logan_runs_v1.2.parquet`, with columns acc, assay, library, platform, organism, bioproject, mbases, and tissue/cell_type/dev_stage/source_name regex-extracted from `jattr`.
- `scripts/02_curate_species.py`: joins runs to taxid (`sra_taxid`, taking the row whose scientific name matches `organism`) and to contig seqstats, collapses taxids to species, picks one Ensembl genome per species and writes the outputs below.

## Data sources

- Logan public bucket `s3://logan-pub` (no credentials). Files used: `stats/logan_accessions_v1.2_SRA2025.csv.zst`, `stats/sra_taxid.csv.zst`, `stats/logan-seqstats-contigs-v1.2.parquet`; contigs are at `c/<acc>/<acc>.contigs.fa.zst`.
- Ensembl release 116 species lists (vertebrates and Ensembl Genomes, bacteria excluded), Rapid Release `species_metadata.json`, and the NCBI taxdump.

## Outputs (results/)

- `species_rnaseq_summary.tsv.gz`: every species with a transcriptomic run. Columns: run counts by category, BioProjects, tissue labels, contig Gbp, clade and Ensembl tier.
- `loganome_species.tsv`: the species that qualify (≥30 bulk short-read runs and an Ensembl genome).
- `loganome_runs.parquet` (not in git): run-level metadata for the qualifying species.

## Findings (2026-11-18)

- Logan v1.2 accession table: 38,072,291 runs. 7.74M are transcriptomic and 6.02M are bulk short-read RNA-seq; 3.69M of those are human or mouse.
- 923 species qualify: 698 have a genome in the main Ensembl release and 225 only in Rapid Release. They cover 1,251,272 runs and 51.4 Tbp of contigs (19.3 TB compressed).
- By clade: vertebrates 299, invertebrates 282, fungi 176, plants 115, protists 51.
- The top 10 species hold 48% of runs; the median species has 140 runs. 81 species draw their runs from fewer than 3 BioProjects.
- Species qualifying at other thresholds (with an Ensembl genome): 1,262 at ≥10 runs, 563 at ≥100, 116 at ≥1000.
- High-run eukaryotes with no Ensembl genome: *Gossypium hirsutum*, *Nicotiana tabacum*, *Ambystoma mexicanum*, *Camellia sinensis*, *Pimephales promelas*, *Pleurodeles waltl*.
- Genome choice prefers the genome whose production name equals the binomial. Without that rule, *Sus scrofa* got the minipig assembly and wheat got a cultivar assembly.

## Open issues

- Contig bubble-popping may remove alternative isoforms; pilot contigs against unitigs for junction recovery.
- `ka` (mean k-mer abundance) as an expression proxy needs validating against read-based quantification.
- Tissue labels are free text and need ontology mapping.
