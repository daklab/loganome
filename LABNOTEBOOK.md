# Loganome lab notebook

Goal: a cross-species atlas of expression, splice sites, junctions and exon usage from Logan RNA-seq contigs aligned to Ensembl genomes, for species other than human and mouse.

## Code layout

- `loganome/sra.py`: extracts per-run metadata from the Logan accession table (duckdb streaming over the zstd CSV), and classifies runs as `bulk_short_read`, `single_cell`, `other_assay`, `non_standard_selection` or `long_read`.
- `loganome/taxonomy.py`: rolls NCBI taxids up to species and tests clade membership.
- `loganome/ensembl.py`: loads the species lists for the Ensembl main release, Ensembl Genomes and Rapid Release.
- `scripts/01_extract_runs.py`: accession table → `data/logan_runs_v1.2.parquet`, with columns acc, assay, library, platform, organism, bioproject, mbases, and tissue/cell_type/dev_stage/source_name regex-extracted from `jattr`.
- `loganome/annotation.py`: turns a GTF into a transcript BED12 (for minimap2 `--junc-bed`), annotated introns and collapsed exons per gene.
- `loganome/pilot.py`: parses Logan alignments into junctions and aligned blocks, each weighted by `ka`. Computes junction recall/precision against STAR `SJ.out.tab`, cassette-exon recovery and gene-level expression agreement.
- `scripts/pilot/`: `build_ref.sh` (Ensembl FASTA/GTF, STAR and minimap2 indices), `run_sample.sh` (Logan contigs and unitigs aligned with minimap2 `splice:hq`, reads with STAR), `align_short.sh` (STAR for Logan sequences under 100 bp), `analyze.py` (metrics).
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

## Pilot: contigs vs unitigs vs raw reads (2026-11-19)

Setup: 8 runs (4 *D. melanogaster* BDGP6.54, 4 zebrafish GRCz11; Ensembl 116 GTFs), all bulk paired-end poly-A at 2–5 Gbp. Logan sequences ≥100 bp were aligned with minimap2 `splice:hq --junc-bed`, and shorter ones with STAR as single-end reads. Raw reads were aligned with STAR. Only primary alignments with MAPQ ≥ 5 count.

Medians over the 8 runs (contigs / unitigs):
- Sequences per run: 140k / 3.8M. Under 100 bp: 45% / 96%. minimap2 places almost no sequence under 100 bp, so the STAR pass is required.
- Read junctions recovered: 3–9 reads 56% / 94%; 10–99 reads 88% / 99%; ≥100 reads 90% / 99%.
- Logan junctions with read support: 98% / 89%, or 98% / 95% when restricted to weight ≥ 5.
- Cassette exons from reads (PSI 0.1–0.9, ≥10 reads) with skipping and both inclusion junctions found: 14% (range 8–28%) / 95% (range 80–97%). Bubble popping in contig construction removes minor splice forms.
- PSI Spearman vs reads, where both forms are found: 0.89 / 0.93.
- Gene TPM Spearman vs reads (genes with ≥10 reads): 0.93 / 0.96. Genes at TPM ≥ 10 detected: 99% / >99.9%.
- Minimum per-sequence `ka` is 1.0 in every run, so Logan keeps some k-mers seen once.
- SRR10606778 (rRNA-heavy, 56% multi-mapping reads) aligns poorly in all three inputs.
- Cost for the 923 Loganome species: unitigs total 230 TB compressed and 386 Tbp (contigs 19.3 TB and 51 Tbp). Alignment takes about 1 min per run on 16 cores.

Decision: use unitigs for splicing features. Contigs suffice for expression.

## Pilot 2: annotation-free alignment and training features (2026-11-19)

Annotation-free run: reads aligned with STAR and no GTF; Logan sequences ≥100 bp with minimap2 without `--junc-bed`, shorter ones with the no-GTF STAR index. Medians over 8 runs (contigs / unitigs):
- Read junctions recovered (≥10 reads): 89% / 99%. Of those, annotated: 91% / 99%; unannotated: 34% / 83% (unitig range 38–92%; the low value is the rRNA-heavy run). The median run has ~900 unannotated and ~26k annotated junctions with ≥10 reads.
- Cassette exons with both forms found: 14% / 94%. PSI Spearman: 0.90 / 0.95.
- Conclusion: the GTF barely changes unitig results, so the pilot numbers are not inflated by annotation.

Features from unitigs vs the same features from reads (annotated alignments; code in `loganome/features.py`, `scripts/pilot/features_run.py`), medians over 8 runs:
- Coverage, computed as `ka`-weighted coverage (unstranded) against unique-read coverage. Per-gene shape correlation over 32 bp bins of log1p coverage (genes ≥10 TPM, ≥1 kb) is 0.97. Pooled 128 bp bins give log Pearson 0.975 and Spearman 0.85; the Spearman is 0.65 in zebrafish, from low-coverage bins. 99.9% of bins with read coverage ≥5 have Logan coverage.
- Splice-site usage = J/(J+U), where U is unspliced coverage across [site−5, site+5), at sites with ≥5 junction reads and J+U ≥ 20 reads. 99% of sites are covered. Spearman is 0.81 overall (most sites have SSU near 1) and 0.84 at sites with read SSU < 0.9 (range 0.73–0.93, ~4.5k sites per run). Mean absolute error is 0.017.
- Poly(A) from A/T soft clips does not work yet. 36% of Logan sites lie within 50 bp of an annotated 3′ end, against 58% for reads. Logan recalls 43% of read sites, and only 11% of Logan sites have a nearby read site. Needs internal-priming and genomic-A filters, or should be dropped.
- Per-run intermediate (aligned blocks with `ka`, junctions, poly(A) clips; zstd parquet): median 38 MB (16–87 MB). That is 0.36× the unitig file and 2.4% of the SRA file, about 9 kB per Mbase of reads. For the vertebrate set this extrapolates to roughly 20–50 TB, against 1.11 PB of raw reads.

## Coverage figwigs and scale-down options (2026-11-19)

- figwig (`loganome/tracks.py`, `scripts/pilot/figwig_test.py`): one file per species, one track per run, written as piecewise-constant intervals of `ka`-weighted coverage. Rounding to integers shrinks files by ~35%. Integer track size is 4.8 MB per run for fly (144 Mb genome) and 11.2 MB for zebrafish (1.37 Gb). Writing took ~30–40 s per track, dominated by computing coverage over the whole genome in numpy.
- Junction tables: ~0.6 MB per run.
- Vertebrate run thresholds barely shrink the data, because runs concentrate in a few species. ≥30 runs: 299 species, 476,628 runs, 138 TB of unitigs. ≥100: 181 species, 469,956 runs, 137 TB. ≥1000: 38 species, 427,117 runs, 128 TB.
- Capping runs per species is the effective lever (≥100-run vertebrates): a cap of 500 leaves 57,136 runs, 1,000 leaves 80,839, 2,000 leaves 110,547 and 5,000 leaves 159,533.

## Loganome v1 selection (2026-11-19)

- v1 = vertebrate species with ≥1000 bulk runs, no cap: 38 species, 427,117 runs, 128 TB of unitigs. 35 species have main Ensembl 116 genomes and 3 are Rapid Release only (*Xenopus laevis*, *Bubalus bubalis*, *Micropterus salmoides*). The run list is in `results/loganome_v1_runs.parquet`; species and FASTA/GTF URLs are in `results/loganome_v1_species.tsv` (`scripts/03_select_vertebrate_v1.py`).
- Genome choice: two overrides in `02_curate_species.py` (`PREFERRED_GENOME`), dog → ROS_Cfam_1.0 and carp → Cypcar_WagV4.0. The name rules otherwise picked a Boxer-breed or dingo assembly and the Hebao red carp. Choosing by shortest production name was tried and dropped: it swapped 55 genomes, several to older assembly versions.
- figwig storage, zebrafish, integer coverage, 4 runs: 11.2 MB per track with one track per group, 9.9 MB per track with the 4 runs grouped. bigWig of the same tracks: 18.3 MB per track. zlib level 9 gives no gain. Round-trip is exact (max difference 0).
- figwig 0.3.1 bug: multi-track files written with chromosomes in name-sorted order (not FASTA index order) were unreadable ("a run's chunks do not add up to its bytes"), with no error at write time. `loganome/tracks.write_species_figwig` writes chromosome by chromosome in `chrom_sizes` order with grouped tracks. Every file should be verified with a read.

## SpliceAI2-style targets (2026-11-19)

- SpliceAI2 (Jaganathan et al. 2026; github.com/Illumina/SpliceAI2, `dataset.py`) trains on junction counts only. STAR `SJ.out.tab` counts come from an annotation-free index and are summed across all runs of a species. Junctions are kept if both ends lie in the same protein-coding gene and at least one end is annotated; genes need a maximum count ≥1000. Site usage = junction counts summed per donor or acceptor ÷ the gene's largest site count, then ^0.33. Junction usage = count ÷ the same value, then ^0.33. There are no unspliced reads or per-sample targets. Species is a one-hot input over 10 assemblies (human, chimp T2T, Panubis1.0, MFA T2T, Mmul_10, ARS-UCD2.0, ARS-UI_Ramb_v3.0, Sscrofa11.1, GRCm38, GRCr8). Unknown assemblies default to the human channel.
- `loganome/spliceai2_targets.py` reproduces these targets. Pilot, pooling 4 runs per species, reads vs unitigs (`ka`-summed junction weights): site usage r = 0.96 (fly) and 0.88 (zebrafish); junction usage r = 0.97 and 0.92. Read sites missing from unitigs are 14% (fly) and 6% (zebrafish), almost all single-read (median usage 0.2–0.5%). Only 0.15% and 0.9% of sites with usage ≥5% are missing.
- All 8 SpliceAI2 SRA species are in v1, so their targets can benchmark ours. The gene-max ≥1000 threshold needs recalibrating for `ka` units.

## v1 run, first day (2026-11-20)

- All 38 references built. Batches: alignment is annotation-free (minimap2 without a junction BED; STAR index without a GTF). Per batch the outputs are a junction table, QC and a verified integer coverage figwig (`data/v1/out/<species>/bNNNNN/`).
- Fixes after launch:
  - Some Logan unitig files name sequences by bare index, not `<acc>_<index>`. Ids are now rewritten per run. The 82 affected batches were moved aside and rerun.
  - Batches of very shallow runs (36–304 Mbases per run) had no unitigs ≥100 bp, and the empty alignment file crashed DuckDB. Empty inputs are now skipped.
- `scripts/v1/check_batches.py` validates outputs (one QC row per downloaded run) and lists tasks to rerun.
- Runtime model from 360 good batches: wall ≈ 609 s + 457 s per GB of unitigs, R² 0.74. Stage cost per GB: STAR 266 s, process 114 s, minimap2 105 s, split 49 s, download 23 s.
- Four rhesus macaque BioProjects (PRJNA672212, PRJNA1088112, PRJNA640430, PRJNA1031133; 16k runs; 2×150 bp oligo-dT; ~40 Gbases and ~2.6 GB of unitigs per run) hold 48 TB of unitigs, ~40% of v1. Their depth is 10–20× typical bulk; possibly plate-based single-cell or very deep bulk. All batches over 100 GB (229: 196 macaque, 33 others) are held (`data/v1/held_big_tasks.txt`). Running them as is risks the 24 h limit and filling node scratch.
- Projection: the batches not held are 66 TB, ~72k core-h, ~6–7.5 days at 50–60 concurrent 8-core tasks. The held batches add 60 TB, ~61k core-h, ~5–6 days.

- 2026-11-20: dropped the four deep macaque BioProjects (16,184 runs; `EXCLUDE_BIOPROJECTS` in `scripts/03_select_vertebrate_v1.py`); v1 is now 38 species and 410,606 runs. 241 pending batches (oversized, or containing excluded runs) were superseded (`data/v1/superseded_tasks.txt`). Their remaining 7,912 runs were re-split by `scripts/v1/resplit.py` into 490 batches (tasks 4290–4779) of ≤100 runs and ≤30 GB. Four oversized batches already running were left to finish.

## Manuscript draft (2026-11-27)

- `paper/loganome.tex` (+ `refs.bib`) covers the comparison of contigs, unitigs and reads: junctions, alternative splicing, expression, coverage, splice-site usage, SpliceAI2-style targets, and resources. QC and EDA sections are to be added.
- Figures: `scripts/paper/make_figures.py` writes one PDF per panel to `paper/figures/` and numbers to `paper/stats.json`. It runs in about 3 min on 4 cores. Build the PDF with latexmk.
- New observation: pooled SpliceAI2-style site usage in zebrafish is systematically lower for non-dominant sites in unitigs than in reads. Also, unitig TPM is lower than read TPM for lowly expressed genes (low-abundance k-mer loss).
- References checked against PubMed and bioRxiv (2026-11-27). AlphaGenome now cites the Nature version, Logan the current preprint author list, and Ensembl 2025 has pages and DOI. DuckDB (SIGMOD 2019) and figwig (GitHub) are not indexed there.

- 2026-12-03: files vanishing from node scratch mid-batch (21 of 39 such failures ended 03:00–03:59) came from a nightly cleanup that deletes old files from /scratch by mtime. `aws s3 cp` sets the local mtime to the S3 object date, so the downloads looked old. Downloads are now touched. Earlier fixes: download retries, a zstd integrity check (one Logan file is corrupt at source, SRR22458445), skipping garbled unitig headers (SRR11458788), and scratch-purge safety checks.

## v1 alignment complete (2026-12-06)

- All 4,857 active batches are done and validated (one QC row per downloaded run). One run is corrupt at source (SRR22458445), and 3 runs are missing from the Logan bucket.
- Per-species aggregation (`scripts/v1/aggregate_species.py`): all 38 species, 410,918 runs, 332,442 (81%) passing QC. Lowest pass rates: *M. nemestrina* 38%, *M. mulatta* 47%, *M. fascicularis* 71%, zebrafish 73%. The macaque failures are dominated by a few projects of tiny libraries (median 2–15 Mbases per run, e.g. PRJNA694992 with 14,122 dorsal root ganglion runs), likely single-cell or Patch-seq data labelled as bulk. The portal (static, `portal/`) is rebuilt with `scripts/v1/build_portal.py`.

## Tissue ontology mapping (2026-12-07)

- Labels are free text: BioSample tissue, else cell type, else source name, lower-cased. There are 9,826 distinct labels; 346,222 of 410,918 runs have one.
- `loganome/ontology.py` maps labels to UBERON (cross-species anatomy, basic edition) and the Cell Ontology. The matching runs in this order:
  - a normalized exact match to term names, then to EXACT/RELATED synonyms (names win, so "lung" is not matched to the "lungs" synonym of "pair of lungs"). Normalization drops species words and processing qualifiers such as "primary", "sorted" and "biopsy";
  - otherwise, a TF-IDF character 3–5-gram nearest neighbour, accepted at cosine ≥ 0.8;
  - curated overrides in `results/tissue_overrides.tsv` (41 labels, e.g. dlpfc, BAL, paxgene blood, iPSC, and deliberately unmapped labels such as "tumor" and "ventricle").
- Broad groups (about 50, e.g. brain, liver, blood, embryo, hematopoietic cells) are assigned from the is_a + part_of ancestor closure, using a priority list with the most specific group first. "Whole organism" applies only to terms that are an organism (multicellular organism, larva, adult), not to their parts. CL has no part_of links into UBERON in the basic edition, so overrides can set the group directly.
- A sample type comes from regex rules on the raw label: tissue, cells, organoid, stem cell-derived, cell line, or whole organism.
- Coverage (labelled runs):
  - exact match: 1,687 labels, 245,559 runs;
  - fuzzy match: 2,363 labels, 27,216 runs;
  - manual override: 41 labels, 22,887 runs;
  - unmapped: 5,735 labels, 50,560 runs.
  - Overall, 84.9% of labelled runs map to a term and 83.5% to a group. The unmapped tail is mostly genotype/treatment strings in source_name and ambiguous labels such as "cortex" (`results/tissue_unmapped_top.tsv`).
- In UMAPs, tissue groups form coherent clusters (e.g. sheep muscle, liver, rumen/abomasum → stomach, brain). This is a sanity check on both the mapping and the junction-sum expression measure.
- Outputs: `data/v1/tissue_map.parquet` (label → term, method, score, group, sample type), `data/v1/agg/<species>/runs_tissue.parquet`, `results/species_tissue_group_counts.tsv`. The portal colours UMAPs by tissue group and shows a species × group heatmap of runs passing QC.
- Prior work, not used directly: MetaSRA (human/mouse SRA → UBERON/CL/EFO), Bgee (curated cross-species UBERON annotations of a subset of RNA-seq), and ZOOMA/text2term (generic ontology mappers). LLM-assisted mapping of the unmapped tail is an option.

## Manuscript QC and EDA sections (2026-12-07)

- Run count correction: v1 is 410,921 runs, not 410,606. `03_select_vertebrate_v1.py` dropped runs with a null BioProject at the exclusion filter (polars `~is_in` returns null for null, and filter drops nulls). The batches were built before that filter, so all 410,921 were processed. The filter is fixed and `results/loganome_v1_runs.parquet` now matches the batches. Twelve null-BioProject runs that sat in superseded batches were never re-split. They are listed in `results/v1_unprocessed_runs.tsv` and not processed. The 315 runs without SRA metadata have no tissue labels or depth.
- `scripts/paper/make_atlas_figures.py` writes Fig 7 (QC) and Fig 8 (tissues) and `paper/stats_atlas.json`, in about 1 min.
- QC findings:
  - 81% of runs pass. 43% of failing runs come from 10 BioProjects, and 480 BioProjects (37,655 runs) fail entirely.
  - Median depth is 96 Mbases for failing runs and 3,643 for passing runs. Junction count vs depth has Spearman 0.91.
  - Passing runs have a median 70% of abundance aligned and 95% of junction weight annotated.
- Cross-project neighbour agreement (`aggregate.cross_project_agreement`): among a run's 30 UMAP neighbours from other BioProjects, a median 64% share its tissue group, against 13% under permutation. Observed exceeds permuted in 35 of 38 species. The exceptions are *M. nemestrina* (mostly brain), *Monodelphis*, and Chinese hamster (CHO lines labelled "ovary" or by line name; overrides for CHO labels are a to-do).
- Outputs total 0.32 TB of junction parquet and 4.65 TB of coverage figwig, about 0.8 MB and 11 MB per run.

## LLM curation of the tissue label tail (2026-12-07)

- No Anthropic API key is available on the cluster, so the curation ran as 8 Claude subagents in a Claude Code session. A version with an API call would be needed for an automated pipeline.
- Inputs went to `data/v1/llm_tissue/in_<k>.tsv`: all 8,098 labels without an exact match (unmapped or fuzzy), about 1,000 per agent, interleaved by run count. Each row gave the run count, main species, the BioSample fields of the most common run, and the fuzzy guess. Agents used `scripts/v1/onto_lookup.py`, a batch candidate search over UBERON + CL names and synonyms.
- `scripts/v1/collect_llm_tissue.py` collects the outputs:
  - checks each chunk against its input;
  - rejects IDs not in the ontologies (none were invalid);
  - harmonizes label families by majority vote. A family is the same main species with labels differing only by replicate or sample numbering, via `ontology.label_family`. Numbering is kept for macaque area codes such as F1/F2 and V1/V4. 286 labels in 130 families changed.
  - The result is `results/tissue_llm_map.tsv` (committed), with confidence high 5,358 / medium 2,188 / low 552 labels.
- Precedence in `map_tissues.py`: manual override > named cell-line regex (`ontology.CELL_LINES`, e.g. CHO → ovary, Vero/MDCK/BHK/PK-15 → kidney, RTgill-W1 → gill, DF-1 → fibroblast; sample type "cell line") > LLM (only for labels without an exact match) > exact.
- Coverage of labelled runs: 85.4% → 97.5% mapped to a term (1,464 terms), and 84.0% → 95.7% with a group.
- Quality signal: of 2,363 fuzzy-matched labels, the LLM kept the term for 72% and the group for 83%, so string similarity misgrouped about 1 in 6. Spot checks of random LLM rows were correct. The LLM used the context fields (e.g. "cortical" in rat with cell_type=microglia → microglial cell).
- Unverified readings: about 770 *M. fascicularis* labels of the form `<animal>_<hemisphere>_<area>` were read as macaque cortical-atlas codes, mostly at medium confidence. All go to the brain group, but area-level terms are a guess. Other guesses (TOC → trachea, MGT → mammary tumour, TCC → urinary bladder) are marked low.
- Group changes:
  - Muscle organs (UBERON:0001630) now go to skeletal muscle.
  - Hepatocyte, cardiomyocyte and beta cell go to liver, heart and pancreas.
  - New group "head kidney" for the teleost hematopoietic organ: kidney marrow and WKM, which UBERON treats as head kidney.
  - There are now 56 groups.
- New totals: 537 species–group and 798 species–term pairs with ≥50 passing runs. Cross-project neighbour agreement is unchanged (median 64% vs 13%).
- Caveat: Chinese hamster "ovary" labels (456 runs) are probably CHO cells, but they stay as tissue because the label alone doesn't say so.

## QC failure investigation: rat, zebrafish, rhesus (2026-12-07)

Pass rates (v1 QC): rat 86%, zebrafish 73%, *M. mulatta* 47%. Failures concentrate in projects: the top 10 BioProjects hold 64%, 59% and 92% of failing runs. I fetched titles and descriptions for all 12,336 v1 BioProjects from NCBI (`scripts/v1/fetch_bioproject_titles.py` → `results/bioproject_titles.tsv.gz`). A regex classifier (`sra.assay_from_text`) gives an assay hint per project (`results/bioproject_assay_hint.tsv`).

**Most failures are other assays submitted as bulk RNA-seq**
- Single-cell is 46% of all failing runs:
  - macaque dorsal root ganglion Wafergen and Smart-seq2 runs, about 22k runs at 2–4 Mbases;
  - zebrafish Smart-seq2 and other single-cell projects;
  - rat Patch-seq-like projects;
  - 10x atlases, where antibody-tag and V(D)J libraries align at about 6% and pair with gene-expression libraries that pass.
- 3' end is 8%: the Sanger zebrafish DeTCT projects (3' pull-down; "Transcriptome_profiling_of_…") and APA studies.
- Targeted panels are 7%: TempO-Seq and the EPA "Transcriptomic Assessment Product" in rat. These have 50–51 bp single-end reads and about 200 junctions per run. Some EPA/ToxStrategies 50 bp projects are not caught by the text classifier.
- Smaller groups: small RNA/exosome 2%, ribosome profiling 1.6% (e.g. zebrafish smORF footprinting), and metatranscriptomics.

**STAR short-unitig artifacts made the junction-based QC flags unreliable**
- Annotation-free STAR on unitigs under 100 bp produces spurious junctions:
  - anchors are 8–16 bp;
  - lengths spread evenly up to the maximum intron length (median about 120–140 kb);
  - about 60–76% have a canonical motif, against 100% for annotated introns;
  - most are supported by a single sequence.
- Re-aligning one zebrafish run separately gave 96.5% annotated junction weight from minimap2 (≥100 bp) and 43% from STAR. Only 0–2% of STAR junctions over 10 kb were annotated.
- In the pooled zebrafish table, 98% of 490 M distinct junctions have neither end at an annotated site. They carry only 3% of pooled weight; annotated introns (238k) carry 96%.
- Per run, the artifacts swamp the annotated fraction in libraries dominated by short unitigs (shallow, short reads, total RNA, brain). So `flag_low_annotated` mostly measured artifact load, not library quality. Examples are the macaque seasonal 80-tissue atlas (brain regions failed at 25–35% annotated) and the Sanger zebrafish projects.

**Artifact-robust QC (v2, evaluated in `scripts/v1/qc_investigate.py`; not yet adopted)**
- Signal-based per-run stats come from `scripts/v1/annot_junction_stats.py` (`data/v1/agg/<sp>/runs_annot_junc.parquet`, all 38 species, about 10 s to minutes each). The quantities are annotated introns detected (with w ≥ 5), annotated junction weight, and the weight of long junctions with neither end known.
- v2 flags:
  - low alignment, as before;
  - fewer than 1,000 annotated introns with w ≥ 5;
  - annotated junction density under a tenth of the species median.
- Overall pass goes from 80.9% to 81.9%; zebrafish from 72.7% to 77.9%; rhesus from 47.1% to 48.8%; rat is unchanged. The seasonal atlas goes from 32% to 89%, PRJEB6584 from 60% to 89%, PRJEB8827 from 13% to 60%.
- v2 failures by cause (`results/qc_investigation/failure_causes.tsv`): single-cell 46%, low alignment without an assay hint 17%, shallow (<100 Mbases) without a hint 15%, 3' end 8%, targeted 7%.
- Passing runs still include assay hints, which should be excluded for splicing work: single-cell 33.5k, 3' end 11.3k, small RNA 5k, metatranscriptomics 4.4k.

**Low alignment without an assay hint is a real quality problem**
- Example: macaque amygdala neuron libraries, 5% aligned. rRNA is not the cause (<0.1% of abundance against 45S).
- 99% of abundance is in unitigs of 31–32 bp. Among those, 49% are multi-mapping and 47% are unmapped, and the unmapped ones are dominated by the TruSeq adapter (`AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC`).
- These are short-insert, low-input or degraded libraries; Logan assembles untrimmed reads.

**SpliceAI2 targets**
- Requiring an annotated end inside the gene still admits junctions from artifacts with one known site. Zebrafish targets have 3.2 M unannotated sites against 0.5 M annotated ones; the median pooled count is 6 against 490k.
- Most unannotated sites have usage below 0.1, but 25k in zebrafish and 40k in rhesus have usage ≥ 0.2.
- Filters to add: canonical motif, minimum pooled count or number of runs, and intron length.

**Options**
1. Adopt QC v2 plus assay hints in aggregation, recompute embeddings, and update the portal and paper.
2. Filter junction tables post hoc (canonical motif + recurrence + length) for novel-junction uses and SpliceAI2 targets.
3. For a data v2, re-run STAR on short unitigs with artifact limits, e.g. `--outSJfilterIntronMaxVsReadN`, `--alignSJoverhangMin 12`, and `--alignIntronMax` set per species. Also store the source aligner and minimum anchor per junction.

## QC v2 and assay exclusion adopted (2026-12-08)

- **Assay assignment**: `sra.assay_from_text` matches protocol names (TempO-Seq/ETAP, ribosome profiling, DeTCT/QuantSeq/3' pull-down, 10x/Drop-seq/Wafergen) in the BioProject title or description, and generic terms only in the title. Descriptions of bulk projects often mention "NEBNext Single Cell/Low Input", SMART-seq of sorted cells, or a companion scRNA-seq experiment. "exosome"/"microbiome" in titles also caught EV-treated bulk studies, so those patterns were narrowed.
- `results/assay_overrides.tsv` holds 10 manual assignments with evidence: macaque DRG single-cell, cattle/macaque antibody repertoires, bovine DGAT1 targeted, rat 50 bp TempO-Seq-like projects, zebrafish small RNA. `scripts/v1/assay_hints.py` writes `results/bioproject_assay.tsv`.
- **Excluded**: 645 projects, 71,573 runs (17%):
  - single-cell 47,451 (34% would pass);
  - 3' end 13,330;
  - targeted 6,958;
  - ribosome profiling 1,617;
  - small RNA 1,042;
  - immune repertoire 866;
  - metatranscriptomics 195;
  - spatial 114.
  - These runs stay in `runs.parquet` with `assay` and `excluded` columns, but are left out of the embedding, tissue counts and portal.
- **QC v2** in `aggregate.qc_flags`:
  - abundance aligned ≥ 0.3;
  - ≥ 1,000 annotated introns with w ≥ 5;
  - annotated junction density ≥ 0.1 × the species median over bulk runs.
  - The per-run stats come from `aggregate.annotated_junction_stats` (`runs_annot_junc.parquet`).
- Applied to existing aggregates with `scripts/v1/update_runs_qc.py` (Slurm array, about 5 min per species). The originals of runs.parquet, tissue_counts and the SpliceAI2 tables are in /scratch/trash/loganome_v1_qc1/.
- **Result**: bulk runs 339,345, of which 307,862 (90.7%) pass. Lowest: rainbow trout, *M. fascicularis* and baboon at 77%, *M. mulatta* 81%, zebrafish 83%. Flags: low alignment 21,833, few annotated introns 16,887, low annotated density 11,457. Tissue: 519 species–group pairs with ≥50 passing bulk runs. Neighbour agreement median 66% vs 13% (37/38 species; exception CHO).
- **Junction filter, evaluated on the pilot** (`scripts/pilot/eval_junction_filters.py`, truth = ≥1 unique read in the same library):
  - unannotated Logan junctions are read-supported 47% (zebrafish) and 32% (fly);
  - canonical motif & ≤ 50 kb gives 79%/69% precision at 97% recall;
  - with one annotated end, 91%/90%;
  - recurrence across v1 runs adds little.
  - SpliceAI2 targets now keep annotated introns plus unannotated junctions with a strand-consistent canonical motif and length ≤ the species' 99th-percentile annotated protein-coding intron (`spliceai2_targets.filter_novel`, `aggregate.spliceai2_targets`). `n_runs` is stored.
- Portal rebuilt with bulk assays only, plus a note of the excluded runs by assay. It is a new artifact, because the session's claude.ai account changed (`data/v1/portal_artifact.txt`).
- Paper: QC section rewritten (assay exclusion, short-unitig artifacts, pilot validation of the junction filter); Fig. 7 has new panels (c pilot read support by length and motif, d excluded assays).

## Genome browser (2026-12-08)

**Profiles** (`scripts/v1/browser_profiles.py`, `loganome/browser.py`)
- Bulk runs passing QC, grouped by tissue group × sample class (tissue vs cultured cells / cell lines / organoids / stem cell-derived), with ≥10 runs per group.
- Groups of ≥100 runs are split by k-means in the group's own PCA (10 PCs of the 2,000-HVG log CPM junction-sum matrix). k from 2–8 is chosen by silhouette; a split needs silhouette ≥ 0.15 and every cluster ≥ 30 runs.
- Outliers: distance to the cluster median in PC space above Q3 + 3 × IQR. They are excluded from the averages and recorded in `members.parquet`.
- Result: 1,8xx profiles over 38 species (e.g. rat 199, cow 126, pig 115, chicken 114); outliers are 1–3% of runs.
- In sheep the splits are biological: rumen vs abomasum, small intestine vs colon, tricuspid valve vs myocardium, pars tuberalis vs pituitary.

**Coverage** (`scripts/v1/browser_coverage.py`)
- Each task covers genome windows of one species. Each batch figwig is read once, with label sums per profile.
- Normalization: pooled coverage / profile aligned abundance-weighted sequence (per 10^9 bases).
- 10 bp bins, threshold 0.05, log quantization at 5 steps per e-fold, RLE intervals per task.
- 1,899 tasks; about 12 min for 30 Mb × 136 files.
- Ran as a Slurm array (limited by the lab account CPU cap) plus dev-partition worker pools, using atomic claim directories in `data/v1/browser/claims/`.

**Release** (`scripts/v1/browser_assemble.py`)
- Coverage threshold raised to 0.2 per 10^9, which keeps ~99.5% of coverage mass and halves the size. Each per-profile bigWig is written with 6 zoom levels at compression level 9, about 23 MB on the 1.1 Gb zebra finch genome.
- Junctions per profile: DuckDB over the batch junction tables (outliers excluded). Kept if annotated, or if seen in ≥2 runs, with length ≤ the species' 99th-percentile protein-coding intron, and a canonical motif. Written as igv.js splice-junction BED (depth in `uniquely_mapped`, runs in an attribute), bgzip + tabix.
- Plus tabix GTF, gene-name index JSON, 2bit genome, chrom.sizes, and a manifest.
- Units: depth per 10^10 aligned bases.
- `scripts/v1/browser_release_driver.py` assembles and uploads each species when its tasks finish.

**Hosting**
- Data: Hugging Face dataset Knowles-Lab/loganome (public). It holds `portal/` JSON and `browser/<species>/`. HF resolve URLs redirect to a CDN that serves byte ranges with `access-control-allow-origin: *`.
- Site: GitHub Pages via `.github/workflows/pages.yml`, which deploys `portal/`. On daklab.org or github.io hosts, app.js reads data from HF; locally it reads `portal/data/`.
- daklab.org is the Pages site of the `daklab` org, so daklab.org/loganome needs the repo at daklab/loganome (public) with Pages source = GitHub Actions.

**Viewer**
- igv.js 3.8.10: `reference.twoBitURL`, an annotation track (indexed GTF, `nameField: gene_name`), and one merged track per profile (bigWig + spliceJunctions), which gives sashimi-style arcs labelled with depth.
- Profile picker grouped by tissue; gene search via `genes.json`; optional shared coverage scale; minimum junction depth.
- The browser cannot run inside the claude.ai artifact, whose CSP blocks external fetches. There it links to the public site.

## Portal: differential-expression heatmap (2026-12-09)

**Precomputed data** (`scripts/v1/browser_expression.py`, about 10 s to minutes per species)
- Expression measure: log(1 + CPM) of per-gene junction sums over protein-coding genes detected in ≥1% of profile runs, outliers excluded. That is 14–17k genes per species.
- Stored in `browser/<sp>/expr/` on HF:
  - per-profile mean and SD (`stats.bin`, uint8, value × 18);
  - up to 20 runs per profile chosen round-robin across projects (`runs_p<k>.bin`, gene-major uint8);
  - `meta.json` with genes, names, loci, profile sizes and subsampled accessions.
- Dog: 81 profiles, 1,574 subsampled runs, 30 MB.

**In the browser** (app.js `heatmap`)
- Ranking: genes are scored by the variance of the selected profiles' means divided by (mean within-profile variance + 0.05). The maximum mean must be ≥ 1. With one profile selected, it is compared against all other profiles pooled.
- Columns: subsampled runs when ≥2 profiles are selected and ≤600 runs result; otherwise profile averages (a single selection shows every profile's average).
- Rows are z-scored (optional). Rows and columns are clustered by average linkage on Euclidean distance (O(n²) memory, nearest-neighbour updates). There is a profile colour bar and dendrograms.
- Clicking a gene calls igv search on its locus.
- Speed: 0.3–0.5 s for dog, whether all 81 profiles or one is selected, so WebGPU isn't needed.

**Caveat**: junction sums miss single-exon genes and favour genes with many introns, so this is a relative measure, not TPM.

## Portal: differential-splicing heatmap (2026-12-09)

**Precomputed data** (`scripts/v1/browser_splicing.py`)
- Junctions are pooled over profile runs (bulk, QC pass, outliers excluded). A junction is kept if annotated, or if it has a canonical motif, length ≤ the 99th-percentile protein-coding intron, and appears in ≥ max(10, 1% of profile runs) runs.
- Leafcutter-style clustering:
  - introns sharing a start or end on the same strand are linked into connected components;
  - introns with < 1% of their cluster's pooled weight are removed and the rest re-clustered until stable;
  - clusters need ≥2 introns, pooled weight ≥30, and ≥1 annotated intron.
- Requiring recurrence and an annotated intron took zebra finch from 712k introns / 149k clusters / 177 MB to 70k / 23k / 18 MB.
- PSI per run is intron weight / cluster weight, defined when the cluster has ≥10 weight in that run.
- Stored: per-profile mean and SD of PSI and covered-run counts per cluster (`stats.bin`), plus PSI of the same subsampled runs as the expression heatmap (`runs_p<k>.bin`, 255 = not covered).

**Ranking** (in the browser)
- A profile counts only if the cluster is covered in ≥25% (and ≥3) of its runs. Without this, sparse clusters with binary PSIs dominated.
- Score: variance of profile mean PSI / (mean within-profile variance + 0.01), requiring a range ≥0.1. With one profile selected, it is compared against the others pooled, weighted by covered runs.
- One row per cluster, its top intron. Missing values are drawn grey and imputed with the row mean for clustering. Raw PSI by default, z-score optional. Clicking opens the cluster span in igv.
- Zebra finch example: ESRP2 and other epithelial/liver splicing, and a block of testis-specific introns.
- The heatmap code is a generic component (`heatmap(prefix, source, ...)`) with expression and splicing sources.

## Evolutionary comparisons (2026-12-10 to 2026-12-12)

Data. Human from GTEx (recount3 junction counts, 32 tissues, tissue from GTEx UBERON codes, RIN >= 5) and mouse from recount3 SRA (13,222 bulk runs from 662 studies, at most 300 per tissue group, assay and tissue classification as for Logan runs, Ensembl 102 for GRCm38). Both are converted to the Loganome junction layout, so per-gene junction sums, tissue expression and splicing use the same code for all 40 species. Orthologs anchored on human from Ensembl Compara 116 (mouse from the mouse file; duck, X. laevis, water buffalo and largemouth bass by MMseqs2 best hits to chicken, X. tropicalis, cow and tilapia). Divergence times from TimeTree. Duplicate pairs: teleost 3R (two co-orthologs of a human gene; in carp and salmonids they must map to two different zebrafish genes), salmonid and carp 4R (two co-orthologs of one zebrafish gene; takes precedence), X. laevis L/S (best hits to one X. tropicalis gene on L and S chromosomes). Code: `loganome/evo.py`, `loganome/leafcutter.py`, `scripts/evo/`.

1. Expression (`expr_evolution.py`). 344 species x tissue profiles (12 core tissues, 9,694 genes with orthologs in >= 75% of species). After centring each species, the nearest neighbour is the same tissue for 97% of profiles. Same-tissue Spearman correlation (centred) falls from 0.53 (< 100 My) to 0.30 (> 360 My). Rates of 1 - Spearman per 100 My: lung 0.052, testis 0.064, brain 0.065, spleen 0.066 ... liver 0.086, ovary 0.090, heart 0.091. Testis being slow contradicts Brawand et al. 2011 and needs checking (sample composition, saturation). Dominant tissue of tissue-specific genes agrees in 65% of pairs < 50 My and 44% > 400 My.

2. Splicing, exon-centric (`exon_map.py`, `exon_psi.py`, `splice_evolution.py`). Human internal coding exons mapped by aligning canonical proteins (boundaries within 3 aa); PSI per tissue from inclusion and skipping junctions. Of 11,874 human alternative exons, about 80% map in primates and 69% in rodents. PSI profiles group by species: nearest neighbour same tissue for 1.4% of profiles (expression 97%), as in Barbosa-Morais et al. and Merkin et al. 2012. Correlation of brain dPSI (brain - mean of other core tissues) falls from 0.59 (< 100 My) to 0.30 (> 400 My); microexons (<= 27 nt) stay higher (0.81 to 0.61). Intron positions in aligned proteins 95-98% conserved in mammals.

2b. Splicing, junction-centric (`leafcutter_tissue.py`, `splice_junction_evolution.py`). Leafcutter clusters per species over tissue runs (1% intron ratio, >= 2 introns, pooled weight >= 30, >= 1 annotated intron), intron PSI per tissue group. Introns matched across species through the human exons their ends splice to, so unannotated junctions can match; adjacent (inclusion) and exon-skipping introns separately. 39,871 human alternative keyed introns. Fraction alternative in the other species: inclusion 0.41 (< 50 My) to 0.12 (> 400 My), skipping 0.35 to 0.08; the remainder are almost all unclustered (constitutive or undetected), not clustered at constant usage. Jaccard of alternative introns between species pairs 0.26 (< 100 My) to 0.11 (> 400 My); brain dPSI correlation 0.71 to 0.51. Intron PSI profiles: nearest neighbour same species 82%, same tissue 17%. Reads in clusters with a matched intron that go to unmatched introns: 14-34% in most species, higher in carp (57%), sea bass and largemouth bass (42-43%), likely annotation and mapping.

3. Duplicate fates (`dup_evolution.py`). CDROM (Perry & Assis 2016) on relative tissue profiles against a single-copy outgroup (human for fish, X. tropicalis for X. laevis), cutoff median + half IQR of single-copy ortholog distances for the same species pair and tissues. A first version with Jaccard of expressed-tissue sets labelled most pairs diverged because of species divergence from the outgroup.

| event | age (My) | pairs | r copies | conserved | neo | sub | specialization |
|---|---|---|---|---|---|---|---|
| carp 4R | 12 | 5,456 | 0.90 | 0.66 | 0.17 | 0.002 | 0.17 |
| X. laevis L/S | 18 | 5,975 | 0.86 | 0.51 | 0.27 | 0.007 | 0.21 |
| salmonid 4R | 90 | 9,181 | 0.84 | 0.64 | 0.20 | 0.004 | 0.15 |
| teleost 3R | 320 | 12,530 | 0.64 | 0.47 | 0.34 | 0.013 | 0.19 |

Subfunctionalization by expression partitioning is rare under CDROM, in line with earlier applications.

4. Regulators and targets (`regulator_targets.py`). 24 splicing regulators (copies summed), Spearman of regulator expression with exon PSI across tissues per species, combined by weighted Stouffer Z over species (>= 5), FDR from 20 tissue-label permutations. A first rule (|rho| >= 0.6 in >= 70% of >= 8 species) gave 8 associations. With Stouffer, 31,515 of 84,619 tested pairs pass FDR 5% (|Z| >= 2.38, median sign consistency 0.88). The count is dominated by shared tissue axes (neural and muscle regulators co-vary with all neural and muscle exons), so these are conserved co-variation, not evidence of regulation. Next: test specificity, e.g. enrichment of the regulator's motif (UGCAUG downstream for RBFOX) in associated exons, or partial correlation given tissue axes.

5. Hourglass (`hourglass.py`). Stages of whole-embryo runs curated by LLM agents into landmarks (zygote/cleavage ... larva/hatchling) for zebrafish, medaka, both Xenopus and chicken; mouse from E-day labels (only 4 landmarks). Profiles sum all ortholog copies per human gene. Transcriptome age index (strata from the deepest Compara homolog of the human gene, 1 = shared with yeast ... 6 = bony vertebrates) has its minimum at pharyngula in zebrafish (1.71 vs 2.06 at cleavage), medaka (1.66 vs 2.01), X. tropicalis (1.85, 1.84 late embryo) and X. laevis (1.90; 1.86 at larva), and at segmentation in chicken (1.73), consistent with Domazet-Loso & Tautz 2010. Cross-species similarity at matched landmarks (centred over the landmarks both species have) does not peak at the pharyngula: specificity (matched r - mean r with other landmarks) is highest at cleavage (0.51) and late embryo (0.54) and lowest at segmentation (0.19). Possible causes are staging noise and maternal transcripts dominating early stages; not resolved.

## OU models on the species tree (2026-12-13)

Model (`loganome/ou.py`). Ultrametric tree from TimeTree pairwise times (40 species, height H = 435 My). OU with the root at the optimum (fixed-root parametrization, nests BM), Cov(y_i, y_j) = v (exp(-2 alpha t_ij) - exp(-2 alpha H)), plus diag(s_i^2 + tau^2) with s_i^2 the known variance of the species value and tau^2 estimated. theta profiled by GLS. Simulation on the real tree: median half-life recovered (10 -> 10, 50 -> 57, 200 -> 129 My, wide per-trait intervals); OU vs BM test 7.5% false positive at nominal 5%; theta test 3% false positive, 77% power for theta = 0.5 (stationary variance 0.5).

Measurement error. Expression: s^2 = sd^2 / n_projects of log(1 + CPM). Splicing: PSI standard errors from replicate-level PSI (`evo.replicate_groups`, `evo.replicate_se`), replicates are projects (pooled into at most 10 groups; GTEx donors) or 3 pseudo-replicates of runs when a tissue has < 3 projects, with the replicate variance shrunk to rho m(1 - m) (rho per species-tissue, prior 4 df). Without these errors splicing noise was absorbed into short half-lives and the tissue-contrast test had no power (median |theta|/se 1.0 for exons with |dPSI| >= 0.1; 3.3 with errors).

Species level (`ou_fit.py <mode> ... species`, `ou_summary.py`). Trait = species value in one core tissue. Expression 112,052 traits, median half-life 86 My, implied correlation between species 0.38 at 29 My, 0.15 at 90 My, 0.004 at 320 My. Exon PSI (logit, with errors) 128,933 traits, half-life 40 My, 0.10 / 0.005 / 0. Intron PSI 39,961 traits, 49 My, 0.30 / 0.05 / 0. The phylogenetic share of variance is not reported because tau^2 reaches its floor in 50-84% of traits. Clade optimum shifts (FDR 5%, paralog families excluded): expression primates 94, rodents 25, birds 121, teleosts 231; introns 158, 161, 137, 415; exons 16,295, 1,968, 1,879, 281. 99.5% of primate exon shifts are lower inclusion in primates: about 2,100 conserved coding exons per tissue are skipped ~15% in human, chimp, macaques and marmoset and ~0% in other mammals, birds and fish. Alignment is annotation-free and the effect is in Logan primates as well as GTEx; a human-centric exon definition bias is not yet excluded. Bird and teleost shifts coincide with the deep splits and cannot be separated from lineage divergence.

Tissue level (`ou_fit.py <mode> ... tissue`, `ou_tissue_summary.py`). Trait = within-species contrast d = y_t - mean of the species' other core tissues (>= 3), log(1 + CPM) or PSI, so species-wide effects (primate skipping, depth, genome) cancel. Test of a conserved tissue difference: OU with free optimum theta vs theta = 0, LRT, BH over all tissues per trait type; conserved = q < 0.05 and |median contrast| >= 0.1 PSI (or log 2 for expression).

| | contrasts | conserved | genes | half-life (My) |
|---|---|---|---|---|
| expression | 176,621 | 33,372 | 13,011 | 60 |
| intron PSI | 91,723 | 859 | 325 | 28 |
| exon PSI | 199,141 | 37 | 35 | (59% at bound) |

Conserved intron contrasts by tissue: brain 376 (149 measured in >= 3 teleosts), heart 90, skeletal muscle 84, intestine 44, ovary 42, kidney 40; 5-38 elsewhere. Brain microexons: 2.2% conserved vs 0.09% of other exons, 89% of those more included in brain. Top events are known tissue isoforms: brain KIF1B, MADD, DMXL2, AGAP2, SYNJ1, CAMTA2, EPB41L1, DST; muscle BIN1, SVIL, ROCK2; heart ANK3. 52% of conserved intron contrasts are in genes whose expression contrast in the same tissue is also conserved (24% of non-conserved), so about half are isoform changes without a conserved expression change: the best candidates for tissue-specific isoform function. Sign consistency is much broader than significance: of contrasts with |median dPSI| >= 0.1, 78% (exons) and 83% (introns) have the same sign in >= 80% of species. The LRT is far weaker than the Wald test (median p 0.04-0.06 vs 1e-3 to 4e-5) because the theta = 0 model re-fits the variance parameters (longer half-life, shared deviations among related species), i.e. the effective number of independent lineages is small. Fixing the half-life per tissue would add power but is not calibrated: in simulation a fixed half-life shorter than the true one gives 12-38% false positives at nominal 5%.

Empirical-Bayes version (`loganome.ou.profile_grid2 / eb_prior / integrated_stat`, `ou_fit.py ... eb`, `ou_eb_summary.py`). Per trait type and tissue, a prior over a 12 half-life x 7 noise-ratio (r = tau^2 / v) grid by nonparametric ML; per trait only the scale v is fitted; S = 2 log of the ratio of prior-integrated likelihoods (theta free vs 0); calibration by 1,500 simulated null traits per tissue and trait type (real species sets and errors), lambda = median(S_null) / 0.455 (1.0-1.6). Simulation on the real tree (`ou_eb_sim.py`, heterogeneous half-lives, scales and noise): false positives 4.7% vs 8.3% for the free LRT (15% at long half-lives), power 0.66 vs 0.72 at p < 0.05 and 0.09 vs 0.11 at p < 0.001; a prior over the half-life alone was worse (power 0.55). Real data: conserved contrasts rise to 6,072 introns (1,147 genes), 209 exons (126 genes), 35,389 expression, including all free-LRT calls; null calibration 4.7% at p < 0.05 but 0.14% at p < 0.001. The calls are not robust: with lambda x 1.5 they drop to 20 introns, 7 exons, 19,894 expression, and to 0 at lambda x 2. Reason: at long (BM-like) half-lives the theta = 0 model explains a shared offset almost as well, so S is bounded by about -2 log of the prior mass on those half-lives and many traits sit just past the threshold. Under slow evolution the evidence for a shared tissue difference passes through the two basal lineages (teleosts, tetrapods) whatever the variance model. Conclusion: the free-LRT set (859 introns, 37 exons) is the calibrated, conservative set; the EB set is a lenient ranking. For a conservation call that does not depend on the root, use replication across major clades (mammals, birds, amphibians, teleosts) of the sign and size of the contrast, with OU half-lives describing the dynamics.

## Open issues

- Coverage is unstranded (Logan stores k-mers without strand); stranded tracks would need splice motifs or the annotation to assign strand.
- A poly(A) caller needs filtering for internal priming.
- 2.5% of labelled runs have no ontology term; developmental stage and treatment are not yet parsed.
