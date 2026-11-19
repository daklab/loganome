**Preliminary data: a cross-species splicing atlas from Logan assemblies**

Logan (Chikhi et al., 2024) provides k-mer assemblies (unitigs and contigs, k=31) of every public SRA run, 38M runs in v1.2. We kept bulk short-read RNA-seq, excluded human and mouse, and required at least 30 runs per species and an Ensembl genome. That leaves 923 species and 1.25M runs, including 299 vertebrate species with 476,628 runs.

In a pilot of 8 runs (*D. melanogaster* and zebrafish), we aligned the Logan sequences and the raw reads to the same Ensembl genome. Unitigs recovered 99% of the splice junctions that 10 or more reads support. For a median of 95% of the alternatively spliced cassette exons seen in reads, unitigs recovered both the inclusion and skipping junctions. Exon inclusion (PSI) agreed with reads at Spearman 0.93, and gene expression at Spearman 0.96. Contigs recovered both forms for only 14% of cassette exons because contig assembly merges alternative paths, so we use unitigs. Results were unchanged without gene annotation (94% of cassette exons), and unitigs recovered 83% of unannotated junctions that 10 or more reads support. Unitig alignments also reproduce read-based training targets: gene-body coverage profiles correlate at a median Pearson r of 0.97, and splice-site usage at a median Spearman of 0.84 for alternatively used sites. A per-run feature file of 38 MB (median) holds everything needed to recompute these targets.

For the vertebrate set, unitigs reduce storage and alignment cost relative to raw reads:

| Vertebrates (299 species, 476,628 runs) | Raw reads | Logan unitigs | Reduction |
| --- | --- | --- | --- |
| Sequence | 3,018 Tbp | 238 Tbp | 12.7× |
| Compressed download/storage | 1.11 PB | 138 TB | 8.0× |
| Alignment time per run (zebrafish pilot) | 75–275 s | 47–72 s | 3.2× |
| Projected alignment, all runs | ~380k core-h | ~120k core-h | 3.2× |

Raw reads also need conversion from SRA format to FASTQ before alignment, which these figures exclude. Projections are extrapolated from 4 zebrafish runs of 2–5 Gbp; the median run in this set is 2.5 Gbp.
