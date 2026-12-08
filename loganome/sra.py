"""Read and classify Logan/SRA run metadata."""
import duckdb

# library selections that are not standard RNA-seq libraries (small RNA, 5' capture, targeted, etc.)
NON_STANDARD_SELECTION = (
    "size fractionation", "CAGE", "RACE", "Hybrid Selection", "Reduced Representation",
    "DNase", "MNase", "ChIP", "MDA", "Restriction Digest", "5-methylcytidine antibody",
    "MBD2 protein methyl-CpG binding domain", "padlock probes capture method",
)
SHORT_READ_PLATFORMS = ("ILLUMINA", "BGISEQ", "DNBSEQ", "ELEMENT", "ION_TORRENT", "ULTIMA")


def extract_runs(accessions_csv_zst: str, out_parquet: str, threads: int = 8) -> None:
    """Stream the Logan accession table and keep the columns we need for every run.

    Tissue / cell type / dev stage / source name are regex-pulled from the `jattr` JSON
    (keys carry SRA suffixes like `tissue_sam_ss_dpl145`).
    """
    con = duckdb.connect()
    con.execute(f"SET threads={threads}")

    def attr(key):
        return (f"nullif(regexp_extract(jattr, '\"{key}[a-z0-9_]*\": \\[?\"([^\"]*)\"', 1), '')")

    con.execute(f"""
        COPY (
          SELECT acc, assay_type, librarysource, libraryselection, librarylayout, platform,
                 instrument, organism, sra_study, bioproject, biosample, releasedate,
                 TRY_CAST(mbases AS BIGINT) AS mbases, TRY_CAST(avgspotlen AS INTEGER) AS avgspotlen,
                 {attr('tissue')} AS tissue, {attr('cell_type')} AS cell_type,
                 {attr('dev_stage')} AS dev_stage, {attr('source_name')} AS source_name
          FROM read_csv('{accessions_csv_zst}', header=true, all_varchar=true, compression='zstd',
                        delim=',', quote='"', escape='"', max_line_size=20000000, ignore_errors=true)
        ) TO '{out_parquet}' (FORMAT parquet, COMPRESSION zstd)
    """)


def classify_sql(table: str = "runs") -> str:
    """SQL expression assigning each transcriptomic run to a category."""
    sel = ", ".join(f"'{s}'" for s in NON_STANDARD_SELECTION)
    plat = ", ".join(f"'{p}'" for p in SHORT_READ_PLATFORMS)
    return f"""
      CASE
        WHEN librarysource = 'TRANSCRIPTOMIC SINGLE CELL' THEN 'single_cell'
        WHEN assay_type <> 'RNA-Seq' THEN 'other_assay'
        WHEN libraryselection IN ({sel}) THEN 'non_standard_selection'
        WHEN platform NOT IN ({plat}) THEN 'long_read'
        ELSE 'bulk_short_read'
      END
    """


# Assay types that are submitted as bulk RNA-seq but are not whole-transcriptome bulk libraries,
# recognized from BioProject text. Specific protocol names are matched in the title or description;
# generic terms only in the title, because descriptions of bulk projects often mention them (for example
# "NEBNext Single Cell/Low Input" kits, or a companion scRNA-seq experiment). First match wins.
ASSAY_PATTERNS = [  # (assay, where, regex)
    ("targeted panel", "any", r"tempo-?seq|high[- ]throughput transcriptomics|transcriptomic assessment product|\bhttr\b|"
                              r"s1500\+|ampliseq|biospyder"),
    ("ribosome profiling", "any", r"ribosome (footprint|profil)|ribo-?seq|footprinting"),
    ("3' end", "any", r"3['’]\s?ends? of (the )?fragmented|quantseq|\btag-?seq|detct|brb-?seq|\bpas-?seq|3['’][- ]?seq\b|"
                      r"polyadenylation site sequencing"),
    ("single-cell", "any", r"10x genomics|chromium (single|controller|next gem)|drop-?seq|wafergen|cel-?seq2?\b|sci-rna-seq|"
                           r"split-?seq|smart-?seq2? of (single|individual)"),
    ("single-cell", "title", r"single[- ]?cell|single[- ]nucle|\bscrna|\bsnrna|patch-?seq|single (neuron|zebrafish cell)s?\b|"
                             r"individual (neurons|cells)"),
    ("3' end", "title", r"3['’]\s?(end|tag|seq|mrna|rna-seq|-end)|alternative polyadenylation"),
    ("spatial", "title", r"spatial transcriptom|visium|slide-?seq|stereo-?seq|merfish"),
    ("small RNA", "title", r"small[ _-]rna|\bmirna-?seq|\bmicrorna(s)? (seq|profil)|pirna|\bsrna-?seq|"
                           r"(exosom(e|al)|extracellular vesicle|\bev)s? (small )?rna|rna (of|from|in) (exosomes|extracellular vesicles)"),
    ("metatranscriptomics", "title", r"metatranscriptom"),
]
# assays shown as excluded from bulk summaries (TRAP/RiboTag and others capture full-length mRNA and are kept)
EXCLUDED_ASSAYS = {"targeted panel", "ribosome profiling", "3' end", "single-cell", "spatial", "small RNA",
                   "metatranscriptomics", "immune repertoire"}


def assay_from_text(title: str | None, description: str | None = None) -> str | None:
    """Assay hint from a BioProject title and description, or None if the text suggests nothing else than bulk."""
    import re
    t = (title or "").lower()
    a = t + " " + (description or "").lower()
    for name, where, pat in ASSAY_PATTERNS:
        if re.search(pat, a if where == "any" else t):
            return name
    return None
