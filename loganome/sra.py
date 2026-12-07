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
# recognized from BioProject title + description. First match wins; order puts specific assays first.
ASSAY_PATTERNS = [
    ("targeted panel", r"tempo-?seq|high[- ]throughput transcriptomics|transcriptomic assessment product|\bhttr\b|s1500|"
                       r"ampliseq|biospyder|targeted rna[- ]seq|targeted (gene )?expression panel"),
    ("ribosome profiling", r"ribosome (footprint|profil)|ribo-?seq|footprinting"),
    ("3' end", r"3['’]\s?(end|tag|seq|mrna|rna-seq|-end)|quantseq|tag-?seq|detct|brb-?seq|polyadenylation site|"
               r"\bpas-?seq|3['’] ends? of fragmented"),
    ("single-cell", r"single[- ]?cell|single[- ]nucle|\bscrna|\bsnrna|smart-?seq|10x genomics|chromium|drop-?seq|"
                    r"wafergen|cel-?seq|patch-?seq|individual (neurons|cells)|single (neuron|zebrafish cells)|"
                    r"cite-?seq|sci-rna|split-?seq"),
    ("spatial", r"\bspatial transcriptom|visium|slide-?seq|stereo-?seq|merfish"),
    ("small RNA", r"small rna|\bmirna-?seq|microrna|exosom|extracellular vesicle|pirna|\bsrna-?seq"),
    ("metatranscriptomics", r"metatranscriptom|microbiome|microbiota|16s rrna"),
    ("TRAP/RiboTag", r"\btrap-?seq|ribotag|translating ribosome affinity"),
]


def assay_from_text(text: str | None) -> str | None:
    """Assay hint from free text (BioProject title and description), or None for no match."""
    import re
    if not text:
        return None
    t = text.lower()
    for name, pat in ASSAY_PATTERNS:
        if re.search(pat, t):
            return name
    return None
