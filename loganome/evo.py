"""Orthology and cross-species utilities for the evolutionary comparisons.

Orthologs are anchored on human genes (Ensembl Compara 116 protein homologies). Species not in Compara
(Ensembl Rapid Release) are mapped by protein best hits (MMseqs2) to a close relative that is in Compara,
and inherit that relative's human orthologs.
"""
import gzip
import re
import subprocess
from pathlib import Path

import numpy as np
import polars as pl

COMPARA_COLS = ["gene_stable_id", "species", "identity", "homology_type", "homology_gene_stable_id", "homology_species",
                "homology_identity", "is_high_confidence"]


def read_compara(path: str | Path, species: list | None = None) -> pl.DataFrame:
    """Pairwise homologies of one Compara species file: gene, other_gene, other_species, type, identities."""
    df = pl.read_csv(path, separator="\t", columns=COMPARA_COLS, null_values="NULL", infer_schema_length=0)
    if species is not None:
        df = df.filter(pl.col("homology_species").is_in(species))
    return df.select(pl.col("gene_stable_id").alias("gene"), pl.col("homology_gene_stable_id").alias("other_gene"),
                     pl.col("homology_species").alias("other_species"), pl.col("homology_type").alias("type"),
                     pl.col("identity").cast(pl.Float64), pl.col("homology_identity").cast(pl.Float64).alias("other_identity"),
                     pl.col("is_high_confidence").cast(pl.Int8, strict=False).alias("high_conf"))


def longest_proteins(pep_fa_gz: str | Path, out_fa: str | Path) -> pl.DataFrame:
    """Write the longest protein per gene from an Ensembl pep FASTA; return protein -> gene (and chromosome)."""
    best, cur, seq = {}, None, []

    def flush():
        if cur:
            pid, gid, chrom = cur
            s = "".join(seq)
            if gid not in best or len(s) > len(best[gid][1]):
                best[gid] = (pid, s, chrom)
    with gzip.open(pep_fa_gz, "rt") as f:
        for line in f:
            if line.startswith(">"):
                flush()
                pid = line[1:].split()[0]
                g = re.search(r"gene:(\S+)", line)
                # "pep chromosome:GRCh38:1:..." (main release) or "pep Xenopus_laevis_v10.1:1L:..." (Rapid Release)
                c = re.search(r"\bpep\s+(?:(?:chromosome|primary_assembly|scaffold|supercontig):)?[^:\s]+:([^:\s]+):\d+:\d+", line)
                cur, seq = (pid, g.group(1).split(".")[0] if g else pid, c.group(1) if c else ""), []
            else:
                seq.append(line.strip())
        flush()
    with open(out_fa, "w") as o:
        for gid, (pid, s, _) in best.items():
            o.write(f">{gid}\n{s}\n")
    return pl.DataFrame({"gene": list(best), "chrom": [v[2] for v in best.values()]})


def best_hits(query_fa: str, target_fa: str, tmp: str | Path, threads: int = 8) -> pl.DataFrame:
    """MMseqs2 easy-search best hit per query (bitscore): query, target, pident, bits."""
    tmp = Path(tmp)
    tmp.mkdir(parents=True, exist_ok=True)
    out = tmp / "hits.m8"
    subprocess.run(["bash", "-lc", f"module load mmseqs2 >/dev/null 2>&1; mmseqs easy-search {query_fa} {target_fa} {out} {tmp}/mm "
                    f"--threads {threads} -s 7.5 -e 1e-5 --format-output query,target,pident,bits >/dev/null"], check=True)
    h = pl.read_csv(out, separator="\t", has_header=False, new_columns=["query", "target", "pident", "bits"])
    return h.sort("bits", descending=True).unique("query", keep="first")


def reciprocal_best_hits(a_fa: str, b_fa: str, tmp: str | Path, threads: int = 8) -> pl.DataFrame:
    """Gene pairs that are each other's best hit: a, b, pident."""
    ab = best_hits(a_fa, b_fa, Path(tmp) / "ab", threads)
    ba = best_hits(b_fa, a_fa, Path(tmp) / "ba", threads)
    return ab.join(ba.select(pl.col("query").alias("target"), pl.col("target").alias("query")), on=["query", "target"]) \
             .select(pl.col("query").alias("a"), pl.col("target").alias("b"), "pident")


def tau(x: np.ndarray, axis: int = -1) -> np.ndarray:
    """Tissue specificity tau (Yanai et al. 2005) of non-negative expression along `axis`: 0 broad, 1 specific."""
    mx = x.max(axis=axis, keepdims=True)
    n = x.shape[axis]
    with np.errstate(invalid="ignore", divide="ignore"):
        t = (1 - x / mx).sum(axis=axis) / (n - 1)
    return np.where(mx.squeeze(axis) > 0, t, np.nan)


# ---------------------------------------------------------------- orthologous exons from protein alignments
def canonical_cds(gtf_gz: str | Path, fasta: str | Path, genes: set | None = None) -> dict:
    """Canonical protein-coding transcript per gene (Ensembl_canonical tag, else the longest CDS): gene -> dict with chrom,
    strand, cds (list of [start0, end) CDS segments in transcript order), exons (same, full exon coordinates of the CDS
    exons) and protein (translated, stop removed)."""
    import pysam
    from Bio.Seq import Seq
    tx = {}
    with gzip.open(gtf_gz, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            x = line.rstrip("\n").split("\t")
            if x[2] not in ("CDS", "exon"):
                continue
            a = x[8]
            gid = re.search(r'gene_id "([^"]+)"', a).group(1)
            if genes is not None and gid not in genes:
                continue
            if 'gene_biotype "protein_coding"' not in a and 'gene_type "protein_coding"' not in a:
                continue
            tid = re.search(r'transcript_id "([^"]+)"', a).group(1)
            t = tx.setdefault(tid, {"gene": gid, "chrom": x[0], "strand": x[6], "cds": [], "exons": [], "canon": False, "phase0": None})
            iv = (int(x[3]) - 1, int(x[4]))
            if x[2] == "CDS":
                t["cds"].append(iv)
            else:
                t["exons"].append(iv)
            if "Ensembl_canonical" in a:
                t["canon"] = True
    best = {}
    for tid, t in tx.items():
        if not t["cds"]:
            continue
        L = sum(e - s for s, e in t["cds"])
        key = (t["canon"], L)
        if t["gene"] not in best or key > best[t["gene"]][0]:
            best[t["gene"]] = (key, tid)
    fa = pysam.FastaFile(str(fasta))
    out = {}
    for gid, (_, tid) in best.items():
        t = tx[tid]
        rev = t["strand"] == "-"
        cds = sorted(t["cds"], reverse=rev)
        if t["chrom"] not in fa.references:
            continue
        seq = "".join(fa.fetch(t["chrom"], s, e) for s, e in sorted(t["cds"]))
        if rev:
            seq = str(Seq(seq).reverse_complement())
        seq = seq[: len(seq) - len(seq) % 3]
        prot = str(Seq(seq.upper()).translate()).rstrip("*")
        exons = sorted(t["exons"], reverse=rev)
        # full exon interval containing each CDS segment
        ex_of = []
        for s, e in cds:
            ex = next(((a, b) for a, b in exons if a <= s and e <= b), (s, e))
            ex_of.append(ex)
        out[gid] = {"transcript": tid, "chrom": t["chrom"], "strand": t["strand"], "cds": cds, "exons": ex_of, "protein": prot}
    return out


def aln_map(p1: str, p2: str) -> np.ndarray:
    """Global alignment (parasail, BLOSUM62, gap 10/1); returns m with m[i] = position in p2 aligned to p1[i] (-1 if gap)."""
    import parasail
    r = parasail.nw_trace_striped_16(p1, p2, 10, 1, parasail.blosum62)
    q, t = r.traceback.query, r.traceback.ref
    m = np.full(len(p1), -1, dtype=np.int64)
    i = j = 0
    for a, b in zip(q, t):
        if a != "-" and b != "-":
            if i < len(m):
                m[i] = j
        if a != "-":
            i += 1
        if b != "-":
            j += 1
    return m


def exon_aa_bounds(c: dict) -> list:
    """Amino-acid interval [a, b) of each CDS segment (transcript order), from cumulative CDS length."""
    out, cum = [], 0
    for s, e in c["cds"]:
        L = e - s
        out.append((cum / 3, (cum + L) / 3))
        cum += L
    return out


def map_exons(h: dict, s: dict, tol: float = 3.0) -> tuple[list, int, int]:
    """Orthologous internal coding exons between a human and a species canonical transcript. Returns
    ([(human_exon_index, species_exon_index)], human introns conserved at the protein level, human introns tested)."""
    if len(h["protein"]) < 30 or len(s["protein"]) < 30:
        return [], 0, 0
    m = aln_map(h["protein"], s["protein"])
    hb, sb = exon_aa_bounds(h), exon_aa_bounds(s)
    s_starts = np.array([a for a, _ in sb]); s_ends = np.array([b for _, b in sb])

    def proj(x):
        i = int(min(max(round(x), 0), len(m) - 1))
        return m[i] if m[i] >= 0 else None
    pairs = []
    for k in range(1, len(hb) - 1):  # internal exons only
        a, b = hb[k]
        pa, pb = proj(a), proj(b - 1)
        if pa is None or pb is None:
            continue
        ks = np.where((np.abs(s_starts - pa) <= tol) & (np.abs(s_ends - (pb + 1)) <= tol))[0]
        ks = [x for x in ks if 0 < x < len(sb) - 1]
        if len(ks) == 1:
            pairs.append((k, int(ks[0])))
    tested = cons = 0
    s_intr = s_ends[:-1]
    for k in range(len(hb) - 1):
        p = proj(hb[k][1] - 1)
        if p is None:
            continue
        tested += 1
        cons += bool(np.any(np.abs(s_intr - (p + 1)) <= 1))
    return pairs, cons, tested


def gene_names(gtf_gz) -> dict:
    """gene_id -> gene_name from the gene records of an Ensembl GTF."""
    out = {}
    with gzip.open(gtf_gz, "rt") as f:
        for line in f:
            if "\tgene\t" in line:
                m = re.search(r'gene_id "([^"]+)".*?gene_name "([^"]+)"', line)
                if m:
                    out[m.group(1)] = m.group(2)
    return out


def replicate_groups(runs: pl.DataFrame, group_col: str = "tissue_group", min_projects: int = 3, n_split: int = 3, max_reps: int = 10) -> pl.DataFrame:
    """Replicate unit per run: its project when the group has min_projects to max_reps projects; projects pooled into max_reps
    groups (by a hash of the project, keeping projects whole) when there are more; one of n_split pseudo-replicates (runs split
    by a hash of the accession) when there are fewer. runs: acc, bioproject, group_col. Returns acc, group_col, rep."""
    np_ = runs.group_by(group_col).agg(pl.col("bioproject").n_unique().alias("_np"))
    rep = pl.when(pl.col("_np") > max_reps).then(pl.format("pool{}", pl.col("bioproject").hash() % max_reps)) \
            .when(pl.col("_np") >= min_projects).then(pl.col("bioproject")) \
            .otherwise(pl.format("split{}", pl.col("acc").hash() % n_split))
    return runs.join(np_, on=group_col).select("acc", group_col, rep.alias("rep"))


def replicate_se(df: pl.DataFrame, trait_cols: list, group_col: str, num: str, den: str, min_den: float = 10.0, prior_df: float = 4.0) -> pl.DataFrame:
    """Standard error of a ratio (e.g. PSI) from replicate-level sums, with empirical-Bayes shrinkage of the replicate variance.

    df: trait_cols + [group_col, "rep", num, den], one row per trait, group and replicate. Replicates with den >= min_den give
    ratios r; per trait and group, k replicates with mean m and sample variance s^2. The prior variance is rho m(1 - m) (floor
    m(1 - m) >= 0.01), rho = median of s^2 / (m (1 - m)) over the group's traits with k >= 3 and 0.05 < m < 0.95. The shrunk
    variance ((k - 1) s^2 + prior_df prior) / (k - 1 + prior_df) over k gives se^2. Returns trait_cols + [group_col, n_rep, se].
    """
    keys = trait_cols + [group_col]
    r = df.filter(pl.col(den) >= min_den).with_columns((pl.col(num) / pl.col(den)).alias("_r"))
    s = r.group_by(keys).agg(pl.len().alias("n_rep"), pl.col("_r").mean().alias("_m"), pl.col("_r").var().fill_null(0.0).alias("_v"))
    s = s.with_columns(pl.max_horizontal(pl.col("_m") * (1 - pl.col("_m")), pl.lit(0.01)).alias("_b"))
    rho = s.filter((pl.col("n_rep") >= 3) & pl.col("_m").is_between(0.05, 0.95)).group_by(group_col).agg((pl.col("_v") / pl.col("_b")).median().alias("_rho"))
    s = s.join(rho, on=group_col, how="left").with_columns(pl.col("_rho").fill_null(pl.col("_rho").median()).fill_null(0.05))
    prior = pl.col("_rho") * pl.col("_b")
    shr = ((pl.col("n_rep") - 1) * pl.col("_v") + prior_df * prior) / (pl.col("n_rep") - 1 + prior_df)
    return s.with_columns((shr / pl.col("n_rep")).sqrt().alias("se")).select(*keys, "n_rep", "se")
