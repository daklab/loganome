"""Averaged expression profiles for the genome browser: grouping runs into profiles, outlier calls,
and per-profile coverage and junction tracks.

A profile is a set of bulk runs of one species and tissue group that pass QC, split into expression
clusters when the group is large. Coverage of a profile is the pooled coverage of its runs divided by
their total aligned abundance-weighted sequence (per 10^9 aligned bases), so that profiles are
comparable; junction weights use the same normalization.
"""
import numpy as np
import polars as pl


def group_pcs(X: np.ndarray, n_pcs: int = 10, seed: int = 0) -> np.ndarray:
    """PCA of the rows of one group (runs x genes), on genes centered within the group."""
    from sklearn.decomposition import PCA
    k = max(1, min(n_pcs, X.shape[0] - 1, X.shape[1]))
    return PCA(n_components=k, random_state=seed).fit_transform(X - X.mean(0))


def cluster_group(pcs: np.ndarray, min_size: int = 30, max_k: int = 8, min_silhouette: float = 0.15,
                  seed: int = 0) -> np.ndarray:
    """k-means clusters of a group's runs in PC space. k from 2 to max_k is chosen by silhouette; the
    group stays one cluster unless the best k reaches min_silhouette with every cluster >= min_size."""
    from sklearn.cluster import KMeans
    from sklearn.metrics import silhouette_score
    n = len(pcs)
    best, lab = (min_silhouette, None), np.zeros(n, dtype=int)
    for k in range(2, min(max_k, n // min_size) + 1):
        km = KMeans(n_clusters=k, n_init=10, random_state=seed).fit(pcs)
        if np.bincount(km.labels_).min() < min_size:
            continue
        sil = silhouette_score(pcs, km.labels_, sample_size=min(n, 5000), random_state=seed)
        if sil > best[0]:
            best = (sil, km.labels_)
    if best[1] is not None:
        lab = best[1]
    return lab


def outliers(pcs: np.ndarray, labels: np.ndarray, k_iqr: float = 3.0) -> tuple[np.ndarray, np.ndarray]:
    """Runs far from their cluster: distance to the cluster's median in PC space above Q3 + k_iqr * IQR
    of the cluster's distances. Returns (is_outlier, distance)."""
    d = np.zeros(len(pcs))
    out = np.zeros(len(pcs), dtype=bool)
    for c in np.unique(labels):
        i = labels == c
        d[i] = np.linalg.norm(pcs[i] - np.median(pcs[i], 0), axis=1)
        q1, q3 = np.quantile(d[i], [0.25, 0.75])
        out[i] = d[i] > q3 + k_iqr * (q3 - q1)
    return out, d


def quantize_rle(values: np.ndarray, binw: int, threshold: float, steps_per_e: float):
    """Bin values (mean per bin of binw bases), zero bins below threshold, round to a log scale with
    steps_per_e steps per e-fold change, and run-length encode. Returns (starts, ends, vals) in bases
    relative to the start of `values`, nonzero runs only."""
    n = len(values) // binw
    b = values[:n * binw].reshape(n, binw).mean(1) if binw > 1 else values.astype(np.float64)
    if len(values) > n * binw:  # trailing partial bin
        b = np.append(b, values[n * binw:].mean())
    b = np.where(b >= threshold, b, 0.0)
    nz = b > 0
    b[nz] = np.exp(np.round(np.log(b[nz]) * steps_per_e) / steps_per_e)
    idx = np.flatnonzero(np.diff(np.concatenate([[np.nan], b])) != 0)
    ends = np.append(idx[1:], len(b))
    v = b[idx]
    m = v > 0
    L = len(values)
    return idx[m] * binw, np.minimum(ends[m] * binw, L), v[m].astype(np.float32)


def junction_bed_name(motif: str, depth: int, n_runs: int, annotated: bool) -> str:
    """Column 4 of an igv.js splice-junction BED (STAR SJ.out style attributes)."""
    return (f"motif={motif};uniquely_mapped={depth};multi_mapped=0;maximum_spliced_alignment_overhang=0;"
            f"annotated_junction={'true' if annotated else 'false'};runs={n_runs}")


PLUS = {("GT", "AG"): "GT/AG", ("GC", "AG"): "GC/AG", ("AT", "AC"): "AT/AC"}
MINUS = {("CT", "AC"): "GT/AG", ("CT", "GC"): "GC/AG", ("GT", "AT"): "AT/AC"}


def junction_motifs(junc: pl.DataFrame, fasta: str) -> pl.DataFrame:
    """Add strand and motif ('non-canonical' if neither strand has a canonical pair) from the genome."""
    import pysam
    fa = pysam.FastaFile(fasta)
    st, mo = [], []
    for c, s, e in junc.select("chrom", "start", "end").iter_rows():
        d = (fa.fetch(c, s, s + 2).upper(), fa.fetch(c, e - 2, e).upper())
        if d in PLUS:
            st.append("+"); mo.append(PLUS[d])
        elif d in MINUS:
            st.append("-"); mo.append(MINUS[d])
        else:
            st.append("."); mo.append("non-canonical")
    return junc.with_columns(pl.Series("strand", st), pl.Series("motif", mo))
