"""Turn one batch's unitig alignments into junction table, QC table and coverage figwig.

usage: process_batch.py <tmp_dir> <ref_dir> <out_dir>
tmp_dir holds long.bed12.zst, short.bed12.zst, ka/*.tsv and accs_ok.txt.
"""
import sys
import time
from pathlib import Path

import polars as pl

from loganome import batch as B

tmp, ref, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
out.mkdir(parents=True, exist_ok=True)
t0 = time.time()
accs = [a for a in (tmp / "accs_ok.txt").read_text().split() if a]
import zstandard  # skip empty alignment files (batches of very shallow runs have no unitigs >= 100 bp)
beds = [f for f in (tmp / "long.bed12.zst", tmp / "short.bed12.zst")
        if f.exists() and zstandard.ZstdDecompressor().stream_reader(open(f, "rb")).read(1)]
con = B.blocks_and_junctions(beds,
                             sorted((tmp / "ka").glob("*.tsv")), tmp)
for f in beds:  # loaded into DuckDB; free scratch now
    f.unlink()
t1 = time.time()
con.execute(f"COPY (SELECT * FROM junc ORDER BY acc, chrom, start) TO '{tmp / 'junctions.parquet'}' (FORMAT parquet, COMPRESSION zstd)")
qc = B.run_qc(con)
qc.write_parquet(tmp / "qc.parquet")
t2 = time.time()
sizes = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(ref / "genome.fa.fai")}
B.write_batch_figwig(con, accs, sizes, tmp / "coverage.fw")
t3 = time.time()
err = B.verify_figwig(con, tmp / "coverage.fw", accs)
if err != 0:
    raise SystemExit(f"figwig verification failed: max abs diff {err}")
pl.DataFrame({"stage": ["load_blocks", "junc_qc", "figwig", "verify"],
              "seconds": [t1 - t0, t2 - t1, t3 - t2, time.time() - t3]}).write_csv(tmp / "timing_py.tsv", separator="\t")
print(f"processed {len(accs)} runs; figwig {(tmp / 'coverage.fw').stat().st_size / 1e6:.1f} MB")
