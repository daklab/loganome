"""Per-profile mean coverage for the genome browser, for one task (a set of genome windows of one species).

plan:   browser_coverage.py plan            -> data/v1/browser/<prod>/windows.parquet, data/v1/browser/tasks.tsv
run:    browser_coverage.py run <task_id>   -> data/v1/browser/<prod>/cov/task_<id>.parquet
For each window, the coverage tracks of each profile's runs (outliers excluded) are summed with figwig
label sums, divided by the profile's total aligned abundance-weighted sequence (per 10^9 bases), binned
to BIN bases, zeroed below THRESHOLD, rounded to a log scale (STEPS per e-fold) and run-length encoded.
"""
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl

D = Path("data/v1")
BR = D / "browser"
WIN = 1_000_000          # window width for long sequences
BASES_BUDGET = 2.0e9     # profiles x bases accumulated per task (float32: 8 GB)
BIN, THRESHOLD, STEPS = 10, 0.05, 5.0
MIN_SEQ = 10_000         # sequences shorter than this are skipped


def plan():
    species = [l for l in (D / "species_list.txt").read_text().split()]
    rows = []
    for prod in species:
        out = BR / prod
        if not (out / "profiles.parquet").exists():
            continue
        P = pl.read_parquet(out / "profiles.parquet").height
        fai = pl.read_csv(D / "ref" / prod / "genome.fa.fai", separator="\t", has_header=False,
                          new_columns=["chrom", "len", "a", "b", "c"], schema_overrides={"chrom": pl.Utf8})
        fai = fai.filter(pl.col("len") >= MIN_SEQ)
        w = []
        for c, L in fai.select("chrom", "len").iter_rows():
            for s in range(0, L, WIN):
                w.append((c, s, min(WIN, L - s)))
        win = pl.DataFrame(w, orient="row", schema=["chrom", "start", "width"])
        per_task = max(WIN, int(BASES_BUDGET / max(P, 1)))
        win = win.with_columns((pl.col("width").cum_sum() // per_task).alias("t"))
        rows.append(win.with_columns(pl.lit(prod).alias("prod")))
    W = pl.concat(rows)
    tasks = W.select("prod", "t").unique(maintain_order=True).with_row_index("task")
    W = W.join(tasks, on=["prod", "t"])
    for prod, g in W.group_by("prod"):
        g.select("task", "chrom", "start", "width").write_parquet(BR / prod[0] / "windows.parquet")
    tasks.select("task", "prod").write_csv(BR / "tasks.tsv", separator="\t")
    print(f"{tasks.height} tasks over {W['prod'].n_unique()} species")


def run(task: int):
    import figwig
    from loganome import browser as B
    tasks = pl.read_csv(BR / "tasks.tsv", separator="\t")
    prod = tasks.filter(pl.col("task") == task)["prod"][0]
    out = BR / prod / "cov"
    out.mkdir(parents=True, exist_ok=True)
    claim = BR / "claims" / str(task)  # atomic claim, so Slurm array tasks and extra workers do not duplicate work
    claim.parent.mkdir(parents=True, exist_ok=True)
    if (out / f"task_{task}.parquet").exists():
        return
    try:
        claim.mkdir()
    except FileExistsError:
        print(f"task {task} claimed elsewhere", flush=True)
        return
    win = pl.read_parquet(BR / prod / "windows.parquet").filter(pl.col("task") == task)
    prof = pl.read_parquet(BR / prod / "profiles.parquet")
    mem = pl.read_parquet(BR / prod / "members.parquet").filter(~pl.col("outlier") & pl.col("profile").is_not_null()) \
            .join(pl.read_parquet(D / "agg" / prod / "figwig_index.parquet"), on="acc")
    P = prof.height
    norm = (prof.sort("profile")["kabp_aligned"].to_numpy() / 1e9).astype(np.float64)
    acc = {(c, s): np.zeros((P, w), dtype=np.float32) for c, s, w in win.select("chrom", "start", "width").iter_rows()}
    widths = sorted(win["width"].unique().to_list())
    t0 = time.time()
    nf = 0
    for (path,), g in mem.group_by("figwig"):
        fw = figwig.FigWigReader(path)
        names = [x["name"] for x in fw.tracks]
        prof_of = dict(zip(g["acc"], g["profile"]))
        present = sorted({prof_of[n] for n in names if n in prof_of})
        local = {p: i for i, p in enumerate(present)}
        labels = [local[prof_of[n]] if n in prof_of else -1 for n in names]
        pidx = np.array(present)
        for wd in widths:
            ws = win.filter(pl.col("width") == wd)
            step = max(1, int(64_000_000 // (wd * len(present))))  # windows per read: bounds the (windows, profiles, width) output
            for k in range(0, ws.height, step):
                part = ws.slice(k, step)
                v = fw.read(part["chrom"].to_list(), part["start"].to_numpy(), width=wd, labels=labels, dtype=np.float32)
                np.nan_to_num(v, copy=False)
                for j, (c, s) in enumerate(part.select("chrom", "start").iter_rows()):
                    acc[(c, s)][pidx] += v[j]
        nf += 1
        if nf % 25 == 0:
            print(f"  {nf} files {time.time() - t0:.0f}s", flush=True)
    rows = []
    for (c, s), a in acc.items():
        for p in range(P):
            if not a[p].any():
                continue
            st, en, val = B.quantize_rle(a[p] / norm[p], BIN, THRESHOLD, STEPS)
            if len(st):
                rows.append(pl.DataFrame({"profile": np.full(len(st), p, dtype=np.int32), "chrom": c,
                                          "start": (st + s).astype(np.int64), "end": (en + s).astype(np.int64), "val": val}))
    res = pl.concat(rows) if rows else pl.DataFrame(schema={"profile": pl.Int32, "chrom": pl.Utf8, "start": pl.Int64,
                                                           "end": pl.Int64, "val": pl.Float32})
    res.write_parquet(out / f"task_{task}.tmp.parquet")
    (out / f"task_{task}.tmp.parquet").rename(out / f"task_{task}.parquet")
    print(f"task {task} {prod}: {win.height} windows, {mem['figwig'].n_unique()} files, {res.height} intervals, "
          f"{time.time() - t0:.0f}s", flush=True)


def worker(first: int, last: int):
    """Run tasks from first down to last (inclusive), skipping claimed ones; for extra workers outside the array."""
    step = -1 if first > last else 1
    for t in range(first, last + step, step):
        run(t)


if __name__ == "__main__":
    if sys.argv[1] == "plan":
        plan()
    elif sys.argv[1] == "worker":
        worker(int(sys.argv[2]), int(sys.argv[3]))
    else:
        run(int(sys.argv[2]))
