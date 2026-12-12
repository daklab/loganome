"""Analysis 5: developmental hourglass across vertebrate embryos.

Stages: curated landmarks of whole-embryo / larva runs (data/evo/stage_llm/out_*.tsv, joined back to runs by their stage
text) for zebrafish, medaka, X. tropicalis, X. laevis and chicken; mouse embryos from recount3 parsed from E-day labels.
Per species and landmark, mean log(1 + CPM) of per-gene junction sums over runs (>= MIN_RUNS).
 (a) cross-species similarity: Pearson correlation of within-species gene-centred landmark profiles over single-copy
     orthologs, for every species pair and landmark pair; the hourglass predicts the highest matched-landmark similarity
     around the pharyngula (phylotypic) period
 (b) transcriptome age index TAI = sum(stratum x CPM) / sum(CPM), with gene strata from the deepest Compara homolog of the
     human ortholog (1 shared with yeast ... 6 osteichthyan); the hourglass predicts a TAI minimum mid-development
Outputs: results/evo/hourglass/*, paper/figures/evo_hourglass_*.pdf
"""
import itertools
import json
import re
from pathlib import Path

import numpy as np
import polars as pl
from plotnine import aes, element_blank, element_line, element_text, facet_wrap, geom_line, geom_point, geom_tile, ggplot, labs, scale_fill_gradient2, theme, theme_classic

from loganome import aggregate as A
from loganome import evo

OUT = Path("results/evo/hourglass")
FIG = Path("paper/figures")
OUT.mkdir(parents=True, exist_ok=True)
LM = ["zygote_cleavage", "blastula", "gastrula", "segmentation_neurula", "pharyngula", "late_embryo", "larva_hatchling"]
MIN_RUNS = 3
THEME = theme_classic(base_size=7) + theme(plot_title=element_text(weight="bold", size=9), legend_title=element_blank(),
                                           axis_line=element_line(size=0.4), strip_background=element_blank(), axis_text_x=element_text(rotation=40, ha="right"))
STAGE = r"(?i)\b(\d+(\.\d+)?\s*-?\s*(hpf|dpf|hpa|h\b|hours?|days?|d\b|dpp|hph|mpf)|e\s?\d{1,2}(\.\d)?\b|p\d{1,2}\b|hh\s?\d|h\.h\.|nf\s?\d|st\.?\s?\d|stage|cell|blastul|gastrul|neurul|somite|segmentation|pharyngul|cleavage|morula|shield|epiboly|tailbud|bud\b|hatch|larva|embryo|fetal|fetus|juvenile|tadpole|metamorph|zygote|oocyte|egg|prim-?\d|long-pec|protruding)"

# ---- run -> landmark
cur = pl.concat([pl.read_csv(f, separator="\t", infer_schema=False, quote_char=None) for f in sorted(Path("data/evo/stage_llm").glob("out_*.tsv"))])
cur = cur.filter(pl.col("landmark").is_in(LM))
runlm = []
for sp in cur["species"].unique():
    r = pl.read_parquet(f"data/v1/agg/{sp}/runs.parquet", columns=["acc", "dev_stage", "tissue", "cell_type", "source_name", "qc_pass", "excluded"]) \
          .join(pl.read_parquet(f"data/v1/agg/{sp}/runs_tissue.parquet", columns=["acc", "tissue_group"]), on="acc").filter(pl.col("qc_pass") & ~pl.col("excluded"))
    r = r.with_columns(pl.concat_str([pl.format("dev_stage={}", pl.col("dev_stage").fill_null("-")), pl.format("tissue={}", pl.col("tissue").fill_null("-")),
                                      pl.format("cell_type={}", pl.col("cell_type").fill_null("-")), pl.format("source={}", pl.col("source_name").fill_null("-"))],
                                     separator=" | ").str.slice(0, 260).alias("text"))
    m = r.join(cur.filter(pl.col("species") == sp).select("text", "landmark", "hpf"), on="text")
    runlm.append(m.select("acc", pl.lit(sp).alias("species"), "landmark", "hpf"))
# mouse: E-day labels of embryo / whole-organism runs
mr = Path("data/v1/agg/mus_musculus/runs.parquet")
if mr.exists():
    m = pl.read_parquet(mr).filter(pl.col("tissue_group").is_in(["embryo", "whole organism"]))
    e = m.with_columns(pl.concat_str([pl.col("dev_stage").fill_null(""), pl.col("tissue_label").fill_null("")], separator=" ")
                       .str.extract(r"(?i)\be\s?(\d{1,2}(?:\.\d)?)\b", 1).cast(pl.Float64, strict=False).alias("eday")).drop_nulls("eday")
    cut = pl.when(pl.col("eday") < 3.5).then(pl.lit("zygote_cleavage")).when(pl.col("eday") < 6).then(pl.lit("blastula")) \
            .when(pl.col("eday") < 8).then(pl.lit("gastrula")).when(pl.col("eday") < 9.5).then(pl.lit("segmentation_neurula")) \
            .when(pl.col("eday") <= 10.5).then(pl.lit("pharyngula")).when(pl.col("eday") <= 19).then(pl.lit("late_embryo")).otherwise(None)
    e = e.with_columns(cut.alias("landmark"), (pl.col("eday") * 24).cast(pl.Utf8).alias("hpf")).drop_nulls("landmark")
    runlm.append(e.select("acc", pl.lit("mus_musculus").alias("species"), "landmark", "hpf"))
RL = pl.concat(runlm)
RL.write_parquet(OUT / "run_landmarks.parquet")
counts = RL.group_by("species", "landmark").len().pivot(on="landmark", index="species", values="len").fill_null(0)
print(counts)

# ---- species x landmark mean expression (single-copy genes mapped to human)
# all orthologs, copies summed per human gene (single-copy only would leave ~3.7k genes in X. laevis)
orth = pl.read_parquet("data/evo/orthologs.parquet")
prof = {}
for sp in RL["species"].unique():
    r = RL.filter(pl.col("species") == sp)
    ok = r.group_by("landmark").len().filter(pl.col("len") >= MIN_RUNS)["landmark"].to_list()
    r = r.filter(pl.col("landmark").is_in(ok))
    if r["landmark"].n_unique() < 3:
        continue
    con = A.connect(Path(f"/scratch/{Path.home().name}_loganome_hg/{sp}"), threads=8, memory="30GB")
    con.register("r", r.select("acc", "landmark").to_arrow())
    con.register("n", r.group_by("landmark").len().to_arrow())
    x = pl.from_arrow(con.execute(f"""
        WITH s AS (SELECT g.acc, g.gene_id, g.w FROM read_parquet('data/v1/agg/{sp}/gene_sums.parquet') g SEMI JOIN r USING (acc)),
             t AS (SELECT acc, sum(w) AS tot FROM s GROUP BY 1)
        SELECT s.gene_id, r.landmark, sum(1e6 * s.w / t.tot) / any_value(n.len) AS cpm
        FROM s JOIN t USING (acc) JOIN r USING (acc) JOIN n USING (landmark) GROUP BY 1, 2""").to_arrow_table())
    o = orth.filter(pl.col("species") == sp).select("human_gene", pl.col("gene").alias("gene_id"))
    j = x.join(o, on="gene_id")
    if j.height == 0:
        print(sp, "no orthologs; skipped", flush=True)
        continue
    prof[sp] = j.pivot(on="landmark", index="human_gene", values="cpm", aggregate_function="sum").fill_null(0)
    print(sp, [l for l in LM if l in prof[sp].columns], flush=True)

# ---- (a) cross-species landmark similarity
rows = []
for a, b in itertools.combinations(sorted(prof), 2):
    # centre each species over the landmarks both have, so the matched comparison is not confounded by different stage sets
    la = lb = [l for l in LM if l in prof[a].columns and l in prof[b].columns]
    if len(la) < 3:
        continue
    m = prof[a].join(prof[b].rename({l: l + "_b" for l in lb}), on="human_gene")
    Xa = np.log1p(m.select(la).to_numpy()); Xb = np.log1p(m.select([l + "_b" for l in lb]).to_numpy())
    keep = (Xa.max(1) > np.log1p(5)) & (Xb.max(1) > np.log1p(5))
    Xa = Xa[keep] - Xa[keep].mean(1, keepdims=True); Xb = Xb[keep] - Xb[keep].mean(1, keepdims=True)
    for i, li in enumerate(la):
        for j, lj in enumerate(lb):
            rows.append((a, b, li, lj, float(np.corrcoef(Xa[:, i], Xb[:, j])[0, 1]), int(keep.sum())))
S = pl.DataFrame(rows, orient="row", schema=["a", "b", "landmark_a", "landmark_b", "r", "genes"])
S.write_csv(OUT / "similarity.tsv", separator="\t")
# specificity: matched-stage r minus the mean r of that stage with the other species' other stages
spec = S.join(S.filter(pl.col("landmark_a") != pl.col("landmark_b")).group_by("a", "b", "landmark_a").agg(pl.col("r").mean().alias("r_off")), on=["a", "b", "landmark_a"]) \
        .filter(pl.col("landmark_a") == pl.col("landmark_b")).with_columns((pl.col("r") - pl.col("r_off")).alias("specificity"))
diag = spec.group_by("landmark_a").agg(pl.col("r").mean().alias("mean_r"), pl.col("specificity").mean(), pl.len().alias("pairs")) \
        .with_columns(pl.col("landmark_a").replace_strict({l: i for i, l in enumerate(LM)}).alias("o")).sort("o")

# ---- (b) transcriptome age index
h = evo.read_compara("data/evo/compara/homo_sapiens.homologies.tsv.gz")
strata = [("saccharomyces_cerevisiae", 1), ("drosophila_melanogaster", 2), ("caenorhabditis_elegans", 2), ("ciona_intestinalis", 3), ("ciona_savignyi", 3),
          ("petromyzon_marinus", 4), ("eptatretus_burgeri", 4), ("callorhinchus_milii", 5), ("lepisosteus_oculatus", 6), ("danio_rerio", 6)]
ps = {}
for spn, k in strata:
    for g in h.filter(pl.col("other_species") == spn)["gene"].unique():
        ps[g] = min(ps.get(g, 99), k)
tai = []
for sp, d in prof.items():
    d2 = d.with_columns(pl.col("human_gene").replace_strict(ps, default=None).alias("ps")).drop_nulls("ps")
    for l in [l for l in LM if l in d.columns]:
        e = d2[l].to_numpy(); s = d2["ps"].to_numpy()
        tai.append((sp, l, float((s * e).sum() / e.sum()), int((e > 0).sum())))
TA = pl.DataFrame(tai, orient="row", schema=["species", "landmark", "tai", "genes"])
TA.write_csv(OUT / "tai.tsv", separator="\t")
json.dump({"run_counts": counts.to_dicts(), "matched_landmark_similarity": diag.to_dicts(),
           "tai": TA.to_dicts(), "strata_genes": {k: sum(1 for v in ps.values() if v == k) for k in sorted(set(ps.values()))}}, open(OUT / "stats.json", "w"), indent=1)
lmo = {l: i for i, l in enumerate(LM)}
TA2 = TA.with_columns(pl.col("landmark").replace_strict(lmo).alias("o"))
p = (ggplot(TA2, aes("reorder(landmark, o)", "tai", group="species", color="species")) + geom_line(size=0.5) + geom_point(size=1)
     + labs(x="", y="Transcriptome age index (lower = older)", title="b") + THEME + theme(legend_position="right"))
p.save(FIG / "evo_hourglass_tai.pdf", width=4.2, height=2.6, verbose=False)
S2 = S.filter(pl.col("landmark_a") == pl.col("landmark_b")).with_columns(pl.col("landmark_a").replace_strict(lmo).alias("o"), pl.concat_str(["a", "b"], separator=" vs ").alias("pair"))
p = (ggplot(S2, aes("reorder(landmark_a, o)", "r", group="pair")) + geom_line(size=0.3, alpha=0.5, color="#8a93b5") + geom_point(size=0.6, color="#2f5fd0")
     + labs(x="", y="Cross-species correlation at matched stage", title="a") + THEME)
p.save(FIG / "evo_hourglass_similarity.pdf", width=3.2, height=2.6, verbose=False)
print(diag); print(TA)
