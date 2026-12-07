"""NCBI taxonomy helpers: roll taxids (strain, subspecies, isolate) up to species."""
from pathlib import Path

import polars as pl


def load_nodes(taxdump_dir: str | Path) -> pl.DataFrame:
    """Read nodes.dmp -> columns tax_id, parent_id, rank."""
    rows = []
    with open(Path(taxdump_dir) / "nodes.dmp") as f:
        for line in f:
            p = line.split("\t|\t", 3)
            rows.append((int(p[0]), int(p[1]), p[2]))
    return pl.DataFrame(rows, schema=["tax_id", "parent_id", "rank"], orient="row")


def load_scientific_names(taxdump_dir: str | Path) -> dict[int, str]:
    names = {}
    with open(Path(taxdump_dir) / "names.dmp") as f:
        for line in f:
            p = line.rstrip("\t|\n").split("\t|\t")
            if p[3] == "scientific name":
                names[int(p[0])] = p[1]
    return names


def species_map(nodes: pl.DataFrame, tax_ids, ranks=("species",)) -> dict[int, int | None]:
    """Map each taxid to its nearest ancestor (inclusive) whose rank is in `ranks`.

    Taxids above species level (e.g. genus) or missing from the dump map to None.
    """
    parent = dict(zip(nodes["tax_id"].to_list(), nodes["parent_id"].to_list()))
    rank = dict(zip(nodes["tax_id"].to_list(), nodes["rank"].to_list()))
    out = {}
    for t in set(tax_ids):
        cur, hit = t, None
        while cur in parent:
            if rank[cur] in ranks:
                hit = cur
                break
            if parent[cur] == cur:
                break
            cur = parent[cur]
        out[t] = hit
    return out


def lineage_has(nodes: pl.DataFrame, tax_ids, ancestor: int) -> dict[int, bool]:
    """For each taxid, whether `ancestor` is in its lineage."""
    parent = dict(zip(nodes["tax_id"].to_list(), nodes["parent_id"].to_list()))
    out = {}
    for t in set(tax_ids):
        cur, hit = t, False
        while cur in parent:
            if cur == ancestor:
                hit = True
                break
            if parent[cur] == cur:
                break
            cur = parent[cur]
        out[t] = hit
    return out


VERTEBRATE_CLASSES = [(40674, "Mammal"), (8782, "Bird"), (7898, "Ray-finned fish"), (8292, "Amphibian")]


def vertebrate_class(nodes: pl.DataFrame, taxids: list) -> dict:
    """taxid -> Mammal / Bird / Ray-finned fish / Amphibian (absent if none applies)."""
    cls = {}
    for anc, lab in VERTEBRATE_CLASSES:
        for t, hit in lineage_has(nodes, taxids, anc).items():
            if hit:
                cls.setdefault(t, lab)
    return cls
