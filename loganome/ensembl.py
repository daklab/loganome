"""Ensembl / Ensembl Genomes species lists."""
from pathlib import Path

import polars as pl

EV_URL = "https://ftp.ensembl.org/pub/current/species_EnsemblVertebrates.txt"
EG_URL = "https://ftp.ensemblgenomes.ebi.ac.uk/pub/current/species.txt"


def load_species(ensembl_dir: str | Path, drop_divisions=("EnsemblBacteria",)) -> pl.DataFrame:
    """Concatenate the vertebrate and Ensembl Genomes species tables (one row per genome)."""
    d = Path(ensembl_dir)
    frames = []
    for fn in ("ev_species.txt", "eg_species.txt"):
        df = pl.read_csv(
            d / fn, separator="\t", quote_char=None, infer_schema=False, truncate_ragged_lines=True
        ).rename({"#name": "name"})
        frames.append(df.select("name", "species", "division", "taxonomy_id", "assembly",
                                "assembly_accession", "genebuild"))
    df = pl.concat(frames).with_columns(pl.col("taxonomy_id").cast(pl.Int64))
    return df.filter(~pl.col("division").is_in(list(drop_divisions)))


def load_rapid_release(ensembl_dir: str | Path) -> pl.DataFrame:
    """Ensembl Rapid Release genomes (species_metadata.json), one row per assembly/geneset."""
    import json
    rec = json.load(open(Path(ensembl_dir) / "species_metadata.json"))
    df = pl.DataFrame(rec, infer_schema_length=None)
    return df.select(
        pl.col("species").alias("name"),
        pl.col("ensembl_production_name").alias("species"),
        pl.lit("RapidRelease").alias("division"),
        pl.col("taxonomy_id").cast(pl.Int64),
        pl.col("assembly_name").alias("assembly"),
        "assembly_accession",
        pl.col("geneset").alias("genebuild"),
    )
