"""Fetch BioProject titles and descriptions from NCBI E-utilities for all v1 BioProjects.
Output: results/bioproject_titles.tsv.gz (bioproject, title, description)."""
import gzip
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

import polars as pl

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
out = Path("results/bioproject_titles.tsv.gz")
accs = sorted(set(pl.read_parquet("results/loganome_v1_runs.parquet", columns=["bioproject"])["bioproject"].drop_nulls()))
done = set(pl.read_csv(out, separator="\t")["bioproject"]) if out.exists() else set()
todo = [a for a in accs if a not in done]
print(len(accs), "projects;", len(todo), "to fetch")


def get(url, data):
    for i in range(5):
        try:
            return json.load(urllib.request.urlopen(url, urllib.parse.urlencode(data).encode(), timeout=60))
        except Exception as e:  # transient HTTP errors / rate limits
            print("retry", i, e)
            time.sleep(3 * (i + 1))
    raise RuntimeError(url)


rows = []
for k in range(0, len(todo), 150):
    chunk = todo[k:k + 150]
    ids = get(E + "esearch.fcgi", {"db": "bioproject", "term": " OR ".join(f"{a}[PRJA]" for a in chunk), "retmax": 500,
                                   "retmode": "json", "tool": "loganome"})["esearchresult"]["idlist"]
    time.sleep(0.4)
    if ids:
        res = get(E + "esummary.fcgi", {"db": "bioproject", "id": ",".join(ids), "retmode": "json", "tool": "loganome"})["result"]
        rows += [{"bioproject": res[i]["project_acc"], "title": res[i].get("project_title", "").replace("\t", " ").replace("\n", " "),
                  "description": res[i].get("project_description", "").replace("\t", " ").replace("\n", " ")[:2000]} for i in res["uids"]]
    time.sleep(0.4)
    if k % 1500 == 0:
        print(k, len(rows), flush=True)
new = pl.DataFrame(rows, schema={"bioproject": pl.Utf8, "title": pl.Utf8, "description": pl.Utf8})
allr = pl.concat([pl.read_csv(out, separator="\t", infer_schema=False), new]) if out.exists() else new
with gzip.open(out, "wt") as f:
    allr.unique("bioproject").sort("bioproject").write_csv(f, separator="\t")
print("written", allr.height)
