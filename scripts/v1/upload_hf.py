"""Upload the portal data and genome-browser release to the Hugging Face dataset Knowles-Lab/loganome.
usage: upload_hf.py [portal|browser|expr|splice|all] [species ...]
portal: portal/data/*.json -> portal/; browser: data/v1/browser_release/<prod>/ -> browser/<prod>/.
Uses the token in the local Hugging Face cache; one commit per species."""
import sys
from pathlib import Path

from huggingface_hub import HfApi

REPO = "Knowles-Lab/loganome"
what = sys.argv[1] if len(sys.argv) > 1 else "all"
species = sys.argv[2:]
api = HfApi()
api.create_repo(REPO, repo_type="dataset", exist_ok=True, private=False)
if what in ("portal", "all"):
    api.upload_folder(repo_id=REPO, repo_type="dataset", folder_path="portal/data", path_in_repo="portal",
                      allow_patterns=["*.json"], commit_message="Portal data")
if what in ("expr", "splice"):  # only the expression or splicing summaries of each species
    for d in sorted(Path("data/v1/browser_release").iterdir()):
        if (species and d.name not in species) or not (d / what / "meta.json").exists():
            continue
        api.upload_folder(repo_id=REPO, repo_type="dataset", folder_path=str(d / what), path_in_repo=f"browser/{d.name}/{what}",
                          commit_message=f"{what} summaries: {d.name}")
        print("uploaded", what, d.name, flush=True)
if what in ("browser", "all"):
    rel = Path("data/v1/browser_release")
    for d in sorted(rel.iterdir()):
        if species and d.name not in species:
            continue
        if not (d / "manifest.json").exists():
            continue
        api.upload_folder(repo_id=REPO, repo_type="dataset", folder_path=str(d), path_in_repo=f"browser/{d.name}",
                          commit_message=f"Genome browser: {d.name}")
        print("uploaded", d.name, flush=True)
