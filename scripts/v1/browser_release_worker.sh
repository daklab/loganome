#!/bin/bash
# Assemble and upload genome-browser releases for species in data/v1/browser/release_todo.txt,
# claiming each species atomically (data/v1/browser/rel_claims/<prod>) so several workers can run.
cd "$(dirname "$0")/../.."
while read -r P; do
  [ -f "data/v1/browser_release/$P/UPLOADED" ] && continue
  mkdir "data/v1/browser/rel_claims/$P" 2>/dev/null || continue
  ~/venv/loganrna/bin/python scripts/v1/browser_assemble.py "$P" && ~/venv/loganrna/bin/python scripts/v1/upload_hf.py browser "$P" \
    && touch "data/v1/browser_release/$P/UPLOADED" && echo "released $P" || echo "FAILED $P"
  rm -rf "/scratch/$(whoami)_loganome_gba/$P"
done < <(tac data/v1/browser/release_todo.txt)
