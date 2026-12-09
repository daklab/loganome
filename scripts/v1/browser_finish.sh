#!/bin/bash
# Finish one species for the portal: genome-browser release (if not uploaded) and splicing summaries (if missing).
# usage: browser_finish.sh <prod>
set -euo pipefail
cd "$(dirname "$0")/../.."
P=$1
PY=~/venv/loganrna/bin/python
if [ ! -f "data/v1/browser_release/$P/UPLOADED" ]; then
  $PY scripts/v1/browser_assemble.py "$P"
  $PY scripts/v1/upload_hf.py browser "$P"
  touch "data/v1/browser_release/$P/UPLOADED"
fi
if [ ! -f "data/v1/browser_release/$P/splice/meta.json" ]; then
  $PY scripts/v1/browser_splicing.py "$P"
  $PY scripts/v1/upload_hf.py splice "$P"
fi
rm -rf "/scratch/$(whoami)_loganome_gba/$P" "/scratch/$(whoami)_loganome_splice/$P"
echo "finished $P"
