#!/usr/bin/env bash
set -euo pipefail
# Run from repository root. Requires datasets, skani, python3, unzip.
work=${1:-ham_workdir}
threads=${THREADS:-8}
mkdir -p "$work"
for tool in datasets skani python3 unzip; do command -v "$tool" >/dev/null; done
{ date -u; datasets version; skani --version; } > "$work/versions.txt"
for project in PRJNA297499 PRJNA298674 PRJNA1011284; do
    dir="$work/$project"
    if [[ ! -f "$dir/.complete" ]]; then
        mkdir -p "$dir"
        datasets download genome accession "$project" --include genome --filename "$dir/genomes.zip"
        unzip -o "$dir/genomes.zip" -d "$dir"
        touch "$dir/.complete"
    fi
done
python3 scripts/catalogue_ham_genomes.py "$work"
skani dist --rl "$work/reference.list" --ql "$work/query.list" -t "$threads" -o "$work/ham_ani.tsv"
echo "Review $work/catalogue.tsv and $work/ham_ani.tsv; missing pairs are not zero ANI."
