#!/usr/bin/env bash

# USAGE
# ./scripts/download/01_download_progenoms.sh
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd -- "$SCRIPT_DIR/../.." && pwd)"
OUT="$ROOT_DIR/data/progenomes4"
BASE="https://progenomes.embl.de/data"
REFRESH=0
FUNCTIONAL=0
for arg in "$@"; do
    case "$arg" in
        --refresh) REFRESH=1 ;;
        --functional) FUNCTIONAL=1 ;;
        *) echo "Usage: $0 [--refresh] [--functional]" >&2; exit 2 ;;
    esac
done
for cmd in curl gzip; do
    command -v "$cmd" >/dev/null || { echo "[ERROR] Missing command: $cmd" >&2; exit 1; }
done
mkdir -p "$OUT"
rm -f -- "$OUT/.complete"

files=(
    pg4_ANI_clustering.tsv.gz
    pg4_representatives_for_each_ANI_cluster.tsv.gz
    pg4_consensus_gtdb_taxonomy_per_ani_cluster.tsv.gz
    pg4_ncbi_taxonomy.tsv.gz
    pg4_highly_important_strains.tsv.gz
    pg4_excluded_genomes.txt.gz
)
if [[ "$FUNCTIONAL" == 1 ]]; then
    files+=(pg4_eggnog_representatives.tsv.gz)
fi

for file in "${files[@]}"; do
    target="$OUT/$file"
    tmp="$target.part"
    if [[ -s "$target" && "$REFRESH" == 0 ]]; then
        echo "[SKIP] $file"
        continue
    fi
    echo "[DOWNLOAD] $file"
    rm -f -- "$tmp"
    curl --fail --location --retry 5 --connect-timeout 30 --output "$tmp" "$BASE/$file"
    [[ -s "$tmp" ]] || { echo "[ERROR] Empty download: $file" >&2; exit 1; }
    gzip -t -- "$tmp"
    mv -f -- "$tmp" "$target"
done

date -u +%FT%TZ > "$OUT/.complete"
echo "[DONE] $OUT"
