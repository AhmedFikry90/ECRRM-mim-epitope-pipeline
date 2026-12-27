#!/usr/bin/env bash
######## AhmedFikry90 ########
# Step 1b - download proteins of one or more taxa (comma-separated NCBI taxon IDs)
# from UniProt and merge them into one de-duplicated FASTA.
# Usage: 01_fetch_proteome.sh <taxids e.g. 10376,10292> <out.fasta> [reviewed_only: yes|no]
set -euo pipefail
TAXIDS="${1:?taxon ids}"; OUT="${2:?out fasta}"; REVIEWED="${3:-no}"
TMP="${OUT}.tmp"; : > "$TMP"

IFS=',' read -ra ARR <<< "$TAXIDS"
for TAX in "${ARR[@]}"; do
  Q="(taxonomy_id:${TAX})"
  [[ "$REVIEWED" == "yes" ]] && Q="${Q} AND (reviewed:true)"
  echo "[01] UniProt query: ${Q}"
  curl -sS --fail --retry 3 -G "https://rest.uniprot.org/uniprotkb/stream" \
       --data-urlencode "query=${Q}" --data-urlencode "format=fasta" \
       --data-urlencode "compressed=false" >> "$TMP"
done

# remove duplicated entries (a child taxon is also contained in its parent taxon)
awk '/^>/{split($1,a," "); keep=!(a[1] in seen); seen[a[1]]=1} keep' "$TMP" > "$OUT"
rm -f "$TMP"
N=$(grep -c '^>' "$OUT" || true)
[[ "$N" -gt 0 ]] || { echo "[01] ERROR: no sequences downloaded; check taxon IDs" >&2; exit 1; }
echo "[01] ${N} unique target proteins -> ${OUT}"
