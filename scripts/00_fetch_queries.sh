#!/usr/bin/env bash
######## AhmedFikry90 ########
# Step 1a - fetch the query (CNS) proteins from UniProt / NCBI by accession.
# Usage: 00_fetch_queries.sh <accessions.txt> <out.fasta>
# Lines may carry '# comments'. NCBI IDs (NP_/XP_/YP_/WP_ or 3 letters + digits) go to NCBI,
# everything else goes to UniProt.
set -euo pipefail
LIST="${1:?accession list}"; OUT="${2:?out fasta}"
: > "$OUT"

IDS=$(sed 's/#.*//' "$LIST" | awk 'NF{print $1}')
NCBI=$(echo "$IDS" | grep -E '^(NP|XP|YP|WP)_|^[A-Z]{3}[0-9]{5,}' || true)
UNIP=$(echo "$IDS" | grep -Ev '^(NP|XP|YP|WP)_|^[A-Z]{3}[0-9]{5,}' || true)

if [[ -n "$UNIP" ]]; then
  echo "[00] UniProt: $(echo "$UNIP" | wc -l) accessions"
  curl -sS --fail --retry 3 -G "https://rest.uniprot.org/uniprotkb/accessions" \
       --data-urlencode "accessions=$(echo "$UNIP" | paste -sd, -)" \
       --data-urlencode "format=fasta" >> "$OUT"
fi
if [[ -n "$NCBI" ]]; then
  echo "[00] NCBI: $(echo "$NCBI" | wc -l) ids"
  curl -sS --fail --retry 3 -G "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi" \
       --data-urlencode "db=protein" --data-urlencode "rettype=fasta" --data-urlencode "retmode=text" \
       --data-urlencode "id=$(echo "$NCBI" | paste -sd, -)" >> "$OUT"
fi
echo "[00] $(grep -c '^>' "$OUT") query proteins -> $OUT"
