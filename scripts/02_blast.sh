#!/usr/bin/env bash
######## AhmedFikry90 ########
# Step 2 - BLASTp with DEFAULT settings (BLOSUM62, e-value 10, ...), query proteins vs target proteins.
# Usage: 02_blast.sh <query.fasta> <targets.fasta> <out.tsv>
set -euo pipefail
QUERY="${1:?query}"; DB_FASTA="${2:?targets}"; OUT="${3:?out}"
DBDIR="$(dirname "$OUT")/blastdb"; mkdir -p "$DBDIR"
makeblastdb -in "$DB_FASTA" -dbtype prot -out "$DBDIR/targets" >/dev/null
echo "[02] blastp (default settings)"
blastp -query "$QUERY" -db "$DBDIR/targets" \
  -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle" \
  -out "$OUT"
echo "[02] $(wc -l < "$OUT") HSPs -> ${OUT}"
