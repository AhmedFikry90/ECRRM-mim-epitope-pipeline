#!/usr/bin/env bash
# Molecular-mimicry pipeline
######## AhmedFikry90 ########
#  1 Proteins : CNS query proteins (UniProt/NCBI) + target proteomes by taxon ID (EBV, herpesviruses ...)
#  2 BLASTp   : default settings, query vs targets
#  3 Align    : Clustal Omega, keep non-gap regions
#  4 Predict  : IEDB MHC-I 9/10-mers, MHC-II 15-mers (+ optional B-cell)
#  5 Select   : combined hotspot peptides per protein
set -euo pipefail

usage() {
cat <<USAGE
Usage: $0 (-a accessions.txt | -q proteins.fasta) -t TAXIDS [options]

Input (one of):
  -a FILE   list of query protein accessions (UniProt / NCBI), one per line
  -q FILE   query proteins as FASTA
Required:
  -t LIST   comma-separated NCBI taxon IDs of target organisms, e.g. 10376,10292
            (10376 = Epstein-Barr virus / HHV-4, 10292 = Herpesviridae)
Options:
  -o DIR    output directory                                [results]
  -r        reviewed (Swiss-Prot) target proteins only (much smaller database)
  -k INT    BLAST hits per query protein to align           [5]
  -l INT    min length of a non-gap region                  [9]
  -i FLOAT  min identity of a non-gap region (0-1)          [0.0]
  -m FLOAT  MHC-I  percentile-rank cut-off                  [1.0]
  -d FLOAT  MHC-II percentile-rank cut-off                  [10.0]
  -H INT    min hotspot length                              [9]
  -B        skip B-cell (BepiPred) annotation
  -h        help
USAGE
}

OUT=results; REV=no; TOPK=5; MINLEN=9; MINID=0.0; MI=1.0; MII=10.0; HOT=9; BCELL=yes
while getopts "a:q:t:o:rk:l:i:m:d:H:Bh" o; do
  case $o in
    a) ACC=$OPTARG;; q) QUERY=$OPTARG;; t) TAXIDS=$OPTARG;; o) OUT=$OPTARG;; r) REV=yes;;
    k) TOPK=$OPTARG;; l) MINLEN=$OPTARG;; i) MINID=$OPTARG;; m) MI=$OPTARG;; d) MII=$OPTARG;;
    H) HOT=$OPTARG;; B) BCELL=no;; h) usage; exit 0;; *) usage; exit 1;;
  esac
done
[[ -z "${TAXIDS:-}" || ( -z "${ACC:-}" && -z "${QUERY:-}" ) ]] && { usage; exit 1; }

for t in curl blastp makeblastdb clustalo python3; do
  command -v "$t" >/dev/null || { echo "Missing dependency: $t (conda env create -f environment.yml)" >&2; exit 1; }
done

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; S="$HERE/scripts"; C="$HERE/config"
mkdir -p "$OUT"
QFA="$OUT/query_proteins.fasta"; TFA="$OUT/target_proteins.fasta"

# 1 Proteins
if [[ -n "${ACC:-}" ]]; then bash "$S/00_fetch_queries.sh" "$ACC" "$QFA"; else cp "$QUERY" "$QFA"; fi
bash "$S/01_fetch_proteome.sh" "$TAXIDS" "$TFA" "$REV"
# 2 BLASTp
bash "$S/02_blast.sh" "$QFA" "$TFA" "$OUT/blast_hits.tsv"
# 3 Clustal Omega + non-gap regions
python3 "$S/03_align_regions.py" --blast "$OUT/blast_hits.tsv" --query-fasta "$QFA" --proteome-fasta "$TFA" \
        --outdir "$OUT" --top-hits "$TOPK" --min-region-len "$MINLEN" --min-region-identity "$MINID"
# 4 Predict (IEDB)
python3 "$S/04_predict_mhc.py" --regions "$OUT/regions.tsv" --tool mhci  --alleles "$C/mhci_alleles.txt"  --lengths 9,10 --out "$OUT/mhci_predictions.tsv"
python3 "$S/04_predict_mhc.py" --regions "$OUT/regions.tsv" --tool mhcii --alleles "$C/mhcii_alleles.txt" --lengths 15   --out "$OUT/mhcii_predictions.tsv"
BARG=()
if [[ "$BCELL" == "yes" ]]; then
  python3 "$S/05_predict_bcell.py" --regions "$OUT/regions.tsv" --query-fasta "$QFA" --proteome-fasta "$TFA" \
          --query-only --out "$OUT/bcell_predictions.tsv"
  BARG=(--bcell "$OUT/bcell_predictions.tsv")
fi
# 5 Select hotspots
python3 "$S/06_hotspots.py" --regions "$OUT/regions.tsv" --mhci "$OUT/mhci_predictions.tsv" \
        --mhcii "$OUT/mhcii_predictions.tsv" --query-fasta "$QFA" "${BARG[@]}" \
        --mhci-rank "$MI" --mhcii-rank "$MII" --min-hotspot "$HOT" --outdir "$OUT"
echo "Done -> $OUT/hotspots_per_protein.tsv, $OUT/summary.md"
