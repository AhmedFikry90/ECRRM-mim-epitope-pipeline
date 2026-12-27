# Molecular Mimicry Pipeline: CNS proteins vs EBV / herpesviruses

Finds regions of multiple sclerosis-linked CNS proteins that resemble viral proteins and selects the
**combined MHC-I + MHC-II hotspot peptides** in each protein (IEDB predictions).

```
1 Proteins  11 MS-linked CNS proteins (UniProt / NCBI IDs) + proteins of target taxa (EBV 10376, Herpesviridae 10292)
2 BLASTp    default settings, query vs target proteins
3 Align     Clustal Omega (query vs top hits) -> keep NON-GAP regions
4 Predict   IEDB MHC-I 9/10-mers, MHC-II 15-mers (+ BepiPred annotation)
5 Select    combined hotspot peptides per protein
```

## Install
```bash
git clone https://github.com/AhmedFikry90/ECRRM-mim-epitope-pipeline.git && cd ECRRM-mim-epitope-pipeline
conda env create -f environment.yml && conda activate mimicry
```

## Run
Put your 11 proteins in a file (UniProt or NCBI IDs, see `example/cns_accessions.txt`, replace with your own list), then:
```bash
./run_pipeline.sh -a example/cns_accessions.txt -t 10376,10292 -r -o results/ebv_herpes
# or with a FASTA of query proteins
./run_pipeline.sh -q my_proteins.fasta -t 10376 -o results/ebv
```
`-t` takes a comma-separated list of NCBI taxon IDs (child taxa are included by UniProt). Use `-r` (Swiss-Prot only)
for a quick run; without it, Herpesviridae is a very large database.

| flag | meaning | default |
|---|---|---|
| `-a` / `-q` | accession list / FASTA of query proteins | – |
| `-t` | target taxon IDs | required |
| `-r` | reviewed targets only | off |
| `-k` | BLAST hits per protein to align | 5 |
| `-l` / `-i` | min length / identity of a non-gap region | 9 / 0.0 |
| `-m` / `-d` | MHC-I / MHC-II percentile-rank cut-off | 1 / 10 |
| `-H` | min hotspot length | 9 |
| `-B` | skip B-cell annotation | off |

## Method details
* **BLASTp**: default parameters; only the best HSP per query/target pair is used, top `-k` targets per protein by bit-score.
* **Clustal Omega**: full-length pairwise alignment (query + hit). A *non-gap region* is a stretch where both sequences
  have a residue in every column (≥ `-l`). Identity of each region is reported (filter with `-i`).
* **Prediction** (IEDB, `recommended` method): MHC-I 9- and 10-mers (27-allele reference panel), MHC-II 15-mers (7-allele
  reference panel, edit `config/*.txt`). Both the CNS and the viral side of each region are predicted.
* **Hotspot**: residues covered by an MHC-I binder (rank ≤ `-m`) **and** an MHC-II binder (rank ≤ `-d`) on the CNS protein,
  contiguous ≥ `-H`. `shared_with_target_frac` = fraction of the hotspot that is also an MHC-I+II hotspot in the viral
  sequence (the mimicry signal). Overlapping hotspots from different viral hits are merged per protein.

## Outputs
| file | content |
|---|---|
| `blast_hits.tsv`, `alignments/` | BLAST HSPs, Clustal Omega alignments |
| `regions.tsv` | all non-gap regions (query + target peptide, coordinates, identity) |
| `mhci_predictions.tsv`, `mhcii_predictions.tsv`, `bcell_predictions.tsv` | raw IEDB output |
| `hotspots_per_hit.tsv` | hotspots per CNS protein/virus protein pair |
| **`hotspots_per_protein.tsv`** | final combined hotspot peptides per protein (alleles, ranks, supporting viral proteins, B-cell score) |
| `summary.md` | table of the final peptides |

## Notes
* Needs internet (UniProt, NCBI, IEDB). IEDB legacy endpoint is set by `IEDB_BASE` in `scripts/mimicry_utils.py`.
* Long non-gap regions mean many IEDB calls; use `-i 0.3` (or `-k 3`) to reduce the load.
* Predictions are computational and need experimental validation. Cite BLAST+, Clustal Omega and IEDB.
* `python tests/test_offline.py` runs region extraction + hotspot selection on mock data.
