#!/usr/bin/env python3
######## AhmedFikry90 ########
"""Step 4 - IEDB MHC-I (9/10-mers) or MHC-II (15-mers) binding prediction for every
non-gap region (query side AND the matching viral side). Each unique region sequence is
submitted once; IEDB scans all k-mers inside it.
"""
import argparse
import sys

import pandas as pd

from mimicry_utils import iedb_post, parse_table, read_alleles


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--regions", required=True)
    ap.add_argument("--tool", choices=["mhci", "mhcii"], required=True)
    ap.add_argument("--alleles", required=True)
    ap.add_argument("--lengths", default=None, help="default: 9,10 (mhci) / 15 (mhcii)")
    ap.add_argument("--method", default="recommended")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    lengths = [int(x) for x in (a.lengths or ("9,10" if a.tool == "mhci" else "15")).split(",")]
    alleles = read_alleles(a.alleles)
    reg = pd.read_csv(a.regions, sep="\t")
    seqs = sorted(set(reg["query_seq"]) | set(reg["subject_seq"]))
    seqs = [s for s in seqs if len(s) >= min(lengths)]
    print(f"[{a.tool}] {len(seqs)} unique region sequences, {len(alleles)} alleles, lengths={lengths}")

    allele_list = [al for al in alleles for _ in lengths]          # IEDB wants one length per allele entry
    length_list = [str(ln) for _ in alleles for ln in lengths]

    frames = []
    for i, seq in enumerate(seqs, 1):
        print(f"  ({i}/{len(seqs)}) {len(seq)} aa", file=sys.stderr)
        df = parse_table(iedb_post(a.tool, {"method": a.method, "sequence_text": seq,
                                            "allele": ",".join(allele_list),
                                            "length": ",".join(length_list)}))
        df.insert(0, "input_sequence", seq)
        frames.append(df)
    if not frames:
        raise SystemExit(f"[{a.tool}] nothing to predict")
    pd.concat(frames, ignore_index=True).to_csv(a.out, sep="\t", index=False)
    print(f"[{a.tool}] -> {a.out}")


if __name__ == "__main__":
    main()
