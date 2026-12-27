#!/usr/bin/env python3
######## AhmedFikry90 ########
"""Step 5 (optional) - linear B-cell epitope prediction (IEDB BepiPred) on full-length proteins.
Used only to annotate the final hotspot peptides."""
import argparse
import sys

import pandas as pd

from mimicry_utils import iedb_post, parse_table, read_fasta

MAX_LEN = 6000


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--regions", required=True)
    ap.add_argument("--query-fasta", required=True)
    ap.add_argument("--proteome-fasta", required=True)
    ap.add_argument("--query-only", action="store_true", help="skip the viral/target proteins")
    ap.add_argument("--method", default="Bepipred",
                    help="Bepipred | Bepipred-2.0 | Chou-Fasman | Emini | Karplus-Schulz | Kolaskar-Tongaonkar | Parker")
    ap.add_argument("--window-size", default="9")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    reg = pd.read_csv(a.regions, sep="\t")
    qseqs, pseqs = read_fasta(a.query_fasta), read_fasta(a.proteome_fasta)
    targets = {("query", q): qseqs[q] for q in reg["query_id"].unique()}
    if not a.query_only:
        targets.update({("subject", s): pseqs[s] for s in reg["subject_id"].unique()})

    frames = []
    for n, ((role, pid), seq) in enumerate(targets.items(), 1):
        if len(seq) > MAX_LEN:
            print(f"  [skip] {pid}: {len(seq)} aa", file=sys.stderr)
            continue
        print(f"  ({n}/{len(targets)}) {role} {pid}", file=sys.stderr)
        df = parse_table(iedb_post("bcell", {"method": a.method, "sequence_text": seq,
                                             "window_size": a.window_size}))
        df.insert(0, "role", role)
        df.insert(1, "protein_id", pid)
        frames.append(df)
    if not frames:
        raise SystemExit("[bcell] nothing predicted")
    pd.concat(frames, ignore_index=True).to_csv(a.out, sep="\t", index=False)
    print(f"[bcell] -> {a.out}")


if __name__ == "__main__":
    main()
