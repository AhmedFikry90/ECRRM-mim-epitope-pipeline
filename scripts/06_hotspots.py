#!/usr/bin/env python3
######## AhmedFikry90 ########
"""Step 6 - select COMBINED HOTSPOT peptides per protein.

Within every non-gap region, residues are marked
  * MHC-I  : covered by a 9/10-mer with percentile rank <= --mhci-rank
  * MHC-II : covered by a 15-mer  with percentile rank <= --mhcii-rank
A hotspot = a contiguous stretch (>= --min-hotspot) where BOTH are true on the query (CNS) protein.
It is "shared" to the extent the same stretch is also an MHC-I+II hotspot in the viral
sequence. Hotspots from different viral hits are merged per query protein (by coordinates).
"""
import argparse

import pandas as pd

from mimicry_utils import rank_column, read_fasta


def binder_table(pred, thr):
    rc = rank_column(pred)
    p = pred[pred[rc] <= thr]
    d = {}
    for seq, g in p.groupby("input_sequence"):
        d[seq] = list(zip(g["start"].astype(int), g["end"].astype(int), g["allele"], g[rc]))
    return d


def mask(binders, seq):
    m = [False] * len(seq)
    for s, e, _, _ in binders.get(seq, []):
        for i in range(s - 1, min(e, len(seq))):
            m[i] = True
    return m


def runs(flags, min_len):
    out, start = [], None
    for i, f in enumerate(flags + [False]):
        if f and start is None:
            start = i
        elif not f and start is not None:
            if i - start >= min_len:
                out.append((start, i - 1))
            start = None
    return out


def overlap_info(binders, seq, a, b):
    hits = [(al, r) for s, e, al, r in binders.get(seq, []) if s - 1 <= b and e - 1 >= a]
    return sorted({al for al, _ in hits}), (min(r for _, r in hits) if hits else None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--regions", required=True)
    ap.add_argument("--mhci", required=True)
    ap.add_argument("--mhcii", required=True)
    ap.add_argument("--query-fasta", required=True)
    ap.add_argument("--bcell", default=None)
    ap.add_argument("--mhci-rank", type=float, default=1.0)
    ap.add_argument("--mhcii-rank", type=float, default=10.0)
    ap.add_argument("--min-hotspot", type=int, default=9)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()

    reg = pd.read_csv(a.regions, sep="\t")
    bi = binder_table(pd.read_csv(a.mhci, sep="\t"), a.mhci_rank)
    bii = binder_table(pd.read_csv(a.mhcii, sep="\t"), a.mhcii_rank)
    qfa = read_fasta(a.query_fasta)

    rows = []
    for _, r in reg.iterrows():
        qs, ss = r["query_seq"], r["subject_seq"]
        qm = [x and y for x, y in zip(mask(bi, qs), mask(bii, qs))]
        sm = [x and y for x, y in zip(mask(bi, ss), mask(bii, ss))]
        for lo, hi in runs(qm, a.min_hotspot):
            ai, ri = overlap_info(bi, qs, lo, hi)
            aii, rii = overlap_info(bii, qs, lo, hi)
            vi, _ = overlap_info(bi, ss, lo, hi)
            vii, _ = overlap_info(bii, ss, lo, hi)
            rows.append({
                "query_id": r["query_id"], "subject_id": r["subject_id"], "subject_desc": r["subject_desc"],
                "q_start": r["q_start"] + lo, "q_end": r["q_start"] + hi,
                "s_start": r["s_start"] + lo, "s_end": r["s_start"] + hi,
                "query_hotspot": qs[lo:hi + 1], "subject_hotspot": ss[lo:hi + 1],
                "length": hi - lo + 1,
                "identity": round(sum(x == y for x, y in zip(qs[lo:hi + 1], ss[lo:hi + 1])) / (hi - lo + 1), 3),
                "shared_with_target_frac": round(sum(sm[lo:hi + 1]) / (hi - lo + 1), 3),
                "mhci_alleles_query": ";".join(ai), "mhci_best_rank_query": ri,
                "mhcii_alleles_query": ";".join(aii), "mhcii_best_rank_query": rii,
                "mhci_alleles_target": ";".join(vi), "mhcii_alleles_target": ";".join(vii),
            })

    per_hit = pd.DataFrame(rows)
    if per_hit.empty:
        raise SystemExit("[06] no combined MHC-I + MHC-II hotspots; relax --mhci-rank/--mhcii-rank/--min-hotspot")
    per_hit = per_hit.sort_values(["query_id", "shared_with_target_frac", "identity"], ascending=[True, False, False])
    per_hit.to_csv(f"{a.outdir}/hotspots_per_hit.tsv", sep="\t", index=False)

    bc = pd.read_csv(a.bcell, sep="\t") if a.bcell else None
    merged = []
    for qid, g in per_hit.groupby("query_id"):
        cur = None
        for _, h in g.sort_values("q_start").iterrows():
            if cur and h["q_start"] <= cur["end"]:
                cur["end"] = max(cur["end"], h["q_end"])
                cur["hits"].append(h)
            else:
                if cur:
                    merged.append(cur)
                cur = {"qid": qid, "start": h["q_start"], "end": h["q_end"], "hits": [h]}
        if cur:
            merged.append(cur)

    final = []
    for m in merged:
        hs = pd.DataFrame(m["hits"])
        pep = qfa[m["qid"]][m["start"] - 1:m["end"]]
        row = {
            "query_id": m["qid"], "start": m["start"], "end": m["end"], "length": len(pep),
            "hotspot_peptide": pep,
            "n_supporting_hits": hs["subject_id"].nunique(),
            "supporting_targets": ";".join(sorted(hs["subject_id"].unique())),
            "best_target_peptide": hs.sort_values(["shared_with_target_frac", "identity"], ascending=False)["subject_hotspot"].iloc[0],
            "max_identity": hs["identity"].max(),
            "max_shared_with_target_frac": hs["shared_with_target_frac"].max(),
            "mhci_alleles": ";".join(sorted(set(";".join(hs["mhci_alleles_query"]).split(";")) - {""})),
            "mhcii_alleles": ";".join(sorted(set(";".join(hs["mhcii_alleles_query"]).split(";")) - {""})),
            "mhci_best_rank": hs["mhci_best_rank_query"].min(),
            "mhcii_best_rank": hs["mhcii_best_rank_query"].min(),
        }
        if bc is not None:
            sub = bc[(bc["role"] == "query") & (bc["protein_id"] == m["qid"])]
            pc = next((c for c in sub.columns if c in ("position", "start")), None)
            sc = next((c for c in sub.columns if "score" in c), None)
            reg_ = sub[(sub[pc] >= m["start"]) & (sub[pc] <= m["end"])]
            row["bcell_mean_score"] = round(reg_[sc].mean(), 3) if len(reg_) else None
            ac = next((c for c in sub.columns if "assign" in c), None)
            if ac and len(reg_):
                row["bcell_frac_epitope"] = round((reg_[ac].astype(str).str.upper() == "E").mean(), 3)
        final.append(row)

    fin = pd.DataFrame(final).sort_values(["query_id", "n_supporting_hits", "max_shared_with_target_frac"],
                                          ascending=[True, False, False])
    fin.to_csv(f"{a.outdir}/hotspots_per_protein.tsv", sep="\t", index=False)

    cols = ["query_id", "start", "end", "hotspot_peptide", "n_supporting_hits", "max_identity",
            "max_shared_with_target_frac", "mhci_best_rank", "mhcii_best_rank"]
    with open(f"{a.outdir}/summary.md", "w") as fh:
        fh.write("# Combined MHC-I + MHC-II hotspot peptides per protein\n\n")
        try:
            fh.write(fin[cols].to_markdown(index=False))
        except ImportError:
            fh.write(fin[cols].to_string(index=False))
        fh.write("\n")
    print(f"[06] {len(fin)} hotspot peptides in {fin['query_id'].nunique()} proteins -> {a.outdir}/hotspots_per_protein.tsv")
    print(fin[cols].to_string(index=False))


if __name__ == "__main__":
    main()
