#!/usr/bin/env python3
######## AhmedFikry90 ########
"""Step 3 - Clustal Omega pairwise alignment of each query protein with its top BLAST hits,
then keep only the NON-GAP regions (stretches where both sequences have a residue in
every alignment column).
"""
import argparse
import csv
import os
import subprocess

from mimicry_utils import read_fasta, safe_id

BLAST_COLS = ("qseqid sseqid pident length mismatch gapopen qstart qend sstart send "
              "evalue bitscore stitle").split()


def top_hits(blast_file, top_k, max_evalue):
    """Best HSP per (query, subject); keep the top_k subjects per query by bit-score."""
    best = {}
    with open(blast_file) as fh:
        for rec in csv.reader(fh, delimiter="\t"):
            if len(rec) < len(BLAST_COLS):
                continue
            r = dict(zip(BLAST_COLS, rec[:len(BLAST_COLS)]))
            if float(r["evalue"]) > max_evalue:
                continue
            key = (r["qseqid"], r["sseqid"])
            if key not in best or float(r["bitscore"]) > float(best[key]["bitscore"]):
                best[key] = r
    per_q = {}
    for (q, _), r in best.items():
        per_q.setdefault(q, []).append(r)
    out = []
    for q, lst in per_q.items():
        lst.sort(key=lambda r: -float(r["bitscore"]))
        out.extend(lst[:top_k])
    return out


def regions_from_alignment(qaln, saln, min_len=9, min_identity=0.0):
    """Yield dicts for maximal gap-free stretches of an aligned sequence pair (1-based coords)."""
    qpos = spos = 1
    run = None
    regions = []

    def close(r):
        if r and len(r["q"]) >= min_len:
            ident = sum(a == b for a, b in zip(r["q"], r["s"])) / len(r["q"])
            if ident >= min_identity:
                regions.append({"q_start": r["qs"], "q_end": r["qs"] + len(r["q"]) - 1,
                                "s_start": r["ss"], "s_end": r["ss"] + len(r["s"]) - 1,
                                "query_seq": r["q"], "subject_seq": r["s"],
                                "length": len(r["q"]), "identity": round(ident, 3)})

    for a, b in zip(qaln, saln):
        if a != "-" and b != "-":
            if run is None:
                run = {"qs": qpos, "ss": spos, "q": "", "s": ""}
            run["q"] += a
            run["s"] += b
        else:
            close(run)
            run = None
        if a != "-":
            qpos += 1
        if b != "-":
            spos += 1
    close(run)
    return regions


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--blast", required=True)
    ap.add_argument("--query-fasta", required=True)
    ap.add_argument("--proteome-fasta", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--top-hits", type=int, default=5, help="BLAST hits per query protein to align")
    ap.add_argument("--max-evalue", type=float, default=10.0)
    ap.add_argument("--min-region-len", type=int, default=9)
    ap.add_argument("--min-region-identity", type=float, default=0.0)
    ap.add_argument("--clustalo", default="clustalo")
    a = ap.parse_args()

    qseqs, tseqs = read_fasta(a.query_fasta), read_fasta(a.proteome_fasta)
    aln_dir = os.path.join(a.outdir, "alignments")
    os.makedirs(aln_dir, exist_ok=True)

    rows, n = [], 0
    for hit in top_hits(a.blast, a.top_hits, a.max_evalue):
        qid, sid = hit["qseqid"], hit["sseqid"]
        base = os.path.join(aln_dir, f"{safe_id(qid)}__{safe_id(sid)}")
        with open(base + ".in.fa", "w") as fh:
            fh.write(f">query\n{qseqs[qid]}\n>subject\n{tseqs[sid]}\n")
        subprocess.run([a.clustalo, "-i", base + ".in.fa", "-o", base + ".aln.fa",
                        "--outfmt=fa", "--force"], check=True, stdout=subprocess.DEVNULL)
        aln = read_fasta(base + ".aln.fa")
        for reg in regions_from_alignment(aln["query"], aln["subject"],
                                          a.min_region_len, a.min_region_identity):
            n += 1
            rows.append({"region_id": f"R{n:04d}", "query_id": qid, "subject_id": sid,
                         "subject_desc": hit["stitle"], "hit_evalue": hit["evalue"],
                         "hit_bitscore": hit["bitscore"], **reg})

    if not rows:
        raise SystemExit("[03] no non-gap regions found; lower --min-region-len / --min-region-identity")
    out = os.path.join(a.outdir, "regions.tsv")
    with open(out, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        wr.writeheader()
        wr.writerows(rows)
    print(f"[03] {len(rows)} non-gap regions ({len({r['query_id'] for r in rows})} proteins) -> {out}")


if __name__ == "__main__":
    main()
