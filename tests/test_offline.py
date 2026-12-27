"""Offline smoke test with mock data (no internet, BLAST or Clustal Omega needed)."""
import os, subprocess, sys, tempfile
import pandas as pd

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
S = os.path.join(root, "scripts")
sys.path.insert(0, S)
from importlib import import_module
align = import_module("03_align_regions")

# 1) non-gap region extraction
q = "MKTAYIAKQRQ--ISFVKSHFSRQ"
s = "MKTAYIAKQRQWWISFVKAHFSRQ"
q2 = "MKTAYIAKQRQ--ISFVKSHFSRQ"
regs = align.regions_from_alignment(q, "MKTAYIAKQRQ--ISFVKAHFSRQ", min_len=9)
assert [(r["q_start"], r["q_end"]) for r in regs] == [(1, 11), (12, 22)], regs
assert regs[1]["s_start"] == 12

# 2) hotspot selection from mock IEDB output
qseq = "MKTAYIAKQRQISFVKSHFSRQ"; sseq = "MKTAYIAKQRQISFVKAHFSRQ"
with tempfile.TemporaryDirectory() as d:
    pd.DataFrame([dict(region_id="R0001", query_id="Q1", subject_id="V1", subject_desc="virus",
                       hit_evalue=1e-5, hit_bitscore=50, q_start=5, q_end=26, s_start=1, s_end=22,
                       length=22, identity=0.95, query_seq=qseq, subject_seq=sseq)]
                 ).to_csv(f"{d}/regions.tsv", sep="\t", index=False)
    def mock(path, length):
        rows = [dict(input_sequence=x, allele="HLA-A*02:01", start=1, end=length, length=length,
                     peptide=x[:length], percentile_rank=0.3) for x in (qseq, sseq)]
        pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    mock(f"{d}/mhci.tsv", 10); mock(f"{d}/mhcii.tsv", 15)
    open(f"{d}/q.fa", "w").write(">Q1\nAAAA" + qseq + "\n")
    subprocess.check_call([sys.executable, f"{S}/06_hotspots.py", "--regions", f"{d}/regions.tsv",
                           "--mhci", f"{d}/mhci.tsv", "--mhcii", f"{d}/mhcii.tsv",
                           "--query-fasta", f"{d}/q.fa", "--outdir", d])
    out = pd.read_csv(f"{d}/hotspots_per_protein.tsv", sep="\t")
    assert len(out) == 1 and out.loc[0, "start"] == 5, out
print("OFFLINE TEST PASSED")
