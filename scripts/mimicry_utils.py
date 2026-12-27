"""Shared helpers for the molecular-mimicry pipeline."""
import io
import re
import sys
import time

import pandas as pd
import requests

IEDB_BASE = "http://tools-cluster-interface.iedb.org/tools_api"


def read_fasta(path):
    """Return dict {id: sequence}; id = first token of the header."""
    seqs, cur = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                cur = line[1:].split()[0]
                seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(line)
    return {k: "".join(v).upper() for k, v in seqs.items()}


def read_alleles(path):
    with open(path) as fh:
        return [l.strip() for l in fh if l.strip() and not l.startswith("#")]


def iedb_post(tool, params, retries=4, wait=5, timeout=300):
    """POST to the IEDB analysis-resource API and return the response text."""
    url = f"{IEDB_BASE}/{tool}/"
    last = None
    for attempt in range(1, retries + 1):
        try:
            r = requests.post(url, data=params, timeout=timeout)
            if r.status_code == 200 and r.text.strip():
                return r.text
            last = f"HTTP {r.status_code}: {r.text[:200]}"
        except requests.RequestException as exc:
            last = str(exc)
        print(f"  [warn] IEDB {tool} attempt {attempt}/{retries} failed: {last}", file=sys.stderr)
        time.sleep(wait * attempt)
    raise RuntimeError(f"IEDB {tool} failed: {last}")


def parse_table(text):
    """Parse an IEDB tab/space separated result table into a DataFrame."""
    lines = [l for l in text.splitlines() if l.strip() and not l.startswith("#")]
    body = "\n".join(lines)
    df = pd.read_csv(io.StringIO(body), sep="\t")
    if df.shape[1] == 1:
        df = pd.read_csv(io.StringIO(body), sep=r"\s+", engine="python")
    df.columns = [str(c).strip().lower().replace(" ", "_") for c in df.columns]
    return df


def rank_column(df):
    """Pick the percentile-rank column (lower = stronger binder)."""
    cols = list(df.columns)
    for pref in ("percentile_rank", "consensus_percentile_rank", "rank"):
        if pref in cols:
            return pref
    cands = [c for c in cols if "rank" in c]
    if not cands:
        raise KeyError(f"no rank column found in {cols}")
    return cands[0]


def safe_id(text):
    return re.sub(r"[^A-Za-z0-9_.|-]", "_", text)
