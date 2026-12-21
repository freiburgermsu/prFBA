"""Shared readers for the five-sample test: contig lengths, bin index, CheckM2 and GUNC scores, classes."""
import os
import numpy as np
import pandas as pd

ROOT = "/mnt/hot/prfba_taxfold_runs/explore_ab/multi"


def lengths(P):
    f = f"{P}/sets/A.lengths.tsv" if os.path.exists(f"{P}/sets/A.lengths.tsv") else f"{P}/sets/M.lengths.tsv"
    return pd.read_csv(f, sep="\t", dtype={"contig": str}).set_index("contig")["length"]


def c2b(path):
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return pd.DataFrame({"c": pd.Series(dtype=str), "b": pd.Series(dtype=str)})
    return pd.read_csv(path, sep="\t", header=None, names=["c", "b"], dtype=str)


def gunc_flag(v):
    s = str(v).strip().lower()
    if s in ("true", "1", "1.0"):
        return True
    if s in ("false", "0", "0.0"):
        return False
    return np.nan


def scored_index(P):
    """bins/index.tsv joined with CheckM2 (completeness, contamination) and GUNC (gunc_pass, css)."""
    idx = pd.read_csv(f"{P}/bins/index.tsv", sep="\t", dtype={"hash": str, "bin": str, "source": str})
    q = pd.read_csv(f"{P}/checkm2/all.tsv", sep="\t", dtype={"Name": str}).drop_duplicates("Name").set_index("Name")
    idx["completeness"] = idx.hash.map(q["Completeness"])
    idx["contamination"] = idx.hash.map(q["Contamination"])
    idx["gunc_pass"] = np.nan
    idx["css"] = np.nan
    if os.path.exists(f"{P}/gunc/all.tsv"):
        g = pd.read_csv(f"{P}/gunc/all.tsv", sep="\t", dtype={"genome": str}).drop_duplicates("genome").set_index("genome")
        idx["gunc_pass"] = idx.hash.map(g["pass.GUNC"].map(gunc_flag)).astype(object)
        idx["css"] = idx.hash.map(g["clade_separation_score"])
    idx["mqp"] = (idx.completeness >= 50) & (idx.contamination < 10)
    idx["hq"] = (idx.completeness >= 90) & (idx.contamination < 5)
    idx["keep"] = idx.mqp & (idx.gunc_pass == True)
    return idx
