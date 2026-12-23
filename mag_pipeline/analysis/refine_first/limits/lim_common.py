"""Shared loaders for the refinement-limits study (every production folder is read-only here).

Runs: 'prod' = the 39 production runs salterns_all/<S>.combined_031 (1,394 DAS bins); 'near' = the 111 near misses DAS dropped (analysis/predas_rescue).
Only iteration 0 of the near-miss run explore_ab/predas/refine is used: its bins, gene calls, DIAMOND tables, skani hits and reference alignments. That run's
later rounds are not (no coverage evidence, GUNC clades mixed between binners); the replay here recomputes both, and the pinned code selects the same
references for all 111. Its panels lack the references of the sample's kept MAGs, so competitor evidence is slightly weaker than production's. Same layout. Production code is imported from the pinned
snapshot, never from the live tree."""
import csv, glob, json, os, sys
import pandas as pd
csv.field_size_limit(1 << 30)
HOME = os.path.expanduser("~")
RUNS = f"{HOME}/Documents/prFBA/mag_pipeline/runs/salterns_all"
PREDAS = "/mnt/hot/prfba_taxfold_runs/explore_ab/predas"
NEAR = f"{PREDAS}/refine"
SNAP = f"{HOME}/magp_refine_first/code_snapshot_pinned/prFBA"
PLANTED = f"{HOME}/Documents/prFBA/mag_pipeline/validation/planted/work"
OUT = f"{HOME}/magp_refine_first/limits"
CM2_ENV, GUNC_ENV = f"{HOME}/Documents/salterns_rollout_local/envs/checkm2", f"{HOME}/Documents/salterns_rollout_local/envs/bt_gunc"
P031 = {"delta_matches": 0.2, "noown_median_slack": 0.05}      # with rule 'combined': production's combined_031
GATE = {"max_completeness_drop": 2.0, "max_contamination_rise": 1.0, "q_weight": 5.0}
sys.dont_write_bytecode = True


def audit():
    """The pinned production contig_audit module."""
    if SNAP not in sys.path: sys.path.insert(0, SNAP)
    from mag_pipeline import contig_audit as A
    assert A.__file__.startswith(SNAP), A.__file__
    return A


def run_dirs():
    """[(set, sample, run dir)]"""
    a = [("prod", os.path.basename(d).split(".")[0], d) for d in sorted(glob.glob(f"{RUNS}/*.combined_031"))]
    return a + [("near", os.path.basename(d), d) for d in sorted(glob.glob(f"{NEAR}/*")) if os.path.exists(f"{d}/final/refine_summary.tsv")]


def summary():
    """refine_summary rows of every finished run, with set, sample, run dir; comp0/cont0/comp1/cont1 = CheckM2 before and after."""
    x = [pd.read_csv(f"{d}/final/refine_summary.tsv", sep="\t", dtype={"ref_0": str, "ref_final": str}).assign(set=st, sample=s, run=d) for st, s, d in run_dirs()]
    d = pd.concat(x, ignore_index=True)
    for a, b in (("comp0", "checkm2_completeness_0"), ("cont0", "checkm2_contamination_0"), ("comp1", "checkm2_completeness_final"), ("cont1", "checkm2_contamination_final")): d[a] = d[b].astype(float)
    d["serious"] = (d.comp0 >= 50) & (d.cont0 < 50)
    for c in ("keep_0", "keep_final", "gunc_pass_0", "gunc_pass_final"): d[c] = pd.to_numeric(d[c], errors="coerce") == 1
    return d


def iters(run):
    return sorted(int(os.path.basename(p)[4:]) for p in glob.glob(f"{run}/iter*"))


def qc(run, k):
    f = f"{run}/iter{k}/qc/qc.tsv"
    return pd.read_csv(f, sep="\t").set_index("mag") if os.path.exists(f) else None


def evidence(run, k):
    f = f"{run}/iter{k}/audit/contig_evidence.tsv"
    return pd.read_csv(f, sep="\t", dtype={"own_gid": str, "comp_gid": str, "anchor_gid": str}, low_memory=False) if os.path.exists(f) else None


def tj(p):
    with open(p) as fh: return json.load(fh)
