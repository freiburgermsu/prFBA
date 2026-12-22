#!/usr/bin/env python
"""Stage counts for the overview deck's Sankey slides: how each genomic input (16S ASVs, MAGs,
unbinned contigs, read pairs) is filtered and consolidated into probabilistic genomes.

Every count is read from the pipelines' own output files (paths below, sha256 recorded); nothing is
re-run. One unit per input, so each Sankey conserves its total:

* 16S: the ASVs of the two depth-100 deployments (codiffusion + EmilyKin), from the BV-BRC rebuilds'
  per-ASV selection audits (exact-tie union, the released rule).
* MAGs: the 1,394 final salterns MAGs (39 samples, mag_pipeline combined_031 runs), step-1 tier from
  final/refine_summary.tsv, abstained classes from the count of record (runs/novel_mag_db/final).
* contigs and read pairs: one salterns sample, R2_C_D2 (mag_pipeline steps 1-8, greedy stage), plus
  the clearinghouse measurements of 12-16 (contigs: skani rows of the taxfold shadow; read pairs: the
  joint sylph trial, numbers as overview_clearinghouse.py and the orchestrator log record them).

CPU only, a few seconds (pyarrow + numpy on FM). Writes presentations/sankey_counts.json.
"""
import collections
import datetime
import glob
import hashlib
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
DOCS = os.path.dirname(REPO)
MAGP = os.path.join(REPO, "mag_pipeline")
RUNS = os.path.join(MAGP, "runs", "salterns_all")
SAMPLE = "R2_C_D2"
RUN = os.path.join(RUNS, f"{SAMPLE}.combined_031")

SEL_16S = {
    "codiffusion": os.path.join(DOCS, "codiffusion_bioreactor", "synthetic_genomes_bvbrc_d100",
                                "asv_reference_selection_d100.json"),
    "emilykin": os.path.join(DOCS, "EmilyKin", "synthetic_genomes_bvbrc_d100",
                             "asv_reference_selection_d100.json"),
}
MAG_CLASSES = os.path.join(MAGP, "runs", "novel_mag_db", "final", "classes.tsv")
CONTIG_CH = "/mnt/hot/clearinghouse_q234_evidence_2026-12-16/q234/C/contig_shadow.json"
# the per-contig skani rows behind CONTIG_CH (credited: ANI >= 80 over >= 50% of the contig)
CONTIG_CH_HITS = {"gtdb": "/mnt/hot/prfba_taxfold_runs/_cpg_pool/R2_C_D2/shadow/clearinghouse/contigs/hits_gtdb_r232.tsv.gz",
                  "novel": "/mnt/hot/prfba_taxfold_runs/_cpg_pool/R2_C_D2/shadow/clearinghouse/contigs/hits_novel_reps.tsv.gz"}
CH_ANI, CH_AF = 80.0, 50.0

# Read pairs: the joint sylph call over GTDB r232 + the 78,132 novel representatives on R2_C_D2's
# step-8 no-hit read pairs (12-16, sylph 1.0.0, c200 databases; overview_clearinghouse.READS and
# runs/ORCHESTRATOR_TODO.md 12-16 12:34 PM CST: 16.14% = GTDB 10.20% + novel 5.94%). sylph estimates
# the share of reads from detected genomes; it does not assign individual pairs.
SYLPH_JOINT_PCT = {"gtdb_r232": 10.20, "novel_reps": 5.94, "total": 16.137}


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def stamp(path):
    return {"path": path, "size": os.path.getsize(path), "sha256": sha(path)}


def unpack(mask_path, n):
    m = np.load(mask_path, allow_pickle=False)
    if m.dtype == np.bool_ and m.shape == (n,):
        return m
    if m.dtype != np.uint8 or m.shape != ((n + 7) // 8,):
        raise ValueError(f"{mask_path}: {m.dtype} {m.shape} is neither bool[{n}] nor packbits of {n}")
    return np.unpackbits(m, count=n).astype(bool)


def counts_16s():
    by = collections.Counter()
    per = {}
    n_refs = n_cand = 0
    for dep, p in SEL_16S.items():
        d = json.load(open(p))
        c = collections.Counter()
        for k, v in d.items():
            if k == "_meta":
                continue
            n = v["n_selected"]
            if n == 0:
                fl = v["flags"]
                out = ("abstain_reliability" if "abstain_reliability" in fl else
                       "abstain_below_family" if "abstain_below_family" in fl else "abstain_other")
            else:
                out = "n1" if n == 1 else "n2" if n == 2 else "n3plus"
            c[(v["tier"], out)] += 1
            n_refs += n
            n_cand += len(v.get("decisions", []))
        per[dep] = sum(c.values())
        by += c
    flows = {f"{t}|{o}": n for (t, o), n in sorted(by.items())}
    assert "abstain_other" not in {o for _, o in by}, "an abstained ASV with neither abstain flag"
    tiers = collections.Counter()
    outs = collections.Counter()
    for (t, o), n in by.items():
        tiers[t] += n
        outs[o] += n
    return {"asvs": sum(per.values()), "asvs_by_deployment": per, "tiers": dict(tiers),
            "outcomes": dict(outs), "tier_to_outcome": flows,
            "answered": sum(n for o, n in outs.items() if not o.startswith("abstain")),
            "references_kept": n_refs, "candidate_hits": n_cand,
            "inputs": {k: stamp(p) for k, p in SEL_16S.items()}}


def counts_mags():
    import pandas as pd
    fs = sorted(glob.glob(os.path.join(RUNS, "*.combined_031", "final", "refine_summary.tsv")))
    df = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in fs], ignore_index=True)
    cl = pd.read_csv(MAG_CLASSES, sep="\t", dtype=str)
    df["built"] = df.ref_final.notna() & (df.ref_final != "")
    assert ((df.tier_final == "below") == ~df.built).all(), "tier 'below' must mean no reference"
    m = df.merge(cl[["mag", "class"]], on="mag", how="left")
    assert (m["class"].notna() == ~m.built).all(), "classes.tsv must list exactly the abstained MAGs"
    m["fate"] = np.where(m.built, m.tier_final, m["class"].fillna(""))
    keep = m.keep_final == "1"
    # refinement (steps 2-5): the same 1,394 MAGs before (iteration 0) and after (final)
    num = {f"{c}_{w}": pd.to_numeric(m[f"{c}_{w}"]) for w in ("0", "final")
           for c in ("keep", "hq", "gunc_pass", "checkm2_completeness", "checkm2_contamination")}
    def pair(c):
        return {"before": int(num[c + "_0"].sum()), "after": int(num[c + "_final"].sum())}
    cont0, cont1 = num["checkm2_contamination_0"], num["checkm2_contamination_final"]
    comp0, comp1 = num["checkm2_completeness_0"], num["checkm2_completeness_final"]
    ref = {"keep": pair("keep"), "hq": pair("hq"), "gunc_pass": pair("gunc_pass"),
           "keep_gained": int(((num["keep_0"] == 0) & (num["keep_final"] == 1)).sum()),
           "keep_lost": int(((num["keep_0"] == 1) & (num["keep_final"] == 0)).sum()),
           "hq_gained": int(((num["hq_0"] == 0) & (num["hq_final"] == 1)).sum()),
           "hq_lost": int(((num["hq_0"] == 1) & (num["hq_final"] == 0)).sum()),
           "contam_ge10": {"before": int((cont0 >= 10).sum()), "after": int((cont1 >= 10).sum())},
           "contam_median": {"before": float(cont0.median()), "after": float(cont1.median())},
           "compl_median": {"before": float(comp0.median()), "after": float(comp1.median())},
           "mags_pruned": int((pd.to_numeric(m.n_removed) > 0).sum()),
           "contigs_removed": int(pd.to_numeric(m.n_removed).sum()),
           "bp_removed": int(pd.to_numeric(m.bp_removed).sum()),
           "bp_before": int(pd.to_numeric(m.bp_0).sum()),
           "status": {k: int(v) for k, v in m.status.value_counts().items()},
           "iterations": {str(k): int(v) for k, v in
                          pd.to_numeric(m.iterations).value_counts().sort_index().items()}}
    cls0 = np.where(num["hq_0"] == 1, "HQ", np.where(num["keep_0"] == 1, "MQ", "fail"))
    cls1 = np.where(num["hq_final"] == 1, "HQ", np.where(num["keep_final"] == 1, "MQ", "fail"))
    pruned = pd.to_numeric(m.n_removed).to_numpy() > 0
    ref["transitions"] = {f"{a}|{b}": int(((cls0 == a) & (cls1 == b)).sum())
                          for a in ("HQ", "MQ", "fail") for b in ("HQ", "MQ", "fail")}
    ref["pruned_by_class_before"] = {a: int(((cls0 == a) & pruned).sum()) for a in ("HQ", "MQ", "fail")}
    assert sum(ref["transitions"].values()) == len(m)
    assert ref["keep"]["after"] - ref["keep"]["before"] == ref["keep_gained"] - ref["keep_lost"]
    assert ref["keep"]["after"] == int(keep.sum())
    return {"samples": len(fs), "mags": int(len(m)), "keep": int(keep.sum()),
            "fate": {k: int(v) for k, v in m.fate.value_counts().items()},
            "fate_keep": {k: int(v) for k, v in m[keep].fate.value_counts().items()},
            "refinement": ref,
            "inputs": {"refine_summaries": len(fs), "classes": stamp(MAG_CLASSES)}}


def counts_contigs():
    fr = json.load(open(os.path.join(RUN, "fragments", "summary.json")))
    rc = json.load(open(os.path.join(RUN, "recruit", "summary.json")))
    gs = json.load(open(os.path.join(RUN, "greedy", "summary.json")))
    pool = fr["pool"]
    import pyarrow.parquet as pq
    import pandas as pd
    t = pq.read_table(os.path.join(RUN, "greedy", "fragment_clusters.parquet"),
                      columns=["fragment", "kind", "status", "nohit_route"]).to_pandas()
    t = t[t.kind == "contig"]
    st = {k: int(v) for k, v in t.status.value_counts().items()}
    ch = [e for e in json.load(open(CONTIG_CH)) if e["label"] == f"tfshadow:{SAMPLE}"]
    assert len(ch) == 1 and ch[0]["n"] == st["no_hit"], "clearinghouse contig set must be step 8's no-hit"
    cc = ch[0]["credited_categories"]
    # landing 2 (format v2): a no-hit contig placed on a MAG with >= 500 aligned columns is A1
    # credited to that MAG (a separate, flagged count) and leaves the clearinghouse; the rest stay
    # residual. Re-derive each contig's clearinghouse category from the skani rows, check it against
    # the shadow's totals, and count the residual ones.
    cred = {}
    for db, f in CONTIG_CH_HITS.items():
        h = pd.read_csv(f, sep="\t", usecols=["ANI", "Align_fraction_query", "Query_name"])
        cred[db] = set(h.Query_name[(h.ANI >= CH_ANI) & (h.Align_fraction_query >= CH_AF)])
    nh = t[t.status == "no_hit"]
    g, v = nh.fragment.isin(cred["gtdb"]), nh.fragment.isin(cred["novel"])
    cat = np.select([g & v, g, v], ["both", "gtdb_only", "novel_only"], "neither")
    assert {k: int((cat == k).sum()) for k in cc} == cc, "per-contig categories must match the shadow"
    route = nh.nohit_route.fillna("").to_numpy()
    # format 3 (A1 rule of 2026-12-20): a no-hit on a MAG that fails QC stays residual too
    assert set(route) <= {"a1_credited", "residual", "residual_mag_below_bar", "residual_from_greedy",
                          "residual_mag_failed_qc"}
    resid = route != "a1_credited"
    cc_res = {k: int(((cat == k) & resid).sum()) for k in cc}
    gate = pool["recruit_gate"]
    binned_refine = rc["reads"]["pool"]["binned_contigs_in_index"]
    out = {
        "sample": SAMPLE, "assembly_contigs": pool["n_assembly_contigs"],
        "binned_refine": binned_refine, "unbinned_step6_pool": rc["contigs"]["n"],
        "step6_recruited_pregate": gate["n_recruited_pregate"], "step6_gate_reverted": gate["n_gate_reverted"],
        "step6_recruited_kept": gate["n_recruited_pregate"] - gate["n_gate_reverted"],
        "step7_pool": pool["n_pool"], "step7_own_genome": fr["routing"]["by_route"]["own_genome"],
        "step7_bands": pool["pool_bands"], "step7_outcomes": fr["routing"]["outcomes"],
        "step7_tiers": fr["routing"]["tiers_resolved"], "step7_knobs": fr["knobs"],
        "step7_genome_sizes": {"single_contig": fr["genomes"]["members_per_key"]["1"],
                               "largest": max(int(k) for k in fr["genomes"]["members_per_key"])},
        "step7_to_step8": fr["routing"]["by_route"]["pool"], "step7_genomes": fr["genomes"]["built"],
        "step7_floors_bp": {"e1_minimap2_refdb": fr["floors"]["e1"]["min_len"],
                            "e2_skani_gtdb_r226": fr["floors"]["e2"]["min_len"]},
        "step8_status": st, "greedy_genomes": gs["counts"]["genomes"],
        "greedy_genomes_with_contigs": gs["counts"]["genomes_with_contigs"],
        "clearinghouse": {"no_hit": ch[0]["n"], "gtdb_only": cc["gtdb_only"], "novel_only": cc["novel_only"],
                          "both": cc["both"], "neither": cc["neither"]},
        "nohit_route": {k: int(x) for k, x in zip(*np.unique(route, return_counts=True))},
        "a1_credited": int((~resid).sum()),
        "a1_named_by_clearinghouse": int((~resid & (cat != "neither")).sum()),
        "clearinghouse_residual": {"n": int(resid.sum()), **cc_res},
        "inputs": {"fragments_summary": stamp(os.path.join(RUN, "fragments", "summary.json")),
                   "greedy_summary": stamp(os.path.join(RUN, "greedy", "summary.json")),
                   "contig_clearinghouse": stamp(CONTIG_CH),
                   "fragment_clusters": stamp(os.path.join(RUN, "greedy", "fragment_clusters.parquet")),
                   **{f"clearinghouse_hits_{k}": stamp(f) for k, f in CONTIG_CH_HITS.items()}}}
    assert out["assembly_contigs"] == binned_refine + out["unbinned_step6_pool"]
    assert out["unbinned_step6_pool"] - out["step6_recruited_kept"] == out["step7_pool"]
    assert out["step7_own_genome"] + out["step7_to_step8"] == out["step7_pool"]
    assert sum(st.values()) == out["step7_to_step8"] == gs["counts"]["contigs"]
    return out


def counts_reads():
    import pyarrow.parquet as pq
    rs = json.load(open(os.path.join(RUN, "recruit", "summary.json")))
    rp = rs["reads"]["pool"]
    n = int(rp["pairs"])
    key = json.load(open(os.path.join(RUN, "recruit", "reads", "reads_all.done.json")))["key"]
    unasm_path = key["campaign"]["mask"]["path"]
    unasm = unpack(unasm_path, n)
    assert int(unasm.sum()) == rp["unassembled"]
    # step 6: the unbinned pool and its credit tiers
    ra = pq.read_table(os.path.join(RUN, "recruit", "read_assignments.parquet"),
                       columns=["read_ordinal", "credit_tier"]).to_pandas()
    assert len(ra) == rp["unbinned_pairs"] and ra.read_ordinal.is_unique
    origin = np.full(n, "binned", dtype=object)
    o = ra.read_ordinal.to_numpy()
    origin[o] = np.where(unasm[o], "unassembled", "unbinned_contig")
    assert not np.any(unasm & (origin == "binned")), "an unassembled pair outside step 6's pool"
    credit = np.full(n, "", dtype=object)
    credit[o] = ra.credit_tier.fillna("").to_numpy()
    # step 8: read-pair fragments, named <sample>__reads|<ordinal>
    fc = pq.read_table(os.path.join(RUN, "greedy", "fragment_clusters.parquet"),
                       columns=["fragment", "kind", "status", "nohit_route"]).to_pandas()
    fc = fc[fc.kind == "read_pair"]
    ords = fc.fragment.str.rsplit("|", n=1).str[1].astype(np.int64).to_numpy()
    s8 = np.full(n, "", dtype=object)
    s8[ords] = fc.status.to_numpy()
    assert set(np.unique(origin[ords])) <= {"unassembled", "unbinned_contig"}
    assert not np.any(credit[ords] != ""), "a credited pair went on to step 8"
    stage1 = collections.Counter(origin)
    c16 = collections.Counter()
    for og in ("unassembled", "unbinned_contig"):
        sel = origin == og
        for cr in ("P", "L", ""):
            c16[f"{og}|{cr or 'none'}"] = int(np.sum(sel & (credit == cr)))
    c68 = collections.Counter()
    for og in ("unassembled", "unbinned_contig"):
        sel = (origin == og) & (s8 != "")
        for s, k in zip(*np.unique(s8[sel], return_counts=True)):
            c68[f"{og}|{s}"] = int(k)
    gs = json.load(open(os.path.join(RUN, "greedy", "summary.json")))
    out = {"sample": SAMPLE, "pairs": n, "origin": {k: int(v) for k, v in stage1.items()},
           "origin_to_step6": dict(c16), "origin_to_step8": dict(c68),
           "step8_status": {k: int(v) for k, v in fc.status.value_counts().items()},
           "nohit_route": {k: int(v) for k, v in fc[fc.status == "no_hit"].nohit_route.fillna("")
                           .value_counts().items()},
           "a1_credited": int((fc.nohit_route == "a1_credited").sum()),
           "greedy_finished": gs.get("finished"), "greedy_format": gs.get("version"),
           "greedy_genomes": gs["counts"]["genomes"], "read_pairs_in_genomes": gs["counts"]["read_pairs_in_genomes"],
           "mags": rs["contigs"].get("recruited_mags") and len(rs["reads"]["recruited_by_mag"]),
           "sylph_joint_pct_of_no_hit": SYLPH_JOINT_PCT,
           "step6_backend": rs["reads"]["classify"].get("backend"),
           "inputs": {"read_assignments": stamp(os.path.join(RUN, "recruit", "read_assignments.parquet")),
                      "fragment_clusters": stamp(os.path.join(RUN, "greedy", "fragment_clusters.parquet")),
                      "unassembled_mask": stamp(unasm_path)}}
    assert sum(out["origin"].values()) == n
    assert stage1["binned"] == rp["assembled_on_binned"]
    assert sum(out["step8_status"].values()) == gs["counts"]["read_pairs"]
    return out


def main():
    res = {"_meta": {"written": datetime.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %Z"),
                     "script": os.path.relpath(__file__, REPO)},
           "s16": counts_16s(), "mags": counts_mags(), "contigs": counts_contigs(), "reads": counts_reads()}
    out = os.path.join(HERE, "sankey_counts.json")
    with open(out + ".tmp", "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(out + ".tmp", out)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "inputs"} for k, v in res.items()}, indent=1))


if __name__ == "__main__":
    main()
