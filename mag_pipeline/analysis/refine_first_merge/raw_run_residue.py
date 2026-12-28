"""What the gate sample's raw validation runs show that the kept comparison records do not (refine-first merge, 2026-12-28).

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/refine_first_merge/raw_run_residue.py [--out-dir DIR]

Written before any of these runs is deleted (Andrew 2026-12-28 1:09 AM CST: raw files may go once the results are
documented and "the residue of their methods and results are stored for reference by future claude sessions"). The
manuscript session's review of the same runs (12-28 ~9:40 AM CST) listed results that exist only in the raw runs;
this script recomputes them from the files, independently of that review:
  A. the clearinghouse read profile (clearinghouse/reads/profile_joint.tsv, read_taxonomy.tsv, summary.json), which
     compare_runs.py did not compare, production vs every arm;
  B. every step-7 genome the production lane (.rf_merged) linked or built vs the pinned full rebuild
     (.rf_control_pinned): genome, genome object and taxonomy file bytes, provenance as JSON;
  C. the step-8 read map (clusters/work/reads.paf.gz) of the unpinned control (.rf_control) vs production, as line
     multisets (8-byte BLAKE2b of each line);
  D. greedy clusters of the unpinned control vs production matched by their top reference genomes (top_gids), and
     E. the fragments whose greedy cluster changes under that matching, and how many go to clusters on 1914406.3;
  F. which MAG credit rows and which clearinghouse contigs differ between production and the unpinned control.
Path columns are dropped before rows are compared (compare_runs.VOLATILE). Reads only. Writes raw_run_residue.json
and .txt into --out-dir (default gate_R2D/ beside this script).
"""
import argparse
import collections
import gzip
import hashlib
import json
import os
import sys

import numpy as np
import pyarrow.parquet as pq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare_runs as CR  # noqa: E402

RUNS = os.path.abspath(os.path.join(HERE, "..", "..", "runs"))
S = "R2_restored_D_shore"
PROD = os.path.join(RUNS, "salterns_all", f"{S}.combined_031")
ARM = {k: os.path.join(RUNS, "salterns_rf", f"{S}.{k}") for k in
       ("rf_control", "rf_control_pinned", "rf", "rf_merged")}
EXTRA_REF = "1914406.3"


def rows(path):
    """Header and the rows of a TSV as tuples without path-like columns (compare_runs.VOLATILE)."""
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        keep = [i for i, c in enumerate(head) if not CR.VOLATILE.search(c)]
        out = [tuple(r.rstrip("\n").split("\t")[i] if i < len(r.split("\t")) else "" for i in keep) for r in fh]
    return [head[i] for i in keep], out


def multiset_diff(a, b):
    ca, cb = collections.Counter(a), collections.Counter(b)
    return list((ca - cb).elements()), list((cb - ca).elements())


def part_a():
    out = {}
    for name, arm in ARM.items():
        r = {}
        for f in ("profile_joint.tsv", "read_taxonomy.tsv"):
            pa, pb = (os.path.join(x, "clearinghouse", "reads", f) for x in (PROD, arm))
            if not (os.path.isfile(pa) and os.path.isfile(pb)):
                r[f] = {"status": "missing"}
                continue
            ha, ra = rows(pa)
            hb, rb = rows(pb)
            oa, ob = multiset_diff(ra, rb)
            r[f] = {"columns": ha, "n_prod": len(ra), "n_arm": len(rb), "only_prod": [list(x) for x in oa],
                    "only_arm": [list(x) for x in ob], "status": "equal" if not oa and not ob else "differ"}
        sa, sb = (os.path.join(x, "clearinghouse", "summary.json") for x in (PROD, arm))
        if os.path.isfile(sa) and os.path.isfile(sb):
            ja, jb = CR._load(sa), CR._load(sb)
            r["summary_reads_differ"] = {k: [ja.get("reads", {}).get(k), jb.get("reads", {}).get(k)]
                                         for k in set(ja.get("reads", {})) | set(jb.get("reads", {}))
                                         if ja.get("reads", {}).get(k) != jb.get("reads", {}).get(k)
                                         and not CR.VOLATILE.search(k)}
        out[name] = r
    return out


def _sha(p):
    return CR._sha(p)


def part_b(a=ARM["rf_control_pinned"], b=ARM["rf_merged"]):
    """Every key both runs built: byte equality of genome, genome object, taxonomy; provenance as canonical JSON."""
    ea = CR._load(os.path.join(a, "fragments", "synth", "progress.json"))["entries"]
    eb = CR._load(os.path.join(b, "fragments", "synth", "progress.json"))["entries"]
    both = sorted(set(ea) & set(eb))
    tally = collections.Counter()
    differ = []
    for k in both:
        kind = "linked" if eb[k].get("reused_from") else "built"
        ok_bytes = True
        for rel in (f"{k}.json", f"genome_objects/{k}.json", f"taxonomies/{k}.json"):
            fa, fb = (os.path.join(r, "fragments", "synth", rel) for r in (a, b))
            if os.path.isfile(fa) != os.path.isfile(fb):
                ok_bytes = False
            elif os.path.isfile(fa) and not os.path.samefile(fa, fb) and (
                    os.path.getsize(fa) != os.path.getsize(fb) or _sha(fa) != _sha(fb)):
                ok_bytes = False
        pa, pb = (os.path.join(r, "fragments", "synth", "provenance", f"{k}.json") for r in (a, b))
        prov_bytes = os.path.isfile(pa) and os.path.isfile(pb) and _sha(pa) == _sha(pb)
        prov_json = os.path.isfile(pa) and os.path.isfile(pb) and CR._canon(CR._load(pa)) == CR._canon(CR._load(pb))
        tally[(kind, ok_bytes, prov_json)] += 1
        tally[(kind, "prov_bytes_equal")] += prov_bytes
        if not (ok_bytes and prov_json):
            differ.append(k)
    return {"a": os.path.basename(a), "b": os.path.basename(b), "n_a": len(ea), "n_b": len(eb), "both": len(both),
            "b_linked_in_both": sum(1 for k in both if eb[k].get("reused_from")),
            "b_built_in_both": sum(1 for k in both if not eb[k].get("reused_from")),
            "tally": {"|".join(map(str, k)): v for k, v in sorted(tally.items(), key=str)},
            "differ": differ[:20], "n_differ": len(differ),
            "only_a": sorted(set(ea) - set(eb))[:20], "only_b": sorted(set(eb) - set(ea))[:20]}


def line_hashes(path):
    hs = []
    n = 0
    with gzip.open(path, "rb") as fh:
        buf = []
        for line in fh:
            buf.append(int.from_bytes(hashlib.blake2b(line, digest_size=8).digest(), "little"))
            if len(buf) >= 1 << 22:
                hs.append(np.array(buf, dtype=np.uint64))
                n += len(buf)
                buf = []
        if buf:
            hs.append(np.array(buf, dtype=np.uint64))
            n += len(buf)
    return np.concatenate(hs) if hs else np.zeros(0, np.uint64)


def multiset_only(a, b):
    """Lines (with multiplicity) only in a, only in b, from sorted hash arrays."""
    ua, ca = np.unique(a, return_counts=True)
    ub, cb = np.unique(b, return_counts=True)
    ia = np.searchsorted(ub, ua)
    ia_ok = (ia < len(ub)) & (ub[np.minimum(ia, len(ub) - 1)] == ua)
    cb_at_a = np.where(ia_ok, cb[np.minimum(ia, len(ub) - 1)], 0)
    only_a = int(np.clip(ca - cb_at_a, 0, None).sum())
    ib = np.searchsorted(ua, ub)
    ib_ok = (ib < len(ua)) & (ua[np.minimum(ib, len(ua) - 1)] == ub)
    ca_at_b = np.where(ib_ok, ca[np.minimum(ib, len(ua) - 1)], 0)
    only_b = int(np.clip(cb - ca_at_b, 0, None).sum())
    return only_a, only_b


def part_c(a=PROD, b=ARM["rf_control"]):
    pa, pb = (os.path.join(x, "clusters", "work", "reads.paf.gz") for x in (a, b))
    ha, hb = line_hashes(pa), line_hashes(pb)
    oa, ob = multiset_only(ha, hb)
    return {"file": "clusters/work/reads.paf.gz", "n_prod": int(len(ha)), "n_control": int(len(hb)),
            "only_prod": oa, "only_control": ob, "only_prod_pct": round(100 * oa / max(len(ha), 1), 3),
            "only_control_pct": round(100 * ob / max(len(hb), 1), 3), "hash": "blake2b-64 of each line"}


def clusters(run):
    h, rs = rows(os.path.join(run, "greedy", "clusters.tsv"))
    ix = {c: i for i, c in enumerate(h)}
    return {int(r[ix["cluster"]]): {"top": r[ix["top_gids"]], "n": int(r[ix["n_members"]]),
                                    "status": r[ix["status"]]} for r in rs}


def part_de(a=PROD, b=ARM["rf_control"]):
    ca, cb = clusters(a), clusters(b)
    ta = collections.Counter(v["top"] for v in ca.values())
    tb = collections.Counter(v["top"] for v in cb.values())
    shared_tops = set(ta) & set(tb)
    recur = sum(min(ta[t], tb[t]) for t in shared_tops)
    # member-count change for tops that name one cluster in each run
    one = [t for t in shared_tops if ta[t] == 1 and tb[t] == 1]
    na = {v["top"]: v["n"] for v in ca.values() if v["top"] in one}
    nb = {v["top"]: v["n"] for v in cb.values() if v["top"] in one}
    rel = np.array([abs(nb[t] - na[t]) / max(na[t], 1) for t in one])
    d = {"n_clusters_prod": len(ca), "n_clusters_control": len(cb),
         "built_prod": sum(v["status"] == "built" for v in ca.values()),
         "built_control": sum(v["status"] == "built" for v in cb.values()),
         "clusters_recurring_by_top_gids": recur, "tops_only_prod": sum((ta - tb).values()),
         "tops_only_control": sum((tb - ta).values()), "tops_one_cluster_each": len(one),
         "member_count_changed": int((rel > 0).sum()),
         "member_count_rel_change_median": float(np.median(rel)) if len(rel) else None,
         "member_count_rel_change_p90": float(np.quantile(rel, 0.9)) if len(rel) else None,
         "clusters_with_extra_ref_control": sum(EXTRA_REF in v["top"].split(",") for v in cb.values()),
         "cluster_rows_identical": len(set((k, v["top"], v["n"]) for k, v in ca.items())
                                       & set((k, v["top"], v["n"]) for k, v in cb.items()))}
    fa = pq.read_table(os.path.join(a, "greedy", "fragment_clusters.parquet"), columns=["fragment", "cluster"]).to_pydict()
    fb = pq.read_table(os.path.join(b, "greedy", "fragment_clusters.parquet"), columns=["fragment", "cluster"]).to_pydict()
    ma = dict(zip(fa["fragment"], fa["cluster"]))
    mb = dict(zip(fb["fragment"], fb["cluster"]))
    top_a = {k: v["top"] for k, v in ca.items()}
    top_b = {k: v["top"] for k, v in cb.items()}
    changed = to_extra = 0
    for f, c in ma.items():
        cbx = mb.get(f)
        ta_ = top_a.get(c, f"none:{c}") if c is not None and c >= 0 else "unclustered"
        tb_ = (top_b.get(cbx, f"none:{cbx}") if cbx is not None and cbx >= 0 else "unclustered") if f in mb else "absent"
        if ta_ != tb_:
            changed += 1
            to_extra += EXTRA_REF in tb_.split(",")
    e = {"n_fragments_prod": len(ma), "n_fragments_control": len(mb), "only_prod": len(set(ma) - set(mb)),
         "only_control": len(set(mb) - set(ma)), "fragments_changing_cluster_by_top_gids": changed,
         "of_which_to_clusters_on_extra_ref": to_extra}
    return d, e


def part_f(a=PROD, b=ARM["rf_control"]):
    out = {}
    for t in ("greedy/mag_credit.tsv", "clearinghouse/contig_calls.tsv"):
        ha, ra = rows(os.path.join(a, t))
        hb, rb = rows(os.path.join(b, t))
        oa, ob = multiset_diff(ra, rb)
        out[t] = {"columns": ha, "only_prod": [list(x) for x in oa], "only_control": [list(x) for x in ob]}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=os.path.join(HERE, "gate_R2D"))
    ap.add_argument("--skip-big", action="store_true", help="skip part C (reads two 7 GB PAFs)")
    a = ap.parse_args()
    for d in [PROD, *ARM.values()]:   # the test runs were deleted on 2026-12-28: never rewrite the record from a partial set
        if not os.path.isdir(d):
            raise SystemExit(f"raw_run_residue: {d} is missing; nothing written")
    res = {"sample": S, "runs": {"production": PROD, **ARM}}
    res["A_read_profile"] = part_a()
    print("A done", file=sys.stderr)
    res["B_lane_vs_pinned_rebuild"] = part_b()
    res["B2_rf1227_vs_pinned_rebuild"] = part_b(ARM["rf_control_pinned"], ARM["rf"])
    print("B done", file=sys.stderr)
    d, e = part_de()
    res["D_greedy_clusters_control_vs_prod"] = d
    res["E_fragments_control_vs_prod"] = e
    print("D/E done", file=sys.stderr)
    res["F_credit_and_calls_control_vs_prod"] = part_f()
    if not a.skip_big:
        res["C_read_map_control_vs_prod"] = part_c()
        print("C done", file=sys.stderr)
    os.makedirs(a.out_dir, exist_ok=True)
    with open(os.path.join(a.out_dir, "raw_run_residue.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    lines = []
    for arm, r in res["A_read_profile"].items():
        for f in ("profile_joint.tsv", "read_taxonomy.tsv"):
            x = r[f]
            lines.append(f"A read profile {f} production vs {arm}: {x['status']}"
                         + (f" (only production {len(x['only_prod'])}, only {arm} {len(x['only_arm'])})"
                            if x["status"] == "differ" else ""))
        if r.get("summary_reads_differ"):
            lines.append(f"  summary.json reads differ: {r['summary_reads_differ']}")
    for k in ("B_lane_vs_pinned_rebuild", "B2_rf1227_vs_pinned_rebuild"):
        b = res[k]
        lines.append(f"{k}: {b['b']} vs {b['a']}: shared {b['both']} ({b['b_linked_in_both']} linked, "
                     f"{b['b_built_in_both']} built), differ {b['n_differ']}; tally {b['tally']}")
    lines.append(f"D greedy clusters control vs production: {json.dumps(d)}")
    lines.append(f"E fragments: {json.dumps(e)}")
    f = res["F_credit_and_calls_control_vs_prod"]
    lines.append(f"F mag_credit rows only production {len(f['greedy/mag_credit.tsv']['only_prod'])}, only control "
                 f"{len(f['greedy/mag_credit.tsv']['only_control'])}; contig_calls only production "
                 f"{len(f['clearinghouse/contig_calls.tsv']['only_prod'])}, only control "
                 f"{len(f['clearinghouse/contig_calls.tsv']['only_control'])}")
    if "C_read_map_control_vs_prod" in res:
        lines.append(f"C read map: {json.dumps(res['C_read_map_control_vs_prod'])}")
    with open(os.path.join(a.out_dir, "raw_run_residue.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
