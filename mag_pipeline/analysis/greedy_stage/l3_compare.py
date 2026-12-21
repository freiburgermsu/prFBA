"""Landing 3 (the A1 credit rule of 2026-12-20, greedy format version 3): each redone run against its format-2
records, saved before the redo in PRE/<S> (greedy/, pool/ and clearinghouse/ records, no FASTA).

    l3_compare.py --pre /mnt/hot/magp_greedyB/redo_L3/pre_format3 --out DIR [S ...]

Andrew's rules (2026-12-20 CST): read pairs at id >= 0.92, any coverage, c > 0 (9:37 PM); credit only to MAGs with
keep_final = 1 in final/refine_summary.tsv (9:39 PM); a fragment placed on a failing MAG moves to the passing MAG with
the most own matched bases among those clearing the same bar, else it is recorded only and stays a clearinghouse query
(9:49 PM, 10:01 PM). The contig bar did not change.

Checks per sample (all must hold; a failing one is named in the row's failures):
  version        greedy/summary.json is format 3 with the 12-20 A1 parameters;
  placed         the MAG-placed no-hit contigs and read pairs equal the old counts (the build did not change);
  contigs_bar    direct contig credit + contigs passing the bar on a failing MAG = the old contigs_credited;
  pairs_bar      direct pair credit + pairs passing the bar on a failing MAG = analysis/a1_pair_bar's production 0.92
                 count (samples in production_credit.tsv; elsewhere recorded, not checked), and the old pair credit =
                 its 0.96 count (the baseline);
  b1             the residual_from_greedy count is unchanged and b1_fragments.parquet holds one row per such fragment;
  fragments      fragment_clusters.parquet is unchanged except nohit_route, which changes only on A1-placed fragments;
  tables         clusters.tsv and greedy_map.tsv are byte-equal;
  pool           pool/cluster_qc.tsv's outcome, keep and hq and pool/greedy_fold.tsv's fold columns are unchanged;
  no_failed      no MAG with keep_final != 1 holds credit (mag_credit.tsv and a1_fragments.parquet);
  reads          the exported pairs fall by exactly the pair credit gained, and the joint sylph profile was remade
                 (new sketch, later created) wherever pair credit changed;
  clearinghouse  export.json's skipped contigs = the new contig credit, its queries + skipped = the every-no-hit set,
                 and the hit tables were kept whole (imported or in place, searched with this export's queries or
                 its every-no-hit set) with the same hits block as before (no new search).
Writes DIR/l3_per_sample.tsv, DIR/l3_mag_credit.tsv (credit per MAG over the samples), DIR/l3_moves.tsv (each moved
fragment's placed and credited MAG with both alignments), DIR/l3_summary.json (totals, move distributions, checks).
"""
import argparse
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.abspath(os.path.join(HERE, "..", ".."))
RUNS = os.path.join(PKG, "runs", "salterns_all")
PROD = os.path.join(PKG, "analysis", "a1_pair_bar", "production_credit.tsv")
ARGMAX, TAXFOLD = "argmax cov>=0.0&id>=0.92", "taxfold cov>=0.8&id>=0.96"
A1_1220 = dict(contig_min_cols=500, contig_min_identity=None, exclude_gate_reverted=False, pair_bar=[0.0, 0.92],
               require_mag_qc=True, move_to_passing_mag=True)
QC_COLS = ["outcome", "keep", "hq"]
FOLD_COLS = ["fold_outcome", "fold_rank", "fold_targets", "qc_outcome", "fold_candidate", "effective_fold", "folded",
             "fold_status"]
Q = [0.05, 0.25, 0.5, 0.75, 0.95]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def jload(p):
    with open(p) as fh:
        return json.load(fh)


def qc_table(S):
    t = pd.read_csv(os.path.join(RUNS, f"{S}.combined_031", "final", "refine_summary.tsv"), sep="\t", dtype=str)
    return {r.mag: r.keep_final in ("1", "True") for r in t.itertuples()}           # as cpg_pool.mag_qc reads it


def quant(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return None if not len(x) else dict(n=int(len(x)), **{f"q{int(q * 100):02d}": round(float(np.quantile(x, q)), 4)
                                                          for q in Q}, mean=round(float(x.mean()), 4))


def compare(S, pre, prod):
    new_d, old_d = os.path.join(RUNS, f"{S}.combined_031"), os.path.join(pre, S)
    fail, row = [], dict(sample=S)
    ns, os_ = jload(os.path.join(new_d, "greedy", "summary.json")), jload(os.path.join(old_d, "greedy", "summary.json"))
    na, oa = ns["counts"]["a1"], os_["counts"]["a1"]
    a1 = ns["params"]["nohit_rules"]["a1"]
    if ns.get("version") != 3 or any(a1.get(k) != v for k, v in A1_1220.items()):
        fail.append(f"version: format {ns.get('version')}, a1 {json.dumps({k: a1.get(k) for k in A1_1220})}")
    for k in ("mag_placed_nohit_contigs", "mag_placed_nohit_read_pairs"):
        if na[k] != oa[k]:
            fail.append(f"placed: {k} {oa[k]} -> {na[k]}")
    dc = na["contigs_credited"] - na["contigs_moved_to_passing_mag"]
    dp = na["read_pairs_credited"] - na["read_pairs_moved_to_passing_mag"]
    row.update(
        mags_failed_qc_with_placements=na["mags_failed_qc_with_placements"], mags_with_credit=na["mags_with_credit"],
        old_mags_with_credit=oa["mags_with_credit"],
        placed_contigs=na["mag_placed_nohit_contigs"], placed_read_pairs=na["mag_placed_nohit_read_pairs"],
        old_contigs_credited=oa["contigs_credited"], contigs_credited=na["contigs_credited"], contigs_direct=dc,
        contigs_passing_bar_mag_failed_qc=na["contigs_passing_bar_mag_failed_qc"],
        contigs_mag_failed_qc=na["contigs_mag_failed_qc"], contigs_moved=na["contigs_moved_to_passing_mag"],
        contigs_recorded_only=na["contigs_recorded_only"],
        old_contig_bp_credited=oa["contig_bp_credited"], contig_bp_credited=na["contig_bp_credited"],
        old_read_pairs_credited=oa["read_pairs_credited"], read_pairs_credited=na["read_pairs_credited"],
        read_pairs_direct=dp, read_pairs_passing_bar_mag_failed_qc=na["read_pairs_passing_bar_mag_failed_qc"],
        read_pairs_mag_failed_qc=na["read_pairs_mag_failed_qc"], read_pairs_moved=na["read_pairs_moved_to_passing_mag"],
        read_pairs_recorded_only=na["read_pairs_recorded_only"], move_tie_decided=na["move_tie_decided"],
        tie_decided=na["tie_decided"])
    if dc + na["contigs_passing_bar_mag_failed_qc"] != oa["contigs_credited"]:
        fail.append(f"contigs_bar: {dc} + {na['contigs_passing_bar_mag_failed_qc']} != {oa['contigs_credited']}")
    pr = prod.get(S)
    row["prod_092"], row["prod_096"] = (pr[ARGMAX], pr[TAXFOLD]) if pr is not None else (None, None)
    if pr is not None:
        if dp + na["read_pairs_passing_bar_mag_failed_qc"] != pr[ARGMAX]:
            fail.append(f"pairs_bar: {dp} + {na['read_pairs_passing_bar_mag_failed_qc']} != production {pr[ARGMAX]}")
        if oa["read_pairs_credited"] != pr[TAXFOLD]:
            fail.append(f"pairs_bar: old credit {oa['read_pairs_credited']} != production 0.96 {pr[TAXFOLD]}")
    # fragment table: every column but nohit_route unchanged; nohit_route changes only on A1-placed fragments
    fn = pq.read_table(os.path.join(new_d, "greedy", "fragment_clusters.parquet")).to_pandas()
    fo = pq.read_table(os.path.join(old_d, "greedy", "fragment_clusters.parquet")).to_pandas()
    a1n = pq.read_table(os.path.join(new_d, "greedy", "a1_fragments.parquet")).to_pandas()
    a1o = pq.read_table(os.path.join(old_d, "greedy", "a1_fragments.parquet")).to_pandas()
    if len(fn) != len(fo) or list(fn.columns) != list(fo.columns):
        fail.append(f"fragments: shape {fo.shape} -> {fn.shape}")
    else:
        rest = [c for c in fn.columns if c != "nohit_route"]
        if not fn[rest].equals(fo[rest]):
            bad = [c for c in rest if not fn[c].equals(fo[c])]
            fail.append(f"fragments: columns changed {bad}")
        ch = fn.nohit_route.fillna("") != fo.nohit_route.fillna("")
        outside = set(fn.fragment[ch]) - set(a1n.fragment)
        row["route_changes"] = int(ch.sum())
        if outside:
            fail.append(f"fragments: {len(outside)} route changes outside the A1-placed set")
        nb, ob = int((fn.nohit_route == "residual_from_greedy").sum()), int((fo.nohit_route == "residual_from_greedy")
                                                                           .sum())
        b1 = pq.read_table(os.path.join(new_d, "greedy", "b1_fragments.parquet")).to_pandas()
        row.update(b1_fragments=nb, b1_records=len(b1))
        if nb != ob or len(b1) != nb or set(b1.fragment) != set(fn.fragment[fn.nohit_route == "residual_from_greedy"]):
            fail.append(f"b1: routes {ob} -> {nb}, b1_fragments.parquet {len(b1)} rows")
    if len(a1n) != len(a1o) or set(a1n.fragment) != set(a1o.fragment):
        fail.append(f"fragments: a1_fragments rows {len(a1o)} -> {len(a1n)}")
    for t in ("clusters.tsv", "greedy_map.tsv"):
        if sha(os.path.join(new_d, "greedy", t)) != sha(os.path.join(old_d, "greedy", t)):
            fail.append(f"tables: {t} changed")
    for t, cols, key in (("cluster_qc.tsv", QC_COLS, "cluster"), ("greedy_fold.tsv", FOLD_COLS, "cluster")):
        n = pd.read_csv(os.path.join(new_d, "pool", t), sep="\t", dtype=str).set_index(key)
        o = pd.read_csv(os.path.join(old_d, "pool", t), sep="\t", dtype=str).set_index(key)
        cs = [c for c in cols if c in n.columns]
        if not n.index.equals(o.index) or not n[cs].fillna("").equals(o[cs].fillna("")):
            fail.append(f"pool: {t} {cs} changed")
    fo_t = pd.read_csv(os.path.join(new_d, "pool", "greedy_fold.tsv"), sep="\t", dtype=str)
    row["fold_folded"] = int((fo_t.folded == "1").sum()) if "folded" in fo_t else None
    # no credit on a failing MAG
    qc = qc_table(S)
    mc = pd.read_csv(os.path.join(new_d, "greedy", "mag_credit.tsv"), sep="\t")
    on_failed = mc[(mc.mag_qc_passed == 0) & ((mc.contigs_credited > 0) | (mc.read_pairs_credited > 0))]
    cr = a1n[a1n.modeling_credit.astype(bool)]
    bad_cr = cr[~cr.credited_mag.map(lambda t: bool(qc.get(t, False)))]
    if len(on_failed) or len(bad_cr):
        fail.append(f"no_failed: {len(on_failed)} failing MAGs with credit, {len(bad_cr)} credited rows on them")
    mv = a1n[a1n.moved_to_passing_mag.astype(bool)]
    if len(mv) and mv.mag.map(lambda t: bool(qc.get(t, False))).any():
        fail.append("no_failed: a moved fragment was placed on a passing MAG")
    # the clearinghouse
    ex = jload(os.path.join(new_d, "clearinghouse", "export.json"))
    exo = jload(os.path.join(old_d, "clearinghouse", "export.json"))
    sk = (ex["contigs"].get("a1_credited_skipped") or {}).get("n") or 0
    row.update(old_contig_queries=exo["contigs"]["n"], contig_queries=ex["contigs"]["n"],
               old_read_pair_queries=(exo.get("read_pairs") or {}).get("n"),
               read_pair_queries=(ex.get("read_pairs") or {}).get("n"),
               hits_kept=bool((ex.get("hits") or {}).get("kept")))
    if sk != na["contigs_credited"] or ex["contigs"]["n"] + sk != ex["contigs"]["all_nohit"]["n"]:
        fail.append(f"clearinghouse: skipped {sk}, credited {na['contigs_credited']}, queries {ex['contigs']['n']}, "
                    f"every no-hit {ex['contigs']['all_nohit']['n']}")
    hb = ex.get("hits") or {}
    if not (hb.get("kept") and hb.get("searched_sha256") in (ex["contigs_sha256"], ex.get("contigs_sha256_all_nohit"))
            and hb == (exo.get("hits") or {})):
        fail.append(f"clearinghouse: hits block {json.dumps(hb)[:200]}")
    cs_n = jload(os.path.join(new_d, "clearinghouse", "summary.json"))["reads"]
    cs_o = jload(os.path.join(old_d, "clearinghouse", "summary.json"))["reads"]
    # the exported pairs are the no-hit pairs less the credited ones: the export shrinks by exactly the credit gained
    d_q = (row["old_read_pair_queries"] or 0) - (row["read_pair_queries"] or 0)
    d_c = na["read_pairs_credited"] - oa["read_pairs_credited"]
    if d_q != d_c:
        fail.append(f"reads: pair queries fell by {d_q:,}, pair credit rose by {d_c:,}")
    if row["contig_queries"] - row["old_contig_queries"] != oa["contigs_credited"] - na["contigs_credited"]:
        fail.append("clearinghouse: contig queries did not change by the contig credit lost")
    jn, jo = (cs_n.get("joint") or {}).get("profile_json") or {}, (cs_o.get("joint") or {}).get("profile_json") or {}
    sk_n, sk_o = (jn.get("sketch") or {}).get("sha256"), (jo.get("sketch") or {}).get("sha256")
    row["sketch_remade"] = bool(sk_n and sk_n != sk_o and str(jn.get("created")) > str(jo.get("created")))
    if d_c and not row["sketch_remade"]:
        fail.append(f"reads: pair credit changed but the joint profile was not remade (sketch {sk_o} -> {sk_n})")
    row.update(old_joint_share_pct=(cs_o.get("joint") or {}).get("share_pct"),
               joint_share_pct=(cs_n.get("joint") or {}).get("share_pct"),
               old_joint_genomes=(cs_o.get("joint") or {}).get("genomes"),
               joint_genomes=(cs_n.get("joint") or {}).get("genomes"))
    row["failures"] = "; ".join(fail)
    row["ok"] = not fail
    mv = mv.assign(sample=S, placed_identity=mv.m / mv.c.where(mv.c > 0),
                   credited_identity=mv.credited_m / mv.credited_c.where(mv.credited_c > 0),
                   credited_coverage=mv.credited_c / mv.length)
    mc = mc.assign(sample=S)
    return row, mc, mv[["sample", "fragment", "kind", "length", "mag", "m", "c", "placed_identity", "credited_mag",
                        "credited_m", "credited_c", "credited_identity", "credited_coverage", "move_tie_decided"]]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pre", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("samples", nargs="*")
    a = ap.parse_args(argv)
    prod = {r["sample"]: r for r in pd.read_csv(PROD, sep="\t").to_dict("records") if r["sample"] != "TOTAL"}
    samples = a.samples or sorted(os.listdir(a.pre))
    rows, mcs, mvs = [], [], []
    for S in samples:
        try:
            r, mc, mv = compare(S, a.pre, prod)
        except Exception as e:                                    # a missing or unreadable record: a failed row
            r, mc, mv = dict(sample=S, ok=False, failures=f"error: {type(e).__name__}: {e}"), None, None
        rows.append(r)
        if mc is not None:
            mcs.append(mc)
            mvs.append(mv)
        print(f"{S}: {'ok' if r['ok'] else 'FAIL ' + r['failures']}", flush=True)
    os.makedirs(a.out, exist_ok=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(a.out, "l3_per_sample.tsv"), sep="\t", index=False)
    mc = pd.concat(mcs, ignore_index=True) if mcs else pd.DataFrame()
    mv = pd.concat(mvs, ignore_index=True) if mvs else pd.DataFrame()
    if len(mc):
        keep = ["sample", "mag", "mag_qc_passed", "contigs_credited", "contig_bp_credited", "read_pairs_credited",
                "read_pair_bp_credited", "contigs_moved_in", "read_pairs_moved_in", "contigs_moved_out",
                "read_pairs_moved_out", "contigs_mag_failed_qc", "read_pairs_mag_failed_qc"]
        mc[keep].to_csv(os.path.join(a.out, "l3_mag_credit.tsv"), sep="\t", index=False)
    if len(mv):
        mv.to_csv(os.path.join(a.out, "l3_moves.tsv"), sep="\t", index=False)
    num = [c for c in df.columns if c not in ("sample", "failures", "ok", "hits_kept", "sketch_remade") and
           pd.api.types.is_numeric_dtype(df[c]) and not c.endswith(("_pct", "_genomes"))]
    tot = {c: (None if df[c].isna().all() else int(df[c].fillna(0).sum())) for c in num}
    dist = {}
    for kind in ("contig", "read_pair"):
        k = mv[mv.kind == kind] if len(mv) else mv
        dist[kind] = dict(n=int(len(k)),
                          credited_identity=quant(k.credited_identity) if len(k) else None,
                          placed_identity=quant(k.placed_identity) if len(k) else None,
                          credited_columns=quant(k.credited_c) if len(k) else None,
                          credited_coverage=quant(k.credited_coverage) if len(k) else None,
                          credited_identity_ge_placed=int((k.credited_identity >= k.placed_identity).sum())
                          if len(k) else 0,
                          tie_decided=int(k.move_tie_decided.astype(bool).sum()) if len(k) else 0)
    per_mag = None
    if len(mc):
        g = mc[mc.mag_qc_passed == 1]
        per_mag = dict(passing_mags=int(len(g)), passing_mags_with_credit=int(((g.contigs_credited > 0) |
                                                                              (g.read_pairs_credited > 0)).sum()),
                       failing_mags=int((mc.mag_qc_passed == 0).sum()),
                       contigs_per_credited_mag=quant(g.contigs_credited[g.contigs_credited > 0]),
                       read_pairs_per_credited_mag=quant(g.read_pairs_credited[g.read_pairs_credited > 0]),
                       top_read_pair_share=round(float(g.read_pairs_credited.max() / max(1, g.read_pairs_credited
                                                                                          .sum())), 4),
                       top_read_pair_mag=str(g.loc[g.read_pairs_credited.idxmax(), "mag"]) if len(g) else None)
    out = dict(samples=len(df), ok=int(df.ok.sum()), failed=df.loc[~df.ok, "sample"].tolist(), totals=tot,
               per_mag=per_mag, moves=dist, rule=A1_1220, pre=os.path.abspath(a.pre))
    with open(os.path.join(a.out, "l3_summary.json"), "w") as fh:
        json.dump(out, fh, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x))
    print(json.dumps(dict(samples=out["samples"], ok=out["ok"], failed=out["failed"]), indent=None))
    return 0 if out["ok"] == out["samples"] else 3


if __name__ == "__main__":
    sys.exit(main())
