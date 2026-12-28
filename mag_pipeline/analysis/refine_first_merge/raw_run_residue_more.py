"""More residue of the gate sample's raw test runs, added after the pre-deletion audit (refine-first merge, 2026-12-28).

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/refine_first_merge/raw_run_residue_more.py [--out-dir DIR]

raw_run_residue.py (parts A to F) recorded what the manuscript session's review found only in the raw runs. An
independent audit before the deletion (workflow of 2026-12-28 ~10:10-10:40 AM CST) found results that the manuscript,
the reports or the slide constants state but no kept record holds. This script recomputes them from the raw runs,
and writes raw_run_residue_more.json and .txt beside raw_run_residue.json (it never rewrites that file):
  E2. the greedy-cluster change of the unpinned control vs production under three matchings: top_gids as written
      (raw_run_residue part E: 13,656, production-only fragments counted as changed), top_gids as written over the
      fragments in both runs, and top_gids as an unordered set over the fragments in both runs (the manuscript
      session's rule: 13,099). top_gids is ';'-separated; part E tested the added reference with split(','), so its
      "to clusters on 1914406.3" counts only clusters whose top_gids is exactly 1914406.3 (both forms are given here);
  F2. why the 17 contigs leave the clearinghouse list: their rows in the control's and production's
      greedy/fragment_clusters.parquet and fragments/routing.tsv;
  G.  step 7 of the unpinned control vs production: E1 PAF lines (tags sorted, as compare_runs.py), the queries with
      any differing line and whether the control has a line on 1914406.3 for them, and the routing rows that differ
      (in full, paired by fragment, with per-column change counts);
  H.  the GTDB-only read profile (clearinghouse/reads/profile_gtdb_r232.tsv), production vs every arm: rows without
      the path columns, and file bytes once production's run folder is replaced by the arm's in the path column;
  I.  the pooled cluster genomes (pool/manifest.json, pool/cluster_qc.tsv) of the unpinned control vs production;
  J.  (added after the second check, 2026-12-28 ~11:20 AM CST) the step-8 contig map (clusters/work/contigs.paf.gz) of
      the unpinned control vs production keyed by contig name: its queries are named c<j> by their index in
      clusters/work/pool.npz contig_names, which shifts when the pool loses or gains contigs, so the raw-line share
      (12.4%) also counts lines that differ only in that name. Also per contig: same lines, different, only in one run;
  K.  greedy/clusters.tsv rows equal on every column (part D of raw_run_residue.py compares cluster, top_gids and
      n_members only).
  --parts J,K recomputes only those parts and merges them into the existing raw_run_residue_more.json.
Reads only. Stops without writing if any run folder is missing (the test runs were deleted after this ran).
"""
import argparse
import collections
import gzip
import hashlib
import json
import os
import sys

import pyarrow.parquet as pq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare_runs as CR  # noqa: E402

RUNS = os.path.abspath(os.path.join(HERE, "..", "..", "runs"))
S = "R2_restored_D_shore"
PROD = os.path.join(RUNS, "salterns_all", f"{S}.combined_031")
CTRL = os.path.join(RUNS, "salterns_rf", f"{S}.rf_control")
ARMS = {k: os.path.join(RUNS, "salterns_rf", f"{S}.{k}") for k in ("rf_control_pinned", "rf_control", "rf", "rf_merged")}
EXTRA = "1914406.3"


def tsv(path, drop_volatile=False):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        keep = [i for i, c in enumerate(head) if not (drop_volatile and CR.VOLATILE.search(c))]
        rows = []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows.append([f[i] if i < len(f) else "" for i in keep])
    return [head[i] for i in keep], rows


def clusters(run):
    h, rs = tsv(os.path.join(run, "greedy", "clusters.tsv"))
    ix = {c: i for i, c in enumerate(h)}
    return {int(r[ix["cluster"]]): r[ix["top_gids"]] for r in rs}


def frag_clusters(run, cols=("fragment", "cluster")):
    t = pq.read_table(os.path.join(run, "greedy", "fragment_clusters.parquet"), columns=list(cols)).to_pydict()
    return t


def part_e2():
    ca, cb = clusters(PROD), clusters(CTRL)
    fa, fb = frag_clusters(PROD), frag_clusters(CTRL)
    ma = dict(zip(fa["fragment"], fa["cluster"]))
    mb = dict(zip(fb["fragment"], fb["cluster"]))

    def key(cl, c, as_set):
        if c is None or c < 0:
            return "unclustered"
        t = cl.get(c)
        if t is None:
            return f"none:{c}"
        return frozenset(t.split(";")) if as_set else t

    res = {}
    for name, as_set, both_only in (("ordered_incl_production_only", False, False), ("ordered_both", False, True),
                                    ("set_both", True, True)):
        changed = to_exact = to_any = 0
        for f, c in ma.items():
            if f not in mb:
                if both_only:
                    continue
                changed += 1          # as raw_run_residue part E: a production-only fragment counts as changed
                continue
            ka, kb = key(ca, c, as_set), key(cb, mb[f], as_set)
            if ka != kb:
                changed += 1
                tb = cb.get(mb[f], "") if mb[f] is not None and mb[f] >= 0 else ""
                to_exact += tb == EXTRA
                to_any += EXTRA in tb.split(";")
        res[name] = {"changed": changed, "to_cluster_top_exactly_extra": to_exact,
                     "to_cluster_with_extra_in_top": to_any}
    sa = collections.Counter(frozenset(t.split(";")) for t in ca.values())
    sb = collections.Counter(frozenset(t.split(";")) for t in cb.values())
    oa = collections.Counter(ca.values())
    ob = collections.Counter(cb.values())
    reordered = []
    for c, t in sorted(cb.items()):
        s = frozenset(t.split(";"))
        if t not in oa and s in sa:
            pa = [k for k, v in ca.items() if frozenset(v.split(";")) == s]
            n = sum(1 for f, x in mb.items() if x == c)
            reordered.append({"control_cluster": c, "control_top": t, "production_clusters": pa,
                              "production_tops": [ca[k] for k in pa], "control_fragments": n})
    return {"n_fragments_prod": len(ma), "n_fragments_control": len(mb),
            "fragments_in_both": len(set(ma) & set(mb)), "only_prod": len(set(ma) - set(mb)),
            "only_control": len(set(mb) - set(ma)), "matchings": res,
            "clusters_recurring_by_top_string": sum(min(oa[t], ob[t]) for t in set(oa) & set(ob)),
            "clusters_recurring_by_top_set": sum(min(sa[t], sb[t]) for t in set(sa) & set(sb)),
            "control_clusters_top_reordered": reordered,
            "control_clusters_top_exactly_extra": sum(t == EXTRA for t in cb.values()),
            "control_clusters_with_extra_in_top": sum(EXTRA in t.split(";") for t in cb.values()),
            "production_clusters_with_extra_in_top": sum(EXTRA in t.split(";") for t in ca.values()),
            "note": "top_gids is ';'-separated; raw_run_residue part E split on ',' (exact match to 1914406.3)"}


def part_f2():
    r = json.load(open(os.path.join(HERE, "gate_R2D", "raw_run_residue.json")))
    contigs = [x[0] for x in r["F_credit_and_calls_control_vs_prod"]["clearinghouse/contig_calls.tsv"]["only_prod"]]
    want = set(contigs)
    out = {"contigs": contigs, "n": len(contigs)}
    for name, run in (("production", PROD), ("control", CTRL)):
        cols = ["fragment", "kind", "length", "cluster", "n_tophits", "best_gid", "best_identity", "status",
                "nohit_route"]
        t = pq.read_table(os.path.join(run, "greedy", "fragment_clusters.parquet"), columns=cols).to_pydict()
        fc = {}
        for i, f in enumerate(t["fragment"]):
            if f in want:
                fc[f] = {c: t[c][i] for c in cols}
        h, rows = tsv(os.path.join(run, "fragments", "routing.tsv"))
        rt = {x[0]: dict(zip(h, x)) for x in rows if x[0] in want}
        cl = clusters(run)
        for f in fc.values():
            c = f["cluster"]
            f["cluster_top_gids"] = cl.get(c) if c is not None and c >= 0 else None
        out[name] = {"fragment_clusters": fc, "routing": rt}
    tally = collections.Counter()
    for c in contigs:
        x = out["control"]["fragment_clusters"].get(c)
        rt = out["control"]["routing"].get(c, {})
        if x and x.get("status") == "clustered":
            tally[f"control step 8 clustered, top_gids {x.get('cluster_top_gids')}"] += 1
        elif EXTRA in rt.get("genome_key", ""):
            tally[f"control step 7 routed to {rt.get('genome_key')} ({rt.get('route')})"] += 1
        else:
            tally[f"control other: fc={None if not x else x.get('status')} route={rt.get('route')}"] += 1
    out["control_status_tally"] = dict(tally)
    out["production_status_tally"] = dict(collections.Counter(
        f"fc={(out['production']['fragment_clusters'].get(c) or {}).get('status')} "
        f"route={out['production']['routing'].get(c, {}).get('route')} "
        f"reason={out['production']['routing'].get(c, {}).get('reason', '').split(':')[0]}" for c in contigs))
    out["control_reason_heads"] = dict(collections.Counter(
        out["control"]["routing"].get(c, {}).get("reason", "").split(":")[0] for c in contigs))
    return out


def paf_lines(path):
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            yield "\t".join(f[:12] + sorted(f[12:]))


def part_g():
    la = collections.Counter(paf_lines(os.path.join(PROD, "fragments", "e1", "hits.paf.gz")))
    lb = collections.Counter(paf_lines(os.path.join(CTRL, "fragments", "e1", "hits.paf.gz")))
    oa, ob = la - lb, lb - la
    q_ctrl_extra = collections.defaultdict(bool)
    for line in lb:
        f = line.split("\t", 6)
        if f[5].split("|")[0] == EXTRA:
            q_ctrl_extra[f[0]] = True
    qs = sorted({x.split("\t", 1)[0] for x in oa} | {x.split("\t", 1)[0] for x in ob})
    diff_lines_extra = {x.split("\t", 1)[0] for x in ob if x.split("\t", 6)[5].split("|")[0] == EXTRA}
    e1 = {"lines_prod": sum(la.values()), "lines_control": sum(lb.values()), "only_prod": sum(oa.values()),
          "only_control": sum(ob.values()), "queries_with_a_differing_line": len(qs),
          "of_which_control_has_any_line_on_extra": sum(q_ctrl_extra[q] for q in qs),
          "of_which_a_differing_control_line_is_on_extra": len(diff_lines_extra),
          "queries": [[q, int(q_ctrl_extra[q]), int(q in diff_lines_extra)] for q in qs],
          "queries_columns": ["query", "control_has_line_on_extra", "differing_control_line_on_extra"],
          "definition": "PAF lines with the 12 fixed columns and sorted tags (compare_runs.py); multiset difference"}
    h, ra = tsv(os.path.join(PROD, "fragments", "routing.tsv"))
    _, rb = tsv(os.path.join(CTRL, "fragments", "routing.tsv"))
    ca = collections.Counter("\t".join(x) for x in ra)
    cb = collections.Counter("\t".join(x) for x in rb)
    da = [x.split("\t") for x in (ca - cb).elements()]
    db = [x.split("\t") for x in (cb - ca).elements()]
    pa = {x[0]: x for x in da}
    pb = {x[0]: x for x in db}
    col_changes = collections.Counter()
    for f in set(pa) & set(pb):
        for i, c in enumerate(h):
            if pa[f][i] != pb[f][i]:
                col_changes[c] += 1
    frags = sorted(set(pa) | set(pb))
    names_extra = lambda x: EXTRA in x[h.index("genome_key")] or EXTRA in x[h.index("reason")]  # noqa: E731
    routing = {"rows": len(ra), "only_prod": len(da), "only_control": len(db), "fragments": len(frags),
               "paired": len(set(pa) & set(pb)), "column_changes": dict(col_changes),
               "fragments_with_control_e1_line_on_extra": sum(q_ctrl_extra[f] for f in frags),
               "fragments_with_a_row_naming_extra": sum(1 for f in frags
                                                        if (f in pa and names_extra(pa[f])) or
                                                        (f in pb and names_extra(pb[f]))),
               "control_rows_naming_extra": sum(names_extra(x) for x in db),
               "production_rows_naming_extra": sum(names_extra(x) for x in da),
               "genome_key_changed": sum(1 for f in set(pa) & set(pb)
                                         if pa[f][h.index("genome_key")] != pb[f][h.index("genome_key")]),
               "route_changed": sum(1 for f in set(pa) & set(pb) if pa[f][h.index("route")] != pb[f][h.index("route")]),
               "columns": h, "production_rows": da, "control_rows": db}
    return {"e1": e1, "routing": routing}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def part_h():
    rel = os.path.join("clearinghouse", "reads", "profile_gtdb_r232.tsv")
    pp = os.path.join(PROD, rel)
    hp, rp = tsv(pp, drop_volatile=True)
    raw_p = open(pp, "rb").read()
    out = {"columns_compared": hp, "production_rows": len(rp), "production_sha256": sha(raw_p)}
    for name, arm in ARMS.items():
        pa = os.path.join(arm, rel)
        if not os.path.isfile(pa):
            out[name] = {"status": "missing"}
            continue
        ha, ra = tsv(pa, drop_volatile=True)
        cp = collections.Counter(map(tuple, rp))
        ca = collections.Counter(map(tuple, ra))
        raw_a = open(pa, "rb").read()
        swapped = raw_p.replace(os.path.realpath(PROD).encode(), os.path.realpath(arm).encode()).replace(
            PROD.encode(), arm.encode())
        out[name] = {"rows": len(ra), "header_equal": ha == hp,
                     "only_prod": [list(x) for x in (cp - ca).elements()],
                     "only_arm": [list(x) for x in (ca - cp).elements()],
                     "status": "equal" if cp == ca and ha == hp else "differ",
                     "arm_sha256": sha(raw_a), "bytes_equal_once_run_folder_swapped": sha(swapped) == sha(raw_a)}
    return out


def part_i():
    out = {}
    for name, run in (("production", PROD), ("control", CTRL)):
        m = json.load(open(os.path.join(run, "pool", "manifest.json")))
        pooled = {k: {x: v.get(x) for x in ("cluster", "tier", "genomes", "checkm2_completeness",
                                            "checkm2_contamination", "gunc_pass", "n_contigs", "contig_bp")}
                  for k, v in m.items() if k != "_meta" and isinstance(v, dict) and v.get("source") == "cluster_genome"}
        h, rows = tsv(os.path.join(run, "pool", "cluster_qc.tsv"))
        ix = {c: i for i, c in enumerate(h)}
        qc = {}
        for r in rows:
            if r[ix["genome_key"]].endswith(("greedy.0003", "greedy.0009", "greedy.0059")) or r[ix["genome_key"]] in pooled:
                qc[r[ix["genome_key"]]] = {c: r[ix[c]] for c in ("cluster", "n_members", "outcome", "built_refs",
                                                                  "checkm2_completeness", "checkm2_contamination",
                                                                  "gunc_pass", "keep")}
        out[name] = {"pooled_cluster_genomes": pooled, "cluster_qc_rows": qc,
                     "n_pool_entries": sum(1 for k in m if k != "_meta")}
    return out


def contig_map(run):
    """Lines of clusters/work/contigs.paf.gz with the query cN replaced by its contig name and the tags sorted."""
    import numpy as np
    names = np.load(os.path.join(run, "clusters", "work", "pool.npz"), allow_pickle=False)["contig_names"].tolist()
    raw, keyed = collections.Counter(), collections.Counter()
    for line in paf_lines(os.path.join(run, "clusters", "work", "contigs.paf.gz")):
        raw[line] += 1
        q, rest = line.split("\t", 1)
        keyed[names[int(q[1:])] + "\t" + rest] += 1
    return names, raw, keyed


def part_j():
    na, ra, ka = contig_map(PROD)
    nb, rb, kb = contig_map(CTRL)
    ia = {n: i for i, n in enumerate(na)}
    ib = {n: i for i, n in enumerate(nb)}
    both = set(ia) & set(ib)
    by_a, by_b = collections.defaultdict(collections.Counter), collections.defaultdict(collections.Counter)
    for line, c in ka.items():
        by_a[line.split("\t", 1)[0]][line] += c
    for line, c in kb.items():
        by_b[line.split("\t", 1)[0]][line] += c
    hit = set(by_a) | set(by_b)
    same = sum(1 for q in hit if by_a.get(q) == by_b.get(q))
    only_a_q = sum(1 for q in hit if q in by_a and q not in by_b)
    only_b_q = sum(1 for q in hit if q in by_b and q not in by_a)
    differ = [q for q in hit if q in by_a and q in by_b and by_a[q] != by_b[q]]
    extra_q = sum(1 for q in differ if any(l.split("\t", 6)[5].split("|")[0] == EXTRA for l in by_b[q]))
    core11 = lambda c: collections.Counter({"\t".join(l.split("\t")[:11]): 0 for l in c}) + collections.Counter(  # noqa: E731
        "\t".join(l.split("\t")[:11]) for l in c.elements())
    differ_tags_only = sum(1 for q in differ if core11(by_a[q]) == core11(by_b[q]))
    gained = [q for q in hit if q in by_b and q not in by_a]
    lost = [q for q in hit if q in by_a and q not in by_b]
    oka, okb = ka - kb, kb - ka
    ora, orb = ra - rb, rb - ra
    # lines that differ only in MAPQ or the tags (columns 1-11 equal)
    core = lambda c: collections.Counter("\t".join(l.split("\t")[:11]) for l in c.elements())  # noqa: E731
    cka, ckb = core(oka), core(okb)
    return {"lines_prod": sum(ra.values()), "lines_control": sum(rb.values()),
            "raw_only_prod": sum(ora.values()), "raw_only_control": sum(orb.values()),
            "raw_share_prod": round(sum(ora.values()) / sum(ra.values()), 6),
            "named_only_prod": sum(oka.values()), "named_only_control": sum(okb.values()),
            "named_share_prod": round(sum(oka.values()) / sum(ka.values()), 6),
            "named_only_prod_but_cols_1_11_matched": sum(oka.values()) - sum((cka - ckb).values()),
            "pool_contigs_prod": len(na), "pool_contigs_control": len(nb), "pool_only_prod": len(set(ia) - set(ib)),
            "pool_only_control": len(set(ib) - set(ia)),
            "contigs_renumbered": sum(1 for n in both if ia[n] != ib[n]),
            "contigs_with_hits": len(hit), "contigs_same_lines": same, "contigs_lines_differ": len(differ),
            "contigs_hits_only_prod": only_a_q, "contigs_hits_only_control": only_b_q,
            "contigs_differ_with_a_control_line_on_extra": extra_q,
            "contigs_differ_only_in_mapq_or_tags": differ_tags_only,
            "contigs_with_hits_in_both": sum(1 for q in hit if q in by_a and q in by_b),
            "contigs_with_hits_prod": len(by_a), "contigs_with_hits_control": len(by_b),
            "hits_only_prod_left_the_pool": sum(1 for q in lost if q not in ib),
            "hits_only_control_new_to_the_pool": sum(1 for q in gained if q not in ia),
            "hits_only_control_with_a_line_on_extra": sum(1 for q in gained if any(
                l.split("\t", 6)[5].split("|")[0] == EXTRA for l in by_b[q])),
            "named_share_control": round(sum(okb.values()) / sum(kb.values()), 6),
            "definition": "PAF lines, 12 fixed columns and sorted tags (compare_runs.py); 'named' replaces the query cN "
                          "with pool.npz contig_names[N] of its own run; 'cols_1_11_matched' are named lines whose "
                          "first 11 columns (query to alignment length) match a line of the other run, i.e. they "
                          "differ only in MAPQ or tags (s2, tp, ...)"}


def part_k():
    out = {}
    ha, ra = tsv(os.path.join(PROD, "greedy", "clusters.tsv"))
    hb, rb = tsv(os.path.join(CTRL, "greedy", "clusters.tsv"))
    ia, ib = {r[0]: r for r in ra}, {r[0]: r for r in rb}
    full = [c for c in ia if c in ib and ia[c] == ib[c]]
    ix = {c: i for i, c in enumerate(ha)}
    key = lambda r: (r[ix["cluster"]], r[ix["top_gids"]], r[ix["n_members"]])  # noqa: E731
    part = [c for c in ia if c in ib and key(ia[c]) == key(ib[c])]
    out = {"header_equal": ha == hb, "rows_equal_all_columns": len(full),
           "rows_equal_on_cluster_top_gids_n_members": len(part),
           "equal_on_those_but_not_all": [{"cluster": c, "prod": ia[c], "control": ib[c],
                                           "columns_differ": [h for i, h in enumerate(ha) if ia[c][i] != ib[c][i]]}
                                          for c in part if c not in set(full)]}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=os.path.join(HERE, "gate_R2D"))
    ap.add_argument("--parts", default="E2,F2,G,H,I,J,K",
                    help="parts to compute; the others are read from the existing raw_run_residue_more.json")
    a = ap.parse_args()
    for d in [PROD, *ARMS.values()]:
        if not os.path.isdir(d):
            raise SystemExit(f"raw_run_residue_more: {d} is missing; nothing written (the test runs were deleted)")
    out = os.path.join(a.out_dir, "raw_run_residue_more.json")
    parts = set(a.parts.split(","))
    res = {"sample": S, "runs": {"production": PROD, **ARMS}, "extra_reference": EXTRA}
    if parts != {"E2", "F2", "G", "H", "I", "J", "K"}:
        res = json.load(open(out))
    for p, k, f in (("E2", "E2_fragment_cluster_matchings", part_e2), ("F2", "F2_seventeen_contigs", part_f2),
                    ("G", "G_step7_control_vs_prod", part_g), ("H", "H_read_profile_gtdb", part_h),
                    ("I", "I_pooled_cluster_genomes", part_i), ("J", "J_contig_map_by_name", part_j),
                    ("K", "K_greedy_cluster_rows", part_k)):
        if p in parts:
            res[k] = f()
            print(f"{p} done", file=sys.stderr)
    os.makedirs(a.out_dir, exist_ok=True)
    with open(out + ".tmp", "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    os.replace(out + ".tmp", out)
    e2, f2, g, hh, ii = (res[k] for k in ("E2_fragment_cluster_matchings", "F2_seventeen_contigs",
                                          "G_step7_control_vs_prod", "H_read_profile_gtdb", "I_pooled_cluster_genomes"))
    lines = [f"E2 fragments: production {e2['n_fragments_prod']:,}, control {e2['n_fragments_control']:,}, in both "
             f"{e2['fragments_in_both']:,} (only production {e2['only_prod']}, only control {e2['only_control']})"]
    for k, v in e2["matchings"].items():
        lines.append(f"  matching {k}: {v['changed']:,} change cluster; into a cluster whose top_gids is exactly "
                     f"{EXTRA}: {v['to_cluster_top_exactly_extra']:,}; into one with {EXTRA} among its top_gids: "
                     f"{v['to_cluster_with_extra_in_top']:,}")
    lines.append(f"  clusters recurring by top_gids string {e2['clusters_recurring_by_top_string']:,}, as a set "
                 f"{e2['clusters_recurring_by_top_set']:,}; control clusters whose top_gids only reorder production's: "
                 + "; ".join(f"{x['control_cluster']} ({x['control_fragments']:,} fragments, {x['control_top']} vs "
                             f"{x['production_tops']})" for x in e2["control_clusters_top_reordered"]))
    lines.append(f"  control clusters with top_gids exactly {EXTRA}: {e2['control_clusters_top_exactly_extra']}, with "
                 f"{EXTRA} among them: {e2['control_clusters_with_extra_in_top']}; production: "
                 f"{e2['production_clusters_with_extra_in_top']}")
    lines.append(f"F2 the {f2['n']} contigs that leave the clearinghouse list, in the control: {f2['control_status_tally']}")
    lines.append(f"  in production: {f2['production_status_tally']}; control step-7 reasons: {f2['control_reason_heads']}")
    e1, rt = g["e1"], g["routing"]
    lines.append(f"G E1 lines production {e1['lines_prod']:,}, control {e1['lines_control']:,}; only production "
                 f"{e1['only_prod']:,}, only control {e1['only_control']:,}; queries with a differing line "
                 f"{e1['queries_with_a_differing_line']:,}, of which the control has a line on {EXTRA}: "
                 f"{e1['of_which_control_has_any_line_on_extra']:,} (a differing control line on it: "
                 f"{e1['of_which_a_differing_control_line_is_on_extra']:,})")
    lines.append(f"  routing rows {rt['rows']:,}: only production {rt['only_prod']}, only control {rt['only_control']} "
                 f"({rt['fragments']} fragments, {rt['paired']} paired); column changes {rt['column_changes']}; "
                 f"genome changed {rt['genome_key_changed']}, route changed {rt['route_changed']}; fragments with a "
                 f"control E1 line on {EXTRA} {rt['fragments_with_control_e1_line_on_extra']}; fragments with a row "
                 f"naming it {rt['fragments_with_a_row_naming_extra']} (control rows {rt['control_rows_naming_extra']}, "
                 f"production rows {rt['production_rows_naming_extra']})")
    lines.append(f"H GTDB-only read profile, production {hh['production_rows']} rows: " + "; ".join(
        f"{k} {v['status']}" + (f" (only production {len(v['only_prod'])}, only arm {len(v['only_arm'])}; bytes equal "
                                f"once the run folder is swapped: {v['bytes_equal_once_run_folder_swapped']})"
                                if v.get("status") != "missing" else "")
        for k, v in hh.items() if isinstance(v, dict)))
    for name in ("production", "control"):
        p = ii[name]["pooled_cluster_genomes"]
        lines.append(f"I {name} pooled cluster genomes: " + "; ".join(
            f"{k.split('__')[-1]} on {','.join(v['genomes'] or [])} CheckM2 {v['checkm2_completeness']}/"
            f"{v['checkm2_contamination']}" for k, v in sorted(p.items())))
    j = res.get("J_contig_map_by_name")
    if j:
        lines.append(f"J step-8 contig map, control vs production: raw lines (query named by pool index) only production "
                     f"{j['raw_only_prod']:,} of {j['lines_prod']:,} ({100 * j['raw_share_prod']:.1f}%), only control "
                     f"{j['raw_only_control']:,} of {j['lines_control']:,}; keyed by contig name only production "
                     f"{j['named_only_prod']:,} ({100 * j['named_share_prod']:.2f}%), only control "
                     f"{j['named_only_control']:,}, of production's {j['named_only_prod_but_cols_1_11_matched']:,} "
                     f"differ only in MAPQ or tags")
        lines.append(f"  pool {j['pool_contigs_prod']:,} vs {j['pool_contigs_control']:,} contigs (only production "
                     f"{j['pool_only_prod']}, only control {j['pool_only_control']}), {j['contigs_renumbered']:,} "
                     f"renumbered; contigs with hits {j['contigs_with_hits']:,}: same lines {j['contigs_same_lines']:,}, "
                     f"lines differ {j['contigs_lines_differ']:,} ({j['contigs_differ_with_a_control_line_on_extra']:,} "
                     f"of them with a control line on {EXTRA}; {j['contigs_differ_only_in_mapq_or_tags']:,} only in MAPQ or "
                     f"tags), hits only in production {j['contigs_hits_only_prod']} ({j['hits_only_prod_left_the_pool']} of "
                     f"them left the pool), only in the control {j['contigs_hits_only_control']} "
                     f"({j['hits_only_control_new_to_the_pool']} new to the pool, "
                     f"{j['hits_only_control_with_a_line_on_extra']} with a line on {EXTRA}); with hits in production "
                     f"{j['contigs_with_hits_prod']:,}, in the control {j['contigs_with_hits_control']:,}, in both "
                     f"{j['contigs_with_hits_in_both']:,}; control's named share {100 * j['named_share_control']:.2f}%")
    k = res.get("K_greedy_cluster_rows")
    if k:
        lines.append(f"K greedy/clusters.tsv rows equal on every column {k['rows_equal_all_columns']}, on cluster, "
                     f"top_gids and n_members {k['rows_equal_on_cluster_top_gids_n_members']} (raw_run_residue part D's "
                     f"'cluster_rows_identical'); the others differ in "
                     + "; ".join(f"cluster {x['cluster']}: {x['columns_differ']}" for x in k["equal_on_those_but_not_all"]))
    with open(os.path.join(a.out_dir, "raw_run_residue_more.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
