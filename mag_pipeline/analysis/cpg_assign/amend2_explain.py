"""Amendment 2, descriptive (RULE.md, declared 2026-12-09 about 7:45 PM CST):
(A) the orphans and seeds that separate V5 / V5a from V1c / V1a;
(B) the uninformative read pairs;
(C) F-genus (fold at species or genus only) on every saved amendment-1 state;
(D) the pinned reads by taxfold fold rank.
Run from prFBA-taxfold/: python mag_pipeline/analysis/cpg_assign/amend2_explain.py <common args> --out <dir>"""
import argparse
import collections
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")))
from mag_pipeline import common as C          # noqa: E402
from mag_pipeline import cpg_algos as G       # noqa: E402
from mag_pipeline import taxfold as T         # noqa: E402

ROOT = os.path.dirname(os.path.abspath(__file__))
STATES = ("V0", "V1c", "V1a", "V2c", "V2a", "V3", "V4", "V5", "V5a")


def tier_of_identity(x):
    from mag_pipeline import cluster as K
    return K.tier_of(x)


def best_ref(ctx, fids):
    """Per fragment: best gid by matched bases, its matched bases and identity, and its number of hit gids."""
    H, Hc = ctx.Hm.tocsr(), ctx.Hc.tocsr()
    out = []
    for f in fids:
        a, b = H.indptr[f], H.indptr[f + 1]
        if a == b:
            out.append((-1, 0.0, None, 0))
            continue
        idx, m = H.indices[a:b], H.data[a:b]
        k = int(np.lexsort((ctx.gid_rank[idx], -m))[0])
        g = int(idx[k])
        c = Hc[f, g]
        out.append((g, float(m[k]), float(m[k] / c) if c > 0 else None, int(b - a)))
    return out


def seeds_and_orphans(ctx, lin, v, src, half="even"):
    st_src, _ = G.load_saved_state(ctx, ROOT, src, half)
    st_v, _ = G.load_saved_state(ctx, ROOT, v, half)
    gsrc = pd.read_csv(os.path.join(ROOT, f"amend1_{src}_{half}", "genomes.tsv"), sep="\t", keep_default_na=False)
    init_holder = collections.defaultdict(list)                     # gid -> initial `_c` genomes holding it
    for row in ctx.c_rows:
        for g in ctx.init_members[row]:
            init_holder[g].append(ctx.tnames[row])
    fate = dict(zip(gsrc.genome, gsrc.dissolved))                   # "it;reason" or ";"
    final_refs = {n: set(str(r).split(";")) - {""} for n, r in zip(gsrc.genome, gsrc.refs)}
    assigned = np.zeros(ctx.nfrag, bool)
    assigned[st_src.cur[0]] = True
    orph = ctx.free & ctx.build & (ctx.omega > 0) & ~assigned
    ids = np.flatnonzero(orph)
    br = best_ref(ctx, ids)
    rows = []
    for f, (g, m, ident, nh) in zip(ids, br):
        gname = str(ctx.vocab[g])
        holders = init_holder.get(g, [])
        if not holders:
            why = "never held by a step-8 genome"
        else:
            reasons = []
            for h in holders:
                d = fate.get(h, ";")
                if d and d != ";" and str(d).split(";")[-1]:
                    reasons.append("held by a genome that dissolved (" + str(d).split(";")[-1] + ")")
                elif gname not in final_refs.get(h, set()):
                    reasons.append("dropped by its surviving genome")
            why = sorted(reasons)[0] if reasons else "held (assigned elsewhere?)"
        lg = lin.get(gname) or {}
        rows.append(dict(fid=int(f), kind=ctx.kind[f], dest=str(ctx.dest[f]), best_ref=gname, matches=m,
                         identity=ident, tier=tier_of_identity(ident), n_hit_refs=nh, ref_status=why,
                         genus=lg.get("genus"), family=lg.get("family")))
    orphans = pd.DataFrame(rows)
    # seeds
    cover = pd.read_csv(os.path.join(ROOT, f"amend1_{v}_{half}", "cover.tsv"), sep="\t", keep_default_na=False)
    gv = pd.read_csv(os.path.join(ROOT, f"amend1_{v}_{half}", "genomes.tsv"), sep="\t", keep_default_na=False)
    gv["alive_b"] = gv.alive.astype(str).str.lower().eq("true")
    live_c = gv[(gv.cls == "cgenome") & gv.alive_b]
    live_genera = {(lin.get(x) or {}).get("genus") for r in live_c.refs for x in str(r).split(";") if x}
    live_fams = {(lin.get(x) or {}).get("family") for r in live_c.refs for x in str(r).split(";") if x}
    f, t, w = st_v.cur
    mass = collections.Counter()
    for t_, w_ in zip(t, w):
        mass[st_v.names[t_]] += w_
    srows = []
    seed_status = dict(zip(orphans.best_ref, orphans.ref_status))
    for r in gv[gv.cls == "seed"].itertuples():
        seed_gid = r.genome.split("seed.", 1)[1]
        lg = lin.get(seed_gid) or {}
        top = str(r.refs).split(";")[0] if r.refs else ""
        if not r.alive_b:
            rel = "dissolved"
        elif not lg:
            rel = "no GTDB lineage"
        elif lg.get("genus") in live_genera:
            rel = "congener of a step-8 genome (same genus)"
        elif lg.get("family") in live_fams:
            rel = "same family as a step-8 genome"
        else:
            rel = "family new to the `_c` genomes"
        st_row = int(np.flatnonzero(np.array(st_v.names, dtype=object) == r.genome)[0])
        ident = None
        if r.alive_b and st_v.mem[st_row]:
            _, ident, _, _ = G.genome_top_tier(ctx, st_v, st_row)
        srows.append(dict(seed=seed_gid, alive=r.alive_b, final_refs=r.refs, n_refs=len([x for x in str(r.refs).split(";") if x]),
                          top_changed=bool(top and top != seed_gid), members=mass.get(r.genome, 0.0),
                          identity=ident, tier=tier_of_identity(ident), genus=lg.get("genus"),
                          family=lg.get("family"), species=lg.get("species"), relation=rel,
                          ref_status=seed_status.get(seed_gid, "no build orphan had it as best")))
    seeds = pd.DataFrame(srows)
    # orphans that stay orphans
    a2 = np.zeros(ctx.nfrag, bool)
    a2[st_v.cur[0]] = True
    orphans["seeded"] = a2[orphans.fid.to_numpy()]
    per_ref = orphans[~orphans.seeded].groupby("best_ref").size()
    return orphans, seeds, per_ref


def uninformative(ctx, lin):
    dest = ctx.dest.astype(str)
    mk = ctx.free & (dest == "unclustered:uninformative") & (ctx.kind == "read_pair") & (ctx.omega > 0)
    ids = np.flatnonzero(mk)
    H = ctx.Hm.tocsr()
    rows = []
    for f in ids:
        a, b = H.indptr[f], H.indptr[f + 1]
        idx, m = H.indices[a:b], H.data[a:b]
        best = m.max()
        near = idx[m >= 0.9 * best - 1e-9]
        names = [str(ctx.vocab[g]) for g in near]
        gen = {(lin.get(x) or {}).get("genus") for x in names} - {None}
        fam = {(lin.get(x) or {}).get("family") for x in names} - {None}
        k = int(np.argmax(m))
        c = ctx.Hc[f, int(idx[k])]
        rows.append(dict(fid=int(f), n_hit_genomes=int(b - a), n_near=len(near), n_near_genera=len(gen),
                         n_near_families=len(fam), best_identity=float(m[k] / c) if c > 0 else None,
                         best_genus=(lin.get(str(ctx.vocab[int(idx[k])])) or {}).get("genus"),
                         best_family=(lin.get(str(ctx.vocab[int(idx[k])])) or {}).get("family"),
                         censored=bool(ctx.censored[f]), bp=float(ctx.bp[f])))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    for k in ("--run-dir", "--work", "--taxfold-dir", "--cpg-dir", "--cpg-hits-dir", "--exclude-credited-from",
              "--out"):
        ap.add_argument(k, required=True)
    ap.add_argument("--mag-refs", default="groups")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    ctx = G.Ctx(a, "even")
    fin = G.fold_inputs(ctx)
    lin = fin[1]
    res = {}
    # (A)
    for v, src in (("V5", "V1c"), ("V5a", "V1a")):
        orphans, seeds, per_ref = seeds_and_orphans(ctx, lin, v, src)
        orphans.to_parquet(os.path.join(a.out, f"orphans_{src}_even.parquet"), index=False)
        seeds.to_csv(os.path.join(a.out, f"seeds_{v}_even.tsv"), sep="\t", index=False)
        rp = orphans[orphans.kind == "read_pair"]
        live = seeds[seeds.alive]
        res[v] = dict(
            orphans=dict(collections.Counter(orphans.kind)),
            orphan_rp_by_dest=dict(collections.Counter(rp.dest)),
            orphan_rp_by_ref_status=dict(collections.Counter(rp.ref_status)),
            orphan_rp_by_tier=dict(collections.Counter(rp.tier)),
            orphan_rp_identity_median=float(rp.identity.median()),
            orphan_rp_seeded=int(rp.seeded.sum()),
            orphan_rp_no_lineage=int(rp.genus.isna().sum()),
            seeds=int(len(seeds)), seeds_alive=int(len(live)),
            seeds_alive_relation=dict(collections.Counter(live.relation)),
            seeds_alive_tier=dict(collections.Counter(live.tier)),
            seeds_alive_ref_status=dict(collections.Counter(live.ref_status)),
            seed_members_quartiles=[float(x) for x in live.members.quantile([0.25, 0.5, 0.75])],
            seed_refs_mean=float(live.n_refs.mean()), seed_top_changed=int(live.top_changed.sum()),
            seed_top_families=live.groupby("family").members.sum().sort_values(ascending=False).head(8).round(1).to_dict(),
            remaining_orphan_refs=int(len(per_ref)),
            remaining_orphans_per_ref=dict(collections.Counter(pd.cut(per_ref, [0, 1, 4, 9, 1e9],
                                                                       labels=["1", "2-4", "5-9", ">=10"]).astype(str))),
            remaining_orphans_on_refs_with_1=int(per_ref[per_ref == 1].sum()))
    # (B)
    u = uninformative(ctx, lin)
    u.to_parquet(os.path.join(a.out, "uninformative_rp.parquet"), index=False)
    fc8 = pd.read_parquet(os.path.join(ctx.run_dir, "clusters", "fragment_clusters.parquet"), columns=["kind", "status"])
    s8 = json.load(open(os.path.join(ctx.run_dir, "clusters", "summary.json")))
    res["uninformative"] = dict(
        step8_status_counts={f"{k}|{s}": int(n) for (k, s), n in fc8.groupby(["kind", "status"]).size().items()},
        step8_cap_counts={k: {x: s8.get(k, {}).get(x) for x in ("capped", "cap_uninformative", "capped_kept")}
                          for k in ("reads", "contigs") if isinstance(s8.get(k), dict)},
        free_with_hits_both_halves=int(len(u)),
        n_near_quartiles=[float(x) for x in u.n_near.quantile([0.25, 0.5, 0.75])],
        n_near_gt50=int((u.n_near > 50).sum()),
        near_genera=dict(collections.Counter(pd.cut(u.n_near_genera, [-1, 1, 3, 10, 1e9],
                                                    labels=["1", "2-3", "4-10", ">10"]).astype(str))),
        near_families=dict(collections.Counter(pd.cut(u.n_near_families, [-1, 1, 3, 1e9],
                                                      labels=["1", "2-3", ">3"]).astype(str))),
        best_identity_quartiles=[float(x) for x in u.best_identity.quantile([0.25, 0.5, 0.75])],
        censored=int(u.censored.sum()),
        top_best_genera=u.best_genus.value_counts().head(10).to_dict(),
        top_best_families=u.best_family.value_counts().head(8).to_dict())
    # (C)
    rows = []
    for v in STATES:
        for half in ("even", "odd"):
            cx = ctx if half == "even" else None
            if cx is None:
                continue
            st, sims = G.load_saved_state(ctx, ROOT, v, half)
            summ, grows = G.fold_genus(ctx, st, sims, fin)
            pd.DataFrame(grows).to_csv(os.path.join(a.out, f"fold_genus_{v}_{half}.tsv"), sep="\t", index=False)
            rows.append(dict(variant=v, half=half, **{k: x for k, x in summ.items() if not isinstance(x, dict)},
                             by_rank=json.dumps(summ["by_rank"]), by_kind=json.dumps(summ["by_kind"])))
    pd.DataFrame(rows).to_csv(os.path.join(a.out, "fold_genus_saved_states.tsv"), sep="\t", index=False)
    # (D) pinned reads by taxfold fold rank
    fc = ctx.X["fc"]
    tf = {int(r["cluster"]): (r.get("fold_rank") or "", r.get("fold_kind") or "")
          for r in C.read_tsv(os.path.join(a.taxfold_dir, "clusters.tsv"))}
    pin = ctx.pinned & (ctx.kind == "read_pair")
    cl = fc.cluster.to_numpy()
    cnt = collections.Counter()
    for i in np.flatnonzero(pin):
        d = str(ctx.dest[i])
        if d == "pooled":
            cnt["pooled"] += 1
        else:
            r, k = tf.get(int(cl[i]), ("?", "?"))
            cnt[f"{k}:{r}"] += 1
    res["pinned_rp_by_fold"] = dict(cnt)
    json.dump(res, open(os.path.join(a.out, "explain.json"), "w"), indent=1, default=str)
    print(json.dumps(res, indent=1, default=str))
    print(pd.DataFrame(rows)[["variant", "half", "genomes", "folding", "folding_seeds", "family_only_kept",
                              "no_gtdb_lineage", "free_rp_on_folding", "free_rp_on_family_only",
                              "test_read_pair_share_omega_before", "test_read_pair_share_omega_after_fold",
                              "by_rank"]].to_string())


if __name__ == "__main__":
    main()
