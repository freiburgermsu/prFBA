"""Amendment 5, descriptive (Andrew 2026-12-09 ~10 PM CST: "elaborate and quantify the situations in decisions 1) and 3)").

(1) Subset genomes under G1s: live `_c` genomes whose reference set is a proper subset of another live genome's. How
    many, how much they hold, whether their fragments are exact ties with the superset, how the subset's reference
    relates to the superset taxonomically, and (from the G1m state) what merging them does.
(3) The fragments step 8 still calls uninformative at -N 1000: how many near-best REFDB genomes, genera and families
    they have, how many G1s genomes lie within 0.9 x their best, what G1s does with them now, and what "unassigned"
    and "split" would each mean.

Run from prFBA-taxfold/: python mag_pipeline/analysis/cpg_assign/amend5_decisions.py <common args> --tag _genus_n1000
    --tophits <tophits_n1000.npz> --out <dir>
"""
import argparse
import collections
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")))
from mag_pipeline import cluster as K         # noqa: E402
from mag_pipeline import cpg_algos as G       # noqa: E402
from mag_pipeline import cpg_assign as A      # noqa: E402

ROOT = os.path.dirname(os.path.abspath(__file__))


def q(x, ps=(10, 25, 50, 75, 90)):
    x = np.asarray(x, float)
    return [round(float(v), 3) for v in np.percentile(x, ps)] if len(x) else None


def relation(lin, g, h):
    a, b = lin.get(g), lin.get(h)
    if g == h:
        return "same reference"
    if not a or not b:
        return "no GTDB lineage"
    for r in ("species", "genus", "family"):
        if a.get(r) and a.get(r) == b.get(r):
            return f"same {r}"
    return "different family"


def rows_of(sims, f):
    """Index ranges of the sims rows of fragment ids f (sims sorted by f)."""
    lo = np.searchsorted(sims[0], f, "left")
    hi = np.searchsorted(sims[0], f, "right")
    return lo, hi


def decision1(ctx, lin, half, tag):
    st, sims = G.load_saved_state(ctx, ROOT, "G1s", f"{half}{tag}")
    live = [int(r) for r in st.c_rows if st.alive[r] and st.mem[r]]
    sets = {r: frozenset(st.mem[r]) for r in live}
    sub = G.merge_subsets(st.mem, st.alive, st.c_rows)
    f, t, w = st.cur
    mass = np.bincount(t, weights=w, minlength=st.nt)
    kind_rp = ctx.kind[f] == "read_pair"
    mass_rp = np.bincount(t[kind_rp], weights=w[kind_rp], minlength=st.nt)
    tot_c = float(mass[live].sum())
    rels, tie, n_frag, idents, cent_pos = collections.Counter(), [0, 0], 0, [], collections.Counter()
    for r, o in sub.items():
        sel = t == r
        ff = f[sel]
        n_frag += len(ff)
        v_r = A.lookup(sims[0], sims[1], sims[2], ff, np.full(len(ff), r), st.nt)
        v_o = A.lookup(sims[0], sims[1], sims[2], ff, np.full(len(ff), o), st.nt)
        tie[0] += int((v_r == v_o).sum())
        tie[1] += len(ff)
        g = st.mem[r][0]
        top_o = st.mem[o][0]                       # the superset's most central reference
        rels[relation(lin, ctx.vocab[g], ctx.vocab[top_o])] += 1
        cent_pos["subset ref is the superset's central ref" if g == top_o else "subset ref is a non-central member"] += 1
        m = np.asarray(ctx.Hm[ff, g].todense()).ravel()
        c = np.asarray(ctx.Hc[ff, g].todense()).ravel()
        ok = (m > 0) & (c > 0)
        idents += list(m[ok] / c[ok])
    sub_mass = float(sum(mass[r] for r in sub))
    out = dict(
        live=len(live), subset_genomes=len(sub),
        subset_set_sizes=dict(sorted(collections.Counter(len(sets[r]) for r in sub).items())),
        superset_set_sizes=dict(sorted(collections.Counter(len(sets[o]) for o in set(sub.values())).items())),
        distinct_supersets=len(set(sub.values())),
        fragments_on_subsets=n_frag, mass_on_subsets=round(sub_mass, 1),
        read_pair_mass_on_subsets=round(float(sum(mass_rp[r] for r in sub)), 1),
        share_of_cgenome_mass=round(sub_mass / max(tot_c, 1e-9), 4),
        mass_per_subset_quantiles=q([mass[r] for r in sub]),
        mass_per_live_genome_quantiles=q([mass[r] for r in live]),
        exact_tie_with_superset=dict(tied=tie[0], of=tie[1]),
        subset_ref_vs_superset_central_ref=dict(rels), subset_ref_position=dict(cent_pos),
        member_identity_on_subset_ref_quantiles=q(idents))
    gm = os.path.join(ROOT, f"amend1_G1m_{half}{tag}", "metrics.json")
    gs = os.path.join(ROOT, f"amend1_G1s_{half}{tag}", "metrics.json")
    if os.path.isfile(gm):
        mm, ms = json.load(open(gm)), json.load(open(gs))
        out["merge_what_if"] = {
            k: dict(live=m_["live_c"], after_f_genus=m_["live_c"] - m_["fold_genus"]["folding"],
                    test_rp=m_["test_read_pair_share_omega"], test_contig=m_["test_contig_share_omega"],
                    ambiguous=m_["test_read_pair_ambiguous_share"], near_duplicates=m_["near_duplicates"],
                    subset_merged=m_["dissolved"].get("subset_merged", 0))
            for k, m_ in (("G1s", ms), ("G1m", mm))}
    return out


def decision3(ctx, lin, half, tag, th):
    st, sims = G.load_saved_state(ctx, ROOT, "G1s", f"{half}{tag}")
    nf = ctx.nfrag
    status = np.asarray(th["status"])
    trunc = np.asarray(th["cap_trunc"])
    assert len(status) == nf, (len(status), nf)
    U = (status == K.TH_UNINFORMATIVE) & ctx.in_scope & ~ctx.pinned & (ctx.omega > 0)
    res = dict(uninformative_in_scope_free_with_hits={k: int((U & (ctx.kind == k)).sum()) for k in ("read_pair", "contig")},
               uninformative_all={k: int(((status == K.TH_UNINFORMATIVE) & (ctx.kind == k)).sum())
                                  for k in ("read_pair", "contig")},
               reason={"over_50_genomes": int((U & ~trunc).sum()), "still_truncated_at_cap": int((U & trunc).sum())})
    fu = np.flatnonzero(U)
    H = ctx.Hm.tocsr()
    Hc = ctx.Hc.tocsr()
    non_mag = ~np.asarray(ctx.is_mag_col, bool)
    n_near, n_gen, n_fam, ident, fam_best = [], [], [], [], collections.Counter()
    n_tgt, n_tie_tgt, cls_now, v_share = [], [], collections.Counter(), []
    split_tgts = collections.Counter()
    f, t, w = st.cur
    lo_c, hi_c = rows_of((f,), fu)
    for k, i in enumerate(fu):
        a, b = H.indptr[i], H.indptr[i + 1]
        g, m = H.indices[a:b], H.data[a:b]
        keep = non_mag[g]
        g, m = g[keep], m[keep]
        if len(m):
            best = m.max()
            near = g[m >= 0.9 * best]
            n_near.append(len(near))
            ls = [lin.get(ctx.vocab[x]) or {} for x in near]
            n_gen.append(len({x.get("genus") for x in ls if x.get("genus")}))
            n_fam.append(len({x.get("family") for x in ls if x.get("family")}))
            gb = g[np.argmax(m)]
            c = Hc[i, gb]
            if c > 0:
                ident.append(best / c)
            fam_best[(lin.get(ctx.vocab[gb]) or {}).get("family") or "no lineage"] += 1
        lo, hi = rows_of(sims, np.array([i]))
        tv, vv = sims[1][lo[0]:hi[0]], sims[2][lo[0]:hi[0]]
        if len(vv):
            bv = vv.max()
            within = tv[vv >= 0.9 * bv]
            n_tgt.append(len(within))
            n_tie_tgt.append(int((vv == bv).sum()))
            for x in within:
                split_tgts[int(x)] += 1.0 / len(within)
            v_share.append(float(bv) / max(float(ctx.omega[i]), 1e-9))
        for x, ww in zip(t[lo_c[k]:hi_c[k]], w[lo_c[k]:hi_c[k]]):
            cls_now[str(st.classes[x])] += float(ww)
    tot_u = float(len(fu))
    assigned_now = sum(cls_now.values())
    tm = ctx.test & ctx.free & (ctx.omega > 0) & (ctx.kind == "read_pair")
    om_test = float(ctx.omega[tm].sum())
    om_u_test = float(ctx.omega[tm & U].sum())
    res.update(
        near_best_refdb_genomes_quantiles=q(n_near), near_best_genera_quantiles=q(n_gen),
        near_best_families_quantiles=q(n_fam),
        share_single_genus=round(float(np.mean(np.array(n_gen) <= 1)), 3) if n_gen else None,
        share_single_family=round(float(np.mean(np.array(n_fam) <= 1)), 3) if n_fam else None,
        best_identity_quantiles=q(ident), best_hit_families_top=fam_best.most_common(8),
        g1s_targets_within_0p9_quantiles=q(n_tgt), g1s_exact_tie_targets_quantiles=q(n_tie_tgt),
        share_one_target_within_0p9=round(float(np.mean(np.array(n_tgt) == 1)), 3) if n_tgt else None,
        g1s_best_target_similarity_over_omega_quantiles=q(v_share),
        g1s_now_assigned_share=round(assigned_now / max(tot_u, 1), 4),
        g1s_now_by_class={k: round(v, 1) for k, v in cls_now.items()},
        split_scenario=dict(genomes_receiving_mass=len(split_tgts),
                            mass_per_receiving_genome_quantiles=q(list(split_tgts.values())),
                            genomes_where_split_mass_is_over_half=int(sum(
                                1 for x, v in split_tgts.items()
                                if v > 0.5 * float(np.bincount(t, weights=w, minlength=st.nt)[x])))),
        test_read_pair_omega_share_of_uninformative=round(om_u_test / max(om_test, 1e-9), 4))
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("--run-dir", "--work", "--taxfold-dir", "--cpg-dir", "--cpg-hits-dir", "--exclude-credited-from",
              "--out", "--tophits"):
        ap.add_argument(k, required=True)
    ap.add_argument("--mag-refs", default="groups")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--censor-n", type=int, default=1000)
    ap.add_argument("--unpin-ranks", nargs="*", default=[])
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    th = np.load(a.tophits, allow_pickle=True)
    res = {}
    for half in ("even", "odd"):
        ctx = G.Ctx(a, half)
        lin = G.fold_inputs(ctx)[1]
        res[half] = dict(decision1=decision1(ctx, lin, half, a.tag), decision3=decision3(ctx, lin, half, a.tag, th))
        json.dump(res, open(os.path.join(a.out, "decisions.json"), "w"), indent=1, default=str)
    print(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    main()
