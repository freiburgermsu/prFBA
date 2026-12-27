#!/usr/bin/env python
"""Gene content of the PGFam, string and role votes on the EC benchmark, every cell the shipped
abstention answers. Reports; gives no verdict.

  ec.py run   --groups pilot|rest|all [--workers 12]   -> out/ec/cells_<groups>.parquet, meta_<groups>.json
  ec.py score --groups pilot|rest|all                  -> out/ec/summary_<groups>.json
'pilot' = the 263 groups of fv_pilot/pilot_groups.json; 'rest' = every other group. Debug on pilot only.

Per cell: tp, predicted and truth counts of
  ec    ECs in the strings, truth = the organism's own strings, no universe
  ecu   the same inside the benchmark's EC universe (2,235 ECs), so PICRUSt2 can be scored on it
  ecf   truth = the benchmark's PGFam-based EC sets (universe); also PICRUSt2, and 'cvmap', the
        benchmark's own PGFam vote through its family->EC map, recomputed from fv1
  rx    template reactions reached by the strings (function_maps' role rule)
  fn    named functions (not '... hypothetical protein') as role keys: every arm in one namespace
  fnb   the same with EC numbers removed from the key
  fns   named functions as whole strings (pgfam and string arms only)
Diagnostic arm 'ecfree': the role vote with EC numbers removed from the vote key, to measure what
splitting 'X (EC 1.2.3.4)' from 'X' costs. It is not a proposed key.
CPU only (set arithmetic)."""
import argparse
import json
import os
import re
import resource
import time

import numpy as np
import pandas as pd

import common as C
from common import F, NONE, THR, log

D_OUT = os.path.join(C.OUT, "ec")
EC_TAG = re.compile(r"[\(\[]?\s*\bEC[:\s]*\d+(?:\.(?:\d+|-|n\d*))+\s*[\)\]]?", re.I)
G = {}


# ---------------------------------------------------------------- content tables (parent, before the fork)
def csr(rows):
    n = np.array([len(r) for r in rows], np.int64)
    return np.concatenate(([0], np.cumsum(n))), (np.concatenate(rows).astype(np.int32) if len(rows) else NONE)


def arr(x):
    return np.array(sorted(x), np.int32)


def tables(D, universe):
    """ECs, reactions, named-ness and base function of every string and role in the data."""
    RR, tstats = C.function_maps().load_templates()
    ec_ix, rx_ix, base_ix = {e: i for i, e in enumerate(universe)}, {}, {}
    look = lambda ix, xs: arr({ix.setdefault(x, len(ix)) for x in xs})  # noqa: E731
    st = D.st
    used = np.unique(np.concatenate(list(D.ids["string"].values())))
    n_s = int(used.max()) + 1
    rused = np.unique(np.concatenate(list(D.ids["role"].values())))
    n_r = int(rused.max()) + 1
    s_ec, s_rx, s_role, s_hyp = [NONE] * n_s, [NONE] * n_s, [NONE] * n_s, np.zeros(n_s, bool)
    raw_of = {}
    for i, s in zip(used.tolist(), st.to_names("string", used)):
        rs = F.roles(s)
        rx = [RR.get(F.search_role(r.raw), ()) for r in rs]
        s_ec[i], s_rx[i], s_hyp[i] = look(ec_ix, F.ecs(s)), look(rx_ix, set().union(*rx)), F.is_hypothetical(s, wide=True)
        ids = st.to_ids("role", [r.key for r in rs]).tolist()
        s_role[i] = arr(ids)
        for k, r, x in zip(ids, rs, rx):
            raw_of.setdefault(k, {})[r.raw] = (tuple(F.ecs(r.raw)), tuple(sorted(x)))
    r_ec, r_rx, r_hyp, base = [NONE] * n_r, [NONE] * n_r, np.zeros(n_r, bool), np.full(n_r, -1, np.int32)
    spelled = {}
    for k, name in zip(rused.tolist(), st.to_names("role", rused)):
        cont = {v: (look(ec_ix, v[0]), look(rx_ix, v[1])) for v in set(raw_of[k].values())}
        if len(cont) == 1:
            r_ec[k], r_rx[k] = next(iter(cont.values()))
        else:                                             # the spelling decides the content
            spelled[k] = {raw: cont[v] for raw, v in raw_of[k].items()}
        r_hyp[k] = name.endswith("hypotheticalprotein")
        b = F.normalize_role(EC_TAG.sub("", min(raw_of[k])))
        base[k] = base_ix.setdefault(b or name, len(base_ix))
    b_hyp = np.zeros(len(base_ix), bool)
    b_hyp[[i for b, i in base_ix.items() if b.endswith("hypotheticalprotein")]] = True
    G.update(s_ec=csr(s_ec), s_rx=csr(s_rx), s_role=csr(s_role), s_hyp=s_hyp, r_ec=csr(r_ec), r_rx=csr(r_rx), r_hyp=r_hyp,
             base=base, b_hyp=b_hyp, spelled=spelled, n_u=len(universe),
             base_of={g: np.unique(base[a]) for g, a in D.ids["role"].items()})
    has_ec = np.zeros(n_r, bool)
    has_ec[[k for k in rused.tolist() if any(EC_TAG.search(r) for r in raw_of[k])]] = True
    G["has_ec"] = has_ec
    n_b = np.bincount(base[rused])
    return {"strings": len(used), "roles": len(rused), "roles_whose_spelling_changes_ec_or_reaction": len(spelled),
            "ec_free_functions": len(base_ix), "ec_free_functions_with_2plus_role_keys": int((n_b > 1).sum()),
            "ecs": len(ec_ix), "reactions": len(rx_ix), "templates": tstats}


# ---------------------------------------------------------------- per query sequence
def emit_strings(ids):
    u = G["E"].csr_union
    r = u(*G["s_role"], ids)
    return {"ec": u(*G["s_ec"], ids), "rx": u(*G["s_rx"], ids), "fn": r[~G["r_hyp"][r]], "fnb": bases(r), "fns": ids[~G["s_hyp"][ids]]}


def bases(roles):
    b = np.unique(G["base"][roles])
    return b[~G["b_hyp"][b]]


def emit_roles(ids, gids):
    u, amb = G["E"].csr_union, [k for k in ids.tolist() if k in G["spelled"]]
    ec, rx = [u(*G["r_ec"], ids)], [u(*G["r_rx"], ids)]
    if amb:
        st = G["D"].st
        names = st.to_names("role", amb)
        raw = st.spell(names, gids, "role")
        for k, n in zip(amb, names):
            e, x = G["spelled"][k][raw[n]]
            ec.append(e)
            rx.append(x)
    cat = lambda L: np.unique(np.concatenate(L))  # noqa: E731
    return {"ec": cat(ec), "rx": cat(rx), "fn": ids[~G["r_hyp"][ids]], "fnb": bases(ids)}


def ec_free_vote(D, nb, won):
    """The role vote on EC-free keys, and how the shipped key splits votes among these relatives."""
    gids, w = D.voters(nb, "role")
    ub, qb = C.tally([G["base_of"][g] for g in gids], w)
    ur, qr = C.tally([D.ids["role"][g] for g in gids], w)
    winners, br = ub[qb >= THR], G["base"][ur]
    n_var = np.bincount(np.searchsorted(ub, br), minlength=len(ub))
    order = np.lexsort((ur, -qr, br))                      # each function's most voted key speaks for it
    first = np.unique(br[order], return_index=True)[1]
    rep = ur[order][first][np.isin(br[order][first], winners)]
    lost = np.setdiff1d(winners, G["base"][won])
    mixed = sum(1 for b in lost.tolist() if len(set(G["has_ec"][ur[br == b]].tolist())) == 2)
    named = ~G["b_hyp"][ub]
    return np.sort(rep), gids, {"n_functions": int(named.sum()), "n_split": int(((n_var > 1) & named).sum()), "n_base_won": len(winners),
                                "n_lost": len(lost), "n_lost_with_and_without_ec": mixed}


def one(job):
    md5, nb, reps, cells, p2 = job
    D = G["D"]
    n_u, E = G["n_u"], G["E"]
    row = {"md5": md5, "n_nb": len(nb)}
    sid, _, kc, fams, diag = D.vote_pgfam(nb, reps)
    P = {"pgfam": emit_strings(sid)}
    ids, _, kv = D.vote_key(nb, "string")
    P["string"] = emit_strings(ids)
    rid, _, kr = D.vote_key(nb, "role")
    P["role"] = emit_roles(rid, kr)
    fid, gids, split = ec_free_vote(D, nb, rid)
    P["ecfree"] = emit_roles(fid, gids)
    w = np.array([x for g, x in nb if len(D.ids["string"][g])])
    row.update(diag, n_voters_pgfam=len(kc), n_voters_string=len(kv), n_out_pgfam=len(sid), n_out_string=len(ids), n_out_role=len(rid),
               pg_share=float(np.average([D.share(g) for g in kv], weights=w)) if kv else np.nan, **{f"split_{k}": v for k, v in split.items()})
    cv = E.csr_union(*G["fam_ec"], np.flatnonzero(np.isin(G["fam_names"], fams)))
    out = []
    for c in cells:
        t = emit_strings(D.ids["string"][c["src"]])
        tf = G["truth_f"].get(c["src"], NONE)
        r = {**row, **c}
        for m in ("ec", "rx", "fn", "fnb", "fns"):
            r[f"nt_{m}"] = len(t[m])
            for a, x in P.items():
                if m in x:
                    r[f"tp_{m}_{a}"], r[f"np_{m}_{a}"] = E.nint(t[m], x[m]), len(x[m])
        tu = t["ec"][t["ec"] < n_u]
        r["nt_ecu"], r["nt_ecf"] = len(tu), len(tf)
        for a, x in [(a, x["ec"][x["ec"] < n_u]) for a, x in P.items()] + [("picrust2", p2.get(c["domain"], NONE)), ("cvmap", cv)]:
            r[f"tp_ecu_{a}"], r[f"tp_ecf_{a}"], r[f"np_ecu_{a}"] = E.nint(tu, x), E.nint(tf, x), len(x)
            r[f"np_ecf_{a}"] = len(x)
        out.append(r)
    return out


# ---------------------------------------------------------------- run
def picrust2_sets(P, fold, md5s, ec_ix):
    """The benchmark's PICRUSt2 EC sets (score_folds.discover_picrust2 + reinstate_full_prevalence_ec)
    of one fold: {(md5, domain): ids}. A query without a prediction is absent, and scores 0."""
    import orjson
    out = {}
    for dom, tag in (("Bacteria", "bac"), ("Archaea", "arc")):
        name = f"f{fold:02d}_{tag}_d100"
        man = json.load(open(os.path.join(P.D, "refs", name, "manifest.json")))
        full = {P.norm_ec(e) for e, why in (man.get("dropped_reason") or {}).items() if why == "full"}
        pred = orjson.loads(open(os.path.join(P.D, "picrust2", name, "predictions.json"), "rb").read())["pred"]
        for m in md5s:
            if m in pred:
                out[m, dom] = arr({ec_ix[e] for e in {P.norm_ec(x) for x in pred[m]["ec"]} | full if e in ec_ix})
    return out


def run(a):
    import multiprocessing as mp
    t0 = time.time()
    E = C.ec_run()
    P = E.P
    pilot = set(json.load(open(C.PILOT)))
    cols = ["amplicon", "md5", "fold", "group_id", "region", "domain", "src", "abstained", "rank1_identity", "tier", "tp_CV", "np_CV", "f1_picrust2"]
    d = pd.read_csv(os.path.join(C.CONS, "work", "ec", "ec_scored_cells.csv.gz"), usecols=cols, dtype={"src": str, "group_id": str, "md5": str})
    d = d[d.abstained.astype(int) == 0].drop(columns="abstained")
    if a.groups != "all":
        d = d[d.group_id.isin(pilot) == (a.groups == "pilot")]
    if a.limit:
        d = d[d.md5.isin(sorted(d.md5.unique())[::max(1, d.md5.nunique() // a.limit)])]
    log(f"{a.groups}: {len(d)} answered cells, {d.group_id.nunique()} groups")
    universe = sorted({P.norm_ec(e) for e in json.load(open(os.path.join(P.D, "panel_ec_universe.json")))["ec"]} - {None})
    ec_ix = {e: i for i, e in enumerate(universe)}
    jobs, need = [], set(d.src)
    for fold, x in d.groupby("fold"):
        md5s = sorted(set(x.md5))
        hood = C.fold_neighbours(E, fold, md5s)
        p2 = picrust2_sets(P, fold, md5s, ec_ix)
        for md5, g in x.groupby("md5"):
            nb, reps = hood[md5]
            need |= {q for q, _ in nb} | set(reps)
            jobs.append((md5, nb, reps, g.to_dict("records"), {m: p2[md5, m] for m in ("Bacteria", "Archaea") if (md5, m) in p2}))
        log(f"fold {fold}: {len(jobs)} query sequences")
    D = C.Data(need, a.workers)
    G.update(D=D, E=E)
    tab = tables(D, universe)
    maps = json.load(open(C.FMAPS))
    pe = {int(p[4:]): arr({ec_ix[e] for e in map(P.norm_ec, v) if e in ec_ix}) for p, v in maps["pgfam_ec"].items()}
    G["fam_names"] = np.array(sorted(pe), np.int64)
    G["fam_ec"] = csr([pe[k] for k in G["fam_names"].tolist()])
    del maps, pe
    G["truth_f"] = {g: arr({ec_ix[e] for e in v}) for g, v in P.load_ec().items() if g in need}
    t1 = time.time()
    log(f"tables {tab}; loading took {t1 - t0:.0f} s, peak {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576:.1f} GB")
    with mp.get_context("fork").Pool(a.workers) as pool:
        rows = [r for L in pool.imap_unordered(one, jobs, chunksize=16) for r in L]
    R = pd.DataFrame(rows).sort_values("amplicon").reset_index(drop=True)
    R["in_pilot"] = R.group_id.isin(pilot)
    os.makedirs(D_OUT, exist_ok=True)
    tag = a.groups + (f"_lim{a.limit}" if a.limit else "")
    R.to_parquet(os.path.join(D_OUT, f"cells_{tag}.parquet"))
    f1p = f1(R, "ecf", "picrust2")
    ctl = {"cvmap_equals_benchmark_vote": int(((R.tp_ecf_cvmap == R.tp_CV) & (R.np_ecf_cvmap == R.np_CV)).sum()),
           "picrust2_f1_equals_benchmark": int((abs(f1p - R.f1_picrust2) < 6e-5).sum()), "cells": len(R)}
    meta = {"groups": a.groups, "limit": a.limit, "cells": len(R), "query_sequences": len(jobs), "controls": ctl, "tables": tab,
            "store": D.provenance(), "seconds": {"load": round(t1 - t0), "votes": round(time.time() - t1)}, "workers": a.workers,
            "peak_gb": {"parent": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576, 2),
                        "worker_incl_shared": round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1048576, 2)},
            "finished": time.strftime("%F %T %Z")}
    C.dump(meta, os.path.join(D_OUT, f"meta_{tag}.json"))
    log(f"controls {ctl}; {meta['seconds']} s; peak GB {meta['peak_gb']}")


# ---------------------------------------------------------------- score
def f1(R, m, a, part="f1"):
    tp, n, t = (R[c].to_numpy(float) for c in (f"tp_{m}_{a}", f"np_{m}_{a}", f"nt_{m}"))
    with np.errstate(invalid="ignore", divide="ignore"):
        if part == "precision":
            return np.where(n > 0, tp / n, np.nan)
        if part == "recall":
            return np.where(t > 0, tp / t, np.nan)
        return np.where(t > 0, 2 * tp / (n + t), np.nan)      # no truth: unscoreable, as in the benchmark; counted


ARMS_OF = {"ec": C.ARMS, "ecu": C.ARMS + ("picrust2",), "ecf": C.ARMS + ("cvmap", "picrust2"), "rx": C.ARMS, "fn": C.ARMS, "fnb": C.ARMS,
           "fns": ("pgfam", "string")}


def boot(R):
    C.ec_run()
    import ec_score
    b = ec_score.Boot(R.group_id)

    def est(x):
        x = np.asarray(x, float)
        m = ~np.isnan(x)
        v, ci = b.ratio(np.where(m, x, 0.0), m)
        return {"mean": round(v, 5), "ci95": [round(c, 5) for c in ci], "n": int(m.sum())}
    return est


def compare(R, metrics):
    est, o = boot(R), {}
    for m in metrics:
        arms = ARMS_OF[m]
        v = {a: f1(R, m, a) for a in arms}
        o[m] = {"f1": {a: est(v[a]) for a in arms},
                "difference": {f"{a}-{b}": est(v[a] - v[b]) for a, b in C.CONTRASTS + tuple((a, "picrust2") for a in C.ARMS) if a in v and b in v}}
    return o


def score(a):
    R = pd.read_parquet(os.path.join(D_OUT, f"cells_{a.groups}.parquet"))
    meta = json.load(open(os.path.join(D_OUT, f"meta_{a.groups}.json")))
    S = {"meta": meta, "cells": len(R), "groups": int(R.group_id.nunique()), "organisms": int(R.src.nunique()),
         "cells_without_truth": {m: int((R[f"nt_{m}"] == 0).sum()) for m in ARMS_OF},
         "bootstrap": {"unit": "group_id", "draws": C.DRAWS, "seed": C.SEED}, "overall": compare(R, list(ARMS_OF))}
    est = boot(R)
    S["largest_group_share_of_cells"] = round(float(R.group_id.value_counts(normalize=True).iloc[0]), 4)
    per_group = lambda x: round(float(pd.Series(x).groupby(R.group_id.to_numpy()).mean().mean()), 5)  # noqa: E731
    S["mean_of_group_means"] = {m: {a: per_group(f1(R, m, a)) for a in ARMS_OF[m]} for m in ("ec", "ecu", "ecf", "rx", "fn")}
    S["precision_recall"] = {m: {a: {p: est(f1(R, m, a, p))["mean"] for p in ("precision", "recall")} for a in ARMS_OF[m]} for m in ("ec", "ecf", "rx", "fn")}
    S["functions_per_genome_median"] = {a: float(R[f"n_out_{a}"].median()) for a in C.ARMS}
    S["voters_median"] = {k: float(R[f"n_voters_{k}"].median()) for k in ("pgfam", "string")}
    S["cells_with_neighbours_only_strings_can_use"] = int((R.n_voters_string > R.n_voters_pgfam).sum())
    S["pgfam_families_without_donor_per_cell"] = round(float(R.n_families_no_donor.mean()), 4)
    cut = R.pg_share.quantile([0, 1 / 3, 2 / 3, 1]).tolist()
    R["pgfam_share"] = np.select([R.pg_share <= cut[1], R.pg_share <= cut[2]], ["1 low", "2 mid"], "3 high")
    S["pgfam_share_cuts"] = [round(x, 4) for x in cut]
    S["breakdown"] = {by: {str(k): {"cells": len(x), "groups": int(x.group_id.nunique()), **compare(x, ("ec", "ecf", "rx", "fn"))}
                           for k, x in R.groupby(by)} for by in ("region", "tier", "pgfam_share")}
    n = R.split_n_functions.sum()
    S["ec_digits_in_role_key"] = {
        "note": "role key against the same vote with EC numbers removed from the key (diagnostic)",
        "named_functions_among_relatives_per_cell": round(float(R.split_n_functions.mean()), 1),
        "of_those_carried_under_2plus_keys_per_cell": round(float(R.split_n_split.mean()), 2), "share": round(float(R.split_n_split.sum() / n), 5),
        "functions_that_win_only_without_ec_digits_per_cell": round(float(R.split_n_lost.mean()), 3),
        "of_those_split_between_with_and_without_ec_per_cell": round(float(R.split_n_lost_with_and_without_ec.mean()), 3),
        "winners_per_cell_without_ec_digits": round(float(R.split_n_base_won.mean()), 1),
        "cells_with_any_lost_function": int((R.split_n_lost > 0).sum()),
        "f1_ecfree_minus_role": {m: est(f1(R, m, "ecfree") - f1(R, m, "role")) for m in ("ec", "ecf", "rx", "fn", "fnb")}}
    C.dump(S, os.path.join(D_OUT, f"summary_{a.groups}.json"))
    log(f"wrote {os.path.join(D_OUT, f'summary_{a.groups}.json')}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=("run", "score"))
    ap.add_argument("--groups", choices=("pilot", "rest", "all"), required=True)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--limit", type=int, default=0, help="about this many query sequences (test)")
    a = ap.parse_args()
    {"run": run, "score": score}[a.stage](a)
