#!/usr/bin/env python
"""Stage O test of the reaction blend (BLEND_STAGE_O_RULE.md).

Stages
  adds    per amplicon: additions R_rxn - R_fam with q_r, the losers' pool (0 < q_r < 0.5), the truth genome's
          rxn_role set; checked against ec_scored_cells.csv.gz.                    -> work/adds.json
  run     build and solve; --arm vote|blend|sizectl, scripts/objective_tuning.py unmodified, hooked.
                                                                                  -> work/<arm>.jsonl
  score   paired contrasts, verdict, controls.                                    -> work/summary.json

CPU only (set arithmetic; Gurobi has no GPU path here).
"""
from __future__ import annotations
import argparse, contextlib, io, json, os, random, sys, time
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
CONS = os.path.abspath(os.path.join(HERE, "..", "consensus"))
SR = os.path.abspath(os.path.join(HERE, "..", ".."))
SCR = os.path.join(SR, "scripts")
OUT = os.path.join(HERE, "work")
POPV = os.path.join(CONS, "work", "stage_o", "population_vote.json")
STORED = os.path.join(CONS, "work", "stage_o", "cons", "per_amplicon.jsonl")
WEIGHTS = os.path.join(SR, "data", "pfunc_estimators", "stage_o_weights_E3.json")
PIN = "c2e31a0"
ARMS = ["two_tier/lin/G0/X100", "est/lin/G0/X100", "est/lin/G0/X1"]
D_ARM = ARMS[0]
SEED = 1729


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


# ================================================================= adds
def stage_adds(a):
    import numpy as np, orjson, pandas as pd
    sys.path.insert(0, CONS)
    import ec_run as E
    PE = E.PE
    os.makedirs(OUT, exist_ok=True)
    jobs = json.load(open(POPV))["jobs"]
    keys = {j["key"] for j in jobs}
    cols = ["amplicon", "np_Rfam", "np_Rrxn", "n_add", "tp_add", "n_truth_rxn"]
    sc = pd.read_csv(os.path.join(CONS, "work", "ec", "ec_scored_cells.csv.gz"), usecols=cols)
    sc = sc[sc.amplicon.isin(keys)].set_index("amplicon")
    E.load_shared()
    G = E.G
    sets, g_rxn, fam_rxn, names = G["sets"], G["g_rxn"], G["fam_rxn"], G["rxn_names"]
    empty = np.zeros(0, dtype=np.int32)
    out, chk, bad = {}, Counter(), []
    for fold in sorted({j["fold"] for j in jobs}):
        pr = orjson.loads(open(os.path.join(E.P.D, "prfba", f"f{fold:02d}_d100", "predictions.json"), "rb").read())
        et = {m: (v.get("reps") or []) for m, v in pr["pred"]["exact_tie"].items()}
        del pr
        hits = orjson.loads(open(os.path.join(E.P.D, "prfba", f"f{fold:02d}_d100", "hits",
                                              "asv_top20_alignment_hits.json"), "rb").read())
        for j in (x for x in jobs if x["fold"] == fold):
            nb = PE.neighbours_from_hits(hits[j["md5"]], reps=et.get(j["md5"], []), dedup="species",
                                         reps_first=False, info={})
            keep = [(g, w) for g, w in nb if g in sets and len(sets[g])]
            w = np.array([x for _, x in keep], dtype=float)
            gids = [g for g, _ in keep]
            hf = E.Hood([sets[g] for g in gids])
            fams = hf.members(w)
            R_fam = E.csr_union(*fam_rxn, fams)
            hr = E.Hood([g_rxn[g] for g in gids])
            q = hr.q(w)
            R_rxn = hr.u[q >= E.THR]
            add = np.setdiff1d(R_rxn, R_fam, assume_unique=True)
            src = str(j["src_genome_id"])
            chk["src_has_rxn_role" if src in g_rxn else "src_missing"] += 1
            t = g_rxn.get(src, empty)
            r = sc.loc[j["key"]]
            mine = (int(R_fam.size), int(R_rxn.size), int(add.size), E.nint(t, add), int(t.size))
            ref = tuple(int(r[c]) for c in cols[1:])
            chk["match" if mine == ref else "mismatch"] += 1
            if mine != ref:
                bad.append((j["key"], mine, ref))
            qd = dict(zip(hr.u.tolist(), q.tolist()))
            out[j["key"]] = {"add": {names[i]: qd[i] for i in add.tolist()},
                             "losers": sorted(names[i] for i, x in qd.items() if x < E.THR),
                             "truth_rxn_role": sorted(names[i] for i in t.tolist())}
        del hits
        log(f"fold {fold} done; {dict(chk)}")
    if chk["mismatch"] or chk["src_missing"]:
        raise SystemExit(f"control 1 failed: {dict(chk)} {bad[:5]}")
    n = [len(v["add"]) for v in out.values()]
    json.dump(out, open(os.path.join(OUT, "adds.json"), "w"))
    log(f"control 1 passed {dict(chk)}; additions median {int(np.median(n))} mean {np.mean(n):.1f} max {max(n)}")


# ================================================================= worker hooks
_H = {}


def bare(rid):
    return rid.rsplit("_", 1)[0]


def install_hooks():
    """Attach the additions before ATPM/ATP correction, price the pseudo-genes, score the second truth."""
    sys.path.insert(0, SCR)
    import objective_tuning as OT
    from modelseedpy.core.msbuilder import MSBuilder
    if _H.get("installed"):
        return OT
    orig_atpm = MSBuilder.add_atpm
    orig_est = OT.est_role_probabilities
    orig_face = OT.primary_face

    def add_atpm(model):
        j = _H.get("job")
        if j is not None and not _H["added_done"]:
            _H["added_done"] = True
            attach(model, j)
        return orig_atpm(model)

    def est_q(genes, role_ecs, est, index, iso):
        q, info = orig_est(genes, role_ecs, est, index, iso)
        for g in genes:
            if g in _H["gene_p"]:
                q[g] = _H["gene_p"][g]
        return q, info

    def face(M, sol, coef, sets, D, with_gene_backed):
        tr, W = _H["truth_role"], OT.W
        v = W.mag(M)                       # the returned optimum, before any face LP replaces it
        out = orig_face(M, sol, coef, sets, D, with_gene_backed)
        gb = {r.id for r in sets["gene_backed"]}
        ab2 = [r for r in sets["absent"] if bare(r.id) not in tr]
        tg = _H["truth_gpr_probe"]
        gf2 = [r for r in sets["gapfilled"] if bare(r.id) not in tr and r.id not in tg]
        extra = [r for r in sets["gene_backed"] if r.id in _H["added_ids"]]
        fb = W.face_block(M, sol.objective_value, W.OPT_SLACK, [],
                          {"ab2": ab2, "whole2": ab2 + gf2, "added": extra}, fva=False)
        out["role"] = {k: fb.get(k) for k in ("ab2_flux_min", "ab2_flux_max", "whole2_flux_min", "whole2_flux_max",
                                              "added_flux_min", "added_flux_max")}
        out["role"].update({"lp_failed": fb["n_interval_lp_failed"], "n_ab2": len(ab2), "n_gb": len(gb),
                            "n_gapf_absent2": len(gf2), "n_added_gb": len(extra),
                            "n_added_absent2": sum(1 for r in extra if bare(r.id) not in tr and r in ab2),
                            "added_flux_point": sum(v[r.id] for r in extra),
                            "added_gapfilled_overlap": sum(1 for r in sets["gapfilled"] if r.id in _H["added_ids"])})
        return out

    MSBuilder.add_atpm = staticmethod(add_atpm)
    OT.est_role_probabilities = est_q
    OT.primary_face = face
    _H["installed"] = True
    return OT


def attach(base, j):
    from modelseedpy.core.msbuilder import MSBuilder
    import phenotype_arm as PA
    tmpl = PA.load_template(j["template"])[0]
    bare_t = {}
    for r in tmpl.reactions:
        bare_t.setdefault(bare(r.id), r.id)
    have = {bare(r.id) for r in base.reactions if r.id.startswith("rxn") and r.genes}
    st = Counter()
    if _H["arm"] == "blend":
        want = sorted(j["blend"]["add"].items())
    elif _H["arm"] == "sizectl":
        n = sum(1 for r in j["blend"]["add"] if r in bare_t and r not in have)
        pool = [r for r in j["blend"]["losers"] if r in bare_t and r not in have]
        rng = random.Random(f"{SEED}|{j['key']}|sizectl")
        want = [(r, 1.0) for r in sorted(rng.sample(pool, min(n, len(pool))))]
        st["shortfall"] = max(0, n - len(pool))
    else:
        want = []
    new = []
    for rx, q in want:
        if rx in have:
            st["already_with_gene"] += 1
            continue
        if rx not in bare_t:
            st["not_in_template"] += 1
            continue
        mr = tmpl.reactions.get_by_id(bare_t[rx]).to_reaction(base)
        if mr.id in base.reactions:
            mr = base.reactions.get_by_id(mr.id)
            st["gene_attached"] += 1
        else:
            new.append(mr)
            st["reaction_added"] += 1
        g = f"r1_{mr.id}"
        mr.gene_reaction_rule = g
        _H["gene_p"][g] = float(q)
        _H["added_ids"].add(mr.id)
    if new:
        base.add_reactions(new)
        MSBuilder.add_exchanges_to_model(base)
    _H["stats"] = dict(st)


def winit(arm, *a):
    _H["arm"] = arm
    with contextlib.redirect_stdout(io.StringIO()):
        OT = install_hooks()
        OT.worker_init(*a)
    _H["OT"] = OT


def work(job):
    OT = _H["OT"]
    _H.update(job=job, added_done=False, gene_p={}, added_ids=set(), stats={},
              truth_role=set(job["blend"]["truth_rxn_role"]), truth_gpr_probe=truth_gpr(job))
    row = OT.run_amplicon(job)
    row["blend"] = {"arm": _H["arm"], "stats": _H["stats"], "n_pseudo": len(_H["gene_p"]),
                    "n_pseudo_in_ec_truth": sum(1 for r in _H["added_ids"] if r in _H["truth_gpr_probe"]),
                    "n_pseudo_in_role_truth": sum(1 for r in _H["added_ids"] if bare(r) in _H["truth_role"]
                                                  or r in _H["truth_gpr_probe"])}
    return row


def truth_gpr(job):
    """The harness's own truth GPR set (run_amplicon step 3), needed for gapfilled reactions too."""
    import phenotype_arm as PA
    from modelseedpy.core.msbuilder import MSBuilder
    tmpl, role_ecs = PA.load_template(job["template"])
    tg = PA.genome_from_ec(sorted(job["truth_ec"]), role_ecs, "truthprobe")
    b = MSBuilder(tg, tmpl, ontology_term="RAST", template_core=PA.load_template("core")[0])
    m = b.build_base_model("truthprobe", "0", allow_all_non_grp_reactions=False, annotate_with_rast=False)
    return {r.id for r in m.reactions if r.gene_reaction_rule}


def stage_run(a):
    import multiprocessing as mp
    sys.path.insert(0, SCR)
    import objective_tuning as OT
    libs = OT.W.library_provenance()["modelseedpy"]
    if not (libs["git_commit"].startswith(PIN) and libs["git_dirty"] is False):
        raise SystemExit(f"modelseedpy pin: {libs}")
    pop = json.load(open(POPV))
    adds = json.load(open(os.path.join(OUT, "adds.json")))
    prior = OT.load_prior(os.path.join(OT.PRIOR_DIR, "per_amplicon.jsonl"))
    g_meas, _ = OT.g_meas_from_prior(prior)
    jobs = pop["jobs"]
    if a.only:
        jobs = [j for j in jobs if j["key"] in set(a.only.split(","))]
    Wt, wrep = OT.load_weights(WEIGHTS, jobs, False)
    universe = sorted(OT.PF.norm_ec(OT.PF.jload(os.path.join(OT.D, "panel_ec_universe.json"))["ec"]))
    path = os.path.join(OUT, a.arm + (a.tag or "") + ".jsonl")
    done = set()
    if os.path.exists(path):
        done = {r["key"] for r in map(json.loads, open(path)) if r["status"] != "error"}
    jobs = [dict(j) for j in jobs if j["key"] not in done]
    if jobs:
        OT.attach_est(jobs, Wt, universe)
    iso = (Wt.get("meta") or {}).get("isotonic")
    for j in jobs:
        j.update(arms=ARMS, fva_arms=[], seed=SEED, g_meas=g_meas, isotonic=iso, repro_check=False,
                 prior=OT.slim_prior(prior.get(j["key"])), blend=adds[j["key"]])
    json.dump({"arm": a.arm, "started": time.strftime("%F %T %Z"), "host": os.uname().nodename, "arms": ARMS,
               "modelseedpy": libs, "weights_sha256": wrep["sha256"],
               "rule_sha256": OT.sha256(os.path.join(HERE, "..", "BLEND_STAGE_O_RULE.md")),
               "script_sha256": OT.sha256(os.path.abspath(__file__)),
               "harness_sha256": OT.sha256(os.path.join(SCR, "objective_tuning.py")),
               "population_sha256": OT.sha256(POPV), "adds_sha256": OT.sha256(os.path.join(OUT, "adds.json"))},
              open(path.replace(".jsonl", ".meta.json"), "w"), indent=1)
    log(f"{a.arm}: {len(jobs)} to run, {len(done)} done")
    ctx = mp.get_context("spawn")
    ini = (a.arm, OT.PF.MSD_DEFAULT, OT.W.TEMPLATES_DEFAULT, True, universe)
    with ctx.Pool(a.workers, initializer=winit, initargs=ini, maxtasksperchild=1) as pool, open(path, "a") as fh:
        for k, r in enumerate(pool.imap_unordered(work, jobs), 1):
            fh.write(json.dumps(r, sort_keys=True) + "\n"); fh.flush()
            log(f"{a.arm} {k}/{len(jobs)} {r['key']} {r['stratum']} {r['status']} {r['reason'][:80]} "
                f"{r['wall_seconds']}s {r['blend']['stats']}")
    log(f"{a.arm} DONE")


# ================================================================= score
def stage_score(a):
    import numpy as np
    sys.path.insert(0, CONS)
    import stage_o as SO
    wts = SO.find_weights(json.load(open(SO.OT_SUMMARY)))
    pop = {j["key"]: j for j in json.load(open(POPV))["jobs"]}
    rows = {x: SO.load_rows(os.path.join(OUT, x + ".jsonl")) for x in ("vote", "blend", "sizectl")
            if os.path.exists(os.path.join(OUT, x + ".jsonl"))}
    stored = SO.load_rows(STORED)
    V = rows["vote"]
    res = {"n_pop": len(pop), "status": {x: dict(Counter(r["status"] for r in v.values())) for x, v in rows.items()},
           "weights": wts}
    # control 2
    m = Counter()
    for k, r in V.items():
        s = stored.get(k)
        if not s or r["status"] != "ok" or s["status"] != "ok":
            m["not_comparable"] += 1
            continue
        ok = (r["gapfill"]["n_new_rxn"] == s["gapfill"]["n_new_rxn"] and r["model"]["n_gene_backed"] == s["model"]["n_gene_backed"]
              and abs(r["model"]["D_flux_gb_two_tier"] - s["model"]["D_flux_gb_two_tier"]) <= 1e-6
              and abs(r["arms"][D_ARM]["taf_face_mid"] - s["arms"][D_ARM]["taf_face_mid"]) <= 1e-6)
        m["match" if ok else "differs"] += 1
        m["same_gapfill_size"] += int(r["gapfill"]["n_new_rxn"] == s["gapfill"]["n_new_rxn"])
        m["abs_taf_diff_gt_0.01"] += int(abs(r["arms"][D_ARM]["taf_face_mid"] - s["arms"][D_ARM]["taf_face_mid"]) > 0.01)
    res["control2_vs_part4b"] = dict(m)

    def D(r):
        return r["model"]["D_flux_gb_two_tier"]

    def val(name):
        def taf(arm, part, how):
            def f(r):
                x = r["arms"][arm]["role"]
                lo, hi = x[part + "_flux_min"], x[part + "_flux_max"]
                den = D(r) if part == "ab2" else D(r) + r["arms"][D_ARM]["flux_gapfilled"]
                return {"mid": (lo + hi) / 2, "min": lo, "max": hi}[how] / den
            return f
        return taf(*name)

    def ec(arm, how):
        return lambda r: r["arms"][arm][f"taf_face_{how}"]
    F = {}
    for lab, arm in (("Q1_two_tier", D_ARM), ("Q2_tuned", ARMS[2]), ("est_X100", ARMS[1])):
        for how in ("mid", "min", "max"):
            F[f"{lab}|role|{how}"] = val((arm, "ab2", how))
            F[f"{lab}|ec|{how}"] = ec(arm, how)
        F[f"{lab}|whole_role|mid"] = val((arm, "whole2", "mid"))
    F.update({"n_gapfilled": lambda r: r["model"]["n_gapfilled"], "n_gene_backed": lambda r: r["model"]["n_gene_backed"],
              "static_precision_ec": lambda r: r["model"]["static_precision_gb"],
              "static_precision_role": lambda r: 1 - r["arms"][D_ARM]["role"]["n_ab2"] / r["arms"][D_ARM]["role"]["n_gb"],
              "yield_ratio": lambda r: r["gapfill"]["yield_ratio"] or 0.0, "D": D})

    def ci90(d, st, gr, w):
        rng = np.random.default_rng(SO.SEED)
        d, st, gr = np.asarray(d, float), np.asarray(st), np.asarray(gr)
        dr = np.zeros(SO.B)
        per = {}
        for s in w:
            mk = st == s
            _, inv = np.unique(gr[mk], return_inverse=True)
            per[s] = (np.bincount(inv, weights=d[mk]), np.bincount(inv).astype(float))
        for b in range(SO.B):
            dr[b] = sum(wt * per[s][0][i].sum() / per[s][1][i].sum() for s, wt in w.items()
                        for i in [rng.integers(0, per[s][0].size, per[s][0].size)])
        return [round(float(x), 5) for x in np.percentile(dr, [5, 95])]
    for x in ("blend", "sizectl"):
        if x not in rows:
            continue
        ks = sorted(k for k in V if k in rows[x] and V[k]["status"] == rows[x][k]["status"] == "ok")
        st, gr = [pop[k]["stratum"] for k in ks], [pop[k]["group_id"] for k in ks]
        o = {"n_paired": len(ks), "contrast_minus_vote": {}, "means": {}}
        for name, f in F.items():
            d = [f(rows[x][k]) - f(V[k]) for k in ks]
            o["contrast_minus_vote"][name] = {pl: {**SO.pooled(d, st, gr, w), "ci90": ci90(d, st, gr, w)} for pl, w in wts.items()}
            o["means"][name] = {lab: {pl: round(float(sum(wt * np.mean([f(rr[k]) for k, s2 in zip(ks, st) if s2 == s])
                                for s, wt in w.items())), 5) for pl, w in wts.items()} for lab, rr in (("vote", V), (x, rows[x]))}
        q = np.array([F["Q1_two_tier|role|mid"](rows[x][k]) - F["Q1_two_tier|role|mid"](V[k]) for k in ks])
        o["Q1_role_amplicons"] = {"up_gt_0.01": int((q > 0.01).sum()), "down_gt_0.01": int((q < -0.01).sum()),
                                  "within_0.01": int((abs(q) <= 0.01).sum()), "median": round(float(np.median(q)), 5)}
        b = [rows[x][k]["blend"] for k in ks]
        role = [rows[x][k]["arms"][D_ARM]["role"] for k in ks]
        o["additions"] = {"stats": dict(sum((Counter(z["stats"]) for z in b), Counter())),
                          "pseudo_per_model_median": float(np.median([z["n_pseudo"] for z in b])),
                          "pseudo_per_model_mean": round(float(np.mean([z["n_pseudo"] for z in b])), 2),
                          "share_in_role_truth": round(sum(z["n_pseudo_in_role_truth"] for z in b) / max(1, sum(z["n_pseudo"] for z in b)), 4),
                          "share_in_ec_truth": round(sum(z["n_pseudo_in_ec_truth"] for z in b) / max(1, sum(z["n_pseudo"] for z in b)), 4),
                          "share_of_D_mean": round(float(np.mean([z["added_flux_point"] / D(rows[x][k]) for z, k in zip(role, ks)])), 5),
                          "models_with_added_flux": int(sum(z["added_flux_point"] > 1e-6 for z in role)),
                          "gapfilled_overlap": int(sum(z["added_gapfilled_overlap"] for z in role))}
        res[x] = o
    c = res["blend"]["contrast_minus_vote"]["Q1_two_tier|role|mid"]["B"]
    res["verdict_Q1_role_B"] = ("better" if c["est"] <= -0.01 and c["ci95"][1] < 0 else
                                "worse" if c["est"] >= 0.01 and c["ci95"][0] > 0 else
                                "no meaningful change" if c["ci90"][0] >= -0.01 and c["ci90"][1] <= 0.01 else "inconclusive")
    json.dump(res, open(os.path.join(OUT, a.out), "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("status", "control2_vs_part4b", "verdict_Q1_role_B")}, indent=1))
    for x in ("blend", "sizectl"):
        if x in res:
            print(x, res[x]["n_paired"], res[x]["Q1_role_amplicons"], res[x]["additions"])
            for n, v in res[x]["contrast_minus_vote"].items():
                print(f"  {n:28s} B {v['B']['est']:+.4f} {v['B']['ci95']}   A {v['A']['est']:+.4f} {v['A']['ci95']}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("adds", "run", "score"))
    ap.add_argument("--arm", choices=("vote", "blend", "sizectl"))
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--only")
    ap.add_argument("--tag", default="")
    ap.add_argument("--out", default="summary.json")
    a = ap.parse_args()
    {"adds": stage_adds, "run": stage_run, "score": stage_score}[a.stage](a)
