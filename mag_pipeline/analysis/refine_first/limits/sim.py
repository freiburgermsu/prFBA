#!/usr/bin/env python
"""Offline replay of the whole refinement loop on stored bins: audit -> prune -> CheckM2 + GUNC -> gate, up to 5 rounds (production's limit).

Production's own contig_audit.decide() makes every decision (caps, guards and rule 'combined' included), on evidence recomputed for the current
contig set: composition and coverage z-scores and GUNC's clades as gather_evidence computes them; the reference alignments stay those of iteration 0,
because step 1 is not run again (the one approximation; `sim.py check` measures it against the 39 real runs). Extra channels are rules registered
in this process only. A variant with 'staged' runs production's rule alone until it converges or is rejected; only then, if the bin still
fails the keep rule, come the extra channels (stage 1, then 2 if it lists more), within the same 5 rounds. Scores come from rescore.py.
usage: sim.py check                      -> replay of combined_031: decisions at iteration 0 equal the stored ones; final outcome against production
       sim.py run --variants a,b,... --bins failing|passing|all [--sets prod,near] [--tag T]
Rounds of all variants advance together, so a contig set that several variants reach is scored once (cache <OUT>/cm2_cache.tsv)."""
import argparse, hashlib, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from rescore import *
from channels import RULES_X, extra, VARIANTS
NUM = ("own_aln_frac", "own_identity", "own_matches", "comp_aln_frac", "comp_identity", "comp_matches", "delta_identity", "delta_matches_frac")
TXT = ("anchor_gid", "anchor_genus", "own_gid", "comp_gid", "comp_role", "comp_owner", "comp_shared_rank")
MAXIT = 5


def key(mag, keep):
    return mag + ":" + hashlib.sha1("\n".join(sorted(keep)).encode()).hexdigest()[:20]


def rz(v):
    """contig_audit.robust_z over an array (NaN = absent)."""
    ok = ~np.isnan(v); out = np.full(len(v), np.nan)
    if ok.sum() < 3: return out
    med = np.median(v[ok]); mad = np.median(np.abs(v[ok] - med)) * 1.4826
    out[ok] = np.where(np.abs(v[ok] - med) <= 1e-12, 0.0, np.copysign(99.0, v[ok] - med)) if mad <= 1e-12 else (v[ok] - med) / mad; return out


@functools.lru_cache(8)
def base(st, mag):
    """Static arrays of a stored bin, contigs in store order."""
    o = load(st, mag); c = o["contigs"]; names = list(c.index); e = o["evid"].reindex(names); L = c.length.values.astype(float)
    T = np.full((len(names), 136), np.nan)
    for i, n in enumerate(names):
        if n in o["tnf"]: T[i] = o["tnf"][n]
    libs = list(o["cov"].columns); D = o["cov"].reindex(names).values.astype(float) if len(libs) else np.full((len(names), 0), np.nan)
    own = D[:, libs.index(o["own_lib"])] if o["own_lib"] in libs else np.full(len(names), np.nan)
    R = [{**{k: (None if pd.isna(v) else float(v)) for k, v in zip(NUM, a)}, **{k: (None if pd.isna(v) else str(v)) for k, v in zip(TXT, b)}} for a, b in zip(e[list(NUM)].values, e[list(TXT)].values)]
    return dict(o=o, names=names, nm=np.array(names, dtype=object), L=L, T=T, D=D, own=own, R=R, status=e.mag_status.iloc[0], own_frac=np.nan_to_num(e.own_aln_frac.values.astype(float)), called=c.gcalled.values, idx={n: i for i, n in enumerate(names)})


def rows(b, m, gs, cl, k=0):
    """gather_evidence's rows for the contigs in mask m, from the stored arrays."""
    ix = np.flatnonzero(m); L, T, D = b["L"][ix], b["T"][ix].copy(), b["D"][ix]; T[L < 2500] = np.nan; ok = ~np.isnan(T[:, 0]); td = np.full(len(ix), np.nan)
    if ok.sum() >= 3: td[ok] = np.linalg.norm(T[ok] - np.median(T[ok], axis=0), axis=1)
    tz = rz(td); lc = np.log2(b["own"][ix] + .01); cz = rz(lc); pd_ = np.full(len(ix), np.nan)
    if D.shape[1]:
        P = np.log(D + .01); h = ~np.isnan(P[:, 0])
        if h.sum() >= 3:
            med = np.exp(np.median(P[h], axis=0)) - .01; inf = med >= 1.0
            if inf.any(): pd_[h] = np.sqrt(np.mean((np.log2(np.exp(P[h][:, inf]) - .01 + .1) - np.log2(med[inf] + .1)) ** 2, axis=1))
    pz = rz(pd_); own_c, all_c = {}, {}
    for i in ix:
        for q, v in (cl.get(b["names"][i]) or {}).items():
            all_c[q] = all_c.get(q, 0) + v
            if b["own_frac"][i] >= .10: own_c[q] = own_c.get(q, 0) + v
    mc = max(own_c, key=own_c.get) if sum(own_c.values()) >= 3 else max(all_c, key=all_c.get) if all_c else None
    out = []; f = lambda v: None if np.isnan(v) else float(v)
    for j, i in enumerate(ix):
        n = b["names"][i]; g = cl.get(n); r = dict(b["R"][i], iteration=k, mag=b["o"]["mag"], contig=n, length=L[j], mag_status=b["status"], tnf_z=f(tz[j]), cov_z=f(cz[j]), cov_profile_z=f(pz[j]), gunc_mag_pass=gs["gpass"], gunc_level=gs["level"], gunc_n_genes=None, gunc_contig_clade=None, gunc_mag_clade=None, gunc_frac_mag_clade=None, gunc_frac_contig_clade=None, i=int(i))
        if g:
            t = sum(g.values()); top = max(g, key=g.get); r.update(gunc_n_genes=t, gunc_contig_clade=top, gunc_mag_clade=mc, gunc_frac_mag_clade=g.get(mc, 0) / t, gunc_frac_contig_clade=g[top] / t)
        out.append(r)
    return out


def params(v, stage):
    """Variant settings at a stage: 0 = production's rule alone, 1.. = the variant's own ('stages' lists the parameters of stage 1, 2, ...)."""
    V = VARIANTS[v] if stage else {}; q = V["stages"][stage - 1] if V.get("stages") else V.get("p", {}); return V, {**P031, **q}


def last_stage(v): return len(VARIANTS[v].get("stages") or [1])


def audit_round(st, mag, keep, sc, v, k, stage=1, tabu=()):
    """One audit of a contig set under variant v -> (contigs to remove, summary). sc: its scores (cont, gpass). stage 0 = production's rule alone;
    tabu: {contig: stage} of proposals the gate rejected; only a channel that a later stage adds may flag them again."""
    A = audit(); A.RULES.update(RULES_X); b = base(st, mag); m = np.isin(b["nm"].astype(str), list(keep)); gs, cl = gunc(prep(st, mag), keep, int(b["called"][m].sum())); rs = rows(b, m, gs, cl, k); V, p = params(v, stage)
    st0 = b["status"]
    if V.get("minority_as_none") and st0 == "built":
        s = A.decide([dict(r) for r in rs], "combined", P031)[mag]
        if s["status"] in ("MINORITY_ANCHOR", "IDENTITY_CONFLICT"):
            for r in rs: r["mag_status"] = "abstained"
    if V.get("extra"): extra(b, m, rs, p, sc)
    t = dict(tabu)
    for r in rs: r["x_tabu"] = t.get(r["contig"])
    s = A.decide(rs, V.get("rule", "combined"), p)[mag]
    return [r["contig"] for r in rs if r["decision"].startswith("REMOVE")], s, rs


def job(a):
    """One bin, all (variant, keep, scores) that need an audit -> removals, GUNC of the new set, and CheckM2 inputs unless cached."""
    st, mag, L, have, k = a; out = []; b = base(st, mag); c = b["o"]["contigs"]; seen = set()
    for v, keep, sc, stage, tabu in L:
        rm, s, _ = audit_round(st, mag, keep, sc, v, k, stage, tabu); used = stage
        while not rm and used < last_stage(v) and not sc["keep"]: used += 1; rm, s, _ = audit_round(st, mag, keep, sc, v, k, used, tabu)      # converged but failing: the same audit at the next stage
        r = dict(v=v, stage=used, status=s["status"], guard=s["guard"], removed=rm)
        if rm:
            new = keep - set(rm); m = np.isin(b["nm"].astype(str), list(new)); h = key(mag, new); r.update(new=new, h=h, bp=float(b["L"][m].sum()), **gunc(prep(st, mag), new, int(b["called"][m].sum()))[0])
            if h not in have and h not in seen: seen.add(h); cc, ko, _ = subset(b["o"], new); r["cm2"] = (h, cc[["cds", "aalen", *AAS]].sum().to_frame().T, ko[["gene", "ko"]])
        out.append(r)
    return st, mag, out


class Cache:
    def __init__(self):
        self.p = f"{OUT}/cm2_cache.tsv"; self.d = {}
        if os.path.exists(self.p): x = pd.read_csv(self.p, sep="\t"); self.d = {r.h: (r.comp_g, r.comp_s, r.cont, r.model) for r in x.itertuples()}
    def add(self, q):
        new = [(h, r.comp_g, r.comp_s, r.cont, r.model) for h, r in q.iterrows() if h not in self.d]; e = os.path.exists(self.p)
        with open(self.p, "a") as fh:
            if not e: fh.write("h\tcomp_g\tcomp_s\tcont\tmodel\n")
            fh.writelines("\t".join(map(str, r)) + "\n" for r in new)
        self.d.update({r[0]: r[1:] for r in new})


def comp(x, model): return x[1] if model == "specific" else x[0]
def keeps(c, t, g): return c >= 50 and t < 10 and bool(g)


def gate(a, b, V):
    """qc.gate (DESIGN 5.2): a accepted, b proposed; both dict(cm2, gpass). -> (accepted, reason). V['gate']='keep' also accepts a proposal that turns a failing bin into a passing one."""
    ca, cb = comp(a["cm2"], a["cm2"][3]), comp(b["cm2"], a["cm2"][3]); dc, dt = cb - ca, b["cm2"][2] - a["cm2"][2]; q = dc - 5 * dt
    if V.get("gate") == "keep" and not keeps(comp(a["cm2"], a["cm2"][3]), a["cm2"][2], a["gpass"]) and keeps(comp(b["cm2"], b["cm2"][3]), b["cm2"][2], b["gpass"]): return True, "now passes"
    if round(dt, 6) > 1.0: return False, "contamination"
    if a["gpass"] is True and b["gpass"] is False: return False, "gunc"
    if round(dc, 6) < -2.0 and round(q, 6) < 0: return False, "completeness"
    return True, "accepted"


def loop(bins, variants, procs=10, threads=8, log=print, maxit=MAXIT):
    """bins: [(set, mag)]. -> DataFrame of one row per (variant, bin)."""
    C = Cache(); S = {}; init = []
    with ProcessPoolExecutor(procs) as ex:
        for st, m, g, h, x in ex.map(_init, [(st, m, set()) for st, m in bins], chunksize=4):
            if h not in C.d: init.append((h, *x))
            for v in variants: S[(v, st, m)] = dict(keep=None, h=h, g=g, k=0, status="", active=True, rej="", stage=0 if VARIANTS[v].get("staged") else 1, tabu=())
        if init: C.add(cm2(init, threads))
        for st, m in bins:
            full = frozenset(load.__wrapped__(st, m)["contigs"].index)
            for v in variants: s = S[(v, st, m)]; s["keep"] = full; s["h0"] = s["h"]; s["acc"] = dict(cm2=C.d[s["h"]], gpass=s["g"]["gpass"], css=s["g"]["css"]); s["a0"] = s["acc"]; s["n0"] = len(full)
        for k in range(maxit + 1):
            J = {}
            for (v, st, m), s in S.items():
                if s["active"]: J.setdefault((st, m), []).append((v, s["keep"], dict(cont=s["acc"]["cm2"][2], comp=comp(s["acc"]["cm2"], s["acc"]["cm2"][3]), gpass=s["acc"]["gpass"], keep=keeps(comp(s["acc"]["cm2"], s["acc"]["cm2"][3]), s["acc"]["cm2"][2], s["acc"]["gpass"])), s["stage"], s["tabu"]))
            if not J: break
            t = time.time(); R = list(ex.map(job, [(st, m, L, {h for h in C.d if h.startswith(m + ":")}, k) for (st, m), L in J.items()], chunksize=1)); Q = {}
            for _, _, L in R:
                for r in L:
                    if "cm2" in r: x = r.pop("cm2"); Q[x[0]] = x
            if Q: C.add(cm2(list(Q.values()), threads))
            na = 0
            for st, m, L in R:
                for r in L:
                    s = S[(r["v"], st, m)]; s["stage"] = max(s["stage"], r["stage"])
                    if not r["removed"]: s["active"] = False; s["status"] = r["status"] if r["status"] != "AUDITED" else "CONVERGED"; continue
                    if k == maxit: s["active"] = False; s["status"] = "MAX_ITER"; continue
                    b = dict(cm2=C.d[r["h"]], gpass=r["gpass"], css=r["css"]); ok, why = gate(s["acc"], b, VARIANTS[r["v"]])
                    if ok: s.update(keep=frozenset(r["new"]), h=r["h"], acc=b, k=k + 1); na += 1
                    elif r["stage"] < last_stage(r["v"]) and VARIANTS[r["v"]].get("staged") and not keeps(comp(s["acc"]["cm2"], s["acc"]["cm2"][3]), s["acc"]["cm2"][2], s["acc"]["gpass"]): s.update(stage=r["stage"] + 1, tabu=(*s["tabu"], *((c, r["stage"]) for c in r["removed"])))      # rejected and failing: go on at the next stage
                    else: s["active"] = False; s["status"] = "FROZEN_QC"; s["rej"] = why
            log(time.strftime("%T"), f"round {k}: {sum(map(len, J.values()))} audits, {len(Q)} new CheckM2 sets, {na} accepted, {time.time() - t:.0f}s", flush=True)
    out = []
    for (v, st, m), s in S.items():
        a, z = s["a0"], s["acc"]; b = load.__wrapped__(st, m)["contigs"].length; kp = b[b.index.isin(s["keep"])]
        out.append(dict(variant=v, set=st, mag=m, rounds=s["k"], status=s["status"], rej=s["rej"], comp0=comp(a["cm2"], a["cm2"][3]), cont0=a["cm2"][2], gunc0=a["gpass"], css0=a["css"], comp1=comp(z["cm2"], a["cm2"][3]), cont1=z["cm2"][2], gunc1=z["gpass"], css1=z["css"], keep0=keeps(comp(a["cm2"], a["cm2"][3]), a["cm2"][2], a["gpass"]), keep1=keeps(comp(z["cm2"], z["cm2"][3]), z["cm2"][2], z["gpass"]), bp0=b.sum(), bp1=kp.sum(), n0=len(b), n1=len(kp), kept=s["h"]))
    return pd.DataFrame(out), {k: s["keep"] for k, s in S.items()}


def _init(a):
    st, m, _ = a; b = base(st, m); c, ko, _ = subset(b["o"], set(b["names"])); g = gunc(prep(st, m), set(b["names"]), int(b["called"].sum()))[0]; return st, m, g, key(m, b["names"]), (c[["cds", "aalen", *AAS]].sum().to_frame().T, ko[["gene", "ko"]])


def _chk(a):
    st, mag = a; b = base(st, mag); full = set(b["names"]); rm, s, rs = audit_round(st, mag, full, None, "prod", 0); e = b["o"]["evid"]; d = e.decision.to_dict(); z = lambda k: max([abs((r[k] or 0) - (0 if pd.isna(x) else x)) for r, x in zip(rs, e[k].reindex([r["contig"] for r in rs]))] + [0])
    return mag, sum(r["decision"] != d[r["contig"]] for r in rs), z("tnf_z"), z("cov_z"), z("cov_profile_z"), z("gunc_frac_mag_clade")


if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("what", choices=["check", "run"]); p.add_argument("--variants", default="prod"); p.add_argument("--bins", default="failing", help="failing, passing, rescued (failed before, pass after production's loop) or all serious bins"); p.add_argument("--sets", default="prod"); p.add_argument("--tag", default="run"); p.add_argument("--procs", type=int, default=10); p.add_argument("--threads", type=int, default=8); p.add_argument("--limit", type=int, default=0); p.add_argument("--max-iter", type=int, default=MAXIT); a = p.parse_args()
    os.makedirs(f"{OUT}/tmp", exist_ok=True); os.makedirs(f"{OUT}/sim", exist_ok=True); d = summary(); d = d[d.set.isin(a.sets.split(","))]
    if a.what == "check":
        with ProcessPoolExecutor(a.procs) as ex: x = pd.DataFrame(ex.map(_chk, [("prod", m) for m in d[d.set == "prod"].mag], chunksize=8), columns=["mag", "diff", "tnf_z", "cov_z", "prof_z", "gfrac"])
        print("iteration-0 decisions differing from the stored audit:", int(x["diff"].sum()), "in", int((x["diff"] > 0).sum()), "bins of", len(x)); print("largest evidence difference:", x[["tnf_z", "cov_z", "prof_z", "gfrac"]].max().to_dict()); print(x[x["diff"] > 0].head(10).to_string()); sys.exit()
    s = d[d.serious]; s = s[~s.keep_final] if a.bins == "failing" else s[s.keep_final] if a.bins == "passing" else s[s.keep_final & ~s.keep_0] if a.bins == "rescued" else s
    if a.limit: s = s.sample(min(a.limit, len(s)), random_state=20261222)
    R, K = loop(list(zip(s.set, s.mag)), a.variants.split(","), a.procs, a.threads, maxit=a.max_iter); R = R.merge(s[["set", "mag", "comp1", "cont1", "keep_final", "gunc_pass_final", "bp_final", "status"]].rename(columns=dict(comp1="prod_comp", cont1="prod_cont", keep_final="prod_keep", gunc_pass_final="prod_gunc", bp_final="prod_bp", status="prod_status")), on=["set", "mag"])
    R.to_csv(f"{OUT}/sim/{a.tag}.tsv", sep="\t", index=False); pickle.dump(K, open(f"{OUT}/sim/{a.tag}.keep.pkl", "wb")); print("SIM DONE", len(R))
