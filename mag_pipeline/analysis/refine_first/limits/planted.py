#!/usr/bin/env python
"""The planted benchmark (mag_pipeline/validation/planted, 1,679 chimeras of real MAGs of one sample, whole contigs planted at 5-30%) with the variants of
channels.py. A chimera is assembled from the stored recipient and donor bins plus its stored evidence rows (panel scope 'sample', the deciding one).

Set 'planted' = as built: 1,343 chimeras of dose > 0, references as step 1 found them. Set 'planted_noref' = the same chimeras with every reference
placement removed and the bin marked as having no reference: what the reference-free channels can do on their own.
Scores as score_planted.py: positive = donor contig; one audit after caps and guards; recipient contigs flagged in the pair's dose-0 chimera under the same
variant are baseline, not false positives. Because a variant that flags much at dose 0 hides its errors there, bp removed from the intact recipients is
reported beside it. The extra channels are forced on (as if every chimera failed the keep rule).
Set 'planted_hard' = hard_plan.py's look-alike donors, without references.
usage: planted.py --variants prod,... [--sets planted,planted_noref] [--procs 10]    -> <OUT>/planted/<set>.<variant>.tsv (one row per chimera)"""
import argparse, functools
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from lim_common import *


BLANK = ("anchor_gid", "anchor_genus", "own_gid", "own_aln_frac", "own_identity", "own_matches", "comp_gid", "comp_role", "comp_owner", "comp_shared_rank", "comp_aln_frac", "comp_identity", "comp_matches", "delta_identity", "delta_matches_frac")


@functools.lru_cache(4)
def truth(s):
    t = pd.read_csv(f"{PLANTED}/{s}/truth.tsv", sep="\t"); t["c"] = t.contig.str.split("|", n=1).str[1]; return dict(list(t.groupby("chimera")))


@functools.lru_cache(None)
def hard(): return tj(f"{OUT}/hard_plan.json")


@functools.lru_cache(None)
def manifest():
    R = [] if not os.path.exists(f"{OUT}/hard_plan.json") else [dict(chimera=c, sample=e["sample"], recipient=e["recipient"], donor=e["donor"], relation="hard", dose=e["dose"]) for c, e in hard().items()]
    for p in sorted(glob.glob(f"{PLANTED}/*/chimeras.json")):
        s = p.split("/")[-2]
        for c, e in tj(p)["chimeras"].items(): R.append(dict(chimera=c, sample=s, recipient=e["recipient"], donor=e["donor"], relation=e["relation"], dose=e["dose_target"]))
    return pd.DataFrame(R).set_index("chimera")


def chimera(st, cid):
    from rescore import load
    e = manifest().loc[cid]; a, b = load("prod", e.recipient), load("prod", e.donor)
    if st == "planted_hard": don = set(hard()[cid]["contigs"]); ev = pd.DataFrame(index=[*a["contigs"].index, *[c for c in b["contigs"].index if c in don]], columns=["mag_status", *BLANK], dtype=object); ev["mag_status"] = "abstained"; return _join(st, cid, e, a, b, don, ev)
    t = truth(e["sample"])[cid]; don = set(t[t.origin == "donor"].c); assert set(t[t.origin == "recipient"].c) == set(a["contigs"].index), cid
    ev = pd.read_csv(f"{PLANTED}/{e['sample']}/evidence_sample/{cid}.tsv", sep="\t", dtype={"own_gid": str, "comp_gid": str, "anchor_gid": str}, low_memory=False); ev["c"] = ev.contig.str.split("|", n=1).str[1]; ev = ev.set_index("c")
    if st == "planted_noref":
        ev = ev.copy(); ev["mag_status"] = "abstained"
        for k in BLANK: ev[k] = np.nan
    return _join(st, cid, e, a, b, don, ev)


def _join(st, cid, e, a, b, don, ev):
    j = lambda k: pd.concat([a[k], b[k][b[k].contig.isin(don)]], ignore_index=True)
    return dict(set=st, sample=e["sample"], mag=cid, contigs=pd.concat([a["contigs"], b["contigs"][b["contigs"].index.isin(don)]]), tnf={**a["tnf"], **{k: v for k, v in b["tnf"].items() if k in don}}, cov=pd.concat([a["cov"], b["cov"][b["cov"].index.isin(don)]]), own_lib=a["own_lib"], ko=j("ko"), gunc=j("gunc"), evid=ev, donor=don)


def one(a):
    """All chimeras of one recipient-donor pair, dose 0 first."""
    from sim import base, audit_round
    st, cids, variants = a; out = []
    for v in variants:
        b0 = set()
        for cid, dose in cids:
            b = base(st, cid); L = dict(zip(b["names"], b["L"])); don = b["o"]["donor"]; rm, s, rs = audit_round(st, cid, set(b["names"]), dict(cont=99, comp=0, gpass=False, keep=False), v, 0); fl = {r["contig"] for r in rs if r["decision"].startswith("REMOVE") or r["decision"] in ("KEEP_CAPPED", "KEEP_GUARD")}; rm = set(rm)
            if dose == 0: b0 = fl
            w = lambda x: float(sum(L[c] for c in x)); g = [c for c in b["names"] if c not in don]
            out.append(dict(variant=v, chimera=cid, dose=dose, ref=b["status"], planted_n=len(don), planted_bp=w(don), tp=len(rm & don), tp_bp=w(rm & don), fp=len(rm - don - b0), fp_bp=w(rm - don - b0), base_bp=w((rm - don) & b0), recipient_bp=w(g), flag_tp_bp=w(fl & don), flag_fp_bp=w(fl - don - b0), guard=s["guard"], status=s["status"]))
    return out


def score(x):
    """Pooled and per-class precision / recall of removal, dose > 0, plus bp taken from the intact recipients (dose 0)."""
    y = x[x.dose > 0]; f = lambda z: (z.tp_bp.sum() / max(1, z.tp_bp.sum() + z.fp_bp.sum()), z.tp_bp.sum() / z.planted_bp.sum()); p, r = f(y); o = dict(bp_prec=p, bp_rec=r, prec=y.tp.sum() / max(1, y.tp.sum() + y.fp.sum()), rec=y.tp.sum() / y.planted_n.sum()); z = x[x.dose == 0]; o["dose0_bp_removed"] = z.base_bp.sum() / z.recipient_bp.sum(); o["all_prec"] = y.tp_bp.sum() / (y.tp_bp.sum() + y.fp_bp.sum() + y.base_bp.sum())
    for k, q in y.groupby("relation"): o[f"prec_{k}"], o[f"rec_{k}"] = f(q)
    return o


def table(sets=("planted", "planted_noref", "planted_hard")):
    m = manifest(); R = []
    for p in sorted(glob.glob(f"{OUT}/planted/*.tsv")):
        s, v = os.path.basename(p)[:-4].split(".", 1)
        if s in sets: R.append(dict(set=s, variant=v, **score(pd.read_csv(p, sep="\t").join(m[["relation", "recipient", "sample"]], on="chimera"))))
    return pd.DataFrame(R)


if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("--variants", default="prod"); p.add_argument("--sets", default="planted,planted_noref"); p.add_argument("--procs", type=int, default=10); a = p.parse_args(); m = manifest(); os.makedirs(f"{OUT}/planted", exist_ok=True)
    for st in a.sets.split(","):
        q = m[(m.relation == "hard") == (st == "planted_hard")]; G = [[(c, d) for c, d in g.sort_values("dose").dose.items()] for _, g in q.groupby(["recipient", "donor", "relation"])]
        vs = [v for v in a.variants.split(",") if not os.path.exists(f"{OUT}/planted/{st}.{v}.tsv")]
        if not vs: continue
        with ProcessPoolExecutor(a.procs) as ex: x = pd.DataFrame([r for L in ex.map(one, [(st, g, vs) for g in G], chunksize=2) for r in L])
        for v, y in x.groupby("variant"): y.to_csv(f"{OUT}/planted/{st}.{v}.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); print(table().round(3).to_string(index=False)); print("PLANTED DONE")
