"""How multi-function strings split a gene-content vote. Neighbourhoods = the string-vote pilot's (263 pilot groups only, fv_pilot.run's
selection and weights; no unread benchmark cell is loaded). Key W = normalize_role(whole string), key P = normalize_role(part), so the only
difference is splitting. A part won by P but contained in no string won by W is 'rescued'. CPU set arithmetic."""
import gzip, json, os, sys, multiprocessing as mp, statistics as st
from collections import Counter, defaultdict
import numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import common as C, census
FVP = os.path.expanduser("~/prfba_funcvote/fv_pilot"); SR = C.DOCS + "/prFBA/region_validation/shared_reference"; CONS = SR + "/picrust2_matching_review/consensus"
sys.path[:0] = [CONS, C.DOCS + "/prFBA/region_validation_d100/picrust2_comparison/scripts"]
G = {}


def load(need):
    W, P, PF, nameP, nameW, gen = {}, {}, {}, [], [], {}
    WP = []                                      # whole id -> part ids
    multi = []
    for g in need:
        p = f"{C.FV}/{g}.json.gz"
        if not os.path.exists(p): continue
        r = json.load(gzip.open(p)); ws, fam, without = set(), defaultdict(set), set()
        for s, v in r["fn"].items():
            n = C.norm(s)
            if not n: continue
            i = W.get(n)
            if i is None:
                i = W[n] = len(nameW); nameW.append(s); pp = C.parts(s.split(" # ")[0]) or [s]; ids = set()
                for q in pp:
                    k = C.norm(q)
                    if not k: continue
                    j = P.get(k)
                    if j is None: j = P[k] = len(nameP); nameP.append(q)
                    ids.add(j)
                WP.append(np.array(sorted(ids), np.int32)); multi.append(len(pp) > 1)
            ws.add(i)
            for f in v["pgfams"]: fam[PF.setdefault(f, len(PF))].add(i)
        w = np.array(sorted(ws), np.int32); gen[g] = dict(w=w, p=np.unique(np.concatenate([WP[i] for i in w])) if len(w) else np.zeros(0, np.int32), pg=np.array(sorted(PF.setdefault(f, len(PF)) for f in r["pgfams_all"]), np.int32), fam={k: sorted(v) for k, v in fam.items()})
    M = census.role_map("gramneg"); G.update(gen=gen, WP=WP, nameP=nameP, nameW=nameW, multi=np.array(multi), rx=[frozenset(M.get(C.norm(n), ())) for n in nameP], hypo=np.array([n.lower().strip().endswith("hypothetical protein") for n in nameP]))


def vote(arrs, w):
    c = np.concatenate(arrs); u, inv = np.unique(c, return_inverse=True); q = np.bincount(inv, weights=w[np.repeat(np.arange(len(arrs)), [len(a) for a in arrs])]) / w.sum(); return u, q


def parts_of(ws): L = [G["WP"][i] for i in ws]; return set(np.concatenate(L).tolist()) if L else set()


def one(job):
    md5, grp, nb, srcs = job; gen = G["gen"]; nb = [(g, x) for g, x in nb if g in gen and len(gen[g]["w"])]
    if not nb: return None
    w = np.array([x for _, x in nb], float); uw, qw = vote([gen[g]["w"] for g, _ in nb], w); up, qp = vote([gen[g]["p"] for g, _ in nb], w); T = .5 - 1e-12
    A = parts_of(uw[qw >= T]); B = set(up[qp >= T].tolist()); res = sorted(B - A); rx = lambda s: set().union(*[G["rx"][i] for i in s]) if s else set()
    # the shipped PGFam vote (families voted, strings from the heaviest carrier), read at part level
    kc = [(g, x) for g, x in nb if len(gen[g]["pg"])]; cv = set()
    if kc:
        wc = np.array([x for _, x in kc], float); uf, qf = vote([gen[g]["pg"] for g, _ in kc], wc); left = set(uf[qf >= T].tolist())
        for g, _ in sorted(kc, key=lambda t: -t[1]):
            for f in [f for f in left if f in gen[g]["fam"]]: cv |= parts_of(gen[g]["fam"][f]); left.discard(f)
    Q = dict(zip(up.tolist(), qp.tolist())); QW = dict(zip(uw.tolist(), qw.tolist())); det = []
    byp = defaultdict(list)
    if res:
        rs = set(res)
        for i in uw.tolist():
            for j in G["WP"][i].tolist():
                if j in rs: byp[j].append((i, round(QW[i], 3)))
    for j in res: det.append((j, round(Q[j], 3), sorted(byp[j], key=lambda t: -t[1])))
    ra, rb = rx(A), rx(B); r = dict(md5=md5, grp=grp, n_nb=len(nb), nA=len(A), nB=len(B), nres=len(res), nres_t=sum(bool(G["rx"][j]) for j in res), rxA=len(ra), rxB=len(rb), rx_gain=len(rb - ra), rx_cv=len(rx(cv)), res_not_cv=sum(j not in cv for j in res), rx_gain_vs_cv=len(rb - rx(cv)), rx_res_missing_in_cv=len((rb - ra) - rx(cv)), det=det, own=[])
    # contested multi-function strings: any relative writes the part combined AND another writes it alone or in a different string
    for s in srcs:
        t = set(gen[s]["p"].tolist()) if s in gen else None
        if t is None: continue
        tr = rx(t); r["own"].append((s, sum(j in t for j in res), sum(j in t for j in res if G["rx"][j]), len((rb - ra) & tr), len(rb - ra)))
    return r


def main():
    import orjson, ec_run as E; PE = E.PE
    d = pd.read_csv(CONS + "/work/ec/ec_scored_cells.csv.gz", usecols=["amplicon", "md5", "fold", "group_id", "src", "abstained"], dtype={"src": str, "group_id": str}); pg = set(json.load(open(FVP + "/pilot_groups.json"))); d = d[d.group_id.isin(pg) & (d.abstained.astype(int) == 0)]; jobs, need = [], set(d.src)
    for fold in range(5):
        x = d[d.fold == fold]; b = os.path.join(E.P.D, "prfba", f"f{fold:02d}_d100"); hits = orjson.loads(open(b + "/hits/asv_top20_alignment_hits.json", "rb").read()); pr = orjson.loads(open(b + "/predictions.json", "rb").read())["pred"]["exact_tie"]
        for md5, g in x.groupby("md5"):
            nb = [(str(a), float(c)) for a, c in PE.neighbours_from_hits(hits[md5], reps=[str(r) for r in (pr.get(md5) or {}).get("reps") or []], dedup="species", reps_first=False, info={})]; need |= {a for a, _ in nb}; jobs.append((md5, g.group_id.iloc[0], nb, sorted(set(g.src))))
        del hits, pr; print("fold", fold, len(jobs), flush=True)
    load(sorted(need)); print("genomes", len(G["gen"]), "of", len(need), "whole keys", len(G["nameW"]), "parts", len(G["nameP"]), flush=True)
    with mp.get_context("fork").Pool(10) as Po: R = [r for r in Po.imap_unordered(one, jobs, chunksize=32) if r]
    import pickle; pickle.dump(dict(R=R, nameP=G["nameP"], nameW=G["nameW"], multi=G["multi"], rx=G["rx"], jobs={j[0]: j[2] for j in jobs}), open(C.O + "/out/vote.pkl", "wb")); print("neighbourhoods", len(R), "DONE", flush=True)


if __name__ == "__main__": main()
