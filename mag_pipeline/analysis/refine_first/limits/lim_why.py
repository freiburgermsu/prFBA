#!/usr/bin/env python
"""Why serious candidates still fail after production's refinement: one row per bin that ends outside the keep rule.   usage: lim_why.py [--near] [--procs 8]
Reads each bin's last audit (the evidence its accepted version was judged on), the stored per-gene results (lim_store.py) and rescored GUNC.
Outputs <OUT>/{markers.tsv, gate_all.tsv, why_bins.tsv, why_dups.tsv, why_tax.tsv}.

Single-copy markers: KOs (CheckM2's own annotation) present in >= 90% and single-copy in >= 97% of the high-quality production bins of a domain
(CheckM2 >= 90 / < 5, GUNC pass). A duplicate is a marker on two or more contigs of a bin. For each duplicated marker the pair of copies on the
two longest contigs is aligned (global protein identity) to say how related the two organisms are, without any reference."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from rescore import *
from lim_store import fasta


def kingdom(st, m):
    x = prep(st, m); c, n = x["lv"][0]; c = c[c >= 0]; return str(n[np.bincount(c).argmax()]) if len(c) else "2 Bacteria"


def markers(d):
    h = d[(d.set == "prod") & (d.comp0 >= 90) & (d.cont0 < 5) & d.gunc_pass_0]; R = {}
    for m in h.mag:
        k = kingdom("prod", m); o = load("prod", m); R.setdefault("Archaea" if "rchaea" in k else "Bacteria", []).append(o["ko"].drop_duplicates(["gene", "ko"]).groupby("ko").contig.size().rename(m))
    out = []
    for dom, L in R.items():
        t = pd.concat(L, axis=1).fillna(0); pres, single = (t > 0).mean(axis=1), (t == 1).sum(axis=1) / (t > 0).sum(axis=1); x = pd.DataFrame(dict(ko=t.index, domain=dom, present=pres.values, single=single.values, n=t.shape[1])); out.append(x[(x.present >= .9) & (x.single >= .97)])
        print(dom, "bins", t.shape[1], "markers", len(out[-1]))
    pd.concat(out).to_csv(f"{OUT}/markers.tsv", sep="\t", index=False)


@functools.lru_cache(None)
def mset():
    t = pd.read_csv(f"{OUT}/markers.tsv", sep="\t"); return {d: set(x.ko) for d, x in t.groupby("domain")}


def identity(a, b):
    from Bio.Align import PairwiseAligner, substitution_matrices
    al = PairwiseAligner(); al.substitution_matrix = substitution_matrices.load("BLOSUM62"); al.open_gap_score, al.extend_gap_score = -11, -1; al.mode = "local"
    a, b = (x.replace("*", "").replace("U", "X").replace("J", "X").replace("O", "X") for x in (a, b)); r = al.align(a, b)[0]; n = m = 0
    for (s, e), (u, v) in zip(*r.aligned): n += e - s; m += sum(x == y for x, y in zip(a[s:e], b[u:v]))
    return (m / n, n / min(len(a), len(b))) if n else (np.nan, 0)


def last_audit(run, m, kmax):
    for k in range(kmax, -1, -1):
        p = f"{run}/iter{k}/audit/contig_evidence.tsv"
        if os.path.exists(p):
            e = evidence(run, k); e = e[e.mag == m]
            if len(e): return k, e
    return None, None


def place(e):
    """Where a contig stands in the audit: its best evidence class."""
    own, comp = e.own_aln_frac.fillna(0), e.comp_aln_frac.fillna(0); return np.select([e.length < 1000, own >= .5, own >= .1, comp >= .3], ["short <1 kb", "own >= 50%", "own 10-50%", "competitor only"], "no placement")


def one(a):
    st, s, run, mags = a; B, D, T = [], [], []; K = max(iters(run))
    faa = {}
    for r in mags:
        m = r["mag"]; o = load(st, m); final = set(r["final_set"]) if "final_set" in r else {l[1:].split()[0].split("|", 1)[-1] for l in open(f"{run}/final/bins/{m}.fa") if l[0] == ">"}; c, ko, g = subset(o, final); gs, cl = gunc(prep(st, m), final, int(c.gcalled.sum()))
        k, e = last_audit(run, m, 0 if "final_set" in r else K); e = e.assign(c=e.contig.str.split("|", n=1).str[1]).set_index("c"); same = set(e.index) == final; e = e.reindex(c.index); e["length"] = c.length; pl = pd.Series(place(e), index=c.index); bp = c.length.sum()
        dom = "Archaea" if "rchaea" in kingdom(st, m) else "Bacteria"; M = mset()[dom]; mk = ko[ko.ko.isin(M)].drop_duplicates(["ko", "contig"]); n = mk.groupby("ko").size(); dup = n[n > 1].index
        seqs = {}
        if len(dup):
            want = set(mk[mk.ko.isin(dup)].gene)
            for nm, q in fasta(f"{run}/iter0/qc/checkm2/out/protein_files/{m}.faa"):
                if nm in want: seqs[nm] = q
        for q in dup:
            z = mk[mk.ko == q].assign(L=lambda t: t.contig.map(c.length)).sort_values("L", ascending=False).iloc[:2]; idn, cov = identity(*[seqs[x] for x in z.gene]); a1, b1 = z.contig; D.append(dict(set=st, mag=m, ko=q, copies=int(n[q]), contig_a=a1, contig_b=b1, identity=idn, aln_cov=cov, place_a=pl[a1], place_b=pl[b1], own_id_a=e.own_identity[a1], own_id_b=e.own_identity[b1], shared_rank_b=e.comp_shared_rank[b1]))
        # GUNC: genes outside the bin's main clade at its maxCSS level, by why the rule kept their contig
        if cl:
            tot = {}
            for x in cl.values():
                for y, v in x.items(): tot[y] = tot.get(y, 0) + v
            main = max(tot, key=tot.get); N = sum(tot.values())
            for x, y in cl.items():
                ng = sum(y.values()); f = y.get(main, 0) / ng; top = max(y, key=y.get)
                T.append(dict(set=st, mag=m, contig=x, length=c.length[x], genes=ng, foreign=ng - y.get(main, 0), frac_main=f, top=top, alt=y[top] / ng, place=pl[x], decision=e.decision[x], level=gs["level"], gpass=gs["gpass"], own_id=e.own_identity[x], comp_role=e.comp_role[x], comp_rank=e.comp_shared_rank[x]))
        w = lambda q: float(c.length[pl == q].sum() / bp)
        B.append(dict(set=st, sample=s, mag=m, status=r["status"], ref=e.mag_status.dropna().iloc[0], own_explained=float(c.length[(e.own_aln_frac.fillna(0) >= .1)].sum() / bp), comp=r["comp1"], cont=r["cont1"], comp0=r["comp0"], cont0=r["cont0"], gunc=gs["gpass"], css=gs["css"], level=gs["level"], gcont=gs["gcont"], same_contigs=same, bp=bp, n=len(c), n50=N50(c.length), short_frac=w("short <1 kb"), own50=w("own >= 50%"), own10=w("own 10-50%"), comp_only=w("competitor only"), none=w("no placement"), dup=len(dup), markers=int(len(n)), M=len(M), removed=r["bp_removed"] / r["bp_0"],
                      **{f"dec_{k}": float(c.length[e.decision == k].sum() / bp) for k in ("KEEP_OWN", "KEEP_AMBIGUOUS", "KEEP_NO_EVIDENCE", "KEEP_SHORT", "KEEP_GUARD", "KEEP_CAPPED")}))
    return B, D, T


def N50(L):
    x = np.sort(np.asarray(L))[::-1]; return int(x[np.searchsorted(np.cumsum(x), x.sum() / 2)])


def gate(d):
    R = []; w = d.set_index(["set", "mag"])
    for st, s, run in [x for x in run_dirs() if x[0] == "prod"]:
        Q = {k: qc(run, k) for k in iters(run)}
        for k in Q:
            g = f"{run}/iter{k}/gate.json"
            if not os.path.exists(g): continue
            for m, r in tj(g)["gate"].items():
                z = w.loc[(st, m)]; q1 = Q[k].loc[m]; j = r["against_iteration"]
                while Q.get(j) is None or m not in Q[j].index: j -= 1
                q0 = Q[j].loc[m]; f = lambda v: float(v) if pd.notna(v) else np.nan
                R.append(dict(set=st, mag=m, k=k, accepted=r["accepted"], reason=r["reason"], serious=z.serious, keep_final=z.keep_final, comp_a=f(q0.checkm2_completeness), cont_a=f(q0.checkm2_contamination), gunc_a=f(q0.gunc_pass), css_a=f(q0.gunc_css), comp_b=f(q1.checkm2_completeness), cont_b=f(q1.checkm2_contamination), gunc_b=f(q1.gunc_pass), css_b=f(q1.gunc_css), keep_a=f(q0.keep), keep_b=f(q1.keep), bp_a=q0.bp, bp_b=q1.bp))
    x = pd.DataFrame(R); x.to_csv(f"{OUT}/gate_all.tsv", sep="\t", index=False); return x


if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("--procs", type=int, default=8); p.add_argument("--near", action="store_true"); a = p.parse_args(); d = summary()
    if not os.path.exists(f"{OUT}/markers.tsv"): markers(d)
    if a.near:      # the near misses' own later rounds are not usable (lim_common): the replay of production's rule gives their final contig sets
        K = pickle.load(open(f"{OUT}/sim/near1.keep.pkl", "rb")); r = pd.read_csv(f"{OUT}/sim/near1.tsv", sep="\t"); r = r[(r.variant == "prod") & ~r.keep1].set_index("mag"); f = d[(d.set == "near") & d.mag.isin(r.index)].copy(); f["final_set"] = [K[("prod", "near", m)] for m in f.mag]
        for c, q in (("status", "status"), ("comp1", "comp1"), ("cont1", "cont1")): f[c] = f.mag.map(r[q])
        f["bp_removed"] = f.mag.map(r.bp0 - r.bp1)
    else: d = d[d.set == "prod"]; gate(d); f = d[d.serious & ~d.keep_final]
    jobs = [(st, s, run, f[f.run == run].to_dict("records")) for st, s, run in run_dirs() if (f.run == run).any()]; sfx = "_near" if a.near else ""
    with ProcessPoolExecutor(a.procs) as ex: R = list(ex.map(one, jobs))
    for i, nm in enumerate(("why_bins", "why_dups", "why_tax")): pd.DataFrame([y for x in R for y in x[i]]).to_csv(f"{OUT}/{nm}{sfx}.tsv", sep="\t", index=False)
    print("WHY DONE", len(f))
