#!/usr/bin/env python
"""Independent check of removals on real failing bins: is a contig also present in the same species' passing MAGs of OTHER samples?   usage: siblings.py [--set prod|near] [--threads 4]
For every serious bin that fails (iteration-0 version), its same-species passing MAGs in other samples (skani ANI >= 95, half of either genome aligned, at
most 8 by completeness) are the target of one minimap2 -x asm20 run. Used only to judge removals, never as evidence for one (they come from these same samples).
-> <OUT>/siblings.tsv: set, mag, contig, length, n_sib, comp_sib (best sibling completeness), n_hit (siblings holding >= 50% of the contig at >= 90%
identity), best_id (highest identity among the siblings that hold >= 50% of it)"""
import argparse, subprocess
from concurrent.futures import ThreadPoolExecutor
from lim_common import *
SK = f"{HOME}/Documents/prFBA/bin/skani"


def main(a):
    A = audit(); d = summary(); W = f"{OUT}/siblings/{a.set}"; os.makedirs(W, exist_ok=True); s = d[d.serious & (~d.keep_final | ~d.keep_0) & (d.set == a.set)]; k = d[(d.set == "prod") & d.keep_final].set_index("mag"); P = {m: f"{r}/final/bins/{m}.fa" for m, r in k.run.items()}
    q = {m: f"{r}/iter0/bins/{m}.fa" for m, r in zip(s.mag, s.run)}; open(f"{W}/q.txt", "w").write("\n".join(q.values())); open(f"{W}/r.txt", "w").write("\n".join(P.values()))
    subprocess.run([SK, "dist", "--ql", f"{W}/q.txt", "--rl", f"{W}/r.txt", "-t", str(a.threads), "--min-af", "15", "-o", f"{W}/ani.tsv"], check=True, stderr=subprocess.DEVNULL); x = pd.read_csv(f"{W}/ani.tsv", sep="\t"); n = lambda p: os.path.basename(p)[:-3]; x["q"], x["r"] = x.Query_file.map(n), x.Ref_file.map(n)
    x = x[(x.ANI >= 95) & (x[["Align_fraction_ref", "Align_fraction_query"]].max(axis=1) >= 50) & (x.q.str.split("__").str[0] != x.r.str.split("__").str[0])]; x["comp"] = x.r.map(k.comp1); T = {m: list(g.sort_values("comp", ascending=False).r[:8]) for m, g in x.groupby("q")}
    def run(m):
        t = f"{W}/{m}.t.fa"
        with open(t, "w") as fh:
            for i in T[m]:
                for l in open(P[i]): fh.write(f">{i}{A.C.SEP}{l[1:].split('|')[-1]}" if l[0] == ">" else l)
        with open(f"{W}/{m}.paf", "wb") as fh: subprocess.run([A.C.MINIMAP2, "-c", "-x", "asm20", "--secondary=yes", "-N", "50", "-p", "0.1", "-t", "1", t, q[m]], stdout=fh, stderr=subprocess.DEVNULL, check=True)
        h = A.parse_paf(f"{W}/{m}.paf"); os.remove(t); os.remove(f"{W}/{m}.paf"); L, R = {}, []
        for l in open(q[m]):
            if l[0] == ">": c = l[1:].split()[0]; L[c] = 0
            else: L[c] += len(l.strip())
        for c, n_ in L.items(): R.append(dict(mag=m, contig=c.split("|", 1)[-1], length=n_, n_sib=len(T[m]), comp_sib=float(k.comp1[T[m]].max()), n_hit=sum(v["aln_frac"] >= .5 and v["identity"] >= .90 for v in h.get(c, {}).values()), best_id=max([v["identity"] for v in h.get(c, {}).values() if v["aln_frac"] >= .5] or [0.0])))
        return R
    with ThreadPoolExecutor(a.threads) as ex: R = [r for y in ex.map(run, sorted(T)) for r in y]
    y = pd.DataFrame(R); y["set"] = y.mag.map(dict(zip(s.mag, s.set))); p = f"{OUT}/siblings.tsv"; old = pd.read_csv(p, sep="\t") if os.path.exists(p) else y[:0]; pd.concat([old[old.set != a.set], y]).to_csv(p, sep="\t", index=False); print("bins", len(q), "with siblings", len(T), "contigs", len(y))


if __name__ == "__main__": p = argparse.ArgumentParser(); p.add_argument("--threads", type=int, default=4); p.add_argument("--set", default="prod"); main(p.parse_args())
