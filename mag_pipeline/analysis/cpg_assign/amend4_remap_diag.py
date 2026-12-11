"""RULE.md amendment 4, part 3: diagnosis of the failed comparability check (best pair score differs at -N 1000).

Per mate: best AS, secondary-row count, genome set, old (-N 50, step 8) against new (-N 1000).
Control: mates that did NOT reach the -N 50 cap (fewer than 50 secondary rows) should be unchanged.
Per pair: direction of the best-score change, and whether the new best genome gained a mate.
"""
import collections
import json
import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mag_pipeline import cluster as K          # noqa: E402
import amend4_remap as R                       # noqa: E402

W = os.path.expanduser("~/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2/clusters/work")
O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "amend4_remap")


def per(paf, keep):
    mate, pair = {}, {}
    cur, acc = None, []

    def close():
        if cur is not None and cur in keep:
            pair[cur] = K.merge_mates(*(a[1] for a in acc))

    for q, _ql, blocks in K.iter_paf_runs(paf):
        base, _, m = q.rpartition("/")
        j = int(base[1:])
        if j != cur:
            close()
            cur, acc = j, []
        if j in keep:
            h = K.genome_hits(blocks)
            mate[q] = dict(best=max(b.AS for b in blocks), nsec=sum(1 for b in blocks if b.tp == "S"), genomes=set(h))
            acc.append((m, h))
    close()
    return mate, pair


def main():
    _z, _nc, js = R.capped_pairs(W)
    keep = set(int(j) for j in js)
    om, op = per(os.path.join(W, "reads.paf.gz"), keep)
    nm, np_ = per(os.path.join(O, "capped_reads.N1000.paf.gz"), keep)
    rep = {}
    for label, sel in (("capped_mates", lambda q: om[q]["nsec"] >= 50), ("control_uncapped_mates", lambda q: om[q]["nsec"] < 50)):
        qs = [q for q in om if sel(q)]
        rep[label] = dict(
            n=len(qs),
            best_equal=sum(1 for q in qs if q in nm and nm[q]["best"] == om[q]["best"]),
            best_higher=sum(1 for q in qs if q in nm and nm[q]["best"] > om[q]["best"]),
            best_lower=sum(1 for q in qs if q in nm and nm[q]["best"] < om[q]["best"]),
            genome_set_equal=sum(1 for q in qs if q in nm and nm[q]["genomes"] == om[q]["genomes"]),
            genome_set_superset=sum(1 for q in qs if q in nm and nm[q]["genomes"] > om[q]["genomes"]),
            missing_at_N1000=sum(1 for q in qs if q not in nm))
    rep["mates_only_new"] = len(set(nm) - set(om))
    ch = collections.Counter()
    for j in keep:
        o, n = op.get(j, {}), np_.get(j, {})
        ob = max((v[0] for v in o.values()), default=0.0)
        nb = max((v[0] for v in n.values()), default=0.0)
        if abs(ob - nb) < 1e-6:
            ch["same"] += 1
            continue
        if nb < ob:
            ch["lower"] += 1
            continue
        g = max(n, key=lambda k: n[k][0])
        if g not in o:
            ch["higher: new best genome absent at N50"] += 1
            continue
        mo = sum(1 for m in ("1", "2") if f"r{j}/{m}" in om and g in om[f"r{j}/{m}"]["genomes"])
        mn = sum(1 for m in ("1", "2") if f"r{j}/{m}" in nm and g in nm[f"r{j}/{m}"]["genomes"])
        ch["higher: best genome gained a mate" if mn > mo else "higher: same mates, higher score"] += 1
    rep["pairs"] = dict(ch)
    json.dump(rep, open(os.path.join(O, "diag.json"), "w"), indent=1)
    print(json.dumps(rep, indent=1))


if __name__ == "__main__":
    main()
