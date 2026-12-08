"""Descriptive companion of the frozen support guard (README §7), written before any leave-arm calls existed
(~11:45 AM CST 2026-12-08). The frozen guard counts left-out MAGs with any DB genome at ANI >= 85, decoys and
non-target leaves included; but the credit rule (credit_rule.py) only credits target-MAG leaves (a target MAG's own
contigs and its grouped references). A left-out MAG whose only near genomes are decoys cannot produce false credit,
so f(t) near zero there says nothing about t. This reports, per left-out MAG, the closest TARGET-LEAF genome (ANI,
AF both ways, which genome, which target MAG it credits) next to the closest genome of any kind.

Usage (after the arm DBs exist): support_target.py -> results/support_target.tsv, results/support_target.json
"""
import collections, csv, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/home/freiburger/Documents/prFBA")
sys.path.insert(0, HERE)
from mag_pipeline import common as C, recruit as RC  # noqa: E402
import credit_rule as CR  # noqa: E402
import arms as A  # noqa: E402

COLS = ("sample", "arm", "mag", "best_any_ani", "best_any_genome", "best_target_ani", "best_target_genome",
        "best_target_mag", "best_target_af_query", "best_target_af_ref", "target_band", "any_band")


def one(S, arm):
    d = os.path.join(A.WORK, S, arm)
    db = os.path.join(d, "recruit", "db")
    rows = list(csv.DictReader(open(os.path.join(db, "genomes.tsv")), delimiter="\t"))
    leaf, mol = CR.leaf_maps(db, os.path.join(d, "recruit", "plan.json"))
    tgt = {r["genome"]: mol[r["leaf_taxid"]] for r in rows if r["leaf_taxid"] in mol}
    path = {r["genome"]: r["path"] for r in rows}
    gen_of_path = {os.path.realpath(p): g for g, p in path.items()}
    F = RC.load_final(A.run_dir(S))
    mags = A.sets_of(S)[arm[-1]]
    q = os.path.join(d, "support_q.txt")
    rl = os.path.join(d, "support_r.txt")
    with open(q, "w") as fh:
        fh.write("".join(os.path.join(F["bins"], f"{m}.fa") + "\n" for m in mags))
    with open(rl, "w") as fh:
        fh.write("".join(p + "\n" for p in path.values()))
    o = os.path.join(d, "support_vs_db.tsv")
    subprocess.run([C.SKANI, "dist", "--ql", q, "--rl", rl, "-o", o, "-t", "8"], check=True,
                   stderr=subprocess.DEVNULL)
    best_any = {m: (0.0, "") for m in mags}
    best_t = {m: (0.0, "", "", "", "") for m in mags}
    for r in csv.DictReader(open(o), delimiter="\t"):
        m = os.path.basename(r["Query_file"])[:-3]
        g = gen_of_path.get(os.path.realpath(r["Ref_file"]))
        if g is None:
            raise RuntimeError(f"{S} {arm}: skani reference {r['Ref_file']} not in genomes.tsv")
        ani = float(r["ANI"])
        if ani > best_any[m][0]:
            best_any[m] = (ani, g)
        if g in tgt and ani > best_t[m][0]:
            best_t[m] = (ani, g, tgt[g], r["Align_fraction_query"], r["Align_fraction_ref"])
    out = []
    for m in mags:
        a, t = best_any[m], best_t[m]
        out.append(dict(sample=S, arm=arm, mag=m, best_any_ani=a[0], best_any_genome=a[1], best_target_ani=t[0],
                        best_target_genome=t[1], best_target_mag=t[2], best_target_af_query=t[3],
                        best_target_af_ref=t[4], target_band=A.band(t[0]), any_band=A.band(a[0])))
    return out


if __name__ == "__main__":
    allr = []
    for S in A.SAMPLES:
        for arm in ("leaveA", "leaveB"):
            allr += one(S, arm)
    C.write_tsv(os.path.join(A.RESULTS, "support_target.tsv"), allr, COLS)
    summ = dict(created=C.now_ct(), n=len(allr),
                any_ge85=sum(r["best_any_ani"] >= 85 for r in allr),
                target_ge85=sum(r["best_target_ani"] >= 85 for r in allr),
                any_by_band=dict(collections.Counter(r["any_band"] for r in allr)),
                target_by_band=dict(collections.Counter(r["target_band"] for r in allr)))
    C.write_json(os.path.join(A.RESULTS, "support_target.json"), summ)
    print(summ)
