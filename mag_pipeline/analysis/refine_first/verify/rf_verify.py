#!/usr/bin/env python
"""Independent recount of the refine-first pilot (shares no code with ../pilot).

usage: rf_verify.py [samples ...]     (default: all ten) -> ~/magp_refine_first/verify/{arms,genomes,fates,diff,inputs}.tsv

Every arm is rebuilt from raw files only: DAS Tool's *_DASTool_contig2bin.tsv, the FASTA files of the refinement runs (iter<k>/bins, final/bins),
CheckM2's quality_report.tsv and GUNC's maxCSS table of each run, the score store (score/<tool>/all.tsv) for trimmed picks, the raw binner
contig2bin sets, and production's final/bins + refine_summary.tsv. The direct pick (_cg) is selected again here. kept.json, picks.tsv,
genomes.tsv and fates.tsv of the pilot are not read; pilot_summary.tsv only at the end, for the comparison.
Species: skani ANI >= 95 and AF >= 50 on either side, connected components over one arm's genomes (the pilot clusters greedily).
Gain: no such match with a kept production MAG. Lost: no kept genome of the arm holds >= 50% of the MAG's bp."""
import csv, glob, hashlib, json, os, subprocess, sys
from collections import defaultdict
H = os.path.expanduser("~"); B = f"{H}/magp_refine_first"; P = f"{B}/pilot"; V = f"{B}/verify"; PROD = f"{H}/Documents/prFBA/mag_pipeline/runs/salterns_all"
RES = f"{H}/Documents/prFBA-taxfold/mag_pipeline/analysis/refine_first/results"; SK = f"{H}/Documents/prFBA/bin/skani"
ALL = ["R2_C_D2", "R2A_B_H2O", "R2_restored_H2O", "R1_A_D1", "SF2_A_H2O", "R1_C_H2O", "R2_B_D1", "R2A_A_D2", "R2_restored_C_black", "SF2_C_H2O"]
QS, PS = ["mb1500_Q", "mx1000_Q", "cc1000_Q"], ["mb2500_prod", "mx1000_prod", "cc2500_prod"]


def tsv(p):
    with open(p, newline="") as f: return list(csv.DictReader(f, delimiter="\t"))


def fasta_ids(p):
    with open(p) as f: return frozenset(l[1:].split()[0].split("|")[-1] for l in f if l.startswith(">"))


def sets(p):
    d = defaultdict(set)
    if os.path.exists(p):
        for l in open(p):
            c, b = l.rstrip("\n").split("\t")[:2]; d[b].add(c)
    return {b: frozenset(c) for b, c in d.items()}


def key(cs): return hashlib.sha1("\n".join(sorted(cs)).encode()).hexdigest()[:16]


def yes(v): return {"true": True, "1": True, "1.0": True, "false": False, "0": False, "0.0": False}.get(str(v).strip().lower())


def passes(s): return s[0] >= 50 and s[1] < 10 and s[2] is True


def run_scores(rd, k):
    """{mag: (completeness by the model CheckM2 used, contamination, GUNC pass)} from the raw tool tables of iteration k."""
    g = {r["genome"]: yes(r["pass.GUNC"]) for r in tsv(glob.glob(f"{rd}/iter{k}/qc/gunc/GUNC*maxCSS_level.tsv")[0])} if glob.glob(f"{rd}/iter{k}/qc/gunc/GUNC*maxCSS_level.tsv") else {}
    return {r["Name"]: (float(r["Completeness_Specific" if "Specific" in r["Completeness_Model_Used"] else "Completeness_General"]), float(r["Contamination"]), g.get(r["Name"])) for r in tsv(f"{rd}/iter{k}/qc/checkm2/out/quality_report.tsv")}


def read_run(s, name):
    """{bin: dict(before, after)} each (contigs, scores); scores after = those of the accepted iteration, whose FASTA must equal final/bins."""
    rd = f"{P}/{s}/run/{name}"; st = json.load(open(f"{rd}/refine_state.json")); code = {k: v["sha256"][:12] for k, v in st["code"]["files"].items()}
    assert code["build_synthetic_genomes.py"] == "4324ff411d20" and code["pfunc_estimator.py"] == "87d9bcdc56f3", rd
    assert st["settings"]["max_iter"] == 5, rd
    sc, out = {}, {}
    for m, k in st["accepted"].items():
        b = m.split("__", 1)[1]
        if b.startswith("ctx."): continue
        for i in {0, k}: sc.setdefault(i, None) or sc.__setitem__(i, sc[i] or run_scores(rd, i))
        c0, c1 = fasta_ids(f"{rd}/iter0/bins/{m}.fa"), fasta_ids(f"{rd}/final/bins/{m}.fa"); assert c1 == fasta_ids(f"{rd}/iter{k}/bins/{m}.fa"), m
        assert c1 <= c0, m; out[b] = dict(before=(c0, sc[0][m]), after=(c1, sc[k][m]))
    return out


def direct(cand, L):
    """Best completeness - 5 x contamination first; taken if <= 10% of its bp is already taken; keeps the rest of its contigs."""
    taken, out = set(), {}
    for (st, b), (c, q) in sorted(cand.items(), key=lambda z: (-(z[1][1][0] - 5 * z[1][1][1]), -sum(L[x] for x in z[1][0]), "|".join(z[0]))):
        if sum(L[x] for x in c & taken) <= .10 * sum(L[x] for x in c): out[f"{st}:{b}"] = c - taken; taken |= c
    return out


def sample(s, rows, gen, fate, inp):
    root = next(r for r in ("/mnt/hot/prfba_taxfold_runs/explore_ab/multi", f"{B}/multi") if os.path.exists(f"{r}/{s}/c2b/cc1000_Q.tsv")); D = f"{root}/{s}"; seq, n = {}, None
    for l in open(f"{D}/sets/A.fa"):
        if l[0] == ">": n = l[1:].split()[0]; seq[n] = []
        else: seq[n].append(l.strip())
    seq = {k: "".join(v) for k, v in seq.items()}; L = {k: len(v) for k, v in seq.items()}; bp = lambda cs: sum(L[c] for c in cs)
    pr = f"{PROD}/{s}.combined_031"; prod = {}; acc = json.load(open(f"{pr}/refine_state.json"))["accepted"]; qt = {k: {r["mag"]: r for r in tsv(f"{pr}/iter{k}/qc/qc.tsv")} for k in set(acc.values())}
    for r in tsv(f"{pr}/final/refine_summary.tsv"):       # scores of the accepted iteration: refine_summary's *_final completeness stays with iteration 0's CheckM2 model
        z = qt[acc[r["mag"]]][r["mag"]]; q = (float(z["checkm2_completeness"]), float(z["checkm2_contamination"]), yes(z["gunc_pass"])); prod[r["mag"]] = (fasta_ids(f"{pr}/final/bins/{r['mag']}.fa"), q, yes(r["keep_final"]), yes(r["keep_0"]))
        assert passes(q) == yes(r["keep_final"]), r["mag"]
    K = {m: v for m, v in prod.items() if v[2]}; used = frozenset(c for v in K.values() for c in v[0])
    store = {}; gs = {r["genome"]: yes(r["pass.GUNC"]) for r in tsv(f"{P}/{s}/score/gunc/all.tsv")} if os.path.exists(f"{P}/{s}/score/gunc/all.tsv") else {}
    for r in tsv(f"{P}/{s}/score/checkm2/all.tsv"): store[r["Name"]] = (float(r["Completeness"]), float(r["Contamination"]), gs.get(r["Name"]))
    # candidates: which run holds which set (a run can be reused by a later arm), and that the runs hold exactly the serious bins
    runs, R = {}, {}
    for a in ("F1", "R1", "R2d", "R2c", "F0"):
        f = f"{P}/{s}/arm/{a}/candidates.tsv"; t = tsv(f) if os.path.exists(f) and os.path.getsize(f) > 5 else []; R[a] = {}
        for st, rn in sorted({(r["set"], r["run"]) for r in t}):
            runs[rn] = runs.get(rn) or read_run(s, rn)
            for b, v in runs[rn].items(): R[a][(st, b)] = v
    arms = {"R0": {m: (v[0], v[1], "R0") for m, v in K.items()}}
    def build(name, picks, known, base):
        out = dict(base)
        for b, c in picks.items():
            q = known.get(c) or store.get(key(c)); assert q, (s, name, b, "no score")
            if passes(q): out[f"+{name}:{b}"] = (c, q, "pick")
        arms[name] = out
    das = lambda a: sets(f"{P}/{s}/arm/{a}/{s}_DASTool_contig2bin.tsv")
    f0 = R["F0"]; p0 = das("F0_das"); assert {b: v["before"][0] for (_, b), v in f0.items()} == p0
    build("F0_pre", p0, {v["before"][0]: v["before"][1] for v in f0.values()}, arms["R0"]); build("F0", {b: v["after"][0] for (_, b), v in f0.items()}, {v["after"][0]: v["after"][1] for v in f0.values()}, arms["R0"])
    def choose(a, when, dn, cn, bd, bc):
        ok = {k: v[when] for k, v in R[a].items() if passes(v[when][1])}; known = {c: q for c, q in ok.values()}
        if dn:
            pool = {}; [pool.setdefault(st, {}).__setitem__(b, c) for (st, b), (c, _) in ok.items()]; fed = {os.path.basename(f)[:-4]: sets(f) for f in glob.glob(f"{P}/{s}/arm/{dn[1]}/in/*.tsv")}
            assert fed == pool, (s, dn, "DAS Tool was not fed exactly the passing bins"); build(dn[0], das(dn[1]), known, bd)
        if cn: build(cn, direct(ok, L), known, bc)
    choose("F1", "after", ("F1_das", "F1_das"), "F1_cg", arms["R0"], arms["R0"]); choose("F1", "before", ("F1n_das", "F1n_das"), "F1n_cg", arms["R0"], arms["R0"])
    choose("R1", "after", ("R1_das", "R1_das"), "R1_cg", {}, {}); choose("R1", "before", ("R1n_das", "R1n_das"), "R1n_cg", {}, {})
    choose("R2d", "after", ("R2_das", "R2d_das"), None, arms["R1_das"], None); choose("R2c", "after", None, "R2_cg", None, arms["R1_cg"])
    for a, ss, minus in (("F1", QS + PS, used), ("R1", PS, frozenset()), ("R2d", QS, frozenset(c for v in arms["R1_das"].values() for c in v[0])), ("R2c", QS, frozenset(c for v in arms["R1_cg"].values() for c in v[0]))):
        want, uns = set(), 0
        for st in ss:
            for b, c in sets(f"{D}/c2b/{st}.tsv").items():
                c = c - minus
                if bp(c) < 250_000: continue
                q = store.get(key(c)); uns += q is None
                if q and q[0] >= 50 and q[1] < 50: want.add((st, b, c))
        have = {(st, b, v["before"][0]) for (st, b), v in R[a].items()}; v = R[a].values(); b4, af = [passes(z["before"][1]) for z in v], [passes(z["after"][1]) for z in v]
        inp.append(dict(sample=s, arm=a, candidates=len(have), equals_serious_raw_bins=have == want, raw_bins_not_scored=uns, pass_before=sum(b4), pass_after=sum(af), fail_to_pass=sum(y and not x for x, y in zip(b4, af)), pass_to_fail=sum(x and not y for x, y in zip(b4, af))))
    # skani over every genome of every arm and all production MAGs, written here from the assembly
    os.makedirs(f"{V}/fa/{s}", exist_ok=True); G = {key(v[0]): v[0] for d in arms.values() for v in d.values()}; G.update({key(v[0]): v[0] for v in prod.values()})
    for h, c in G.items():
        if not os.path.exists(f"{V}/fa/{s}/{h}.fa"):
            with open(f"{V}/fa/{s}/{h}.fa", "w") as o: o.writelines(f">{x}\n{seq[x]}\n" for x in seq if x in c)
    sk = f"{V}/skani_{s}.tsv"
    with open(f"{V}/{s}.list", "w") as o: o.writelines(f"{V}/fa/{s}/{h}.fa\n" for h in sorted(G))
    subprocess.run([SK, "dist", "--ql", f"{V}/{s}.list", "--rl", f"{V}/{s}.list", "-t", "6", "--min-af", "3", "-o", sk], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    same, loose = defaultdict(set), defaultdict(dict)
    for r in tsv(sk):
        a, b = (os.path.basename(r[k])[:-3] for k in ("Ref_file", "Query_file")); af = max(float(r["Align_fraction_ref"]), float(r["Align_fraction_query"]))
        if a != b and float(r["ANI"]) >= 95: loose[a][b] = loose[b][a] = max(af, loose[a].get(b, 0))
        if a != b and float(r["ANI"]) >= 95 and af >= 50: same[a].add(b); same[b].add(a)
    hk, hf = {key(v[0]) for v in K.values()}, {key(v[0]) for v in prod.values() if not v[2]}
    for a, d in arms.items():
        hs = {b: key(v[0]) for b, v in d.items()}; assert sum(len(v[0]) for v in d.values()) == len({c for v in d.values() for c in v[0]}), (s, a, "contig used twice")
        nodes, comp = set(hs.values()), 0
        while nodes:
            comp += 1; stack = [nodes.pop()]
            while stack: x = same[stack.pop()] & nodes; nodes -= x; stack += x
        new = res = 0
        for b, (c, q, src) in d.items():
            h = hs[b]; old = h in hk or bool(same[h] & hk); r = not old and (bool(same[h] & hf) or any(bp(c & v[0]) >= .5 * bp(v[0]) for v in prod.values() if not v[2])); new += not old and not r; res += r
            partner = max(((loose[h].get(o, 0), o) for o in hs.values() if o != h), default=(0, "")); kl = max((bp(c & v[0]) / bp(c) for v in K.values()), default=0)
            gen.append(dict(sample=s, arm=a, bin=b, hash=h, bp=bp(c), comp=q[0], cont=q[1], cls="existing" if old else "rescued" if r else "new", share_in_kept_mags=round(kl, 3), best_af_same_ani95_in_arm=partner[0]))
        lost = []; un = 0
        for m, v in K.items():
            sh = {b: bp(v[0] & x[0]) / bp(v[0]) for b, x in d.items()}; b = max(sh, key=sh.get) if sh else None; h = key(v[0]); j = bp(v[0] & d[b][0]) / bp(v[0] | d[b][0]) if b else 0
            if b and sh[b] >= .5: un += j >= .95; f = "held"
            else: lost.append(m); f = "lost"
            fate.append(dict(sample=s, arm=a, mag=m, kept_from_start=bool(v[3]), bp=bp(v[0]), comp=v[1][0], cont=v[1][1], fate=f, best_share=round(sh[b], 3) if b else 0, total_share=round(sum(sh.values()), 3), jaccard=round(j, 3), same_species_in_arm=h in hs.values() or bool(same[h] & set(hs.values())), d_comp=round(d[b][1][0] - v[1][0], 2) if f == "held" else "", d_cont=round(d[b][1][1] - v[1][1], 2) if f == "held" else ""))
        q = [v[1] for v in d.values()]
        rows.append(dict(sample=s, arm=a, kept=len(d), species=comp, gained_new=new, gained_rescued=res, lost=len(lost), lost_from_start=sum(bool(K[m][3]) for m in lost), unchanged=un, hq=sum(x[0] >= 90 and x[1] < 5 for x in q), mbp=round(sum(bp(v[0]) for v in d.values()) / 1e6, 2)))
    print(s, len(G), "genomes compared", flush=True)


def write(n, rows):
    with open(f"{V}/{n}.tsv", "w", newline="") as o: w = csv.DictWriter(o, rows[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(rows)


rows, gen, fate, inp = [], [], [], []
for s in sys.argv[1:] or ALL: sample(s, rows, gen, fate, inp)
want = {(r["arm"], r["scope"]): r for r in tsv(f"{RES}/pilot_summary.tsv")}; diff = []
for r in rows:
    w = want[(r["arm"], r["sample"])]
    for mine, theirs in dict(kept="kept", species="species", gained_new="genomes_new", gained_rescued="genomes_rescued", lost="lost", lost_from_start="lost_from_start", unchanged="unchanged", hq="hq", mbp="mbp").items():
        if abs(float(r[mine]) - float(w[theirs])) > .011: diff.append(dict(sample=r["sample"], arm=r["arm"], quantity=mine, recount=r[mine], pilot=w[theirs]))
for n, t in dict(arms=rows, genomes=gen, fates=fate, inputs=inp).items(): write(n, t)
write("diff", diff or [dict(sample="", arm="", quantity="none", recount="", pilot="")]); print("rows compared", len(rows), "values that differ", len(diff)); [print(d) for d in diff[:40]]
