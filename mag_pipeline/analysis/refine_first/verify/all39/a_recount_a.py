#!/usr/bin/env python
"""Independent recount (a) of arms R0 and F1_das for the 29 samples of the refine-first run. Shares no code with rf_*.py, rf39_*.py or refine_first.py.

usage: recount_a.py [--samples S1,S2] [--threads 6]      -> tables next to this script

Raw sources
  assembly        rollout{,_poplar}/<S>/asm/contigs.fa (contig names, lengths, sequences)
  production      runs/salterns_all/<S>.combined_031: final/bins/*.fa, final/refine_summary.tsv (keep flags, status), refine_state.json (accepted
                  iteration), and that iteration's own CheckM2 quality_report.tsv and GUNC maxCSS table
  raw bins        multi/<S>/c2b/*.tsv; the second-round sets are checked against the binners' own output, production's against prep_info's sha256
  raw-bin scores  out/<S>/score/{checkm2,gunc}/all.tsv (the tools' rows, one per contig set)
  refinement      out/<S>/run/F1.<set>: refine_state.json, final/bins/*.fa, final/removed_contigs.tsv, final/trajectory.tsv, iter<k>/qc/qc.tsv
                  (the tools' own tables of these runs were deleted by the run's clean step)
  picks           out/<S>/arm/F1_das/<S>_DASTool_contig2bin.tsv and DAS Tool's inputs in/*.tsv
kept.json, picks.tsv, candidates.tsv and eval/ are read only for the comparison at the end.

Rules as the run's code states them
  serious: contigs of kept MAGs removed, >= 250 kb, completeness >= 50, contamination < 50; keep: >= 50, < 10, GUNC pass; high quality: >= 90, < 5
  same species: skani ANI >= 95 and aligned fraction >= 50 on either side; species: greedy, kept MAGs first, then completeness - 5 x contamination
  existing: same species as a kept MAG; rescued: else same species as a failed MAG or holds >= 50% of its bp; new: else
Species are also counted as connected components (cc), a second definition that needs no order."""
import argparse, csv, glob, hashlib, json, math, os, re, statistics as st, subprocess, sys, time
from collections import Counter, defaultdict

H = os.path.expanduser("~"); B = f"{H}/magp_refine_first"; OUT = f"{B}/all39/out"; M = f"{B}/multi"
PROD = f"{H}/Documents/prFBA/mag_pipeline/runs/salterns_all"; ROLL = f"{H}/Documents/salterns_rollout_local"
SK = f"{H}/Documents/prFBA/bin/skani"; ME = os.path.dirname(os.path.abspath(__file__))
SETS = ["mb1500_Q", "mx1000_Q", "cc1000_Q", "mb2500_prod", "mx1000_prod", "cc2500_prod"]
csv.field_size_limit(1 << 30)


def rows(p):
    if not os.path.exists(p) or os.path.getsize(p) < 5: return []
    with open(p, newline="") as f: return list(csv.DictReader(f, delimiter="\t"))


def fasta(p, seq=False):
    """{name or name after the last '|': sequence} (sequence upper case)."""
    d, n = {}, None
    with open(p) as f:
        for l in f:
            if l[0] == ">":
                n = l[1:].split()[0].split("|")[-1]; assert n not in d, (p, n); d[n] = []
            else: d[n].append(l.strip())
    return {k: "".join(v).upper() for k, v in d.items()}


def groups(p, a=0, b=1):
    d = defaultdict(set); seen = {}
    if os.path.exists(p):
        with open(p) as f:
            for l in f:
                x = l.rstrip("\n").split("\t"); assert seen.setdefault(x[a], x[b]) == x[b], (p, x[a]); d[x[b]].add(x[a])
    return {k: frozenset(v) for k, v in d.items()}


def cid(cs): return hashlib.sha1("\n".join(sorted(cs)).encode()).hexdigest()[:16]
def tf(v): return {"true": True, "1": True, "1.0": True, "false": False, "0": False, "0.0": False}.get(str(v).strip().lower())
def num(v): return float(v) if str(v).strip() not in ("", "nan", "None") else math.nan
def keep(q): return q[0] >= 50 and q[1] < 10 and q[2] is True
def hq(q): return q[0] >= 90 and q[1] < 5
def frac(a, b): return a / b if b else 0.0


def cm2_row(r):
    """(completeness by the model CheckM2 chose, contamination). `predict` writes one Completeness column, `--allmodels` two."""
    if "Completeness" in r: return float(r["Completeness"]), float(r["Contamination"])
    return float(r["Completeness_Specific" if "Specific" in r["Completeness_Model_Used"] else "Completeness_General"]), float(r["Contamination"])


class Checks:
    def __init__(s, sample): s.s, s.r = sample, []
    def add(s, name, ok, n, note=""): s.r.append(dict(sample=s.s, check=name, ok=ok, of=n, equal=ok == n, note=note))


def recount(S, th):
    ck = Checks(S); info = json.load(open(f"{M}/{S}/prep_info.json")); O = f"{OUT}/{S}"; P = f"{PROD}/{S}.combined_031"
    asm = next(p for p in (f"{ROLL}/rollout/{S}/asm/contigs.fa", f"{ROLL}/rollout_poplar/{S}/asm/contigs.fa") if os.path.exists(p) and p.startswith(info["roll"] + "/"))
    seq = fasta(asm); L = {c: len(q) for c, q in seq.items()}; pos = {c: i for i, c in enumerate(seq)}; bp = lambda cs: sum(L[c] for c in cs)
    A = fasta(f"{M}/{S}/sets/A.fa"); ck.add("contigs of sets/A.fa equal to the assembly's, sequence by sequence", sum(seq.get(c) == q for c, q in A.items()), len(A)); del A

    # ---------------- production
    acc = json.load(open(f"{P}/refine_state.json"))["accepted"]; raw = {}
    def tool(k):
        if k not in raw:
            g = rows(glob.glob(f"{P}/iter{k}/qc/gunc/GUNC*maxCSS_level.tsv")[0]); c = rows(f"{P}/iter{k}/qc/checkm2/out/quality_report.tsv")
            raw[k] = ({r["Name"]: cm2_row(r) for r in c}, {r["genome"]: (tf(r["pass.GUNC"]), num(r["clade_separation_score"])) for r in g})
        return raw[k]
    prod, seq_ok, seq_n, it_ok, keep_ok, hq_ok, k0_ok = {}, 0, 0, 0, 0, 0, 0; rs = rows(f"{P}/final/refine_summary.tsv")
    files = {os.path.basename(f)[:-3] for f in glob.glob(f"{P}/final/bins/*.fa")}; ck.add("production: MAGs in refine_summary = FASTA files in final/bins", len(files & {r["mag"] for r in rs}), len(files | {r["mag"] for r in rs}))
    for r in rs:
        m = r["mag"]; f = fasta(f"{P}/final/bins/{m}.fa"); k = acc[m]; c, g = tool(k); c0, g0 = tool(0); q, q0 = c[m] + g.get(m, (None, math.nan)), c0[m] + g0.get(m, (None, math.nan))
        seq_n += len(f); seq_ok += sum(seq.get(x) == y for x, y in f.items()); it_ok += frozenset(fasta(f"{P}/iter{k}/bins/{m}.fa")) == frozenset(f)
        kf = tf(r["keep_final"]); keep_ok += keep(q) == kf; hq_ok += (keep(q) and hq(q)) == tf(r["hq_final"]); k0_ok += keep(q0) == tf(r["keep_0"])
        prod[m] = dict(c=frozenset(f), q=q, keep=kf, keep0=tf(r["keep_0"]))
    n = len(prod); ck.add("production: contig sequences in final/bins equal to the assembly's", seq_ok, seq_n); ck.add("production: final/bins = bins of the accepted iteration", it_ok, n)
    ck.add("production: keep_final = keep rule on the raw CheckM2 and GUNC tables", keep_ok, n); ck.add("production: hq_final = rule on the raw tables", hq_ok, n); ck.add("production: keep_0 = keep rule on the raw tables of iteration 0", k0_ok, n)
    K = {m: v for m, v in prod.items() if v["keep"]}; X = {m: v for m, v in prod.items() if not v["keep"]}; used = frozenset(c for v in K.values() for c in v["c"])
    ck.add("production: no contig in two MAGs (contigs, distinct contigs)", len({c for v in prod.values() for c in v["c"]}), sum(len(v["c"]) for v in prod.values()))

    # ---------------- raw bins
    rb = {z: groups(f"{M}/{S}/c2b/{z}.tsv") for z in SETS}
    mb = {f"mb1500_Q.{os.path.basename(f)}": frozenset(open(f).read().split()) for f in glob.glob(f"{M}/{S}/mb/out_Q_1500/bin.*") if re.search(r"bin\.\d+$", f)}; mb = {k: v for k, v in mb.items() if v}
    ck.add("raw bins: mb1500_Q = MetaBAT2's label files", sum(mb.get(b) == c for b, c in rb["mb1500_Q"].items()), len(set(mb) | set(rb["mb1500_Q"])))
    cc = defaultdict(set)
    for i, l in enumerate(open(f"{M}/{S}/cc/out_Q_1000/clustering_merged.csv")):
        if i: c, b = l.rstrip("\n").split(","); cc[f"cc1000_Q.cc.{b}"].add(c)
    ck.add("raw bins: cc1000_Q = CONCOCT's merged clustering", sum(frozenset(cc.get(b, ())) == c for b, c in rb["cc1000_Q"].items()), len(set(cc) | set(rb["cc1000_Q"])))
    mx = {b.replace("maxbin2.", "mx1000_Q."): c for b, c in groups(f"{M}/{S}/mx/out_Q_1000/c2b.tsv").items()}
    ck.add("raw bins: mx1000_Q = MaxBin2's bins", sum(mx.get(b) == c for b, c in rb["mx1000_Q"].items()), len(set(mx) | set(rb["mx1000_Q"])))
    ok = 0
    for z in SETS[3:]:
        h = hashlib.sha256(open(f"{M}/{S}/c2b/{z}.tsv", "rb").read()).hexdigest(); src, want = info["sources"][f"c2b/{z}.tsv"]; ok += h == want and (not os.path.exists(src) or hashlib.sha256(open(src, "rb").read()).hexdigest() == h)
    ck.add("raw bins: production's three sets = the rollout's contig2bin files (sha256; file itself where still on disk)", ok, 3)
    ck.add("raw bins: second-round sets without contigs of kept MAGs", sum(not (c & used) for z in SETS[:3] for c in rb[z].values()), sum(len(rb[z]) for z in SETS[:3]))

    # ---------------- serious candidates from the raw bins
    store = {}; sg = {r["genome"]: (tf(r["pass.GUNC"]), num(r["clade_separation_score"])) for r in rows(f"{O}/score/gunc/all.tsv")}
    for r in rows(f"{O}/score/checkm2/all.tsv"): store[r["Name"]] = cm2_row(r) + sg.get(r["Name"], (None, math.nan))
    want, big, unscored = {}, 0, 0
    for z in SETS:
        for b, c in rb[z].items():
            c = c - used
            if not c or bp(c) < 250_000: continue
            big += 1; q = store.get(cid(c)); unscored += q is None
            if q and q[0] >= 50 and q[1] < 50: want[z, b] = c
    ck.add("candidates: raw bins >= 250 kb with a CheckM2 score", big - unscored, big)

    # ---------------- refinement runs
    psettings = json.load(open(f"{P}/refine_state.json")); pcode = {k: v["sha256"] for k, v in psettings["code"]["files"].items()}
    cand, n_same0, n_sub, n_rem, n_seq, n_seq_ok, k0same, k0n, acc_ok, kf_ok, traj_ok, code_ok, nr, later, gs, gsn = {}, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0; diff0 = []
    for z in SETS:
        d = f"{O}/run/F1.{z}"
        if not any(k[0] == z for k in want): continue
        assert os.path.isdir(d), d
        s = json.load(open(f"{d}/refine_state.json")); nr += 1; code_ok += {k: v["sha256"] for k, v in s["code"]["files"].items()} == pcode and s["settings"] == psettings["settings"]
        qc = {int(re.search(r"iter(\d+)", f)[1]): {r["mag"]: r for r in rows(f)} for f in glob.glob(f"{d}/iter*/qc/qc.tsv")}; tr = defaultdict(list); rem = defaultdict(set)
        for r in rows(f"{d}/final/trajectory.tsv"): tr[r["mag"]].append(r)
        for r in rows(f"{d}/final/removed_contigs.tsv"): rem[r["mag"]].add(r["contig"].split("|")[-1])
        sm = {r["mag"]: r for r in rows(f"{d}/final/refine_summary.tsv")}; have = {m.split("__", 1)[1] for m in s["accepted"] if "__ctx." not in m}
        assert have == {b for y, b in want if y == z}, (S, z, "other candidates than the serious raw bins", have ^ {b for y, b in want if y == z})
        for b in have:
            m = f"{S}__{b}"; k = s["accepted"][m]; f = fasta(f"{d}/final/bins/{m}.fa"); c0, c1 = want[z, b], frozenset(f); n_seq += len(f); n_seq_ok += sum(seq.get(x) == y for x, y in f.items())
            gq = lambda i: (float(qc[i][m]["checkm2_completeness"]), float(qc[i][m]["checkm2_contamination"]), tf(qc[i][m]["gunc_pass"]), num(qc[i][m]["gunc_css"])); q0, q1 = gq(0), gq(k)
            z0 = qc[0][m]; n_same0 += int(z0["n_contigs"]) == len(c0) and int(z0["bp"]) == bp(c0); n_sub += c1 <= c0; n_rem += c0 - rem[m] == c1 and rem[m] <= c0
            t = [int(r["iteration"]) for r in tr[m] if r["accepted"] == "1"]; acc_ok += max(t) == k; last = next(r for r in tr[m] if int(r["iteration"]) == k)
            traj_ok += (float(last["checkm2_completeness"]), float(last["checkm2_contamination"]), tf(last["gunc_pass"])) == q1[:3] and int(last["n_contigs"]) == len(c1) and int(last["bp"]) == bp(c1)
            kf_ok += keep(q1) == tf(sm[m]["keep_final"]) and keep(q0) == tf(sm[m]["keep_0"]); r0 = store[cid(c0)]; k0n += 1; k0same += r0[:2] == q0[:2]; later += k > 0
            if r0[2] is not None: gsn += 1; gs += r0[2] == q0[2] and (r0[3] == q0[3] or abs(r0[3] - q0[3]) < .011)
            if r0[:2] != q0[:2] or r0[2] != q0[2]: diff0.append(f"{b}: store {r0} run {q0}")
            cand[z, b] = dict(c0=c0, c1=c1, q0=q0, q1=q1, k=k, ref=bool(tr[m][0]["ref"].strip()), status=sm[m]["status"], rounds=int(sm[m]["iterations"]), proposals=max(int(r["iteration"]) for r in tr[m]))
    n = len(cand); assert set(cand) == set(want)
    for a, v, w in (("size of iteration 0 = the raw bin without kept contigs", n_same0, n), ("refined bin is part of the raw bin", n_sub, n), ("raw bin minus removed_contigs.tsv = final bin", n_rem, n), ("sequences in final/bins equal to the assembly's", n_seq_ok, n_seq), ("last accepted row of trajectory.tsv = accepted iteration", acc_ok, n), ("scores, contigs and bp of qc.tsv = trajectory.tsv", traj_ok, n), ("keep_0 and keep_final = keep rule", kf_ok, n), ("code and settings equal to production's (runs)", code_ok, nr)): ck.add("refinement: " + a, v, w)
    ck.add("refinement: CheckM2 of iteration 0 = the score store (same contigs, separate run)", k0same, k0n, "; ".join(diff0[:6])); ck.add("refinement: GUNC of iteration 0 = the score store", gs, gsn)

    # ---------------- DAS Tool
    ok = {k: v for k, v in cand.items() if keep(v["q1"])}; fed = {(os.path.basename(f)[:-4], b): c for f in glob.glob(f"{O}/arm/F1_das/in/*.tsv") for b, c in groups(f).items()}
    ck.add("DAS Tool: its inputs = the passing refined bins", sum(fed.get(k) == v["c1"] for k, v in ok.items()), len(set(fed) | set(ok)))
    f = f"{O}/arm/F1_das/{S}_DASTool_contig2bin.tsv"; picks = groups(f); assert picks or not ok or "No bins with bin-score" in open(f"{O}/arm/F1_das/dastool.stdout").read(), (S, "no picks")
    known = {v["c1"]: v["q1"] for v in ok.values()}; arm, pk, untr, trim, sub = {m: dict(c=v["c"], q=v["q"], src="production") for m, v in K.items()}, [], 0, 0, 0
    for b, c in picks.items():
        q = known.get(c); t = q is None; own = next((v for (z, x), v in ok.items() if x == re.sub(r"_sub$", "", b)), None)
        if t: q = store.get(cid(c)); trim += 1
        else: untr += 1
        assert q, (S, b, "no score"); sub += own is not None and c <= own["c1"] and (t or c == own["c1"])
        pk.append(dict(sample=S, arm="F1_das", bin=b, hash=cid(c), n_contigs=len(c), bp=bp(c), comp=q[0], cont=q[1], gunc=q[2], css=q[3], trimmed=t, keep=keep(q), accepted_iteration="" if t or own is None else own["k"]))
        if keep(q): assert b not in arm; arm[b] = dict(c=c, q=q, src="second round")
    ck.add("DAS Tool: every pick is its candidate or a part of it", sub, len(picks)); arms = {"R0": {m: dict(c=v["c"], q=v["q"], src="production") for m, v in K.items()}, "F1_das": arm}
    ck.add("arm F1_das: contigs used once", len({c for v in arm.values() for c in v["c"]}), sum(len(v["c"]) for v in arm.values()))

    # ---------------- skani on FASTA files written here from the assembly
    G = {}; [G.setdefault(cid(v["c"]), v["c"]) for d in (*arms.values(), prod) for v in d.values()]; fd = f"{ME}/fa/{S}"; os.makedirs(fd, exist_ok=True)
    for h, c in G.items():
        with open(f"{fd}/{h}.fa", "w") as o:
            for x in sorted(c, key=pos.__getitem__): o.write(f">{x}\n{seq[x]}\n")
    lst, sk = f"{ME}/skani/{S}.list", f"{ME}/skani/{S}.tsv"; os.makedirs(f"{ME}/skani", exist_ok=True); open(lst, "w").writelines(f"{fd}/{h}.fa\n" for h in sorted(G))
    subprocess.run([SK, "dist", "--ql", lst, "--rl", lst, "-t", str(th), "--min-af", "3", "-o", sk], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    same, near = defaultdict(set), {}
    for r in rows(sk):
        a, b = (os.path.basename(r[k])[:-3] for k in ("Ref_file", "Query_file")); ani, af = float(r["ANI"]), max(float(r["Align_fraction_ref"]), float(r["Align_fraction_query"]))
        if a == b: continue
        if ani >= 95 and af >= 50: same[a].add(b); same[b].add(a)
        p = (min(a, b), max(a, b)); near[p] = max(near.get(p, (0, 0)), (ani, af))
    hK, hX = {cid(v["c"]) for v in K.values()}, {cid(v["c"]) for v in X.values()}
    Q = {cid(v["c"]): v["q"][0] - 5 * v["q"][1] for d in arms.values() for v in d.values()}; reps, sp = [], {}
    for h in sorted(Q, key=lambda h: (0 if h in hK else 1, -Q[h], h)):
        w = next((r for r in reps if r in same[h]), None)
        if w is None and h not in hK and same[h] & hK: w = sorted(same[h] & hK)[0]
        if w is None: reps.append(h); sp[h] = len(reps)
        else: sp[h] = sp[w]
    def comps(hs):
        left, k = set(hs), 0
        while left:
            k += 1; todo = [left.pop()]
            while todo: x = same[todo.pop()] & left; left -= x; todo += x
        return k

    # ---------------- tables
    genomes, fates, armrows, extra = [], [], [], []; BP = {m: bp(v["c"]) for m, v in prod.items()}; spK = {sp[h] for h in hK}
    for a, d in arms.items():
        for b, v in d.items():
            h, c, q = cid(v["c"]), v["c"], v["q"]; ho = {m: bp(c & w["c"]) / BP[m] for m, w in prod.items() if c & w["c"]}; big_ = {m: x for m, x in ho.items() if x >= .5}
            cl = "existing" if h in hK or same[h] & hK else "rescued" if same[h] & hX or any(m in X for m in big_) else "new"
            genomes.append(dict(sample=S, arm=a, bin=b, hash=h, source=v["src"], n_contigs=len(c), bp=bp(c), comp=q[0], cont=q[1], css=q[3], hq=hq(q), species=sp[h], cls=cl, holds_production=";".join(f"{m}:{x:.2f}" for m, x in big_.items())))
            if v["src"] != "production":
                bk = max((near.get((min(h, o), max(h, o)), (0, 0)) for o in hK), default=(0, 0)); bn = max(((near.get((min(h, o), max(h, o)), (0, 0))) for o in hK if near.get((min(h, o), max(h, o)), (0, 0))[0] >= 95), key=lambda t: t[1], default=("", ""))
                kept_bp = sum(bp(c & w["c"]) for w in K.values()); fx = sum(bp(c & w["c"]) for w in X.values())
                extra.append(dict(sample=S, bin=b, hash=h, cls=cl, bp=bp(c), comp=q[0], cont=q[1], css=q[3], bp_in_kept_mags=kept_bp, share_from_failed_mags=round(fx / bp(c), 3), best_ani_to_kept=bk[0], af_at_best_ani=bk[1], best_af_to_kept_at_ani95=bn[1], holds_failed=";".join(f"{m}:{x:.2f}" for m, x in big_.items()), near_limit=q[0] < 52 or q[1] > 9))
        own = {sp[cid(v["c"])] for v in d.values()}; F = []
        for m, w in K.items():
            ho = {b: bp(v["c"] & w["c"]) for b, v in d.items()}; b = max(ho, key=ho.get) if ho else None; o = dict(sample=S, arm=a, mag=m, origin="passed from the start" if w["keep0"] else "rescued by refinement", bp=BP[m], comp=w["q"][0], cont=w["q"][1], hq=keep(w["q"]) and hq(w["q"]), species=sp[cid(w["c"])], species_in_arm=sp[cid(w["c"])] in own)
            if b is None or ho[b] < .5 * BP[m]: F.append(dict(o, fate="lost", change="", best_share=round(ho[b] / BP[m], 3) if b else 0)); continue
            v = d[b]; both = [y for y, u in K.items() if y != m and bp(v["c"] & u["c"]) >= .5 * BP[y]]; j = ho[b] / bp(v["c"] | w["c"]); dc, dk = v["q"][0] - w["q"][0], v["q"][1] - w["q"][1]
            up, dn = dc >= 2 or dk <= -1, dc <= -2 or dk >= 1; ch = "mixed" if up and dn else "better" if up else "worse" if dn else "similar"
            F.append(dict(o, fate="merged" if both else "unchanged" if j >= .95 else "improved" if ch == "better" else "altered", change=ch, best_share=round(ho[b] / BP[m], 3), jaccard_bp=round(j, 3), counterpart=b, d_comp=round(dc, 2), d_cont=round(dk, 2), new_comp=v["q"][0], new_cont=v["q"][1], outside_bp=bp(v["c"] - w["c"]), merged_with=";".join(both), exact=v["c"] == w["c"]))
        fates += F; g = [x for x in genomes if x["arm"] == a]; bysp = defaultdict(set); [bysp[x["species"]].add(x["cls"]) for x in g]; cls = Counter("existing" if "existing" in v else "rescued" if "rescued" in v else "new" for v in bysp.values()); ad = [x for x in g if x["cls"] != "existing"]; lo = [x for x in F if x["fate"] == "lost"]; md = lambda k, t: st.median([x[k] for x in t]) if t else math.nan
        armrows.append(dict(sample=S, arm=a, kept=len(g), species=len(bysp), species_new=cls["new"], species_rescued=cls["rescued"], species_lost=len(spK - set(bysp)), genomes_new=sum(x["cls"] == "new" for x in g), genomes_rescued=sum(x["cls"] == "rescued" for x in g),
            unchanged=sum(x["fate"] == "unchanged" for x in F), improved=sum(x["fate"] == "improved" for x in F), altered=sum(x["fate"] == "altered" for x in F), altered_worse=sum(x["fate"] == "altered" and x["change"] == "worse" for x in F), merged=sum(x["fate"] == "merged" for x in F), lost=len(lo),
            lost_from_start=sum(x["origin"] == "passed from the start" for x in lo), lost_rescued_by_refinement=sum(x["origin"] != "passed from the start" for x in lo), lost_but_species_present=sum(x["species_in_arm"] for x in lo), hq=sum(x["hq"] for x in g), comp_median=md("comp", g), comp_mean=round(sum(x["comp"] for x in g) / len(g), 2), cont_median=md("cont", g), cont_mean=round(sum(x["cont"] for x in g) / len(g), 2),
            mbp=round(sum(x["bp"] for x in g) / 1e6, 2), gained_hq=sum(x["hq"] for x in ad), gained_comp_median=md("comp", ad), gained_cont_median=md("cont", ad), gained_mbp=round(sum(x["bp"] for x in ad) / 1e6, 2),
            species_cc=comps({x["hash"] for x in g}), added=sum(x["source"] != "production" for x in g), added_existing=sum(x["source"] != "production" and x["cls"] == "existing" for x in g), kept_mags_with_identical_contigs=sum(bool(x.get("exact")) for x in F), bp=sum(x["bp"] for x in g), added_bp=sum(x["bp"] for x in ad)))
    ref = []
    for z in sorted({k[0] for k in cand}) + (["all"] if cand else []):
        v = [x for k, x in cand.items() if z in ("all", k[0])]; b, e = [keep(x["q0"]) for x in v], [keep(x["q1"]) for x in v]
        ref.append(dict(sample=S, arm="F1", set=z, candidates=len(v), pass_before=sum(b), pass_after=sum(e), fail_to_pass=sum(y and not x for x, y in zip(b, e)), pass_to_fail=sum(x and not y for x, y in zip(b, e)), no_reference=sum(not x["ref"] for x in v), failing_without_reference=sum(not x["ref"] and not y for x, y in zip(v, b)), fail_to_pass_without_reference=sum(not w["ref"] and y and not x for w, x, y in zip(v, b, e)),
            changed=sum(x["c0"] != x["c1"] for x in v), mbp_removed=round(sum(bp(x["c0"]) - bp(x["c1"]) for x in v) / 1e6, 2), d_cont_median=round(st.median([x["q1"][1] - x["q0"][1] for x in v]), 2), rounds_max=max(x["rounds"] for x in v), max_iter=sum(x["status"] == "MAX_ITER" for x in v)))
    cands = [dict(sample=S, set=z, bin=b, hash0=cid(v["c0"]), hash=cid(v["c1"]), bp0=bp(v["c0"]), bp=bp(v["c1"]), comp0=v["q0"][0], cont0=v["q0"][1], gunc0=v["q0"][2], comp=v["q1"][0], cont=v["q1"][1], gunc=v["q1"][2], keep0=keep(v["q0"]), keep=keep(v["q1"]), accepted_iteration=v["k"], has_ref=v["ref"], status=v["status"], arm="F1", css0=v["q0"][3], css=v["q1"][3], rounds=v["proposals"], n_removed=len(v["c0"] - v["c1"]), run=f"F1.{z}") for (z, b), v in cand.items()]
    ck.add("rounds of refine_summary = highest iteration of trajectory.tsv", sum(v["rounds"] == v["proposals"] for v in cand.values()), n)
    return dict(arms=armrows, genomes=genomes, fates=fates, refinement=ref, candidates=cands, picks=pk, added=extra, checks=ck.r), same, near


# ------------------------------------------------------------------------------------------------- comparison
def equal(a, b):
    a, b = "" if a is None or (isinstance(a, float) and math.isnan(a)) else str(a), "" if b is None else str(b)
    if a == b: return True
    try: return abs(float(a) - float(b)) < 1e-6
    except ValueError: return False


def compare(S, mine):
    """Every value of eval/{arms,genomes,fates,refinement}.tsv, arm/F1/candidates.tsv and arm/F1_das/picks.tsv. Species numbers are labels: compared as a partition of the genomes, plus the label itself."""
    D, N = [], Counter(); T = dict(arms=("eval/arms.tsv", ("arm",)), genomes=("eval/genomes.tsv", ("arm", "bin")), fates=("eval/fates.tsv", ("arm", "mag")), refinement=("eval/refinement.tsv", ("arm", "set")), candidates=("arm/F1/candidates.tsv", ("set", "bin")), picks=("arm/F1_das/picks.tsv", ("bin",)))
    for t, (f, key) in T.items():
        a, b = {tuple(r[k] for k in key): r for r in mine[t]}, {tuple(r[k] for k in key): r for r in rows(f"{OUT}/{S}/{f}")}; assert len(b) == len(rows(f"{OUT}/{S}/{f}"))
        for k in sorted(set(a) ^ set(b)): D.append(dict(sample=S, table=t, key="|".join(k), column="(row)", recount="present" if k in a else "missing", run="present" if k in b else "missing"))
        for k in sorted(set(a) & set(b)):
            for c in b[k]:
                if c == "sample": continue
                if c not in a[k]:
                    if t in ("candidates", "picks"): N["not_recomputed:" + t + "." + c] += 1; continue
                    D.append(dict(sample=S, table=t, key="|".join(k), column=c, recount="(not recomputed)", run=b[k][c])); continue
                N[t] += 1; x, y = a[k][c], b[k][c]
                same = sorted(x.split(";")) == sorted(y.split(";")) if c in ("holds_production", "merged_with") else equal(x, y)
                if not same: D.append(dict(sample=S, table=t, key="|".join(k), column=c, recount=x, run=y))
        if t == "genomes":
            p, q = defaultdict(set), defaultdict(set); [p[r["species"]].add(k) for k, r in a.items()]; [q[r["species"]].add(k) for k, r in b.items()]; N["species partition"] += 1
            if sorted(map(sorted, p.values())) != sorted(map(sorted, q.values())): D.append(dict(sample=S, table="genomes", key="", column="species partition", recount=len(p), run=len(q)))
    return D, N


def write(name, rs, cols=None):
    if not rs and not cols: return
    c = cols or list(dict.fromkeys(k for r in rs for k in r))
    with open(f"{ME}/{name}.tsv", "w", newline="") as o: w = csv.DictWriter(o, c, delimiter="\t", restval="", lineterminator="\n"); w.writeheader(); w.writerows(rs)


def main():
    p = argparse.ArgumentParser(); p.add_argument("--samples", default=""); p.add_argument("--threads", type=int, default=6); a = p.parse_args()
    allS = sorted(d for d in os.listdir(OUT) if os.path.exists(f"{OUT}/{d}/eval/summary.json")); S = a.samples.split(",") if a.samples else allS; R, D, N = defaultdict(list), [], Counter(); t0 = time.time()
    for s in S:
        m, _, _ = recount(s, a.threads); d, n = compare(s, m); D += d; N += n
        for k, v in m.items(): R[k] += v
        f = m["arms"][1]; print(f"{s}: kept {m['arms'][0]['kept']} -> {f['kept']}, new {f['genomes_new']}, rescued {f['genomes_rescued']}, high quality +{f['gained_hq']}, differing values {len(d)}, checks not fully equal {sum(not c['equal'] for c in m['checks'])}", flush=True)
    for k, v in R.items(): write(k, v)
    write("diff", D, ["sample", "table", "key", "column", "recount", "run"]); tot = {}
    for arm in ("R0", "F1_das"): t = [r for r in R["arms"] if r["arm"] == arm]; tot[arm] = {k: round(sum(r[k] for r in t), 2) for k in t[0] if k not in ("sample", "arm") and not k.endswith(("_median", "_mean"))}
    x = [r for r in R["refinement"] if r["set"] == "all"]; tot["refinement"] = {k: round(sum(r[k] for r in x), 2) for k in x[0] if isinstance(x[0][k], (int, float)) and k not in ("d_cont_median", "rounds_max")}
    json.dump(dict(written=time.strftime("%F %T %Z"), samples=S, values_compared={k: v for k, v in N.items() if not k.startswith("not_rec")}, not_recomputed=sorted(k for k in N if k.startswith("not_rec")), values_differing=len(D), totals=tot, seconds=round(time.time() - t0)), open(f"{ME}/summary.json", "w"), indent=1)
    print(json.dumps(tot, indent=1)); print("values compared", dict(N)); print("differing", len(D)); [print(d) for d in D[:40]]


if __name__ == "__main__": main()
