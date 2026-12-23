"""Evaluation of the refine-first arms of one sample against R0 (production's kept MAGs). Called by refine_first.py eval / collect.

Same species: skani ANI >= 95 and aligned fraction >= 50 on either side. Species are clustered greedily over the passing genomes of all
arms: production's kept MAGs first, then the rest by completeness - 5 x contamination; each genome joins the first representative it
matches directly (or takes the species of a kept MAG it matches), else it represents a new species. Failed MAGs take no part: a chimeric one would chain two species together. A genome is
  existing  the same species as a kept production MAG;
  rescued   else, the same species as a failed production MAG, or holding >= 50% of one's bp;
  new       else.
Fate of each kept production MAG in an arm (bp of shared contigs; the counterpart is the kept genome holding most of it):
  lost       no kept genome holds >= 50% of it (species_in_arm says whether another genome of its species is there);
  merged     its counterpart holds >= 50% of a second kept production MAG;
  unchanged  shared bp / union bp >= 0.95;
  improved   completeness >= 2 points higher or contamination >= 1 point lower, and neither worse by as much (the QC gate's limits);
  altered    anything else (change = worse, mixed or similar).
High quality: completeness >= 90, contamination < 5 (and the keep rule)."""
import subprocess
import numpy as np
from rf_common import *
ARMS = ["R0", "F0_pre", "F0", "F1n_das", "F1n_cg", "F1_das", "F1_cg", "R1n_das", "R1n_cg", "R1_das", "R1_cg", "R2_das", "R2_cg"]


def skani_same(files, base, log_to, th, step):
    """{name: the names of the same species} among {fasta path: name}; writes <base>.list and <base>.tsv."""
    with open(f"{base}.list", "w") as fh: fh.write("".join(p + "\n" for p in files))
    if timed(*step, [SKANI, "dist", "--ql", f"{base}.list", "--rl", f"{base}.list", "-t", str(th), "-o", f"{base}.tsv"], logf=log_to, threads=th, heavy=False): raise RuntimeError("skani failed")
    k = pd.read_csv(f"{base}.tsv", sep="\t"); k["q"], k["r"] = k.Query_file.map(files), k.Ref_file.map(files); same = {}
    for u, v in zip(*(k.loc[(k.q != k.r) & (k.ANI >= 95) & (k[["Align_fraction_ref", "Align_fraction_query"]].max(axis=1) >= 50), c] for c in ("q", "r"))): same.setdefault(u, set()).add(v); same.setdefault(v, set()).add(u)
    return same


def species(Q, kept, same):
    """{genome: species number}: greedy clusters over {genome: completeness - 5 x contamination}, kept production MAGs first."""
    reps, sp = [], {}
    for h in sorted(Q, key=lambda h: (h not in kept, -Q[h], h)):
        w = next((c for c in reps if c in same.get(h, ())), None)
        if w is None and h not in kept: w = next(iter(sorted(same.get(h, set()) & kept)), None)     # matches a kept MAG that is not a representative
        if w is None: reps.append(h); sp[h] = len(reps)
        else: sp[h] = sp[w]
    return sp


def skani_all(x, fas, th):
    """{hash: the hashes of the same species} among {hash: contigs}."""
    d = f"{x.O}/eval/fa"; os.makedirs(d, exist_ok=True); names = {}
    for h, c in fas.items():
        names[f"{d}/{h}.fa"] = h
        if not os.path.exists(f"{d}/{h}.fa"): write_fa(f"{d}/{h}.fa", x.seqs(c))
    return skani_same(names, f"{x.O}/eval/skani", f"{x.O}/logs/skani.log", th, (x.s, "eval", f"skani:{len(names)}"))


def change(dc, dk):
    up, down = dc >= 2 or dk <= -1, dc <= -2 or dk >= 1
    return "mixed" if up and down else "better" if up else "worse" if down else "similar"


def evaluate(x, a):
    from refine_first import load_arm
    p = x.prod(); arms = {m: v for m in ARMS if (v := load_arm(x, m)) is not None}; R0 = {m: r for m, r in p.items() if r["keep"]}; failed = {m: r for m, r in p.items() if not r["keep"]}
    assert {m: r["contigs"] for m, r in arms["R0"].items()} == {m: r["contigs"] for m, r in R0.items()}, "R0 is not production"
    H = {m: bhash(r["contigs"]) for m, r in p.items()}; fas = {H[m]: r["contigs"] for m, r in p.items()}
    for d in arms.values(): fas.update({bhash(r["contigs"]): r["contigs"] for r in d.values()})
    same = skani_all(x, fas, a.threads)
    hK, hF = {H[m] for m in R0}, {H[m] for m in failed}; Q = {bhash(r["contigs"]): r["comp"] - 5 * r["cont"] for d in arms.values() for r in d.values()}; sp = species(Q, hK, same)
    spK = {sp[h] for h in hK}; BP = {m: x.bp(r["contigs"]) for m, r in p.items()}; g_rows, f_rows, a_rows = [], [], []
    for arm, d in arms.items():
        for b, r in d.items():
            ho = {m: x.bp(r["contigs"] & q["contigs"]) / BP[m] for m, q in p.items() if r["contigs"] & q["contigs"]}; big = [m for m, v in ho.items() if v >= .5]; h = bhash(r["contigs"]); s = sp[h]
            cls = "existing" if h in hK or same.get(h, set()) & hK else "rescued" if same.get(h, set()) & hF or any(m in failed for m in big) else "new"
            g_rows.append(dict(sample=x.s, arm=arm, bin=b, hash=h, source=r["source"], n_contigs=len(r["contigs"]), bp=x.bp(r["contigs"]), comp=r["comp"], cont=r["cont"], css=r["css"], hq=r["comp"] >= 90 and r["cont"] < 5, species=s, cls=cls, holds_production=";".join(f"{m}:{ho[m]:.2f}" for m in big)))
        cand = {}     # refined candidates of the arm, to say at which step a MAG was lost
        for y in {"R1": ["R1"], "R2": ["R1", f"R2{arm[-3:][0] if arm.endswith('das') else 'c'}"]}.get(arm[:2], []):
            f = f"{x.O}/arm/{y}/candidates.tsv"
            for z in pd.read_csv(f, sep="\t").itertuples() if os.path.exists(f) and os.path.getsize(f) > 5 else []: cand[(y, z.set, z.bin)] = z
        own = {sp[bhash(r["contigs"])] for r in d.values()}
        for m, q in R0.items():
            ho = {b: x.bp(r["contigs"] & q["contigs"]) for b, r in d.items()}; b = max(ho, key=ho.get) if ho else None; o = dict(sample=x.s, arm=arm, mag=m, origin="passed from the start" if q["keep0"] else "rescued by refinement", bp=BP[m], comp=q["comp"], cont=q["cont"], hq=q["hq"], species=sp[H[m]], species_in_arm=sp[H[m]] in own)
            if b is None or ho[b] < .5 * BP[m]: f_rows.append(dict(o, fate="lost", change="", best_share=round(ho[b] / BP[m], 3) if b else 0, lost_at=lost_at(x, cand, q, BP[m], "n_" in arm))); continue
            r = d[b]; both = [n for n, v in R0.items() if n != m and x.bp(r["contigs"] & v["contigs"]) >= .5 * BP[n]]; j = ho[b] / x.bp(r["contigs"] | q["contigs"]); dc, dk = r["comp"] - q["comp"], r["cont"] - q["cont"]; ch = change(dc, dk)
            f_rows.append(dict(o, fate="merged" if both else "unchanged" if j >= .95 else "improved" if ch == "better" else "altered", change=ch, best_share=round(ho[b] / BP[m], 3), jaccard_bp=round(j, 3), counterpart=b, d_comp=round(dc, 2), d_cont=round(dk, 2), new_comp=r["comp"], new_cont=r["cont"], outside_bp=x.bp(r["contigs"] - q["contigs"]), merged_with=";".join(both)))
    g = table(f"{x.O}/eval/genomes.tsv", g_rows); f = table(f"{x.O}/eval/fates.tsv", f_rows)
    for arm in arms:
        t, u = g[g.arm == arm], f[f.arm == arm]; s = t.groupby("species").cls.agg(lambda v: "existing" if "existing" in set(v) else "rescued" if "rescued" in set(v) else "new") if len(t) else pd.Series(dtype=str); n = t[t.cls != "existing"]; lo = u[u.fate == "lost"]
        a_rows.append(dict(sample=x.s, arm=arm, kept=len(t), species=len(s), species_new=int((s == "new").sum()), species_rescued=int((s == "rescued").sum()), species_lost=len(spK - set(t.species)), genomes_new=int((t.cls == "new").sum()), genomes_rescued=int((t.cls == "rescued").sum()),
                           unchanged=int((u.fate == "unchanged").sum()), improved=int((u.fate == "improved").sum()), altered=int((u.fate == "altered").sum()), altered_worse=int(((u.fate == "altered") & (u.change == "worse")).sum()), merged=int((u.fate == "merged").sum()), lost=len(lo), lost_from_start=int((lo.origin == "passed from the start").sum()), lost_rescued_by_refinement=int((lo.origin == "rescued by refinement").sum()), lost_but_species_present=int(lo.species_in_arm.sum()),
                           hq=int(t.hq.sum()), comp_median=t.comp.median(), comp_mean=round(t.comp.mean(), 2), cont_median=t.cont.median(), cont_mean=round(t.cont.mean(), 2), mbp=round(t.bp.sum() / 1e6, 2), gained_hq=int(n.hq.sum()), gained_comp_median=n.comp.median(), gained_cont_median=n.cont.median(), gained_mbp=round(n.bp.sum() / 1e6, 2)))
    A = table(f"{x.O}/eval/arms.tsv", a_rows); c = refinement(x); tm = timing(x)
    # checks: R0 equals production; no contig in two kept bins of an arm; frozen arms keep every production MAG unchanged
    chk = dict(r0_kept=len(R0), r0_equals_production=A.set_index("arm").kept["R0"] == sum(r["keep"] for r in p.values()), no_contig_twice={m: sum(len(r["contigs"]) for r in d.values()) == len({c for r in d.values() for c in r["contigs"]}) for m, d in arms.items()},
               frozen_unchanged={m: bool((f[f.arm == m].fate == "unchanged").all()) for m in arms if m[0] == "F"}, species_all_arms=len(set(sp.values())))
    chk["self_check"] = jread(f"{x.O}/eval/self_check.json") if os.path.exists(f"{x.O}/eval/self_check.json") else None
    assert chk["r0_equals_production"] and all(chk["no_contig_twice"].values()) and all(chk["frozen_unchanged"].values()), chk
    jwrite(f"{x.O}/eval/summary.json", dict(sample=x.s, written=time.strftime("%F %T %Z"), checks=chk, arms={r["arm"]: r for r in a_rows}, refinement=c, timing=tm))
    with pd.option_context("display.width", 260, "display.max_columns", 60): print(A.iloc[:, 1:].T.to_string(header=False)); print(pd.DataFrame(c).to_string(index=False)); print(pd.DataFrame(tm).to_string(index=False))


def lost_at(x, cand, q, bp, control):
    """The furthest any of the arm's candidates holding >= 50% of the MAG got (refined; in a control arm as they were before)."""
    v, passed = [z for z in cand.values() if x.bp(cand_contigs(x, z, "iter0" if control else "final") & q["contigs"]) >= .5 * bp], "keep0" if control else "keep"
    if not cand: return ""
    return "no candidate holds it" if not v else "candidate passes, not picked or trimmed too far" if any(getattr(z, passed) for z in v) else "candidate fails"


def cand_contigs(x, z, d, memo={}):
    k = (x.s, z.run, z.bin, d)
    if k not in memo: memo[k] = frozenset(l[1:].split()[0].split("|", 1)[1] for l in open(f"{x.O}/run/{z.run}/{d}/bins/{x.s}__{z.bin}.fa") if l[0] == ">")
    return memo[k]


def refinement(x):
    """Per arm and set: what the loop did to the candidates."""
    rows = []
    for arm in ("F0", "F1", "R1", "R2d", "R2c"):
        f = f"{x.O}/arm/{arm}/candidates.tsv"
        if not os.path.exists(f) or os.path.getsize(f) < 5: continue
        t = pd.read_csv(f, sep="\t")
        for k, g in [(s, g) for s, g in t.groupby("set")] + [("all", t)]:
            fail = g[~g.keep0]
            rows.append(dict(arm=arm, set=k, candidates=len(g), pass_before=int(g.keep0.sum()), pass_after=int(g.keep.sum()), fail_to_pass=int((~g.keep0 & g.keep).sum()), pass_to_fail=int((g.keep0 & ~g.keep).sum()), no_reference=int((~g.has_ref).sum()), failing_without_reference=int((~fail.has_ref).sum()), fail_to_pass_without_reference=int((~g.keep0 & g.keep & ~g.has_ref).sum()), changed=int((g.n_removed > 0).sum()), mbp_removed=round((g.bp0 - g.bp).sum() / 1e6, 2), d_cont_median=round((g.cont - g.cont0).median(), 2), rounds_max=int(g.rounds.max()), max_iter=int((g.status == "MAX_ITER").sum())))
    table(f"{x.O}/eval/refinement.tsv", [dict(sample=x.s, **r) for r in rows]); return rows


def timing(x):
    """Wall and CPU time and peak memory per step (failed attempts excluded)."""
    t = pd.read_csv(f"{x.O}/timing.tsv", sep="\t"); t = t[t.rc == 0]; t["group"] = t.step + ":" + t.name.str.split("[.:_]", regex=True).str[0]
    g = t.groupby("group").agg(calls=("wall_s", "size"), wall_min=("wall_s", lambda v: round(v.sum() / 60, 1)), cpu_h=("cpu_s", lambda v: round(v.sum() / 3600, 2)), max_process_gb=("max_process_gb", "max"), max_tree_gb=("max_tree_gb", "max")).reset_index()
    table(f"{x.O}/eval/timing_by_step.tsv", [dict(sample=x.s, **r) for r in g.to_dict("records")]); return g.to_dict("records")


def collect():
    """OUT/collected/<table>.tsv over every evaluated sample, and arm totals. The totals are sums of per-sample counts: a species found in
    three samples counts three times. The *_across columns count it once over all evaluated samples (gained_species_across: no kept production
    MAG of any of these samples is that species)."""
    s = sorted(os.path.dirname(os.path.dirname(p)) for p in __import__("glob").glob(f"{OUT}/*/eval/summary.json"))
    for n in ("arms", "genomes", "fates", "refinement", "timing_by_step", "self_check"):
        d = [pd.read_csv(f"{p}/eval/{n}.tsv", sep="\t") for p in s if os.path.exists(f"{p}/eval/{n}.tsv") and os.path.getsize(f"{p}/eval/{n}.tsv") > 5]
        if d: table(f"{OUT}/collected/{n}.tsv", pd.concat(d, ignore_index=True))
    A = pd.read_csv(f"{OUT}/collected/arms.tsv", sep="\t"); c = [k for k in A.columns if k not in ("sample", "arm") and not k.endswith(("_median", "_mean"))]; t = A.groupby("arm", sort=False)[c].sum(); t.insert(0, "samples", A.groupby("arm").size())
    G = pd.read_csv(f"{OUT}/collected/genomes.tsv", sep="\t"); G["key"] = G["sample"] + "/" + G.hash; os.makedirs(f"{OUT}/collected/logs", exist_ok=True)
    same = skani_same({f"{OUT}/{u}/eval/fa/{h}.fa": k for u, h, k in zip(G["sample"], G.hash, G.key)}, f"{OUT}/collected/skani", f"{OUT}/collected/logs/skani.log", 8, ("collected", "eval", "skani"))
    kept = set(G.key[G.arm == "R0"]); sp = species(dict(zip(G.key, G.comp - 5 * G.cont)), kept, same); G["species_across"] = G.key.map(sp); old = {sp[k] for k in kept}; table(f"{OUT}/collected/genomes.tsv", G.drop(columns="key"))
    g = G.groupby("arm"); t["species_across"] = g.species_across.nunique(); t["gained_species_across"] = g.species_across.agg(lambda v: len(set(v) - old)); t["comp_median"], t["cont_median"] = g.comp.median(), g.cont.median(); t.reset_index().to_csv(f"{OUT}/collected/arm_totals.tsv", sep="\t", index=False)
    print(len(s), "samples ->", f"{OUT}/collected"); print(t.T.to_string())
