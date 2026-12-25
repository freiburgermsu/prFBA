#!/usr/bin/env python
"""Summary over all 39 samples of production (R0) and arm F1_das: the ten pilot samples from ~/magp_refine_first/pilot (read only), the other 29 from
~/magp_refine_first/all39/out. Uses the pilot's rf_summary.py for the rows, so the columns are those of results/pilot_summary.tsv.

usage: rf39_summary.py gunc [--threads 8] [--partial]     first: GUNC at production's block size 2.0 on every genome gained in the 29 samples that has no
                                                          such result yet (the pilot's rf_gunc_check.py; its ten samples are done) -> R/gunc_check/all.tsv
       rf39_summary.py table [--partial] [--out DIR]      then: the tables, into ../results/ (or DIR)
--partial goes on with the samples finished so far and says which are missing.

  all39_summary.tsv     per arm and sample, then per arm and group (pilot ten, other 29, all 39)
  all39_refinement.tsv  F1's candidates: pass before and after refinement, fail to pass, no reference, per sample and group
  all39_gained.tsv      every genome F1_das adds, with its GUNC verdict at block size 2.0
  all39_checks.tsv      per sample: self check against production, frozen MAGs unchanged, candidates, wall minutes per step
  all39_summary.json    the same with the definitions
Species are clustered again over R0 and F1_das alone, per sample and once across all samples (rf_eval.species); the pilot's own numbers were
clustered over all thirteen arms and can differ by a genome or two. All other values are taken from the samples' evaluations as they are."""
import argparse, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rf39_lib as L
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument("what", choices=["gunc", "table"]); p.add_argument("--threads", type=int, default=8); p.add_argument("--partial", action="store_true")
p.add_argument("--out", default=f"{L.HOME}/Documents/prFBA-taxfold/mag_pipeline/analysis/refine_first/results"); a = p.parse_args()
os.environ["RF_OUT"] = f"{L.R}/summary"; sys.path.insert(0, L.PILOT_CODE)
import pandas as pd
import rf_common as C
import rf_eval as E
import rf_summary as Z
import rf_gunc_check as K
C.gate = K.gate = L.gate
ARMS, REST = ["R0", "F1_das"], L.samples(); ROOT = {**{s: L.PILOT for s in Z.EARLY + Z.FRESH}, **{s: L.OUT for s in REST}}; assert len(ROOT) == 39
have = [s for s in ROOT if os.path.exists(f"{ROOT[s]}/{s}/eval/summary.json")]; miss = [s for s in ROOT if s not in have]
if miss:
    print("missing samples:", " ".join(miss))
    if not a.partial: sys.exit("(--partial to go on)")
tab = lambda f: pd.concat([pd.read_csv(f"{ROOT[s]}/{s}/{f}", sep="\t") for s in have], ignore_index=True)
G, A, F, R = tab("eval/genomes.tsv"), tab("eval/arms.tsv"), tab("eval/fates.tsv"), tab("eval/refinement.tsv"); G, A, F, R = G[G.arm.isin(ARMS)].copy(), A[A.arm.isin(ARMS)].copy(), F[F.arm.isin(ARMS)], R[R.arm == "F1"]
G["name"] = G["sample"] + "__" + G.hash; new = G[(G.arm == "F1_das") & (G.cls != "existing")]
K.D = f"{L.R}/gunc_check"

if a.what == "gunc":
    os.makedirs(K.D, exist_ok=True); K.OUT = L.OUT; K.gained = lambda: new[new["sample"].isin(REST)]; K.run(a.threads); sys.exit()

# ---- species over the two arms: same-species pairs from one skani run
os.makedirs(f"{C.OUT}/species", exist_ok=True); path = {f"{ROOT[s]}/{s}/eval/fa/{h}.fa": n for s, h, n in zip(G["sample"], G.hash, G.name)}; assert all(map(os.path.exists, path)), "eval/fa incomplete"
same = E.skani_same(path, f"{C.OUT}/species/skani", f"{C.OUT}/species/skani.log", a.threads, ("species", "eval", "skani")); Q, kept = dict(zip(G.name, G.comp - 5 * G.cont)), set(G.name[G.arm == "R0"])
G["species_across"] = G.name.map(E.species(Q, kept, same)); own = {}
for s in have:
    n = set(G.name[G["sample"] == s]); own.update(E.species({k: Q[k] for k in n}, kept & n, {k: same.get(k, set()) & n for k in n}))
G["species"] = G.name.map(own); A = A.set_index(["sample", "arm"])
for (s, m), t in G.groupby(["sample", "arm"]):
    v = t.groupby("species").cls.agg(lambda c: "existing" if "existing" in set(c) else "rescued" if "rescued" in set(c) else "new"); A.loc[(s, m), ["species", "species_new", "species_rescued", "species_lost"]] = [len(v), int((v == "new").sum()), int((v == "rescued").sum()), len(set(G.species[(G["sample"] == s) & (G.arm == "R0")]) - set(t.species))]
A = A.reset_index()

# ---- the pilot's rows
ten = [s for s in have if s in L.TEN]; rest = [s for s in have if s not in L.TEN]; Z.EARLY, Z.FRESH = ten, rest; groups = {"pilot ten": ten, "other 29": rest, "all 39": have}
rows = Z.arm_rows(A, G, groups)
for r in rows: r["gained"] = r["genomes_new"] + r["genomes_rescued"]
rf = [r for r in Z.refinement_rows(R, groups) if r["arm"] == "F1"]
gu = pd.concat([pd.read_csv(f, sep="\t", dtype={"genome": str}) for f in (f"{L.BASE}/gunc_check/all.tsv", f"{K.D}/all.tsv") if os.path.exists(f)]).drop_duplicates("genome").set_index("genome")
new = G[(G.arm == "F1_das") & (G.cls != "existing")].copy(); new["css_block20"], new["pass_block20"] = new.name.map(gu.clade_separation_score), new.name.map(gu["pass.GUNC"].map(C.flag))
chk = []
for s in have:
    d = f"{ROOT[s]}/{s}"; j, z = C.jread(f"{d}/eval/self_check.json"), C.jread(f"{d}/eval/summary.json"); w = {k: (L.attempts(s, k)[-1:] or [{}])[0].get("wall_s") for k in ("prep", "mb", "mx", "cc", "rf")}
    chk.append(dict(sample=s, group="pilot" if s in L.TEN else "other", **{k: j[k] for k in ("mags", "contigs_equal", "keep_equal", "status_equal", "bp_differing", "max_d_comp", "max_d_cont")}, frozen_unchanged=z["checks"]["frozen_unchanged"]["F1_das"], evaluated=z["written"], **{f"{k}_min": round(v / 60, 1) if v else None for k, v in w.items()}))
for r in A.to_dict("records"): assert len(G[(G.arm == r["arm"]) & (G["sample"] == r["sample"])]) == r["kept"], r
assert all(c["frozen_unchanged"] for c in chk); f = F[F.arm == "F1_das"]; assert (f.fate == "unchanged").all()
os.makedirs(a.out, exist_ok=True); T = C.table(f"{a.out}/all39_summary.tsv", rows); C.table(f"{a.out}/all39_refinement.tsv", rf); C.table(f"{a.out}/all39_gained.tsv", new.drop(columns=["name", "arm"]).to_dict("records")); X = C.table(f"{a.out}/all39_checks.tsv", chk)
g20 = dict(gained=len(new), checked=int(new.pass_block20.notna().sum()), fail=int((new.pass_block20 == False).sum()), failing=new[new.pass_block20 == False][["sample", "bin", "comp", "cont", "css", "css_block20"]].to_dict("records"))
C.jwrite(f"{a.out}/all39_summary.json", dict(written=L.now(), samples=have, missing=miss, definitions=__doc__, arms={m: {r["scope"]: {k: v for k, v in r.items() if k not in ("arm", "scope")} for r in rows if r["arm"] == m} for m in ARMS}, refinement=rf, gunc_block_2=g20, checks=chk))
with pd.option_context("display.width", 250, "display.max_columns", 60):
    print(T[T.scope.isin(groups)].set_index(["scope", "arm"])[["samples", "kept", "gained", "species_across", "gained_species_across", "hq", "gained_hq", "gained_comp_median", "gained_cont_median", "gained_mbp", "lost", "unchanged"]].T.to_string())
print(f"self check: contigs equal {X.contigs_equal.sum()} of {X.mags.sum()} MAGs, keep decision equal {X.keep_equal.sum()}; differing in:", ", ".join(X["sample"][X.keep_equal < X.mags]) or "no sample")
print(f"GUNC at block size 2.0: {g20['checked']} of {g20['gained']} gained genomes checked, {g20['fail']} fail"); print("written to", a.out)
