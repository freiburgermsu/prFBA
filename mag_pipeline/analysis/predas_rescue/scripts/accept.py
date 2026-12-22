#!/usr/bin/env python
"""What counts as a rescued genome (DESIGN.md). usage: accept.py pick | report
pick    passing versions (exclusive as they are; refined) -> accepted in order of Q, <= 10% overlap, shared contigs trimmed -> <mag>.a to re-score
report  final scores of the accepted genomes, skani against the kept MAGs -> out/{candidates,accepted}.tsv, out/summary.json"""
import json, os, subprocess, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from versions import O, S, RUNS, read_fa, write, add
from refine_near import scores, band
OUT = f"{O}/out"; SKANI = "/home/freiburger/Documents/prFBA/bin/skani"; os.makedirs(OUT, exist_ok=True)


def refined(out="refine"):
    L = []
    for s in sorted(os.listdir(f"{O}/{out}")) if os.path.isdir(f"{O}/{out}") else []:
        p = f"{O}/{out}/{s}/final/refine_summary.tsv"
        if os.path.exists(p): d = pd.read_csv(p, sep="\t"); d["sample"] = s; L.append(d)
    return pd.concat(L, ignore_index=True) if L else pd.DataFrame()


def table():
    d = scores(); d["band"] = d.apply(band, axis=1); w = d[d.version == "whole"].set_index("mag"); x = d[d.version == "exclusive"].set_index("mag"); r = refined()
    t = pd.read_csv(f"{O}/candidates.tsv", sep="\t").set_index("mag")
    for n, y in (("w", w), ("x", x)):
        for c in ("comp", "cont", "css", "gunc", "keep", "band", "bp"): t[f"{n}_{c}"] = y[c]
    if len(r):
        r = r.set_index("mag"); t["r_status"] = r.status; t["r_comp"], t["r_cont"] = r.checkm2_completeness_final, r.checkm2_contamination_final
        t["r_gunc"] = r.gunc_pass_final.astype(float) == 1; t["r_keep"] = r.keep_final.astype(float) == 1; t["r_bp"], t["r_bp_removed"] = r.bp_final, r.bp_removed; t["r_iter"], t["r_ref"] = r.iterations, r.ref_final
    return t.reset_index()


def pick():
    t = table(); c = []
    for r in t.itertuples():
        if r.x_keep is True or r.x_keep == True: c.append((r.x_comp - 5 * r.x_cont, r.mag, r.sample, "as is", f"{S}/bins/fa/{r.mag}.x.fa"))
        elif getattr(r, "r_keep", False) == True: c.append((r.r_comp - 5 * r.r_cont, r.mag, r.sample, "refined", f"{O}/refine/{r.sample}/final/bins/{r.mag}.fa"))
    taken, rows, log = {}, [], []
    for q, m, s, how, p in sorted(c, reverse=True):
        f = {k.split("|", 1)[1]: v for k, v in read_fa(p).items()}; used = taken.setdefault(s, {}); bp = sum(map(len, f.values())); ov = sum(len(v) for k, v in f.items() if k in used)
        a = ov <= 0.10 * bp; log.append(dict(mag=m, sample=s, how=how, Q=round(q, 2), bp=bp, overlap=round(ov / bp, 4), accepted=a, overlaps_with=max(((used[k], len(v)) for k, v in f.items() if k in used), key=lambda z: z[1], default=("", 0))[0]))
        if not a: continue
        keep = {k: v for k, v in f.items() if k not in used}; used.update({k: m for k in keep}); write(m + ".a", {f"{s}|{k}": v for k, v in keep.items()})
        rows.append(dict(hash=m + ".a", mag=m, version="accepted", sample=s, n_contigs=len(keep), bp=sum(map(len, keep.values())), bp_in_kept=0))
    pd.DataFrame(log).to_csv(f"{OUT}/pick.tsv", sep="\t", index=False); print("passing", len(c), "accepted", len(rows), "index/todo", add(rows) if rows else None)


def report():
    t = table(); t.to_csv(f"{OUT}/candidates.tsv", sep="\t", index=False); d = scores(); a = d[(d.version == "accepted")].copy(); pk = pd.read_csv(f"{OUT}/pick.tsv", sep="\t").set_index("mag"); a["how"] = a.mag.map(pk.how); a["pass_final"] = a.keep
    kept, samp = {}, {}
    for f in sorted(os.listdir(RUNS)):
        if not f.endswith(".combined_031"): continue
        s = f[:-len(".combined_031")]; q = pd.read_csv(f"{RUNS}/{f}/final/refine_summary.tsv", sep="\t")
        for m in q.mag: kept[m] = (f"{RUNS}/{f}/final/bins/{m}.fa", float(q.set_index("mag").keep_final[m]) == 1)
    open(f"{OUT}/ql.txt", "w").write("".join(f"{S}/bins/fa/{h}.fa\n" for h in a.hash)); open(f"{OUT}/rl.txt", "w").write("".join(v[0] + "\n" for v in kept.values()))
    subprocess.run([SKANI, "dist", "--ql", f"{OUT}/ql.txt", "--rl", f"{OUT}/rl.txt", "-t", "8", "-o", f"{OUT}/skani.tsv"], check=True, stderr=open(f"{OUT}/skani.log", "w"))
    k = pd.read_csv(f"{OUT}/skani.tsv", sep="\t"); k["q"] = k.Query_file.map(lambda p: os.path.basename(p)[:-3]); k["ref"] = k.Ref_file.map(lambda p: os.path.basename(p)[:-3])
    k = k[(k.ANI >= 95) & (k[["Align_fraction_ref", "Align_fraction_query"]].max(axis=1) >= 50)]; k["ref_kept"] = k.ref.map(lambda m: kept[m][1]); k["ref_sample"] = k.ref.str.split("__").str[0]
    def g(h, s, same, keptflag):
        z = k[(k.q == h) & (k.ref_kept == keptflag) & ((k.ref_sample == s) if same else True)]; return z.sort_values("ANI", ascending=False).ref.iloc[0] if len(z) else ""
    a["dup_kept_same_sample"] = [g(h, s, True, True) for h, s in zip(a.hash, a["sample"])]; a["dup_kept_anywhere"] = [g(h, s, False, True) for h, s in zip(a.hash, a["sample"])]; a["dup_failed_same_sample"] = [g(h, s, True, False) for h, s in zip(a.hash, a["sample"])]
    a["cls"] = ["fails re-score" if not p else "duplicate" if u else "new" for p, u in zip(a.pass_final, a.dup_kept_same_sample)]; a["new_species_to_collection"] = (a.cls == "new") & (a.dup_kept_anywhere == ""); a["hq"] = a.pass_final & (a.comp >= 90) & (a.cont < 5)
    a.to_csv(f"{OUT}/accepted.tsv", sep="\t", index=False); n = a[a.cls == "new"]
    b = t.groupby("x_band").agg(n=("mag", "size"), refined_pass=("r_keep", lambda v: int((v == True).sum())) if "r_keep" in t else ("mag", "size")); wb = t.w_band.value_counts().sort_index()
    m = dict(candidates=len(t), whole_pass=int((t.w_keep == True).sum()), exclusive_pass=int((t.x_keep == True).sum()), by_dastool_class={c: dict(n=len(g_), exclusive_pass=int((g_.x_keep == True).sum())) for c, g_ in t.groupby("class_1220")}, whole_bands=wb.to_dict(), exclusive_bands=b.to_dict("index"),
             passing=len(pk), accepted=len(a), classes=a.groupby(["how", "cls"]).size().rename(lambda z: str(z)).reset_index().values.tolist(), new=len(n), new_as_is=int((n.how == "as is").sum()), new_refined=int((n.how == "refined").sum()), new_species_to_collection=int(n.new_species_to_collection.sum()), new_replacing_failed_mag=int((n.dup_failed_same_sample != "").sum()),
             new_hq=int(n.hq.sum()), new_comp_median=float(n.comp.median()) if len(n) else None, new_cont_median=float(n.cont.median()) if len(n) else None, new_mbp=round(n.bp.sum() / 1e6, 2), new_by_sample=n.groupby("sample").size().to_dict())
    json.dump(m, open(f"{OUT}/summary.json", "w"), indent=1); print(json.dumps(m, indent=1)); print(a[["mag", "how", "comp", "cont", "css", "bp", "cls", "dup_kept_same_sample", "dup_failed_same_sample", "new_species_to_collection"]].to_string(index=False))


if __name__ == "__main__": {"pick": pick, "report": report}[sys.argv[1]]()
