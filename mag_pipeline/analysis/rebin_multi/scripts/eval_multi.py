"""Evaluation of one sample of the five-sample test (PREDECLARE.md sections 5-6). Read-only except multi/S/eval/.
usage: eval_multi.py S THREADS
Writes eval/gate2.tsv + gate2.json (cell B's bins against refine_summary iteration 0), eval/bins.tsv (every bin of every
run, classified), eval/fates.tsv (production KEEP bins' fates in A and B-variant runs), eval/runs.tsv (one row per
cell x selection), eval/skani_mags.tsv, eval/skani_gains.tsv.
Same species: skani ANI >= 95 and aligned fraction >= 50 on either side (skani 0.3.2, the pipeline's binary)."""
import json, os, subprocess, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scores import ROOT, c2b, lengths, scored_index
from cells import cells

S, TH = sys.argv[1], sys.argv[2]
P = f"{ROOT}/{S}"
E = f"{P}/eval"
os.makedirs(E, exist_ok=True)
SKANI = os.path.expanduser("~/Documents/prFBA/bin/skani")
RUN = json.load(open(f"{P}/prep_info.json"))["run"]
SELS = ["D5", "D3", "GD", "CG"]
CREDITED = ["S6_RECRUITED", "S7_OWN", "S8_GREEDY", "S8_UNCLUSTERED", "RESIDUAL_A1"]
UNCREDITED = ["RESIDUAL", "RESIDUAL_CH", "MAG_FAILED", "OTHER"]
CATS = CREDITED + UNCREDITED + ["MAG_KEPT"]

idx = scored_index(P)
ln = lengths(P)
lab = pd.read_parquet(f"{P}/labels.parquet").set_index("contig")["category"]
rs = pd.read_csv(f"{P}/frozen/refine_summary.tsv", sep="\t", dtype={"mag": str})
kept = set(rs.loc[rs.keep_final == 1, "mag"])
failed = set(rs.loc[rs.keep_final == 0, "mag"])


def load_run(cell, sel):
    if sel == "CG":
        path, kind, src = f"{P}/cg/{cell}/c2b.tsv", "cg", cell
        if not os.path.exists(f"{P}/cg/{cell}/selection.tsv"):
            return None
    else:
        src = f"{cell}_{sel}"
        rt = f"{P}/das/{src}/run.txt"
        if not os.path.exists(rt) or "rc=0" not in open(rt).read():
            return None
        path, kind = f"{P}/das/{src}/{S}_DASTool_contig2bin.tsv", "das"
    t = c2b(path)
    h = idx[(idx.kind == kind) & (idx.source == src)].set_index("bin")
    rows = []
    for b, g in t.groupby("b"):
        r = h.loc[b]
        rows.append(dict(bin=b, hash=r.hash, contigs=frozenset(g.c), bp=int(r.bp), completeness=r.completeness,
                         contamination=r.contamination, gunc_pass=r.gunc_pass, mqp=bool(r.mqp), hq=bool(r.hq),
                         keep=bool(r.keep)))
    return pd.DataFrame(rows, columns=["bin", "hash", "contigs", "bp", "completeness", "contamination", "gunc_pass",
                                       "mqp", "hq", "keep"])


runs = {}
for c in cells():
    for sel in SELS:
        r = load_run(c["cell"], sel)
        if r is not None:
            runs[(c["cell"], sel)] = (c, r)
assert ("B", "D5") in runs, "cell B at 0.5 missing"
B = runs[("B", "D5")][1]
unscored = B.completeness.isna().sum()
assert unscored == 0, f"{unscored} B bins without CheckM2"

# gate 2: our scores of B's bins against refine_summary iteration 0
g2 = B[["bin", "completeness", "contamination", "gunc_pass", "keep"]].copy()
g2["mag"] = S + "__" + g2.bin
r0 = rs.set_index("mag")
g2["prod_comp"] = g2.mag.map(r0["checkm2_completeness_0"])
g2["prod_cont"] = g2.mag.map(r0["checkm2_contamination_0"])
g2["prod_keep"] = g2.mag.map(r0["keep_0"]).fillna(0).astype(int).astype(bool)
g2["d_comp"] = g2.completeness - g2.prod_comp
g2["d_cont"] = g2.contamination - g2.prod_cont
g2["keep_equal"] = g2.keep == g2.prod_keep
g2.to_csv(f"{E}/gate2.tsv", sep="\t", index=False)
gate2 = dict(sample=S, bins=len(g2), matched=int(g2.prod_comp.notna().sum()),
             max_abs_d_comp=float(g2.d_comp.abs().max()), max_abs_d_cont=float(g2.d_cont.abs().max()),
             keep_mismatch=int((~g2.keep_equal).sum()), ours_keep=int(g2.keep.sum()), prod_keep=int(g2.prod_keep.sum()))
gate2["pass"] = bool(gate2["matched"] == gate2["bins"] and gate2["max_abs_d_comp"] <= 1.0
                     and gate2["max_abs_d_cont"] <= 0.5 and gate2["keep_mismatch"] == 0)
json.dump(gate2, open(f"{E}/gate2.json", "w"), indent=1)
print("gate 2:", gate2, flush=True)
if not gate2["pass"] and "--past-gate" not in sys.argv:
    sys.exit("gate 2 failed: no cell is read (PREDECLARE.md section 5)")


def skani(qh, refs, out):
    """qh: list of bin hashes; refs: dict name -> fasta. Returns DataFrame(query hash, ref name, ANI, AFq, AFr)."""
    if not qh or not refs:
        return pd.DataFrame(columns=["hash", "ref", "ANI", "AFq", "AFr"])
    with open(f"{E}/ql.txt", "w") as f:
        f.writelines(f"{P}/bins/fa/{h}.fa\n" for h in qh)
    with open(f"{E}/rl.txt", "w") as f:
        f.writelines(f"{p}\n" for p in refs.values())
    subprocess.run([SKANI, "dist", "--ql", f"{E}/ql.txt", "--rl", f"{E}/rl.txt", "-t", str(TH), "-o", out],
                   check=True, stderr=open(out + ".log", "w"))
    sk = pd.read_csv(out, sep="\t")
    p2r = {p: n for n, p in refs.items()}
    return pd.DataFrame({"hash": sk.Query_file.map(lambda x: os.path.basename(x)[:-3]), "ref": sk.Ref_file.map(p2r),
                         "ANI": sk.ANI, "AFq": sk.Align_fraction_query, "AFr": sk.Align_fraction_ref})


def same(df):
    return df[(df.ANI >= 95) & ((df.AFq >= 50) | (df.AFr >= 50))]


# species relation of every KEEP bin to the final MAGs
keep_hash = sorted(set(h for _, r in runs.values() for h in r.loc[r.keep, "hash"]))
mags = {m: f"{RUN}/final/bins/{m}.fa" for m in rs.mag}
assert all(os.path.exists(p) for p in mags.values()), "final MAG FASTA missing"
skm = skani(keep_hash, mags, f"{E}/skani_mags.tsv")
sm = same(skm)
sp_kept = sm[sm.ref.isin(kept)].groupby("hash").ref.apply(lambda x: ";".join(sorted(x))).to_dict()
sp_failed = sm[sm.ref.isin(failed)].groupby("hash").ref.apply(lambda x: ";".join(sorted(x))).to_dict()

# B at 0.5 as the comparison base of A and B-variant runs
c2B = {c: b for b, cs in zip(B.bin, B.contigs) for c in cs}
Bbp = dict(zip(B.bin, B.bp))
Bkeep = set(B.loc[B.keep, "bin"])


def overlaps(cs):
    o = {}
    for c in cs:
        b = c2B.get(c)
        if b is not None:
            o[b] = o.get(b, 0) + int(ln[c])
    return o


def catbp(cs):
    o = dict.fromkeys(CATS, 0)
    for c in cs:
        o[lab.get(c, "OTHER")] += int(ln[c])
    return o


bin_rows, fate_rows, run_rows = [], [], []
for (cell, sel), (c, r) in runs.items():
    pool = c["pool"]
    vsB = pool in ("A", "B") and not (cell == "B" and sel == "D5")
    for _, x in r.iterrows():
        row = dict(sample=S, cell=cell, pool=pool, seed=c["seed"], sel=sel, bin=x.bin, hash=x.hash, bp=x.bp,
                   completeness=x.completeness, contamination=x.contamination, gunc_pass=x.gunc_pass, mqp=x.mqp,
                   hq=x.hq, keep=x.keep, sp_kept=sp_kept.get(x.hash, ""), sp_failed=sp_failed.get(x.hash, ""),
                   cls="")
        ov = overlaps(x.contigs)
        row["max_frac_in_B"] = round(max(ov.values()) / x.bp, 4) if ov else 0.0
        row["holds_failed_B"] = ";".join(b for b, v in ov.items() if b not in Bkeep and v / Bbp[b] >= 0.5)
        if x.keep:
            if pool in ("N", "Q"):
                row["cls"] = "dup" if row["sp_kept"] else ("rescue" if row["sp_failed"] else "new")
            elif vsB:
                # amendment 1 (PREDECLARE.md section 11): the same species as a kept MAG is never a gain, as in N/Q
                lit = ("rescue" if (row["sp_failed"] or row["holds_failed_B"]) else
                       ("new" if row["max_frac_in_B"] < 0.5 and not row["sp_kept"] else "other"))
                row["cls_declared"] = lit
                if row["sp_kept"]:
                    row["cls"] = "dup" if row["max_frac_in_B"] < 0.5 else "existing"
                elif row["sp_failed"] or row["holds_failed_B"]:
                    row["cls"] = "rescue"
                elif row["max_frac_in_B"] < 0.5:
                    row["cls"] = "new"
                else:
                    row["cls"] = "existing"
            else:
                row["cls"] = "baseline"
        row.update({f"bp_{k}": v for k, v in catbp(x.contigs).items()})
        bin_rows.append(row)
    fates = {}
    if vsB:
        # fates of every B bin that is KEEP at iteration 0 or whose MAG is kept after refinement (amendment 1);
        # a refinement-rescued bin is not KEEP in B, so for it the cell bin need not be KEEP either
        tracked = B[B.keep | (S + "__" + B.bin).isin(kept)]
        for _, b in tracked.iterrows():
            need_keep = bool(b.keep)
            f = "lost"
            best_j, merged, altered = 0.0, False, False
            for _, x in r.iterrows():
                inter = b.contigs & x.contigs
                if not inter:
                    continue
                ob = sum(int(ln[cc]) for cc in inter)
                j = len(inter) / len(b.contigs | x.contigs)
                if j >= 0.95 and (x.keep or not need_keep):
                    best_j = max(best_j, j)
                if ob / b.bp >= 0.5:
                    outside = x.bp - ob
                    held = sum(1 for bb, v in overlaps(x.contigs).items() if bb in Bkeep and v / Bbp[bb] >= 0.5)
                    if outside >= 500_000 or held >= 2:
                        merged = True
                    if x.keep or not need_keep:
                        altered = True
            f = "unchanged" if best_j >= 0.95 else ("merged" if merged else ("altered" if altered else "lost"))
            fates[f] = fates.get(f, 0) + 1
            fate_rows.append(dict(sample=S, cell=cell, sel=sel, prod_bin=b.bin, keep_iter0=bool(b.keep),
                                  kept_final=(S + "__" + b.bin) in kept, fate=f))
    rb = pd.DataFrame([x for x in bin_rows if x["cell"] == cell and x["sel"] == sel])
    gains = rb[rb.cls.isin(["new", "rescue"])] if len(rb) else rb
    rr = dict(sample=S, cell=cell, pool=pool, seed=c["seed"], sel=sel, bins=len(r), mqp=int(r.mqp.sum()),
              hq=int(r.hq.sum()), keep=int(r.keep.sum()), mqp_gunc_fail=int((r.mqp & (r.gunc_pass == False)).sum()),
              unscored=int(r.completeness.isna().sum()),
              new=int((rb.cls == "new").sum()) if len(rb) else 0, rescue=int((rb.cls == "rescue").sum()) if len(rb) else 0,
              dup=int((rb.cls == "dup").sum()) if len(rb) else 0,
              gains_declared=int(rb.get("cls_declared", pd.Series(dtype=str)).isin(["new", "rescue"]).sum()) if len(rb) and vsB else np.nan,
              gains=len(gains), gain_bp=int(gains.bp.sum()) if len(gains) else 0,
              gain_cont_median=float(gains.contamination.median()) if len(gains) else np.nan,
              gain_bp_credited_elsewhere=int(gains[[f"bp_{k}" for k in CREDITED]].sum().sum()) if len(gains) else 0,
              gain_bp_uncredited=int(gains[[f"bp_{k}" for k in UNCREDITED]].sum().sum()) if len(gains) else 0,
              gain_bp_kept_mag=int(gains["bp_MAG_KEPT"].sum()) if len(gains) else 0)
    for k in CATS:
        rr[f"gain_bp_{k}"] = int(gains[f"bp_{k}"].sum()) if len(gains) else 0
    for f in ("unchanged", "altered", "merged", "lost"):
        rr[f"prod_{f}"] = fates.get(f, 0) if vsB else np.nan
    run_rows.append(rr)

bins = pd.DataFrame(bin_rows)
# seed reproducibility of gains: species match between the two seeds' gain bins (same pool and selection)
gh = sorted(set(bins.loc[bins.cls.isin(["new", "rescue"]), "hash"]))
skg = skani(gh, {h: f"{P}/bins/fa/{h}.fa" for h in gh}, f"{E}/skani_gains.tsv")
sg = same(skg)
pairs = set(zip(sg.hash, sg.ref)) | set(zip(sg.ref, sg.hash))
runs_df = pd.DataFrame(run_rows)
runs_df["gains_reproduced"] = np.nan
for i, rr in runs_df.iterrows():
    if rr.seed not in (1, 2):
        continue
    other = f"{rr.pool}_s{3 - rr.seed}"
    mine = bins[(bins.cell == rr.cell) & (bins.sel == rr.sel) & bins.cls.isin(["new", "rescue"])].hash
    theirs = set(bins[(bins.cell == other) & (bins.sel == rr.sel) & bins.cls.isin(["new", "rescue"])].hash)
    if (other, rr.sel) not in runs:
        continue
    runs_df.at[i, "gains_reproduced"] = sum(1 for h in mine if h in theirs or any((h, t) in pairs for t in theirs))
bins.to_csv(f"{E}/bins.tsv", sep="\t", index=False)
pd.DataFrame(fate_rows).to_csv(f"{E}/fates.tsv", sep="\t", index=False)
runs_df.to_csv(f"{E}/runs.tsv", sep="\t", index=False)
with pd.option_context("display.width", 250, "display.max_columns", 40):
    print(runs_df[["cell", "sel", "bins", "mqp", "keep", "new", "rescue", "dup", "gains", "gains_reproduced",
                   "gain_cont_median", "prod_unchanged", "prod_altered", "prod_merged", "prod_lost"]].to_string(index=False))
