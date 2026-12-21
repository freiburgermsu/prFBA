"""Evaluation of the R2_C_D2 re-assembly (PREDECLARE.md section 8). Read-only except multi/R2_C_D2_reasm/eval/.
usage: eval_reasm.py THREADS   (needs multi/R2_C_D2/eval/bins.tsv for the re-binning gain bins)
Counts: assembled Mbp and N50; new sequence (MEGAHIT bp not covered by a minimap2 asm10 alignment at >= 95% identity
to a SPAdes scaffold of the sample); the share of pool pairs, by post-L3 step-8 fate, that map to MEGAHIT contigs and
to KEEP bins; KEEP bins per run; new organisms = KEEP bins of the same species as no final MAG of R2_C_D2 and as no
gain bin of R2_C_D2's re-binning cells (skani ANI >= 95, AF >= 50 either side)."""
import json, os, subprocess, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scores import ROOT, c2b, lengths, scored_index
from cells import reasm_cells

TH = sys.argv[1]
S, S0 = "R2_C_D2_reasm", "R2_C_D2"
P, P0 = f"{ROOT}/{S}", f"{ROOT}/{S0}"
R = "/mnt/hot/prfba_taxfold_runs/explore_ab/reasm/R2_C_D2"
E = f"{P}/eval"
os.makedirs(E, exist_ok=True)
SKANI = os.path.expanduser("~/Documents/prFBA/bin/skani")
RUN0 = json.load(open(f"{P0}/prep_info.json"))["run"]
out = {}

# assembly
ln = lengths(P)
L = np.sort(ln.to_numpy())[::-1]
out["contigs_ge1kb"] = int(len(L)); out["bp_ge1kb"] = int(L.sum())
out["n50"] = int(L[np.searchsorted(np.cumsum(L), L.sum() / 2)])
out["max_contig"] = int(L[0])

# novelty against the sample's SPAdes scaffolds
cols = ["q", "qlen", "qs", "qe", "strand", "t", "tlen", "ts", "te", "nm", "al", "mapq"]
paf = pd.read_csv(f"{P}/novelty/m_vs_spades.paf", sep="\t", header=None, usecols=range(12), names=cols)
paf = paf[(paf.nm / paf.al) >= 0.95]
cov = {}
for q, g in paf.groupby("q"):
    iv = sorted(zip(g.qs, g.qe)); tot, cs, ce = 0, iv[0][0], iv[0][1]
    for s, e in iv[1:]:
        if s > ce:
            tot += ce - cs; cs, ce = s, e
        else:
            ce = max(ce, e)
    cov[q] = tot + ce - cs
covered = pd.Series(cov).reindex(ln.index).fillna(0).clip(upper=ln)
new_bp = ln - covered
out["new_seq_bp"] = int(new_bp.sum()); out["new_seq_frac"] = round(float(new_bp.sum() / ln.sum()), 4)
out["contigs_ge50pct_new"] = int(((new_bp / ln) >= 0.5).sum())

# pool fates after L3 (same rule as reasm_extract.py, on the post-L3 snapshot of R2_C_D2)
pf = pd.read_parquet(f"{R}/pool_fate.parquet").rename(columns={"fate": "fate_format2"})
t = pd.read_parquet(f"{R}/inputs/read_assignments.parquet", columns=["read_ordinal", "status"])
t = t[t.read_ordinal.isin(pf.read_ordinal)]
fc = pd.read_parquet(f"{P0}/labels_src/fragment_clusters.parquet", columns=["fragment", "kind", "status", "nohit_route"])
fc = fc[fc.kind == "read_pair"]
fc = fc.assign(read_ordinal=fc.fragment.str.split("|").str[1].astype(np.int64))
f = t.merge(fc[["read_ordinal", "status", "nohit_route"]].rename(columns={"status": "s8"}), on="read_ordinal", how="left")
f["fate"] = np.where(f.status == "RECRUITED", "S6_RECRUITED",
                     np.where(f.s8 == "no_hit", "S8_NOHIT_" + f.nohit_route.fillna("NA").astype(str),
                              "S8_" + f.s8.fillna("NA").astype(str)))
f = f.merge(pf, on="read_ordinal", how="left")
pm = pd.read_csv(f"{P}/pool/pool_map.tsv.gz", sep="\t", header=None, names=["read", "contig"], dtype=str)
pm["read_ordinal"] = pm.read.str.lstrip("r").str.split("/").str[0].astype(np.int64)
mapped = set(pm.read_ordinal)
f["mapped"] = f.read_ordinal.isin(mapped)

# runs, scores, KEEP bins
idx = scored_index(P)
runs = {}
for c in reasm_cells():
    for sel in ("D5", "D3", "CG"):
        if sel == "CG":
            path, kind, src = f"{P}/cg/{c['cell']}/c2b.tsv", "cg", c["cell"]
            if not os.path.exists(f"{P}/cg/{c['cell']}/selection.tsv"):
                continue
        else:
            src = f"{c['cell']}_{sel}"; kind = "das"
            if not os.path.exists(f"{P}/das/{src}/run.txt") or "rc=0" not in open(f"{P}/das/{src}/run.txt").read():
                continue
            path = f"{P}/das/{src}/{S}_DASTool_contig2bin.tsv"
        tt = c2b(path)
        h = idx[(idx.kind == kind) & (idx.source == src)].set_index("bin")
        rows = [dict(cell=c["cell"], seed=c["seed"], sel=sel, bin=b, hash=h.at[b, "hash"], bp=int(h.at[b, "bp"]),
                     completeness=h.at[b, "completeness"], contamination=h.at[b, "contamination"],
                     gunc_pass=h.at[b, "gunc_pass"], mqp=bool(h.at[b, "mqp"]), hq=bool(h.at[b, "hq"]),
                     keep=bool(h.at[b, "keep"]), contigs=frozenset(g.c)) for b, g in tt.groupby("b")]
        runs[(c["cell"], sel)] = pd.DataFrame(rows)


def skani(qh, refs, outf):
    if not qh or not refs:
        return pd.DataFrame(columns=["hash", "ref", "ANI", "AFq", "AFr"])
    open(f"{E}/ql.txt", "w").writelines(f"{P}/bins/fa/{h}.fa\n" for h in qh)
    open(f"{E}/rl.txt", "w").writelines(f"{p}\n" for p in refs.values())
    subprocess.run([SKANI, "dist", "--ql", f"{E}/ql.txt", "--rl", f"{E}/rl.txt", "-t", str(TH), "-o", outf],
                   check=True, stderr=open(outf + ".log", "w"))
    sk = pd.read_csv(outf, sep="\t"); p2r = {p: n for n, p in refs.items()}
    return pd.DataFrame({"hash": sk.Query_file.map(lambda x: os.path.basename(x)[:-3]), "ref": sk.Ref_file.map(p2r),
                         "ANI": sk.ANI, "AFq": sk.Align_fraction_query, "AFr": sk.Align_fraction_ref})


def same(d):
    return d[(d.ANI >= 95) & ((d.AFq >= 50) | (d.AFr >= 50))]


allb = pd.concat(runs.values(), ignore_index=True) if runs else pd.DataFrame()
kh = sorted(set(allb.loc[allb.keep, "hash"])) if len(allb) else []
rs0 = pd.read_csv(f"{P0}/frozen/refine_summary.tsv", sep="\t", dtype={"mag": str})
refs = {m: f"{RUN0}/final/bins/{m}.fa" for m in rs0.mag}
b0 = pd.read_csv(f"{P0}/eval/bins.tsv", sep="\t", low_memory=False)
g0 = sorted(set(b0.loc[b0.cls.isin(["new", "rescue"]), "hash"]))
refs.update({f"rebin_gain:{h}": f"{P0}/bins/fa/{h}.fa" for h in g0})
sk = same(skani(kh, refs, f"{E}/skani_vs_mags_and_gains.tsv"))
kept0 = set(rs0.loc[rs0.keep_final == 1, "mag"])
rel = {}
for h, g in sk.groupby("hash"):
    rel[h] = dict(kept=";".join(sorted(set(g.ref) & kept0)), failed=";".join(sorted(set(g.ref) - kept0 - set(r for r in g.ref if r.startswith("rebin_gain:")))),
                  rebin_gain=";".join(sorted(r for r in g.ref if r.startswith("rebin_gain:"))))
bins_rows, run_rows = [], []
for (cell, sel), r in runs.items():
    for _, x in r.iterrows():
        rr = rel.get(x.hash, dict(kept="", failed="", rebin_gain=""))
        nb = int(sum(new_bp.get(c, 0) for c in x.contigs))
        cls = ""
        if x.keep:
            cls = "dup_kept" if rr["kept"] else ("dup_failed" if rr["failed"] else ("dup_rebin_gain" if rr["rebin_gain"] else "new_organism"))
        bins_rows.append(dict(cell=cell, seed=x.seed, sel=sel, bin=x.bin, hash=x.hash, bp=x.bp, new_seq_bp=nb,
                              completeness=x.completeness, contamination=x.contamination, gunc_pass=x.gunc_pass,
                              mqp=x.mqp, hq=x.hq, keep=x.keep, cls=cls, **{f"sp_{k}": v for k, v in rr.items()}))
    kb = r[r.keep]
    kc = set().union(*kb.contigs) if len(kb) else set()
    in_keep = set(pm.loc[pm.contig.isin(kc), "read_ordinal"])
    f[f"in_keep_{cell}_{sel}"] = f.read_ordinal.isin(in_keep)
bins = pd.DataFrame(bins_rows)
for (cell, sel), r in runs.items():
    b = bins[(bins.cell == cell) & (bins.sel == sel)]
    run_rows.append(dict(cell=cell, sel=sel, bins=len(r), mqp=int(r.mqp.sum()), hq=int(r.hq.sum()), keep=int(r.keep.sum()),
                         new_organisms=int((b.cls == "new_organism").sum()), dup_kept=int((b.cls == "dup_kept").sum()),
                         dup_failed=int((b.cls == "dup_failed").sum()), dup_rebin_gain=int((b.cls == "dup_rebin_gain").sum()),
                         keep_bp=int(b.loc[b.keep, "bp"].sum()), keep_new_seq_bp=int(b.loc[b.keep, "new_seq_bp"].sum()),
                         pool_pairs_in_keep=int(f[f"in_keep_{cell}_{sel}"].sum())))
fate_tab = f.groupby("fate").agg(pairs=("read_ordinal", "size"), mapped=("mapped", "sum"),
                                 **{f"keep_{c}_{s}": (f"in_keep_{c}_{s}", "sum") for c, s in runs}).reset_index()
fate_tab["mapped_frac"] = (fate_tab.mapped / fate_tab.pairs).round(4)
fate_tab.to_csv(f"{E}/pool_fates.tsv", sep="\t", index=False)
pd.crosstab(f.fate_format2, f.fate).to_csv(f"{E}/fate_format2_vs_post_l3.tsv", sep="\t")
bins.to_csv(f"{E}/bins.tsv", sep="\t", index=False)
pd.DataFrame(run_rows).to_csv(f"{E}/runs.tsv", sep="\t", index=False)
out["pool_pairs"] = int(len(f)); out["pool_pairs_mapped"] = int(f.mapped.sum())
json.dump(out, open(f"{E}/summary.json", "w"), indent=1)
print(json.dumps(out)); print(fate_tab.to_string(index=False)); print(pd.DataFrame(run_rows).to_string(index=False))
