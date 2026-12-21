"""CG selection (CheckM2 + GUNC pick, PREDECLARE.md section 4) for one cell. Candidates: the cell's raw bins >= 250 kb.
Eligible: completeness >= 50, contamination < 10, GUNC pass. Ranked by Q = completeness - 5 x contamination, then more
bp, then name (set|bin). Walking the ranking, a bin is accepted if <= 10% of its bp is already in accepted bins;
shared contigs stay with the earlier bin. Writes cg/<CELL>/selection.tsv (every eligible candidate) and
cg/<CELL>/c2b.tsv (accepted bins after trimming; bin name CELL.cgNNN). usage: cg_select.py S CELL"""
import os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scores import ROOT, c2b, lengths, scored_index
from cells import cells

S, CELL = sys.argv[1], sys.argv[2]
P = f"{ROOT}/{S}"
cl = {c["cell"]: c for c in cells(S)}[CELL]
ln = lengths(P)
idx = scored_index(P)
cand = idx[(idx.kind == "raw") & idx.source.isin(cl["sets"])].copy()
assert cand.completeness.notna().all(), "candidates without CheckM2"
el = cand[(cand.completeness >= 50) & (cand.contamination < 10) & (cand.gunc_pass == True)].copy()
el["Q"] = el.completeness - 5 * el.contamination
el["name"] = el.source + "|" + el.bin
el = el.sort_values(["Q", "bp", "name"], ascending=[False, False, True]).reset_index(drop=True)
members = {}
for st in cl["sets"]:
    t = c2b(f"{P}/c2b/{st}.tsv")
    for b, g in t.groupby("b"):
        members[f"{st}|{b}"] = list(g.c)
taken, acc, sel = set(), [], []
for i, r in el.iterrows():
    cs = members[r["name"]]
    ov = sum(int(ln[c]) for c in cs if c in taken)
    frac = ov / r.bp
    ok = frac <= 0.10
    keep = [c for c in cs if c not in taken] if ok else []
    nm = f"{CELL}.cg{len(acc) + 1:03d}" if ok else ""
    sel.append(dict(rank=i + 1, name=r["name"], hash=r.hash, bp=int(r.bp), completeness=r.completeness,
                    contamination=r.contamination, Q=round(r.Q, 3), overlap_bp=int(ov), overlap_frac=round(frac, 4),
                    accepted=ok, cg_bin=nm, trimmed_bp=int(sum(int(ln[c]) for c in keep))))
    if ok:
        acc += [(c, nm) for c in keep]
        taken.update(keep)
O = f"{P}/cg/{CELL}"
os.makedirs(O, exist_ok=True)
pd.DataFrame(sel).to_csv(f"{O}/selection.tsv", sep="\t", index=False)
pd.DataFrame(acc, columns=["c", "b"]).to_csv(f"{O}/c2b.tsv", sep="\t", header=False, index=False)
s = pd.DataFrame(sel)
print(f"{S} {CELL}: {len(cand)} candidates, {len(el)} eligible, {int(s.accepted.sum()) if len(s) else 0} accepted, "
      f"{int((s.accepted & (s.overlap_bp > 0)).sum()) if len(s) else 0} trimmed")
