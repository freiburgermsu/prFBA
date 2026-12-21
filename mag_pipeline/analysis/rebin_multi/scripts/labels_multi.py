"""Post-L3 credit labels of every contig >= 1 kb (PREDECLARE.md section 1 and 6), from a snapshot taken after the
sample's L3 "gate ok" (all 39 gate ok, 2026-12-21 2:29 AM CST; results 883bfba). Copies the run's label sources into
multi/S/labels_src/ with SHA256SUMS, then writes multi/S/labels.parquet (contig, length, mag, keep_final, category).
Categories, later rules winning: RESIDUAL (step-8 no hit, not credited, no clearinghouse call) < RESIDUAL_CH (no hit,
clearinghouse species or genus call) < RESIDUAL_A1 (no hit, A1-credited under the 12-20 rule) < S8_UNCLUSTERED <
S8_GREEDY < S7_OWN < S6_RECRUITED < MAG_FAILED (final MAG, keep_final 0) < MAG_KEPT (keep_final 1).
usage: labels_multi.py S"""
import hashlib, os, shutil, subprocess, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scores import ROOT, lengths
import json

S = sys.argv[1]
P = f"{ROOT}/{S}"
RUN = json.load(open(f"{P}/prep_info.json"))["run"]
SRC = {"fragment_clusters.parquet": "greedy/fragment_clusters.parquet", "a1_fragments.parquet": "greedy/a1_fragments.parquet",
       "routing.tsv": "fragments/routing.tsv", "contig_assignments.tsv": "recruit/contig_assignments.tsv",
       "contig_calls.tsv": "clearinghouse/contig_calls.tsv"}
W = f"{P}/labels_src"
if not os.path.exists(f"{W}/SHA256SUMS"):
    os.makedirs(W, exist_ok=True)
    for k, rel in SRC.items():
        shutil.copy2(f"{RUN}/{rel}", f"{W}/{k}")
    subprocess.run(f"cd {W} && sha256sum {' '.join(SRC)} > SHA256SUMS", shell=True, check=True)
    with open(f"{W}/SOURCE.txt", "w") as fh:
        fh.write(f"copied from {RUN} after L3 gate ok (all 39), 2026-12-21; results commit 883bfba\n")


def strip(n):
    return n.split("|", 1)[1] if "|" in n else n


ln = lengths(P)
L = pd.DataFrame({"contig": ln.index, "length": ln.values})
mem = pd.read_csv(f"{P}/frozen/membership.tsv", sep="\t", dtype=str)
rs = pd.read_csv(f"{P}/frozen/refine_summary.tsv", sep="\t", dtype={"mag": str})
L["mag"] = L.contig.map(dict(zip(mem.original_contig, mem.mag)))
L["keep_final"] = L.mag.map(rs.set_index("mag")["keep_final"])
ca = pd.read_csv(f"{W}/contig_assignments.tsv", sep="\t", dtype=str)
ca["oc"] = ca.contig.map(strip)
s6 = ca.drop_duplicates("oc").set_index("oc")["status"]
rt = pd.read_csv(f"{W}/routing.tsv", sep="\t", dtype=str)
rt["oc"] = rt.fragment.map(strip)
s7 = rt.drop_duplicates("oc").set_index("oc")["route"]
fc = pd.read_parquet(f"{W}/fragment_clusters.parquet", columns=["fragment", "kind", "status", "nohit_route"])
fc = fc[fc.kind == "contig"].copy()
fc["oc"] = fc.fragment.map(strip)
fc = fc.drop_duplicates("oc").set_index("oc")
cc = pd.read_csv(f"{W}/contig_calls.tsv", sep="\t", dtype=str)
cc["oc"] = cc.contig.map(strip)
ch = cc.drop_duplicates("oc").set_index("oc")["clearinghouse"]
L["s6"] = L.contig.map(s6).fillna("")
L["s7"] = L.contig.map(s7).fillna("")
L["s8"] = L.contig.map(fc["status"]).fillna("")
L["route"] = L.contig.map(fc["nohit_route"]).fillna("")
L["ch"] = L.contig.map(ch).fillna("")
cat = np.full(len(L), "OTHER", dtype=object)
nohit = L.s8.eq("no_hit")
order = [(nohit, "RESIDUAL"), (nohit & L.ch.isin(["species", "genus"]), "RESIDUAL_CH"),
         (nohit & L.route.eq("a1_credited"), "RESIDUAL_A1"), (L.s8.eq("unclustered"), "S8_UNCLUSTERED"),
         (L.s8.eq("clustered"), "S8_GREEDY"), (L.s7.eq("own_genome"), "S7_OWN"),
         (L.s6.isin(["RECRUITED", "CLUSTER_CREDIT"]), "S6_RECRUITED"),
         (L.mag.notna() & L.keep_final.eq(0), "MAG_FAILED"), (L.mag.notna() & L.keep_final.eq(1), "MAG_KEPT")]
for m, nm in order:
    cat[m.to_numpy()] = nm
L["category"] = cat
L[["contig", "length", "mag", "keep_final", "s6", "s7", "s8", "route", "ch", "category"]].to_parquet(f"{P}/labels.parquet")
g = L.groupby("category").agg(n=("contig", "size"), bp=("length", "sum"))
print(S, g.to_dict("index"))
