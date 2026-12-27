"""skeptic1 step 7: taxdump lineage (phylum/class) for panel taxids; EC-content nearest neighbours (panel EC cache)."""
import json, gzip, os, statistics as st, random
from collections import Counter
S = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2/verify/skeptic1")
BD = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
WT = os.path.expanduser("~/Documents/prFBA-fvdom")
P = json.load(gzip.open(os.path.join(S, "panel16s.json.gz")))
gn, g2grp, g2fold = P["gname"], P["g2grp"], P["g2fold"]
dm = {str(k): v[0] for k, v in json.load(open(os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/out/domain_map.json")))["taxids"].items()}
panel = sorted(g2grp)
dom = {g: dm.get(str(int(g.split(".")[0]))) for g in panel}
# taxdump
parent, rank = {}, {}
with open(os.path.join(WT, "nodes.dmp")) as fh:
    for line in fh:
        p = line.split("\t|\t")
        parent[p[0]] = p[1]; rank[p[0]] = p[2]
need = set()
lin = {}
for g in panel:
    t = g.split(".")[0]; L = {}
    seen = 0
    while t in parent and seen < 100:
        if rank[t] in ("phylum", "class", "order", "family", "genus"):
            L[rank[t]] = t
        if parent[t] == t:
            break
        t = parent[t]; seen += 1
    lin[g] = L
    need.update(L.values())
names = {}
with open(os.path.join(WT, "names.dmp")) as fh:
    for line in fh:
        p = line.split("\t|\t")
        if p[0] in need and p[3].startswith("scientific name"):
            names[p[0]] = p[1]
L2 = {g: {r: names.get(t) for r, t in L.items()} for g, L in lin.items()}
res = {}
r1 = json.load(open(os.path.join(S, "s1_classes.json")))
wb = sorted(r1["wrong_both_src_counts"])
res["wb_phyla"] = dict(Counter(L2[g].get("phylum") for g in wb).most_common())
arch_cls = [g for g in panel if L2[g].get("class") == "Archaeoglobi"]
res["archaeoglobi_panel"] = [(g, gn[g], g2fold[g], g2grp[g]) for g in arch_cls]
res["archaeoglobi_n"] = len(arch_cls)
oth = [g for g in arch_cls if g not in ("2250530.17", "2830916.16")]
res["archaeoglobi_other_n"] = len(oth)
res["archaeoglobi_other_fold2_refs"] = sum(g2fold[g] != 2 for g in oth)
res["fold2_archaeal_refs"] = sum(1 for g in panel if dom[g] == "Archaea" and g2fold[g] != 2)
res["grp01511"] = sorted(g for g in panel if g2grp[g] == "grp01511")
res["grp01779"] = sorted(g for g in panel if g2grp[g] == "grp01779")
res["grp01034"] = sorted(g for g in panel if g2grp[g] == "grp01034")
res["grp00664"] = sorted(g for g in panel if g2grp[g] == "grp00664")
res["grp00276"] = sorted(g for g in panel if g2grp[g] == "grp00276")
res["lineages_focal"] = {g: L2[g] for g in ["2250530.17", "2830916.16", "1507183.4", "2234.7", "3024410.26", "2080303.83", "3037984.259", "3045160.94", "2026764.511", "2013767.3", "2014372.8", "113653.26", "1621989.13"]}
# EC content
E0 = json.load(open(os.path.join(BD, "_cache_panel_ec.json")))
E = {g: set(E0[g]["ec"]) for g in panel if g in E0 and E0[g].get("ec") is not None}
res["ec_genomes"] = len(E)
def f1(a, b):
    A, B = E[a], E[b]
    return 2 * len(A & B) / (len(A) + len(B)) if (A or B) else 0.0
pairs = [("3037984.259", "3024410.26"), ("3045160.94", "3024410.26"), ("3037984.259", "3107054.7"), ("3045160.94", "3107054.7"),
         ("2026764.511", "2080303.83"), ("2250530.17", "2234.7"), ("2250530.17", "1507183.4"), ("2250530.17", "1621989.13"),
         ("1507183.4", "2234.7"), ("2830916.16", "1507183.4"), ("2830916.16", "1621989.13"), ("2830916.16", "2234.7")]
res["pair_f1"] = {f"{a}|{b}": round(f1(a, b), 4) for a, b in pairs}
res["ec_sizes"] = {g: len(E.get(g, ())) for g in ["3024410.26", "2080303.83", "3037984.259", "3045160.94", "2026764.511", "2250530.17", "2830916.16", "1507183.4", "2234.7", "3107054.7", "1621989.13"]}
# EC nearest neighbours by F1 over the whole panel, split by domain
def ecnn(g, k=5):
    sc = sorted(((f1(g, h), h) for h in E if h != g), reverse=True)
    top = [(round(s, 4), h, gn[h], dom[h]) for s, h in sc[:k]]
    bA = next((round(s, 4), h, gn[h]) for s, h in sc if dom[h] == "Archaea")
    bB = next((round(s, 4), h, gn[h]) for s, h in sc if dom[h] == "Bacteria")
    domtop20 = Counter(dom[h] for s, h in sc[:20])
    return {"top5": top, "best_archaeal": bA, "best_bacterial": bB, "top20_domains": dict(domtop20)}
res["ec_nn"] = {g: ecnn(g) for g in ["3024410.26", "2080303.83", "2250530.17", "2830916.16", "1507183.4", "2691038.6", "35749.83", "2480821.142"]}
# random bacteria distribution vs the Bathyarchaeia truths (their 90th-percentile statement)
rng = random.Random(20261225)
bact = sorted(g for g in E if dom[g] == "Bacteria")
smp = rng.sample(bact, 500)
for t in ("3037984.259", "3045160.94", "2026764.511"):
    v = sorted(f1(t, b) for b in smp)
    res[f"rand_bact_vs_{t}"] = {"median": round(st.median(v), 4), "p90": round(v[int(0.9 * len(v))], 4), "max": round(v[-1], 4)}
    arch = sorted(g for g in E if dom[g] == "Archaea" and g != t)
    va = sorted(f1(t, a) for a in arch)
    res[f"all_arch_vs_{t}"] = {"median": round(st.median(va), 4), "p90": round(va[int(0.9 * len(va))], 4), "max": round(va[-1], 4)}
# wrong-both genomes: is their EC content archaeal-like? best EC neighbour domain
wbn = {}
for g in wb:
    if g in E:
        n = ecnn(g, 5)
        wbn[g] = {"best_A": n["best_archaeal"][0], "best_B": n["best_bacterial"][0], "top20": n["top20_domains"]}
res["wb_ec_archaeal_nearer"] = sum(v["best_A"] > v["best_B"] for v in wbn.values())
res["wb_ec_n"] = len(wbn)
res["wb_ec_rows"] = wbn
json.dump(res, open(os.path.join(S, "s7_tax_ec.json"), "w"), indent=1)
for k, v in res.items():
    if k not in ("wb_ec_rows",):
        print(k, json.dumps(v)[:1500])
