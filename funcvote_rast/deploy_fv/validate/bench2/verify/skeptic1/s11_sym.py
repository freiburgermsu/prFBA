"""skeptic1 step 11: robustness. (a) full-length nearest-domain with the SHORTER sequence as the HW query (direction-free);
(b) amplicon jobs re-run excluding EVERY genome carrying the md5 (and their groups for notgroup).
usage: s11_sym.py CHUNK NCHUNK OUT"""
import sys, os, json, gzip
import edlib
import pandas as pd
S = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2/verify/skeptic1")
P = json.load(gzip.open(os.path.join(S, "panel16s.json.gz")))
dm = {str(k): v[0] for k, v in json.load(open(os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/out/domain_map.json")))["taxids"].items()}
gs, seqs, g2fold, g2grp = P["genome_seq"], P["seqs"], P["g2fold"], P["g2grp"]
dom = {g: dm.get(str(int(g.split(".")[0]))) for g in gs}
ch, nch, outp = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
G = sorted(gs)
jobs = []
for i in range(4):
    jobs += json.load(open(os.path.join(S, f"jobs_{i}.json")))
jobs = sorted(jobs)[ch::nch]
df = pd.read_parquet(os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2/out/cells_joined_d100.parquet"), columns=["md5", "src", "fold"])
carriers = df.groupby("md5").src.apply(lambda s: sorted(set(s))).to_dict()
out = {}
for kind, key, src, fold in jobs:
    if kind == "genome":
        q = seqs[gs[key]]; excl = {key}
    else:
        q = P["queries"][key]; excl = set(carriers[key])
    grps = {g2grp[g] for g in excl}
    res = []
    for g in G:
        if g in excl:
            continue
        t = seqs[gs[g]]
        if kind == "genome" and len(t) < len(q):
            i = 1 - edlib.align(t, q, mode="HW", task="distance")["editDistance"] / len(t)
        else:
            i = 1 - edlib.align(q, t, mode="HW", task="distance")["editDistance"] / len(q)
        res.append((round(i, 4), g))
    res.sort(reverse=True)
    def best(f):
        return next(([g, i] for i, g in res if f(g)), None)
    rec = {"kind": kind, "src": src, "fold": fold, "carriers": sorted(excl)}
    for D in ("Archaea", "Bacteria"):
        rec[f"near_{D}_panel"] = best(lambda g, D=D: dom[g] == D)
        rec[f"near_{D}_infold"] = best(lambda g, D=D: dom[g] == D and g2fold[g] != fold)
        rec[f"near_{D}_notgroup"] = best(lambda g, D=D: dom[g] == D and g2grp[g] not in grps)
        rec[f"near_{D}_panel_noncontam"] = best(lambda g, D=D: dom[g] == D and g not in ("3024410.26", "2080303.83"))
        rec[f"n_{D}_ge0865_panel"] = sum(1 for i, g in res if dom[g] == D and i >= 0.865)
    out[f"{kind}:{key}"] = rec
json.dump(out, open(outp, "w"))
