"""skeptic1 step 5: exhaustive edlib HW (no prefilter) of focal full-length 16S and query amplicons vs all 8,872 panel 16S.
identity = 1 - editDistance/len(query)  (equals the stored hits' edlib_identity field; checked on 8 pairs).
usage: s5_nearest.py JOBFILE OUTFILE   (JOBFILE: json list of [kind, key, src_gid, fold])"""
import sys, os, json, gzip
import edlib
S = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2/verify/skeptic1")
P = json.load(gzip.open(os.path.join(S, "panel16s.json.gz")))
dm = {str(k): v[0] for k, v in json.load(open(os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/out/domain_map.json")))["taxids"].items()}
gs, seqs, g2fold, g2grp = P["genome_seq"], P["seqs"], P["g2fold"], P["g2grp"]
dom = {g: dm.get(str(int(g.split(".")[0]))) for g in gs}
jobs = json.load(open(sys.argv[1]))
out = {}
G = sorted(gs)
TS = [(g, seqs[gs[g]]) for g in G]
for kind, key, src, fold in jobs:
    q = seqs[gs[key]] if kind == "genome" else P["queries"][key]
    L = len(q)
    res = []
    for g, t in TS:
        if g == src:
            continue
        d = edlib.align(q, t, mode="HW", task="distance")["editDistance"]
        res.append((round(1 - d / L, 4), g))
    res.sort(reverse=True)
    def best(filt):
        for i, g in res:
            if filt(g):
                return [g, i]
        return None
    rec = {"kind": kind, "src": src, "fold": fold, "qlen": L}
    for D in ("Archaea", "Bacteria"):
        rec[f"near_{D}_panel"] = best(lambda g, D=D: dom[g] == D)
        rec[f"near_{D}_infold"] = best(lambda g, D=D: dom[g] == D and g2fold[g] != fold)
        rec[f"near_{D}_notgroup"] = best(lambda g, D=D: dom[g] == D and g2grp[g] != g2grp[src])
        rec[f"n_{D}_ge0865_panel"] = sum(1 for i, g in res if dom[g] == D and i >= 0.865)
        rec[f"n_{D}_ge0865_infold"] = sum(1 for i, g in res if dom[g] == D and i >= 0.865 and g2fold[g] != fold)
    rec["top10_panel"] = [[g, i, dom[g], g2fold[g], g2grp[g]] for i, g in res[:10]]
    rec["top10_infold"] = [[g, i, dom[g]] for i, g in res if g2fold[g] != fold][:10]
    out[f"{kind}:{key}"] = rec
json.dump(out, open(sys.argv[2], "w"))
