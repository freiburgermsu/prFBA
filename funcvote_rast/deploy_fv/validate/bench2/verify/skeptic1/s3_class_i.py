"""skeptic1 step 3: class (i)/(ii) hit-level checks from the stored hit lists (top 100), domain from domain_map."""
import json, gzip, os
from collections import Counter
B = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2")
S = os.path.join(B, "verify", "skeptic1")
dm = {str(k): v[0] for k, v in json.load(open(os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/out/domain_map.json")))["taxids"].items()}
H = {}
for f in range(5):
    H.update(json.load(gzip.open(os.path.join(S, "hits", f"f{f}.json.gz"))))
r1 = json.load(open(os.path.join(S, "s1_classes.json")))
dom = lambda gid: dm.get(str(int(str(gid).split(".")[0])))
names = {}
for m, rec in H.items():
    for h in rec["hits"]:
        names.setdefault(h[3], (h[5], h[8], h[9]))
out = {}
def detail(m):
    rec = H[m]; hs = rec["hits"]
    ds = [dom(h[3]) for h in hs]
    nb = sum(d == "Bacteria" for d in ds); na = sum(d == "Archaea" for d in ds)
    nbg = len({h[3] for h, d in zip(hs, ds) if d == "Bacteria"}); nag = len({h[3] for h, d in zip(hs, ds) if d == "Archaea"})
    loser = "Bacteria" if na > nb else "Archaea"
    kept = [h for h, d in zip(hs, ds) if d != loser]
    drop = [h for h, d in zip(hs, ds) if d == loser]
    return {"n_hits": len(hs), "bact_hits": nb, "arch_hits": na, "bact_genomes": nbg, "arch_genomes": nag,
            "rank1": [hs[0][3], hs[0][5], ds[0], hs[0][1]],
            "dropped": [[h[0], h[3], h[5], h[1]] for h in drop][:5],
            "first_kept_identity": kept[0][1] if kept else None,
            "max_kept_identity": max(h[1] for h in kept) if kept else None,
            "max_kept_edlib_identity": max((h[2] or 0) for h in kept) if kept else None,
            "n_kept_ge_0865": sum(h[1] >= 0.865 for h in kept),
            "top3_kept": [[h[0], h[3], h[5], h[1], h[8], h[9]] for h in kept[:3]],
            "best_identity_record": rec["best_identity"]}
for cls in ("class_i_rows", "class_ii_rows"):
    out[cls] = {}
    for row in r1[cls]:
        m = row["md5"]
        d = detail(m); d["src"] = row["src"]; d["src_name"] = names.get(row["src"]); d["region"] = row["region"]
        d["rep_after_names"] = [[g, names.get(g)] for g in row["s_reps_a"]]
        out[cls][m] = d
        print(cls, m[:8], row["src"], row["region"], json.dumps(d)[:900])
# names of focal genomes as they appear in any hit list (organism field)
focal = ["3037984.259", "3045160.94", "2026764.511", "3024410.26", "2080303.83", "2250530.17", "2830916.16", "1507183.4",
         "2014372.8", "2013767.3", "2599821.18", "2691038.6", "35749.83", "2480821.142", "2234.7"]
out["names"] = {g: names.get(g) for g in focal}
for g in focal:
    print(g, names.get(g), dom(g))
json.dump(out, open(os.path.join(S, "s3_class_i_ii.json"), "w"), indent=1)
