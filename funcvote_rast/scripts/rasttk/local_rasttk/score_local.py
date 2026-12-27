#!/usr/bin/env python
"""Score local RASTtk (rootless podman on poplar) with score_venues.py's own definitions.
proteins mode: local vs BV-BRC, and vs the SEED server's A3 (same input, same stages plus phage+similarity).
contigs mode : local vs BV-BRC and vs the SEED server's B1, matched by protein MD5.
usage: score_local.py [gid ...] (default: every genome with an output); writes local_rasttk/scores_local.json"""
import collections, glob, gzip, hashlib, json, os, sys
B = os.path.expanduser("~/prfba_funcvote/venue_pilot"); O = f"{B}/local_rasttk/out"
src = open(f"{B}/scripts/score_venues.py").read(); exec(src[:src.index('ids = [l.split')])   # definitions only
md5 = lambda s: hashlib.md5(s.upper().rstrip("*").encode()).hexdigest()
def load(p): return json.load(gzip.open(p)) if os.path.exists(p) else None
def blank(s): return not (s or "").strip()
tot = collections.defaultdict(collections.Counter); per = {}
extra = collections.defaultdict(collections.Counter); ex = collections.defaultdict(list)
gids = sys.argv[1:] or sorted({os.path.basename(p).rsplit(".", 3)[0] for p in glob.glob(f"{O}/*.gto.json")})
for g in gids:
    inp = load(f"{B}/inputs/{g}.proteins.json.gz"); per[g] = {}
    bv = {r["patric_id"]: r for r in inp["rows"]}; by = {}
    for r in inp["rows"]:
        if r.get("aa_sequence_md5"): by.setdefault(r["aa_sequence_md5"], r)
    p = f"{O}/{g}.proteins.gto.json"
    if os.path.exists(p):
        L = {f["id"]: f.get("function") for f in json.load(open(p))["features"]}
        a = load(f"{B}/out/A3/{g}.json.gz"); A = {f["id"]: f.get("function") for f in a["features"]} if a else {}
        n_ = load(f"{B}/out/A3n/{g}.json.gz"); An = {f["id"]: f.get("function") for f in n_["features"]} if n_ else {}
        for tag, F in (("local_proteins_vs_bvbrc", L), ("seedA3_vs_bvbrc", A), ("seedA3_realname_vs_bvbrc", An)):
            if not F: continue
            c = ladder([(bv[i]["product"], f) for i, f in F.items() if i in bv and not hyp(bv[i].get("product"))]); tot[tag] += c; per[g][tag] = rate(c)
        if A:
            x = extra["local_vs_A3"]
            for i, f in A.items():
                l = L.get(i); x["n"] += 1
                if hyp(f) and hyp(l): x["both_unnamed"] += 1
                elif hyp(l): x["only_seed_names"] += 1; ex["only_seed_names"].append((g, i, f))
                elif hyp(f): x["only_local_names"] += 1; ex["only_local_names"].append((g, i, l))
                elif f.strip() == l.strip(): x["same_name"] += 1
                else: x["different_name"] += 1; ex["different_name"].append((g, i, f, l))
    p = f"{O}/{g}.contigs.gto.json"
    if os.path.exists(p):
        fs = [f for f in json.load(open(p))["features"] if f.get("type") in ("CDS", "peg") and f.get("protein_translation")]
        b1 = load(f"{B}/out/B1/{g}.json.gz"); b1c = [f for f in b1["features"] if f["type"] in ("CDS", "peg")] if b1 else []
        L = [(md5(f["protein_translation"]), f.get("function")) for f in fs]; S = [(f["protein_md5"], f.get("function")) for f in b1c]
        for tag, F in (("local_contigs_vs_bvbrc", L), ("seedB1_vs_bvbrc", S)):
            if not F: continue
            c = ladder([(by[m]["product"], f) for m, f in F if m in by and not hyp(by[m].get("product"))]); tot[tag] += c
            per[g][tag] = {**rate(c), "cds": len(F), "md5_in_bvbrc": sum(m in by for m, _ in F), "bvbrc_cds": len(inp["rows"])}
        ms, ml = {m for m, _ in S}, {m for m, _ in L}
        per[g]["gene_calls_local_vs_B1"] = {"local": len(ml), "B1": len(ms), "shared": len(ml & ms)}
        for f in b1c:
            if f.get("family_assignments") is None: continue
res = {"pooled": {k: rate(c) for k, c in tot.items()}, "local_vs_A3": dict(extra["local_vs_A3"]), "examples": {k: v[:12] for k, v in ex.items()}, "per_genome": per}
json.dump(res, open(f"{B}/local_rasttk/scores_local.json", "w"), indent=1)
print(json.dumps({k: res[k] for k in ("pooled", "local_vs_A3", "examples")}, indent=0)); print(json.dumps(per, indent=0))
