"""Step-7 keys whose files differ between rf_merged and rf_splitcheck: the declared rule (first FF check):
byte-equal genome, genome object and taxonomy files, and provenance equal as JSON. Reads only."""
import hashlib, json, os, sys
a, b, out = sys.argv[1:4]
res = json.load(open(os.path.join(os.path.dirname(out), "compare_prelim_before_poplar.json")))["results"]
g = [r for r in res if r["table"] == "fragments/synth genomes"][0]
def files(run, k):
    s = os.path.join(run, "fragments", "synth")
    return {rel: os.path.join(s, rel) for rel in (f"{k}.json", f"genome_objects/{k}.json", f"taxonomies/{k}.json", f"provenance/{k}.json")}
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
# every key both runs have, whose four files are not all the same inode
keys = sorted(f[:-5] for f in os.listdir(os.path.join(b, "fragments", "synth", "provenance")) if f.endswith(".json") and os.path.exists(os.path.join(b, "fragments", "synth", f)))
rows = []
for k in keys:
    fa, fb = files(a, k), files(b, k)
    if all(os.path.exists(p) for p in fa.values()) and all(os.path.samefile(fa[r], fb[r]) for r in fa):
        continue
    r = {"key": k}
    for rel in fa:
        kind = rel.split("/")[0] if "/" in rel else "genome"
        if kind == "provenance":
            r[kind] = "json_equal" if json.load(open(fa[rel])) == json.load(open(fb[rel])) else "json_differs"
            r["provenance_bytes_equal"] = sha(fa[rel]) == sha(fb[rel])
        else:
            r[kind] = "bytes_equal" if sha(fa[rel]) == sha(fb[rel]) else "bytes_differ"
    r["rule_met"] = r["genome"] == r["genome_objects"] == r["taxonomies"] == "bytes_equal" and r["provenance"] == "json_equal"
    rows.append(r)
json.dump({"n_not_linked": len(rows), "n_rule_met": sum(r["rule_met"] for r in rows), "expected_from_compare": g["both_differ"], "keys": rows}, open(out, "w"), indent=1)
print(f"{len(rows)} keys not linked by both runs; rule met for {sum(r['rule_met'] for r in rows)}")
for r in rows: print(r)
