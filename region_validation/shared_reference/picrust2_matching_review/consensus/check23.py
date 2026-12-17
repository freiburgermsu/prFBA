"""Blocking checks 2 and 3 (advisor, 2026-12-11), on the GEM flux harness's 200 truth genomes.
2. Share of template-role functions in each truth genome that come ONLY from features without a PGFam.
3. U pgfam_rxn over the truth genome's PGFams vs the stored truth draft's gene-associated reactions.
CPU only. Reads gem_flux_validation read-only."""
import gzip, json, os, sys, statistics as st
import orjson
REPO = "/home/freiburger/Documents/prFBA"
sys.path.insert(0, "/home/freiburger/Documents/ModelSEEDpy-c2e31a0")
from modelseedpy.core.msbuilder import normalize_role
GF = f"{REPO}/gem_flux_validation"
TPL = "/home/freiburger/Documents/ModelSEEDTemplates-c12run/templates/v7.0/"
TF = {"gramneg": "GramNegModelTemplateV7.json", "grampos": "GramPosModelTemplateV7.json", "archaea": "ArchaeaTemplateV6.json"}
roles = {}
for k, f in TF.items():
    d = json.load(open(TPL + f))
    roles[k] = {normalize_role(r["name"]) for r in d["roles"]}
plan = json.load(open(f"{GF}/data/main/plan.json"))["organisms"]
maps = orjson.loads(open(f"{REPO}/region_validation_d100/picrust2_comparison/data/function_maps.json", "rb").read())
prx = maps["pgfam_rxn"]
out = []
for gid, o in sorted(plan.items()):
    gd = json.load(open(f"{REPO}/bvbrc_cache/kbase_genome_cache/{gid}.json"))
    fn_pg, fn_nopg, pgs = set(), set(), set()
    for ft in gd["features"]:
        pg = ft.get("pgfam_id")
        for fn in ft.get("functions") or []:
            if not fn: continue
            (fn_pg if pg else fn_nopg).add(fn)
        if pg: pgs.add(pg)
    R = roles[o["template"]]
    role_fn = {f for f in fn_pg | fn_nopg if normalize_role(f) in R}
    only_nopg = {f for f in role_fn if f in fn_nopg and f not in fn_pg}
    rowp = f"{GF}/data/main/rows/{gid}.json"
    row = json.load(open(rowp)) if os.path.exists(rowp) else None
    dig = o["arms"]["truth"]["fn_digest"]
    gr = set(x.rsplit("_", 1)[0] for x in row["models"][dig]["draft"]["gene_rxns"]) if row and dig in row.get("models", {}) else None
    pr = {r for p in pgs for r in prx.get(p, ())}
    d = {"gid": gid, "template": o["template"], "n_fn": len(fn_pg | fn_nopg), "n_role_fn": len(role_fn),
         "n_role_fn_only_nopgfam": len(only_nopg), "only_nopgfam_examples": sorted(only_nopg)[:5]}
    if gr is not None:
        inter = len(gr & pr)
        d.update(n_draft_gene_rxn=len(gr), n_pgfam_rxn=len(pr), inter=inter,
                 recall_of_draft=inter / len(gr) if gr else None, precision_vs_draft=inter / len(pr) if pr else None)
    out.append(d)
json.dump(out, open("work/check23.json", "w"), indent=1)
sh = [d["n_role_fn_only_nopgfam"] / d["n_role_fn"] for d in out if d["n_role_fn"]]
print(f"check 2: {len(out)} truth genomes; template-role functions per genome median {st.median(d['n_role_fn'] for d in out)}; "
      f"share only from no-PGFam features: median {st.median(sh):.4f}, max {max(sh):.4f}, mean {st.mean(sh):.4f}")
from collections import Counter
c = Counter(f for d in out for f in d["only_nopgfam_examples"]); print("  most common no-PGFam role functions:", c.most_common(8))
r = [d for d in out if "recall_of_draft" in d]
print(f"check 3: {len(r)} truth rows; draft gene rxns median {st.median(d['n_draft_gene_rxn'] for d in r)}, pgfam_rxn median {st.median(d['n_pgfam_rxn'] for d in r)}; "
      f"recall of draft by pgfam_rxn median {st.median(d['recall_of_draft'] for d in r):.3f} [min {min(d['recall_of_draft'] for d in r):.3f}], "
      f"precision vs draft median {st.median(d['precision_vs_draft'] for d in r):.3f} [min {min(d['precision_vs_draft'] for d in r):.3f}]")
