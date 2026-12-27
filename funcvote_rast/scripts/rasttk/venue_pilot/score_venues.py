#!/usr/bin/env python
"""Score the pilot (VENUE_VALIDATION_DESIGN.md): per gene, the ladder exact / normalised / role set /
EC set / template-reaction set / missing, over BV-BRC CDSs with a non-hypothetical product
(hypothetical = empty, or ending in 'hypothetical protein', case-insensitive); PGFam agreement;
per-genome Jaccards; BV-BRC's own noise floor (same MD5 in different BV-BRC genomes). Writes
out/scores.json and prints the summary."""
import gzip, itertools, json, os, re, statistics as st, sys, collections
sys.path.insert(0, os.path.expanduser("~/Documents/prFBA/region_validation_d100/picrust2_comparison/scripts"))
import function_maps as FM
B = os.path.expanduser("~/prfba_funcvote/venue_pilot")
ROLE_RXN, _ = FM.load_templates()
WS = re.compile(r"\s+"); CMT = re.compile(r"\s*#.*$")

def hyp(s):
    s = (s or "").strip().lower(); return (not s) or s.endswith("hypothetical protein")
def norm(s): return WS.sub(" ", CMT.sub("", (s or "").strip())).strip()
def roles(s): return frozenset(r.strip() for r in FM.split_role(norm(s)) if r.strip())
def ecs(s): return frozenset(FM.EC_RE.findall(s or ""))
def rxns(s):
    out = set()
    for r in roles(s): out |= ROLE_RXN.get(FM.convert_to_search_role(r), set())
    return frozenset(out)

def ladder(pairs):
    """pairs: [(reference, other)] -> counts."""
    c = collections.Counter()
    for a, b in pairs:
        c["n"] += 1
        c["exact"] += a.strip() == (b or "").strip()
        c["norm"] += norm(a) == norm(b)
        c["roles"] += roles(a) == roles(b)
        c["ec"] += ecs(a) == ecs(b)
        ra, rb = rxns(a), rxns(b)
        c["rxn"] += ra == rb
        if ra or rb:
            c["rxn_metab_n"] += 1; c["rxn_metab_eq"] += ra == rb
        c["other_empty"] += not (b or "").strip()
        c["other_hyp"] += bool((b or "").strip()) and hyp(b)
    return c

def rate(c):
    n = max(c["n"], 1)
    d = {k: round(c[k] / n, 4) for k in ("exact", "norm", "roles", "ec", "rxn", "other_empty", "other_hyp")}
    d["rxn_metabolic"] = round(c["rxn_metab_eq"] / max(c["rxn_metab_n"], 1), 4); d["n"] = c["n"]; d["n_metabolic"] = c["rxn_metab_n"]
    return d

def jacc(a, b): return len(a & b) / len(a | b) if (a | b) else 1.0

ids = [l.split("\t") for l in open(os.path.join(B, "inputs/sample.tsv")).read().splitlines()[1:]]
res = {"routes": {}, "per_genome": [], "noise": {}}
pooled = {r: collections.Counter() for r in ("A1", "A2", "B1")}
pg = {r: collections.Counter() for r in ("A2", "B1")}
md5_products = collections.defaultdict(set)
for row in ids:
    g, ps, ds = row[0], row[1], row[2]
    pin = os.path.join(B, "inputs", f"{g}.proteins.json.gz")
    if not os.path.exists(pin): continue
    inp = json.load(gzip.open(pin))
    bv = {r["patric_id"]: r for r in inp["rows"]}
    by_md5 = collections.defaultdict(list)
    for r in inp["rows"]:
        if r.get("aa_sequence_md5"): by_md5[r["aa_sequence_md5"]].append(r)
        if r.get("aa_sequence_md5") and not hyp(r.get("product")):
            md5_products[r["aa_sequence_md5"]].add((g, (r.get("product") or "").strip()))
    bv_nh = {norm(r.get("product")) for r in inp["rows"] if not hyp(r.get("product"))}
    bv_rx = set().union(*[rxns(r.get("product")) for r in inp["rows"] if not hyp(r.get("product"))] or [set()])
    pgrow = {"genome_id": g, "pgfam_stratum": ps, "date_stratum": ds}
    for route in ("A1", "A2", "B1"):
        p = os.path.join(B, "out", route, f"{g}.json.gz")
        if not os.path.exists(p): continue
        r = json.load(gzip.open(p)); pairs = []; fam_pairs = []
        if route in ("A1", "A2"):
            for f in r["features"]:
                b = bv.get(f["id"])
                if b is None: continue
                if not hyp(b.get("product")): pairs.append((b["product"], f.get("function")))
                fam_pairs.append((b.get("pgfam_id"), f.get("family_assignments")))
            src_fns = [f.get("function") for f in r["features"]]
        else:
            cds = [f for f in r["features"] if f["type"] in ("CDS", "peg")]
            matched = [f for f in cds if f["protein_md5"] in by_md5]
            pgrow["B1_cds"] = len(cds); pgrow["B1_md5_matched"] = len(matched); pgrow["bv_cds"] = len(inp["rows"])
            for f in matched:
                b = by_md5[f["protein_md5"]][0]
                if not hyp(b.get("product")): pairs.append((b["product"], f.get("function")))
                fam_pairs.append((b.get("pgfam_id"), f.get("family_assignments")))
            src_fns = [f.get("function") for f in cds]
        c = ladder(pairs); pooled[route] += c
        pgrow[route] = rate(c)
        src_nh = {norm(x) for x in src_fns if not hyp(x)}
        src_rx = set().union(*[rxns(x) for x in src_fns if not hyp(x)] or [set()])
        pgrow[route]["genome_string_jaccard"] = round(jacc(bv_nh, src_nh), 4)
        pgrow[route]["genome_rxn_jaccard"] = round(jacc(bv_rx, src_rx), 4)
        if route in pg:
            k = pg[route]; g_n = g_same = 0   # per-genome tally (fix 2026-12-21: was the running total)
            for bp, fa in fam_pairs:
                if not bp: continue
                ids_ = {x[1] for x in (fa or []) if isinstance(x, list) and len(x) > 1 and x[0] == "PGFAM"}
                k["bv_with_pgfam"] += 1; k["same"] += bp in ids_; k["none"] += not ids_; k["different"] += bool(ids_) and bp not in ids_
                g_n += 1; g_same += bp in ids_
                if fa:
                    rel = {x[3] for x in fa if isinstance(x, list) and len(x) > 3}
                    for v in rel: k["release_" + str(v)] += 1
            pgrow[route]["pgfam_same"] = round(g_same / max(g_n, 1), 4)
    res["per_genome"].append(pgrow)
for r in pooled:
    if pooled[r]["n"]: res["routes"][r] = {"pooled": rate(pooled[r])}
    for key in ("exact", "rxn_metabolic", "genome_string_jaccard", "genome_rxn_jaccard"):
        vals = [x[r][key] for x in res["per_genome"] if r in x]
        if vals: res["routes"].setdefault(r, {})["median_" + key] = round(st.median(vals), 4)
for r in pg:
    if pg[r]["bv_with_pgfam"]:
        k = pg[r]; res["routes"][r]["pgfam"] = {"bv_with_pgfam": k["bv_with_pgfam"], "same": round(k["same"] / k["bv_with_pgfam"], 5),
            "different": round(k["different"] / k["bv_with_pgfam"], 5), "none": round(k["none"] / k["bv_with_pgfam"], 5),
            "releases": {kk: v for kk, v in k.items() if kk.startswith("release_")}}
# noise floor 1: same md5 in two or more sample genomes
pairs = []
for m, s in md5_products.items():
    gs = {}
    for g, p in s: gs.setdefault(g, p)
    for (g1, p1), (g2, p2) in itertools.combinations(sorted(gs.items()), 2): pairs.append((p1, p2))
res["noise"]["within_sample"] = rate(ladder(pairs))
# noise floor 2: 500 md5s across BV-BRC (one pair per md5: the sample genome's product vs each other genome's)
np_ = os.path.join(B, "out/noise_md5_rows.json.gz")
if os.path.exists(np_):
    nd = json.load(gzip.open(np_)); pairs2 = []; per_md5 = []
    for m, v in nd.items():
        prods = [(x["genome_id"], (x.get("product") or "").strip()) for x in v["rows"]]
        if len(prods) < 2: continue
        ref = sorted(md5_products.get(m, {("", prods[0][1])}))[0][1]
        oth = [p for g, p in prods if p != "" and (g, p) not in md5_products.get(m, set())]
        if not oth: continue
        c = ladder([(ref, p) for p in oth]); per_md5.append(c["exact"] / c["n"])
        pairs2.append((ref, collections.Counter(oth).most_common(1)[0][0]))
    res["noise"]["across_bvbrc_modal"] = rate(ladder(pairs2))
    res["noise"]["across_bvbrc_md5s_with_others"] = len(per_md5)
    res["noise"]["across_bvbrc_mean_exact_per_md5"] = round(st.mean(per_md5), 4) if per_md5 else None
json.dump(res, open(os.path.join(B, "out/scores.json"), "w"), indent=1)
print(json.dumps({"routes": res["routes"], "noise": res["noise"], "n_genomes": len(res["per_genome"])}, indent=1))
