#!/usr/bin/env python
"""POST HOC addition to the venue pilot, 2026-12-21 (after VENUE_VALIDATION_RESULT.md): do the protein routes' blanks
vanish once the full workflow's kmer_v1 stage (annotate_null_only) is added? Same 40 genomes, same server, same scorer
definitions. A3 = kmer_v2, kmer_v1 null-only, phage null-only, similarity null-only, null->hypothetical (no PGFams).
A4 = A3 + annotate_families_patric (PGFams). Two calls at a time, as the pilot."""
import collections, gzip, json, os, statistics as st, sys, time
from concurrent.futures import ThreadPoolExecutor
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D)
import seed_proteins as SP
B = os.path.expanduser("~/prfba_funcvote/venue_pilot")
N = {"annotate_null_only": 1}
base = [{"name": "annotate_proteins_kmer_v2", "kmer_v2_parameters": {}}, {"name": "annotate_proteins_kmer_v1", "kmer_v1_parameters": N},
        {"name": "annotate_proteins_phage", "phage_parameters": N}, {"name": "annotate_proteins_similarity", "similarity_parameters": N}]
end = [{"name": "annotate_null_to_hypothetical"}]
SP.ROUTES.update(A3=base + end, A4=base + [{"name": "annotate_families_patric"}] + end)
src = open(os.path.join(D, "score_venues.py")).read(); exec(src[:src.index("ids = [l.split")])      # the pilot's own definitions
ids = [l.split("\t") for l in open(os.path.join(B, "inputs/sample.tsv")).read().splitlines()[1:]]


def go(x):
    for k in range(3):
        try: SP.run(*x); return
        except Exception as e: print(x, type(e).__name__, str(e)[:200], flush=True); time.sleep(15 * (k + 1))


for r in ("A3", "A4"):
    t = time.time()
    with ThreadPoolExecutor(2) as ex: list(ex.map(go, [(g[0], r) for g in ids]))
    print(r, "calls done", round(time.time() - t), "s", flush=True)
out = {}
for r in ("A1", "A2", "A3", "A4"):
    c, pg, sec, per, strata = collections.Counter(), collections.Counter(), [], [], collections.defaultdict(list)
    for row in ids:
        g = row[0]; p = os.path.join(B, "out", r, f"{g}.json.gz")
        if not os.path.exists(p): continue
        bv = {x["patric_id"]: x for x in json.load(gzip.open(os.path.join(B, "inputs", f"{g}.proteins.json.gz")))["rows"]}
        R = json.load(gzip.open(p)); sec.append(R["seconds"]); pairs = []
        for f in R["features"]:
            b = bv.get(f["id"])
            if b is None: continue
            if not hyp(b.get("product")): pairs.append((b["product"], f.get("function")))
            if b.get("pgfam_id"):
                fa = {y[1] for y in (f.get("family_assignments") or []) if y and y[0] == "PGFAM"}
                pg["n"] += 1; pg["same"] += b["pgfam_id"] in fa; pg["none"] += not fa; pg["diff"] += bool(fa) and b["pgfam_id"] not in fa
        k = ladder(pairs); c += k; q = rate(k); per.append(q["exact"]); strata[row[1], row[2]].append(q["exact"])
    out[r] = dict(genomes=len(sec), seconds_median=st.median(sec), seconds_mean=round(st.mean(sec), 2), **rate(c), blank_or_hypothetical=round((c["other_empty"] + c["other_hyp"]) / c["n"], 4), exact_median=st.median(per), exact_min=min(per),
                  strata={"|".join(k): round(st.median(v), 4) for k, v in strata.items()}, pgfam={k: (pg[k] / pg["n"] if k != "n" else pg[k]) for k in ("n", "same", "none", "diff")})
json.dump(out, open(os.path.join(B, "out", "kmer_v1_posthoc.json"), "w"), indent=1)
for r, v in out.items(): print(r, json.dumps(v))
print("DONE", time.strftime("%F %T %Z"))
