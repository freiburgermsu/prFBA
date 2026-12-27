#!/usr/bin/env python
"""Integrity statistics for the fv1 store (no vote, no arm, no benchmark number).

1. Coverage: every listed genome has exactly one record; index.tsv sha256 equals each file.
2. Record health: zero-row, zero-function and zero-PGFam records; rows not the genome's own.
3. PGFam cross-check: pgfams_all against consensus/work/pgfam_sets.pkl (the 12-11 harness sets,
   built from the shared PGFam cache) for the genomes both hold.
4. Converted-vs-fetched (FUNCVOTE_DESIGN.md 3.6): a seeded sample of 200 genomes also in
   bvbrc_cache/kbase_genome_cache. The cached dict's own PATRIC features (is_bvbrc_feature rule),
   non-empty functions, must give the same string set; per string, the PGFAM aliases must be a
   subset of the fetched pgfams (a cache file may predate later BV-BRC changes, so disagreements
   are counted and listed, not failed).
"""
import gzip, hashlib, json, os, pickle, random, sys, collections

D = os.path.expanduser("~/prfba_funcvote/function_cache/fv1")
PR = os.path.expanduser("~/Documents/prFBA")
ids = open(os.path.join(D, "benchmark_snapshot_set_14137.txt")).read().split()
out = {"n_list": len(ids)}

# 1. coverage + sha
idx = {}
for line in open(os.path.join(D, "index.tsv")):
    g, nr, nf, sha, *_ = line.rstrip("\n").split("\t")
    idx.setdefault(g, []).append(sha)
recs = set(f[:-8] for f in os.listdir(os.path.join(D, "records")) if f.endswith(".json.gz"))
out["missing_records"] = sorted(set(ids) - recs)
out["extra_records"] = sorted(recs - set(ids))
out["index_dup"] = sorted(g for g, v in idx.items() if len(v) > 1)
sha_bad = []
for g in ids:
    p = os.path.join(D, "records", f"{g}.json.gz")
    if hashlib.sha256(open(p, "rb").read()).hexdigest() != idx.get(g, [None])[-1]:
        sha_bad.append(g)
out["sha_mismatch"] = sha_bad

# 2. health
zero_rows, zero_fn, zero_pg, notown, pgless_fn, all_fn = [], [], [], 0, 0, 0
recmap = {}
for g in ids:
    r = json.load(gzip.open(os.path.join(D, "records", f"{g}.json.gz")))
    assert r["genome_id"] == g and r["schema"] == "fv1" and r["snapshot"] == "2026-12-20"
    if r["n_rows"] == 0: zero_rows.append(g)
    if not r["fn"]: zero_fn.append(g)
    if not r["pgfams_all"]: zero_pg.append(g)
    notown += r["n_rows_not_own"]
    all_fn += len(r["fn"]); pgless_fn += sum(1 for e in r["fn"].values() if not e["pgfams"])
    recmap[g] = (set(r["pgfams_all"]), {k: set(v["pgfams"]) for k, v in r["fn"].items()})
out.update(zero_rows=zero_rows, zero_functions=zero_fn, n_zero_pgfam=len(zero_pg),
           zero_pgfam_examples=zero_pg[:20], rows_not_own_total=notown,
           distinct_strings_total=all_fn, pgfamless_string_share=round(pgless_fn / max(all_fn, 1), 4))

# 3. PGFam cross-check against the 12-11 harness sets
ps = pickle.load(open(os.path.join(PR, "region_validation/shared_reference/picrust2_matching_review/consensus/work/pgfam_sets.pkl"), "rb"))
vocab, sets = ps["vocab"], ps["sets"]
both = [g for g in ids if g in sets]
eq = 0; diffs = []
for g in both:
    old = set(vocab[i] for i in sets[g]); new = recmap[g][0]
    if old == new: eq += 1
    else: diffs.append((g, len(old), len(new), len(old - new), len(new - old)))
diffs.sort(key=lambda x: -(x[3] + x[4]))
out["pgfam_crosscheck"] = {"n_both": len(both), "equal": eq, "differ": len(diffs),
                           "differ_old_empty": sum(1 for d in diffs if d[1] == 0),
                           "differ_new_empty": sum(1 for d in diffs if d[2] == 0),
                           "largest_diffs": diffs[:15]}

# 4. converted vs fetched
cache = os.path.join(PR, "bvbrc_cache/kbase_genome_cache")
cached = sorted(g for g in ids if os.path.exists(os.path.join(cache, f"{g}.json")))
rng = random.Random(20261220)
sample = rng.sample(cached, min(200, len(cached)))
fn_eq = 0; fn_diff = []; pg_sub_bad = 0
for g in sample:
    gd = json.load(open(os.path.join(cache, f"{g}.json")))
    pre = f"fig|{g}."
    conv = collections.defaultdict(set)
    for f in gd.get("features") or []:
        pids = [a[1] for a in f.get("aliases") or () if isinstance(a, (list, tuple)) and len(a) >= 2 and a[0] == "PATRIC_id"]
        if not pids or not all(isinstance(p, str) and p.startswith(pre) for p in pids):
            continue
        for fn in f.get("functions") or []:
            fn = (fn or "").strip()
            if not fn: continue
            s = conv[fn]
            for a in f.get("aliases") or ():
                if isinstance(a, (list, tuple)) and len(a) >= 2 and a[0] == "PGFAM" and a[1]:
                    s.add(a[1])
    fetched = recmap[g][1]
    if set(conv) == set(fetched): fn_eq += 1
    else: fn_diff.append((g, len(conv), len(fetched), len(set(conv) - set(fetched)), len(set(fetched) - set(conv))))
    pg_sub_bad += sum(1 for k, v in conv.items() if k in fetched and not v <= fetched[k])
out["converted_vs_fetched"] = {"n_cached_in_list": len(cached), "sample": len(sample), "seed": 20261220,
                               "string_sets_equal": fn_eq, "string_sets_differ": len(fn_diff),
                               "differ_examples": fn_diff[:15], "strings_with_pgfam_not_in_fetch": pg_sub_bad}
json.dump(out, open(os.path.join(D, "integrity_2026-12-20.json"), "w"), indent=1)
print(json.dumps({k: (v if not isinstance(v, list) or len(v) < 6 else f"{len(v)} items") for k, v in out.items()}, indent=1))
