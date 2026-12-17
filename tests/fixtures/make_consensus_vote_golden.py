"""Cut tests/fixtures/consensus_vote_golden.json.gz from the committed benchmark outputs
(read-only): hoods.pkl.gz, pgfam_sets.pkl.gz, gemflux_records.json, genomes_digests.tsv, the
GEM plan, and the genome cache (read through load_source_genome, never written).

Usage: python tests/fixtures/make_consensus_vote_golden.py [GENOME_CACHE_DIR]
(default: the live prFBA tree's bvbrc_cache/kbase_genome_cache, read only)."""
import csv, gzip, json, os, pickle, sys
VOTE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, VOTE)
import build_synthetic_genomes as BSG
import pfunc_estimator as P
assert os.path.realpath(P.__file__).startswith(os.path.realpath(VOTE))
R = f"{VOTE}/region_validation/shared_reference/picrust2_matching_review/consensus/work"
PLAN = f"{VOTE}/gem_flux_validation/data/main/plan.json"
GC = sys.argv[1] if len(sys.argv) > 1 else "/home/freiburger/Documents/prFBA/bvbrc_cache/kbase_genome_cache"
KEYS = ["2013807.3__V4", "2614158.4__FullLength16S", "2881436.3__FullLength16S",
        "3025679.6__V4", "3351349.3__FullLength16S"]
REG = {"FullLength16S": ("fl", "s16_fl_excl"), "V4": ("v4", "s16_v4_excl")}
hoods = pickle.load(gzip.open(f"{R}/flux_gem/hoods.pkl.gz"))["hoods"]
ps = pickle.load(gzip.open(f"{R}/pgfam_sets.pkl.gz"))
vocab, sets = ps["vocab"], ps["sets"]
recs = json.load(open(f"{R}/gemflux_records.json"))
plan = json.load(open(PLAN))["organisms"]
dig = {(r["genome"], r["arm"]): r for r in csv.DictReader(open(f"{R}/flux_gem/genomes_digests.tsv"), delimiter="\t")}
out = {"_meta": {"source": "region_validation/shared_reference/picrust2_matching_review/consensus/work "
                 "(flux_gem/hoods.pkl.gz, pgfam_sets.pkl.gz, gemflux_records.json, "
                 "flux_gem/genomes_digests.tsv), gem_flux_validation/data/main/plan.json, and the "
                 "genome cache dicts (BV-BRC PATRIC only, slimmed to the features the vote reads)",
                 "cut_by": "tests/fixtures/make_consensus_vote_golden.py, 2026-12-17"},
       "records": {}}
dicts = {}
def gd(g):
    if g not in dicts:
        dicts[g] = BSG.load_source_genome(os.path.join(GC, f"{g}.json"))
    return dicts[g]
slim = {}
def keep_feats(g, pred):
    d = gd(g)
    lst = slim.setdefault(g, {})
    for i, ft in enumerate(d.get("features", [])):
        if pred(ft):
            lst[i] = {"functions": list(ft.get("functions") or []), "pgfam_id": ft.get("pgfam_id")}
for key in KEYS:
    gid, rname = key.split("__")
    reg, arm = REG[rname]
    h = hoods[key]
    rec = recs[key]
    reps = plan[gid]["arms"][arm]["reps"]
    if isinstance(rec.get("asv_len"), str):
        rec["asv_len"] = int(float(rec["asv_len"]))
    nb = P.neighbours_from_hits(rec, reps=reps, dedup="species", reps_first=False)
    rs = {}
    for g, _w in nb:
        if g in sets:
            rs[g] = sorted(vocab[int(f)] for f in sets[g])
    voted = sorted(vocab[f] for f in h["carriers"])
    vs = set(voted)
    for f, lst in h["carriers"].items():
        if lst:
            p = vocab[f]
            keep_feats(lst[0], lambda ft, p=p: ft.get("pgfam_id") == p)
    for g in reps:
        d = gd(g)
        nopg = {fn for ft in d["features"] if not ft.get("pgfam_id") for fn in (ft.get("functions") or [])}
        keep_feats(g, lambda ft, nopg=nopg: (not ft.get("pgfam_id"))
                   or bool(set(ft.get("functions") or []) & nopg))
    row = dig[(gid, reg)]
    out["records"][key] = {
        "record": {"asv_len": rec["asv_len"], "top20": rec["top20"]}, "reps": reps, "sets": rs,
        "expected": {"nbrs": [[g, w] for g, w in h["nbrs"]],
                     "q": {vocab[f]: x for f, x in h["q"].items()},
                     "voted": voted,
                     "carriers": {vocab[f]: lst for f, lst in h["carriers"].items()},
                     "n_raw": h.get("n_raw"), "w_nopgfam_share": h.get("w_nopgfam_share"),
                     "cons_digest": row["cons_digest"], "n_cons_functions": int(row["n_cons_functions"]),
                     "n_cons_pgfam": int(row["n_cons_pgfam"]), "n_f2": int(row["n_f2"]),
                     "n_global": int(row["n_global"])}}
out["genomes"] = {g: {"id": g, "features": [v for _i, v in sorted(f.items())]} for g, f in sorted(slim.items())}
dst = f"{VOTE}/tests/fixtures/consensus_vote_golden.json.gz"
os.makedirs(os.path.dirname(dst), exist_ok=True)
with gzip.open(dst, "wt") as fh:
    json.dump(out, fh, separators=(",", ":"), sort_keys=True)
print(dst, os.path.getsize(dst), {k: (len(v["sets"]), len(v["expected"]["voted"])) for k, v in out["records"].items()},
      len(out["genomes"]))
