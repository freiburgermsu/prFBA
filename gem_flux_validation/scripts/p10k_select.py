#!/usr/bin/env python
"""Panel-10k GEM flux extension (PANEL10K_DESIGN.md), stage 1: the 16S selections.

For every genome of the 10,000-genome stratified panel and each marker (FullLength16S, V4), the
genome's depth-100 hit record (region_validation_d100, the records prfba_selection.json was made
from) is selected under four nested reference regimes, all by the shipped selector
(select_references.select_representatives, exact-tie union, as plan.recompute_16s runs it):
  include  the record as searched (source in the reference)
  excl     score_genecap.exclude_self_record: the source genome, its taxon and every hit at
           16S identity >= 0.987 removed (the main run's self-exclusion)
  gmask    excl + every hit whose genome's genus is the source's genus
  fmask    excl + every hit whose genome's family is the source's family
The masks are the same post-hoc transform of the same hits as the self-exclusion (no re-search).
Genus and family are compared by name (_common._norm) between the source's NCBI lineage
(selection_10k.json) and each hit's lineage in the record; a source whose genus (family) is a
placeholder or missing has no defined mask (status mask_undefined).
A masked record with no survivor while its unmasked record holds the full 100 hits is flagged
depth_exhausted: the 400 shortlisted candidates below rank 100 were not rescored, so a
non-masked relative there could not be seen (counted, and rebuilt in stage 1b if needed).
Checks: include and excl reps equal prfba_selection.json's for every key.
Output: data/panel10k/selections_16s.json.
"""
import collections
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plan as PL  # noqa: E402  (sets sys.path for the d100 scripts)

REGIONS = ("FullLength16S", "V4")
MODES = ("include", "excl", "gmask", "fmask")
STORED = {"include": "include", "excl": "exclude_0.987"}


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


OUT = os.environ.get("P10K_OUT") or os.path.join(os.path.dirname(HERE), "data", "panel10k")
_MERGED = {}


def rank_name(h, rank_key):
    """The hit's genus or family. The records' lineages were made from an NCBI taxdump without merged.dmp, so a genome whose
    taxon id NCBI has merged into another has an empty lineage; here its present id is looked up (same dump). Until
    2026-12-25 such hits passed every mask: 16-19% of the genus-masked and 34% of the family-masked 16S arms kept voters
    of the masked taxon."""
    v = (h.get("lineage") or {}).get(rank_key)
    if v:
        return v
    from _common import lineage_for, TAXDUMP_NODES
    if not _MERGED:
        with open(os.path.join(os.path.dirname(TAXDUMP_NODES), "merged.dmp")) as fh:
            _MERGED.update((int(a), int(b)) for a, b in ([x.strip() for x in line.split("|")[:2]] for line in fh))
    t = _MERGED.get(int(str(h["genome_id"]).split(".")[0]))
    return (lineage_for(t).get(rank_key) if t else None) or ""


_GTDB = {}


def gtdb():
    """{BV-BRC genome id: [GTDB genus, GTDB family, how matched]} when P10K_GTDB names that file (p10k_gtdb_names.py), else {}."""
    if not _GTDB and os.environ.get("P10K_GTDB"):
        _GTDB.update(json.load(open(os.environ["P10K_GTDB"])))
    return _GTDB


def same_gtdb_taxon(a, b, rank_key):
    """Whether GTDB places both genomes in one genus (family); False when it does not have one of them."""
    n, i = gtdb(), {"Genus": 0, "Family": 1}[rank_key]
    return str(a) in n and str(b) in n and n[str(a)][i] == n[str(b)][i]


def placeholder(x):
    return not x or str(x).startswith("unclassified_")


def mask_record(rec, src, tid, rank_key, src_name, norm):
    import score_genecap as SG
    ex, _ = SG.exclude_self_record(rec, src, tid, 0.987)
    if rank_key is None:
        return ex
    want = norm(src_name)
    kept = [h for h in ex.get("top20") or []
            if norm(rank_name(h, rank_key)) != want and not same_gtdb_taxon(h["genome_id"], src, rank_key)]
    out = dict(ex)
    out["top20"] = [dict(h, rank=i + 1) for i, h in enumerate(kept)]
    out["best_identity"] = max((h.get("identity") or 0.0 for h in kept), default=0.0)
    if kept:
        b = max(kept, key=lambda h: h.get("align_score") or 0.0)
        out["best_align_score"] = b.get("align_score")
    return out


def main():
    import ijson
    import score_genecap as SG
    import select_references as SR
    import pfunc_estimator as P
    from _common import PATHS, _norm
    out_dir = OUT
    os.makedirs(out_dir, exist_ok=True)
    recs = {g["genome_id"]: g for g in json.load(open(f"{PL.RV}/data/selection_10k.json"))["genomes"]}
    s = json.load(open(f"{PL.RV}/picrust2_comparison/data/prfba_selection.json"))
    keys = {f"{g}__{r}" for g in recs for r in REGIONS}
    t = time.time()
    hits = {}
    with open(PATHS.hits_json, "rb") as fh:
        for k, v in ijson.kvitems(fh, "", use_float=True):
            if k in keys:
                hits[k] = v
    log(f"{len(hits)}/{len(keys)} records streamed in {time.time() - t:.0f}s")
    cand = {str(h["genome_id"]) for v in hits.values() for h in v.get("top20") or []}
    store = P.PGFamStore()
    store.ensure(cand)
    gene_counts = {g: len(store.get(g) or ()) for g in cand}
    gcf = lambda g: gene_counts.get(str(g)) or None  # noqa: E731
    log(f"{len(cand)} hit genomes; gene counts for {sum(1 for v in gene_counts.values() if v)}")

    res = {}
    chk = {m: {"n": 0, "match": 0, "mismatch": []} for m in STORED}
    cnt = collections.Counter()
    for k in sorted(hits):
        g, reg = k.split("__")
        r = recs[g]
        rec = hits[k]
        tid = SG._src_taxon_id(g)
        full = len(rec.get("top20") or []) >= 100
        row = {}
        for mode in MODES:
            if mode == "include":
                mr = rec
            elif mode == "excl":
                mr = mask_record(rec, g, tid, None, None, _norm)
            else:
                rk, nm = ("Genus", r.get("genus")) if mode == "gmask" else ("Family", r.get("family"))
                if placeholder(nm):
                    row[mode] = {"reps": [], "n": 0, "status": "mask_undefined"}
                    cnt[(reg, mode, "mask_undefined")] += 1
                    continue
                mr = mask_record(rec, g, tid, rk, nm, _norm)
            sel = SR.select_representatives(mr, gene_count_fn=gcf)
            reps = SG.selected_rep_gids(sel)
            nh = len(mr.get("top20") or [])
            st = "ok" if reps else ("depth_exhausted" if (nh == 0 and full and mode != "include")
                                    else "abstained")
            row[mode] = {"reps": reps, "n": len(reps), "tier": sel.get("tier"),
                         "best_identity": mr.get("best_identity"), "n_hits": nh, "status": st}
            cnt[(reg, mode, st)] += 1
            if mode in STORED and k in s:
                stored = list((s[k].get(STORED[mode]) or {}).get("reps") or [])
                c = chk[mode]
                c["n"] += 1
                c["match"] += reps == stored
                if reps != stored and len(c["mismatch"]) < 50:
                    c["mismatch"].append({"key": k, "recomputed": reps, "stored": stored})
        res[k] = row
    summary = {f"{reg}|{mode}|{st}": n for (reg, mode, st), n in sorted(cnt.items())}
    out = {"meta": {"n_genomes": len(recs), "n_records": len(hits), "regions": REGIONS,
                    "modes": MODES, "checks": {m: {k: v for k, v in c.items()} for m, c in chk.items()},
                    "counts": summary, "hits_json": PATHS.hits_json,
                    "prfba_head": PL.G.git_head(PL.REPO)},
           "selections": res}
    json.dump(out, open(os.path.join(out_dir, "selections_16s.json"), "w"))
    for m, c in chk.items():
        log(f"check {m}: {c['match']}/{c['n']} equal prfba_selection.json")
    for k, v in summary.items():
        print(f"  {k:45s} {v}")


if __name__ == "__main__":
    main()
