#!/usr/bin/env python
"""Stage A+B of the domain-filter validation on the genus-held-out 16S benchmark.

  dfv_bench_sel.py map                      -> out/domain_map.json   (taxid -> domain, species)
  dfv_bench_sel.py fold --fold N [--limit M] -> out/sel/f{N}.json.gz, out/sel/f{N}_meta.json

Stage A resolves every panel taxid once against the NCBI taxdump (~30 s, ~2.7 GB) and caches
the (domain, species) map, so the fold stage never loads the dump.

Stage B, per fold: for every query sequence the benchmark scored, run the SHIPPED selection
(select_references.select_representatives, the frozen exact_tie knobs, the fold's own PGFam
subset cache for the P3 gene-count tie-break) twice -- once on the hit record as it is, once
with the domain filter in front of it -- and build the vote's neighbour list for both
(pfunc_estimator.neighbours_from_hits, dedup 'species', reps_first=False: fv_bench/common.py
fold_neighbours, i.e. what the role vote actually sees).

Controls (counted, never silently passed): the unfiltered reps and abstention must equal the
benchmark's stored exact_tie prediction for every query, and the unfiltered neighbour list must
equal the one fv_bench builds from the stored reps.

Writes one gzipped JSON per fold: {"queries": {md5: {...}}, "meta": {...}}. Neighbour lists are
kept only where the filter changed the query (the vote is identical elsewhere by construction).
CPU only; nothing is fetched.
"""
import argparse
import gc
import gzip
import json
import os
import resource

import orjson

import dfv_common as D
from dfv_common import log

SEL = os.path.join(D.OUT, "sel")


# ---------------------------------------------------------------- stage A
def stage_map(a):
    SR_, _ = D.worktree()
    taxids = D.panel_taxids()
    log(f"resolving {len(taxids)} panel taxids against the NCBI taxdump")
    res = SR_.TaxdumpDomains(cache=D.DOMAIN_MAP if os.path.exists(D.DOMAIN_MAP) else None, log=log)
    doms = {}
    for t in taxids:
        dom, sp = res(t)
        doms[dom] = doms.get(dom, 0) + 1
    path = res.save(D.DOMAIN_MAP)
    log(f"wrote {path}: {json.dumps(doms)}")
    D.dump({"taxids": len(taxids), "by_domain": doms, "resolver": res.stamp()},
           os.path.join(D.OUT, "domain_map_meta.json"))


# ---------------------------------------------------------------- stage B
def reps_of(sel):
    out, seen = [], set()
    for s in sel.get("selected") or []:
        g = s.get("genome_id")
        if g is None:
            continue
        g = str(g)
        if g not in seen:
            seen.add(g)
            out.append(g)
    return out


def stage_fold(a):
    SR_, PE = D.worktree()
    knobs, fz = D.frozen_knobs()
    base = os.path.join(D.BD, "prfba", f"f{a.fold:02d}_d100")
    import pandas as pd
    cells = pd.read_csv(os.path.join(D.CONS, "work", "ec", "ec_scored_cells.csv.gz"),
                        usecols=["md5", "fold", "abstained"], dtype={"md5": str})
    cells = cells[cells.fold == a.fold]
    md5s = sorted(set(cells.md5))
    if a.limit:
        md5s = md5s[:: max(1, len(md5s) // a.limit)]
    want = set(md5s)
    log(f"fold {a.fold}: {len(want)} query sequences ({len(cells)} cells)")

    with open(os.path.join(base, "predictions.json"), "rb") as fh:
        pr = orjson.loads(fh.read())["pred"]["exact_tie"]
    stored = {m: ([str(x) for x in (v.get("reps") or [])], bool(v.get("abstained")),
                  v.get("tier"), v.get("best_identity")) for m, v in pr.items() if m in want}
    del pr
    gc.collect()
    log(f"fold {a.fold}: stored predictions for {len(stored)} of {len(want)} queries")

    # the fold's own PGFam subset cache -> the P3 species-dedup tie-break (run_prfba_fold.py)
    pg = json.load(open(os.path.join(base, "_cache_pgfam_subset.json")))
    provider = (lambda g: frozenset(pg.get(str(g)) or ()))
    counts = {g: len(v) for g, v in pg.items()}
    gcf = (lambda g: counts.get(str(g)))
    log(f"fold {a.fold}: PGFam subset cache {len(pg)} genomes")

    with open(os.path.join(base, "hits", "asv_top20_alignment_hits.json"), "rb") as fh:
        hits = orjson.loads(fh.read())
    hits = {m: r for m, r in hits.items() if m in want}
    gc.collect()
    log(f"fold {a.fold}: {len(hits)} hit records kept, peak "
        f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576:.1f} GB")

    DF = D.domain_filter()
    out, meta = {}, {"fold": a.fold, "queries": 0, "missing_record": 0, "limit": a.limit,
                     "control_reps_equal": 0, "control_abstain_equal": 0, "control_nb_equal": 0,
                     "control_reps_mismatch": [], "control_nb_mismatch": [],
                     "changed_hits": 0, "changed_reps": 0, "changed_nb": 0,
                     "newly_abstained": 0, "hit_taxids_unknown": 0}
    for m in md5s:
        rec = hits.get(m)
        meta["queries"] += 1
        if rec is None:
            meta["missing_record"] += 1
            continue
        s_reps, s_abst, s_tier, s_bi = stored.get(m, (None, None, None, None))
        before = SR_.select_representatives(rec, knobs=knobs, gene_provider=provider,
                                            gene_count_fn=gcf)
        rb = reps_of(before)
        if s_reps is not None:
            meta["control_reps_equal"] += int(rb == s_reps)
            meta["control_abstain_equal"] += int((not rb) == s_abst)
            if rb != s_reps and len(meta["control_reps_mismatch"]) < 20:
                meta["control_reps_mismatch"].append({"md5": m, "stored": s_reps, "recomputed": rb})
        after = SR_.select_representatives(rec, knobs=knobs, gene_provider=provider,
                                           gene_count_fn=gcf, domain_filter=DF)
        ra = reps_of(after)
        info = after.get("domain_filter") or {}
        meta["hit_taxids_unknown"] += info.get("hits_unknown_taxid", 0)
        nb_b = PE.neighbours_from_hits(rec, reps=rb, dedup="species", reps_first=False, info={})
        nb_b = [(str(g), float(w)) for g, w in nb_b]
        if s_reps is not None:                       # fv_bench builds the list from the STORED reps
            nb_s = PE.neighbours_from_hits(rec, reps=s_reps, dedup="species", reps_first=False, info={})
            same = [[g, round(float(w), 12)] for g, w in nb_s] == [[g, round(w, 12)] for g, w in nb_b]
            meta["control_nb_equal"] += int(same)
            if not same and len(meta["control_nb_mismatch"]) < 20:
                meta["control_nb_mismatch"].append(m)
        changed_hits = bool(info.get("hits_dropped"))
        rec_a = rec
        if changed_hits:
            rec_a, _dropped, _i = DF.apply(rec)
        nb_a = PE.neighbours_from_hits(rec_a, reps=ra, dedup="species", reps_first=False, info={})
        nb_a = [(str(g), float(w)) for g, w in nb_a]
        q = {"decision": info.get("decision"), "domain": info.get("domain"),
             "dropped_domain": info.get("dropped_domain"),
             "species_bacteria": info.get("species_bacteria"), "species_archaea": info.get("species_archaea"),
             "hits_in": info.get("hits_in"), "hits_dropped": info.get("hits_dropped"),
             "hits_other_domain": info.get("hits_other_domain"),
             "hits_unknown_taxid": info.get("hits_unknown_taxid"),
             "dropped_hits": info.get("dropped_hits") or [],
             "tier_before": before.get("tier"), "tier_after": after.get("tier"),
             "best_identity_before": before.get("best_identity"), "best_identity_after": after.get("best_identity"),
             "reps_before": rb, "reps_after": ra,
             "abstained_before": not rb, "abstained_after": not ra,
             "n_nb_before": len(nb_b), "n_nb_after": len(nb_a),
             "stored_reps_equal": None if s_reps is None else (rb == s_reps)}
        if changed_hits:
            meta["changed_hits"] += 1
        if rb != ra:
            meta["changed_reps"] += 1
        if nb_b != nb_a:
            meta["changed_nb"] += 1
            q["nb_before"] = nb_b
            q["nb_after"] = nb_a
        if rb and not ra:
            meta["newly_abstained"] += 1
        out[m] = q
    DF_report = DF.report()
    meta["domain_filter"] = DF_report
    meta["peak_gb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576, 2)
    os.makedirs(SEL, exist_ok=True)
    path = os.path.join(SEL, f"f{a.fold}{'_lim' + str(a.limit) if a.limit else ''}.json.gz")
    tmp = path + f".{os.getpid()}.tmp"
    with gzip.open(tmp, "wb") as fh:
        fh.write(orjson.dumps({"meta": meta, "queries": out}))
    os.replace(tmp, path)
    D.dump(meta, path.replace(".json.gz", "_meta.json"))
    log(f"fold {a.fold}: {json.dumps({k: v for k, v in meta.items() if not isinstance(v, (list, dict))})}")
    log(f"wrote {path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=("map", "fold"))
    ap.add_argument("--fold", type=int, default=0)
    ap.add_argument("--limit", type=int, default=0, help="about this many query sequences (smoke)")
    a = ap.parse_args()
    {"map": stage_map, "fold": stage_fold}[a.stage](a)
