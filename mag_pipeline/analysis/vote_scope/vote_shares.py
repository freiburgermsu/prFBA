#!/usr/bin/env python
"""vote_shares.py: how often could the consensus vote (CV) change a MAG pipeline step-1 genome?

Question (taxfold, 2026-12-17 ~9:30 AM CST, after Andrew's "all of the deployments means every
implementation of prFBA, including the MAG pipeline"): for the step-1 synthetic genomes of the 39
salterns samples, by rank-1 neighbour ANI tier,
  A. the share of records where the vote CAN change the family set: the rank-1 neighbour holds
     normalised weight w1/sum(w) <= 0.5 (w1/sum(w) > 0.5 makes the vote's set exactly the rank-1
     neighbour's families: each has q >= w1/sum(w) > 0.5 and no other family can reach 0.5, so A is
     an upper bound on records where it DOES), or the vote falls back to n_selected >= 2 reps at
     w = 1 (an equal-weight majority with one donor per family is not the union);
  B. the share whose rank-1 neighbour is not a selected reference (the union's genome).
provably_union: the vote genome provably equals the union genome (n_selected == 1 only):
  - fallback (no stage-0 survivor) to the single rep: the vote runs on the rep alone, or, if the
    rep has no PGFam set, raises NoUsableNeighbour and the builder keeps the union genome (D6);
  - or w1/sum(w) > 0.5, the rank-1 neighbour is the rep, and the rep's genome dict
    (mag_pipeline/cache/genomes/<gid>.json, read-only) carries PGFam ids (a rep without any is
    dropped by the keep filter and the other neighbours set the families) or it is the only
    neighbour (then D6 again).
  Not checkable here (stated, not counted): the PGFam STORE set the vote uses must equal the
  pgfam ids in the rep's genome dict (q comes from the store, donors and F2 from the dict;
  consensus_vote.py fam_fns/choose_donors). Reps present in the shared cache are compared
  (rep_store_vs_dict); reps the cache lacks would be fetched (D4).

The vote's neighbour rule (prFBA-vote consensus_vote.py header, pfunc_estimator._assemble): stage-0
survivors sorted (-identity, -align_score) over rank order, one per species (species_key), K = 100,
reps_first = False, w = exp(-(id1 - id)/0.02), id1 = the best survivor; no survivor -> the selected
reps at w = 1. Stage 0 has no genome-scale definition, so eight variants are reported:
  raw_16s      : neighbours_from_hits on the raw record, i.e. the benchmark's rule: the raw skani
                 list (iter<j>/hits_mapped.json, before synth's majority filter), coverage
                 (AF_query/100, mag_skani_hits aligned_len) >= 0.90 and ANI >= 86.5; equals "port"
  port         : the port's vote_neighbours as it stands, on the MAG selection audit (the record
                 build_for_asv holds): coverage >= 0.90, ANI >= 86.5, edlib None passes; checked
                 against prFBA-vote pfunc_estimator.neighbours_from_decisions(reps_first=False)
  ani_knobs    : taxfold's pre-declared primary (gem_flux_validation/VOTE_MAG_ARMS_PREDECLARE.md,
                 sha256 d9ef6938...9b8f, 2026-12-17 9:34 AM CST): the caller's ANI_KNOBS stage 0
                 on the audit: coverage >= cov_min 0.15 and ANI >= family_floor 0.83
  raw_ani_knobs: the ANI_KNOBS stage 0 on the RAW record (what neighbours_from_hits with caller
                 knobs would see, before synth's majority filter): AF_query >= 15, ANI >= 83
  audit        : the audit, ANI >= 86.5, no coverage term (sensitivity)
  audit83      : the audit, ANI >= 83, no coverage term (= ani_knobs here: the majority filter
                 already drops hits with AF_query < 15)
  raw_id_only  : the raw record, ANI >= 86.5, no coverage term (no code runs this; it shows what
                 the majority filter and the coverage term each remove)
  raw_afref    : raw_id_only plus AF_ref >= 90 (no code runs this either)
Keep filter (sensitivity, --pgfam): neighbours absent from the shared PGFam cache
(bvbrc_cache/genome_gene_families.json, read-only, streamed once and memoised in the output) or with
an empty set are dropped and w renormalised, as the port does with --pfunc-no-fetch. Nothing is
fetched from BV-BRC.

Records: every MAG of final/manifest.json with status 'built' (abstained MAGs never reach the vote);
its audit is final/selection.json (accepted_iteration j, refine.py) and its raw hits
iter<j>/hits_mapped.json. Out of scope here: the cluster (_c, cluster_pgenome.py) and fragment
genomes (fragments.py), built by build_for_asv from records without 'decisions' and up to 5 refs:
the vote there always falls back to the reps at w = 1. Read-only on the run directories and caches.
Interpreter: ~/Documents/py_venv/bin/python.

  python vote_shares.py [--pgfam] [--out results]
"""
from __future__ import annotations

import argparse
import collections
import glob
import hashlib
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.abspath(os.path.join(HERE, "..", ".."))          # mag_pipeline/
PRFBA = os.path.dirname(PKG)
RUNS = os.path.join(PKG, "runs", "salterns_all")
GENOMES = os.path.join(PKG, "cache", "genomes")                 # {gid}.json source genome dicts
VOTE_TREE = os.path.join(os.path.dirname(PRFBA), "prFBA-vote")
PGFAM_CACHE = os.path.join(PRFBA, "bvbrc_cache", "genome_gene_families.json")

sys.dont_write_bytecode = True
sys.path.insert(0, PRFBA)
import select_references as S  # noqa: E402  (read-only: _norm for the species key)

TAU = 0.02
K = 100
HITS_USED = 100
VARIANTS = ("raw_16s", "port", "ani_knobs", "raw_ani_knobs", "audit", "audit83", "raw_id_only", "raw_afref")
# variant -> (source, ANI floor, coverage floor (fraction of the MAG), AF_ref floor (%))
RULES = {"raw_16s": ("raw", 0.865, 0.90, None), "port": ("audit", 0.865, 0.90, None),
         "ani_knobs": ("audit", 0.83, 0.15, None), "raw_ani_knobs": ("raw", 0.83, 0.15, None),
         "audit": ("audit", 0.865, None, None), "audit83": ("audit", 0.83, None, None),
         "raw_id_only": ("raw", 0.865, None, None), "raw_afref": ("raw", 0.865, None, 90.0)}
TIERS = ((99.0, "ani>=99"), (97.0, "97-99"), (95.0, "95-97"), (90.0, "90-95"),
         (86.5, "86.5-90"), (83.0, "83-86.5"), (-1.0, "<83"))


def species_key(species, gid):
    return S._norm(species) or f"genome:{gid}"


def ani_tier(ani):
    for lo, name in TIERS:
        if ani >= lo:
            return name
    return "<83"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def assemble(reps, survivors):
    """reps [(gid, identity, species)], survivors sorted [(gid, identity, species)] ->
    ([(gid, identity, w)], fallback). reps_first=False, dedup species, K, tau (port _assemble)."""
    out, seen, seen_g = [], set(), set()
    for g, x, sp in survivors:
        if len(out) >= K:
            break
        if g in seen_g:
            continue
        k = species_key(sp, g)
        if k in seen:
            continue
        seen.add(k)
        seen_g.add(g)
        out.append((g, x))
    if not out:
        fb, sfb = [], set()
        for g, x, _ in reps:
            if g not in sfb:
                sfb.add(g)
                fb.append((g, x, 1.0))
        return fb[:K], True
    id1 = max(x for _, x in out)
    return [(g, x, math.exp(-(id1 - x) / TAU)) for g, x in out], False


def survivors_for(variant, raw, audit, mag_len):
    src_kind, floor, cov_min, afref_min = RULES[variant]
    keep = []
    if src_kind == "raw":
        for h in raw[:HITS_USED]:
            if h["identity"] < floor:
                continue
            if cov_min is not None:
                # mag_skani_hits: aligned_len = round(af_query/100 * mag_len); select_references /
                # stage0_hits: coverage = round(min(aligned_len/asv_len, 1), 4)
                al = h["aligned_len"] if h.get("aligned_len") is not None else \
                    int(round((h.get("af_query") or 0.0) / 100.0 * mag_len))
                if round(min(al / mag_len, 1.0), 4) < cov_min:
                    continue
            if afref_min is not None and (h.get("af_ref") or 0.0) < afref_min:
                continue
            keep.append((h["genome_id"], h["identity"], h["align_score"], h["species"]))
    else:
        src = sorted(audit, key=lambda d: (d.get("rank") if d.get("rank") is not None else 10**9))
        for d in src[:HITS_USED]:
            ident, cov = d.get("identity"), d.get("coverage")
            if ident is None or ident < floor or d.get("stage") == "identity_floor":
                continue
            if cov_min is not None:
                if cov is None or cov < cov_min:
                    continue
                if d.get("edlib_agreement") is not None and d["edlib_agreement"] > 0.02:
                    continue
            keep.append((str(d["genome_id"]), ident, d["align_score"], d.get("species")))
    keep.sort(key=lambda t: (-t[1], -t[2]))      # stable over rank order
    return [(g, x, sp) for g, x, _a, sp in keep]


_dict_pgfams = {}


def dict_pgfams(gid):
    """The PGFam ids on the features of a source genome dict (mag_pipeline/cache/genomes), or
    None when the dict is not cached."""
    if gid not in _dict_pgfams:
        p = os.path.join(GENOMES, f"{gid}.json")
        if not os.path.exists(p):
            _dict_pgfams[gid] = None
        else:
            d = json.load(open(p))
            _dict_pgfams[gid] = {f["pgfam_id"] for f in d.get("features", []) if f.get("pgfam_id")}
    return _dict_pgfams[gid]


def load_records():
    recs = []
    for rd in sorted(glob.glob(os.path.join(RUNS, "*.combined_031"))):
        sample = os.path.basename(rd).split(".")[0]
        man = json.load(open(os.path.join(rd, "final", "manifest.json")))
        sel = json.load(open(os.path.join(rd, "final", "selection.json")))
        hits_cache = {}
        for m, mv in man.items():
            if m == "_meta":
                continue
            s = sel.get(m) or {}
            st = mv.get("status")
            j = s.get("accepted_iteration", mv.get("accepted_iteration"))
            row = dict(sample=sample, mag=m, status=st, tier=s.get("tier"),
                       n_selected=s.get("n_selected", 0), accepted_iteration=j)
            if st != "built":
                recs.append((row, None, None, None, None))
                continue
            if j not in hits_cache:
                hits_cache[j] = json.load(open(os.path.join(rd, f"iter{j}", "hits_mapped.json")))
            hr = hits_cache[j].get(m) or {}
            raw = []
            for h in hr.get("top20") or []:
                lin = h.get("lineage") or {}
                raw.append(dict(genome_id=str(h["genome_id"]), identity=round(h["identity"], 4),
                                align_score=h["align_score"], af_query=h.get("af_query"),
                                af_ref=h.get("af_ref"), species=lin.get("Species"),
                                aligned_len=h.get("aligned_len")))
            reps = [(str(x["genome_id"]), x.get("identity"), x.get("species"))
                    for x in s.get("selected") or []]
            row["n_raw_hits"] = len(raw)
            row["n_audit"] = len(s.get("decisions") or [])
            recs.append((row, raw, s.get("decisions") or [], reps, hr.get("mag_len") or s.get("asv_len")))
    return recs


def stream_pgfam(want, path=PGFAM_CACHE, memo=None, want_sets=()):
    """({gid: has a non-empty PGFam set}, {gid: set} for want_sets, seconds) for the wanted genomes
    found in the shared cache (absent genomes are not keys). memo: a JSON file of an earlier pass
    over the same cache file (size and mtime must match), reused when it covers the request."""
    import ijson
    st = os.stat(path)
    stamp = {"path": path, "size": st.st_size, "mtime": st.st_mtime}
    want_sets = set(want_sets)
    if memo and os.path.exists(memo):
        m = json.load(open(memo))
        if (m.get("stamp") == stamp and want <= set(m["wanted"])
                and want_sets <= set(m.get("wanted_sets", []))):
            return ({g: v for g, v in m["have"].items() if g in want},
                    {g: set(v) for g, v in m.get("sets", {}).items() if g in want_sets}, 0.0)
    have, sets = {}, {}
    t0 = time.time()
    with open(path, "rb") as fh:
        for k, v in ijson.kvitems(fh, ""):
            if k in want:
                have[k] = bool(v)
                if k in want_sets:
                    sets[k] = {x if isinstance(x, str) else (x.get("pgfam_id") or x.get("id"))
                               for x in (v or [])} - {None}
                if len(have) == len(want):
                    break
    secs = time.time() - t0
    if memo:
        with open(memo, "w") as f:
            json.dump({"stamp": stamp, "wanted": sorted(want), "have": have,
                       "wanted_sets": sorted(want_sets), "sets": {g: sorted(v) for g, v in sets.items()}}, f)
    return have, sets, secs


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--pgfam", action="store_true", help="also stream the PGFam cache (keep filter)")
    ap.add_argument("--out", default=os.path.join(HERE, "results"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    recs = load_records()
    port = None
    port_sha = None
    pe_path = os.path.join(VOTE_TREE, "pfunc_estimator.py")
    if os.path.exists(pe_path):
        sys.path.insert(0, VOTE_TREE)
        import importlib
        port = importlib.import_module("pfunc_estimator")
        port_sha = sha256(pe_path)
        sys.path.pop(0)

    rows, neigh = [], {}
    checks = {"port_vs_neighbours_from_decisions": [0, 0], "raw_16s_vs_neighbours_from_hits": [0, 0],
              "raw_16s_vs_port": [0, 0]}
    rep_ids_all = set()
    for row, raw, audit, reps, mag_len in recs:
        if raw is None:
            rows.append(dict(row, variant=None))
            continue
        rep_ids = {g for g, _, _ in reps}
        rep_ids_all |= rep_ids
        rep_pg = {g: dict_pgfams(g) for g in rep_ids}
        row["rep_dict_cached"] = all(v is not None for v in rep_pg.values())
        row["rep_has_pgfam"] = all(bool(v) for v in rep_pg.values())
        nbs = {}
        for v in VARIANTS:
            surv = survivors_for(v, raw, audit, mag_len)
            nb, fb = assemble(reps, surv)
            nbs[v] = nb
            neigh[(row["sample"], row["mag"], v)] = nb
            sw = sum(w for _, _, w in nb)
            g1, x1, w1 = nb[0]
            share = w1 / sw if sw else None
            n1 = row["n_selected"] == 1
            if fb:
                can_change = row["n_selected"] >= 2
                prov = n1
            else:
                can_change = share <= 0.5
                prov = (n1 and share > 0.5 and g1 in rep_ids
                        and (row["rep_has_pgfam"] or len(nb) == 1))
            r = dict(row, variant=v, fallback=fb, n_survivors=len(surv), n_neighbours=len(nb),
                     rank1_genome=g1, rank1_ani=(round(100 * x1, 2) if x1 is not None else None),
                     rank1_tier=("fallback" if fb else ani_tier(100 * x1)), w1_share=share,
                     can_change=can_change, rank1_is_selected=g1 in rep_ids, provably_union=prov,
                     n_w_ge_0p1=sum(1 for _, _, w in nb if w >= 0.1), _rep_ids=rep_ids)
            rows.append(r)
        if port is not None:
            sel_rec = {"selected": [{"genome_id": g, "identity": x, "species": sp} for g, x, sp in reps],
                       "decisions": audit}
            pn = [(str(g), round(float(w), 12)) for g, w in
                  port.neighbours_from_decisions(sel_rec, dedup="species", reps_first=False)]
            c = checks["port_vs_neighbours_from_decisions"]
            c[0] += 1
            c[1] += pn != [(g, round(w, 12)) for g, _, w in nbs["port"]]
            # the benchmark's raw-record builder, given the hits as mag_skani_hits shapes them
            top = [dict(rank=i + 1, genome_id=h["genome_id"], identity=h["identity"],
                        align_score=h["align_score"],
                        aligned_len=(h["aligned_len"] if h.get("aligned_len") is not None
                                     else int(round((h.get("af_query") or 0.0) / 100.0 * mag_len))),
                        edlib_identity=None, taxon_id=None, lineage={"Species": h["species"]})
                   for i, h in enumerate(raw)]
            try:
                ph = [(str(g), round(float(w), 12)) for g, w in port.neighbours_from_hits(
                    {"top20": top, "asv_len": mag_len}, reps=[g for g, _, _ in reps],
                    dedup="species", reps_first=False)]
                c = checks["raw_16s_vs_neighbours_from_hits"]
                c[0] += 1
                c[1] += ph != [(g, round(w, 12)) for g, _, w in nbs["raw_16s"]]
            except Exception as e:   # signature drift in the in-progress port: record, do not fail
                checks.setdefault("neighbours_from_hits_errors", []).append(f"{row['mag']}: {e!r}"[:200])
        c = checks["raw_16s_vs_port"]
        c[0] += 1
        c[1] += [(g, round(w, 12)) for g, _, w in nbs["raw_16s"]] != [(g, round(w, 12)) for g, _, w in nbs["port"]]

    pg, pg_sets, pg_secs = {}, {}, None
    store_vs_dict = None
    if a.pgfam:
        want = {g for nb in neigh.values() for g, _, _ in nb} | rep_ids_all
        pg, pg_sets, pg_secs = stream_pgfam(want, memo=os.path.join(a.out, "pgfam_membership.json"),
                                            want_sets=rep_ids_all)
        store_vs_dict = collections.Counter()
        for g in sorted(rep_ids_all):
            dp = dict_pgfams(g)
            if g not in pg_sets:
                store_vs_dict["rep_absent_from_cache"] += 1
            elif dp is None:
                store_vs_dict["rep_dict_not_cached"] += 1
            elif pg_sets[g] == dp:
                store_vs_dict["equal"] += 1
            elif pg_sets[g] < dp:
                store_vs_dict["store_subset_of_dict"] += 1
            elif pg_sets[g] > dp:
                store_vs_dict["store_superset_of_dict"] += 1
            else:
                store_vs_dict["differ_both_ways"] += 1
        for r in rows:
            if r.get("variant") is None:
                continue
            nb = neigh[(r["sample"], r["mag"], r["variant"])]
            r["rank1_in_pgfam_cache"] = pg.get(r["rank1_genome"], False)
            kept = [(g, x, w) for g, x, w in nb if pg.get(g, False)]
            if kept:
                skw = sum(w for _, _, w in kept)
                r["cache_rank1_genome"] = kept[0][0]
                r["cache_w1_share"] = kept[0][2] / skw
                r["cache_rank1_is_selected"] = kept[0][0] in r["_rep_ids"]
            else:
                r["cache_rank1_genome"], r["cache_w1_share"], r["cache_rank1_is_selected"] = None, None, None
            r["cache_n_kept"] = len(kept)

    cols = ["sample", "mag", "status", "tier", "n_selected", "accepted_iteration", "n_raw_hits", "n_audit",
            "rep_dict_cached", "rep_has_pgfam",
            "variant", "fallback", "n_survivors", "n_neighbours", "n_w_ge_0p1", "rank1_genome", "rank1_ani",
            "rank1_tier", "w1_share", "can_change", "rank1_is_selected", "provably_union",
            "rank1_in_pgfam_cache", "cache_n_kept", "cache_rank1_genome", "cache_w1_share", "cache_rank1_is_selected"]
    with open(os.path.join(a.out, "per_record.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join("" if r.get(c) is None else (f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c]))
                              for c in cols) + "\n")

    st = collections.Counter(r["status"] for r in rows if r.get("variant") in (None, VARIANTS[0]))
    built0 = [r for r in rows if r.get("variant") == VARIANTS[0]]
    summ = {"_meta": {"created": time.strftime("%Y-%m-%d %H:%M:%S %Z"), "runs": RUNS,
                      "n_samples": len({r['sample'] for r in rows}), "mag_status": dict(st),
                      "n_selected": dict(collections.Counter(r["n_selected"] for r in built0)),
                      "reps": {"unique": len(rep_ids_all),
                               "dict_not_cached": sum(dict_pgfams(g) is None for g in rep_ids_all),
                               "dict_without_pgfam": sum(dict_pgfams(g) == set() for g in rep_ids_all),
                               "records_rep_without_pgfam": sum(not r["rep_has_pgfam"] for r in built0)},
                      "port_pfunc_estimator_sha256": port_sha,
                      "checks_[n, mismatches]": checks,
                      "pgfam_cache": (PGFAM_CACHE if a.pgfam else None),
                      "pgfam_stream_seconds": pg_secs,
                      "pgfam_wanted": (len(pg) if False else None),
                      "pgfam_found": (len(pg) if a.pgfam else None),
                      "rep_store_vs_dict": (dict(store_vs_dict) if store_vs_dict is not None else None),
                      "tau": TAU, "K": K, "rules": RULES}}
    if a.pgfam:
        summ["_meta"]["pgfam_wanted"] = len({g for nb in neigh.values() for g, _, _ in nb} | rep_ids_all)

    def agg(sub):
        n = len(sub)
        if not n:
            return {"n": 0}
        d = {"n": n,
             "fallback": sum(r["fallback"] for r in sub) / n,
             "A_can_change": sum(r["can_change"] for r in sub) / n,
             "B_rank1_not_selected": sum(not r["rank1_is_selected"] for r in sub) / n,
             "provably_union": sum(r["provably_union"] for r in sub) / n,
             "n_selected_ge2": sum(r["n_selected"] >= 2 for r in sub) / n,
             "median_neighbours": sorted(r["n_neighbours"] for r in sub)[n // 2],
             "median_neighbours_w_ge_0p1": sorted(r["n_w_ge_0p1"] for r in sub)[n // 2],
             "counts": {"fallback": sum(r["fallback"] for r in sub), "A": sum(r["can_change"] for r in sub),
                        "B": sum(not r["rank1_is_selected"] for r in sub),
                        "provably_union": sum(r["provably_union"] for r in sub)}}
        if a.pgfam:
            nk = [r for r in sub if r.get("cache_w1_share") is not None]
            d["no_fetch"] = {
                "rank1_in_pgfam_cache": sum(bool(r.get("rank1_in_pgfam_cache")) for r in sub) / n,
                "no_kept_neighbour_D6_union_kept": 1 - len(nk) / n,
                "A_can_change": sum((not r["fallback"]) and r["cache_w1_share"] <= 0.5 for r in nk) / n,
                "B_rank1_kept_not_selected": sum(r["cache_rank1_is_selected"] is False for r in nk) / n}
        return d

    for v in VARIANTS:
        sub = [r for r in rows if r.get("variant") == v]
        summ[v] = {"all_built": agg(sub),
                   "by_rank1_tier": {t: agg([r for r in sub if r["rank1_tier"] == t])
                                     for t in ["fallback"] + [n for _, n in TIERS]},
                   "by_selection_tier": {t: agg([r for r in sub if r["tier"] == t])
                                         for t in sorted({r["tier"] for r in sub if r["tier"]})}}
    with open(os.path.join(a.out, "summary.json"), "w") as f:
        json.dump(summ, f, indent=1, default=list)
    print(json.dumps({v: {k: x for k, x in summ[v]["all_built"].items() if k != "counts"} for v in VARIANTS},
                     indent=1))
    print(json.dumps(summ["_meta"], indent=1, default=list))


if __name__ == "__main__":
    main()
