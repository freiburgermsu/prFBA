#!/usr/bin/env python
"""Extract the inputs of the consensus run, then gate the PGFam -> EC map against the truth.

A. GEM flux harness records. For the 200 organisms of gem_flux_validation/data/main/plan.json,
   take the FullLength16S and V4 hit records from the 10k-panel hits
   (region_validation_d100/data/hits/asv_top20_alignment_hits.json) and apply the harness's own
   self-exclusion (score_genecap.exclude_self_record at 0.987, exactly as plan.recompute_16s).
   -> work/gemflux_records.json  {"<gid>__<region>": excluded record}
B. PGFam sets (bvbrc_cache/genome_gene_families.json, read once) for the 8,872 shared-reference
   panel genomes, the 200 flux organisms and every genome in the first 100 hits of the flux
   records. -> work/pgfam_sets.pkl  {"vocab": [pgfam...], "sets": {gid: np.int32 array}}
C. Gate 1: for every panel genome, norm_ec(U pgfam_ec[p]) restricted to the EC universe must equal
   _cache_panel_ec.json, for each of the two function_maps.json files.  -> work/gate_truth_map.json

CPU only (JSON parsing and set arithmetic, no GPU path). Interpreter ~/Documents/py_venv/bin/python.
"""
import gc
import json
import os
import pickle
import sys
import time

import numpy as np
import orjson

HERE = os.path.dirname(os.path.abspath(__file__))
REVIEW = os.path.dirname(HERE)
SR = os.path.dirname(REVIEW)
REPO = os.path.abspath(os.path.join(SR, "..", ".."))
WORK = os.path.join(HERE, "work")
sys.path.insert(0, REVIEW)
import pilot_local_hsp as P  # noqa: E402  (norm_ec, D)

T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


def part_a():
    sys.path.insert(0, os.path.join(REPO, "region_validation_d100", "scripts"))
    import score_genecap as SG
    plan = json.load(open(os.path.join(REPO, "gem_flux_validation", "data", "main", "plan.json")))
    orgs = sorted(plan["organisms"])
    keys = {f"{g}__{r}": (g, r) for g in orgs for r in ("FullLength16S", "V4")}
    path = os.path.join(REPO, "region_validation_d100", "data", "hits", "asv_top20_alignment_hits.json")
    hits = orjson.loads(open(path, "rb").read())
    log(f"A: 10k-panel hits loaded, {len(hits)} records")
    out, nbr_ids, nrm = {}, set(), {}
    for k, (g, r) in keys.items():
        hr = hits[k]
        rec, n = SG.exclude_self_record(hr, g, SG._src_taxon_id(g), 0.987)
        out[k] = rec
        nrm[k] = n
        for h in (rec.get("top20") or [])[:100]:
            nbr_ids.add(str(h["genome_id"]))
    del hits
    gc.collect()
    with open(os.path.join(WORK, "gemflux_records.json"), "wb") as fh:
        fh.write(orjson.dumps(out))
    log(f"A: {len(out)} excluded records written; {len(nbr_ids)} distinct genomes in their first 100 hits; "
        f"hits removed by exclusion median {int(np.median(list(nrm.values())))}")
    return set(orgs), nbr_ids


def part_b(orgs, nbr_ids):
    fp = json.load(open(os.path.join(P.D, "fold_plan.json")))
    panel = set(fp["genome_group"])
    need = panel | orgs | nbr_ids
    cache = orjson.loads(open(os.path.join(REPO, "bvbrc_cache", "genome_gene_families.json"), "rb").read())
    log(f"B: PGFam cache loaded, {len(cache)} genomes; need {len(need)}")
    vocab, idx, sets, missing, empty = [], {}, {}, [], []
    for g in sorted(need):
        v = cache.get(g)
        if v is None:
            missing.append(g)
            continue
        if not v:
            empty.append(g)
        arr = []
        for p in v:
            j = idx.get(p)
            if j is None:
                j = idx[p] = len(vocab)
                vocab.append(p)
            arr.append(j)
        sets[g] = np.array(sorted(set(arr)), dtype=np.int32)
    del cache
    gc.collect()
    with open(os.path.join(WORK, "pgfam_sets.pkl"), "wb") as fh:
        pickle.dump({"vocab": vocab, "sets": sets}, fh, protocol=5)
    miss = {"panel": sorted(set(missing) & panel), "orgs": sorted(set(missing) & orgs),
            "nbrs": len(set(missing) & nbr_ids), "empty_panel": sorted(set(empty) & panel),
            "empty_nbrs": len(set(empty) & nbr_ids)}
    json.dump(miss, open(os.path.join(WORK, "pgfam_missing.json"), "w"), indent=1)
    log(f"B: {len(sets)} sets written, vocab {len(vocab)}; missing panel {len(miss['panel'])}, orgs "
        f"{len(miss['orgs'])}, nbrs {miss['nbrs']}; empty panel {len(miss['empty_panel'])}, nbrs {miss['empty_nbrs']}")
    return vocab, sets, panel


def part_c(vocab, sets, panel):
    uni = json.load(open(os.path.join(P.D, "panel_ec_universe.json")))
    U = set(P.norm_ec(e) for e in uni["ec"]) - {None}
    cache = json.load(open(os.path.join(P.D, "_cache_panel_ec.json")))
    truth = {g: frozenset(x for x in (P.norm_ec(e) for e in v["ec"]) if x in U) for g, v in cache.items()}
    res = {}
    for name in ("region_validation/picrust2_comparison", "region_validation_d100/picrust2_comparison"):
        maps = orjson.loads(open(os.path.join(REPO, name, "data", "function_maps.json"), "rb").read())
        pe = maps["pgfam_ec"]
        eq, diff, nt, ex = 0, 0, 0, []
        for g in sorted(panel):
            if g not in truth:
                nt += 1
                continue
            s = sets.get(g)
            ec = set()
            if s is not None:
                for j in s:
                    ec.update(pe.get(vocab[j], ()))
            ec = frozenset(x for x in (P.norm_ec(e) for e in ec) if x in U)
            if ec == truth[g]:
                eq += 1
            else:
                diff += 1
                if len(ex) < 10:
                    ex.append({"genome": g, "missing": sorted(truth[g] - ec)[:10], "extra": sorted(ec - truth[g])[:10],
                               "n_missing": len(truth[g] - ec), "n_extra": len(ec - truth[g])})
        res[name] = {"equal": eq, "differ": diff, "no_truth_entry": nt, "examples": ex}
        log(f"C: {name}: equal {eq}, differ {diff}, panel genomes without a truth entry {nt}")
    json.dump(res, open(os.path.join(WORK, "gate_truth_map.json"), "w"), indent=1)


if __name__ == "__main__":
    os.makedirs(WORK, exist_ok=True)
    orgs, nbr = part_a()
    vocab, sets, panel = part_b(orgs, nbr)
    part_c(vocab, sets, panel)
    log("done")
