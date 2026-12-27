#!/usr/bin/env python
"""Stage 1 of the pre-declared domain-filter test (bench2/PREDECLARE.md): filter, selection and
neighbour lists for one fold of the genus-held-out 16S benchmark, at one depth.

  python -B stage1_select.py --fold N --depth 100|200 [--limit M] [--out-root DIR]
  -> DIR/sel/d{DEPTH}/f{FOLD}.json.gz = {"meta": {...}, "queries": {md5: Q}}   (+ f{FOLD}_meta.json)

For every query sequence the consensus benchmark scored in the fold (all md5s of the fold in
consensus work/ec/ec_scored_cells.csv.gz, abstained cells included):
  rec0   the stored hit record (200 hits in rank order, key 'top20');
  rec_d  a deep copy cut to its first DEPTH hits by rank (DEPTH 200 = rec0 unchanged);
  before select_references.select_representatives(rec_d)            (no filter)
  rec_f  DomainFilter.apply(rec_d), called once                       (committed a4fc044 API)
  after  select_representatives(rec_f)
  nb     pfunc_estimator.neighbours_from_hits(rec, reps=..., dedup='species', reps_first=False)
         on (rec_d, reps_before) and (rec_f, reps_after) -- what fv_bench's common.fold_neighbours
         builds; the control list is fv_bench's own: (rec0, the STORED exact_tie reps).
Selection: the benchmark's frozen exact_tie knobs (dfv_common.frozen_knobs) and the fold's PGFam
subset cache for the P3 tie-break (provider and gene counts as dfv_bench_sel.py).
The control list is built with the worktree's pfunc_estimator; fv_bench (stage 2) uses the live tree's
copy (ec_run). The run stops when the two files differ, and meta.code.pfunc_estimator_live records the
live file's git blob sha1 so that stage 2 can assert that it imports the same file.

The filter and selection code is loaded from the fv-domain worktree (dfv_common.worktree());
this process never imports fv_bench or ec_run. Both big inputs (hits, predictions) are streamed
(ijson yajl2_c, use_float=True, as run_prfba_fold.py streams its caches), so the peak is about
the PGFam cache, not the 1.3 GB hit file. Nothing is written outside --out-root (under bench2/).
"""
import sys
sys.dont_write_bytecode = True        # first: no __pycache__ in the worktree or validate/

import argparse  # noqa: E402
import gzip  # noqa: E402
import hashlib  # noqa: E402
import importlib.util  # noqa: E402
import json  # noqa: E402
import os  # noqa: E402
import resource  # noqa: E402
import socket  # noqa: E402
import subprocess  # noqa: E402
import time  # noqa: E402

import ijson  # noqa: E402
import orjson  # noqa: E402

HOME = os.path.expanduser("~")
VAL = os.path.join(HOME, "prfba_funcvote", "deploy_fv", "validate")
BENCH2 = os.path.join(VAL, "bench2")
os.environ.setdefault("FVBENCH_OUT", os.path.join(BENCH2, "fvbench_out"))   # fv_bench is never imported here
DOMAIN_MAP = os.path.join(VAL, "out", "domain_map.json")
COMMIT = "a4fc044"
CHECK_BLOBS = ("select_references.py", "pfunc_estimator.py", "pfunc_strings.py")
EMPTY_FV1 = ("1503470.4",)            # genomes with an empty fv1 record (amendment 1)
N_EXAMPLES = 50


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def peak_gb():
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576, 2)


class HashReader:
    """File wrapper that sha256-hashes what the parser reads (the whole file is always read)."""

    def __init__(self, fh):
        self.fh, self.h, self.n = fh, hashlib.sha256(), 0

    def read(self, n=-1):
        b = self.fh.read(n)
        self.h.update(b)
        self.n += len(b)
        return b

    def digest(self):
        while self.read(1 << 24):
            pass
        return self.h.hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def blob_sha1(path):
    data = open(path, "rb").read()
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def git(wt, *args):
    return subprocess.run(["git", "-C", wt, "--no-optional-locks", *args], capture_output=True,
                          text=True, check=True).stdout.strip()


def load_dfv_common():
    path = os.path.join(VAL, "dfv_common.py")
    spec = importlib.util.spec_from_file_location("dfv_common", path)
    sys.modules["dfv_common"] = m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def reps_of(sel):
    """Selected genome ids, selection order, deduplicated (dfv_bench_sel.reps_of)."""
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


def n_species_dedup(sel):
    return sum(1 for d in (sel.get("decisions") or []) if d.get("stage") == "species_dedup")


def depth_cut(rec0, depth):
    """Deep copy of a hit record holding its first `depth` hits by rank; (copy, was_in_rank_order)."""
    r = orjson.loads(orjson.dumps(rec0))
    top = r.get("top20") or []
    ranks = [h.get("rank") for h in top]
    ordered = all(a is not None and b is not None and a < b for a, b in zip(ranks, ranks[1:]))
    if not ordered:
        top = [h for _, h in sorted(enumerate(top), key=lambda ih: (
            ih[1].get("rank") if ih[1].get("rank") is not None else float("inf"), ih[0]))]
    r["top20"] = top[:depth]
    return r, ordered


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fold", type=int, required=True)
    ap.add_argument("--depth", type=int, required=True, choices=(100, 200))
    ap.add_argument("--limit", type=int, default=0, help="about this many query sequences (smoke; stride sample)")
    ap.add_argument("--md5-file", default=None, help="smoke: only these query md5s (one per line) of the fold")
    ap.add_argument("--out-root", default=BENCH2, help=f"output root, under {BENCH2} (default: it)")
    a = ap.parse_args()
    t0 = time.time()
    out_root = os.path.realpath(a.out_root)
    if not (out_root + os.sep).startswith(os.path.realpath(BENCH2) + os.sep):
        raise SystemExit(f"--out-root must lie under {BENCH2}, not {out_root}")
    if (a.limit or a.md5_file) and out_root == os.path.realpath(BENCH2):
        raise SystemExit("--limit/--md5-file write a partial fold: give --out-root (e.g. bench2/smoke)")
    path = os.path.join(out_root, "sel", f"d{a.depth}", f"f{a.fold}.json.gz")

    # ---------------------------------------------------------------- code under test
    D = load_dfv_common()
    SR_, PE = D.worktree()            # worktree first on sys.path; asserts the module paths
    for bad in ("ec_run", "common", "pilot_local_hsp", "function_strings"):
        assert bad not in sys.modules, f"{bad} is loaded: stage 1 must not share a process with fv_bench/ec_run"
    head = git(D.WT, "rev-parse", "HEAD")
    want_commit = git(D.WT, "rev-parse", COMMIT)
    blobs = {}
    for f in CHECK_BLOBS:
        disk = blob_sha1(os.path.join(D.WT, f))
        blobs[f] = {"disk": disk, COMMIT: git(D.WT, "rev-parse", f"{COMMIT}:{f}")}
        blobs[f]["equal"] = blobs[f]["disk"] == blobs[f][COMMIT]
        if not blobs[f]["equal"]:
            raise SystemExit(f"{f} in {D.WT} is not the {COMMIT} file: {blobs[f]}")
    live_pe = os.path.join(D.REPO, "pfunc_estimator.py")
    live_pe_sha1 = blob_sha1(live_pe)
    pe_live_equal = live_pe_sha1 == blobs["pfunc_estimator.py"]["disk"]   # fv_bench's PE is the live tree's
    if not pe_live_equal:
        # stage 2 builds fv_bench's lists with ec_run's PE (the live tree's file), while both lists of the
        # control control_nb_equal_fvbench come from the worktree's PE: a drift would stay invisible
        raise SystemExit(f"{live_pe} (blob {live_pe_sha1}) differs from the worktree's pfunc_estimator.py "
                         f"(blob {blobs['pfunc_estimator.py']['disk']}): nothing written")
    knobs, _fz = D.frozen_knobs()
    base = os.path.join(D.BD, "prfba", f"f{a.fold:02d}_d100")
    log(f"fold {a.fold} depth {a.depth}: worktree HEAD {head[:9]}, {COMMIT} blobs equal; knobs {knobs}")

    # ---------------------------------------------------------------- query list (all scored cells)
    import pandas as pd
    cells_path = os.path.join(D.CONS, "work", "ec", "ec_scored_cells.csv.gz")
    cells = pd.read_csv(cells_path, usecols=["md5", "fold"], dtype={"md5": str})
    cells = cells[cells.fold == a.fold]
    md5s = sorted(set(cells.md5))
    n_fold_queries = len(md5s)
    if a.limit:
        md5s = md5s[:: max(1, len(md5s) // a.limit)]
    md5_file_info = None
    if a.md5_file:
        pick = {x.strip() for x in open(a.md5_file) if x.strip()}
        md5s = [m for m in md5s if m in pick]
        md5_file_info = {"path": os.path.abspath(a.md5_file), "n": len(pick), "in_fold": len(md5s)}
    want = set(md5s)
    log(f"fold {a.fold}: {len(want)} of {n_fold_queries} query sequences ({len(cells)} cells)")
    del cells

    # ---------------------------------------------------------------- stored exact_tie predictions
    t = time.time()
    pred_path = os.path.join(base, "predictions.json")
    stored = {}
    with open(pred_path, "rb") as fh:
        hr = HashReader(fh)
        for m, v in ijson.kvitems(hr, "pred.exact_tie", use_float=True):
            if m in want:
                stored[m] = ([str(x) for x in (v.get("reps") or [])], bool(v.get("abstained")),
                             v.get("tier"), v.get("best_identity"))
        pred_sha = hr.digest()
    s_pred = time.time() - t
    log(f"stored predictions for {len(stored)} of {len(want)} queries ({s_pred:.0f} s), peak {peak_gb()} GB")

    # ---------------------------------------------------------------- PGFam subset cache -> P3 tie-break
    t = time.time()
    pg_path = os.path.join(base, "_cache_pgfam_subset.json")
    pgs, counts, intern = {}, {}, {}
    with open(pg_path, "rb") as fh:
        hr = HashReader(fh)
        for g, v in ijson.kvitems(hr, "", use_float=True):
            v = v or ()
            counts[str(g)] = len(v)                      # dfv_bench_sel: len of the cached list
            pgs[str(g)] = frozenset(intern.setdefault(x, x) for x in v)
        pg_sha = hr.digest()
    del intern
    EMPTY = frozenset()
    provider = (lambda g: pgs.get(str(g), EMPTY))       # = frozenset(pg.get(str(g)) or ())
    gcf = (lambda g: counts.get(str(g)))
    s_pg = time.time() - t
    log(f"PGFam subset cache: {len(pgs)} genomes ({s_pg:.0f} s), peak {peak_gb()} GB")

    # ---------------------------------------------------------------- the filter (a4fc044 API)
    res = SR_.TaxdumpDomains(cache=DOMAIN_MAP, log=log)
    DF = SR_.DomainFilter(resolver=res, log=log)
    with open(DOMAIN_MAP) as fh:
        dmap = {str(k): v[0] for k, v in (json.load(fh).get("taxids") or {}).items()}

    def domain_of_taxid(tx):
        return None if tx is None else dmap.get(str(int(tx)))

    def select(rec):
        return SR_.select_representatives(rec, knobs=knobs, gene_provider=provider, gene_count_fn=gcf)

    def neighbours(rec, reps):
        info = {}
        nb = PE.neighbours_from_hits(rec, reps=reps, dedup="species", reps_first=False, info=info)
        return [(str(g), float(w)) for g, w in nb], bool(info.get("fallback_reps"))

    # ---------------------------------------------------------------- per query
    from collections import Counter
    c = Counter()
    ex = {k: [] for k in ("control_reps_mismatch", "control_abstain_mismatch", "control_nb_mismatch",
                          "unchanged_hits_but_changed", "rank1_check_disagree", "newly_abstained",
                          "newly_answered")}
    nb_fvb_diff = {}      # md5 -> unfiltered list, where it differs from fv_bench's AND nb_changed is False
    r1_drop = Counter()
    sole = {g: Counter() for g in EMPTY_FV1}

    def example(key, item):
        if len(ex[key]) < N_EXAMPLES:
            ex[key].append(item)

    def one(m, rec0):
        g2t = {}
        for h in rec0.get("top20") or []:
            g2t.setdefault(str(h.get("genome_id")), SR_.taxid_of_hit(h))

        def dom(g):
            tx = g2t.get(str(g))
            return domain_of_taxid(tx if tx is not None else SR_.taxid_of_hit({"genome_id": str(g)}))

        def nbw(nb):
            tot, acc = sum(w for _, w in nb), {}
            for g, w in nb:
                k = dom(g) or "unknown"
                acc[k] = acc.get(k, 0.0) + w
            return {k: acc[k] / tot for k in sorted(acc)} if tot > 0 else {}

        rec_d, ordered = depth_cut(rec0, a.depth)
        c["records_rank_resorted"] += not ordered
        top_d = rec_d["top20"]
        if top_d and rec_d.get("best_identity") is not None and \
                float(rec_d["best_identity"]) != float(top_d[0]["identity"]):
            c["best_identity_ne_rank1_identity"] += 1
        sel_b = select(rec_d)
        rb = reps_of(sel_b)
        rec_f = DF.apply(rec_d)                       # once per query; rec_d is not modified
        info = rec_f["domain_filter"]
        sel_a = select(rec_f)
        ra = reps_of(sel_a)
        nb_b, fb_b = neighbours(rec_d, rb)
        nb_a, fb_a = neighbours(rec_f, ra)

        r1 = top_d[0] if top_d else None
        kept = rec_f.get("top20") or []
        r1_dropped = bool(r1 is not None and not (kept and kept[0] is r1))
        r1_dom = None if r1 is None else domain_of_taxid(SR_.taxid_of_hit(r1))
        by_dom = bool(r1 is not None and info["dropped_domain"] is not None and r1_dom == info["dropped_domain"])
        if r1_dropped != by_dom:
            c["rank1_check_disagree"] += 1
            example("rank1_check_disagree", m)
        r1_drop[f"{r1_dom or 'unknown'}:{'dropped' if r1_dropped else 'kept'}"] += 1

        nb_changed, reps_changed = nb_b != nb_a, rb != ra
        q = {"abst_before": not rb, "abst_after": not ra, "reps_before": rb, "reps_after": ra,
             "tier_before": sel_b.get("tier"), "tier_after": sel_a.get("tier"),
             "bi_before": sel_b.get("best_identity"), "bi_after": sel_a.get("best_identity"),
             "decision": info["decision"], "domain": info["domain"], "dropped_domain": info["dropped_domain"],
             "species_bacteria": info["species_bacteria"], "species_archaea": info["species_archaea"],
             "hits_in": info["hits_in"], "hits_dropped": info["hits_dropped"],
             "hits_other_domain": info["hits_other_domain"], "hits_unknown_taxid": info["hits_unknown_taxid"],
             "rank1_gid": None if r1 is None else str(r1.get("genome_id")), "rank1_domain": r1_dom,
             "rank1_dropped": r1_dropped,
             "rep_domains_before": [dom(g) for g in rb], "rep_domains_after": [dom(g) for g in ra],
             "nbw_before": nbw(nb_b), "nbw_after": nbw(nb_a),
             "nb_changed": nb_changed, "reps_changed": reps_changed,
             "fallback_before": fb_b, "fallback_after": fb_a}
        if nb_changed:
            q["nb_before"] = [[g, w] for g, w in nb_b]
            q["nb_after"] = [[g, w] for g, w in nb_a]

        # controls against the stored benchmark (pred.exact_tie) and fv_bench's own neighbour list
        s = stored.get(m)
        if s is None:
            c["missing_stored"] += 1
        else:
            s_reps, s_abst, s_tier, s_bi = s
            c["control_reps_equal_stored"] += rb == s_reps
            c["control_abstain_equal_stored"] += (not rb) == s_abst
            c["control_tier_equal_stored"] += sel_b.get("tier") == s_tier
            c["control_bi_equal_stored"] += sel_b.get("best_identity") == s_bi
            if rb != s_reps:
                example("control_reps_mismatch", {"md5": m, "stored": s_reps, "recomputed": rb,
                                                  "tier_stored": s_tier, "tier_recomputed": sel_b.get("tier")})
            if (not rb) != s_abst:
                example("control_abstain_mismatch", {"md5": m, "stored": s_abst, "recomputed": not rb})
            nb_s, _ = neighbours(rec0, s_reps)        # = fv_bench common.fold_neighbours
            if nb_s == nb_b:
                c["control_nb_equal_fvbench"] += 1
            else:
                example("control_nb_mismatch", m)
                if not nb_changed:
                    nb_fvb_diff[m] = [[g, w] for g, w in nb_b]

        c["changed_hits"] += info["hits_dropped"] > 0
        c["changed_reps"] += reps_changed
        c["changed_nb"] += nb_changed
        c["changed_tier"] += sel_b.get("tier") != sel_a.get("tier")
        c["changed_bi"] += sel_b.get("best_identity") != sel_a.get("best_identity")
        c["changed_any"] += reps_changed or nb_changed or (not rb) != (not ra)
        if bool(rb) and not ra:
            c["newly_abstained"] += 1
            example("newly_abstained", m)
        if not rb and bool(ra):
            c["newly_answered"] += 1
            example("newly_answered", m)
        if info["hits_dropped"] == 0 and (reps_changed or nb_changed or
                                          sel_b.get("tier") != sel_a.get("tier")):
            c["unchanged_hits_but_changed"] += 1
            example("unchanged_hits_but_changed", m)
        nd_b, nd_a = n_species_dedup(sel_b), n_species_dedup(sel_a)
        c["species_dedup_collisions_before"] += nd_b
        c["species_dedup_collisions_after"] += nd_a
        c["species_dedup_queries_after"] += nd_a > 0
        c["fallback_before"] += fb_b
        c["fallback_after"] += fb_a
        c["abstained_before"] += not rb
        c["abstained_after"] += not ra
        for g in EMPTY_FV1:
            sole[g]["sole_rep_before"] += rb == [g]
            sole[g]["sole_rep_after"] += ra == [g]
            sole[g]["rep_before"] += g in rb
            sole[g]["rep_after"] += g in ra
        return q

    t = time.time()
    t_proc = 0.0
    out = {}
    hits_path = os.path.join(base, "hits", "asv_top20_alignment_hits.json")
    with open(hits_path, "rb") as fh:
        hr = HashReader(fh)
        for m, rec0 in ijson.kvitems(hr, "", use_float=True):
            if m == "_meta" or not isinstance(rec0, dict) or m not in want:
                continue
            if m in out:
                raise SystemExit(f"{m} appears twice in {hits_path}")
            tq = time.time()
            out[m] = one(m, rec0)
            t_proc += time.time() - tq
            if len(out) % 2000 == 0:
                log(f"  {len(out)} queries, {t_proc:.0f} s in selection, peak {peak_gb()} GB")
        hits_sha = hr.digest()
    s_stream = time.time() - t
    missing = sorted(want - set(out))
    for m in missing:                                 # no hit record: abstained in both conditions
        out[m] = {"abst_before": True, "abst_after": True, "reps_before": [], "reps_after": [],
                  "tier_before": None, "tier_after": None, "bi_before": None, "bi_after": None,
                  "decision": "missing_record", "domain": None, "dropped_domain": None,
                  "species_bacteria": 0, "species_archaea": 0, "hits_in": 0, "hits_dropped": 0,
                  "hits_other_domain": 0, "hits_unknown_taxid": 0, "rank1_gid": None, "rank1_domain": None,
                  "rank1_dropped": False, "rep_domains_before": [], "rep_domains_after": [],
                  "nbw_before": {}, "nbw_after": {}, "nb_changed": False, "reps_changed": False,
                  "fallback_before": False, "fallback_after": False, "missing_record": True}
    if set(out) != want:
        raise SystemExit(f"output holds {len(out)} queries, {len(want)} wanted: nothing written")
    n = len(want)
    log(f"{n} queries: stream {s_stream:.0f} s, of it {t_proc:.0f} s selection+neighbours "
        f"({1000 * t_proc / max(1, n - len(missing)):.1f} ms/query), peak {peak_gb()} GB")

    meta = {
        "stage": "bench2 stage 1 (filter, selection, neighbours)", "fold": a.fold, "depth": a.depth,
        "limit": a.limit, "md5_file": md5_file_info, "n_queries": n, "n_fold_queries": n_fold_queries, "missing_record": len(missing),
        "missing_stored": c["missing_stored"],
        "control_reps_equal_stored": c["control_reps_equal_stored"],
        "control_abstain_equal_stored": c["control_abstain_equal_stored"],
        "control_tier_equal_stored": c["control_tier_equal_stored"],
        "control_bi_equal_stored": c["control_bi_equal_stored"],
        "control_nb_equal_fvbench": c["control_nb_equal_fvbench"],
        "nb_before_differs_from_fvbench_unchanged": nb_fvb_diff,
        "changed_hits": c["changed_hits"], "changed_reps": c["changed_reps"], "changed_nb": c["changed_nb"],
        "changed_tier": c["changed_tier"], "changed_bi": c["changed_bi"], "changed_any": c["changed_any"],
        "newly_abstained": c["newly_abstained"], "newly_answered": c["newly_answered"],
        "unchanged_hits_but_changed": c["unchanged_hits_but_changed"],
        "species_dedup_collisions_before": c["species_dedup_collisions_before"],
        "species_dedup_collisions_after": c["species_dedup_collisions_after"],
        "species_dedup_queries_after": c["species_dedup_queries_after"],
        "abstained_before": c["abstained_before"], "abstained_after": c["abstained_after"],
        "fallback_before": c["fallback_before"], "fallback_after": c["fallback_after"],
        "rank1_by_domain": dict(sorted(r1_drop.items())), "rank1_check_disagree": c["rank1_check_disagree"],
        "records_rank_resorted": c["records_rank_resorted"],
        "best_identity_ne_rank1_identity": c["best_identity_ne_rank1_identity"],
        "empty_fv1_genomes": {g: dict(v) for g, v in sole.items()},
        "examples": ex,
        "domain_filter": DF.report(),
        "domain_map": {"path": DOMAIN_MAP, "sha256": sha256_file(DOMAIN_MAP), "n_taxids": len(dmap)},
        "code": {"worktree": D.WT, "worktree_head": head, "commit": COMMIT, "commit_full": want_commit,
                 "blobs": blobs, "pfunc_estimator_equals_live_tree": pe_live_equal,
                 "pfunc_estimator_live": {"path": live_pe, "blob_sha1": live_pe_sha1},   # stage 2 asserts its E.PE file
                 "modules": {k: getattr(sys.modules[k], "__file__", None) for k in
                             ("select_references", "pfunc_estimator", "pfunc_strings") if k in sys.modules},
                 "script": os.path.abspath(__file__), "script_sha256": sha256_file(os.path.abspath(__file__)),
                 "parser": f"ijson {ijson.__version__} {ijson.backend}, use_float=True"},
        "knobs": knobs,
        "neighbours": "pfunc_estimator.neighbours_from_hits(rec, reps, dedup='species', reps_first=False)",
        "inputs": {"hits": {"path": hits_path, "sha256": hits_sha},
                   "predictions": {"path": pred_path, "sha256": pred_sha},
                   "pgfam_subset": {"path": pg_path, "sha256": pg_sha, "genomes": len(pgs)},
                   "cells": {"path": cells_path, "sha256": sha256_file(cells_path)}},
        "seconds": {"predictions": round(s_pred, 1), "pgfam": round(s_pg, 1), "stream": round(s_stream, 1),
                    "selection": round(t_proc, 1), "total": round(time.time() - t0, 1)},
        "ms_per_query": round(1000 * t_proc / max(1, n - len(missing)), 2),
        "peak_gb": peak_gb(), "host": socket.gethostname(),
        "finished": time.strftime("%Y-%m-%d %H:%M:%S %Z"),
    }
    queries = {m: out[m] for m in md5s}
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.{os.getpid()}.tmp"
    with gzip.open(tmp, "wb", compresslevel=6) as fh:
        fh.write(orjson.dumps({"meta": meta, "queries": queries}))
    os.replace(tmp, path)
    mpath = path.replace(".json.gz", "_meta.json")
    with open(mpath + ".tmp", "wb") as fh:
        fh.write(orjson.dumps(meta, option=orjson.OPT_INDENT_2))
    os.replace(mpath + ".tmp", mpath)
    short = {k: v for k, v in meta.items() if not isinstance(v, (dict, list))}
    log(json.dumps(short))
    log(f"wrote {path}")


if __name__ == "__main__":
    main()
