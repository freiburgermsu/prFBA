#!/usr/bin/env python
"""Stage 2 of the species-count domain-filter test (bench2/PREDECLARE.md): fv_bench's EC comparison
(~/prfba_funcvote/fv_bench/ec.py run) over ALL groups (pilot + rest) for one condition.

  python -B stage2_ec.py --cond without|with --depth 100|200 --sel-root DIR --out DIR [--workers 8]
                         [--limit-md5s FILE] [--overwrite]

Both conditions are recomputed fresh with the same code at the same depth (PREDECLARE, "Conditions"). Each
takes its inputs from stage 1's per-query record, side 'before' (without) or 'after' (with):
  reps        reps_{side} (the PGFam arm's F2 reads them)
  abstention  abst_{side} (a newly abstained query gives no answered cell; a newly answered one adds its cells)
  neighbours  nb_{side} where nb_changed; otherwise stage 1's unfiltered list where it differs from fv_bench's
              (meta nb_before_differs_from_fvbench_unchanged, expected empty); otherwise fv_bench's own list
              (common.fold_neighbours: the stored record and the stored reps), which stage 1 found equal to its
              unfiltered list (control_nb_equal_fvbench). Outside nb_changed both conditions use the same list.
The stored benchmark (pred.exact_tie reps, the stored abstention) and fv_bench's lists are controls only. Every
disagreement with stage 1's 'before' is counted in checks: it means the recomputed 'without' does not reproduce
the stored benchmark (reported, not fatal: PREDECLARE "Mismatches are reported"; the scorer's controls gate
keeps the default unchanged then). It cannot enter the paired difference, because both conditions take stage 1's
inputs.

Nothing of ec.py or common.py is copied. ec.run is called as it is, with three patches made here:
  C.fold_neighbours  the original function (fv_bench's lists, for the controls), then the inputs above
  EC.pd.read_csv     the scored-cell table with this condition's abstention, restricted to --limit-md5s
  C.Data             loads the union of the genomes either condition or the stored benchmark needs (reps,
                     neighbours, answered truth genomes), so both conditions build the same content tables
                     (ec.tables takes min(raw_of[k]) over the loaded genomes)
and one guard: the function store may not index or fetch anything (FunctionStore.ensure refuses before
it would write the shared index or go to the network).

The record cut to DEPTH hits is a no-op for fv_bench's neighbour lists: neighbours_from_hits reads only
top20[:HITS_USED] (= 100 <= DEPTH) for stage 0, and with reps_first=False the reps serve only as the
fallback. The stage-1 lists were built on the cut record (stage 1).

Stops without publishing anything: a stage-1 file of another depth or fold; a partial stage-1 file (--limit or
--md5-file) without --limit-md5s; a stage-1 file whose recorded live-tree pfunc_estimator.py differs from the
file ec_run imports here (fv_bench's neighbour code); a scored md5 without a stage-1 record; counted cells !=
answered cells; a fold whose neighbour lists were not built in this condition while another condition answers in
it. The run writes into OUT/.stage2_tmp_PID/ec and moves it to OUT/ec at the end. An OUT/ec that already holds
files is refused unless --overwrite, which first checks that it holds only a stage-2 run of the same condition
and depth.

Outputs (OUT/ec/):  cells_all.parquet  ec.py's per-cell counts of the answered cells (ec.run's own file)
                    meta_all.json      ec.py's meta (controls, store provenance, timings)
                    status.parquet     every in-scope cell: md5, amplicon, group_id, fold, region, domain
                                       (truth), src, in_pilot, rank1_identity, abstained_stored, abstained
                                       (used here), answered, per-query flags, nb_source, reps_used
                    stage2_meta.json   condition, depth, stage-1 files (sha256), checks, inputs used, the
                                       sha256 of the three files above (the scorer verifies them), timings
CPU only (set arithmetic). Run with python -B (no __pycache__ in fv_bench or the consensus folder).
"""
import sys
sys.dont_write_bytecode = True        # first: no __pycache__ in fv_bench, the consensus folder or the live tree

import argparse  # noqa: E402
import gzip  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import os  # noqa: E402
import resource  # noqa: E402
import time  # noqa: E402

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

HOME = os.path.expanduser("~")
BENCH2 = os.path.join(HOME, "prfba_funcvote", "deploy_fv", "validate", "bench2")
FVB = os.path.join(HOME, "prfba_funcvote", "fv_bench")
CONS = os.path.join(HOME, "Documents", "prFBA", "region_validation", "shared_reference", "picrust2_matching_review", "consensus")
CELLS = os.path.join(CONS, "work", "ec", "ec_scored_cells.csv.gz")
OUT_FILES = ("cells_all.parquet", "meta_all.json", "status.parquet", "stage2_meta.json")
HASHED = ("cells_all.parquet", "meta_all.json", "status.parquet")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def blob_sha1(path):
    data = open(path, "rb").read()
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def sel_dir(root, depth):
    """bench2/sel -> bench2/sel/d{DEPTH}; a path that already ends in d{DEPTH} is taken as it is."""
    root = os.path.abspath(root)
    return root if os.path.basename(root) == f"d{depth}" else os.path.join(root, f"d{depth}")


def load_stage1(d, folds, depth, partial):
    """The folds' stage-1 files. Each must be of this depth and fold and, unless partial, a full fold."""
    import orjson
    S, metas, files = {}, {}, {}
    for f in folds:
        p = os.path.join(d, f"f{f}.json.gz")
        if not os.path.exists(p):
            sys.exit(f"stage-1 file {p} is missing")
        raw = open(p, "rb").read()
        files[f] = {"path": p, "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}
        z = orjson.loads(gzip.decompress(raw))
        m = z["meta"]
        if int(m.get("depth", -1)) != depth or int(m.get("fold", -1)) != int(f):
            sys.exit(f"{p} holds depth {m.get('depth')} fold {m.get('fold')}, not depth {depth} fold {f}")
        if not partial and (m.get("limit") or m.get("md5_file") is not None):
            sys.exit(f"{p} is a partial fold (limit {m.get('limit')}, md5_file {m.get('md5_file')}); "
                     "a run without --limit-md5s needs full stage-1 files")
        metas[f], S[f] = m, z["queries"]
    return S, metas, files


def same_nb(a, b):
    return [[str(g), round(float(w), 12)] for g, w in a] == [[str(g), round(float(w), 12)] for g, w in b]


def check_replaceable(final, cond, depth):
    """--overwrite may replace only a stage-2 run of the same condition and depth."""
    other = sorted(set(os.listdir(final)) - set(OUT_FILES))
    if other:
        sys.exit(f"{final} holds files that are not a stage-2 run's ({other[:5]}): not replaced")
    mp = os.path.join(final, "stage2_meta.json")
    if os.path.exists(mp):
        m = json.load(open(mp))
        if m.get("condition") != cond or int(m.get("depth", -1)) != depth:
            sys.exit(f"{final} holds a run of '{m.get('condition')}' d{m.get('depth')}, not '{cond}' d{depth}: not replaced")


def publish(tmp, final, overwrite, cond, depth):
    src = os.path.join(tmp, "ec")
    if os.path.isdir(final) and os.listdir(final):
        if not overwrite:
            sys.exit(f"{final} was filled during this run: results left in {src}")
        check_replaceable(final, cond, depth)
        for n in os.listdir(final):
            os.remove(os.path.join(final, n))
    if os.path.isdir(final):
        os.rmdir(final)
    os.replace(src, final)
    os.rmdir(tmp)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cond", choices=("without", "with"), required=True)
    ap.add_argument("--depth", type=int, choices=(100, 200), required=True)
    ap.add_argument("--sel-root", required=True, help="stage-1 root (…/sel); files are d{DEPTH}/f{FOLD}.json.gz")
    ap.add_argument("--out", required=True, help="output folder under bench2/; the run lands in OUT/ec")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit-md5s", default="", help="file: one md5 per line (smoke)")
    ap.add_argument("--overwrite", action="store_true", help="replace OUT/ec if it holds a run of the same condition and depth")
    a = ap.parse_args()
    t0 = time.time()

    out = os.path.realpath(a.out)
    if not out.startswith(os.path.realpath(BENCH2) + os.sep):
        sys.exit(f"--out must be under {BENCH2}")
    final = os.path.join(out, "ec")
    if os.path.isdir(final) and os.listdir(final):
        if not a.overwrite:
            sys.exit(f"{final} already holds {sorted(os.listdir(final))}: give another --out, or --overwrite "
                     "to replace a run of the same condition and depth")
        check_replaceable(final, a.cond, a.depth)
    tmp = os.path.join(out, f".stage2_tmp_{os.getpid()}")   # created by ec.run itself: an early exit leaves nothing
    if os.path.exists(tmp):
        sys.exit(f"{tmp} exists")
    os.environ["FVBENCH_OUT"] = tmp                       # before fv_bench's common is imported
    sys.path.insert(0, FVB)
    import pandas as pd
    import common as C
    import ec as EC
    assert os.path.dirname(os.path.abspath(C.__file__)) == FVB, C.__file__
    assert os.path.dirname(os.path.abspath(EC.__file__)) == FVB, EC.__file__
    assert os.path.realpath(C.OUT) == tmp and os.path.realpath(EC.D_OUT) == os.path.join(tmp, "ec"), (C.OUT, EC.D_OUT)
    E = C.ec_run()
    assert E.PE.HITS_USED <= a.depth, (E.PE.HITS_USED, a.depth)
    pe_file, pe_sha1 = os.path.realpath(E.PE.__file__), blob_sha1(E.PE.__file__)
    side = "before" if a.cond == "without" else "after"

    # ------------------------------------------------------------ scope, stage 1, per-condition abstention
    cells = pd.read_csv(CELLS, usecols=["amplicon", "md5", "fold", "group_id", "region", "domain", "src", "abstained", "rank1_identity"],
                        dtype={"src": str, "group_id": str, "md5": str})
    assert len(cells) == 63871, len(cells)
    if a.limit_md5s:
        want = {x.strip() for x in open(a.limit_md5s) if x.strip()}
        cells = cells[cells.md5.isin(want)]
        log(f"--limit-md5s: {cells.md5.nunique()} of {len(want)} listed md5s are scored cells' md5s")
    folds = sorted(int(f) for f in cells.fold.unique())
    sd = sel_dir(a.sel_root, a.depth)
    S, s1meta, s1files = load_stage1(sd, folds, a.depth, partial=bool(a.limit_md5s))
    for f, m_ in s1meta.items():                          # fv_bench's neighbour code = the file stage 1 checked
        lp = (m_.get("code") or {}).get("pfunc_estimator_live") or {}
        if lp.get("blob_sha1") != pe_sha1 or os.path.realpath(lp.get("path") or "") != pe_file:
            sys.exit(f"fold {f}: stage 1 recorded the live pfunc_estimator.py as {lp}, ec_run imports {pe_file} "
                     f"(blob {pe_sha1}): rerun stage 1")
    Q = {}
    miss = []
    for f, x in cells.groupby("fold"):
        for m in x.md5.unique():
            q = S[int(f)].get(m)
            if q is None:
                miss.append(m)
            else:
                Q[m] = q
    if miss:
        sys.exit(f"{len(miss)} scored md5s have no stage-1 record, e.g. {miss[:3]}")
    # stage 1's unfiltered list where it differs from fv_bench's and nb_changed is False (= the 'after' list)
    nbdiff = {}
    for f, m_ in s1meta.items():
        for m, nb in (m_.get("nb_before_differs_from_fvbench_unchanged") or {}).items():
            nbdiff[m] = [(str(g), float(w)) for g, w in nb]
    ab_stored = cells.groupby("md5").abstained.first().astype(int).astype(bool).to_dict()
    ab_before = {m: bool(q["abst_before"]) for m, q in Q.items()}
    ab_after = {m: bool(q["abst_after"]) for m, q in Q.items()}
    ab_used = ab_before if a.cond == "without" else ab_after
    answered_any = {m for m in Q if not ab_stored[m] or not ab_before[m] or not ab_after[m]}
    ans_either = {int(f): sorted(set(x.md5.unique()) & answered_any) for f, x in cells.groupby("fold")}
    pilot = set(json.load(open(C.PILOT)))

    chk = {"md5s": len(Q), "cells": int(len(cells)), "folds": folds,
           "abst_before_ne_stored": sum(ab_before[m] != ab_stored[m] for m in Q),
           "reps_before_ne_stored": 0, "nb_before_ne_fvbench": 0, "nb_before_compared": 0,
           "nb_changed_flag_but_equal": 0, "nb_unchanged_ne_fvbench": 0, "examples": []}
    extra = set(cells.loc[cells.md5.isin(answered_any), "src"])
    ovr = {"inputs": f"stage 1 '{side}'", "reps_differ_from_stored": 0, "nb_from_stage1_changed": 0,
           "nb_from_stage1_unfiltered": 0, "nb_from_fvbench": 0, "newly_abstained_md5": 0, "newly_answered_md5": 0}
    for m in Q:
        ovr["newly_abstained_md5"] += int(ab_before[m] is False and ab_after[m] is True)
        ovr["newly_answered_md5"] += int(ab_before[m] is True and ab_after[m] is False)
    per_md5, built = {}, []

    # ------------------------------------------------------------ patch 1: neighbour lists
    orig_fold_neighbours = C.fold_neighbours

    def fold_neighbours(E_, fold, md5s):
        allm = sorted(set(md5s) | set(ans_either.get(int(fold), [])))
        built.append(int(fold))
        base = orig_fold_neighbours(E_, fold, allm)        # fv_bench's own lists, stored reps (common.py:65-77)
        for m in allm:                                     # controls: stage 1's 'before' vs the stored benchmark
            nb_f, reps_s = base[m]
            q = Q[m]
            if [str(r) for r in q["reps_before"]] != reps_s and not ab_stored[m]:
                chk["reps_before_ne_stored"] += 1
                if len(chk["examples"]) < 20:
                    chk["examples"].append({"md5": m, "what": "reps_before != stored", "stored": reps_s, "before": q["reps_before"]})
            if "nb_before" in q:
                chk["nb_before_compared"] += 1
                if not same_nb(q["nb_before"], nb_f):
                    chk["nb_before_ne_fvbench"] += 1
                    if len(chk["examples"]) < 20:
                        chk["examples"].append({"md5": m, "what": "nb_before != fv_bench list", "n_stage1": len(q["nb_before"]), "n_fvbench": len(nb_f)})
                if q.get("nb_changed") and "nb_after" in q and same_nb(q["nb_before"], q["nb_after"]):
                    chk["nb_changed_flag_but_equal"] += 1
            extra.update(g for g, _ in nb_f)
            extra.update(map(str, reps_s))
            extra.update(map(str, q["reps_after"]))
            extra.update(map(str, q["reps_before"]))
            if q.get("nb_changed"):
                extra.update(str(g) for g, _ in q["nb_after"])
                extra.update(str(g) for g, _ in q["nb_before"])
            if m in nbdiff:
                chk["nb_unchanged_ne_fvbench"] += 1
                extra.update(g for g, _ in nbdiff[m])
        res = {}
        for m in md5s:                                     # this condition's inputs: stage 1's side
            nb_f, reps_s = base[m]
            q = Q[m]
            reps = [str(r) for r in q[f"reps_{side}"]]
            ovr["reps_differ_from_stored"] += int(reps != reps_s)
            if q.get("nb_changed"):
                nb, src = [(str(g), float(w)) for g, w in q[f"nb_{side}"]], f"stage1_nb_{side}"
                ovr["nb_from_stage1_changed"] += 1
            elif m in nbdiff:                              # unchanged by the filter, not fv_bench's list: both conditions
                nb, src = nbdiff[m], "stage1_unfiltered"
                ovr["nb_from_stage1_unfiltered"] += 1
            else:                                          # = stage 1's unfiltered list (control_nb_equal_fvbench)
                nb, src = nb_f, "fvbench"
                ovr["nb_from_fvbench"] += 1
            res[m] = (nb, reps)
            per_md5[m] = {"nb_source": src, "reps_used": reps}
        log(f"fold {fold}: {len(md5s)} answered query sequences ({a.cond}, stage 1 '{side}'), {len(allm)} checked against stage 1")
        return res

    C.fold_neighbours = fold_neighbours

    # ------------------------------------------------------------ patch 2: the scored-cell table
    class PdProxy:
        def __getattr__(self, k):
            return getattr(pd, k)

        @staticmethod
        def read_csv(path, *args, **kw):
            d = pd.read_csv(path, *args, **kw)
            if os.path.realpath(path) != os.path.realpath(CELLS):
                return d
            d = d[d.md5.isin(set(Q))].copy()
            d["abstained"] = d.md5.map(ab_used).astype(int)
            return d

    EC.pd = PdProxy()

    # ------------------------------------------------------------ patch 3: same genome set in both conditions
    OrigData = C.Data

    class Data(OrigData):
        def __init__(self, gids, workers=8):
            g = set(map(str, gids))
            chk["genomes_this_condition"] = len(g)
            chk["genomes_loaded_union"] = len(g | extra)
            super().__init__(g | extra, workers)

    C.Data = Data

    # ------------------------------------------------------------ guard: no indexing, no fetching
    FS = C.F.FunctionStore
    orig_ensure = FS.ensure

    def ensure(self, gids, fetch=False, **kw):
        if fetch:
            raise RuntimeError("stage2: fetching is not allowed")
        want = sorted({str(g) for g in gids})
        new = [g for g in want if g not in self._recs]
        jobs, absent = self._scan(new)
        if jobs or absent:
            raise RuntimeError(f"stage2: the store would index {len(jobs)} records / lacks {len(absent)} genomes "
                               f"(e.g. {(jobs or absent)[:3]}); refusing to write the shared index")
        return orig_ensure(self, gids, fetch=False, **kw)

    FS.ensure = ensure

    # ------------------------------------------------------------ run ec.py as it is
    log(f"stage2 {a.cond} d{a.depth}: {len(Q)} query sequences, {len(cells)} in-scope cells, "
        f"{sum(not v for v in ab_used.values())} answered md5s (stage 1 '{side}'); stage 1 from {sd}; writing {tmp}")
    EC.run(argparse.Namespace(groups="all", workers=a.workers, limit=0))
    R = pd.read_parquet(os.path.join(EC.D_OUT, "cells_all.parquet"))

    # ------------------------------------------------------------ status of every in-scope cell
    st = cells.copy()
    st["in_pilot"] = st.group_id.isin(pilot)
    st["abstained_stored"] = st.md5.map(ab_stored).astype(bool)
    st["abstained"] = st.md5.map(ab_used).astype(bool)
    st["answered"] = ~st.abstained
    st["abst_before"] = st.md5.map(ab_before).astype(bool)
    st["abst_after"] = st.md5.map(ab_after).astype(bool)
    st["nb_changed"] = st.md5.map(lambda m: bool(Q[m].get("nb_changed"))).astype(bool)
    st["reps_changed"] = st.md5.map(lambda m: bool(Q[m].get("reps_changed"))).astype(bool)
    st["abst_changed"] = st.abst_before != st.abst_after
    st["nb_source"] = st.md5.map(lambda m: per_md5.get(m, {}).get("nb_source", "abstained"))
    st["reps_used"] = st.md5.map(lambda m: " ".join(per_md5.get(m, {}).get("reps_used", [])))
    st["condition"], st["depth"] = a.cond, a.depth
    st = st.sort_values("amplicon").reset_index(drop=True)
    st.to_parquet(os.path.join(EC.D_OUT, "status.parquet"))
    got, exp = set(R.amplicon), set(st.amplicon[st.answered])
    chk["answered_cells_status"] = len(exp)
    chk["answered_cells_counted"] = len(got)
    chk["answered_cells_equal"] = got == exp
    need_f = sorted(f for f, v in ans_either.items() if v)
    chk["folds_built"] = sorted(built)
    chk["folds_built_equal"] = sorted(built) == need_f
    meta = {"condition": a.cond, "depth": a.depth, "inputs": f"stage 1 '{side}' (reps, abstention, neighbour lists)",
            "sel_dir": sd, "stage1_files": s1files,
            "stage1_meta_controls": {f: {k: v for k, v in m.items() if not isinstance(v, (dict, list))} for f, m in s1meta.items()},
            "limit_md5s": a.limit_md5s or None, "checks": chk, "overrides": ovr, "workers": a.workers,
            "fv_bench": FVB, "cells_file": CELLS, "hits_used": E.PE.HITS_USED,
            "pfunc_estimator": {"path": pe_file, "blob_sha1": pe_sha1},
            "outputs_sha256": {n: sha256_file(os.path.join(EC.D_OUT, n)) for n in HASHED},
            "out": final, "seconds": round(time.time() - t0),
            "peak_gb_parent": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576, 2),
            "peak_gb_children": round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1048576, 2),
            "finished": time.strftime("%F %T %Z")}
    C.dump(meta, os.path.join(EC.D_OUT, "stage2_meta.json"))
    log(f"checks {json.dumps({k: v for k, v in chk.items() if k != 'examples'})}")
    log(f"inputs {ovr}; {meta['seconds']} s, peak {meta['peak_gb_parent']} GB")
    fatal = [x for x, ok in (("counted cells != answered status cells", chk["answered_cells_equal"]),
                             (f"neighbour lists built for folds {chk['folds_built']}, needed {need_f}", chk["folds_built_equal"])) if not ok]
    if fatal:
        sys.exit(f"stage2: {'; '.join(fatal)}: nothing published, results left in {EC.D_OUT}")
    publish(tmp, final, a.overwrite, a.cond, a.depth)
    log(f"wrote {final}")
    bad = chk["abst_before_ne_stored"] + chk["reps_before_ne_stored"] + chk["nb_before_ne_fvbench"] + chk["nb_unchanged_ne_fvbench"]
    if bad:
        log(f"WARNING: {bad} disagreements between stage 1's 'before' and the stored benchmark / fv_bench's lists: the "
            f"recomputed 'without' does not reproduce the stored benchmark there (both conditions use stage 1's inputs, so the "
            f"pair is not affected; the scorer's controls gate keeps the default unchanged at depth 100)")


if __name__ == "__main__":
    main()
