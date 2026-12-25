#!/usr/bin/env python
"""Arm F1 with the DAS Tool pick for one sample: the pilot's refine_first.py stages prep, self, F1 and eval, then the bulky intermediates go.

usage: rf39_stage.py SAMPLE [--threads 4] [--jobs 2] [--only-scores]
       rf39_stage.py SAMPLE --check       a finished pilot sample through the same code (R/check), to compare with its stored result (rf39_compare.py)

The pilot's functions are called as they are. Differences from the pilot run of the ten samples:
  - No separate scoring of the raw bins (score_lane_fresh.sh: CheckM2 and GUNC at DIAMOND block size 0.5). The stage never took a result from it: its
    CheckM2 scores only pre-screened candidates (bins far from serious were not scored again) and its GUNC table served arm F0, which is not run.
    Here the new stage `scores` runs CheckM2 at block size 2.0 on every bin >= 250 kb, then GUNC once (0.5, as in the pilot) on the serious candidates
    and production's DAS Tool bins together. That fills the hit cache the refinement runs read: without it each of the seven runs would search
    GUNC's whole database again. The verdicts used are the ones of the refinement runs, as in the pilot.
  - Only arm F1_das: no F0, R1, R2, no direct CheckM2 + GUNC pick, no unrefined controls.
  - self runs as one refinement with threads x jobs threads instead of threads.
  - A heavy step waits for room by rf39_lib.gate instead of by the 1-minute load.
The self check against production, the assertion that code and settings equal production's, and the frozen-MAG checks of eval stay.
R/STOP ends the unit before its next heavy step (exit 75); finished stages and refinement runs are reused."""
import argparse, glob, json, os, re, shutil, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rf39_lib as L
a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
a.add_argument("sample"); a.add_argument("--threads", type=int, default=4); a.add_argument("--jobs", type=int, default=2); a.add_argument("--check", action="store_true"); a.add_argument("--only-scores", action="store_true", help="end after the scores stage, the only one that keeps 8 threads busy")
a = a.parse_args(); a.no_context = False; S = a.sample
OUT = f"{L.R}/check/out" if a.check else L.OUT
os.environ["RF_OUT"] = OUT                                # read by rf_common at import
sys.path.insert(0, L.PILOT_CODE)
import rf_common as C
import refine_first as F
import rf_eval as E
C.gate = L.gate                                           # timed() looks it up in rf_common
assert C.BLOCK == {"checkm2": "2.0", "gunc": "0.5"} and C.OUT == OUT


def check_data():
    """R/check/data/<S>: links to the pilot's inputs of the sample (contigs, six bin sets, DAS Tool files), without its old scores."""
    src = C.data_root(S); d = f"{L.R}/check/data/{S}"; os.makedirs(d, exist_ok=True)
    for x in ("sets", "c2b", "das"):
        if not os.path.lexists(f"{d}/{x}"): os.symlink(f"{src}/{x}", f"{d}/{x}")
    C.ROOTS[:] = [os.path.dirname(d)]


def candidates(x, a):
    """The serious candidates of refine_first.F1: second-round and production bins without the kept MAGs' contigs."""
    base = F.load_arm(x, "R0"); kept = frozenset(c for r in base.values() for c in r["contigs"]); q = {k: x.sets(k) for k in C.Q_SETS}
    assert not any(c & kept for d in q.values() for c in d.values()), "second-round bins hold contigs of kept MAGs"
    return base, F.serious(x, {**q, **{k: x.sets(k) for k in C.PROD_SETS}}, a, kept)


def scores(x, a):
    """CheckM2 on the candidates, GUNC's hit cache for the serious ones and for production's bins as DAS Tool gave them."""
    _, cand = candidates(x, a); n = sum(len(d) for d in cand.values()); bins = [c for d in cand.values() for c in d.values()]
    for m in x.prod(): bins.append(frozenset(l[1:].split()[0].split("|", 1)[1] for l in open(f"{x.run}/iter0/bins/{m}.fa") if l[0] == ">"))
    todo = {h: c for h, c in ((C.bhash(c), c) for c in bins) if h not in x.gunc_done}
    if todo: x._run_tool("gunc", todo, a.threads * a.jobs, "score_candidates"); x._load_scores()
    C.jwrite(f"{x.O}/score/filled.json", dict(serious=n, gunc_bins=len(todo), written=L.now())); return f"{n} serious candidates, GUNC on {len(todo)} bins"


def F1_das(x, a):
    """refine_first.F1 without the direct pick and without the unrefined controls."""
    base, cand = candidates(x, a); ref = F.refine_sets(x, "F1", cand, a, base)
    F.select(x, "F1", ref, a, "second round", {"das": base}, kinds=("das",))


def self_note():
    m = C.jread(f"{x.O}/eval/self_check.json"); n = m["mags"]
    return m["keep_equal"] == n, f"contigs equal {m['contigs_equal']}/{n}, keep equal {m['keep_equal']}/{n}, status equal {m['status_equal']}/{n}, {m['bp_differing']} bp differ"


def not_fetched(x, runs):
    """BV-BRC genomes a refinement run could not get (its loop then goes on without them, so an outage would change the result unseen)."""
    return sorted({m for f in glob.glob(f"{x.O}/logs/refine_{runs}.log") for m in re.findall(r"\] (?:genome|contigs) (\S+): (?:not in the cache|\w+: )", open(f, errors="replace").read())})


def clean(x):
    """Drop the intermediates once the evaluation is written. Kept: contigs, bin sets, DAS Tool proteins, all tables, the refined candidates, per-round
    scores (qc.tsv), per-contig evidence (audit/), score stores with their hit caches, the evaluated genomes. The refined candidates are then read back
    and must give the contig sets in arm/F1/candidates.tsv."""
    assert os.path.exists(f"{x.O}/eval/summary.json") and x.O.startswith(L.R + "/"); O, P = x.O, x.P; b0 = L.disk_free_gb(); rm = [f"{O}/in", f"{O}/das"]
    for r in glob.glob(f"{O}/run/*"):
        assert C.jread(f"{r}/pilot.json")["done"], r
        for i in glob.glob(f"{r}/iter*"): rm += [f"{i}/{d}" for d in ("synth", "skani", "bins", "rejected", "membership.tsv", "hits_mapped.json")] + [d for d in glob.glob(f"{i}/qc/*") if os.path.isdir(d)]
        rm += glob.glob(f"{r}/final/bins/*__ctx.*.fa")                                    # copies of the frozen MAGs, in the run as context only
    rm += [d for d in glob.glob(f"{O}/score/*/batch_*/*") if os.path.isdir(d)]            # left by an interrupted scoring
    if not a.check:
        L.guard(S); assert P == f"{L.M}/{S}", P
        rm += [f"{P}/{d}" for d in ("poplar_copy", "sets/Q.fa", "mb/Q.depth.txt", "mx/Q", "cc/Q.split.fa", "cc/Q.cov.tsv")]
    for p in rm: shutil.rmtree(p) if os.path.isdir(p) and not os.path.islink(p) else os.path.exists(p) and os.remove(p)
    t = C.pd.read_csv(f"{O}/arm/F1/candidates.tsv", sep="\t") if os.path.getsize(f"{O}/arm/F1/candidates.tsv") > 5 else C.pd.DataFrame()
    for r in t.itertuples(): assert C.bhash([l[1:].split()[0].split("|", 1)[1] for l in open(f"{O}/run/{r.run}/final/bins/{S}__{r.bin}.fa") if l[0] == ">"]) == r.hash, f"{r.run} {r.bin}: refined contigs differ after cleaning"
    C.log(S, f"cleaned: {L.disk_free_gb() - b0:.1f} GB more free; {len(t)} refined candidates read back")
    open(f"{O}/CLEANED", "w").write(L.now() + "\n")


def adopt_cache():
    """Links to the reference genomes the pilot downloaded (read-only), so that they are not fetched again."""
    for d in ("genomes", "ref_contigs"):
        os.makedirs(f"{C.CACHE}/{d}", exist_ok=True)
        for f in os.listdir(f"{L.PILOT}/cache/{d}"):
            p = f"{L.PILOT}/cache/{d}/{f}"
            if ".tmp." not in f and ".lnk." not in f and not os.path.islink(p) and not os.path.lexists(f"{C.CACHE}/{d}/{f}"):
                try: os.symlink(p, f"{C.CACHE}/{d}/{f}")
                except FileExistsError: pass


mark = (lambda *z: None) if a.check else (lambda *z: L.status(S, *z))
if a.check: assert S in L.TEN, "--check takes a finished pilot sample"; check_data()
else: L.guard(S)
x = C.Sample(S); assert a.check or x.P == f"{L.M}/{S}"; assert not x.prior; adopt_cache()
if not os.path.exists(f"{x.O}/prep.json"): F.prep(x, a)
DONE = {"scores": "score/filled.json", "self": "eval/self_check.json", "F1": "arm/F1_das/kept.json", "eval": "eval/summary.json", "clean": "CLEANED"}
for s in DONE:
    if os.path.exists(f"{x.O}/{DONE[s]}"):
        if not a.only_scores: C.log(S, s, "done before")
        continue
    if a.only_scores and s != "scores": sys.exit(0)
    if not a.check and os.path.exists(f"{L.R}/STOP"): C.log(S, "stop file: ends before", s); mark(s, "stopped"); sys.exit(75)
    t = time.time(); C.log(S, "stage", s); mark(s, "running"); note = ""
    try:
        if s == "scores": note = scores(x, a)
        elif s == "self":
            b = argparse.Namespace(**{**vars(a), "threads": a.threads * a.jobs, "jobs": 1}); F.self_check(x, b); ok, note = self_note(); g = not_fetched(x, "self"); note = ("" if ok else "CHECK: keep decisions differ from production; ") + (f"CHECK: {len(g)} reference genomes could not be fetched; " if g else "") + note
        elif s == "F1":
            F1_das(x, a); n = len(F.load_arm(x, "R0")); k = len(F.load_arm(x, "F1_das")); g = not_fetched(x, "F1.*"); note = (f"CHECK: {len(g)} reference genomes could not be fetched ({' '.join(g[:5])}); " if g else "") + f"kept {n} -> {k} (+{k - n})"
        elif s == "eval":
            E.evaluate(x, a); r = C.jread(f"{x.O}/eval/summary.json")["arms"]["F1_das"]; note = f"kept {r['kept']}, new {r['genomes_new']}, rescued {r['genomes_rescued']}, lost {r['lost']}, unchanged {r['unchanged']}"
        else: clean(x)
    except L.Stopped: C.log(S, "stop file: ends in", s); mark(s, "stopped"); sys.exit(75)
    except BaseException as e: mark(s, "failed", f"{type(e).__name__}: {e}"[:300]); raise
    m = (time.time() - t) / 60; C.log(S, "stage", s, f"finished in {m * 60:.0f}s", note); mark(s, "done", f"{m:.1f} min; {note}".rstrip("; "))
C.log(S, "ALL DONE")
