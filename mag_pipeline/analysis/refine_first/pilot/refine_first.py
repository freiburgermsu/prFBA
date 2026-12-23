#!/usr/bin/env python
"""Refine-first pilot: refine every serious candidate bin before DAS Tool / GUNC choose, and compare with production.

usage: refine_first.py <stage> --sample S [--threads 8] [--jobs 2]
  prep   folders, caches, DAS Tool inputs, R0 = production's kept MAGs (checked against production's own tables)
  self   check: the refinement loop as called here, on production's own DAS Tool bins, must give production's final MAGs
  F0     second-round bins -> GUNC filter -> DAS Tool, no refinement (F0_pre); the picks refined afterwards (F0)
  F1     serious second-round bins + serious production bins without the kept MAGs' contigs -> refine -> select; kept MAGs frozen
  R1     every serious production bin -> refine -> select; nothing frozen
         F1n and R1n are their controls: the same candidates and the same selection without refinement, to tell what refinement adds
         from what dropping the failing bins before the choice adds (scores from the runs' iteration 0, nothing is run again)
  R2     R1, then the serious second-round bins without R1's kept contigs -> refine -> select, added
  eval   all arms against R0 -> eval/*.tsv, eval/summary.json
  all    the stages above in this order (finished work is reused)
  collect            (no --sample) the per-sample tables of every finished sample into OUT/collected/

Serious: CheckM2 completeness >= 50 and contamination < 50 before refinement (scored as production scores), raw bin >= 250 kb.
Refine: production's loop (rule combined, delta_matches 0.2, noown_median_slack 0.05, at most 5 rounds) from the pinned snapshot.
One run per binner set: GUNC's per-contig evidence is looked up by contig name over the whole run, so bins of one run must not
share a contig. Second-round runs also hold the MAGs already kept, as context for the competitor evidence. The library's name is passed as is (the CLI's `init --input` would turn it into a path and drop the coverage evidence).
Select: refined bins that fail the keep rule (completeness >= 50, contamination < 10, GUNC pass) are dropped, then either
  das  DAS Tool 1.1.7, score 0.5, each binner's refined set one input;
  cg   CheckM2 + GUNC pick: best completeness - 5 x contamination first, at most 10% of a bin already taken, shared contigs trimmed.
Trimmed bins are scored again and must pass the keep rule."""
import argparse, concurrent.futures as cf, fcntl, glob, os, shutil, subprocess, sys, time
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rf_common import *

INIT = "import json,sys; from mag_pipeline import runs as R; a=json.load(open(sys.argv[1])); R.init_run(a['run_dir'], a['inputs'])"
PARAMS = {"delta_matches": 0.2, "noown_median_slack": 0.05}


# ------------------------------------------------------------------------------------------------- prep
def overlay():
    """OUT/cache: links to the pipeline's genome and reference stores; new downloads land here, not in production's cache."""
    src = [f"{HOME}/Documents/prFBA/mag_pipeline/cache", "/mnt/hot/prfba_taxfold_runs/explore_ab/predas/cache"]
    for d in ("genomes", "ref_contigs"):
        os.makedirs(f"{CACHE}/{d}", exist_ok=True); have = set(os.listdir(f"{CACHE}/{d}"))
        for r in src:
            for f in os.listdir(f"{r}/{d}") if os.path.isdir(f"{r}/{d}") else []:
                if f in have or ".tmp." in f or ".lnk." in f: continue
                try: os.symlink(os.path.realpath(f"{r}/{d}/{f}"), f"{CACHE}/{d}/{f}")
                except FileExistsError: pass
                have.add(f)


def prep(x, a):
    for d in ("logs", "das", "score/checkm2", "score/gunc", "in", "run", "arm", "eval"): os.makedirs(f"{x.O}/{d}", exist_ok=True)
    for t in ("checkm2", "gunc"): tool_env(x.s, t)
    f, g, lk = f"{x.P}/gunc/dmnd_cache.tsv", f"{x.O}/score/gunc/dmnd_cache.tsv", f"{x.P}/gunc/dmnd_cache.lock"      # GUNC hits only (rf_common: Scores)
    if os.path.exists(f) and not os.path.exists(g):
        with open(lk if os.path.exists(lk) else f) as fh: fcntl.flock(fh, fcntl.LOCK_SH); shutil.copy(f, g + ".part"); os.replace(g + ".part", g)
    for e in ("", ".archaea.scg", ".bacteria.scg"):
        if not os.path.exists(f"{x.O}/das/prot.faa{e}"): shutil.copy(f"{x.P}/das/prot.faa{e}", f"{x.O}/das/prot.faa{e}")
    overlay()
    p = x.prod(); m = pd.read_csv(f"{x.run}/final/membership.tsv", sep="\t"); seen = {}
    for k, r in p.items():
        assert set(m.original_contig[m.mag == k]) == r["contigs"], f"{k}: final/bins and membership.tsv differ"
        assert keep_rule(r["comp"], r["cont"], r["gunc"]) == r["keep"], f"{k}: keep rule differs from keep_final"
        assert (r["keep"] and r["comp"] >= 90 and r["cont"] < 5) == r["hq"], f"{k}: high-quality rule differs from hq_final"
        assert r["contigs"] <= set(x.fa), f"{k}: contigs missing from sets/A.fa"
        for c in r["contigs"]: assert seen.setdefault(c, k) == k, f"{c} in two MAGs"
    save_arm(x, "R0", {k: dict(r, source="production", bin=k) for k, r in p.items() if r["keep"]})
    info = dict(sample=x.s, data=x.P, production_run=x.run, mags=len(p), kept=sum(r["keep"] for r in p.values()), kept_from_start=sum(r["keep"] and r["keep0"] for r in p.values()), kept_by_refinement=sum(r["keep"] and not r["keep0"] for r in p.values()), prepared=time.strftime("%F %T %Z"))
    jwrite(f"{x.O}/prep.json", info); log("prep", info)


# ------------------------------------------------------------------------------------------------- refinement
def codes(run):
    """{file: sha256} recorded by run.json and refine_state.json (must agree)."""
    a, b = (jread(f"{run}/{f}")["code"]["files"] for f in ("run.json", "refine_state.json"))
    a, b = ({k: v["sha256"] for k, v in z.items()} for z in (a, b)); assert a == b, f"{run}: run.json and refine_state.json record different code"; return a


def check_code(x, run):
    """The run used production's code and settings: all hashed files, the two pinned hashes, and the loop settings."""
    c, st = codes(run), jread(f"{run}/refine_state.json"); pst = jread(f"{x.run}/refine_state.json")
    p = {k: v["sha256"] for k, v in pst["code"]["files"].items()}
    assert c == p, f"{run}: code differs from production's in {[k for k in set(c) | set(p) if c.get(k) != p.get(k)]}"
    for f, h in CODE.items(): assert c[f].startswith(h), f"{run}: {f} is {c[f][:12]}, not {h}"
    assert st["settings"] == pst["settings"], f"{run}: settings {st['settings']} differ from production's {pst['settings']}"
    assert jread(f"{run}/run.json")["inputs"]["own_library"] == jread(f"{x.run}/run.json")["inputs"]["own_library"]
    ev = pd.read_csv(f"{run}/iter0/audit/contig_evidence.tsv", sep="\t", usecols=["length", "cov_own"])
    assert ev.cov_own[ev.length >= 1000].notna().mean() > 0.99, f"{run}: coverage evidence missing"


def refine_run(x, name, bins, a, seqs=None, context=None):
    """Production's loop on {bin: contigs} -> OUT/<S>/run/<name>. A finished run of exactly the same bins (names and contigs) is reused.
    context: MAGs already kept, added to the run as ctx.<n> so that their references are among the competitors, as in a production run; never
    counted. Returns {bin: refined record}."""
    if not bins: return {}
    asked = bins; bins = {**bins, **{f"ctx.{i:03d}": c for i, (_, c) in enumerate(sorted((context or {}).items()), 1)}}
    cs = [c for b in bins.values() for c in b]; assert len(cs) == len(set(cs)), f"{name}: bins of one run share contigs"
    key = hashlib.sha1("\n".join(f"{b}\t{bhash(c)}" for b, c in sorted(bins.items())).encode()).hexdigest(); rd = f"{x.O}/run/{name}"
    for f in sorted(glob.glob(f"{x.O}/run/*/pilot.json")):
        j = jread(f)
        if j["key"] == key and j.get("done"):
            if os.path.dirname(f) != rd: log(x.s, name, "same input as", os.path.basename(os.path.dirname(f)), "- reused")
            return refined(x, os.path.dirname(f), asked)
    if os.path.exists(f"{rd}/pilot.json") and jread(f"{rd}/pilot.json")["key"] != key: log(x.s, name, "input changed: starting over"); shutil.rmtree(rd); shutil.rmtree(f"{x.O}/in/{name}", ignore_errors=True)
    env = dict(os.environ, MAGP_CACHE=CACHE, MAGP_CHECKM2_ENV=tool_env(x.s, "checkm2"), MAGP_GUNC_ENV=tool_env(x.s, "gunc"), MAGP_GENE_SEQS_STORE="", GIT_OPTIONAL_LOCKS="0", PYTHONDONTWRITEBYTECODE="1",
               MAGP_GTDB_SKANI_DB=f"{HOME}/Documents/prFBA/skani_db/skani_gtdb_r226-v0.3")
    lg = f"{x.O}/logs/refine_{name}.log"
    if not (os.path.exists(f"{rd}/run.json") and os.path.exists(f"{rd}/pilot.json")):
        shutil.rmtree(f"{x.O}/in/{name}", ignore_errors=True); shutil.rmtree(rd, ignore_errors=True)
        for b, c in bins.items(): write_fa(f"{x.O}/in/{name}/{b}.fa", (seqs or {}).get(b) or x.seqs(c))
        pi = jread(f"{x.run}/run.json")["inputs"]
        jwrite(f"{x.O}/in/{name}.json", dict(run_dir=rd, inputs=dict(sample=x.s, bins_src=f"{x.O}/in/{name}", **{k: pi[k] for k in ("assembly", "depth_dir", "depth_table", "own_library")})))
        if timed(x.s, "init", name, [PY, "-c", INIT, f"{x.O}/in/{name}.json"], env=env, cwd=SNAP, logf=lg, heavy=False): raise RuntimeError(f"{x.s} {name}: init failed, see {lg}")
    jwrite(f"{rd}/pilot.json", dict(key=key, bins=len(asked), context=len(bins) - len(asked), done=False))
    cmd = [PY, "-m", "mag_pipeline", "refine", "--run-dir", rd, "--rule", "combined", "--threads", str(a.threads)] + [z for k, v in PARAMS.items() for z in ("--param", f"{k}={v}")]
    rc = timed(x.s, "refine", f"{name}:{len(asked)}+{len(bins) - len(asked)}", cmd, env=env, cwd=SNAP, logf=lg, threads=a.threads)
    if rc or not os.path.exists(f"{rd}/final/refine_summary.tsv"): raise RuntimeError(f"{x.s} {name}: refinement failed ({rc}), see {lg}")
    check_code(x, rd); jwrite(f"{rd}/pilot.json", dict(key=key, bins=len(asked), context=len(bins) - len(asked), done=True, finished=time.strftime("%F %T %Z")))
    trim_run(rd); return refined(x, rd, asked)


def trim_run(rd):
    """Drop the bulky tool outputs nothing here reads again (protein files, gene calls, DIAMOND tables, staged QC copies)."""
    for k in glob.glob(f"{rd}/iter*/qc"):
        for d in ("checkm2/out/protein_files", "checkm2/out/diamond_output", "gunc/gene_calls", "gunc/diamond_output", "input"): shutil.rmtree(f"{k}/{d}", ignore_errors=True)


def refined(x, rd, bins):
    """{bin: record} of a finished run: contigs and scores before and after, status, whether it had a reference."""
    rs = pd.read_csv(f"{rd}/final/refine_summary.tsv", sep="\t", dtype={"ref_0": str}).set_index("mag"); acc, qc, out = jread(f"{rd}/refine_state.json")["accepted"], {}, {}
    assert {f"{x.s}__{b}" for b in bins} == {m for m in rs.index if "__ctx." not in m}, f"{rd}: other bins than asked"
    for b in bins:
        m = f"{x.s}__{b}"; r = rs.loc[m]
        for k in (0, acc[m]):
            if k not in qc: qc[k] = pd.read_csv(f"{rd}/iter{k}/qc/qc.tsv", sep="\t").set_index("mag")
        q0, q = qc[0].loc[m], qc[acc[m]].loc[m]; cs = frozenset(l[1:].split()[0].split("|", 1)[1] for l in open(f"{rd}/final/bins/{m}.fa") if l[0] == ">")
        assert cs <= bins[b], f"{m}: refined bin has contigs the input lacks"
        g0, g = flag(q0.gunc_pass), flag(q.gunc_pass)
        out[b] = dict(contigs=cs, contigs0=bins[b], css0=q0.gunc_css, comp=float(q.checkm2_completeness), cont=float(q.checkm2_contamination), gunc=g, css=q.gunc_css, comp0=float(q0.checkm2_completeness), cont0=float(q0.checkm2_contamination), gunc0=g0,
                      keep0=keep_rule(q0.checkm2_completeness, q0.checkm2_contamination, g0), keep=keep_rule(q.checkm2_completeness, q.checkm2_contamination, g), status=r.status, has_ref=isinstance(r.ref_0, str) and r.ref_0 != "",
                      rounds=int(r.iterations), bp0=x.bp(bins[b]), bp=x.bp(cs), n_removed=int(r.n_removed), run=os.path.basename(rd))
        assert out[b]["keep"] == (flag(r.keep_final) is True), f"{m}: keep rule differs from keep_final"
    return out


def refine_sets(x, arm, sets, a, base=None):
    """One run per set, a.jobs at a time. Returns {set: {bin: record}} and writes arm/<arm>/candidates.tsv."""
    sets = {k: v for k, v in sets.items() if v}; ctx = {} if a.no_context else {b: r["contigs"] for b, r in (base or {}).items()}
    with cf.ThreadPoolExecutor(a.jobs) as ex:
        fu = {k: ex.submit(refine_run, x, f"{arm}.{k}", v, a, context=ctx) for k, v in sorted(sets.items(), key=lambda z: -len(z[1]))}
        out = {k: fu[k].result() for k in sets}
    rows = [dict(sample=x.s, arm=arm, set=k, bin=b, hash0=bhash(sets[k][b]), hash=bhash(r["contigs"]), **{c: v for c, v in r.items() if not c.startswith("contigs")}) for k, d in out.items() for b, r in d.items()]
    t = table(f"{x.O}/arm/{arm}/candidates.tsv", rows)
    if len(t): log(x.s, arm, "refined", len(t), "| pass before", int(t.keep0.sum()), "after", int(t.keep.sum()), "| fail to pass", int((~t.keep0 & t.keep).sum()), "pass to fail", int((t.keep0 & ~t.keep).sum()), "| no reference", int((~t.has_ref).sum()))
    return out


def serious(x, sets, a, minus=frozenset()):
    """{set: {bin: contigs}} -> the serious ones, after taking out the contigs in `minus`, by CheckM2 with production's settings. Bins the
    re-binning test scored far from serious (completeness < 40 or contamination >= 60) are not scored again."""
    cand = {(k, b): c - minus for k, d in sets.items() for b, c in d.items()}; cand = {k: c for k, c in cand.items() if c and x.bp(c) >= RAW_MIN_BP}
    pr = {k: x.prior.get(bhash(c)) for k, c in cand.items()}; near = {k: c for k, c in cand.items() if pr[k] is None or (pr[k][0] >= 40 and pr[k][1] < 60)}
    sc = x.score({f"{k}|{b}": c for (k, b), c in near.items()}, a.threads * a.jobs, gunc=False, tag="score_candidates"); out = {k: {} for k in sets}; ser = lambda v: v[0] >= 50 and v[1] < 50
    for (k, b), c in near.items():
        if ser(sc[f"{k}|{b}"]): out[k][b] = c
    was = {k for k, v in pr.items() if v and ser(v)}; now = {(k, b) for k, d in out.items() for b in d if pr[k, b]}
    log(x.s, "serious candidates", {k: len(v) for k, v in out.items()}, "of", len(cand), "bins >= 250 kb; against the re-binning test's scores", len(now - was), "more and", len(was - now), "fewer"); return out


# ------------------------------------------------------------------------------------------------- selection
def das(x, name, sets):
    """DAS Tool 1.1.7 with production's flags and protein + single-copy-gene calls -> {bin: contigs}."""
    sets = {k: v for k, v in sets.items() if v}; o = f"{x.O}/arm/{name}"; shutil.rmtree(o, ignore_errors=True); os.makedirs(o)
    if not sets: return {}
    for k, v in sets.items(): write_c2b(f"{o}/in/{k}.tsv", v)
    cmd = ["DAS_Tool", "-i", ",".join(f"{o}/in/{k}.tsv" for k in sets), "-l", ",".join(sets), "-c", f"{x.P}/sets/A.fa", "-o", f"{o}/{x.s}", "-p", f"{x.O}/das/prot.faa", "--resume", "--search_engine", "diamond",
           "--score_threshold", "0.5", "--duplicate_penalty", "0.6", "--megabin_penalty", "0.5", "--write_bin_evals", "-t", "2"]
    rc = timed(x.s, "das", name, cmd, env=dict(os.environ, PATH=f"{DAS_ENV}:{os.environ['PATH']}"), logf=f"{o}/dastool.stdout", threads=2, heavy=False)
    if rc and "No bins with bin-score" in open(f"{o}/dastool.stdout").read(): return {}
    if rc or not os.path.exists(f"{o}/{x.s}_DASTool_contig2bin.tsv"): raise RuntimeError(f"{x.s} {name}: DAS Tool failed ({rc}), see {o}/dastool.stdout")
    return c2b(f"{o}/{x.s}_DASTool_contig2bin.tsv")


def cg(x, name, cand):
    """CheckM2 + GUNC pick (rebin_multi/scripts/cg_select.py's rule) over passing refined bins {(set, bin): record} -> {bin: contigs}."""
    o = f"{x.O}/arm/{name}"; shutil.rmtree(o, ignore_errors=True); taken, out, rows = set(), {}, []
    for (k, b), r in sorted(cand.items(), key=lambda z: (-(z[1]["comp"] - 5 * z[1]["cont"]), -z[1]["bp"], f"{z[0][0]}|{z[0][1]}")):
        ov = x.bp(r["contigs"] & taken) / r["bp"]; ok = ov <= 0.10
        if ok: out[b if not ov else f"{b}_sub"] = r["contigs"] - taken; taken |= r["contigs"]
        rows.append(dict(set=k, bin=b, comp=r["comp"], cont=r["cont"], Q=round(r["comp"] - 5 * r["cont"], 3), bp=r["bp"], overlap=round(ov, 4), accepted=ok))
    table(f"{o}/selection.tsv", rows, ["set", "bin", "comp", "cont", "Q", "bp", "overlap", "accepted"]); return out


def finish(x, arm, picks, known, a, source, frozen=None):
    """Score the picks (an untrimmed refined bin keeps its run's scores), apply the keep rule, add the frozen MAGs, save the arm."""
    new = {b: c for b, c in picks.items() if bhash(c) not in known}; sc = x.score(new, a.threads, tag=f"score_picks:{arm}"); out, rows = dict(frozen or {}), []
    for b, c in picks.items():
        v = known.get(bhash(c)) or sc[b]; k = keep_rule(v[0], v[1], v[2]); rows.append(dict(sample=x.s, arm=arm, bin=b, hash=bhash(c), n_contigs=len(c), bp=x.bp(c), comp=v[0], cont=v[1], gunc=v[2], css=v[3], trimmed=b in new, keep=k))
        if k: assert b not in out; out[b] = dict(contigs=c, comp=v[0], cont=v[1], gunc=v[2], css=v[3], source=source, bin=b)
    table(f"{x.O}/arm/{arm}/picks.tsv", rows, ["sample", "arm", "bin", "hash", "n_contigs", "bp", "comp", "cont", "gunc", "css", "trimmed", "keep"]); save_arm(x, arm, out)
    log(x.s, arm, "picked", len(picks), "trimmed", len(new), "pass", sum(r["keep"] for r in rows), "| kept genomes with frozen/earlier", len(out)); return out


def select(x, arm, ref, a, source, base=None, kinds=("das", "cg")):
    """Failures dropped, then DAS Tool and/or the direct pick. base: {kind: {bin: record}} already kept (frozen or first round)."""
    ok = {(k, b): r for k, d in ref.items() for b, r in d.items() if r["keep"]}; known = {bhash(r["contigs"]): (r["comp"], r["cont"], r["gunc"], r["css"]) for r in ok.values()}; res = {}
    for kind in kinds:
        n = f"{arm}_{kind}"
        p = das(x, n, {k: {b: r["contigs"] for (s, b), r in ok.items() if s == k} for k in ref}) if kind == "das" else cg(x, n, ok)
        res[kind] = finish(x, n, p, known, a, source, (base or {}).get(kind))
    return res


def unrefined(ref):
    """The same candidates as they were before refinement (scores of the run's iteration 0), for the control arms."""
    return {k: {b: dict(contigs=r["contigs0"], comp=r["comp0"], cont=r["cont0"], gunc=r["gunc0"], css=r["css0"], bp=r["bp0"], keep=r["keep0"]) for b, r in d.items()} for k, d in ref.items()}


def save_arm(x, arm, kept):
    seen = {}
    for b, r in kept.items():
        for c in r["contigs"]: assert seen.setdefault(c, b) == b, f"{arm}: {c} in {seen[c]} and {b}"
        assert keep_rule(r["comp"], r["cont"], r["gunc"])
    jwrite(f"{x.O}/arm/{arm}/kept.json", {b: dict({k: r[k] for k in ("comp", "cont", "gunc", "css", "source")}, css=None if r["css"] != r["css"] else float(r["css"]), contigs=sorted(r["contigs"])) for b, r in kept.items()})


def load_arm(x, arm):
    p = f"{x.O}/arm/{arm}/kept.json"
    return {b: dict(r, contigs=frozenset(r["contigs"]), css=float("nan") if r["css"] is None else r["css"]) for b, r in jread(p).items()} if os.path.exists(p) else None


# ------------------------------------------------------------------------------------------------- arms
def self_check(x, a):
    """Production's own DAS Tool bins through this harness: final contigs, status and keep must equal production's."""
    run, p = x.run, x.prod(); bins, seqs = {}, {}
    for m in p:
        q = read_fa(f"{run}/iter0/bins/{m}.fa"); b = m.split("__", 1)[1]; seqs[b] = [(k.split("|", 1)[1], v) for k, v in q.items()]; bins[b] = frozenset(k for k, _ in seqs[b])
    r = refine_run(x, "self", bins, a, seqs); rows = []
    for b, v in r.items():
        q = p[f"{x.s}__{b}"]; rows.append(dict(sample=x.s, bin=b, contigs_equal=v["contigs"] == q["contigs"], bp_production=x.bp(q["contigs"]), bp_here=v["bp"], bp_differing=x.bp(v["contigs"] ^ q["contigs"]), comp_production=q["comp"], comp_here=v["comp"], cont_production=q["cont"], cont_here=v["cont"],
                                              keep_production=q["keep"], keep_here=v["keep"], status_production=q["status"], status_here=v["status"]))
    t = table(f"{x.O}/eval/self_check.tsv", rows); m = dict(sample=x.s, mags=len(t), contigs_equal=int(t.contigs_equal.sum()), keep_equal=int((t.keep_production == t.keep_here).sum()), status_equal=int((t.status_production == t.status_here).sum()), bp_differing=int(t.bp_differing.sum()),
                                                        max_d_comp=float((t.comp_here - t.comp_production).abs().max()), max_d_cont=float((t.cont_here - t.cont_production).abs().max()))
    jwrite(f"{x.O}/eval/self_check.json", m); log("self", m)


def F0(x, a):
    """As tested before: the GUNC filter uses the re-binning test's scores. The picks are scored like production's bins, in their refinement run (iteration 0)."""
    raw = {k: x.sets(k) for k in Q_SETS}; fails = lambda v: v is not None and v[0] >= 50 and v[2] is False
    big = [bhash(c) for d in raw.values() for c in d.values() if x.bp(c) >= RAW_MIN_BP]; assert all(h in x.prior and (x.prior[h][0] < 50 or h in x.prior_gunc) for h in big), "F0: raw second-round bins without CheckM2 or GUNC scores"
    p = das(x, "F0_das", {k: {b: c for b, c in d.items() if x.bp(c) < RAW_MIN_BP or not fails(x.prior[bhash(c)])} for k, d in raw.items()})
    old = c2b(f"{x.P}/das/Q_s1_GD/{x.s}_DASTool_contig2bin.tsv")
    if old: assert old == p, "F0: DAS Tool picks differ from the re-binning test's Q_s1_GD"; log(x.s, "F0 picks equal the re-binning test's Q_s1_GD:", len(p))
    base = load_arm(x, "R0"); r = refine_sets(x, "F0", {"picks": p}, a, base); r = r.get("picks", {})
    finish(x, "F0_pre", p, {bhash(v["contigs0"]): (v["comp0"], v["cont0"], v["gunc0"], v["css0"]) for v in r.values()}, a, "second round", base)
    finish(x, "F0", {b: v["contigs"] for b, v in r.items()}, {bhash(v["contigs"]): (v["comp"], v["cont"], v["gunc"], v["css"]) for v in r.values()}, a, "second round", base)


def F1(x, a):
    base = load_arm(x, "R0"); kept = frozenset(c for r in base.values() for c in r["contigs"]); q = {k: x.sets(k) for k in Q_SETS}
    assert not any(c & kept for d in q.values() for c in d.values()), "second-round bins hold contigs of kept MAGs"
    cand = serious(x, {**q, **{k: x.sets(k) for k in PROD_SETS}}, a, kept)
    ref = refine_sets(x, "F1", cand, a, base); fz = {"das": base, "cg": base}
    select(x, "F1", ref, a, "second round", fz); select(x, "F1n", unrefined(ref), a, "second round", fz)


def R1(x, a):
    ref = refine_sets(x, "R1", serious(x, {k: x.sets(k) for k in PROD_SETS}, a), a)
    select(x, "R1", ref, a, "first round"); select(x, "R1n", unrefined(ref), a, "first round")


def R2(x, a):
    for kind in ("das", "cg"):
        base = load_arm(x, f"R1_{kind}"); kept = frozenset(c for r in base.values() for c in r["contigs"]); arm = f"R2{kind[0]}"
        ref = refine_sets(x, arm, serious(x, {k: x.sets(k) for k in Q_SETS}, a, kept), a, base); r = select(x, arm, ref, a, "second round", {kind: base}, (kind,)); save_arm(x, f"R2_{kind}", r[kind])


# ------------------------------------------------------------------------------------------------- main
STAGES = {"prep": prep, "self": self_check, "F0": F0, "F1": F1, "R1": R1, "R2": R2}
DONE = {"prep": "prep.json", "self": "eval/self_check.json", "F0": "arm/F0/kept.json", "F1": "arm/F1n_cg/kept.json", "R1": "arm/R1n_cg/kept.json", "R2": "arm/R2_cg/kept.json"}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=[*STAGES, "eval", "all", "collect"]); p.add_argument("--sample"); p.add_argument("--threads", type=int, default=8); p.add_argument("--jobs", type=int, default=2, help="refinement runs at a time, each with --threads")
    p.add_argument("--no-context", action="store_true", help="leave the MAGs already kept out of the second-round refinement runs")
    a = p.parse_args()
    if a.stage == "collect":
        import rf_eval; return rf_eval.collect()
    x = Sample(a.sample)
    for s in ([*STAGES, "eval"] if a.stage == "all" else [a.stage]):
        if a.stage == "all" and s != "eval" and os.path.exists(f"{x.O}/{DONE[s]}"): log(x.s, s, "done before"); continue
        t = time.time(); log(x.s, "stage", s)
        if s == "eval":
            import rf_eval; rf_eval.evaluate(x, a)
        else: STAGES[s](x, a)
        log(x.s, "stage", s, f"finished in {time.time() - t:.0f}s")
    if a.stage == "all": log(x.s, "ALL DONE")


if __name__ == "__main__": main()
