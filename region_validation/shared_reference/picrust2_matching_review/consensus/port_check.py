#!/usr/bin/env python
"""Faithful-port check of the production consensus vote (vote_plan.md section 2.7).

Runs the PRODUCTION code of this tree -- select_references.select_representatives (the audit
build_for_asv holds), consensus_vote (vote_neighbours, keep_filter, vote, carriers,
choose_donors, vote_content, vote_function_weights, fn_digest) and
build_synthetic_genomes.ContentContext.apply -- on the benchmark HARNESS inputs, with every
fetch off and the stored PGFam sets, and compares the results with the benchmark's stored
outputs (the oracles):

  gem     W/flux_gem/hoods.pkl (400 records): neighbour ids, order and w (1e-12), q (1e-12),
          voted families, carrier lists, n_raw, the excluded weight share, the fallback flag.
          W/flux_gem/genomes_digests.tsv (200 genomes x fl/v4): cons_digest, n_cons_functions,
          n_cons_pgfam, n_f2, n_global (= no donor), donor_rank (W/flux_gem/genomes/<gid>.json)
          and the harness's weight map 'cons' (with the plan's F2 weights: k/n, or the arm's
          E3 weights_file), through vote_content and through ContentContext.apply.
  ec      W/ec/ec_cells.csv.gz, answered cells: tp_CV, np_CV, tp_fam_CV, np_fam_CV, n_nbrs,
          n_nbrs_raw, excl_w, id1, route (abstained cells take the forced route, which is not
          production: not compared).
  stageo  W/stage_o/population_vote.json: the 360 EC sets.
  trees   W/trees/hoods_f{0..4}.pkl (trees_confirm.py prep): the 'cv' neighbour list of every key
          that has one (neighbours_from_hits(reps_first=False) + the keep filter, the same object
          as the vote's kept list): ids, order and w (1e-12), path B too; duplicate keys of one
          md5 (bac and arc) must agree. Negative control: the reps_first=True list (the E3 list)
          is compared with the same oracle and must differ somewhere. The 'pilot' lists (the
          pilot's tree-tip builder) have no production counterpart and are not compared.
  d6      records with no usable neighbour (real ones: the GEM record 3351349.3__FullLength16S;
          0 answered EC records): vote_content and ContentContext.apply raise NoUsableNeighbour
          on the real rep dicts, apply leaves the genome untouched, and build_for_asv run end to
          end (fetch off, private scratch dir) gives the union genome byte for byte, with
          content {'applied': False, 'reason': 'no usable neighbour ...'}.

Check groups (the JSON 'groups' key): 'content' (neighbours, keep filter, q, membership,
carriers, donors, F2, function sets, D6: the port), 'inputs' (the re-run selector against the
harness reps: abstention parity and reps equality; they compare inputs, not the port) and
'pricing_dependent' (checks that read probability values: the initial-p maps and the
probabilities ContentContext.apply writes; at n = 1 both the old rule "1.0" and the initial p
are evaluated, so the result says which rule the code under test follows).

Inputs the harness took as given are fed as given: the plan's arm reps (GEM) and the fold's
exact_tie reps (predictions.json) replace the audit's 'selected' list (with reps_first=False
they enter the neighbour list only through the no-survivor fallback, PE:157-163); the
re-run selector's own abstention and reps are reported next to them. Each record is also
run through the benchmark's own call, PE.neighbours_from_hits(rec, reps, 'species',
reps_first=False) (path B), so a difference can be placed: A != oracle and B == oracle ->
the decisions path; both differ -> the inputs drifted.

Everything is read-only outside --out: the PGFam sets and big oracles are read from the live
tree's consensus/work (or the .gz copies committed here), genome dicts through
consensus_vote.atomic_cache_loader(fetch=False) on the live genome cache, fold hits and
predictions streamed with ijson. CPU only (set arithmetic; no GPU path).

Interpreter: ~/Documents/py_venv/bin/python. Run under nice -n 10.
  python port_check.py gem [--limit N] [--scratch DIR]
  python port_check.py ec --workers 5 [--every N] [--limit N]     (includes stage O and trees)
Every run records the sha256 of the code under test at import and at exit (code_state).
"""
from __future__ import annotations

import argparse
import ast
import copy
import csv
import gzip
import hashlib
import json
import math
import os
import pickle
import resource
import subprocess
import sys
import tempfile
import time
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
LIVE = os.path.expanduser("~/Documents/prFBA")
REL = os.path.relpath(HERE, ROOT)        # region_validation/shared_reference/picrust2_matching_review/consensus
sys.path.insert(0, ROOT)

import numpy as np                      # noqa: E402
import consensus_vote as CV             # noqa: E402
import pfunc_estimator as P             # noqa: E402
import select_references as S           # noqa: E402
import build_synthetic_genomes as BSG   # noqa: E402

MODS = (CV, P, S, BSG)


def assert_tree():
    for m in MODS:
        f = os.path.realpath(m.__file__)
        assert f.startswith(os.path.realpath(ROOT) + os.sep), f"{m.__name__} imported from {f}, not {ROOT}"


assert_tree()


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


CODE_FILES = [os.path.realpath(m.__file__) for m in MODS] + [
    os.path.join(ROOT, "build_synthetic_genomes_parallel.py"), os.path.realpath(__file__)]


# The definitions the content/neighbour checks exercise. Their AST (docstrings stripped, no line
# numbers) is hashed so a result can be carried to a later version of the files: same fingerprint
# -> same content code, whatever changed elsewhere (e.g. pricing). 'hook' (the builder's
# ContentContext / build_for_asv) also holds the pricing branch, so it is reported apart.
FINGERPRINT = {
    "consensus_vote.py": ("content", ["K", "TAU", "HITS_USED", "DEDUP", "REPS_FIRST", "THR", "TOPC", "vote_neighbours",
                                      "required_genomes", "_get", "keep_filter", "vote", "carriers", "fam_fns",
                                      "f2_functions", "choose_donors", "vote_function_weights", "fn_digest",
                                      "_new_feature", "rewrite_features", "first_occurrences", "vote_items",
                                      "atomic_cache_loader", "NoUsableNeighbour", "vote_content"]),
    "pfunc_estimator.py": ("content", ["K", "TAU", "HITS_USED", "COV_MIN", "SWED_MAX", "FAMILY_FLOOR",
                                       "species_key", "_weights", "_assemble", "neighbours_from_decisions",
                                       "stage0_hits", "neighbours_from_hits", "PGFamStore"]),
    "build_synthetic_genomes.py": ("hook", ["ContentContext", "build_for_asv", "build_genome",
                                            "load_source_genome", "function_prevalence", "annotate_and_summarize"]),
}


def _strip_docstrings(node):
    for n in ast.walk(node):
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and n.body and \
                isinstance(n.body[0], ast.Expr) and isinstance(getattr(n.body[0], "value", None), ast.Constant) \
                and isinstance(n.body[0].value.value, str):
            n.body = n.body[1:] or [ast.Pass()]
    return node


def fingerprint_source(src, names):
    """{name: sha256[:16] of ast.dump of its top-level definition (docstrings stripped)}."""
    tree = ast.parse(src)
    defs = {}
    for n in tree.body:
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            defs[n.name] = n
        elif isinstance(n, (ast.Assign, ast.AnnAssign)):
            for t in (n.targets if isinstance(n, ast.Assign) else [n.target]):
                if isinstance(t, ast.Name):
                    defs[t.id] = n
    out = {}
    for nm in names:
        n = defs.get(nm)
        out[nm] = (hashlib.sha256(ast.dump(_strip_docstrings(copy.deepcopy(n))).encode()).hexdigest()[:16]
                   if n is not None else "MISSING")
    return out


def fingerprints(sources):
    """{'content': {file: {name: h}}, 'hook': {...}, 'content_all': h, 'hook_all': h} from
    {relpath: source text}."""
    res = {"content": {}, "hook": {}}
    for f, (grp, names) in FINGERPRINT.items():
        if f in sources:
            res[grp][f] = fingerprint_source(sources[f], names)
    for grp in ("content", "hook"):
        res[f"{grp}_all"] = hashlib.sha256(json.dumps(res[grp], sort_keys=True).encode()).hexdigest()[:16]
    return res


def code_state():
    """sha256 of the code under test (the imported modules, the parallel builder, this script),
    the content/hook fingerprints of the same bytes, and the worktree's git HEAD / status of
    those files (read-only git calls)."""
    raw = {os.path.relpath(p, ROOT): open(p, "rb").read() for p in CODE_FILES if os.path.exists(p)}
    st = {"files": {f: hashlib.sha256(b).hexdigest() for f, b in raw.items()},
          "fingerprint": fingerprints({f: b.decode() for f, b in raw.items()}),
          "time": time.strftime("%Y-%m-%d %H:%M:%S %Z")}
    try:
        st["git_head"] = subprocess.run(["git", "-C", ROOT, "rev-parse", "HEAD"], capture_output=True,
                                        text=True, timeout=60).stdout.strip()
        st["git_status"] = subprocess.run(["git", "-C", ROOT, "status", "--porcelain", "--"] +
                                          [os.path.relpath(p, ROOT) for p in CODE_FILES],
                                          capture_output=True, text=True, timeout=60).stdout.splitlines()
    except Exception as exc:  # noqa: BLE001
        st["git_error"] = repr(exc)
    return st


CODE0 = code_state()        # right after import: the bytes this process runs


def _no_fetch(gid, builder):
    raise RuntimeError(f"port_check: fetching is off (genome {gid})")


BSG.fetch_source_genome = _no_fetch   # fetch off: build_genome / the donor walk read the cache only

WT_W = os.path.join(HERE, "work")                       # committed benchmark outputs (this tree)
FM_W = os.path.join(LIVE, REL, "work")                  # FM originals of the big files (read-only)
PLAN = os.path.join(ROOT, "gem_flux_validation", "data", "main", "plan.json")
GENOME_CACHE = os.path.join(LIVE, "bvbrc_cache", "kbase_genome_cache")   # flux_gem.GENOME_CACHE
FOLD_D = os.path.join(LIVE, "region_validation", "shared_reference", "data")   # pilot_local_hsp.D
TREES_D = os.path.join(FM_W, "trees")                   # trees_confirm.py OUT (hoods_f*.pkl: FM only)
GROUPS = {"inputs": ("selector.", "ec.selector_"),
          "pricing_dependent": ("weights.", "apply.p_", "apply.error")}


def group_of(name):
    for g, pre in GROUPS.items():
        if name.startswith(pre):
            return g
    return "content"
REG = {"fl": ("FullLength16S", "s16_fl_excl"), "v4": ("V4", "s16_v4_excl")}
WTOL = 1e-12
NEAR_HALF = 1e-9


def first_existing(*paths):
    for p in paths:
        if p and os.path.exists(p):
            return p
    raise FileNotFoundError(paths)


FMAPS = first_existing(os.path.join(ROOT, "region_validation_d100", "picrust2_comparison", "data", "function_maps.json"),
                       os.path.join(LIVE, "region_validation_d100", "picrust2_comparison", "data", "function_maps.json"))


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


def rss_mb():
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)


def load_pickle(name):
    """FM original (uncompressed) if present, else the .gz committed in this tree."""
    p = os.path.join(FM_W, name)
    if os.path.exists(p):
        with open(p, "rb") as fh:
            return pickle.load(fh), p
    p = os.path.join(WT_W, name + ".gz")
    with gzip.open(p, "rb") as fh:
        return pickle.load(fh), p


class LazyStore(P.PGFamStore):
    """A production PGFamStore whose sets come from the benchmark's pgfam_sets.pkl ({gid: int32
    vocab indices}) on first get(): {gid: frozenset of interned PGFam strings}, as the run's
    store holds them. Bounded: cleared when `cap` genomes are held (memory). No fetch."""

    def __init__(self, vocab, arrs, cap=6000):
        super().__init__()
        self._vocab, self._arrs, self._cap = vocab, arrs, cap

    def get(self, gid):
        g = str(gid)
        s = self._sets.get(g)
        if s is None:
            a = self._arrs.get(g)
            if a is None:
                return None
            if len(self._sets) >= self._cap:
                self._sets.clear()
            v = self._vocab
            self.add(g, [v[int(i)] for i in a])
            s = self._sets[g]
        return s

    def __contains__(self, gid):
        return str(gid) in self._arrs


class Check:
    """n compared, n equal, the first differences."""

    def __init__(self, name, keep=8):
        self.name, self.n, self.eq, self.diffs, self.keep, self.notes = name, 0, 0, [], keep, Counter()

    def add(self, ok, case=None):
        self.n += 1
        if ok:
            self.eq += 1
        elif len(self.diffs) < self.keep:
            self.diffs.append(case)
        return ok

    def out(self):
        d = {"n": self.n, "n_equal": self.eq, "n_differ": self.n - self.eq, "first_differences": self.diffs}
        if self.notes:
            d["notes"] = dict(self.notes)
        return d


def audit_with_reps(rec, reps):
    """The production audit (select_representatives, default knobs = the fold/d100 knobs for
    stage 0) and the same audit with 'selected' = the harness reps (the harness input)."""
    audit = S.select_representatives(rec)
    sel = [str(s["genome_id"]) for s in audit.get("selected") or []]
    a2 = dict(audit)
    a2["selected"] = [{"genome_id": str(g)} for g in reps]
    return audit, a2, sel


def id1_of(audit, info):
    """id1 of the vote's weights: the best stage-0 identity among the first 100 decisions (the
    w = 1 neighbour); nan on the fallback route (as ec_run.py records it)."""
    if info.get("fallback_reps"):
        return float("nan")
    decs = sorted(audit.get("decisions") or [], key=lambda d: d.get("rank") if d.get("rank") is not None else 0)
    best = None
    for d in decs[:CV.HITS_USED]:
        cov, ag, x = d.get("coverage"), d.get("edlib_agreement"), d.get("identity")
        if cov is None or x is None or cov < P.COV_MIN or (ag is not None and ag > P.SWED_MAX):
            continue
        if x < P.FAMILY_FLOOR or d.get("stage") == "identity_floor":
            continue
        best = x if best is None else max(best, x)
    return float("nan") if best is None else float(best)


def nb_cmp(got, want):
    """(same ids and order, max |dw|)."""
    ids = [str(g) for g, _ in got] == [str(g) for g, _ in want]
    if not ids:
        return False, None
    dw = max((abs(float(a) - float(b)) for (_, a), (_, b) in zip(got, want)), default=0.0)
    return dw <= WTOL, dw


# =========================================================================== GEM harness
def function_set(gd):       # gem_flux_validation/scripts/gf_core.function_set
    return {fn for ft in gd.get("features", []) for fn in (ft.get("functions") or []) if fn}


def shipped_weights(arm, reps, fsets):
    """gem_flux_validation/scripts/run_models.arm_weights (k/n, or the arm's E3 weights_file)."""
    c = Counter()
    for g in reps:
        c.update(fsets[g])
    w = {f: v / len(reps) for f, v in c.items()}
    if arm.get("weights") == "e3" and arm.get("weights_file"):
        q = json.load(open(first_existing(os.path.join(os.path.dirname(PLAN), arm["weights_file"]),
                                          os.path.join(LIVE, os.path.relpath(os.path.dirname(PLAN), ROOT),
                                                       arm["weights_file"]))))
        for fn, v in q.items():
            if fn in w:
                w[fn] = float(v)
    return w


def _strip(d, key):
    return {k: v for k, v in d.items() if k != key}


def d6_build_end_to_end(asv, av, store, scratch):
    """build_for_asv on a real no-usable-neighbour record, twice in private scratch dirs (cwd ==
    the run dir, as the builders run it): content=None (the union build) and content=vote
    (ContentContext, kn pricing, fetch off, pfunc=None). D6: the vote build is the union build,
    byte for byte, and records content {'applied': False, 'reason': 'no usable neighbour ...'}."""
    out = {}
    cwd = os.getcwd()
    for tag, content in (("union", None),
                         ("vote", BSG.ContentContext("vote", store=store, fetched=frozenset(),
                                                     fetch_donors=False, pricing="kn"))):
        d = os.path.join(scratch, f"{asv}_{tag}")
        for sub in ("genome_objects", "taxonomies", "provenance", "ASVset_taxonomies"):   # as BSG main
            os.makedirs(os.path.join(d, sub), exist_ok=True)
        os.chdir(d)
        try:
            entry = BSG.build_for_asv(asv, av, genome_cache_dir=GENOME_CACHE, builder="fast",
                                      pfunc=None, digests=None, content=content)
        finally:
            os.chdir(cwd)
        files = {}
        for rel in (f"{asv}.json", os.path.join("genome_objects", f"{asv}.json"),
                    os.path.join("provenance", f"{asv}.json")):
            fp = os.path.join(d, rel)
            files[rel] = (sha256_file(fp), json.load(open(fp))) if os.path.exists(fp) else (None, None)
        out[tag] = {"dir": d, "entry": entry, "files": files}
    return out


def stage_gem(a):
    t0 = time.time()
    plan = json.load(open(PLAN))["organisms"]
    recs = json.load(open(os.path.join(WT_W, "gemflux_records.json")))
    ps, pkl_path = load_pickle("pgfam_sets.pkl")
    vocab, arrs = ps["vocab"], ps["sets"]
    hd, hoods_path = load_pickle(os.path.join("flux_gem", "hoods.pkl"))
    hoods = hd["hoods"]
    dig = {(r["genome"], r["arm"]): r for r in
           csv.DictReader(open(os.path.join(WT_W, "flux_gem", "genomes_digests.tsv")), delimiter="\t")}
    gdir = os.path.join(FM_W, "flux_gem", "genomes")
    store = LazyStore(vocab, arrs, cap=8000)
    load = CV.atomic_cache_loader(GENOME_CACHE, "fast", False, BSG.load_source_genome,
                                  BSG.fetch_source_genome)
    scratch = a.scratch or tempfile.mkdtemp(prefix="port_check_d6_")
    os.makedirs(scratch, exist_ok=True)
    log(f"gem: inputs loaded ({len(recs)} records, {len(hoods)} hoods, {len(dig)} digest rows; "
        f"{pkl_path}; {hoods_path}) in {time.time() - t0:.0f}s, rss {rss_mb()} MB; d6 scratch {scratch}")
    C = {k: Check(k) for k in (
        "hoods.keys", "hoods.nbrs", "hoods.nbrs_pathB_vs_oracle", "hoods.pathA_eq_pathB", "hoods.q_keys",
        "hoods.q_values", "hoods.voted", "hoods.carriers", "hoods.n_raw", "hoods.excluded_weight_share",
        "hoods.fallback_flag", "hoods.empty_raises_NoUsableNeighbour", "d6.oracle_hood_empty",
        "d6.apply_raises_genome_untouched", "d6.build_vote_genome_bytes_eq_union",
        "d6.build_genome_objects_bytes_eq_union", "d6.build_entry_eq_union_plus_content",
        "d6.build_provenance_eq_union_plus_content", "d6.build_content_not_applied_reason",
        "d6.empty_vote_records", "selector.abstains",
        "selector.reps_equal_plan", "digest.cons_digest", "digest.n_cons_functions", "digest.n_cons_pgfam",
        "digest.n_f2", "digest.n_global", "digest.donor_rank", "weights.cons_map_with_plan_f2",
        "weights.production_initial_p_vs_harness", "apply.function_set_digest", "apply.n_features",
        "apply.diag_matches_vote_content", "apply.p_n_ge_2_initial", "apply.p_n1_all_1.0",
        "apply.p_n1_initial", "apply.error")}
    near_half = []
    d6_records = []
    qmax = 0.0
    keys = sorted(recs)
    if a.limit:
        keys = keys[:a.limit]
    if a.keys:
        keys = [k for k in a.keys.split(",") if k]
    assert set(recs) == set(hoods), "record and hood keys differ"
    C["hoods.keys"].add(True)
    n_rec = 0
    for i, key in enumerate(keys):
        n_rec += 1
        gid, rname = key.split("__")
        reg = {v[0]: k for k, v in REG.items()}[rname]
        arm = REG[reg][1]
        o = plan[gid]
        a_ = o["arms"][arm]
        reps = [str(g) for g in a_["reps"]]
        rec = dict(recs[key])
        if isinstance(rec.get("asv_len"), str):
            rec["asv_len"] = int(float(rec["asv_len"]))
        h = hoods[key]
        audit, av, sel = audit_with_reps(rec, reps)
        C["selector.abstains"].add(bool(sel), {"key": key, "plan_reps": reps})
        C["selector.reps_equal_plan"].add(sel == reps, {"key": key, "selector": sel, "plan": reps,
                                                        "gene_data": (audit.get("provenance") or {}).get("gene_data")
                                                        if isinstance(audit.get("provenance"), dict) else None})
        # ---- neighbours (path A: production; path B: the benchmark's own call)
        info = {}
        nb = CV.vote_neighbours(av, info=info)
        nbB = P.neighbours_from_hits(rec, reps=reps, dedup="species", reps_first=False)
        C["hoods.pathA_eq_pathB"].add(nb == [(str(g), w) for g, w in nbB] or nb_cmp(nb, nbB)[0],
                                      {"key": key, "nA": len(nb), "nB": len(nbB)})
        kept, kd = CV.keep_filter(nb, store)
        keptB, _ = CV.keep_filter(nbB, store)
        ok, dw = nb_cmp(kept, h["nbrs"])
        C["hoods.nbrs"].add(ok, {"key": key, "n_got": len(kept), "n_want": len(h["nbrs"]), "max_dw": dw,
                                 "first_got": kept[:3], "first_want": list(h["nbrs"][:3])})
        C["hoods.nbrs_pathB_vs_oracle"].add(nb_cmp(keptB, h["nbrs"])[0], {"key": key})
        C["hoods.fallback_flag"].add(bool(info.get("fallback_reps")) == bool(h.get("id_fallback")),
                                     {"key": key, "got": info.get("fallback_reps"), "want": h.get("id_fallback")})
        if "n_raw" in h:
            C["hoods.n_raw"].add(kd["n_raw"] == h["n_raw"], {"key": key, "got": kd["n_raw"], "want": h["n_raw"]})
            d = abs(kd["excluded_weight_share"] - h["w_nopgfam_share"])
            C["hoods.excluded_weight_share"].add(d <= WTOL, {"key": key, "got": kd["excluded_weight_share"],
                                                            "want": h["w_nopgfam_share"]})
        q, voted = CV.vote(kept, store)
        want_q = {vocab[int(f)]: float(x) for f, x in h["q"].items()}
        C["hoods.q_keys"].add(set(q) == set(want_q), {"key": key, "only_got": sorted(set(q) - set(want_q))[:5],
                                                     "only_want": sorted(set(want_q) - set(q))[:5]})
        common = set(q) & set(want_q)
        dq = max((abs(q[p] - want_q[p]) for p in common), default=0.0)
        qmax = max(qmax, dq)
        C["hoods.q_values"].add(dq <= WTOL, {"key": key, "max_dq": dq})
        for p in common:
            if abs(want_q[p] - 0.5) < NEAR_HALF or abs(q[p] - 0.5) < NEAR_HALF:
                near_half.append((key, p, q[p], want_q[p], q[p] >= CV.THR, want_q[p] >= CV.THR))
        want_voted = sorted(vocab[int(f)] for f in h["carriers"])
        C["hoods.voted"].add(voted == want_voted, {"key": key, "only_got": sorted(set(voted) - set(want_voted))[:5],
                                                   "only_want": sorted(set(want_voted) - set(voted))[:5]})
        cs = CV.carriers(kept, store, voted)
        want_cs = {vocab[int(f)]: [str(g) for g in lst] for f, lst in h["carriers"].items()}
        bad = [p for p in set(cs) | set(want_cs) if cs.get(p) != want_cs.get(p)]
        C["hoods.carriers"].add(not bad, {"key": key, "n_bad": len(bad),
                                          "first": [(p, cs.get(p), want_cs.get(p)) for p in sorted(bad)[:2]]})
        # ---- genome level (vote_content: the production function set; ContentContext.apply: the hook)
        row = dig[(gid, reg)]
        rep_dicts = [load(g) for g in reps]
        assert all(d is not None for d in rep_dicts), (key, "rep not cached")
        if not kept:
            # D6 on a REAL record: the real rep dicts and the real (no-fetch) loader
            asv = key.replace(".", "_")
            try:
                CV.vote_content(av, rep_dicts, store, load)
                raised, why = False, None
            except CV.NoUsableNeighbour as exc:
                raised, why = True, str(exc)
            C["hoods.empty_raises_NoUsableNeighbour"].add(raised, {"key": key, "reason": why})
            C["d6.oracle_hood_empty"].add(not h["nbrs"], {"key": key, "n_oracle": len(h["nbrs"])})
            sentinel = {"features": [{"id": "sentinel_1", "functions": ["sentinel"], "probability": 0.5}],
                        "cdss": [], "scientific_name": "sentinel"}
            before = json.dumps(sentinel, sort_keys=True)
            ctx = BSG.ContentContext("vote", store=store, fetched=frozenset(), fetch_donors=False, pricing="kn")
            try:
                ctx.apply(asv, sentinel, av, rep_dicts, reps, genome_cache_dir=GENOME_CACHE, builder="fast",
                          pfunc=None)
                araised = False
            except CV.NoUsableNeighbour:
                araised = True
            C["d6.apply_raises_genome_untouched"].add(araised and json.dumps(sentinel, sort_keys=True) == before,
                                                      {"key": key, "raised": araised})
            e2e = d6_build_end_to_end(asv, av, store, scratch)
            U, V = e2e["union"], e2e["vote"]
            gfile, ofile, pfile = (f"{asv}.json", os.path.join("genome_objects", f"{asv}.json"),
                                   os.path.join("provenance", f"{asv}.json"))
            C["d6.build_vote_genome_bytes_eq_union"].add(
                U["files"][gfile][0] is not None and U["files"][gfile][0] == V["files"][gfile][0],
                {"key": key, "union": U["files"][gfile][0], "vote": V["files"][gfile][0]})
            C["d6.build_genome_objects_bytes_eq_union"].add(
                U["files"][ofile][0] is not None and U["files"][ofile][0] == V["files"][ofile][0],
                {"key": key, "union": U["files"][ofile][0], "vote": V["files"][ofile][0]})
            C["d6.build_entry_eq_union_plus_content"].add(
                _strip(V["entry"], "content") == U["entry"] and "content" not in U["entry"],
                {"key": key, "union_keys": sorted(U["entry"]), "vote_keys": sorted(V["entry"])})
            C["d6.build_provenance_eq_union_plus_content"].add(
                _strip(V["files"][pfile][1] or {}, "content") == (U["files"][pfile][1] or {}),
                {"key": key})
            vc = V["entry"].get("content") or {}
            C["d6.build_content_not_applied_reason"].add(
                vc.get("applied") is False and str(vc.get("reason", "")).startswith("no usable neighbour")
                and (V["files"][pfile][1] or {}).get("content", {}).get("applied") is False,
                {"key": key, "entry_content": vc})
            ufns = {fn for ft in (U["files"][gfile][1] or {}).get("features", []) for fn in (ft.get("functions") or [])
                    if fn}
            rep_union = set().union(*(function_set(d) for d in rep_dicts))
            d6_records.append({
                "key": key, "reps": reps, "reason": why, "n_raw": kd["n_raw"], "n_missing": kd["n_missing"],
                "n_empty": kd["n_empty"], "entry_content": vc, "union_genome_n_functions": len(ufns),
                "union_genome_fn_digest": CV.fn_digest(ufns), "reps_function_set_digest": CV.fn_digest(rep_union),
                "harness_cons_digest": row["cons_digest"], "harness_shipped_digest": row.get("shipped_digest"),
                "harness_n_cons_functions": int(row["n_cons_functions"]), "harness_n_f2": int(row["n_f2"]),
                "union_digest_eq_harness_cons_digest": CV.fn_digest(ufns) == row["cons_digest"],
                "files": {t: {k: v[0] for k, v in e2e[t]["files"].items()} for t in ("union", "vote")},
                "dirs": {t: e2e[t]["dir"] for t in ("union", "vote")}})
            continue
        try:
            res = CV.vote_content(av, rep_dicts, store, load)
        except CV.NoUsableNeighbour as exc:
            raise AssertionError(f"{key}: kept non-empty but vote_content raised NoUsableNeighbour ({exc})")
        w = res["weights"]
        dg = res["diag"]
        C["digest.cons_digest"].add(CV.fn_digest(w) == row["cons_digest"],
                                    {"key": key, "got": CV.fn_digest(w), "want": row["cons_digest"],
                                     "n_got": len(w), "n_want": row["n_cons_functions"]})
        C["digest.n_cons_functions"].add(len(w) == int(row["n_cons_functions"]), {"key": key})
        C["digest.n_cons_pgfam"].add(dg["n_voted_families"] == int(row["n_cons_pgfam"]), {"key": key})
        C["digest.n_f2"].add(dg["n_f2"] == int(row["n_f2"]), {"key": key, "got": dg["n_f2"], "want": row["n_f2"]})
        C["digest.n_global"].add(dg["n_no_donor"] == int(row["n_global"]),
                                 {"key": key, "got": dg["n_no_donor"], "want": row["n_global"]})
        gj = json.load(open(os.path.join(gdir, f"{gid}.json")))[reg]
        want_rank = {str(k): int(v) for k, v in gj["donor_rank"].items()}
        C["digest.donor_rank"].add(dg["donor_rank_counts"] == want_rank,
                                   {"key": key, "got": dg["donor_rank_counts"], "want": want_rank})
        # weights: the production combination (vote_function_weights) with the plan's F2 weights
        fsets = {g: function_set(d) for g, d in zip(reps, rep_dicts)}
        shipped = shipped_weights(a_, reps, fsets)
        f2 = set(dg["f2_functions"])
        wh, _route = CV.vote_function_weights(q, res["donors"], f2, shipped)
        want_w = gj["cons"]
        dwm = max((abs(wh[f] - want_w[f]) for f in set(wh) & set(want_w)), default=0.0)
        C["weights.cons_map_with_plan_f2"].add(set(wh) == set(want_w) and dwm <= WTOL,
                                               {"key": key, "max_dw": dwm, "n_only_got": len(set(wh) - set(want_w)),
                                                "n_only_want": len(set(want_w) - set(wh))})
        # production's own initial p (F2 at k/n over the built reps): differs from the harness only
        # where the plan's arm shipped E3 weights (by design, spec D1)
        nd = [f for f in w if abs(w[f] - want_w.get(f, -1.0)) > WTOL]
        e3arm = a_.get("weights") == "e3"
        okp = (not nd) or (e3arm and all(res["route"][f] != "vote" for f in nd))
        C["weights.production_initial_p_vs_harness"].add(okp, {"key": key, "n_diff": len(nd), "e3_arm": e3arm,
                                                               "routes": dict(Counter(res["route"][f] for f in nd))})
        if nd:
            C["weights.production_initial_p_vs_harness"].notes[
                f"differs_on_{'e3' if e3arm else 'kn'}_arm_records"] += 1
        # the hook itself: ContentContext.apply on a bare genome (no E3: pfunc=None, kn pricing)
        n = len(reps)
        ctx = BSG.ContentContext("vote", store=store, fetched=frozenset(), fetch_donors=False, pricing="kn")
        synth = {"features": [], "cdss": []}
        try:
            diag, extra = ctx.apply(key.replace(".", "_"), synth, av, rep_dicts, reps,
                                    genome_cache_dir=GENOME_CACHE, builder="fast", pfunc=None)
        except CV.NoUsableNeighbour as exc:
            # an empty vote (no voted family with a donor, no F2 function): D6 extension
            C["d6.empty_vote_records"].add(True, {"key": key, "reason": str(exc)})
            continue
        except Exception as exc:  # noqa: BLE001  (counted; the content checks above stand)
            err = f"{type(exc).__name__}: {str(exc)[:300]}"
            C["apply.error"].add(False, {"key": key, "error": err})
            for k in ("apply.function_set_digest", "apply.n_features", "apply.diag_matches_vote_content"):
                C[k].add(False, {"key": key, "error": err})
            continue
        C["apply.error"].add(True)
        fns = [f["functions"][0] for f in synth["features"]]
        C["apply.function_set_digest"].add(CV.fn_digest(fns) == row["cons_digest"] and len(set(fns)) == len(fns),
                                           {"key": key, "got": CV.fn_digest(fns), "want": row["cons_digest"]})
        C["apply.n_features"].add(len(fns) == int(row["n_cons_functions"]), {"key": key})
        probs = [f["probability"] for f in synth["features"]]
        if n == 1:
            C["apply.p_n1_all_1.0"].add(all(p == 1.0 for p in probs),
                                        {"key": key, "n_not_1": sum(1 for p in probs if p != 1.0)})
            C["apply.p_n1_initial"].add(all(f["probability"] == w[f["functions"][0]] for f in synth["features"]),
                                        {"key": key, "n_not_initial": sum(1 for f in synth["features"]
                                                                          if f["probability"] != w[f["functions"][0]])})
        else:
            C["apply.p_n_ge_2_initial"].add(all(f["probability"] == w[f["functions"][0]] for f in synth["features"]),
                                            {"key": key, "n_built": n})
        same = all(diag[k] == dg[k] for k in ("neighbours", "voted_families", "donors", "f2_functions",
                                              "no_donor_families", "donor_genomes"))
        C["apply.diag_matches_vote_content"].add(same, {"key": key})
        if (i + 1) % 50 == 0:
            log(f"gem {i + 1}/{len(keys)} ({time.time() - t0:.0f}s, rss {rss_mb()} MB)")
    assert_tree()
    out = {"checks": {k: c.out() for k, c in C.items()}, "max_abs_dq": qmax, "n_records": n_rec,
           "d6_records": d6_records, "d6_scratch": scratch,
           "near_half_families": {"n": len(near_half), "n_membership_disagree": sum(1 for x in near_half if x[4] != x[5]),
                                  "first": near_half[:5]},
           "inputs": {"records": os.path.join(WT_W, "gemflux_records.json"), "plan": PLAN, "pgfam_sets": pkl_path,
                      "hoods": hoods_path, "genomes_dir": gdir, "genome_cache": GENOME_CACHE,
                      "digests": os.path.join(WT_W, "flux_gem", "genomes_digests.tsv")},
           "seconds": round(time.time() - t0, 1), "maxrss_mb": rss_mb()}
    return out


# =========================================================================== EC benchmark + Stage O
def norm_ec(e):             # pilot_local_hsp.norm_ec
    e = str(e).strip()
    if e.upper().startswith("EC:"):
        e = e[3:].strip()
    return None if ("-" in e or not e) else e


_E = {}


def ec_shared():
    """vocab/sets, PGFam->EC (function_maps.pgfam_ec, normalised, in the panel universe), truth
    ECs (pilot_local_hsp.load_ec): what ec_run.load_shared builds for tp_CV/np_CV."""
    if _E:
        return _E
    ps, pkl_path = load_pickle("pgfam_sets.pkl")
    uni = json.load(open(os.path.join(FOLD_D, "panel_ec_universe.json")))
    U = set(norm_ec(e) for e in uni["ec"]) - {None}
    maps = json.load(open(FMAPS))
    fam_ec = {p: frozenset(x for x in (norm_ec(e) for e in v) if x in U) for p, v in maps["pgfam_ec"].items()}
    cache = json.load(open(os.path.join(FOLD_D, "_cache_panel_ec.json")))
    g_ec = {g: frozenset(x for x in (norm_ec(e) for e in v["ec"]) if x in U) for g, v in cache.items()}
    _E.update(vocab=ps["vocab"], arrs=ps["sets"], fam_ec=fam_ec, g_ec=g_ec, pkl=pkl_path)
    return _E


def stream(path, prefix, wanted):
    import ijson
    with open(path, "rb") as fh:
        for k, v in ijson.kvitems(fh, prefix, use_float=True):
            if k in wanted:
                yield k, v


def load_trees_cv(fold, pick=None):
    """{md5: [(key, cv list [(gid, w)])]} of trees_confirm.py's hoods_f{fold}.pkl, for the keys
    that carry a 'cv' list (pick: restrict to these md5s; None = all), and the file's record."""
    p = os.path.join(TREES_D, f"hoods_f{fold}.pkl")
    with open(p, "rb") as fh:
        t = pickle.load(fh)
    by = {}
    n_cv = 0
    for key, v in t.items():
        if v.get("cv") is None:
            continue
        n_cv += 1
        md5 = key.split("|")[1]
        if pick is not None and md5 not in pick:
            continue
        by.setdefault(md5, []).append((key, [(str(g), float(w)) for g, w in v["cv"]]))
    meta = {"path": p, "sha256": sha256_file(p), "n_keys": len(t), "n_keys_with_cv": n_cv,
            "n_keys_without_cv": len(t) - n_cv, "n_md5_with_cv": len({k.split("|")[1] for k, v in t.items()
                                                                       if v.get("cv") is not None}),
            "n_md5_checked": len(by), "n_keys_checked": sum(len(v) for v in by.values())}
    del t
    return by, meta


def run_fold(job):
    fold, cells, sto, trees_pick, out_dir, tag = job   # cells: {md5: [row dicts]}, sto: {md5: [job dicts]}
    t0 = time.time()
    E = ec_shared()
    vocab, arrs, fam_ec, g_ec = E["vocab"], E["arrs"], E["fam_ec"], E["g_ec"]
    store = LazyStore(vocab, arrs, cap=12000)
    tcv, tmeta = load_trees_cv(fold, trees_pick)
    wanted = set(cells) | set(sto) | set(tcv)
    d = os.path.join(FOLD_D, "prfba", f"f{fold:02d}_d100")
    et = {m: (v.get("reps") or [], bool(v.get("abstained")))
          for m, v in stream(os.path.join(d, "predictions.json"), "pred.exact_tie", wanted)}
    log(f"fold {fold}: {len(et)}/{len(wanted)} exact_tie predictions streamed ({time.time() - t0:.0f}s); "
        f"trees: {tmeta['n_keys_checked']} keys / {tmeta['n_md5_checked']} md5s")
    cols = ("tp_CV", "np_CV", "tp_fam_CV", "np_fam_CV", "n_nbrs", "n_nbrs_raw", "excl_w", "id1", "route")
    C = {k: Check(k, keep=5) for k in ("ec.md5_found", "ec.selector_answers", "ec.selector_reps_equal_exact_tie",
                                       "ec.pathA_eq_pathB", "ec.cells_all_columns", "stageo.ec_set",
                                       "ec.empty_kept_raises_NoUsableNeighbour", "trees.md5_found",
                                       "trees.cv_nbrs", "trees.cv_pathB", "trees.dup_keys_agree",
                                       "trees.negctl_reps_first_true_differs")}
    C.update({f"ec.{c}": Check(f"ec.{c}", keep=5) for c in cols})
    seen = set()
    n_done = 0
    for md5, rec in stream(os.path.join(d, "hits", "asv_top20_alignment_hits.json"), "", wanted):
        seen.add(md5)
        n_done += 1
        reps, _ab = et.get(md5, ([], None))
        reps = [str(g) for g in reps]
        audit, av, sel = audit_with_reps(rec, reps)
        info = {}
        nb = CV.vote_neighbours(av, info=info)
        nbB = P.neighbours_from_hits(rec, reps=reps, dedup="species", reps_first=False)
        okAB = nb_cmp(nb, nbB)[0] and len(nb) == len(nbB)
        kept, kd = CV.keep_filter(nb, store)
        q, voted = CV.vote(kept, store)
        ecs = frozenset().union(*(fam_ec.get(p, ()) for p in voted)) if voted else frozenset()
        wall = sum(w for _, w in nb)
        excl = wall - sum(w for _, w in kept)
        route = "fallback_reps" if info.get("fallback_reps") else "stage0"
        id1 = id1_of(audit, info)
        vs = set(voted)
        if not kept:
            # D6 on a real EC record (answered; none expected: the benchmark has 0 answered cells with n_nbrs 0)
            try:
                CV.vote_content(av, [], store, lambda g: None)
                raised = False
            except CV.NoUsableNeighbour:
                raised = True
            C["ec.empty_kept_raises_NoUsableNeighbour"].add(
                raised and all(int(r["n_nbrs"]) == 0 for r in cells.get(md5, [])), {"md5": md5})
        if md5 in cells:
            C["ec.selector_answers"].add(bool(sel), {"md5": md5, "flags": audit.get("flags")})
            C["ec.selector_reps_equal_exact_tie"].add(sel == reps, {"md5": md5, "sel": sel, "et": reps})
            C["ec.pathA_eq_pathB"].add(okAB, {"md5": md5, "nA": len(nb), "nB": len(nbB)})
            for r in cells[md5]:
                src = str(r["src"])
                t_ec = g_ec.get(src, frozenset())
                ta = arrs.get(src)
                t_fam = {vocab[int(i)] for i in ta} if ta is not None else set()
                got = {"tp_CV": len(t_ec & ecs), "np_CV": len(ecs), "tp_fam_CV": len(t_fam & vs),
                       "np_fam_CV": len(vs), "n_nbrs": len(kept), "n_nbrs_raw": len(nb), "excl_w": excl,
                       "id1": id1, "route": route}
                allok = True
                for c in cols:
                    want = r[c]
                    if c in ("excl_w", "id1"):
                        g_, w_ = float(got[c]), float(want)
                        ok = (math.isnan(g_) and math.isnan(w_)) or abs(g_ - w_) <= 1e-9
                    elif c == "route":
                        ok = got[c] == want
                    else:
                        ok = int(got[c]) == int(want)
                    allok &= ok
                    C[f"ec.{c}"].add(ok, {"amplicon": r["amplicon"], "got": got[c], "want": want, "pathA_eq_B": okAB})
                C["ec.cells_all_columns"].add(allok, {"amplicon": r["amplicon"], "md5": md5})
        for j in sto.get(md5, ()):
            got = sorted(ecs)
            want = j["vote"]
            C["stageo.ec_set"].add(got == want, {"key": j["key"], "n_got": len(got), "n_want": len(want),
                                                 "only_got": sorted(set(got) - set(want))[:5],
                                                 "only_want": sorted(set(want) - set(got))[:5]})
        if md5 in tcv:
            lst = tcv[md5]
            keptB, _ = CV.keep_filter(nbB, store)
            nbT = P.neighbours_from_decisions(av, dedup=CV.DEDUP, K=CV.K, tau=CV.TAU, reps_first=True,
                                              hits_used=CV.HITS_USED)
            keptT, _ = CV.keep_filter(nbT, store)
            for key, cvl in lst:
                ok, dw = nb_cmp(kept, cvl)
                C["trees.cv_nbrs"].add(ok, {"key": key, "n_got": len(kept), "n_want": len(cvl), "max_dw": dw,
                                            "first_got": kept[:3], "first_want": cvl[:3]})
                C["trees.cv_pathB"].add(nb_cmp(keptB, cvl)[0], {"key": key})
                C["trees.negctl_reps_first_true_differs"].add(not nb_cmp(keptT, cvl)[0], {"key": key})
            if len(lst) > 1:
                C["trees.dup_keys_agree"].add(all(x[1] == lst[0][1] for x in lst), {"keys": [x[0] for x in lst]})
        if n_done % 2000 == 0:
            log(f"fold {fold}: {n_done}/{len(wanted)} records ({time.time() - t0:.0f}s, rss {rss_mb()} MB)")
    for m in set(cells):
        C["ec.md5_found"].add(m in seen, {"md5": m})
    for m in set(sto) - seen:
        C["stageo.ec_set"].add(False, {"md5": m, "error": "record not found"})
    for m in set(tcv):
        C["trees.md5_found"].add(m in seen, {"md5": m})
    secs = round(time.time() - t0, 1)
    log(f"fold {fold}: done, {len(seen)} records, {secs}s, rss {rss_mb()} MB")
    res = (fold, {k: c.out() for k, c in C.items()}, {"seconds": secs, "maxrss_mb": rss_mb(), "n_records": len(seen),
                                                      "trees": tmeta})
    if out_dir:
        p = os.path.join(out_dir, f"port_check_ec_f{fold}{tag}.json")
        with open(p + ".tmp", "w") as fh:
            json.dump({"fold": fold, "checks": res[1], "meta": res[2], "code_at_import": CODE0}, fh, indent=1,
                      default=str)
        os.replace(p + ".tmp", p)
    return res


def merge_checks(parts):
    out = {}
    for p in parts:
        for k, d in p.items():
            o = out.setdefault(k, {"n": 0, "n_equal": 0, "n_differ": 0, "first_differences": []})
            for f in ("n", "n_equal", "n_differ"):
                o[f] += d[f]
            o["first_differences"] = (o["first_differences"] + d["first_differences"])[:8]
            if d.get("notes"):
                o.setdefault("notes", Counter()).update(d["notes"])
    for o in out.values():
        if "notes" in o:
            o["notes"] = dict(o["notes"])
    return out


def stage_ec(a):
    import pandas as pd
    t0 = time.time()
    use = ["amplicon", "md5", "fold", "abstained", "src", "route", "id1", "n_nbrs", "n_nbrs_raw", "excl_w",
           "tp_CV", "np_CV", "tp_fam_CV", "np_fam_CV"]
    c = pd.read_csv(os.path.join(WT_W, "ec", "ec_cells.csv.gz"), usecols=use, low_memory=False,
                    dtype={"md5": str, "src": str, "amplicon": str})
    ans = c[c.abstained == 0]
    folds = [int(x) for x in a.folds.split(",")]
    pop = json.load(open(first_existing(os.path.join(FM_W, "stage_o", "population_vote.json"),
                                        os.path.join(WT_W, "stage_o", "population_vote.json"))))
    jobs, sample = [], {}
    for f in folds:
        af = ans[ans.fold == f]
        md5s = sorted(af.md5.unique())
        pick = md5s[::a.every]
        if a.limit:
            pick = pick[:a.limit]
        ps = set(pick)
        cells = {}
        for r in af[af.md5.isin(ps)].to_dict("records"):
            cells.setdefault(r["md5"], []).append(r)
        sto = {}
        if not a.no_stageo:
            for j in pop["jobs"]:
                if int(j["fold"]) == f:
                    sto.setdefault(j["md5"], []).append({"key": j["key"], "vote": j["member_ec"]["vote"]})
        # trees: every key with a cv list on a full run; with --every/--limit only the picked md5s
        trees_pick = None if (a.every == 1 and not a.limit) else (ps | set(sto))
        sample[f] = {"answered_md5": len(md5s), "md5_checked": len(ps), "cells_checked": sum(len(v) for v in cells.values()),
                     "answered_cells_in_fold": int(len(af)), "stageo_jobs": sum(len(v) for v in sto.values()),
                     "trees_full": trees_pick is None}
        jobs.append((f, cells, sto, trees_pick, a.out, a.tag))
    log(f"ec: {sample}")
    ec_shared()                     # load once in the parent; forked workers share it
    log(f"ec: shared state loaded ({time.time() - t0:.0f}s, rss {rss_mb()} MB)")
    if a.workers > 1:
        from multiprocessing import get_context
        with get_context("fork").Pool(min(a.workers, len(jobs))) as pool:
            res = pool.map(run_fold, jobs, chunksize=1)
    else:
        res = [run_fold(j) for j in jobs]
    assert_tree()
    checks = merge_checks([r[1] for r in res])
    return {"checks": checks, "sample": sample, "every": a.every, "limit": a.limit,
            "n_answered_cells_total": int(len(ans)), "n_cells_total": int(len(c)),
            "n_abstained_cells_not_compared": int(len(c) - len(ans)),
            "per_fold": {r[0]: r[2] for r in res},
            "inputs": {"ec_cells": os.path.join(WT_W, "ec", "ec_cells.csv.gz"), "fold_data": FOLD_D,
                       "pgfam_sets": _E.get("pkl"), "function_maps": FMAPS, "trees": TREES_D,
                       "population_vote": first_existing(os.path.join(FM_W, "stage_o", "population_vote.json"),
                                                         os.path.join(WT_W, "stage_o", "population_vote.json"))},
            "seconds": round(time.time() - t0, 1)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("part", choices=["gem", "ec", "fingerprint"],
                    help="fingerprint: print the content/hook fingerprints of the current files and, with "
                         "--compare <port_check_*.json>, whether they equal that run's (at import and exit)")
    ap.add_argument("--compare", nargs="*", default=[])
    ap.add_argument("--out", default=os.path.join(HERE, "port_check"))
    ap.add_argument("--scratch", default="", help="gem: dir for the D6 end-to-end builds (default: a new temp dir)")
    ap.add_argument("--keys", default="", help="gem: only these record keys (comma-separated)")
    ap.add_argument("--limit", type=int, default=0, help="gem: first N records; ec: first N md5s per fold")
    ap.add_argument("--every", type=int, default=1, help="ec: every Nth answered md5 per fold (sorted)")
    ap.add_argument("--folds", default="0,1,2,3,4")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--no-stageo", action="store_true")
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    if a.part == "fingerprint":
        now = code_state()
        print(json.dumps({"files": now["files"], "fingerprint": now["fingerprint"]}, indent=1))
        rc = 0
        for f in a.compare:
            d = json.load(open(f))
            for when in ("code_at_import", "code_at_exit"):
                fp = (d.get(when) or {}).get("fingerprint")
                if fp is None:
                    print(f"{f} {when}: no fingerprint recorded")
                    rc = 1
                    continue
                for grp in ("content", "hook"):
                    same = fp.get(f"{grp}_all") == now["fingerprint"][f"{grp}_all"]
                    diff = sorted(f"{fl}:{nm}" for fl, m in now["fingerprint"][grp].items() for nm, h in m.items()
                                  if fp[grp].get(fl, {}).get(nm) != h)
                    print(f"{os.path.basename(f)} {when} {grp}: {'SAME' if same else 'DIFFERENT ' + str(diff)}")
                    rc |= int(grp == "content" and not same)
        sys.exit(rc)
    os.makedirs(a.out, exist_ok=True)
    res = stage_gem(a) if a.part == "gem" else stage_ec(a)
    res["code"] = {m.__name__: os.path.realpath(m.__file__) for m in MODS}
    res["rule_id"] = CV.RULE_ID
    res["code_at_import"] = CODE0
    res["code_at_exit"] = code_state()
    res["code_unchanged_during_run"] = res["code_at_exit"]["files"] == CODE0["files"]
    res["content_code_unchanged_during_run"] = (res["code_at_exit"]["fingerprint"]["content_all"]
                                                == CODE0["fingerprint"]["content_all"])
    res["fetch"] = "off (BSG.fetch_source_genome replaced by a raising stub; no-fetch loaders; stored PGFam sets)"
    res["groups"] = {}
    for k in res["checks"]:
        res["groups"].setdefault(group_of(k), []).append(k)
    res["argv"] = sys.argv
    res["host"] = os.uname().nodename
    p = os.path.join(a.out, f"port_check_{a.part}{a.tag}.json")
    with open(p + ".tmp", "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    os.replace(p + ".tmp", p)
    for g in ("content", "inputs", "pricing_dependent"):
        print(f"--- {g}")
        for k in res["groups"].get(g, []):
            d = res["checks"][k]
            print(f"{k:45s} n={d['n']:6d} equal={d['n_equal']:6d} differ={d['n_differ']:5d}"
                  + (f"  notes={d['notes']}" if d.get("notes") else ""))
    if not res["code_unchanged_during_run"]:
        print("WARNING: the code under test changed during the run (code_at_import vs code_at_exit); "
              f"content fingerprint unchanged: {res['content_code_unchanged_during_run']}")
    print(f"content fingerprint {CODE0['fingerprint']['content_all']} (import), "
          f"{res['code_at_exit']['fingerprint']['content_all']} (exit); hook {CODE0['fingerprint']['hook_all']}")
    log(f"wrote {p}")


if __name__ == "__main__":
    main()
