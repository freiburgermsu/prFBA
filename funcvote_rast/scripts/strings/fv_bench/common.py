"""Shared code of the gene-content comparison (ec.py, gem.py, stageo.py): the fv1 snapshot as integer
arrays, and the votes on it. PrGR gene content only; read-only on every repository and on the store.

Arms (one neighbour list, one weighting, one threshold; only the key differs)
  pgfam   the shipped PGFam vote recomputed from fv1 (consensus_vote.py steps 2-7): neighbours with
          PGFams vote on PGFams, q >= THR wins; each family brings the function strings of its first
          carrier, in -w order and at most TOPC deep, that has any; plus F2, the selected genomes'
          strings that sit on no PGFam feature. p = max q of the donating families; F2 k/n.
  string  whole function strings: the neighbours' strings with q >= THR, nothing else. p = q.
  role    single functions (function_strings key 'role') with q >= THR, written as the most frequent
          raw spelling among the voting neighbours (ties sorted). p = q.
A genome without a record raises; a neighbour without the key does not vote and is counted."""
import importlib.util
import json
import os
import sys
import time

import numpy as np

HOME = os.path.expanduser("~")
DOCS = os.path.join(HOME, "Documents")
REPO = os.path.join(DOCS, "prFBA")
SR = os.path.join(REPO, "region_validation", "shared_reference")
REV = os.path.join(SR, "picrust2_matching_review")
CONS = os.path.join(REV, "consensus")
MAPS_DIR = os.path.join(REPO, "region_validation_d100", "picrust2_comparison")
FMAPS = os.path.join(MAPS_DIR, "data", "function_maps.json")
TEMPLATES = os.path.join(DOCS, "ModelSEEDTemplates-c12run", "templates", "v7.0")
MSD = os.path.join(DOCS, "ModelSEEDDatabase-e8446e3e")
STORE_CODE = os.path.join(DOCS, "prFBA-fv", "function_strings.py")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("FVBENCH_OUT") or os.path.join(HERE, "out")
PILOT = os.path.join(HOME, "prfba_funcvote", "fv_pilot", "pilot_groups.json")
THR, TOPC, SEED, DRAWS = 0.5 - 1e-12, 8, 1729, 2000
ARMS = ("pgfam", "string", "role")
CONTRASTS = (("string", "pgfam"), ("role", "pgfam"), ("role", "string"))
NONE = np.zeros(0, np.int32)


def _module(name, path):
    """Load one file without putting its folder on sys.path (prFBA-fv shadows prFBA's modules)."""
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, path)
        sys.modules[name] = m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m)
    return sys.modules[name]


F = _module("function_strings", STORE_CODE)


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def ec_run():
    """The consensus benchmark's module: neighbour builder (PE), csr_union, benchmark data paths (P)."""
    if CONS not in sys.path:
        sys.path.insert(0, CONS)
    import ec_run as E
    return E


def fold_neighbours(E, fold, md5s):
    """{md5: ([(neighbour, weight)], selected genomes)} of a fold's query sequences: the shipped
    neighbour list (one per species, 100 at most, exp(-(id1 - id)/0.02))."""
    import orjson
    base = os.path.join(E.P.D, "prfba", f"f{fold:02d}_d100")
    with open(os.path.join(base, "predictions.json"), "rb") as fh:
        et = orjson.loads(fh.read())["pred"]["exact_tie"]
    reps = {m: [str(r) for r in et[m].get("reps") or []] for m in md5s}
    del et
    with open(os.path.join(base, "hits", "asv_top20_alignment_hits.json"), "rb") as fh:
        hits = orjson.loads(fh.read())
    return {m: ([(str(g), float(w)) for g, w in E.PE.neighbours_from_hits(hits[m], reps=reps[m], dedup="species", reps_first=False, info={})], reps[m])
            for m in md5s}


def function_maps():
    FM = _module("function_maps", os.path.join(MAPS_DIR, "scripts", "function_maps.py"))
    FM.set_modelseed(MSD, TEMPLATES)
    return FM


def dump(obj, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as fh:
        json.dump(obj, fh, indent=1)
    os.replace(tmp, path)


def tally(arrs, w):
    """(ids carried by any neighbour, their weight share q)."""
    if not len(arrs):
        return NONE, np.zeros(0)
    u, inv = np.unique(np.concatenate(arrs), return_inverse=True)
    own = np.repeat(np.arange(len(arrs)), [len(a) for a in arrs])
    return u, np.bincount(inv, weights=w[own], minlength=u.size) / w.sum()


_D = None


def _families(g):
    """One record's (PGFam, string id) pairs, sorted, and its strings on no PGFam feature."""
    st = _D.st
    fn = st.record(g)["fn"]
    names = list(fn)
    ids = st.to_ids("string", names) if names else NONE
    if not np.array_equal(np.sort(ids), st.ids(g, "string")):
        raise RuntimeError(f"{g}: record and index hold different strings")
    pairs = sorted((int(p[4:]), int(i)) for i, s in zip(ids, names) for p in fn[s]["pgfams"])
    a = np.array(pairs, np.int32).reshape(-1, 2)
    return g, a[:, 0].copy(), a[:, 1].copy(), np.sort(np.array([i for i, s in zip(ids, names) if not fn[s]["pgfams"]], np.int32))


class Data:
    """fv1 of the genomes a benchmark needs. ids[key][gid]; fam[gid] = (pgfams, string ids); nopg[gid]."""

    def __init__(self, gids, workers=8):
        global _D
        import multiprocessing as mp
        gids = sorted(set(map(str, gids)))
        self.st = F.FunctionStore(log=log)
        self.ensure = self.st.ensure(gids, parse_workers=workers, strict=True)
        self.ids = {k: {g: self.st.ids(g, k) for g in gids} for k in F.KEYS}
        _D = self
        self.fam, self.nopg = {}, {}
        with mp.get_context("fork").Pool(workers) as pool:
            for g, p, s, no in pool.imap_unordered(_families, gids, chunksize=32):
                self.fam[g], self.nopg[g] = (p, s), no
        log(f"store: {len(gids)} genomes")

    def provenance(self):
        """What was read: counts, and one hash over (genome, record sha256) that pins the snapshot."""
        import hashlib
        h = hashlib.sha256()
        for g in sorted(self.fam):
            h.update(f"{g} {self.st.provenance(g)['sha256']}\n".encode())
        r = self.st.report()
        return {"genomes": len(self.fam), "records_sha256": h.hexdigest(), "index": r["index"], "by_snapshot": r["by_snapshot"],
                "by_schema": r["by_schema"], "empty": {k: len(v) for k, v in r["empty"].items()}, "n_parts_without_key": r["n_parts_without_key"]}

    def share(self, g):
        """Share of a genome's strings that sit on a PGFam feature."""
        n = len(self.ids["string"][g])
        return 1 - len(self.nopg[g]) / n if n else np.nan

    def voters(self, nb, key):
        kept = [(g, w) for g, w in nb if len(self.ids[key][g])]
        return [g for g, _ in kept], np.array([w for _, w in kept], float)

    def vote_key(self, nb, key):
        """Winners of a plain vote: (ids, q, voting genomes)."""
        gids, w = self.voters(nb, key)
        u, q = tally([self.ids[key][g] for g in gids], w)
        m = q >= THR
        return u[m], q[m], gids

    def vote_pgfam(self, nb, reps):
        """The shipped vote: (string ids, p, voting genomes, voted families, diag)."""
        gids, w = self.voters(nb, "pgfam")
        u, q = tally([self.ids["pgfam"][g] for g in gids], w)
        fams, fq = u[q >= THR], q[q >= THR]
        depth, open_, donated = np.zeros(len(fams), int), np.ones(len(fams), bool), np.zeros(len(fams), bool)
        sid, p = [], []
        for j in sorted(range(len(gids)), key=lambda j: -w[j]):
            if not open_.any():
                break
            g = gids[j]
            carried = open_ & np.isin(fams, self.ids["pgfam"][g], assume_unique=True)
            fp, fs = self.fam[g]
            at = np.searchsorted(fams, fp) if len(fams) else np.zeros(0, int)
            ok = at < len(fams)
            ok[ok] = (fams[at[ok]] == fp[ok]) & carried[at[ok]]
            sid.append(fs[ok])
            p.append(fq[at[ok]])
            open_[at[ok]] = False
            donated[at[ok]] = True
            depth[carried] += 1
            open_ &= depth < TOPC
        got = {}
        for a, b in zip(sid, p):
            for i, x in zip(a.tolist(), b.tolist()):
                got[i] = max(got.get(i, 0.0), x)
        n_donated = len(got)
        reps = [r for r in dict.fromkeys(map(str, reps))]
        f2 = np.unique(np.concatenate([self.nopg[r] for r in reps])) if reps else NONE
        for i in f2.tolist():
            kn = sum(1 for r in reps if self.has(r, i)) / len(reps)
            got[i] = max(got.get(i, 0.0), kn)
        ids = np.array(sorted(got), np.int32)
        return ids, np.array([got[i] for i in ids.tolist()]), gids, fams, {"n_families": len(fams), "n_families_no_donor": int((~donated).sum()), "n_donated": n_donated, "n_f2": len(f2)}

    def has(self, g, i):
        a = self.ids["string"][g]
        k = np.searchsorted(a, i)
        return k < len(a) and a[k] == i

    def functions(self, arm, nb, reps):
        """{function text: p} of one arm's gene content."""
        if arm == "pgfam":
            ids, p, *_ = self.vote_pgfam(nb, reps)
            return dict(zip(self.st.to_names("string", ids), p.tolist()))
        ids, q, gids = self.vote_key(nb, arm)
        names = self.st.to_names(arm, ids)
        if arm == "role":
            raw = self.st.spell(names, gids, "role") if names else {}
            names = [raw[n] for n in names]
        return dict(zip(names, q.tolist()))


def split_functions(fns):
    """{single function: p} of {function string: p}: one entry per role key (max p), written as the
    first of its spellings in sorted order."""
    out = {}
    for s in sorted(fns):
        for r in F.roles(s):
            p, raw = out.get(r.key, (0.0, r.raw))
            out[r.key] = (max(p, fns[s]), min(raw, r.raw))
    return {raw: p for p, raw in out.values()}


def ecs_of(fns):
    return sorted({e for s in fns for e in F.ecs(s)})
