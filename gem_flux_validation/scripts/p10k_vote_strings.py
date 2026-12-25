#!/usr/bin/env python
"""Function-string vote for every 16S and MAG arm of the 10,000-genome panel (PANEL10K_DESIGN.md, "Rebuild";
Andrew, 2026-12-23: the panel is rebuilt with function strings).

Same neighbours, weights and 0.5 cut as the PGFam vote of p10k_vote.py: its vote/hoods.pkl is read as it is. Only what
is counted differs. A genome's entries are the single functions of its strings ("A / B", "A @ B", "A; B" are split)
plus each multi-function string as a whole, because the models are built from whole strings plus their parts, truth
and arms alike (p10k_rebuild.with_parts). Entries are matched on function_strings.normalize_role, the key the model
builder matches template roles on, so spelling variants count as one.
  q = weight of the kept neighbours with the entry / weight of all kept neighbours; an entry is in when q >= THR.
  Text of an entry: the spelling most kept neighbours use; ties go to the first in sorted order. A spelling that the
  builder would split into a function that was not voted in is passed over ("A/B" and "A / B" have one key, but only the
  second is split); an entry with no other spelling is left out and counted (n_left_out).
  An arm without a usable neighbour, or without any voted entry, gets the union of its selected genomes, split alike.
No F2 functions and no donor step: every function is voted on itself. No probabilities: a model depends on the set.

  vote    -> data/panel10k_fix/vote_strings/arms.json and <d[:2]>/<digest>.txt.gz (sorted, one per line)
  check   the files against (1) a plain-Python recount of random arms from the records on disk, and (2) the vote of
          the full comparison (~/prfba_funcvote/fv_bench/common.py, arm 'role') on the same arms
CPU only: about 73,000 small tallies, minutes on a few cores."""
import argparse
import collections
import gzip
import importlib.util
import json
import multiprocessing as mp
import os
import pickle
import random
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), "data")
VD, OUT = os.path.join(DATA, "panel10k", "vote"), os.path.join(DATA, "panel10k_fix", "vote_strings")
FS_COMMIT = "39f27fb"                   # branch fv-strings; a copy, because that folder is being worked on
FS_PATH = os.path.join(DATA, "panel10k_fix", f"pin_fv_{FS_COMMIT}", "function_strings.py")
THR = 0.5 - 1e-12                       # consensus_vote.THR


def module(name, path):
    """One file, without putting its folder on sys.path (prFBA-fv shadows prFBA's modules)."""
    spec = importlib.util.spec_from_file_location(name, path)
    sys.modules[name] = m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


F = module("function_strings", FS_PATH)


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def digest(fns):                        # gf_core.fn_digest
    import hashlib
    h = hashlib.sha256()
    for f in sorted(fns):
        h.update(f.encode() + b"\n")
    return h.hexdigest()[:16]


def entries(s):
    """[(key, text)] of one function string: its single functions, and the whole string when it has several parts."""
    out = [(r.key, r.raw) for r in F.roles(s)]
    k = F.normalize_role(s)
    if k and k not in {x for x, _ in out}:
        out.append((k, s.strip()))
    return out


class Entries:
    """Per genome: sorted unique key ids, sorted unique text ids. key_of[text id] = key id."""

    def __init__(self, gids):
        self.st = F.FunctionStore(log=log)
        self.st.ensure(gids, parse_workers=8, strict=True)
        sids = {g: self.st.ids(g, "string") for g in gids}
        used = np.unique(np.concatenate(list(sids.values())))
        log(f"{len(gids)} genomes, {len(used)} distinct strings")
        keys, texts, self.texts, key_of, ptr, flat = {}, {}, [], [], [0], []
        for s in self.st.to_names("string", used):
            for k, t in entries(s):
                i = texts.get(t)
                if i is None:
                    i = texts[t] = len(self.texts)
                    self.texts.append(t)
                    key_of.append(keys.setdefault(k, len(keys)))
                flat.append(i)
            ptr.append(len(flat))
        self.parts = {i: [keys[r.key] for r in F.roles(t)] for i, t in enumerate(self.texts) if len(F.split_role(t)) > 1}
        self.key_of, ptr, flat = np.array(key_of, np.int32), np.array(ptr, np.int64), np.array(flat, np.int32)
        self.key_names = list(keys)
        log(f"{len(self.texts)} entry texts, {len(keys)} keys")
        self.text, self.key = {}, {}
        for g, a in sids.items():
            j = np.searchsorted(used, a)
            t = np.unique(np.concatenate([flat[ptr[i]:ptr[i + 1]] for i in j])) if len(j) else np.zeros(0, np.int32)
            self.text[g], self.key[g] = t, np.unique(self.key_of[t])
        self.strings = sids

    def whole(self, g):
        """The genome's own function strings, as text."""
        return set(self.st.to_names("string", self.strings[g]))

    def vote(self, nb):
        """(voted key ids, q, text per voted key, kept neighbours) of one neighbour list [(genome, weight)]."""
        kept = [(g, w) for g, w in nb if len(self.key[g])]
        if not kept:
            return np.zeros(0, np.int32), np.zeros(0), [], kept
        w = np.array([x for _, x in kept], float)
        arrs = [self.key[g] for g, _ in kept]
        u, inv = np.unique(np.concatenate(arrs), return_inverse=True)
        q = np.bincount(inv, weights=np.repeat(w, [len(a) for a in arrs]), minlength=len(u)) / w.sum()
        v, q = u[q >= THR], q[q >= THR]
        t, n = np.unique(np.concatenate([self.text[g] for g, _ in kept]), return_counts=True)
        k = self.key_of[t]
        at = np.minimum(np.searchsorted(v, k), max(len(v) - 1, 0))
        m = v[at] == k if len(v) else np.zeros(len(t), bool)
        best, voted = {}, set(v.tolist())
        for i, c, j in zip(t[m].tolist(), n[m].tolist(), at[m].tolist()):
            if not voted.issuperset(self.parts.get(i, ())):
                continue
            cand = (-c, self.texts[i])
            if j not in best or cand < best[j]:
                best[j] = cand
        return v, q, [best[j][1] if j in best else None for j in range(len(v))], kept


E = HOODS = PGF = None


def with_parts(fns):
    """p10k_rebuild.with_parts on a set of strings: whole strings and their parts."""
    return set(fns) | {p for f in fns for p in F.split_role(f) if p}


def write_set(fns, d):
    p = os.path.join(OUT, d[:2], f"{d}.txt.gz")
    if not os.path.exists(p):           # named by content, so an existing file is the same set
        os.makedirs(os.path.dirname(p), exist_ok=True)
        tmp = f"{p}.{os.getpid()}.tmp"
        with gzip.open(tmp, "wt") as fh:
            fh.write("".join(f + "\n" for f in sorted(fns)))
        os.replace(tmp, p)


def vote_org(g):
    res = {}
    for arm, h in HOODS[g].items():
        union = set().union(*(E.whole(r) for r in h["reps"]))
        v, q, text, kept = E.vote(h["nb"])
        fns = set(text) - {None}
        assert len(fns) == len(v) - text.count(None), (g, arm, "two voted entries share a text")
        assert {F.normalize_role(f) for f in with_parts(fns)} - {""} == {F.normalize_role(f) for f in fns}, (g, arm, "a part was not voted in")
        out = {"n_reps": len(h["reps"]), "union_digest": PGF[g][arm]["union_digest"],
               "union_digest_from_store": digest(union), "n_raw": len(h["nb"]), "n_neighbours": len(kept),
               "n_left_out": text.count(None)}
        if fns:
            out["content"] = "vote"
        else:
            fns = with_parts(union)
            out.update(content="union_fallback", reason="no usable neighbour" if not kept else "no entry reached the cut")
        assert fns and not any("\n" in f for f in fns), (g, arm)
        out.update(digest=digest(fns), n_functions=len(fns), n_whole=sum(len(F.split_role(f)) > 1 for f in fns),
                   equal_union=fns == with_parts(union),
                   equal_union_keys={F.normalize_role(f) for f in fns} == {F.normalize_role(f) for f in with_parts(union)})
        write_set(fns, out["digest"])
        res[arm] = out
    return g, res


def load(limit=None):
    global E, HOODS, PGF
    HOODS = pickle.load(open(os.path.join(VD, "hoods.pkl"), "rb"))
    PGF = json.load(open(os.path.join(VD, "arms.json")))["organisms"]
    if limit:
        HOODS = {g: HOODS[g] for g in random.Random(1729).sample(sorted(HOODS), limit)}
    gids = {str(x) for v in HOODS.values() for h in v.values() for x in [*h["reps"], *(g for g, _ in h["nb"])]}
    E = Entries(sorted(gids))
    import gc
    gc.collect()
    gc.freeze()


def cmd_vote(a):
    load(a.limit)
    os.makedirs(OUT, exist_ok=True)
    done, t0 = {}, time.time()
    with mp.get_context("fork").Pool(a.workers) as pool:
        for i, (g, res) in enumerate(pool.imap_unordered(vote_org, sorted(HOODS), chunksize=8), 1):
            done[g] = res
            if i % 1000 == 0 or i == len(HOODS):
                log(f"{i}/{len(HOODS)} organisms, {time.time() - t0:.0f}s")
    rows = [(arm, r) for v in done.values() for arm, r in v.items()]
    name = "arms.json" if not a.limit else f"arms.limit{a.limit}.json"
    import hashlib
    meta = {"rule": "function strings: single functions + whole multi-function strings, key normalize_role, neighbours, "
                    "weights and 0.5 cut of vote/hoods.pkl", "function_strings": FS_COMMIT,
            "function_strings_sha256": hashlib.sha256(open(FS_PATH, "rb").read()).hexdigest(),
            "store": {k: v for k, v in E.st.report().items() if k in ("index", "genomes", "by_schema", "by_snapshot", "n_parts_without_key")},
            "written": time.strftime("%F %T %Z")}
    p = os.path.join(OUT, name)
    json.dump({"organisms": {g: done[g] for g in sorted(done)}, "fetch_failed": [], "meta": meta}, open(p + ".tmp", "w"))
    os.replace(p + ".tmp", p)
    log(p, len(rows), "arms,", len({r["digest"] for _, r in rows}), "distinct sets")
    log("content:", dict(collections.Counter(r["content"] for _, r in rows)))
    log("voted entries left out:", sum(r["n_left_out"] for _, r in rows), "in", sum(r["n_left_out"] > 0 for _, r in rows), "arms")
    log("store's genome strings equal the panel's (union digest):", sum(r["union_digest"] == r["union_digest_from_store"] for _, r in rows))
    for arm in sorted({x for x, _ in rows}):
        r = [y for x, y in rows if x == arm]
        log(f"{arm:14s} {len(r):6d}  functions, median {np.median([x['n_functions'] for x in r]):.0f}"
            f" (whole multi-function strings {np.median([x['n_whole'] for x in r]):.0f}); set = union {sum(x['equal_union'] for x in r)},"
            f" same keys {sum(x['equal_union_keys'] for x in r)}")


def cmd_check(a):
    """Random arms again: once in plain Python from the record files, once with the full comparison's own code."""
    sys.path.insert(0, os.path.expanduser("~/prfba_funcvote/fv_bench"))
    import common as C
    arms = json.load(open(os.path.join(OUT, "arms.json")))["organisms"]
    hoods = pickle.load(open(os.path.join(VD, "hoods.pkl"), "rb"))
    rng = random.Random(a.seed)
    pick = []
    for arm in sorted({x for v in hoods.values() for x in v}):
        pick += [(g, arm) for g in rng.sample(sorted(g for g in hoods if arm in hoods[g]), a.per_arm)]
    D = C.Data({str(g) for o, arm in pick for g, _ in hoods[o][arm]["nb"]} | {str(r) for o, arm in pick for r in hoods[o][arm]["reps"]}, a.workers)
    recs, tot = {}, collections.Counter()

    def rec(g):                         # {key: set of texts} from the genome's record file
        if g not in recs:
            d = recs[g] = {}
            with gzip.open(F.record_path(F.DEFAULT_DIRS[0], g)) as fh:
                fn = json.load(fh)["fn"]
            for s in fn:
                for t in [s, *F.split_role(s)]:
                    if F.normalize_role(t):
                        d.setdefault(F.normalize_role(t), set()).add(t.strip())
        return recs[g]
    for o, arm in pick:
        r, nb = arms[o][arm], [(str(g), float(w)) for g, w in hoods[o][arm]["nb"]]
        with gzip.open(os.path.join(OUT, r["digest"][:2], f"{r['digest']}.txt.gz"), "rt") as fh:
            got = [x for x in fh.read().split("\n") if x]
        assert digest(got) == r["digest"] and got == sorted(set(got)), (o, arm)
        tot["arms"] += 1
        if r["content"] != "vote":
            tot["fallback, not recounted"] += 1
            continue
        kept = [(g, w) for g, w in nb if rec(g)]
        W, num = sum(w for _, w in kept), collections.Counter()
        for g, w in kept:
            for k in rec(g):
                num[k] += w
        want = {k for k, x in num.items() if x / W >= 0.5 - 1e-9}
        mine = {F.normalize_role(f): f for f in got}

        def spell(k):
            c = collections.Counter(t for g, _ in kept for t in rec(g).get(k, ()))
            ok = [(-n, t) for t, n in c.items() if all(F.normalize_role(x) in want | {""} for x in F.split_role(t))]
            return min(ok)[1] if ok else None
        want -= {k for k in want if spell(k) is None}
        tot["recount: same functions"] += set(mine) == want and len(mine) == len(got)
        tot["recount: same text"] += all(mine.get(k) == spell(k) for k in want)
        ref = D.functions("role", nb, hoods[o][arm]["reps"])
        rk = {F.normalize_role(f) for f in ref}
        extra = set(mine) - rk
        tot["comparison's functions missing here"] += len(rk - set(mine))
        tot["extra functions here"] += len(extra)
        tot["extra that are not whole multi-function strings"] += sum(len(F.split_role(mine[k])) < 2 for k in extra)
        tot["comparison's functions with another spelling here"] += len(set(ref) - set(got))
        tot["comparison's functions"] += len(ref)
    for k, v in tot.items():
        print(f"{v:9d}  {k}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("vote", "check"))
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, help="vote: this many random organisms only (arms.limitN.json)")
    ap.add_argument("--per-arm", type=int, default=20)
    ap.add_argument("--seed", type=int, default=20261223)
    a = ap.parse_args()
    {"vote": cmd_vote, "check": cmd_check}[a.cmd](a)
