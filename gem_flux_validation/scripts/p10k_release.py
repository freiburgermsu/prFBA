#!/usr/bin/env python
"""The released inputs of the panel-10k models and of the 200-organism models (data/panel10k_release/README.md).

  unpack    lay the released files out where the scripts read them: plans, selections, neighbors, unit lists, the function set of
            every model (each checked against its digest), the templates, the weights of the 200-organism arms. An existing file
            is never replaced.
  vote      vote again on the released neighbors, into data/panel10k_fix/vote_strings_check, and compare every arm's set with
            the released digest. Needs the function records of about 81,000 genomes: --records DIR fetches the missing ones from BV-BRC
  compare   RES: scores made again (cells.csv, summary.json, steps.json there) against the released ones
  pack      write the function-set files from the working folders (our machine only: it reads the genome cache)
  pack-gtdb write the files of the final masks, data/panel10k_release/gtdb (our machine only)

--masks (vote, compare): gtdb, the final masks (NCBI and GTDB names), or mm, the ones before (NCBI names, merged ids resolved). The
gtdb folder holds only what differs: the function sets of the models that mm does not have, and the strings that are new in them.

Function-set files, all xz: function_strings.txt.xz has one function string per line, the most frequent first; its line numbers
(from 0) are the ids. *_function_sets.bin.xz hold one set after the other, in the order of unit_order() or main200_genomes(): the
number of ids, then the sorted ids as differences (first id, then id - previous - 1), every number as a varint (7 bits per byte,
lowest first, the top bit set on all but the last byte). gtdb/function_strings_more.txt.xz continues the numbering."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import lzma
import math
import multiprocessing as mp
import os
import pickle
import subprocess
import sys
import tarfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), "data")
REL, OUT, RUN, MM, GT = (os.path.join(DATA, d) for d in ("panel10k_release", "panel10k", "panel10k_fix", "panel10k_mm", "panel10k_gtdb"))
DOCS = os.environ.get("GF_DOCS", os.path.expanduser("~/Documents"))
TPL = os.path.join(DOCS, "ModelSEEDTemplates-panel-curated")
FS_COMMIT = "39f27fb"
UNITS, GUNITS = "units_strings_tpl-curated_mm.json", "units_strings_tpl-curated_gtdb.json"
# released file -> where the scripts read it
PLACES = {"plan.json.xz": (MM, "plan.json"), "selections_16s.json.xz": (MM, "selections_16s_deep5000.json"),
          "units.json.xz": (RUN, UNITS), "truth_units.json.xz": (RUN, "units_rebuild.json"),
          "vote_arms.json.xz": (RUN, "vote_strings_mm", "arms.json"),
          "gtdb/plan.json.xz": (GT, "plan.json"), "gtdb/selections_16s.json.xz": (GT, "selections_16s_deep5000.json"),
          "gtdb/units.json.xz": (RUN, GUNITS), "gtdb/vote_arms.json.xz": (RUN, "vote_strings_gtdb", "arms.json"),
          "gtdb/gtdb_names.json.xz": (GT, "gtdb_names.json"),
          "first_run_plan.json.xz": (OUT, "plan.json"), "first_run_cells.csv.xz": (OUT, "cells.csv"),
          "templates_curated_edits.json.xz": (TPL, "edits.json")}


def digest(fns):                        # gf_core.fn_digest
    h = hashlib.sha256()
    for f in sorted(fns):
        h.update(f.encode() + b"\n")
    return h.hexdigest()[:16]


def released(name):
    with (lzma.open if name.endswith(".xz") else open)(os.path.join(REL, name), "rb") as fh:
        return fh.read()


def write(path, blob):
    """True when written; an existing file is left as it is, and said so when it differs."""
    if os.path.exists(path):
        if open(path, "rb").read() != blob:
            print("kept the existing file, which differs from the released one:", path)
        return False
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".tmp", "wb") as fh:
        fh.write(blob)
    os.replace(path + ".tmp", path)
    return True


# ------------------------------------------------------------------ the function-set files
def unit_order(units):
    """Units of one template and organism next to each other, which is what makes the file small."""
    return sorted(units, key=lambda u: (units[u]["template"], *units[u]["cells"][0], u))


def main200_genomes():
    p = json.load(open(os.path.join(DATA, "main", "plan.json")))["organisms"]
    return sorted({str(g) for o in p.values() for a in o["arms"].values() for g in a.get("reps") or []})


def encode(sets):
    out = bytearray()
    for ids in sets:
        ids = np.sort(np.asarray(ids, np.int64))
        for x in [len(ids), *(np.diff(ids, prepend=-1) - 1).tolist()]:
            while x > 127:
                out.append(x & 127 | 128)
                x >>= 7
            out.append(x)
    return bytes(out)


def decode(blob):
    b = np.frombuffer(blob, np.uint8)
    end = np.flatnonzero(b < 128)
    start = np.concatenate([[0], end[:-1] + 1])
    v = np.zeros(len(end), np.int64)
    for k in range(int((end - start).max()) + 1):
        m = start + k <= end
        v[m] += (b[start[m] + k].astype(np.int64) & 127) << (7 * k)
    i = 0
    while i < len(v):
        n = int(v[i])
        yield np.cumsum(v[i + 1:i + 1 + n] + 1) - 1
        i += 1 + n


def strings():
    return [x for f in ("function_strings.txt.xz", "gtdb/function_strings_more.txt.xz") for x in released(f).decode().split("\n")[:-1]]


def main200_sets():
    """{genome: its function strings} for the 200-organism comparison (main200_rebuild.py with MAIN200_RELEASED=1)."""
    s = strings()
    sets = list(decode(released("main200_function_sets.bin.xz")))
    ids = main200_genomes()
    assert len(ids) == len(sets)
    return {g: [s[i] for i in x] for g, x in zip(ids, sets)}


# ------------------------------------------------------------------ unpack
_S = None


def _write_set(job):
    uid, path, want, ids = job
    f = [_S[i] for i in ids]
    if digest(f) != want:
        return uid, "wrong digest"
    if os.path.exists(path):
        with gzip.open(path, "rt") as fh:
            return uid, "there" if digest(x for x in fh.read().split("\n") if x) == want else "an existing file differs"
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(f"{path}.{os.getpid()}.tmp", "wt") as fh:
        fh.write("".join(x + "\n" for x in sorted(f)))
    os.replace(f"{path}.{os.getpid()}.tmp", path)
    return uid, "written"


def cmd_unpack(a):
    global _S
    os.makedirs(OUT, exist_ok=True)     # the unit lists give their function sets relative to this folder
    for name, place in PLACES.items():
        print("written" if write(os.path.join(*place), released(name)) else "there  ", os.path.join(*place))
    # neighbor lists as p10k_vote_strings.py reads them, with the digests that tie them to the plan
    for sub, to in (("", MM), ("gtdb/", GT)):
        hoods, plan = json.loads(released(sub + "neighbors.json.xz")), json.loads(released(sub + "plan.json.xz"))["organisms"]
        write(os.path.join(to, "vote", "hoods.pkl"),
              pickle.dumps({g: {k: {"reps": h["reps"], "nb": [(x, w) for x, w in h["nb"]]} for k, h in v.items()} for g, v in hoods.items()}))
        write(os.path.join(to, "vote", "arms.json"), json.dumps(
            {"organisms": {g: {k: {"union_digest": x["fn_digest"]} for k, x in o["arms"].items() if x.get("fn_digest")}
                           for g, o in plan.items()}}).encode())
    # templates, against the SHA-256 sums in edits.json
    sums = {f: x["sha256"] for f, x in json.loads(released("templates_curated_edits.json.xz"))["files"].items()}
    with tarfile.open(os.path.join(REL, "templates_curated_v7.0.tar.xz")) as t:
        for m in t.getmembers():
            blob = t.extractfile(m).read()
            assert hashlib.sha256(blob).hexdigest() == sums[os.path.basename(m.name)], m.name
            print("written" if write(os.path.join(TPL, m.name), blob) else "there  ", os.path.join(TPL, m.name))
    with tarfile.open(os.path.join(REL, "main200_weights.tar.xz")) as t:
        n = sum(write(os.path.join(DATA, "main", "weights", os.path.basename(m.name)), t.extractfile(m).read()) for m in t.getmembers() if m.isfile())
        print("weights of the 200-organism arms written:", n)
    # the voting code at its pinned commit
    fs = os.path.join(RUN, f"pin_fv_{FS_COMMIT}", "function_strings.py")
    if not os.path.exists(fs):
        r = subprocess.run(["git", "-C", HERE, "show", f"{FS_COMMIT}:function_strings.py"], capture_output=True)
        if r.returncode == 0:
            write(fs, r.stdout)
        else:
            print("function_strings.py is missing (needed only by `vote`): git fetch origin fv-strings, then unpack again")
    # every model's function set
    units, more, _S = json.loads(released("units.json.xz")), json.loads(released("gtdb/units.json.xz")), strings()
    order, new = unit_order(units), unit_order({u: x for u, x in more.items() if u not in units})
    sets = dict(zip(order, decode(released("panel_function_sets.bin.xz")), strict=True))
    sets.update(zip(new, decode(released("gtdb/panel_function_sets.bin.xz")), strict=True))
    jobs = {os.path.normpath(os.path.join(OUT, x["fnset"])): (u, x["digest"]) for t in (units, more) for u, x in t.items()}
    jobs = [(u, path, want, sets[u]) for path, (u, want) in jobs.items()]
    c, bad = collections.Counter(), []
    with mp.get_context("fork").Pool(a.workers) as pool:
        for u, r in pool.imap_unordered(_write_set, jobs, chunksize=100):
            c[r] += 1
            bad += [u] if r not in ("written", "there") else []
    print("function sets:", dict(c), "of", len(jobs), "files for", len(sets), "models", bad[:5])
    sys.exit(bool(bad))


# ------------------------------------------------------------------ vote
def cmd_vote(a):
    sys.path.insert(0, HERE)
    import p10k_vote_strings as VS
    out, home, sub = os.path.join(RUN, "vote_strings_check"), *((GT, "gtdb/") if a.masks == "gtdb" else (MM, ""))
    if os.path.exists(os.path.join(out, "arms.json")) and not a.compare_only:
        sys.exit(f"{out}/arms.json exists: move it away first, or compare it with --compare-only")
    if a.records:
        make, k = VS.F.FunctionStore, {"dirs": (os.path.abspath(a.records),), "index": os.path.join(os.path.abspath(a.records), "index.sqlite")}
        os.makedirs(a.records, exist_ok=True)
        if not a.compare_only:
            H = pickle.load(open(os.path.join(home, "vote", "hoods.pkl"), "rb"))
            gids = sorted({str(x) for v in H.values() for h in v.values() for x in [*h["reps"], *(g for g, _ in h["nb"])]})
            make(**k, fetch_dir=k["dirs"][0]).ensure(gids, fetch=True, workers=2, parse_workers=min(8, a.workers), strict=True)
            VS.F.FunctionStore = lambda **x: make(**{**x, **k})
    if not a.compare_only:
        VS.VD, VS.OUT = os.path.join(home, "vote"), out
        VS.cmd_vote(argparse.Namespace(limit=None, workers=a.workers))
    new = json.load(open(os.path.join(out, "arms.json")))["organisms"]
    old = json.loads(released(sub + "vote_arms.json.xz"))["organisms"]
    arms = [(g, k) for g, v in old.items() for k in v]
    diff = [(g, k) for g, k in arms if (new.get(g, {}).get(k) or {}).get("digest") != old[g][k]["digest"]]
    print(f"{len(arms) - len(diff)} of {len(arms)} arms have the released function set; different: {diff[:10]}")
    sys.exit(bool(diff))


# ------------------------------------------------------------------ compare
def flat(x, p=""):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from flat(v, f"{p}/{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from flat(v, f"{p}/{i}")
    else:
        yield p, x


def cmd_compare(a):
    rd = lambda t: {(r["genome_id"], r["arm"]): r for r in csv.DictReader(t)}  # noqa: E731
    sub = "gtdb/" if a.masks == "gtdb" else ""
    new, old = rd(open(os.path.join(a.res, "cells.csv"))), rd(released(sub + "cells.csv.xz").decode().splitlines())
    num = lambda x, y: x == y or (x and y and _close(x, y))  # noqa: E731
    bad = [k for k in old if k not in new or any(not num(new[k].get(c, ""), v) for c, v in old[k].items())]
    print(f"cells.csv: {len(old) - len(bad)} of {len(old)} cells equal; extra {len(set(new) - set(old))}; different {bad[:5]}")
    for f in ("summary.json", "steps.json", "baselines.json", "context.json", "unnamed.json"):
        p = os.path.join(a.res, f)
        if not os.path.exists(p):
            print(f"{f}: not there")
            continue
        n, o = dict(flat(json.load(open(p)))), dict(flat(json.loads(released(sub + f))))
        d = {k for k in n.keys() | o.keys() if n.get(k) != o.get(k)}
        nums = [abs(n[k] - o[k]) for k in d if all(isinstance(q.get(k), (int, float)) for q in (n, o))]
        other = [k for k in d if not all(isinstance(q.get(k), (int, float)) for q in (n, o))]
        print(f"{f}: {len(o)} values, {len(d)} not identical, largest difference {max(nums, default=0):.2g}; not numbers: {other[:5]}")
    sys.exit(bool(bad))


def _close(x, y):
    try:
        return math.isclose(float(x), float(y), rel_tol=1e-9, abs_tol=1e-12)
    except ValueError:
        return False


# ------------------------------------------------------------------ pack
def _read(path):
    with gzip.open(path, "rt") as fh:
        return [x for x in fh.read().split("\n") if x]


def _genome(g):
    import gf_core as G
    return g, sorted(G.function_set(G.source_genome(g)))


def cmd_pack(a):
    sys.path.insert(0, HERE)
    import gf_core as G
    units = json.load(open(os.path.join(RUN, UNITS)))
    order, gen = unit_order(units), main200_genomes()
    with mp.get_context("spawn").Pool(a.workers) as pool:
        sets = pool.map(_read, [os.path.join(OUT, units[u]["fnset"]) for u in order], chunksize=100)
        main = dict(pool.map(_genome, gen, chunksize=20))
    for u, s in zip(order, sets):
        assert digest(s) == units[u]["digest"] and len(set(s)) == len(s), u
    n = 0
    for g, o in json.load(open(os.path.join(DATA, "main", "plan.json")))["organisms"].items():
        for k, x in o["arms"].items():
            if x.get("reps"):
                assert G.fn_digest(set().union(*(main[str(r)] for r in x["reps"]))) == x["fn_digest"], (g, k)
                n += 1
    print(len(order), "units;", len(gen), "genomes of the 200-organism comparison,", n, "arms: all digests as recorded")
    c = collections.Counter(x for s in [*sets, *main.values()] for x in s)
    names = sorted(c, key=lambda x: (-c[x], x))
    rank = {x: i for i, x in enumerate(names)}
    blobs = {"function_strings.txt.xz": "".join(x + "\n" for x in names).encode(),
             "panel_function_sets.bin.xz": encode([rank[x] for x in s] for s in sets),
             "main200_function_sets.bin.xz": encode([rank[x] for x in main[g]] for g in gen)}
    for f, b in blobs.items():
        with open(os.path.join(REL, f), "wb") as fh:
            fh.write(lzma.compress(b, preset=9 | lzma.PRESET_EXTREME))
        print(f, len(b), "->", os.path.getsize(os.path.join(REL, f)))

    def plain(t):
        t.uid = t.gid = t.mtime = 0
        t.uname = t.gname = ""
        return t
    with tarfile.open(os.path.join(REL, "main200_weights.tar.xz"), "w:xz", preset=9) as t:
        W = os.path.join(DATA, "main", "weights")
        for f in sorted(os.listdir(W)):
            t.add(os.path.join(W, f), arcname=f"weights/{f}", filter=plain)


def _xz(job):
    f, b = job
    with open(os.path.join(REL, "gtdb", f), "wb") as fh:
        fh.write(lzma.compress(b, preset=9))
    return f"{f} {len(b)} -> {os.path.getsize(os.path.join(REL, 'gtdb', f))}"


def cmd_pack_gtdb(a):
    os.makedirs(os.path.join(REL, "gtdb"), exist_ok=True)
    raw = lambda *p: open(os.path.join(*p), "rb").read()  # noqa: E731
    res = os.path.join(RUN, "scores_gtdb")
    units, old = json.loads(raw(RUN, GUNITS)), json.loads(released("units.json.xz"))
    order = unit_order({u: x for u, x in units.items() if u not in old})
    with mp.get_context("spawn").Pool(a.workers) as pool:
        sets = pool.map(_read, [os.path.join(OUT, units[u]["fnset"]) for u in order], chunksize=100)
        for u, s in zip(order, sets):
            assert digest(s) == units[u]["digest"] and len(set(s)) == len(s), u
        rank = {x: i for i, x in enumerate(released("function_strings.txt.xz").decode().split("\n")[:-1])}
        c = collections.Counter(x for s in sets for x in s if x not in rank)
        names = sorted(c, key=lambda x: (-c[x], x))
        rank.update({x: len(rank) + i for i, x in enumerate(names)})
        hoods = pickle.loads(raw(GT, "vote", "hoods.pkl"))
        hoods = {g: {k: {"reps": h["reps"], "nb": [[x, round(w, 9)] for x, w in h["nb"]]} for k, h in v.items()} for g, v in hoods.items()}
        J = lambda x: json.dumps(x, separators=(",", ":")).encode()  # noqa: E731
        jobs = [("function_strings_more.txt.xz", "".join(x + "\n" for x in names).encode()),
                ("panel_function_sets.bin.xz", encode([rank[x] for x in s] for s in sets)), ("neighbors.json.xz", J(hoods)),
                ("gtdb_names.json.xz", J(dict(sorted(json.loads(raw(GT, "gtdb_names.json")).items())))),
                ("plan.json.xz", raw(GT, "plan.json")), ("selections_16s.json.xz", raw(GT, "selections_16s_deep5000.json")),
                ("units.json.xz", raw(RUN, GUNITS)), ("vote_arms.json.xz", raw(RUN, "vote_strings_gtdb", "arms.json")),
                ("cells.csv.xz", raw(res, "cells.csv"))]
        print(len(order), "models that the earlier masks do not have;", len(names), "new strings")
        for x in pool.imap_unordered(_xz, jobs):
            print(x)
    for f in ("summary", "steps", "baselines", "baselines_ncbi_draws", "context", "unnamed", "against_ncbi_masks"):
        with open(os.path.join(REL, "gtdb", f + ".json"), "wb") as fh:
            fh.write(raw(res, f + ".json"))
    with open(os.path.join(REL, "gtdb", "unusable.txt"), "wb") as fh:
        fh.write(raw(res, "unusable.txt"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("unpack", "vote", "compare", "pack", "pack-gtdb"))
    ap.add_argument("--masks", choices=("gtdb", "mm"), default="gtdb", help="vote, compare: which masks")
    ap.add_argument("res", nargs="?", help="compare: folder of the scores")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--records", help="vote: folder for the genomes' function records and their index (about 8 GB); missing ones are fetched")
    ap.add_argument("--compare-only", action="store_true", help="vote: only compare a finished vote")
    a = ap.parse_args()
    {"unpack": cmd_unpack, "vote": cmd_vote, "compare": cmd_compare, "pack": cmd_pack, "pack-gtdb": cmd_pack_gtdb}[a.cmd](a)
