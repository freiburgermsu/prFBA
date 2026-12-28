"""mag_pipeline.step7_headers: correct the header fields of a run's step-7 genomes in place, after showing that the
corrected files are byte for byte what a rebuild with today's code writes.

Why. Production's step-7 genomes (salterns, 12-15) were written by the converter of before its 12-16 fix
(codiffusion bvbrc_to_kbase_genome 066f41f1; today f6740bc0: domain and ranks from the NCBI taxonomy). Their gene
content is what a rebuild writes; their header fields (taxonomy, scientific_name, domain, warnings) are not: in
R2_restored_D_shore 409 of 1,281 say Bacteria for an archaeal genome. Andrew, 2026-12-28 ~1:10 AM CST (MAG pipeline
session): "yes proceed with the rewrite, after demonstrating that it exactly reproduces the results as if the samples
were rebuilt."

Commands (~/Documents/py_venv/bin/python -m mag_pipeline.step7_headers ...):

  check   --run-dir RUN --out DIR [--workers N] [--keys N] [--scratch DIR]
      Writes nothing under RUN. For every built key of RUN's fragments/synth (progress.json entries):
      1. a rebuild of the key with this process's code, from RUN's own selection record (fragments.canonical_record,
         synth.build: what fragments.build_genomes would run), in a scratch directory (default /dev/shm), deleted
         after the comparison. The caches are only read: a key whose rebuild would fetch (a source genome or its
         gene DNA missing from the caches) or would build other content (a source genome changed since RUN's build,
         by the step-7 reuse rules: source digest, cache file and gene-DNA file times) is skipped with the reason;
      2. the corrected files: RUN's genome file and genome object with exactly the header fields (HEADER) set to the
         rebuild's values, serialized with the file's own formatting (the old bytes must round-trip byte for byte),
         and the rebuild's taxonomy record (taxonomies/<key>.json);
      3. the comparison: status 'equal' when the corrected genome file and genome object have the rebuild's sha256,
         the provenance files are equal as JSON (their key order is not stable between builds) and the manifest
         entries agree outside the paths, times and the two header copies; else 'differs' (what differs is listed).
      Out: DIR/<run name>.check.jsonl.gz (one line per key, with the new taxonomy record's bytes) and
      DIR/<run name>.check.json (counts, the build code's sha256, the converter's).
  apply   --run-dir RUN --check FILE --journal FILE
      Only keys whose check status is 'equal'. Per file (genome, genome object, taxonomy record): the file must
      still have the sha256 the check read (or already the new one: a resumed apply), the corrected bytes are made
      again from it and must have the check's new sha256; the journal line (old and new sha256, size, mtime, the
      old header fields, the old taxonomy record's bytes) is written and fsynced before the file is replaced:
      hidden sibling, fsync, the original mtime set on it (step-7 reuse reads the genome file's mtime as its build
      time), os.replace, directory fsync. A file whose sha256 is neither is refused (left as it is, reported).
      Then progress.json and manifest.json get the new sha256 and size of each stamped file and the entries'
      taxonomy / scientific_name copies, each written durably once; synth/header_fix.json and the manifest's
      _meta.header_fix record the pass (converter, build code, check and journal sha256). summary.json's code
      record is not touched: it describes the build. Hard links: os.replace gives the file a new inode, so a run
      that hard-linked the old file keeps the old bytes (counted as linked_elsewhere).
  restore --run-dir RUN --journal FILE
      The reverse, from the journal: every file back to its recorded old sha256 (made from the file on disk and the
      old header fields, checked), stamps and copies back.
  verify  --run-dir RUN --check FILE
      Every 'equal' key: the files on disk have the check's new sha256 (the rebuild's), the stamps in progress.json
      and manifest.json match the files, the header copies are the rebuild's.
  spot    --run-dir RUN --n N [--seed S] [--out FILE]
      For a run whose step 7 linked genomes from another run (--reuse-from): N random linked keys (seeded by the
      run name) rebuilt in scratch and compared byte for byte with the linked files (genome, genome object,
      taxonomy record; provenance as JSON). Exit 0 only when all are equal (Andrew 2026-12-28 1:15 AM CST via
      taxfold: rebuild about 20 reused genomes per sample and compare).

Times are US Central.
"""
from __future__ import annotations

import argparse
import base64
import concurrent.futures as cf
import contextlib
import gzip
import hashlib
import json
import os
import random
import shutil
import sys
import time

from . import common as C
from . import fragments as FR

VERSION = 1
HEADER = ("taxonomy", "scientific_name", "domain", "warnings")
ENTRY_COPIES = ("taxonomy", "scientific_name")
FORMATS = ({}, {"indent": 2}, {"indent": 4}, {"indent": 1})
#: manifest-entry fields a rebuild may change without the genome changing: paths, times, the two header copies, and
#: what fragments.build_genomes adds after the build (files, refs, reuse record, fetch errors of a fetch the check
#: does not make)
ENTRY_VOLATILE = ("attempted", "files", "genome_path", "provenance_path", "genome_object_path", "selected_refs",
                  "missing_refs", "reused_from", "fetch_errors", "quarantined") + ENTRY_COPIES
DEFAULT_SCRATCH = "/dev/shm/magp_step7_headers"
ABSENT = "__absent__"


# --------------------------------------------------------------------------------------------- bytes and headers
def _sha(b):
    return hashlib.sha256(b).hexdigest()


def _read(path):
    with open(path, "rb") as fh:
        return fh.read()


def json_format(text):
    """(obj, kw): the json.dumps keyword set that writes text back byte for byte; kw None when none does."""
    obj = json.loads(text)
    for kw in FORMATS:
        if json.dumps(obj, **kw) == text:
            return obj, kw
    return obj, None


def header_of(obj):
    """{field: value or ABSENT} of HEADER in a genome dict."""
    return {f: obj.get(f, ABSENT) for f in HEADER}


def with_header(obj, header):
    """obj with the HEADER fields set to header's (ABSENT removes one); other fields and their order unchanged."""
    out = dict(obj)
    for f in HEADER:
        v = header.get(f, ABSENT)
        if v == ABSENT:
            out.pop(f, None)
        else:
            out[f] = v
    return out


def corrected_bytes(old_bytes, header):
    """(bytes, kw) of the file old_bytes with header's fields; (None, None) when old_bytes do not round-trip."""
    obj, kw = json_format(old_bytes.decode())
    if kw is None:
        return None, None
    return json.dumps(with_header(obj, header), **kw).encode(), kw


def _b64(b):
    return None if b is None else base64.b64encode(gzip.compress(b, mtime=0)).decode()


def _unb64(s):
    return None if s is None else gzip.decompress(base64.b64decode(s))


# ----------------------------------------------------------------------------------------------- the run's files
def _synth(run):
    return FR.paths(run)["synth"]


def key_rels(key, entry):
    """{role: path under synth/}: the two stamped files whose headers change, and the taxonomy record."""
    return {"genome": entry.get("genome_file") or f"{key}.json",
            "genome_object": os.path.join("genome_objects", f"{key}.json"),
            "taxonomy": os.path.join("taxonomies", f"{key}.json")}


def load_run(run):
    """{run, synth, sample, sel, groups, progress, entries, digests, conflicts, store}."""
    run = os.path.abspath(run)
    P = FR.paths(run)
    if os.path.exists(P["progress_log"]):
        raise RuntimeError(f"{P['progress_log']} exists: step 7 did not finish its build here")
    prog = C.read_json(P["progress"])
    sel = C.read_json(P["selection"])
    sel.pop("_meta", None)
    sample = C.read_json(P["pool_json"])["sample"]
    return {"run": run, "synth": P["synth"], "sample": sample, "sel": sel,
            "groups": FR.group_by_key(sel, sample), "progress": prog,
            "entries": dict(prog.get("entries") or {}), "digests": dict(prog.get("digests") or {}),
            "conflicts": set(prog.get("conflicts") or []), "store": C.GENE_SEQS_STORE or None}


def build_code():
    """{module: sha256} of the code that writes a step-7 genome's bytes (fragments.BUILD_CODE + the converter)."""
    return FR._build_code(C.code_provenance())


# ------------------------------------------------------------------------------------------------------ rebuild
def source_problem(gids, entry, digests, conflicts, built_ns, store, memo):
    """'' when a rebuild of these sources builds what the old build did and fetches nothing, else the reason
    (fragments._try_reuse's source rules, plus: nothing a rebuild would fetch)."""
    gd = (entry or {}).get("gene_dna") or {}
    if (gd.get("store") or None) != store:
        return "gene-DNA store differs"
    in_store = {g: (v or {}).get("in_store") for g, v in (gd.get("sources") or {}).items()}
    for g in gids:
        if g in conflicts or not digests.get(g):
            return f"source digest of {g} not recorded"
        p = os.path.join(C.GENOME_CACHE, f"{g}.json")
        if not os.path.isfile(p):
            return f"source genome {g} not in the genome cache (a rebuild would fetch it)"
        if os.stat(p).st_mtime_ns > built_ns:
            return f"source genome {g} cache file written since the build"
        if store:
            sp = os.path.join(store, f"{g}.json.gz")
            have = os.path.exists(sp)
            if have and os.stat(sp).st_mtime_ns > built_ns:
                return f"gene DNA of {g} written since the build"
            if not have:
                return f"gene DNA of {g} not in the store (a rebuild would fetch it)"
            if in_store.get(g) is False:
                return f"gene DNA of {g} is in the store now, not at the build"
        if g not in memo:
            memo[g] = FR._source_digest(g)
        if memo[g] != digests[g]:
            return f"source genome {g} changed since the build"
    return ""


@contextlib.contextmanager
def no_fetch():
    """synth.build without network: the genome cache and gene-DNA store are only read (source_problem has checked
    that both hold every source, so nothing is missing; were one missing, it would be built without it)."""
    from . import gene_seqs as G
    from . import refs as R
    from . import synth as SY
    saved = (SY._ensure_cached, G.ensure)

    def cached(gids):
        return {g: "not in the genome cache (no fetch in step7_headers)" for g in gids
                if not os.path.exists(R.genome_path(g))}

    def ensure(store, gids, **kw):
        return {str(g): "not in the gene-DNA store (no fetch in step7_headers)" for g in gids
                if not os.path.exists(G.store_path(store, g))}
    SY._ensure_cached, G.ensure = cached, ensure
    try:
        yield
    finally:
        SY._ensure_cached, G.ensure = saved


def rebuild(key, rec, scratch):
    """(entry, {role: bytes}, provenance dict) of a fresh build of one key in scratch/<key> (removed after)."""
    from . import synth as SY
    d = os.path.join(scratch, key)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    try:
        with no_fetch():
            e, _dig, _conf = FR._try_build(SY.build, key, rec, d)
        out, prov = {}, None
        if e.get("status") == FR.BUILT:
            for role, rel in key_rels(key, e).items():
                p = os.path.join(d, rel)
                out[role] = _read(p) if os.path.isfile(p) else None
            pp = os.path.join(d, e.get("provenance_file") or os.path.join("provenance", f"{key}.json"))
            prov = C.read_json(pp) if os.path.isfile(pp) else None
        return e, out, prov
    finally:
        shutil.rmtree(d, ignore_errors=True)


def entry_diff(old, new):
    """Sorted manifest-entry fields that differ outside ENTRY_VOLATILE (gene_dna compared without its paths)."""
    def norm(e):
        e = {k: v for k, v in (e or {}).items() if k not in ENTRY_VOLATILE}
        return json.loads(json.dumps(e, sort_keys=True, default=str))
    a, b = norm(old), norm(new)
    return sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))


# ------------------------------------------------------------------------------------------------------- check
_W = {}


def _winit(run, scratch):
    _W.update(load_run(run), scratch=os.path.join(scratch, f"w{os.getpid()}"), memo={})
    os.makedirs(_W["scratch"], exist_ok=True)


def check_key(key):
    """One check line (module docstring, check)."""
    W = _W
    e = W["entries"][key]
    rels = key_rels(key, e)
    synth = W["synth"]
    line = {"key": key}
    files = e.get("files") or {}
    try:
        old = {r: (_read(os.path.join(synth, p)) if os.path.isfile(os.path.join(synth, p)) else None)
               for r, p in rels.items()}
        for role in ("genome", "genome_object"):
            if old[role] is None:
                return dict(line, status="skipped", reason=f"{role} file missing")
            st = files.get(role) or {}
            if st.get("sha256") != _sha(old[role]):
                return dict(line, status="skipped", reason=f"{role} file differs from its build stamp")
        rec = FR.canonical_record(W["groups"][key], W["sel"]) if key in W["groups"] else None
        if rec is None:
            return dict(line, status="skipped", reason="key not in the selection")
        want = [str(s["genome_id"]) for s in rec["selected"]]
        if sorted(want) != sorted(str(g) for g in e.get("genomes") or []):
            return dict(line, status="skipped", reason="built from other references than selected")
        built = os.stat(os.path.join(synth, rels["genome"])).st_mtime_ns
        why = source_problem(want, e, W["digests"], W["conflicts"], built, W["store"], W["memo"])
        if why:
            return dict(line, status="skipped", reason=why)
        ne, nb, nprov = rebuild(key, rec, W["scratch"])
        if ne.get("status") != FR.BUILT:
            return dict(line, status="differs", reason=f"rebuild status {ne.get('status')}: {ne.get('error')}")
        res, diffs = {}, []
        hdr_new = {}
        for role in ("genome", "genome_object"):
            if nb.get(role) is None:
                diffs.append(f"{role}: rebuild wrote none")
                continue
            hdr_new[role] = header_of(json.loads(nb[role]))
            cb, kw = corrected_bytes(old[role], hdr_new[role])
            if cb is None:
                return dict(line, status="no_roundtrip", reason=f"{role} file does not round-trip its formatting")
            res[role] = {"old_sha256": _sha(old[role]), "old_size": len(old[role]),
                         "new_sha256": _sha(cb), "new_size": len(cb), "rebuild_sha256": _sha(nb[role]),
                         "kw": kw, "header_old": header_of(json.loads(old[role])), "header_new": hdr_new[role],
                         "unchanged": cb == old[role]}
            if cb != nb[role]:
                diffs.append(f"{role}: corrected != rebuild")
        tb = nb.get("taxonomy")
        res["taxonomy"] = {"old_sha256": _sha(old["taxonomy"]) if old["taxonomy"] is not None else None,
                           "old_size": len(old["taxonomy"]) if old["taxonomy"] is not None else None,
                           "new_sha256": _sha(tb) if tb is not None else None,
                           "new_size": len(tb) if tb is not None else None,
                           "unchanged": tb == old["taxonomy"], "new_b64": _b64(tb)}
        if tb is None:
            diffs.append("taxonomy: rebuild wrote none")
        op = os.path.join(synth, e.get("provenance_file") or os.path.join("provenance", f"{key}.json"))
        if (C.read_json(op) if os.path.isfile(op) else None) != nprov:
            diffs.append("provenance differs as JSON")
        ed = entry_diff(e, ne)
        if ed:
            diffs.append("entry fields differ: " + ",".join(ed))
        return dict(line, status="differs" if diffs else "equal", diffs=diffs, files=res,
                    entry_old={k: e.get(k) for k in ENTRY_COPIES}, entry_new={k: ne.get(k) for k in ENTRY_COPIES})
    except Exception as exc:                          # noqa: BLE001 - reported per key, never silent
        return dict(line, status="error", reason=f"{type(exc).__name__}: {str(exc)[:300]}")


def check(run, out_dir, *, workers=8, keys=None, scratch=DEFAULT_SCRATCH, only=None):
    """Run check_key over the run's built keys (only: an explicit key list); returns the counts record."""
    R = load_run(run)
    name = os.path.basename(R["run"])
    todo = sorted(k for k, e in R["entries"].items() if (e or {}).get("status") == FR.BUILT)
    if only is not None:
        todo = [k for k in todo if k in set(only)]
    if keys:
        todo = todo[:keys]
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, f"{name}.check.jsonl.gz")
    code0 = build_code()
    t0 = time.time()
    counts, reasons, diffs = {}, {}, {}
    tmp = out + ".tmp"
    with gzip.open(tmp, "wt") as fh, cf.ProcessPoolExecutor(max_workers=max(1, workers), initializer=_winit,
                                                           initargs=(R["run"], scratch)) as ex:
        for i, line in enumerate(ex.map(check_key, todo, chunksize=4)):
            fh.write(json.dumps(line, sort_keys=True) + "\n")
            st = line["status"]
            counts[st] = counts.get(st, 0) + 1
            if line.get("reason"):
                r = line["reason"].split(" (")[0]
                reasons[r] = reasons.get(r, 0) + 1
            for d in line.get("diffs") or []:
                diffs[d] = diffs.get(d, 0) + 1
            if (i + 1) % 500 == 0:
                C.log(f"{name}: {i + 1}/{len(todo)} keys checked, {time.time() - t0:.0f} s", "step7_headers")
    os.replace(tmp, out)
    rec = {"version": VERSION, "run": R["run"], "sample": R["sample"], "n_built": len(todo), "counts": counts,
           "skip_reasons": reasons, "diffs": diffs, "wall_s": round(time.time() - t0, 1), "workers": workers,
           "check_file": out, "check_sha256": C.sha256_file(out), "build_code": code0,
           "build_code_same_at_end": build_code() == code0, "converter_path": _converter_path(),
           "recorded": C.now_ct()}
    C.write_json(os.path.join(out_dir, f"{name}.check.json"), rec)
    return rec


def _converter_path():
    import build_synthetic_genomes as BSG
    return os.path.abspath(BSG.KB.__file__)


def read_lines(path):
    with gzip.open(path, "rt") as fh:
        return [json.loads(x) for x in fh if x.strip()]


# ------------------------------------------------------------------------------------------------ apply / restore
def _fsync_dir(path):
    fd = os.open(path, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def replace_keep_mtime(path, data, mtime_ns=None):
    """Write data onto path durably (hidden sibling, fsync, os.replace); the file keeps mtime_ns (default: the
    current file's). Returns whether the old inode had other links."""
    C.check_writable(path)
    st = os.stat(path) if os.path.exists(path) else None
    d, base = os.path.split(path)
    tmp = os.path.join(d, f".{base}.hdrtmp.{os.getpid()}")
    with open(tmp, "wb") as fh:
        fh.write(data)
        fh.flush()
        os.fsync(fh.fileno())
    m = mtime_ns if mtime_ns is not None else (st.st_mtime_ns if st else None)
    if m is not None:
        os.utime(tmp, ns=(st.st_atime_ns if st else m, m))
    os.replace(tmp, path)
    return bool(st and st.st_nlink > 1)


def _write_json_like(path, obj, ref_text):
    """Write obj durably with the formatting of ref_text (the file's current bytes) when that round-trips."""
    _, kw = json_format(ref_text)
    data = json.dumps(obj, **(kw if kw is not None else {"indent": 1})).encode()
    replace_keep_mtime(path, data, mtime_ns=time.time_ns())
    _fsync_dir(os.path.dirname(path))


def _stamp_update(R, key, role_sha, copies):
    """progress and manifest entries of key: files[role] sha256/size and the header copies."""
    for ent in (R["entries"].get(key), R["manifest"].get(key)):
        if not ent:
            continue
        for role, (sha, size) in role_sha.items():
            if role in (ent.get("files") or {}):
                ent["files"][role]["sha256"], ent["files"][role]["size"] = sha, size
        for k, v in copies.items():
            if k in ent:
                ent[k] = v


def _load_for_write(run):
    R = load_run(run)
    P = FR.paths(R["run"])
    R["progress_text"] = _read(P["progress"]).decode()
    R["manifest_text"] = _read(P["manifest"]).decode()
    R["manifest"] = json.loads(R["manifest_text"])
    R["P"] = P
    return R


def _save_stamps(R, record):
    prog = json.loads(R["progress_text"])
    prog["entries"] = R["entries"]
    _write_json_like(R["P"]["progress"], prog, R["progress_text"])
    man = R["manifest"]
    man.setdefault("_meta", {})["header_fix"] = record
    _write_json_like(R["P"]["manifest"], man, R["manifest_text"])
    C.write_json(os.path.join(R["synth"], "header_fix.json"), record)


def apply(run, check_file, journal):
    """Module docstring, apply. Returns the counts record."""
    R = _load_for_write(run)
    synth = R["synth"]
    lines = [x for x in read_lines(check_file) if x["status"] == "equal"]
    if os.path.realpath(os.path.dirname(os.path.abspath(check_file))) == os.path.realpath(synth):
        raise ValueError("the check file must not live in the run's synth/")
    n = {"keys": len(lines), "written": 0, "already": 0, "unchanged": 0, "refused": 0, "linked_elsewhere": 0}
    refused = []
    os.makedirs(os.path.dirname(os.path.abspath(journal)), exist_ok=True)
    t0 = time.time()
    with open(journal, "a") as jf:
        for i, x in enumerate(lines):
            key = x["key"]
            e = R["entries"].get(key)
            rels = key_rels(key, e or {})
            role_sha, plan, bad = {}, [], None
            for role in ("genome", "genome_object", "taxonomy"):
                f = x["files"][role]
                p = os.path.join(synth, rels[role])
                cur = _read(p) if os.path.isfile(p) else None
                cur_sha = _sha(cur) if cur is not None else None
                if role == "taxonomy":
                    new = _unb64(f["new_b64"])
                else:
                    new = None
                    if cur_sha == f["old_sha256"]:
                        new, _ = corrected_bytes(cur, f["header_new"])
                if cur_sha == f["new_sha256"]:
                    plan.append((role, p, None, cur_sha))
                elif cur_sha == f["old_sha256"] and new is not None and _sha(new) == f["new_sha256"]:
                    plan.append((role, p, new, cur_sha))
                else:
                    bad = f"{role}: sha256 {cur_sha} is neither the checked old nor new one"
                    break
            if bad:
                n["refused"] += 1
                refused.append({"key": key, "why": bad})
                continue
            todo = [(role, p, new) for role, p, new, cur_sha in plan if new is not None
                    and _sha(new) != cur_sha]
            if todo:
                old_tax = None
                tp = os.path.join(synth, rels["taxonomy"])
                if os.path.isfile(tp) and any(r == "taxonomy" for r, _, _ in todo):
                    old_tax = _read(tp)
                jl = {"v": VERSION, "key": key, "t": C.now_ct(),
                      "files": {r: {k: x["files"][r].get(k) for k in ("old_sha256", "old_size", "new_sha256",
                                                                       "new_size", "kw", "header_old",
                                                                       "header_new")} for r in x["files"]},
                      "mtime_ns": {r: (os.stat(p).st_mtime_ns if os.path.exists(p) else None)
                                   for r, p, _ in todo},
                      "written": [r for r, _, _ in todo],
                      "old_taxonomy_b64": _b64(old_tax), "taxonomy_existed": os.path.isfile(tp),
                      "entry_old": x.get("entry_old"), "entry_new": x.get("entry_new")}
                jf.write(json.dumps(jl, sort_keys=True) + "\n")
                jf.flush()
                os.fsync(jf.fileno())
                for role, p, new in todo:
                    os.makedirs(os.path.dirname(p), exist_ok=True)
                    if replace_keep_mtime(p, new):
                        n["linked_elsewhere"] += 1
                n["written"] += 1
            elif all(new is None for _, _, new, _ in plan):
                n["already"] += 1
            else:
                n["unchanged"] += 1
            for role in ("genome", "genome_object"):
                f = x["files"][role]
                role_sha[role] = (f["new_sha256"], f["new_size"])
            _stamp_update(R, key, role_sha, x.get("entry_new") or {})
            if (i + 1) % 500 == 0:
                for d in ("", "genome_objects", "taxonomies"):
                    _fsync_dir(os.path.join(synth, d))
                C.log(f"{os.path.basename(R['run'])}: {i + 1}/{len(lines)} keys applied, {time.time() - t0:.0f} s",
                      "step7_headers")
    for d in ("", "genome_objects", "taxonomies"):
        if os.path.isdir(os.path.join(synth, d)):
            _fsync_dir(os.path.join(synth, d))
    record = {"version": VERSION, "pass": "apply", "applied": C.now_ct(), "counts": n, "refused": refused[:50],
              "check_file": os.path.abspath(check_file), "check_sha256": C.sha256_file(check_file),
              "journal": os.path.abspath(journal), "build_code": build_code(), "converter_path": _converter_path(),
              "why": "header fields (taxonomy, scientific_name, domain, warnings) set to what a rebuild with the "
                     "converter of 2026-12-16 writes; gene content unchanged (Andrew 2026-12-28)",
              "wall_s": round(time.time() - t0, 1)}
    _save_stamps(R, record)
    return record


def restore(run, journal):
    """Module docstring, restore. Returns the counts record."""
    R = _load_for_write(run)
    synth = R["synth"]
    with open(journal) as fh:
        jls = [json.loads(x) for x in fh if x.strip()]
    last = {}
    for jl in jls:
        last[jl["key"]] = jl
    n = {"keys": len(last), "restored": 0, "already": 0, "refused": 0}
    refused = []
    for key, jl in sorted(last.items()):
        e = R["entries"].get(key)
        rels = key_rels(key, e or {})
        plan, bad = [], None
        for role in ("genome", "genome_object"):
            f = jl["files"][role]
            p = os.path.join(synth, rels[role])
            cur = _read(p)
            if _sha(cur) == f["old_sha256"]:
                continue
            if _sha(cur) != f["new_sha256"]:
                bad = f"{role}: sha256 is neither the journal's new nor old one"
                break
            ob, _ = corrected_bytes(cur, f["header_old"])
            if ob is None or _sha(ob) != f["old_sha256"]:
                bad = f"{role}: the old bytes cannot be made again"
                break
            plan.append((p, ob))
        if bad:
            n["refused"] += 1
            refused.append({"key": key, "why": bad})
            continue
        tp = os.path.join(synth, rels["taxonomy"])
        tax_todo = None                            # None: leave it; b"": remove it; bytes: write them
        if "taxonomy" in (jl.get("written") or []):
            old_tax = _unb64(jl.get("old_taxonomy_b64"))
            if old_tax is not None:
                if not os.path.isfile(tp) or _read(tp) != old_tax:
                    tax_todo = old_tax
            elif not jl.get("taxonomy_existed") and os.path.isfile(tp):
                tax_todo = b""
        if plan or tax_todo is not None:
            for p, ob in plan:
                replace_keep_mtime(p, ob)
            if tax_todo == b"":
                os.unlink(tp)
            elif tax_todo is not None:
                replace_keep_mtime(tp, tax_todo)
            n["restored"] += 1
        else:
            n["already"] += 1
        _stamp_update(R, key, {r: (jl["files"][r]["old_sha256"], jl["files"][r]["old_size"])
                               for r in ("genome", "genome_object")}, jl.get("entry_old") or {})
    for d in ("", "genome_objects", "taxonomies"):
        if os.path.isdir(os.path.join(synth, d)):
            _fsync_dir(os.path.join(synth, d))
    record = {"version": VERSION, "pass": "restore", "restored_at": C.now_ct(), "counts": n,
              "refused": refused[:50], "journal": os.path.abspath(journal)}
    _save_stamps(R, record)
    return record


def verify(run, check_file):
    """Module docstring, verify. Returns {ok, counts, problems}."""
    R = load_run(run)
    man = C.read_json(FR.paths(R["run"])["manifest"])
    synth = R["synth"]
    probs, n = [], 0
    for x in read_lines(check_file):
        if x["status"] != "equal":
            continue
        n += 1
        key = x["key"]
        rels = key_rels(key, R["entries"][key])
        for role in ("genome", "genome_object", "taxonomy"):
            f = x["files"][role]
            p = os.path.join(synth, rels[role])
            sha = C.sha256_file(p) if os.path.isfile(p) else None
            want = f["new_sha256"]
            if role != "taxonomy" and want != f["rebuild_sha256"]:
                probs.append(f"{key} {role}: check's new sha256 is not the rebuild's")
            if sha != want:
                probs.append(f"{key} {role}: on disk {sha}, rebuild {want}")
                continue
            if role == "taxonomy":
                continue
            for where, ent in (("progress", R["entries"].get(key)), ("manifest", man.get(key))):
                st = ((ent or {}).get("files") or {}).get(role) or {}
                if st.get("sha256") != sha or st.get("size") != os.path.getsize(p):
                    probs.append(f"{key} {role}: {where} stamp does not match the file")
        for where, ent in (("progress", R["entries"].get(key)), ("manifest", man.get(key))):
            for k, v in (x.get("entry_new") or {}).items():
                if (ent or {}).get(k) != v:
                    probs.append(f"{key}: {where} {k} is not the rebuild's")
    return {"ok": not probs, "keys": n, "problems": probs[:100], "n_problems": len(probs)}


# --------------------------------------------------------------------------------------------------------- spot
def spot(run, n=20, seed=None, scratch=DEFAULT_SCRATCH):
    """Module docstring, spot. Returns {ok, n, keys: [{key, status, diffs}]}."""
    R = load_run(run)
    linked = sorted(k for k, e in R["entries"].items()
                    if (e or {}).get("status") == FR.BUILT and (e or {}).get("reused_from"))
    rng = random.Random(seed if seed is not None else os.path.basename(R["run"]))
    order = list(linked)
    rng.shuffle(order)
    pick, ineligible, memo = [], {}, {}
    for key in order:                     # only keys whose rebuild fetches nothing and builds the same sources
        if len(pick) >= n:
            break
        e = R["entries"][key]
        if key not in R["groups"]:
            ineligible["key not in the selection"] = ineligible.get("key not in the selection", 0) + 1
            continue
        want = [str(s["genome_id"]) for s in FR.canonical_record(R["groups"][key], R["sel"])["selected"]]
        built = os.stat(os.path.join(R["synth"], key_rels(key, e)["genome"])).st_mtime_ns
        why = source_problem(want, e, R["digests"], R["conflicts"], built, R["store"], memo)
        if why:
            r = why.split(" (")[0].split(" of ")[0]
            ineligible[r] = ineligible.get(r, 0) + 1
            continue
        pick.append(key)
    pick.sort()
    sc = os.path.join(scratch, f"spot{os.getpid()}")
    os.makedirs(sc, exist_ok=True)
    out = []
    try:
        for key in pick:
            e = R["entries"][key]
            rec = FR.canonical_record(R["groups"][key], R["sel"])
            ne, nb, nprov = rebuild(key, rec, sc)
            diffs = []
            if ne.get("status") != FR.BUILT:
                diffs.append(f"rebuild status {ne.get('status')}")
            else:
                for role, rel in key_rels(key, e).items():
                    p = os.path.join(R["synth"], rel)
                    cur = _read(p) if os.path.isfile(p) else None
                    if cur != nb.get(role):
                        diffs.append(f"{role} differs")
                pp = os.path.join(R["synth"], e.get("provenance_file") or "")
                if (C.read_json(pp) if os.path.isfile(pp) else None) != nprov:
                    diffs.append("provenance differs as JSON")
            out.append({"key": key, "status": "equal" if not diffs else "differs", "diffs": diffs})
    finally:
        shutil.rmtree(sc, ignore_errors=True)
    return {"ok": bool(out) and all(x["status"] == "equal" for x in out), "n_linked": len(linked), "n": len(out),
            "ineligible_seen": ineligible, "keys": out, "build_code": build_code(), "recorded": C.now_ct()}


# ---------------------------------------------------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m mag_pipeline.step7_headers", description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("check")
    a.add_argument("--run-dir", required=True)
    a.add_argument("--out", required=True)
    a.add_argument("--workers", type=int, default=8)
    a.add_argument("--keys", type=int)
    a.add_argument("--scratch", default=DEFAULT_SCRATCH)
    b = sub.add_parser("apply")
    b.add_argument("--run-dir", required=True)
    b.add_argument("--check", required=True)
    b.add_argument("--journal", required=True)
    c = sub.add_parser("restore")
    c.add_argument("--run-dir", required=True)
    c.add_argument("--journal", required=True)
    d = sub.add_parser("verify")
    d.add_argument("--run-dir", required=True)
    d.add_argument("--check", required=True)
    s = sub.add_parser("spot")
    s.add_argument("--run-dir", required=True)
    s.add_argument("--n", type=int, default=20)
    s.add_argument("--seed")
    s.add_argument("--out")
    s.add_argument("--scratch", default=DEFAULT_SCRATCH)
    x = ap.parse_args(argv)
    if x.cmd == "check":
        res = check(x.run_dir, x.out, workers=x.workers, keys=x.keys, scratch=x.scratch)
        ok = True
    elif x.cmd == "apply":
        res = apply(x.run_dir, x.check, x.journal)
        ok = res["counts"]["refused"] == 0
    elif x.cmd == "restore":
        res = restore(x.run_dir, x.journal)
        ok = res["counts"]["refused"] == 0
    elif x.cmd == "verify":
        res = verify(x.run_dir, x.check)
        ok = res["ok"]
    else:
        res = spot(x.run_dir, x.n, x.seed, x.scratch)
        ok = res["ok"]
        if x.out:
            C.write_json(x.out, res)
    print(json.dumps(res, indent=1, default=str))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
