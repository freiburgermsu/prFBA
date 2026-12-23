#!/usr/bin/env python
"""
function_strings.py -- the one place PrGR takes gene-content KEYS and per-genome annotation RECORDS
from: function strings (the RAST product text), the single functions inside them, and PGFam ids.

KEYS (KEYS = ("pgfam", "string", "role"))
  pgfam   BV-BRC global protein family id, 'PGF_########': the key every build used so far.
  string  the whole function string (product.strip()), e.g.
          'FMN adenylyltransferase (EC 2.7.7.2) / Riboflavin kinase (EC 2.7.1.26)'.
  role    each single function of the string: split with ModelSEED's rule (split_role), matched on
          ModelSEEDpy's normalize_role ('fmnadenylyltransferaseec2772'), and written back as a raw
          spelling, the most frequent one among the relatives a vote kept (FunctionStore.spell).
The rules are copies of function_maps.py (split_role, convert_to_search_role, EC_RE) and
ModelSEEDpy (normalize_role); tests/test_function_strings.py asserts they stay equal to both.

RECORDS: one gzipped JSON file per genome, <dir>/<genome_id>.json.gz, in one of two schemas.
  'fv1'       a BV-BRC genome: its own PATRIC CDS rows, read from the API. Written by the fv1
              fetcher and, for missing genomes, by FunctionStore.ensure(fetch=True), whose code is
              the fetcher's: the same query, paging and completeness checks, the same fields.
  'fv1-seed'  a genome annotated by the SEED server (seed_record + write_record): the same
              `fn` / `pgfams_all` maps, plus the gene list with protein sha256s and the call's
              settings. Gene ids are our own; no BV-BRC id is needed.
  Shared fields: genome_id, schema, snapshot (date tag), source, n_rows, n_rows_not_own,
  n_rows_with_product, n_rows_with_pgfam, pgfams_all (sorted PGFam ids over ALL rows), and
    fn: {function string: {n, fid, fid_pg, pgfam, pgfams, figfam, plfam, gene}}
      n       features with the string
      fid     the first feature with it (feature_id order; for a SEED record, the order given)
      fid_pg  the first feature with it that has a PGFam, or null
      pgfam   the PGFam of fid_pg, or null
      pgfams  the PGFams of every feature with the string
      figfam, plfam, gene   of the source feature: fid_pg if there is one, else fid
  'fv1' adds   fetched_at, n_pages, raw_bytes (source: 'fetched' or 'converted:<cache>').
  'fv1-seed' adds (source: 'seed')
      annotated_at, server_url, organism_name (as sent: the similarity stage picks its database
      by genus, and a placeholder name left 2% of genes blank), genetic_code, stages (the
      workflow's stage list, as sent), pgfams_available (True only when the stages include
      annotate_families_patric), n_blank, and
      genes: {gene id: {sha256, function}}   sha256 of the protein (protein_sha256); function
             null where the server returned none.

FunctionStore reads records from directories given in order (the first one holding a genome wins)
through a compact SQLite index, so a record is parsed once, not once per run. The index holds no
derived key (roles are split at load time), is checked against each file's size and mtime, and can
be deleted at any time.

WHERE THE STORE IS (STORE_HOME = <repository>/bvbrc_cache/function_strings, untracked)
  records/                     the 'fv1' records (DEFAULT_DIRS)
  fv_index.sqlite              their index (DEFAULT_INDEX)
  e3_clade_catalogue_fv.json   the E3 clade catalogue over them (DEFAULT_CATALOGUE; pfunc_strings)
PRGR_FUNCTION_DIRS (os.pathsep-separated, in order), PRGR_FUNCTION_INDEX and
PRGR_FUNCTION_CATALOGUE override them one by one, and an explicit argument or option overrides
those. While STORE_HOME/records does not exist, the defaults are the scratch store the records were
first fetched into (SCRATCH_PATHS), and a notice on stderr says so the first time a process uses
one. prepare_function_records.py installs the store in STORE_HOME, says where it is now and
whether the catalogue is current, and fetches what a build needs.

NOTHING FALLS BACK SILENTLY
  - keys(), ids(), source() ... raise MissingGenome for a genome with no record.
  - A view (store.view(key), a stand-in for pfunc_estimator.PGFamStore) returns None for it, as
    PGFamStore does, and the id is in store.missing.
  - A record with no annotation gives an empty set, counted in store.empty[key].
  - 'pgfam' keys of a SEED record made without the family stage raise KeyUnavailable (a view
    returns None and counts it in store.unavailable): "not computed" is not "has none".
  - A malformed record raises BadRecord. A failed fetch stores nothing and is in
    store.fetch_failed; so is a genome for which BV-BRC returns no usable row (an unknown or
    withdrawn id looks exactly like that).
  report() has all the counts.

API
  normalize_role(s) ; split_role(s) ; search_role(s) ; roles(s) -> [Role(key, raw)]
  ecs(s) -> [EC] ; is_hypothetical(s, wide=False) ; protein_sha256(aa)
  FunctionStore(dirs=DEFAULT_DIRS, index=DEFAULT_INDEX, fetch_dir=None, log=print)
    .ensure(gids, fetch=False, workers=2, parse_workers=1, strict=False) -> report dict
    .keys(gid, key) -> frozenset[str]             .ids(gid, key) -> sorted int32 array
    .to_names(key, ids) ; .to_ids(key, values)    .view(key) -> KeyView
    .spell(values, gids, key='role') -> {value: raw spelling}
    .source(gid, value, key) -> SourceFeature     .functions_of_pgfam(gid, pgfam) -> [string]
    .pgfam_share(gid, of='rows'|'strings')        .provenance(gid) -> dict
    .record(gid) -> the raw JSON record           .available() -> {genome ids on disk}
    .report() -> dict
  store_paths(home) -> {records, index, catalogue} ; or_default(value, kind)
  seed_genes(features, proteins) ; seed_record(...) ; write_record(record, directory)
  fetch_record(gid, snapshot=None)
CLI
  function_strings.py index [--dir D ...] [--index I] [--ids F] [--parse-workers N]
                            [--fetch [--fetch-dir D] --workers N]
  function_strings.py show GID [--dir D ...] [--index I]

Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import re
import shutil
import sqlite3
import sys
import tempfile
import threading
import time
import urllib.error
import urllib.request
import weakref
import zlib
from collections import Counter, OrderedDict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from datetime import datetime
from typing import NamedTuple, Optional
from zoneinfo import ZoneInfo

import numpy as np
import orjson

KEYS = ("pgfam", "string", "role")
SCHEMA_BVBRC = "fv1"
SCHEMA_SEED = "fv1-seed"
FAMILY_STAGE = "annotate_families_patric"     # the SEED / BV-BRC stage that assigns PGFams

# ---- where the store is (module docstring). Decided once, at import.
def store_paths(home):
    """The three parts of a function-string store in directory `home`."""
    return {"records": os.path.join(home, "records"),
            "index": os.path.join(home, "fv_index.sqlite"),
            "catalogue": os.path.join(home, "e3_clade_catalogue_fv.json")}


ROOT = os.path.dirname(os.path.abspath(__file__))
STORE_HOME = os.path.join(ROOT, "bvbrc_cache", "function_strings")
_SCRATCH = os.path.expanduser("~/prfba_funcvote")
SCRATCH_PATHS = {"records": os.path.join(_SCRATCH, "function_cache", "fv1", "records"),
                 "index": os.path.join(_SCRATCH, "fvbuild", "core", "fv_index.sqlite"),
                 "catalogue": os.path.join(_SCRATCH, "function_cache", "e3_clade_catalogue_fv.json")}


def default_paths(env=None, home=STORE_HOME, scratch=SCRATCH_PATHS):
    """({records: (directory, ...), index, catalogue}, {kind: 'environment' | 'repository' |
    'scratch'}): the default locations and where each comes from. The three parts follow the
    RECORDS: an index or catalogue of the other place would describe other files, so with records
    in `home` a part that is not there yet is named there (and built there), never looked for in
    the scratch store. With records in neither place the defaults are `home`'s."""
    env = os.environ if env is None else env
    use, origin = store_paths(home), "repository"
    if not os.path.isdir(use["records"]) and os.path.isdir(scratch["records"]):
        use, origin = scratch, "scratch"
    dirs = tuple(p for p in env.get("PRGR_FUNCTION_DIRS", "").split(os.pathsep) if p)
    got = {"records": dirs, "index": env.get("PRGR_FUNCTION_INDEX"),
           "catalogue": env.get("PRGR_FUNCTION_CATALOGUE")}
    paths = {"records": got["records"] or (use["records"],),
             "index": got["index"] or use["index"], "catalogue": got["catalogue"] or use["catalogue"]}
    return paths, {k: "environment" if v else origin for k, v in got.items()}


DEFAULT_PATHS, DEFAULT_ORIGIN = default_paths()
DEFAULT_DIRS = DEFAULT_PATHS["records"]
DEFAULT_INDEX = DEFAULT_PATHS["index"]
DEFAULT_CATALOGUE = DEFAULT_PATHS["catalogue"]
_noted = False                  # this process has printed the scratch notice


def note_scratch(*kinds):
    """Print (stderr) that the default location of `kinds` in use is the scratch one: once per
    process, every scratch part in one notice. Nothing when they come from the repository's store
    or the environment."""
    global _noted
    use = [k for k in DEFAULT_ORIGIN if DEFAULT_ORIGIN[k] == "scratch"]
    if not _noted and set(kinds) & set(use):
        _noted = True
        at = {k: DEFAULT_PATHS[k][0] if k == "records" else DEFAULT_PATHS[k] for k in use}
        print(f"[functions] NOTICE: no record store at {store_paths(STORE_HOME)['records']}; using "
              f"the scratch store: " + ", ".join(f"{k} {p}" for k, p in at.items())
              + ". Install it with: prepare_function_records.py install", file=sys.stderr, flush=True)


def or_default(value, kind):
    """`value`, or for None (or no directory) the default of `kind` ('records': a tuple of
    directories, 'index', 'catalogue'), with the notice when that is the scratch one."""
    if value:
        return value
    note_scratch(kind)
    return DEFAULT_PATHS[kind]


class FunctionStoreError(RuntimeError):
    """Base class of every error this module raises about records."""


class MissingGenome(FunctionStoreError, LookupError):
    """No record for the genome in any directory of the store."""


class KeyNotCarried(FunctionStoreError, LookupError):
    """The genome (or none of the genomes) carries the string / role / PGFam asked for."""


class KeyUnavailable(FunctionStoreError):
    """The record holds no data for that kind of key (PGFams of a SEED run without that stage)."""


class BadRecord(FunctionStoreError, ValueError):
    """A record file that does not follow its schema."""


class IncompleteFetch(FunctionStoreError):
    """A BV-BRC fetch whose rows cannot be shown to be complete, or are none. Nothing is stored."""


class NoUsableRows(IncompleteFetch):
    """BV-BRC answered completely, with no row that gives the genome a function string: an unknown,
    withdrawn or unannotated id. Asking again does not help, unlike after any other failure."""


NOT_SENT = "not a BV-BRC genome id: not sent"          # fetch_failed's reason for such an id


def no_record_to_fetch(reason):
    """True when a fetch_failed reason says BV-BRC has no record for the genome (its answer, or an
    id that is not BV-BRC's), False when the fetch itself failed and can be tried again."""
    return reason == NOT_SENT or reason.startswith(NoUsableRows.__name__)


def now_ct():
    """Current US Central time as fv1 writes it: '2026-12-22 12:26:00 CST'."""
    return datetime.now(ZoneInfo("America/Chicago")).strftime("%Y-%m-%d %H:%M:%S %Z")


# =========================================================================== key functions
# copies of region_validation_d100/picrust2_comparison/scripts/function_maps.py (EC_RE, split_role,
# convert_to_search_role) and ModelSEEDpy core/msgenome.py (normalize_role)
EC_RE = re.compile(r"\(EC:?\s*([0-9]+\.[0-9]+\.[0-9]+\.[0-9]+)\)", re.I)
_SPLIT = re.compile(r"\s*;\s+|\s+[@/]\s+")
_NONWORD = re.compile(r"[\W_]+")
_HYPOTHETICAL = ("hypothetical protein", "hypotheticalprotein")   # as a string; as a role key


class Role(NamedTuple):
    key: str        # normalize_role(raw): what matches
    raw: str        # the spelling in the string


def normalize_role(s):
    """ModelSEEDpy msgenome.normalize_role: lower case, letters and digits only. The model
    builder matches template roles on it. EC digits stay in the key."""
    return _NONWORD.sub("", s.strip().lower())


def split_role(s):
    """function_maps.split_role (ModelSEEDpy annotationontology.split_role): the separators are
    ' / ', ' @ ' and '; ', with the space(s); a bare '/' or ';' inside a word does not split."""
    return _SPLIT.split(s)


def search_role(s):
    """function_maps.convert_to_search_role: function_maps' key into the template reactions (EC
    numbers and '# comments' removed, punctuation mostly kept). Not a vote key."""
    s = re.sub(r"\s", "", s.lower())
    s = re.sub(r"[\d\-]+\.[\d\-]+\.[\d\-]+\.[\d\-]*", "", s)
    s = re.sub(r"\#.*$", "", s)
    s = re.sub(r"\(ec:*\)", "", s)
    return re.sub(r"[\(\)\[\],-]", "", s)


def roles(s):
    """The single functions of a function string: [Role(key, raw)] in order, one per key (the
    first spelling when a string repeats a function). A part with no letter or digit has no key
    and is left out; FunctionStore.report() counts such parts (n_parts_without_key)."""
    out, seen = [], set()
    for part in split_role(s.strip()):
        k = normalize_role(part)
        if k and k not in seen:
            seen.add(k)
            out.append(Role(k, part.strip()))
    return out


def ecs(s):
    """Sorted complete EC numbers of a function string or single function, function_maps' rule:
    '(EC 1.2.3.4)' or '(EC: 1.2.3.4)'; partial numbers ('1.2.-.-') are not returned."""
    return sorted(set(EC_RE.findall(s)))


def is_hypothetical(s, wide=False):
    """True for 'hypothetical protein' (any case; function_maps' rule) and for its role key.
    wide=True is the string-vote pilot's rule: anything ENDING in 'hypothetical protein', which
    adds 'conserved hypothetical protein' and 'FIG137478: Hypothetical protein'."""
    t = s.strip().lower()
    return t in _HYPOTHETICAL or (wide and t.endswith(_HYPOTHETICAL[0]))


def protein_sha256(aa):
    """sha256 of a protein: upper case, without one trailing '*' (the convention of the RAST
    function vault's fingerprints)."""
    aa = aa.strip().upper()
    if aa.endswith("*"):
        aa = aa[:-1]
    if not aa:
        raise ValueError("empty protein sequence")
    return hashlib.sha256(aa.encode("ascii")).hexdigest()


def _check_key(key):
    if key not in KEYS:
        raise ValueError(f"unknown key {key!r}: expected one of {KEYS}")
    return key


# =========================================================================== records
_GID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._+-]*")     # a genome id is also a file name
_BVBRC_GID = re.compile(r"[0-9]+\.[0-9]+")
_SHA = re.compile(r"[0-9a-f]{64}")
_FN_FIELDS = {"n", "fid", "fid_pg", "pgfam", "pgfams", "figfam", "plfam", "gene"}
_COUNTS = ("n_rows", "n_rows_not_own", "n_rows_with_product", "n_rows_with_pgfam")
_SEED_FIELDS = ("annotated_at", "server_url", "organism_name", "genetic_code", "stages",
                "pgfams_available", "n_blank")


def _check_gid(gid):
    gid = str(gid)
    if not _GID.fullmatch(gid):
        raise ValueError(f"genome id {gid!r} cannot be a record name (letters, digits and . _ + - "
                         f"only, not starting with a sign)")
    return gid


def _pgf_name(i):
    return f"PGF_{i:08d}"


def _pgf_ints(pgfams):
    """The numbers of PGFam ids (PGF_ and 8 digits); ValueError for anything else."""
    out = []
    for p in pgfams:
        try:
            i = int(p[4:])
        except (TypeError, ValueError):
            i = -1
        if i < 0 or _pgf_name(i) != p:
            raise ValueError(f"{p!r} is not a PGFam id (PGF_ and 8 digits)")
        out.append(i)
    return out


def _collect_fn(features):
    """The `fn` map from features in order: (feature id, function string, {pgfam, figfam, plfam,
    gene}). The fetcher's build(): the first feature with a PGFam, else the first, is the source."""
    fn = {}
    for fid, product, al in features:
        e = fn.get(product)
        if e is None:
            e = fn[product] = {"n": 0, "fid": fid, "fid_pg": None, "pgfam": None, "pgfams": set(),
                               "figfam": al.get("figfam"), "plfam": al.get("plfam"),
                               "gene": al.get("gene")}
        e["n"] += 1
        pg = al.get("pgfam")
        if pg:
            e["pgfams"].add(pg)
            if e["fid_pg"] is None:
                e.update(fid_pg=fid, pgfam=pg, figfam=al.get("figfam"), plfam=al.get("plfam"),
                         gene=al.get("gene"))
    for e in fn.values():
        e["pgfams"] = sorted(e["pgfams"])
    return fn


def validate_record(rec, gid=None):
    """Raise BadRecord unless `rec` follows its schema (and is genome `gid`'s)."""
    def bad(msg):
        raise BadRecord(f"record of {rec.get('genome_id') if isinstance(rec, dict) else gid!r}: {msg}")
    if not isinstance(rec, dict):
        bad("not a JSON object")
    g, schema = rec.get("genome_id"), rec.get("schema")
    if gid is not None and g != str(gid):
        bad(f"it is not genome {gid!r}'s")
    if schema not in (SCHEMA_BVBRC, SCHEMA_SEED):
        bad(f"unknown schema {schema!r}")
    seed = schema == SCHEMA_SEED
    if seed != (rec.get("source") == "seed"):
        bad(f"source {rec.get('source')!r} does not go with schema {schema!r}")
    if not rec.get("snapshot"):
        bad("no snapshot")
    for c in _COUNTS:
        if not isinstance(rec.get(c), int):
            bad(f"{c} is {rec.get(c)!r}")
    if not isinstance(rec.get("fn"), dict) or not isinstance(rec.get("pgfams_all"), list):
        bad("fn / pgfams_all missing")
    allpg = set(rec["pgfams_all"])
    try:
        _pgf_ints(allpg)
    except ValueError as e:
        bad(str(e))
    pre, total = "" if seed else f"fig|{g}.", 0
    for s, e in rec["fn"].items():
        if not s or s != s.strip():
            bad(f"function string {s!r} is empty or not stripped")
        if e.keys() != _FN_FIELDS:
            bad(f"{s!r}: fields {sorted(e)}")
        if not isinstance(e["fid"], str) or not e["fid"].startswith(pre):
            bad(f"{s!r}: feature {e['fid']!r} is not the genome's own")
        if (e["fid_pg"] is None) != (e["pgfam"] is None) or bool(e["pgfams"]) != bool(e["pgfam"]):
            bad(f"{s!r}: fid_pg, pgfam and pgfams disagree")
        if e["pgfam"] and (not e["fid_pg"].startswith(pre) or e["pgfam"] not in e["pgfams"]
                           or not allpg.issuperset(e["pgfams"])):
            bad(f"{s!r}: PGFam fields disagree with each other or with pgfams_all")
        total += e["n"]
    if total != rec["n_rows_with_product"]:
        bad(f"{total} features under fn, but n_rows_with_product = {rec['n_rows_with_product']}")
    if seed:
        for k in _SEED_FIELDS + ("genes",):
            if k not in rec:
                bad(f"{k} missing")
        if allpg and not rec["pgfams_available"]:
            bad(f"PGFams present, but the stages do not include {FAMILY_STAGE}")
    return rec


def record_path(directory, gid):
    return os.path.join(directory, f"{_check_gid(gid)}.json.gz")


def write_record(record, directory, overwrite=False):
    """Validate a record and write it to <directory>/<genome_id>.json.gz (temporary file, then
    rename). Refuses to replace an existing record unless overwrite=True. Returns the path."""
    validate_record(record)
    p = record_path(directory, record["genome_id"])
    if not overwrite and os.path.exists(p):
        raise FileExistsError(f"{p} exists (pass overwrite=True to replace it)")
    os.makedirs(directory, exist_ok=True)
    data = json.dumps(record, separators=(",", ":"), sort_keys=True).encode()
    tmp = f"{p}.tmp{os.getpid()}-{threading.get_ident()}"
    try:
        with open(tmp, "wb") as fh:
            fh.write(gzip.compress(data, mtime=0))
        os.replace(tmp, p)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    return p


# --------------------------------------------------------------------------- SEED records
_GENE_FIELDS = {"id", "function", "protein", "sha256", "pgfam", "plfam", "figfam", "gene"}
_FAMILY_FIELDS = {"PGFAM": "pgfam", "PLFAM": "plfam", "FIGFAM": "figfam"}


def seed_genes(features, proteins):
    """The `genes` argument of seed_record from a GenomeAnnotation.run_pipeline response.
    features: the returned genome's features ({id, function, family_assignments: [[type, family,
    function, release, score]]}); proteins: {gene id: amino-acid sequence} as sent. Every protein
    sent must come back exactly once (ValueError otherwise), and a family type this module does
    not know raises rather than being dropped."""
    got = [f["id"] for f in features]
    if len(set(got)) != len(got) or set(got) != set(proteins):
        raise ValueError(f"{len(proteins)} proteins sent, {len(got)} features returned, "
                         f"{len(set(got) ^ set(proteins))} ids not in both")
    out = []
    for f in features:
        g = {"id": f["id"], "function": f.get("function"), "protein": proteins[f["id"]]}
        for fam in f.get("family_assignments") or ():
            if fam[0] not in _FAMILY_FIELDS:
                raise ValueError(f"{f['id']}: unknown family type {fam[0]!r}")
            if _FAMILY_FIELDS[fam[0]] in g:
                raise ValueError(f"{f['id']}: more than one {fam[0]}")
            g[_FAMILY_FIELDS[fam[0]]] = fam[1]
        out.append(g)
    return out


def seed_record(genome_id, genes, *, organism_name, genetic_code, stages, server_url,
                annotated_at=None, snapshot=None):
    """The 'fv1-seed' record of one genome annotated by the SEED server (write it with
    write_record).

    genes          iterable of {id, function (None or '' = the server gave none), protein (amino
                   acids) or sha256, and optionally pgfam, plfam, figfam, gene}, in genome order.
                   Ids are our own: unique, and never 'fig|...', which would pass for BV-BRC's.
    organism_name  the name as sent. Send the real one, genus first.
    genetic_code   as sent (4 for Mollicutes; the wrong code changes the gene calls).
    stages         the workflow's stage list as sent: [{'name': ..., parameters}].
    annotated_at   the call's Central time (default: now); snapshot: a date tag (default: its day).
    Raises ValueError for unusable input, including no genes or no function at all: that is what a
    failed call looks like, and it must not be stored as an empty genome."""
    gid = _check_gid(genome_id)
    if not (organism_name or "").strip():
        raise ValueError(f"{gid}: organism_name is required (the similarity stage needs the genus)")
    if not isinstance(genetic_code, int) or not 1 <= genetic_code <= 33:
        raise ValueError(f"{gid}: genetic_code {genetic_code!r}")
    if not stages or not all(isinstance(s, dict) and s.get("name") for s in stages):
        raise ValueError(f"{gid}: stages must be the workflow's list of {{'name': ...}} dicts")
    if not server_url:
        raise ValueError(f"{gid}: server_url is required")
    has_fam = any(s["name"] == FAMILY_STAGE for s in stages)
    out, feats, pgs, n_pg = {}, [], set(), 0
    for g in genes:
        fid = g.get("id")
        if set(g) - _GENE_FIELDS:
            raise ValueError(f"{gid}: gene {fid!r}: unknown fields {sorted(set(g) - _GENE_FIELDS)}")
        if not isinstance(fid, str) or not fid or fid.startswith("fig|") or fid in out:
            raise ValueError(f"{gid}: gene id {fid!r} is empty, repeated, or a BV-BRC-style id")
        if bool(g.get("protein")) == bool(g.get("sha256")):
            raise ValueError(f"{gid}: gene {fid!r}: give either its protein or its sha256")
        sha = g.get("sha256") or protein_sha256(g["protein"])
        if not _SHA.fullmatch(sha):
            raise ValueError(f"{gid}: gene {fid!r}: bad sha256 {sha!r}")
        pg = g.get("pgfam") or None
        if pg:
            _pgf_ints([pg])
            if not has_fam:
                raise ValueError(f"{gid}: gene {fid!r} has a PGFam, but the stages do not include "
                                 f"{FAMILY_STAGE}")
            pgs.add(pg)
            n_pg += 1
        fn = (g.get("function") or "").strip() or None
        out[fid] = {"sha256": sha, "function": fn}
        if fn:
            feats.append((fid, fn, {k: g.get(k) or None for k in ("pgfam", "plfam", "figfam", "gene")}))
    if not feats:
        raise ValueError(f"{gid}: {len(out)} genes and no function string: nothing to store")
    at = annotated_at or now_ct()
    return {"genome_id": gid, "schema": SCHEMA_SEED, "source": "seed", "snapshot": snapshot or at[:10],
            "annotated_at": at, "server_url": server_url, "organism_name": organism_name.strip(),
            "genetic_code": genetic_code, "stages": list(stages), "pgfams_available": has_fam,
            "n_rows": len(out), "n_rows_not_own": 0, "n_rows_with_product": len(feats),
            "n_rows_with_pgfam": n_pg, "n_blank": len(out) - len(feats),
            "pgfams_all": sorted(pgs), "fn": _collect_fn(feats), "genes": out}


# --------------------------------------------------------------------------- BV-BRC fetch
# The fv1 fetcher's code path (2026-12-20). Query and completeness rules are those of
# prefetch_gene_families.fetch_patric_cds_rows; the select list adds `product` and the aliases.
API = "https://www.bv-brc.org/api/genome_feature/"
USER_AGENT = "Mozilla/5.0 (X11; Linux x86_64) research-client/1.0"
PAGE = 25000
FIELDS = ("feature_id", "patric_id", "product", "feature_type", "figfam_id", "pgfam_id",
          "plfam_id", "gene")
MAX_WORKERS = 8                 # BV-BRC requests at once, at most
GIVE_UP_AFTER = 25              # consecutive failures after which ensure() stops asking


def _get(url, timeout=120, retries=6):
    """One GET: (parsed body, Content-Range total or None, bytes). Network errors, 429 and 5xx are
    retried with backoff; 400 / 403 / 404 raise at once."""
    last = None
    for a in range(retries):
        try:
            rq = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(rq, timeout=timeout) as r:
                raw = r.read()
                tail = (r.headers.get("Content-Range") or "").rsplit("/", 1)[-1].strip()
            return json.loads(raw), int(tail) if tail.isdigit() else None, len(raw)
        except Exception as e:
            last = e
            if isinstance(e, urllib.error.HTTPError):
                code = e.code
                e.close()
                if code in (400, 403, 404):
                    raise
            if a + 1 < retries:
                time.sleep(min(60, 2 ** (a + 1)))
    raise last


def _fetch_rows(gid):
    """Every BV-BRC PATRIC CDS row of a genome, or IncompleteFetch: (rows, pages, bytes)."""
    base = (f"eq(genome_id,{gid})&eq(feature_type,CDS)&eq(annotation,PATRIC)"
            f"&select({','.join(FIELDS)})&sort(+feature_id)")
    rows, start, total, nbytes, pages = [], 0, None, 0, 0
    while True:
        page, n, b = _get(f"{API}?{base}&limit({PAGE},{start})&http_accept=application/json")
        pages += 1
        nbytes += b
        if not isinstance(page, list):
            raise IncompleteFetch(f"{gid}: response not a list")
        if n is None:
            raise IncompleteFetch(f"{gid}: no Content-Range total")
        if total is None:
            total = n
        elif n != total:
            raise IncompleteFetch(f"{gid}: total changed {total} -> {n}")
        if len(page) > PAGE:
            raise IncompleteFetch(f"{gid}: page of {len(page)} > {PAGE}")
        rows.extend(page)
        start += len(page)
        if len(page) < PAGE or start >= total:
            break
    if len(rows) != total:
        raise IncompleteFetch(f"{gid}: {len(rows)} rows != total {total}")
    ids = [r.get("feature_id") for r in rows]
    if None in ids or len(set(ids)) != len(ids):
        raise IncompleteFetch(f"{gid}: repeated or missing feature_id")
    return rows, pages, nbytes


def _bvbrc_record(gid, rows, snapshot):
    """The 'fv1' record of a genome from its PATRIC CDS rows (the fetcher's build())."""
    pre, own = f"fig|{gid}.", []
    n_notown = 0
    for r in rows:
        pid = r.get("patric_id") or ""
        if not pid.startswith(pre):
            n_notown += 1
            continue
        p = (r.get("product") or "").strip()
        if p:
            own.append((pid, p, {"pgfam": r.get("pgfam_id"), "figfam": r.get("figfam_id"),
                                 "plfam": r.get("plfam_id"), "gene": r.get("gene")}))
    return {"genome_id": gid, "schema": SCHEMA_BVBRC, "snapshot": snapshot, "source": "fetched",
            "fetched_at": now_ct(), "n_rows": len(rows), "n_rows_not_own": n_notown,
            "n_rows_with_product": len(own),
            "n_rows_with_pgfam": sum(1 for r in rows if r.get("pgfam_id")),
            "pgfams_all": sorted({r["pgfam_id"] for r in rows if r.get("pgfam_id")}),
            "fn": _collect_fn(own)}


def fetch_record(gid, snapshot=None):
    """Fetch one genome from BV-BRC and return its 'fv1' record (not written). Raises
    IncompleteFetch when the rows are not provably complete, and its subclass NoUsableRows when
    none of them carries a function string: BV-BRC answers a query for an unknown or withdrawn id
    with zero rows, so 'empty' cannot be told from 'gone' and is never stored."""
    gid = str(gid)
    if not _BVBRC_GID.fullmatch(gid):
        raise ValueError(f"{gid!r} is not a BV-BRC genome id; it is not sent to BV-BRC")
    t = time.time()
    rows, pages, nbytes = _fetch_rows(gid)
    rec = _bvbrc_record(gid, rows, snapshot or now_ct()[:10])
    if not rec["fn"]:
        raise NoUsableRows(f"{gid}: {len(rows)} PATRIC CDS rows, {rec['n_rows_not_own']} not its "
                           f"own, no function string (unknown, withdrawn or unannotated id)")
    rec.update(n_pages=pages, raw_bytes=nbytes, seconds=round(time.time() - t, 3))
    return rec


# =========================================================================== index
# One SQLite file. string: every distinct function string (id = 0, 1, 2 ...). record: one row per
# (directory, genome), with the file's size and mtime for the staleness check and the small fields
# as JSON. content: string ids in record order, PGFam numbers sorted and delta-coded (both int32,
# zlib). source: the alias columns of fn, aligned with the string ids (JSON, zlib), kept apart so
# that loading keys never touches them. Nothing derived is stored, so a change of the key rules
# needs no rebuild; a change of this layout needs a new INDEX_VERSION. A record read again gets a new
# rid (never reused), so a run that resolved the old one stops with an error instead of mixing two.
INDEX_VERSION = "1"
_TABLES = """
CREATE TABLE IF NOT EXISTS meta(k TEXT PRIMARY KEY, v TEXT);
CREATE TABLE IF NOT EXISTS string(id INTEGER PRIMARY KEY, s TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS record(rid INTEGER PRIMARY KEY AUTOINCREMENT, dir TEXT NOT NULL, gid TEXT NOT NULL,
    size INTEGER, mtime_ns INTEGER, meta TEXT, UNIQUE(dir, gid));
CREATE TABLE IF NOT EXISTS content(rid INTEGER PRIMARY KEY, sids BLOB, pgf BLOB);
CREATE TABLE IF NOT EXISTS source(rid INTEGER PRIMARY KEY, cols BLOB);
"""


def _pack(a):
    return zlib.compress(np.asarray(a, dtype="<i4").tobytes(), 6)


def _unpack(b):
    return np.frombuffer(zlib.decompress(b), dtype="<i4").astype(np.int32)


def _parse_record(job):
    """Read, check and compress one record file for the index (runs in a worker process when
    ensure(parse_workers > 1)): (dir, gid, size, mtime_ns, meta, strings, pgf blob, source blob)."""
    d, gid = job
    path = record_path(d, gid)
    with open(path, "rb") as fh:
        st = os.fstat(fh.fileno())
        raw = fh.read()
    try:
        rec = orjson.loads(gzip.decompress(raw))
        validate_record(rec, gid)
    except BadRecord as e:
        raise BadRecord(f"{path}: {e}") from None
    except (OSError, EOFError, ValueError, zlib.error) as e:
        raise BadRecord(f"{path}: unreadable ({type(e).__name__}: {e})") from None
    seed = rec["schema"] == SCHEMA_SEED
    fn = rec["fn"]
    meta = {"schema": rec["schema"], "record_source": rec["source"], "snapshot": rec["snapshot"],
            "at": rec["annotated_at"] if seed else rec.get("fetched_at"),
            "sha256": hashlib.sha256(raw).hexdigest(), "n_functions": len(fn),
            "n_functions_with_pgfam": sum(1 for e in fn.values() if e["pgfams"]),
            "pgfams_available": rec["pgfams_available"] if seed else True}
    meta.update({c: rec[c] for c in _COUNTS})
    if seed:
        meta["seed"] = {k: rec[k] for k in _SEED_FIELDS}
    n = 0 if seed else len(f"fig|{gid}.")        # feature ids without the genome's own prefix
    V = list(fn.values())
    pgs = sorted(set(rec["pgfams_all"]))
    pgf = np.array(_pgf_ints(pgs), dtype=np.int32)      # 8 digits: sorted as strings and as numbers
    num = dict(zip(pgs, pgf.tolist()))
    cols = [[e["n"] for e in V], [e["fid"][n:] for e in V],
            [None if e["fid_pg"] is None else 0 if e["fid_pg"] == e["fid"] else e["fid_pg"][n:] for e in V],
            [None if e["pgfam"] is None else num[e["pgfam"]] for e in V],
            [0 if len(e["pgfams"]) < 2 else [num[p] for p in e["pgfams"]] for e in V],
            [e["figfam"] for e in V], [e["plfam"] for e in V], [e["gene"] for e in V]]
    return (d, gid, st.st_size, st.st_mtime_ns, json.dumps(meta, separators=(",", ":")), list(fn),
            _pack(np.diff(pgf, prepend=np.int32(0))),
            zlib.compress(orjson.dumps(cols), 6))


class SourceFeature(NamedTuple):
    """The feature a genome contributes for a key. `function` is the whole string on the feature
    (for a role, the string the single function was split from). The other fields are fv1's."""
    genome_id: str
    origin: str                 # 'bvbrc' or 'seed'
    function: str
    n: int
    fid: str
    fid_pg: Optional[str]
    pgfam: Optional[str]
    pgfams: tuple
    figfam: Optional[str]
    plfam: Optional[str]
    gene: Optional[str]

    @property
    def feature_id(self):
        """The source feature, whose aliases pgfam / figfam / plfam / gene are."""
        return self.fid_pg or self.fid


def _natural(fid):
    """Sort key: 'peg.9' before 'peg.10'."""
    m = re.fullmatch(r"(.*?)([0-9]*)", fid, re.S)
    return m.group(1), int(m.group(2) or 0)


class _Sources:
    """One genome's `source` row: its strings and alias columns, addressable by any key."""

    def __init__(self, gid, origin, strings, cols, parts):
        """parts: a function that returns, per string, the role keys of its single functions."""
        self.gid, self.origin, self.strings, self.cols, self._parts = gid, origin, strings, cols, parts
        self.pre = f"fig|{gid}." if origin == "bvbrc" else ""
        self._where = {"string": {s: [i] for i, s in enumerate(strings)}}

    def feature(self, i):
        n, fid, fpg, pg, pgs, figfam, plfam, gene = (c[i] for c in self.cols)
        fid, pg = self.pre + fid, None if pg is None else _pgf_name(pg)
        return SourceFeature(
            self.gid, self.origin, self.strings[i], n, fid,
            None if fpg is None else fid if fpg == 0 else self.pre + fpg, pg,
            tuple(map(_pgf_name, pgs)) if pgs else (pg,) if pg else (), figfam, plfam, gene)

    def where(self, key):
        """{key value: [indices of the strings that carry it]}, built on first use."""
        if key not in self._where:
            w = {}
            if key == "role":
                self.parts = self._parts()
                for i, ks in enumerate(self.parts):
                    for k in ks:
                        w.setdefault(k, []).append(i)
            else:
                for i, (pg, pgs) in enumerate(zip(self.cols[3], self.cols[4])):
                    for p in pgs or (() if pg is None else (pg,)):
                        w.setdefault(_pgf_name(p), []).append(i)
            self._where[key] = w
        return self._where[key]

    def best(self, value, key):
        """The source feature of a key (FunctionStore.source has the rule), or None."""
        ix = self.where(key).get(value)
        if ix is None:
            return None
        if len(ix) == 1:
            return self.feature(ix[0])
        rank = (lambda f, i: (f.pgfam is None, len(self.parts[i]) > 1)) if key == "role" else \
            (lambda f, i: (f.pgfam != value,))
        return min(((rank(f, i), _natural(f.feature_id), f.function, f)
                    for i, f in ((i, self.feature(i)) for i in ix)), key=lambda x: x[:3])[3]


class _LRU:
    """A small thread-safe least-recently-used cache."""

    def __init__(self, size):
        self.size, self.d, self.lock = size, OrderedDict(), threading.Lock()

    def get(self, k, make):
        with self.lock:
            if k in self.d:
                self.d.move_to_end(k)
                return self.d[k]
        v = make()
        with self.lock:
            self.d[k] = v
            while len(self.d) > self.size:
                self.d.popitem(last=False)
        return v


def _remove_private(path, pid):
    """Delete a store's temporary index, in the process that made it (not in a forked child)."""
    if os.getpid() == pid:
        shutil.rmtree(path, ignore_errors=True)


class _Rec:
    """One resolved genome: its directory, index row and, once used, its integer arrays."""
    __slots__ = ("dir", "rid", "meta", "arrays")

    def __init__(self, d, rid, meta):
        self.dir, self.rid, self.meta, self.arrays = d, rid, json.loads(meta), {}


class KeyView:
    """One key of a FunctionStore behind PGFamStore's reading interface, for code written against
    it (consensus_vote.keep_filter / vote / carriers, pfunc_estimator.e3_probabilities):
    get(gid) -> frozenset, or None when the genome has no record or no data for this key (counted
    in store.missing / store.unavailable)."""

    def __init__(self, store, key):
        self.store, self.key = store, _check_key(key)

    def get(self, gid):
        try:
            return self.store.keys(gid, self.key)
        except (MissingGenome, KeyUnavailable):
            return None

    def __contains__(self, gid):
        rec = self.store._resolve(gid, required=False)
        return rec is not None and (self.key != "pgfam" or rec.meta["pgfams_available"])

    def __len__(self):
        return len(self.genome_ids())

    def genome_ids(self):
        """The genomes resolved so far (by ensure() or a lookup) that have this key."""
        return {g for g, r in list(self.store._recs.items())
                if self.key != "pgfam" or r.meta["pgfams_available"]}

    @property
    def missing(self):
        return self.store.missing


def _wal(con):
    """Write-ahead logging: readers go on while one process writes. Switching a new file to it needs
    the file alone and does not wait for others, so two processes creating it may have to retry."""
    for k in range(200):
        try:
            con.execute("PRAGMA journal_mode=WAL")
            break
        except sqlite3.OperationalError:
            if k == 199:
                raise
            time.sleep(0.05)
    con.execute("PRAGMA synchronous=NORMAL")


class FunctionStore:
    """Annotation records of many genomes, by key (module docstring: schemas, errors, API).

    dirs       record directories, in order: the first that holds a genome provides it.
    index      the SQLite index file, created when absent and shared between runs and processes;
               None: a private temporary one, deleted with the store.
    fetch_dir  where ensure(fetch=True) writes records. Appended to dirs (last) if not among them.
    set_cache, source_cache   genomes whose string sets / source features stay in memory. The
               integer arrays of every genome used stay (about 6 kB per genome and key).

    Call ensure() once per batch with every genome the batch needs. Lookups also work without it,
    one record at a time. Within one store a genome is read once: a record replaced on disk while
    a run is going does not change that run. Safe to use from threads; a forked or pickled copy
    opens its own connections. Integer ids are those of the index file: the same in every process
    that uses it, not between two index files."""

    def __init__(self, dirs=DEFAULT_DIRS, index=DEFAULT_INDEX, fetch_dir=None, log=print,
                 set_cache=1024, source_cache=128):
        note_scratch(*(k for k, v, d in (("records", dirs, DEFAULT_DIRS), ("index", index, DEFAULT_INDEX))
                       if v is d))
        dirs = [dirs] if isinstance(dirs, (str, os.PathLike)) else list(dirs)
        self.dirs = [os.path.realpath(d) for d in dirs]
        for d in self.dirs:
            if not os.path.isdir(d):
                raise FileNotFoundError(f"record directory {d} does not exist")
        self.fetch_dir = None if fetch_dir is None else os.path.realpath(fetch_dir)
        if self.fetch_dir and self.fetch_dir not in self.dirs:
            os.makedirs(self.fetch_dir, exist_ok=True)
            self.dirs.append(self.fetch_dir)
        if not self.dirs:
            raise ValueError("no record directory")
        self.log = log or (lambda *a: None)
        if index is None:
            tmp = tempfile.mkdtemp(prefix="fv_index_")
            weakref.finalize(self, _remove_private, tmp, os.getpid())
            index = os.path.join(tmp, "fv_index.sqlite")
        self.index = os.path.realpath(index)
        os.makedirs(os.path.dirname(self.index), exist_ok=True)
        self._cache_sizes = (set_cache, source_cache)
        self._recs = {}                                         # {gid: _Rec} resolved so far
        self._names, self._nid = [], {}                         # string id <-> string
        self._role_names, self._role_id = [], {}                # role id <-> normalised key
        self._raw_names, self._raw_id, self._raw_role = [], {}, []   # raw spelling id -> role id
        self._parts = []                                        # string id -> raw spelling ids
        self._csr = (np.zeros(1, np.int64), np.zeros(0, np.int32), np.zeros(0, np.int32))
        self.n_parts_without_key = 0        # string parts with no letter or digit (no role key)
        self.missing, self.unavailable = set(), set()
        self.empty = {k: set() for k in KEYS}
        self.shadowed = set()               # genomes that a later directory holds too
        self.fetch_failed = {}              # {gid: reason}
        self.stats = Counter()
        self._runtime()
        con = self._con()
        if not con.execute("SELECT 1 FROM sqlite_master WHERE name='meta'").fetchone():
            con.execute("BEGIN IMMEDIATE")                      # new file; one process creates the tables
            for stmt in _TABLES.split(";")[:-1]:
                con.execute(stmt)
            con.execute("INSERT OR IGNORE INTO meta VALUES('version', ?)", (INDEX_VERSION,))
            con.execute("COMMIT")
        v = con.execute("SELECT v FROM meta WHERE k='version'").fetchone()[0]
        if v != INDEX_VERSION:
            raise FunctionStoreError(f"index {self.index} has layout version {v}, this code "
                                     f"{INDEX_VERSION}: delete the file, it is rebuilt from the records")

    # ----------------------------------------------------------------------- plumbing
    def _runtime(self):
        """What a pickled copy cannot take along."""
        self._lock, self._local = threading.RLock(), threading.local()
        self._sets, self._srcs = _LRU(self._cache_sizes[0]), _LRU(self._cache_sizes[1])

    def __getstate__(self):
        st = dict(self.__dict__)
        for k in ("_lock", "_local", "_sets", "_srcs", "log"):
            del st[k]
        return st

    def __setstate__(self, st):
        self.__dict__.update(st)
        self.log = print
        self._runtime()

    def _con(self):
        """This thread's connection; a forked child never uses its parent's."""
        L = self._local
        if getattr(L, "pid", None) != os.getpid():
            L.parent = getattr(L, "con", None)          # inherited: keep it open, never close it
            L.con = sqlite3.connect(self.index, timeout=600, isolation_level=None)
            _wal(L.con)
            L.pid = os.getpid()
        return L.con

    def _read_names(self, con):
        """Load the strings other processes (or earlier runs) have added to the index."""
        for i, s in con.execute("SELECT id, s FROM string WHERE id >= ? ORDER BY id", (len(self._names),)):
            if i != len(self._names):
                raise FunctionStoreError(f"index {self.index}: string id {i} where {len(self._names)} "
                                         f"was expected: delete the file")
            self._names.append(s)
            self._nid[s] = i

    def _add(self, parsed):
        """Write parsed records (_parse_record's tuples) to the index in one transaction."""
        with self._lock:
            con, n0 = self._con(), len(self._names)
            con.execute("BEGIN IMMEDIATE")
            try:
                self._read_names(con)
                n0 = len(self._names)
                for d, gid, size, mt, meta, strings, pgf, src in parsed:
                    sids = []
                    for s in strings:
                        i = self._nid.get(s)
                        if i is None:
                            i = self._nid[s] = len(self._names)
                            self._names.append(s)
                        sids.append(i)
                    old = con.execute("SELECT rid FROM record WHERE dir=? AND gid=?", (d, gid)).fetchone()
                    for tab in ("record", "content", "source") if old else ():
                        con.execute(f"DELETE FROM {tab} WHERE rid=?", old)
                    rid = con.execute("INSERT INTO record(dir, gid, size, mtime_ns, meta) VALUES(?,?,?,?,?)",
                                      (d, gid, size, mt, meta)).lastrowid
                    con.execute("INSERT INTO content VALUES(?,?,?)", (rid, _pack(sids), pgf))
                    con.execute("INSERT INTO source VALUES(?,?)", (rid, src))
                con.executemany("INSERT INTO string VALUES(?,?)", enumerate(self._names[n0:], n0))
                con.execute("COMMIT")
            except BaseException:
                con.execute("ROLLBACK")
                for s in self._names[n0:]:
                    del self._nid[s]
                del self._names[n0:]
                raise
            self.stats["records_parsed"] += len(parsed)

    def _blobs(self, rec, cols, table):
        row = self._con().execute(f"SELECT {cols} FROM {table} WHERE rid=?", (rec.rid,)).fetchone()
        if row is None:
            raise FunctionStoreError(f"{rec.dir}: a record this run had already resolved was replaced and "
                                     f"indexed again by another process; start the run again")
        return row

    def _rows(self, d, gids):
        """{gid: (rid, size, mtime_ns, meta)} of the index rows of directory d."""
        return {g: (rid, size, mt, meta) for g, rid, size, mt, meta in self._con().execute(
            "SELECT gid, rid, size, mtime_ns, meta FROM record WHERE dir=? AND gid IN "
            "(SELECT value FROM json_each(?))", (d, json.dumps(list(gids))))}

    def _scan(self, gids):
        """Which directory provides each genome, and whether the index row is current.
        Returns (jobs to parse [(dir, gid)], absent gids); resolves the current ones."""
        jobs, left = [], list(gids)
        for d in self.dirs:
            rows, rest = self._rows(d, left), []
            for g in left:
                try:
                    st = os.stat(record_path(d, g))
                except FileNotFoundError:
                    rest.append(g)
                    continue
                row = rows.get(g)
                if row is not None and row[1:3] == (st.st_size, st.st_mtime_ns):
                    self._recs[g] = _Rec(d, row[0], row[3])
                    self.missing.discard(g)
                else:
                    jobs.append((d, g))
            left = rest
        return jobs, left

    def _resolve(self, gid, required=True):
        gid = _check_gid(gid)
        rec = self._recs.get(gid)
        if rec is None:
            with self._lock:
                self._index(self._scan([gid])[0], 1, 1)
                rec = self._recs.get(gid)
        if rec is None:
            self.missing.add(gid)
            if required:
                raise MissingGenome(f"no function record for genome {gid} in {self.dirs}")
        return rec

    # ----------------------------------------------------------------------- filling
    def ensure(self, gids, fetch=False, workers=2, parse_workers=1, strict=False, snapshot=None,
               batch=256):
        """Make the genomes' records available: index those on disk that are new or changed, then
        (fetch=True) fetch the rest from BV-BRC into fetch_dir, at most `workers` requests at once.
        Only ids of the form <digits>.<digits> are ever sent to BV-BRC. parse_workers > 1 parses in
        forked processes: use it from the main thread, before a batch starts its own threads.

        Returns {wanted, reused (current in the index), indexed (parsed now), fetched, absent
        [gids], empty [gids whose record holds no function string], shadowed [gids a later
        directory holds too], fetch_failed {gid: reason}, seconds}. strict=True raises
        MissingGenome when any genome is absent."""
        t0 = time.time()
        want = sorted({_check_gid(g) for g in gids})
        if fetch:
            if self.fetch_dir is None:
                raise ValueError("ensure(fetch=True) needs the store's fetch_dir")
            if not 1 <= int(workers) <= MAX_WORKERS:
                raise ValueError(f"workers must be 1 to {MAX_WORKERS} (BV-BRC requests at once)")
        new = [g for g in want if g not in self._recs]
        jobs, absent = self._scan(new)
        rep = {"wanted": len(want), "reused": len(want) - len(jobs) - len(absent), "indexed": len(jobs),
               "fetched": 0}
        self._index(jobs, parse_workers, batch)
        failed = {}
        if absent and fetch:
            got, failed = self._fetch(absent, int(workers), snapshot)
            self._index([(self.fetch_dir, g) for g in got], parse_workers, batch)
            rep["fetched"] = len(got)
        absent = [g for g in want if g not in self._recs]
        self.missing.update(absent)
        shadowed = [g for g in want if g in self._recs and any(
            os.path.exists(record_path(d, g)) for d in self.dirs[self.dirs.index(self._recs[g].dir) + 1:])]
        self.shadowed.update(shadowed)
        rep.update(absent=absent, shadowed=shadowed, fetch_failed=failed,
                   empty=[g for g in want if g in self._recs and not self._recs[g].meta["n_functions"]],
                   seconds=round(time.time() - t0, 2))
        self.log("[functions] " + ", ".join(f"{k} {len(v) if isinstance(v, (list, dict)) else v}"
                                            for k, v in rep.items()))
        if strict and absent:
            raise MissingGenome(f"{len(absent)} of {len(want)} genomes have no function record, e.g. "
                                f"{absent[:5]}" + (f"; fetch: {list(failed.items())[:2]}" if failed else ""))
        return rep

    def _index(self, jobs, parse_workers, batch):
        if not jobs:
            return
        if parse_workers > 1 and len(jobs) > batch:
            import multiprocessing as mp
            with ProcessPoolExecutor(parse_workers, mp_context=mp.get_context("fork")) as ex:
                self._add_all(ex.map(_parse_record, jobs, chunksize=16), len(jobs), batch)
        else:
            self._add_all(map(_parse_record, jobs), len(jobs), batch)
        again = self._scan([g for _, g in jobs])[0]
        if again:
            raise FunctionStoreError(f"{len(again)} records changed while being indexed, e.g. {again[:3]}")

    def _add_all(self, parsed, n, batch):
        buf, done, t0 = [], 0, time.time()
        try:
            for p in parsed:
                buf.append(p)
                if len(buf) == batch:
                    self._add(buf)
                    done, buf = done + batch, []
                    if done % (batch * 20) == 0:
                        self.log(f"[functions] indexed {done}/{n} records, {time.time() - t0:.0f}s")
        finally:                        # a bad record stops the run, not the work already done
            if buf:
                self._add(buf)

    def _fetch(self, gids, workers, snapshot):
        """Fetch genomes into fetch_dir: ([gids stored], {gid: reason}). Stops asking after
        GIVE_UP_AFTER consecutive failures; the rest are then reported as not attempted."""
        failed = {g: NOT_SENT for g in gids if not _BVBRC_GID.fullmatch(g)}
        todo = [g for g in gids if g not in failed]
        got, streak, lock = [], [0], threading.Lock()

        def one(g):
            if streak[0] >= GIVE_UP_AFTER:
                return g, f"not attempted: {GIVE_UP_AFTER} consecutive fetches had failed"
            try:
                write_record(fetch_record(g, snapshot), self.fetch_dir)
                err = None
            except FileExistsError:                     # another run stored it meanwhile
                err = None
            except Exception as e:
                err = f"{type(e).__name__}: {str(e)[:300]}"
            with lock:
                streak[0] = streak[0] + 1 if err else 0
            return g, err
        with ThreadPoolExecutor(workers) as ex:
            for i, (g, err) in enumerate(ex.map(one, todo), 1):
                if err:
                    failed[g] = err
                else:
                    got.append(g)
                    self.fetch_failed.pop(g, None)
                if i % 500 == 0:
                    self.log(f"[functions] fetched {i}/{len(todo)} (failed {len(failed)})")
        self.fetch_failed.update(failed)
        self.stats["fetched"] += len(got)
        return got, failed

    # ----------------------------------------------------------------------- integer arrays
    def _array(self, rec, name):
        """rec's 'sids' (string ids in record order), 'pgfam', 'string' or 'role' id array."""
        a = rec.arrays.get(name)
        if a is None:
            if name in ("sids", "pgfam"):
                row = self._blobs(rec, "sids, pgf", "content")
                sids = _unpack(row[0])
                if len(sids) and sids.max() >= len(self._names):
                    with self._lock:
                        self._read_names(self._con())
                rec.arrays["pgfam"] = np.cumsum(_unpack(row[1]), dtype=np.int32)
                rec.arrays["sids"] = sids           # only once its strings are known (threads)
            elif name == "string":
                rec.arrays[name] = np.sort(self._array(rec, "sids"))
            else:
                rec.arrays[name] = np.unique(self._gather(rec)[0])
            a = rec.arrays[name]
        return a

    def _gather(self, rec):
        """(role id, raw spelling id) of every part of every string of a genome."""
        sids = self._array(rec, "sids")
        if len(sids) and sids.max() >= len(self._csr[0]) - 1:
            self._split_names()
        ptr, role, raw = self._csr
        a, ln = ptr[sids], ptr[sids + 1] - ptr[sids]
        ix = np.repeat(a - np.concatenate(([0], np.cumsum(ln)[:-1])), ln) + np.arange(ln.sum()) \
            if len(sids) else np.zeros(0, np.int64)
        return role[ix], raw[ix]

    def _split_names(self):
        """Split the strings not split yet. Role ids follow string ids, so they are the same in
        every process that uses the index."""
        with self._lock:
            for s in self._names[len(self._parts):]:
                rs = roles(s)
                self.n_parts_without_key += sum(1 for p in split_role(s) if not normalize_role(p))
                ids = []
                for r in rs:
                    i = self._raw_id.get(r.raw)
                    if i is None:
                        i = self._raw_id[r.raw] = len(self._raw_names)
                        self._raw_names.append(r.raw)
                        if r.key not in self._role_id:
                            self._role_id[r.key] = len(self._role_names)
                            self._role_names.append(r.key)
                        self._raw_role.append(self._role_id[r.key])
                    ids.append(i)
                self._parts.append(ids)
            ptr = np.concatenate(([0], np.cumsum([len(p) for p in self._parts], dtype=np.int64)))
            raw = np.fromiter((i for p in self._parts for i in p), np.int32, int(ptr[-1]))
            self._csr = (ptr, np.array(self._raw_role, np.int32)[raw], raw)

    # ----------------------------------------------------------------------- lookups
    def ids(self, gid, key):
        """The genome's keys as a sorted, unique int32 array (do not modify it): the fast path for
        votes. PGFam ids are the PGFam's own number; to_names() turns ids into keys."""
        _check_key(key)
        rec = self._resolve(gid)
        if key == "pgfam" and not rec.meta["pgfams_available"]:
            self.unavailable.add(str(gid))
            raise KeyUnavailable(f"genome {gid}: its SEED annotation did not run {FAMILY_STAGE}, so "
                                 f"its PGFams are unknown (not absent)")
        a = self._array(rec, key)
        if not len(a):
            self.empty[key].add(str(gid))
        return a

    def to_names(self, key, ids):
        """The key strings of integer ids, in order."""
        _check_key(key)
        ids = np.asarray(ids).tolist()
        if key == "pgfam":
            return [_pgf_name(i) for i in ids]
        N = self._names if key == "string" else self._role_names
        return [N[i] for i in ids]

    def to_ids(self, key, values):
        """The integer ids of key strings, in order; KeyNotCarried for a string or role that no
        indexed genome read so far carries."""
        _check_key(key)
        if key == "pgfam":
            return np.array(_pgf_ints(values), np.int32)
        if key == "role" and len(self._csr[0]) - 1 < len(self._names):
            self._split_names()
        ix = self._nid if key == "string" else self._role_id
        try:
            return np.array([ix[v] for v in values], np.int32)
        except KeyError as e:
            raise KeyNotCarried(f"no genome read so far carries the {key} {e.args[0]!r}") from None

    def keys(self, gid, key):
        """The genome's key set, a frozenset of strings: PGFam ids (every PGFam of the genome,
        pgfams_all), whole function strings, or normalised single functions. Hypotheticals are in
        it (is_hypothetical() finds them)."""
        a = self.ids(gid, key)
        return self._sets.get((str(gid), key), lambda: frozenset(self.to_names(key, a)))

    def view(self, key):
        """A KeyView: this store, one key, PGFamStore's reading interface."""
        return KeyView(self, key)

    def require(self, gids, key, what="genome"):
        """The genomes' key sets, {gid: frozenset}, or an error naming the first one this store
        cannot answer for: MissingGenome (no record in any directory) or KeyNotCarried (a record
        that carries no value of `key`). For the genomes whose CONTENT a build is made of -- the
        built reps of a function-keyed vote -- where an absent or empty record must never pass
        as 'this genome has no genes': the build would be made of relatives alone, or of
        nothing. A relative is a different matter: the vote's keep filter drops one without a
        record and counts it (consensus_vote.keep_filter)."""
        out = {}
        for gid in dict.fromkeys(str(g) for g in gids):
            got = self.keys(gid, key)            # MissingGenome when there is no record
            if not got:
                raise KeyNotCarried(
                    f"the record of {what} {gid} carries no {key} value (n_rows "
                    f"{(self.provenance(gid) or {}).get('n_rows')}): it cannot be annotated, and "
                    f"a build must not read that as a genome with no genes")
            out[gid] = got
        return out

    def spell(self, values, gids, key="role"):
        """How to write keys back as function text: {value: text}. For 'role', the raw spelling
        that the most genomes of `gids` (the relatives a vote kept) carry; equal counts go to the
        first in sorted order. For 'string' the text is the value. KeyNotCarried if no genome of
        `gids` carries a value; 'pgfam' has no text (use functions_of_pgfam)."""
        _check_key(key)
        if key == "pgfam":
            raise ValueError("a PGFam id has no spelling; use functions_of_pgfam")
        values, recs = list(values), [self._resolve(g) for g in dict.fromkeys(map(str, gids))]
        out = {}
        if key == "string":
            have = set().union(*(self._array(r, "string").tolist() for r in recs))
            out = {v: v for v in values if self._nid.get(v) in have}
        elif recs:
            raws = [np.unique(self._gather(r)[1]) for r in recs]
            want = {self._role_id[v]: v for v in values if v in self._role_id}
            u, c = np.unique(np.concatenate(raws), return_counts=True)
            best = {}
            for i, n in zip(u.tolist(), c.tolist()):
                v = want.get(self._raw_role[i])
                if v is not None:
                    cand = (-n, self._raw_names[i])
                    if v not in best or cand < best[v]:
                        best[v] = cand
            out = {v: best[v][1] for v in values if v in best}
        lost = [v for v in values if v not in out]
        if lost:
            raise KeyNotCarried(f"{len(lost)} {key} keys are carried by none of the {len(recs)} genomes, "
                                f"e.g. {lost[:3]}")
        return out

    def _sources(self, gid):
        rec = self._resolve(gid)

        def make():
            blob = self._blobs(rec, "cols", "source")[0]
            sids = self._array(rec, "sids")

            def parts():
                self._gather(rec)                               # its strings are split now
                return [[self._role_names[self._raw_role[r]] for r in self._parts[i]] for i in sids.tolist()]
            return _Sources(str(gid), "seed" if rec.meta["schema"] == SCHEMA_SEED else "bvbrc",
                            self.to_names("string", sids), orjson.loads(zlib.decompress(blob)), parts)
        return self._srcs.get(str(gid), make)

    def source(self, gid, value, key):
        """The SourceFeature a genome contributes for a key it carries; KeyNotCarried otherwise.
          string  fv1's source feature: the first one with a PGFam, else the first.
          role    among the strings holding the function: one with a PGFam first, then one that is
                  this function alone, then the lowest feature number, then the string.
          pgfam   among the strings on features of that PGFam: one whose source feature has it,
                  then the lowest feature number. (A PGFam found only on features without a
                  function string is in keys() but has no source.)"""
        f = self._sources(gid).best(value, _check_key(key))
        if f is None:
            raise KeyNotCarried(f"genome {gid} has no feature with a function string for {key} {value!r}")
        return f

    def functions_of_pgfam(self, gid, pgfam):
        """Sorted function strings on the genome's features of a PGFam ([] if none)."""
        _pgf_ints([pgfam])
        src = self._sources(gid)
        return sorted(src.strings[i] for i in src.where("pgfam").get(pgfam, ()))

    def pgfam_share(self, gid, of="rows"):
        """Share of the genome's CDS rows (of='rows') or of its distinct function strings
        (of='strings') that have a PGFam. nan for a genome without any; KeyUnavailable when its
        annotation did not assign PGFams."""
        f = {"rows": ("n_rows_with_pgfam", "n_rows"),
             "strings": ("n_functions_with_pgfam", "n_functions")}.get(of)
        if f is None:
            raise ValueError(f"of must be 'rows' or 'strings', not {of!r}")
        m = self._resolve(gid).meta
        if not m["pgfams_available"]:
            self.unavailable.add(str(gid))
            raise KeyUnavailable(f"genome {gid}: PGFams were not computed")
        return m[f[0]] / m[f[1]] if m[f[1]] else float("nan")

    def provenance(self, gid):
        """Where the genome's annotation comes from: genome_id, source ('bvbrc' | 'seed'), schema,
        record_source, snapshot, at (fetch or annotation time, Central), path, sha256 (of the
        record file), pgfams_available, the row counts, n_functions, n_functions_with_pgfam; for
        'seed' also seed: {server_url, organism_name, genetic_code, stages, ...}."""
        rec = self._resolve(gid)
        return {"genome_id": str(gid), "source": "seed" if rec.meta["schema"] == SCHEMA_SEED else "bvbrc",
                "path": record_path(rec.dir, gid), **rec.meta}

    def record(self, gid):
        """The whole JSON record, read from disk (a SEED record's gene list is only here)."""
        rec = self._resolve(gid)
        with gzip.open(record_path(rec.dir, gid)) as fh:
            return json.load(fh)

    def available(self):
        """Every genome id with a record file in the store's directories, now."""
        return {f[:-8] for d in self.dirs for f in os.listdir(d) if f.endswith(".json.gz")}

    def report(self):
        """What this store has read and what it could not (JSON-ready)."""
        metas = [r.meta for r in self._recs.values()]
        return {
            "dirs": self.dirs, "index": self.index, "genomes": len(metas),
            "by_schema": dict(Counter(m["schema"] for m in metas)),
            "by_snapshot": dict(Counter(m["snapshot"] for m in metas)),
            "missing": sorted(self.missing), "fetch_failed": dict(self.fetch_failed),
            "empty": {k: sorted(v) for k, v in self.empty.items()},
            "pgfams_unavailable": sorted(self.unavailable), "shadowed": sorted(self.shadowed),
            "n_strings": len(self._names), "n_roles": len(self._role_names),
            "n_parts_without_key": self.n_parts_without_key, **dict(self.stats)}


# =========================================================================== CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description="Index, fetch and look up function-string records.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, hlp in (("index", "index (and with --fetch, fetch) records"), ("show", "one genome")):
        p = sub.add_parser(name, help=hlp)
        p.add_argument("--dir", action="append", help=f"record directory, repeatable (default {DEFAULT_DIRS})")
        p.add_argument("--index", default=DEFAULT_INDEX, help="index file (default %(default)s)")
        if name == "show":
            p.add_argument("gid")
            continue
        p.add_argument("--ids", help="file of genome ids (default: every record on disk)")
        p.add_argument("--parse-workers", type=int, default=1)
        p.add_argument("--fetch", action="store_true", help="fetch genomes without a record from BV-BRC")
        p.add_argument("--fetch-dir", help="where fetched records go (default: the record directory, "
                                           "when there is only one)")
        p.add_argument("--workers", type=int, default=2, help="BV-BRC requests at once (at most 8)")
    a = ap.parse_args(argv)
    dirs, fetch_dir = a.dir or DEFAULT_DIRS, getattr(a, "fetch_dir", None)
    if getattr(a, "fetch", False) and fetch_dir is None:
        if len(dirs) > 1:
            ap.error(f"--fetch with {len(dirs)} record directories needs --fetch-dir")
        fetch_dir = dirs[0]
    st = FunctionStore(dirs, a.index, fetch_dir)
    if a.cmd == "show":
        p = st.provenance(a.gid)
        p["keys"] = {k: len(st.keys(a.gid, k)) for k in KEYS if k != "pgfam" or p["pgfams_available"]}
        print(json.dumps(p, indent=1))
        return 0
    if a.ids:
        with open(a.ids) as fh:
            gids = fh.read().split()
    else:
        gids = st.available()
    rep = st.ensure(gids, fetch=a.fetch, workers=a.workers, parse_workers=a.parse_workers)
    print(json.dumps({k: (v if not isinstance(v, (list, dict)) or len(v) <= 20 else f"{len(v)} genomes")
                      for k, v in rep.items()}, indent=1))
    return 1 if rep["absent"] else 0


if __name__ == "__main__":
    sys.exit(main())
