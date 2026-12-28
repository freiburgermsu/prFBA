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

RECORDS: one gzipped JSON file per genome, <dir>/<genome_id>.json.gz, in one of three schemas
(SCHEMAS: each schema's source tag, allowed 'source' values, own feature-id prefix, fn fields
and extra fields; every reader goes through that table and refuses a schema not in it).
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
  'fv1-rasttk-local' (source: 'rasttk_local') a BV-BRC genome whose own PATRIC CDS proteins were
      named again by RASTtk's k-mer stages in a local, offline container (rasttk_local_record +
      write_rasttk_local_record; rasttk_local_records.py writes them from the run's table). The
      genome id is BV-BRC's; gene ids are '<gid>.peg.<n>', the patric_id without 'fig|', so no
      gene of it passes for one with BV-BRC's own function. No PGFam (pgfams_available false,
      pgfams_all []). n_rows = n_rows_own (the genome's own rows; n_rows_not_own 0). Adds
      annotated_at, annotator (the run's facts: image tag and digest, workflow, what was sent,
      checksums), gene_source (when and how the genes were read), vote_steps (the steps whose
      names are in fn: kmer_v2, and kmer_v1 unless left out), n_no_sequence (rows without a
      protein, not sent), n_blank (sent, no name), n_kmer_v1, n_bvbrc_named_not_used (genes
      BV-BRC names with something other than a hypothetical; BV-BRC's names never vote), and
      genes: {gene id: {patric_id, sha256 (null: no protein), function, step, hits,
             bvbrc_product}}; each fn entry adds n_by_step {step: n}, and its fid is the first
             gene of the strongest step (kmer_v2) that carries the string.
      These records live in a directory of their own, marked by DIR_MARKER ('.fv_schema'), never
      in STORE_HOME or a fetch directory. Listed before the BV-BRC record directories, they
      replace the fv1 records of the same genomes; FunctionStore(accept=...) skips the directory
      for a caller that does not accept 'rasttk_local', and a store opened without accept refuses
      a marked directory outright, so no caller reads or skips one without naming its sources.
      rasttk_local_named(record) lists the genes whose names vote, in gene order.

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
  FunctionStore(dirs=DEFAULT_DIRS, index=DEFAULT_INDEX, fetch_dir=None, log=print, accept=None)
    .overlay_sources ; .overlay_vote_steps() -> {steps: n records}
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
  rasttk_local_record(...) ; write_rasttk_local_record(record, directory) ; dir_schema(directory)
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
SCHEMA_RASTTK_LOCAL = "fv1-rasttk-local"
RASTTK_LOCAL = "rasttk_local"                 # the source tag of SCHEMA_RASTTK_LOCAL records
FAMILY_STAGE = "annotate_families_patric"     # the SEED / BV-BRC stage that assigns PGFams
# The naming steps of the local RASTtk run, strongest first: kmer_v2 names what it can, kmer_v1
# (Release70 k-mers, annotate_null_only) only fills what kmer_v2 left blank. A built feature whose
# function comes from a WEAK step carries WEAK_FUNCTION_WARNING (mag_pipeline novel_db's wording).
RASTTK_STEPS = ("kmer_v2", "kmer_v1")
# A record is NEAR-EMPTY when BV-BRC gave its genes no protein family at all and fewer than
# NEAR_EMPTY_MAX_FUNCTIONS distinct function names: the shape of the 321 BV-BRC records found on
# 2026-12-27 whose genes carry almost no name although many hold thousands of genes (Andrew,
# 2026-12-28: re-annotate them with the local RASTtk, and leave the ones still near-empty out of
# the vote). Such a record votes "absent" on nearly every function it is asked about, which is a
# statement about BV-BRC's annotation, not about the genome. The test is on the INDEXED counts, so
# it costs no record read; it is never applied on its own -- a build asks for it
# (--content-near-empty drop) and stamps it (consensus_vote.rule_id 'near_empty=drop').
NEAR_EMPTY_MAX_FUNCTIONS = 100
WEAK_STEPS = frozenset({"kmer_v1"})
WEAK_FUNCTION_WARNING = ("function_stage:kmer_v1: named only by RASTtk's older k-mer set "
                         "(annotate_proteins_kmer_v1), the weaker step; leave it out to use the "
                         "stronger names only")
# A directory of SCHEMA_RASTTK_LOCAL records holds this file, whose text is the schema. Such a
# directory holds no other record, and those records live in no other directory (DIRECTORIES).
DIR_MARKER = ".fv_schema"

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


class SourceNotAccepted(FunctionStoreError):
    """A genome whose winning record is of an annotation source the caller does not accept."""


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
_RTL_FIELDS = ("annotated_at", "annotator", "gene_source", "pgfams_available", "vote_steps",
               "n_rows_own", "n_no_sequence", "n_blank", "n_kmer_v1", "n_bvbrc_named_not_used")
_RTL_GENE_FIELDS = {"patric_id", "sha256", "function", "step", "hits", "bvbrc_product"}
# the run's facts (its run_facts.json): these parts at least, under these names
_RTL_ANNOTATOR = ("image", "workflow", "sent", "tables", "patched_files", "run_folder", "result")
_RTL_GENE = re.compile(r"peg\.[1-9][0-9]*")       # what follows '<genome id>.' in a gene id


def _fv1_source(s):
    return s == "fetched" or (isinstance(s, str) and s.startswith("converted:") and len(s) > 10)


class Schema(NamedTuple):
    """What a record schema is: the source tag readers report (genome_source.SOURCES), the
    record 'source' values it allows, the prefix every own feature id starts with (a function of
    the genome id), whether the index strips that prefix, its fn field set, the extra top-level
    fields it requires, and the field that holds its fetch / annotation time."""
    source: str
    record_source: object
    own_prefix: object
    strip: bool
    fn_fields: frozenset
    extra: tuple
    at: str


# Every reader goes through this table; a schema not in it is a BadRecord / FunctionStoreError.
SCHEMAS = {
    SCHEMA_BVBRC: Schema("bvbrc", _fv1_source, lambda g: f"fig|{g}.", True,
                         frozenset(_FN_FIELDS), (), "fetched_at"),
    SCHEMA_SEED: Schema("seed", lambda s: s == "seed", lambda g: "", False,
                        frozenset(_FN_FIELDS), _SEED_FIELDS + ("genes",), "annotated_at"),
    SCHEMA_RASTTK_LOCAL: Schema(RASTTK_LOCAL, lambda s: s == RASTTK_LOCAL, lambda g: f"{g}.", False,
                                frozenset(_FN_FIELDS | {"n_by_step"}), _RTL_FIELDS + ("genes",),
                                "annotated_at"),
}
SOURCE_SCHEMA = {s.source: k for k, s in SCHEMAS.items()}       # {'bvbrc': 'fv1', ...}
assert len(SOURCE_SCHEMA) == len(SCHEMAS)


def schema_of(name):
    """The Schema of a schema name; FunctionStoreError for one this code does not know."""
    try:
        return SCHEMAS[name]
    except (KeyError, TypeError):
        raise FunctionStoreError(f"unknown record schema {name!r} (known: {sorted(SCHEMAS)})") from None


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
    if schema not in SCHEMAS:
        bad(f"unknown schema {schema!r}")
    sch = SCHEMAS[schema]
    seed = schema == SCHEMA_SEED
    if not sch.record_source(rec.get("source")):
        bad(f"source {rec.get('source')!r} does not go with schema {schema!r}")
    if not isinstance(g, str) or not _GID.fullmatch(g):
        bad(f"genome id {g!r} cannot name a record")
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
    pre, total = sch.own_prefix(g), 0
    for s, e in rec["fn"].items():
        if not s or s != s.strip():
            bad(f"function string {s!r} is empty or not stripped")
        if not isinstance(e, dict) or e.keys() != sch.fn_fields:
            bad(f"{s!r}: fields {sorted(e) if isinstance(e, dict) else e!r}")
        if not isinstance(e["fid"], str) or not e["fid"].startswith(pre):
            bad(f"{s!r}: feature {e['fid']!r} is not the genome's own")
        if (e["fid_pg"] is None) != (e["pgfam"] is None) or bool(e["pgfams"]) != bool(e["pgfam"]):
            bad(f"{s!r}: fid_pg, pgfam and pgfams disagree")
        if e["pgfam"] and (not e["fid_pg"].startswith(pre) or e["pgfam"] not in e["pgfams"]
                           or not allpg.issuperset(e["pgfams"])):
            bad(f"{s!r}: PGFam fields disagree with each other or with pgfams_all")
        if not isinstance(e["n"], int) or e["n"] < 1:
            bad(f"{s!r}: n is {e['n']!r}")
        total += e["n"]
    if total != rec["n_rows_with_product"]:
        bad(f"{total} features under fn, but n_rows_with_product = {rec['n_rows_with_product']}")
    for k in sch.extra:
        if k not in rec:
            bad(f"{k} missing")
    if seed and allpg and not rec["pgfams_available"]:
        bad(f"PGFams present, but the stages do not include {FAMILY_STAGE}")
    if schema == SCHEMA_RASTTK_LOCAL:
        try:
            _check_rasttk_local(rec)
        except ValueError as exc:
            bad(str(exc))
    return rec


def _step_order(step):
    return RASTTK_STEPS.index(step)


def _check_rasttk_local(rec):
    """The SCHEMA_RASTTK_LOCAL part of validate_record: ValueError naming the first thing that is
    not so. Every count is recomputed from `genes`, and `fn` must be exactly what
    rasttk_local_record makes of them."""
    g = rec["genome_id"]
    if not _BVBRC_GID.fullmatch(g):
        raise ValueError("a RASTtk (local) record re-annotates a BV-BRC genome: its id must be "
                         "<digits>.<digits>")
    if rec["pgfams_available"] is not False or rec["pgfams_all"] or rec["n_rows_with_pgfam"]:
        raise ValueError("a RASTtk (local) record holds no PGFam (pgfams_available false, "
                         "pgfams_all [], n_rows_with_pgfam 0)")
    steps = rec["vote_steps"]
    if (not isinstance(steps, list) or not steps or "kmer_v2" not in steps
            or any(s not in RASTTK_STEPS for s in steps) or steps != sorted(set(steps), key=_step_order)):
        raise ValueError(f"vote_steps {steps!r}: a non-empty subset of {list(RASTTK_STEPS)} in that "
                         f"order, with kmer_v2")
    ann, src = rec["annotator"], rec["gene_source"]
    if not isinstance(ann, dict) or any(k not in ann for k in _RTL_ANNOTATOR):
        raise ValueError(f"annotator must hold {list(_RTL_ANNOTATOR)}")
    if not isinstance(src, dict) or not src.get("fetched_at") or not src.get("queries"):
        raise ValueError("gene_source must say when (fetched_at) and how (queries) the genes were read")
    if rec["n_rows_not_own"] != 0 or rec["n_rows"] != rec["n_rows_own"]:
        raise ValueError("n_rows counts the genome's own PATRIC CDS rows (n_rows_own), "
                         "n_rows_not_own is 0")
    genes = rec["genes"]
    if not isinstance(genes, dict) or len(genes) != rec["n_rows_own"]:
        raise ValueError(f"{len(genes) if isinstance(genes, dict) else genes!r} genes, "
                         f"n_rows_own {rec['n_rows_own']}")
    pre, want, n = f"{g}.", {}, Counter()
    for fid in sorted(genes, key=_natural):
        x = genes[fid]
        if not isinstance(fid, str) or not fid.startswith(pre) or not _RTL_GENE.fullmatch(fid[len(pre):]):
            raise ValueError(f"gene id {fid!r} is not '{pre}peg.<n>'")
        if not isinstance(x, dict) or x.keys() != _RTL_GENE_FIELDS:
            raise ValueError(f"gene {fid}: fields {sorted(x) if isinstance(x, dict) else x!r}")
        if x["patric_id"] != "fig|" + fid:
            raise ValueError(f"gene {fid}: patric_id {x['patric_id']!r} is not 'fig|{fid}'")
        sha, fn, step = x["sha256"], x["function"], x["step"]
        if sha is not None and not (isinstance(sha, str) and _SHA.fullmatch(sha)):
            raise ValueError(f"gene {fid}: sha256 {sha!r}")
        if fn is not None and (not isinstance(fn, str) or not fn or fn != fn.strip()):
            raise ValueError(f"gene {fid}: function {fn!r} is empty or not stripped")
        if (fn is None) != (step is None) or (step is not None and step not in RASTTK_STEPS):
            raise ValueError(f"gene {fid}: function {fn!r} with step {step!r}")
        if sha is None and fn is not None:
            raise ValueError(f"gene {fid}: a name, but no protein was sent")
        if x["hits"] is not None and not isinstance(x["hits"], int):
            raise ValueError(f"gene {fid}: hits {x['hits']!r}")
        if x["bvbrc_product"] is not None and not isinstance(x["bvbrc_product"], str):
            raise ValueError(f"gene {fid}: bvbrc_product {x['bvbrc_product']!r}")
        n["no_sequence"] += sha is None
        n["blank"] += sha is not None and fn is None
        n["kmer_v1"] += step == "kmer_v1"
        n["bvbrc_named"] += bool((x["bvbrc_product"] or "").strip()) and not is_hypothetical(
            x["bvbrc_product"], wide=True)
        if step in steps:
            want.setdefault(fn, []).append((fid, step))
    for k, c in (("n_no_sequence", "no_sequence"), ("n_blank", "blank"), ("n_kmer_v1", "kmer_v1"),
                 ("n_bvbrc_named_not_used", "bvbrc_named")):
        if rec[k] != n[c]:
            raise ValueError(f"{k} = {rec[k]!r}, the genes give {n[c]}")
    fn_map, exp = rec["fn"], _rtl_fn(want)
    if fn_map != exp:
        diff = sorted(set(fn_map) ^ set(exp))[:3] or [s for s in exp if fn_map[s] != exp[s]][:3]
        raise ValueError(f"fn is not what the genes and vote_steps give, e.g. {diff}")


def _rtl_fn(by_function):
    """The fn map of a RASTtk (local) record: {function: [(gene id, step)] in gene order} ->
    {function: fn entry}. fid: the first gene of the strongest step; no PGFam, family or gene
    symbol (BV-BRC's are not this annotation's)."""
    out = {}
    for fn, genes in by_function.items():
        steps = Counter(s for _f, s in genes)
        fid = min(genes, key=lambda t: _step_order(t[1]))[0]        # min is stable: first of it
        out[fn] = {"n": len(genes), "fid": fid, "fid_pg": None, "pgfam": None, "pgfams": [],
                   "figfam": None, "plfam": None, "gene": None,
                   "n_by_step": {s: steps[s] for s in RASTTK_STEPS if steps[s]}}
    return out


def rasttk_local_named(record):
    """[(gene id, function, step)] of a 'fv1-rasttk-local' record's genes whose names vote (step
    in its vote_steps), in gene order ('peg.2' before 'peg.10', whatever the order of the record's
    keys: write_record sorts them as text): exactly the genes its fn map counts (ValueError if
    not)."""
    if record.get("schema") != SCHEMA_RASTTK_LOCAL:
        raise ValueError(f"not a {SCHEMA_RASTTK_LOCAL} record (schema {record.get('schema')!r})")
    steps = set(record["vote_steps"])
    out = [(fid, g["function"], g["step"])
           for fid, g in sorted(record["genes"].items(), key=lambda kv: _natural(kv[0]))
           if g.get("step") in steps and g.get("function")]
    have = Counter(fn for _f, fn, _s in out)
    want = {fn: e["n"] for fn, e in record["fn"].items()}
    if dict(have) != want:
        raise ValueError(f"{record.get('genome_id')}: the named genes ({sum(have.values())}) are not "
                         f"those its fn map counts ({sum(want.values())})")
    return out


def record_path(directory, gid):
    return os.path.join(directory, f"{_check_gid(gid)}.json.gz")


def dir_schema(directory):
    """The schema a record directory's DIR_MARKER names ('' for an empty marker), or None when it
    has none (a directory of fv1 / fv1-seed records, or no directory)."""
    try:
        with open(os.path.join(directory, DIR_MARKER)) as fh:
            return fh.read().strip()
    except (FileNotFoundError, NotADirectoryError):
        return None


def _check_dir_for(schema, directory):
    """ValueError unless a record of `schema` belongs in `directory`: a SCHEMA_RASTTK_LOCAL record
    only in a directory marked for it, and no other record in a marked directory."""
    marked = dir_schema(directory)
    if schema == SCHEMA_RASTTK_LOCAL and marked != schema:
        raise ValueError(f"{directory}: a {schema} record goes only into a directory marked for "
                         f"it ({DIR_MARKER}); write it with write_rasttk_local_record")
    if marked is not None and marked != schema:
        raise ValueError(f"{directory} is marked for {marked!r} records ({DIR_MARKER}); a {schema} "
                         f"record does not go there")


def write_record(record, directory, overwrite=False):
    """Validate a record and write it to <directory>/<genome_id>.json.gz (temporary file, then
    rename). Refuses to replace an existing record unless overwrite=True. Returns the path."""
    validate_record(record)
    _check_dir_for(record["schema"], directory)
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


# --------------------------------------------------------------------------- RASTtk (local) records
def rasttk_local_record(genome_id, genes, *, returned, annotator, gene_source, annotated_at,
                        vote_steps=RASTTK_STEPS, snapshot=None):
    """The 'fv1-rasttk-local' record of one BV-BRC genome whose own PATRIC CDS proteins were named
    again by the local RASTtk run (write it with write_rasttk_local_record).

    genome_id    the BV-BRC genome id ('<digits>.<digits>').
    genes        every own PATRIC CDS row of the genome, each {patric_id ('fig|<gid>.peg.<n>'),
                 sha256 (protein_sha256 of the protein sent; None when the row has no protein, so
                 nothing was sent), function (the run's name; None or '' = blank), step ('kmer_v2'
                 or 'kmer_v1' for a name, None for a blank), hits (the k-mer hit count or None),
                 bvbrc_product (BV-BRC's own product, kept for tracing; it never votes)}. Missing
                 optional keys are None. The record's gene ids are '<gid>.peg.<n>' (the patric_id
                 without 'fig|'), so no gene of this annotation passes for BV-BRC's own.
    returned     the protein sha256s the run returned a row for (blank rows included): every
                 protein sent must be among them, or the genome is incomplete (ValueError).
    annotator    the run's facts (run_facts.json): image (tag and digest), workflow, sent, tables,
                 patched_files, run_folder, result at least. Every step that named a gene must be
                 a stage of the workflow ('annotate_proteins_<step>').
    gene_source  how the genes were read from BV-BRC: fetched_at and queries (the queries' text) at
                 least.
    annotated_at the run's time (Central); snapshot: a date tag (default: its day).
    vote_steps   the steps whose names go into fn (and so vote): kmer_v2, and kmer_v1 unless left
                 out. Every gene keeps its name and step in `genes` either way.
    A thin result is stored as it is; ValueError only for unusable input, an incomplete genome, or
    no name at all from the voting steps."""
    gid = _check_gid(genome_id)
    if not _BVBRC_GID.fullmatch(gid):
        raise ValueError(f"{gid!r} is not a BV-BRC genome id")
    steps = [s for s in RASTTK_STEPS if s in set(vote_steps)]
    if "kmer_v2" not in steps or len(steps) != len(set(vote_steps)):
        raise ValueError(f"vote_steps {vote_steps!r}: kmer_v2, and kmer_v1 or not ({RASTTK_STEPS})")
    if not (annotated_at or "").strip():
        raise ValueError(f"{gid}: annotated_at (the run's time) is required")
    pre, out, used = f"fig|{gid}.peg.", {}, set()
    for x in genes:
        if set(x) - _RTL_GENE_FIELDS:
            raise ValueError(f"{gid}: gene {x.get('patric_id')!r}: unknown fields "
                             f"{sorted(set(x) - _RTL_GENE_FIELDS)}")
        pid = x.get("patric_id")
        if not isinstance(pid, str) or not pid.startswith(pre) or not _RTL_GENE.fullmatch(pid[len(pre) - 4:]):
            raise ValueError(f"{gid}: {pid!r} is not one of its own PATRIC ids ('{pre}<n>')")
        fid = pid[4:]
        if fid in out:
            raise ValueError(f"{gid}: gene {pid} twice")
        sha = x.get("sha256") or None
        if sha is not None and not (isinstance(sha, str) and _SHA.fullmatch(sha)):
            raise ValueError(f"{gid}: gene {pid}: bad sha256 {sha!r}")
        if sha is not None and sha not in returned:
            raise ValueError(f"{gid}: gene {pid}: its protein has no result row: the run is "
                             f"incomplete for this genome")
        fn = x.get("function")
        fn = fn.strip() or None if isinstance(fn, str) else fn
        step = x.get("step") or None
        if fn is not None and not isinstance(fn, str):
            raise ValueError(f"{gid}: gene {pid}: function {fn!r}")
        if (fn is None) != (step is None) or (step is not None and step not in RASTTK_STEPS):
            raise ValueError(f"{gid}: gene {pid}: function {fn!r} with step {step!r}")
        if sha is None and fn is not None:
            raise ValueError(f"{gid}: gene {pid}: a name, but no protein")
        hits = x.get("hits")
        if hits is not None and (isinstance(hits, bool) or not isinstance(hits, int)):
            raise ValueError(f"{gid}: gene {pid}: hits {hits!r}")
        prod = x.get("bvbrc_product")
        prod = prod.strip() or None if isinstance(prod, str) else prod
        if step:
            used.add(step)
        out[fid] = {"patric_id": pid, "sha256": sha, "function": fn, "step": step, "hits": hits,
                    "bvbrc_product": prod}
    if not out:
        raise ValueError(f"{gid}: no genes")
    stages = {s.get("name") for s in (annotator.get("workflow") or {}).get("stages") or ()
              if isinstance(s, dict)} if isinstance(annotator, dict) else set()
    lost = sorted(s for s in used if f"annotate_proteins_{s}" not in stages)
    if lost:
        raise ValueError(f"{gid}: genes named by {lost}, which the annotator's workflow does not run")
    order = sorted(out, key=_natural)
    want = {}
    for fid in order:
        x = out[fid]
        if x["step"] in steps:
            want.setdefault(x["function"], []).append((fid, x["step"]))
    if not want:
        raise ValueError(f"{gid}: {len(out)} genes and no name from {steps}: nothing to store")
    hyp = lambda p: not p or is_hypothetical(p, wide=True)      # noqa: E731
    rec = {"genome_id": gid, "schema": SCHEMA_RASTTK_LOCAL, "source": RASTTK_LOCAL,
           "snapshot": snapshot or annotated_at.strip()[:10], "annotated_at": annotated_at.strip(),
           "annotator": annotator, "gene_source": gene_source, "pgfams_available": False,
           "vote_steps": steps, "n_rows": len(out), "n_rows_not_own": 0, "n_rows_own": len(out),
           "n_rows_with_product": sum(len(v) for v in want.values()), "n_rows_with_pgfam": 0,
           "n_no_sequence": sum(1 for x in out.values() if x["sha256"] is None),
           "n_blank": sum(1 for x in out.values() if x["sha256"] and x["function"] is None),
           "n_kmer_v1": sum(1 for x in out.values() if x["step"] == "kmer_v1"),
           "n_bvbrc_named_not_used": sum(1 for x in out.values() if not hyp(x["bvbrc_product"])),
           "pgfams_all": [], "fn": _rtl_fn(want), "genes": {f: out[f] for f in order}}
    return validate_record(rec)


def _inside(path, top):
    """True when `path` is `top` or inside it (both real paths)."""
    return path == top or path.startswith(top.rstrip(os.sep) + os.sep)


def write_rasttk_local_record(record, directory, overwrite=False):
    """Write a 'fv1-rasttk-local' record into `directory`, which is (or becomes) a directory of
    such records only: DIR_MARKER is written into it first. Refused: the repository's store
    (STORE_HOME and below), the scratch store (SCRATCH_PATHS), the default record directories,
    a directory marked for another schema, and one that already holds records but no marker
    (fv1 or SEED records: a store reads the first record of a genome it finds, so the two must
    never share a directory). Returns the path."""
    if record.get("schema") != SCHEMA_RASTTK_LOCAL:
        raise ValueError(f"not a {SCHEMA_RASTTK_LOCAL} record (schema {record.get('schema')!r})")
    validate_record(record)
    d = os.path.realpath(directory)
    # (not DEFAULT_DIRS: PRGR_FUNCTION_DIRS may list this very directory for a build)
    for top in (STORE_HOME, os.path.dirname(os.path.dirname(SCRATCH_PATHS["records"]))):
        if _inside(d, os.path.realpath(top)):
            raise ValueError(f"{d} is inside the BV-BRC record store {top}: give RASTtk (local) "
                             f"records their own directory")
    marked = dir_schema(d)
    if marked is None and os.path.isdir(d):
        with os.scandir(d) as it:
            if any(e.name.endswith(".json.gz") for e in it):
                raise ValueError(f"{d} holds records and no {DIR_MARKER}: not a RASTtk (local) "
                                 f"record directory")
    if marked is None:
        os.makedirs(d, exist_ok=True)
        tmp = os.path.join(d, f"{DIR_MARKER}.tmp{os.getpid()}-{threading.get_ident()}")
        with open(tmp, "w") as fh:
            fh.write(SCHEMA_RASTTK_LOCAL + "\n")
        os.replace(tmp, os.path.join(d, DIR_MARKER))
    return write_record(record, d, overwrite=overwrite)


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
    sch = SCHEMAS[rec["schema"]]
    try:
        _check_dir_for(rec["schema"], d)
    except ValueError as e:
        raise BadRecord(f"{path}: {e}") from None
    fn = rec["fn"]
    meta = {"schema": rec["schema"], "record_source": rec["source"], "snapshot": rec["snapshot"],
            "at": rec.get(sch.at),
            "sha256": hashlib.sha256(raw).hexdigest(), "n_functions": len(fn),
            "n_functions_with_pgfam": sum(1 for e in fn.values() if e["pgfams"]),
            "pgfams_available": rec["pgfams_available"] if "pgfams_available" in sch.extra else True}
    meta.update({c: rec[c] for c in _COUNTS})
    if rec["schema"] == SCHEMA_SEED:
        meta["seed"] = {k: rec[k] for k in _SEED_FIELDS}
    elif rec["schema"] == SCHEMA_RASTTK_LOCAL:
        ann = rec["annotator"]
        meta[RASTTK_LOCAL] = {
            **{k: rec[k] for k in ("vote_steps", "n_rows_own", "n_no_sequence", "n_blank",
                                   "n_kmer_v1", "n_bvbrc_named_not_used")},
            "n_functions_kmer_v1_only": sum(1 for e in fn.values() if "kmer_v2" not in e["n_by_step"]),
            "image": ann.get("image"), "run_folder": ann.get("run_folder"),
            "annotator_sha256": hashlib.sha256(json.dumps(ann, sort_keys=True).encode()).hexdigest(),
            "genes_fetched_at": rec["gene_source"].get("fetched_at")}
    n = len(sch.own_prefix(gid)) if sch.strip else 0   # feature ids without the genome's own prefix
    V = list(fn.values())
    pgs = sorted(set(rec["pgfams_all"]))
    pgf = np.array(_pgf_ints(pgs), dtype=np.int32)      # 8 digits: sorted as strings and as numbers
    num = dict(zip(pgs, pgf.tolist()))
    cols = [[e["n"] for e in V], [e["fid"][n:] for e in V],
            [None if e["fid_pg"] is None else 0 if e["fid_pg"] == e["fid"] else e["fid_pg"][n:] for e in V],
            [None if e["pgfam"] is None else num[e["pgfam"]] for e in V],
            [0 if len(e["pgfams"]) < 2 else [num[p] for p in e["pgfams"]] for e in V],
            [e["figfam"] for e in V], [e["plfam"] for e in V], [e["gene"] for e in V]]
    if rec["schema"] == SCHEMA_RASTTK_LOCAL:            # a 9th column: the step of each fid
        genes = rec["genes"]
        cols.append([genes[e["fid"]]["step"] for e in V])
    return (d, gid, st.st_size, st.st_mtime_ns, json.dumps(meta, separators=(",", ":")), list(fn),
            _pack(np.diff(pgf, prepend=np.int32(0))),
            zlib.compress(orjson.dumps(cols), 6))


class SourceFeature(NamedTuple):
    """The feature a genome contributes for a key. `function` is the whole string on the feature
    (for a role, the string the single function was split from). The other fields are fv1's;
    `step` is the naming step of fid in a RASTtk (local) record ('kmer_v2' / 'kmer_v1'), else None."""
    genome_id: str
    origin: str                 # the record's source: 'bvbrc', 'seed' or 'rasttk_local'
    function: str
    n: int
    fid: str
    fid_pg: Optional[str]
    pgfam: Optional[str]
    pgfams: tuple
    figfam: Optional[str]
    plfam: Optional[str]
    gene: Optional[str]
    step: Optional[str] = None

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
        sch = SCHEMAS[SOURCE_SCHEMA[origin]]            # the prefix _parse_record stripped, if any
        self.pre = sch.own_prefix(gid) if sch.strip else ""
        if len(cols) not in (8, 9):
            raise FunctionStoreError(f"genome {gid}: {len(cols)} source columns in the index")
        self._where = {"string": {s: [i] for i, s in enumerate(strings)}}

    def feature(self, i):
        n, fid, fpg, pg, pgs, figfam, plfam, gene = (c[i] for c in self.cols[:8])
        fid, pg = self.pre + fid, None if pg is None else _pgf_name(pg)
        return SourceFeature(
            self.gid, self.origin, self.strings[i], n, fid,
            None if fpg is None else fid if fpg == 0 else self.pre + fpg, pg,
            tuple(map(_pgf_name, pgs)) if pgs else (pg,) if pg else (), figfam, plfam, gene,
            self.cols[8][i] if len(self.cols) > 8 else None)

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
        # role: a PGFam first, then (RASTtk (local) records) a string the stronger step named,
        # then the function alone; step is None for every other record, so their rank is as before
        rank = (lambda f, i: (f.pgfam is None, f.step in WEAK_STEPS, len(self.parts[i]) > 1)) \
            if key == "role" else (lambda f, i: (f.pgfam != value,))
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
               Never a directory marked for RASTtk (local) records (DIR_MARKER).
    set_cache, source_cache   genomes whose string sets / source features stay in memory. The
               integer arrays of every genome used stay (about 6 kB per genome and key).
    accept     the annotation sources the caller reads: a directory marked for records of
               another source is skipped (self.skipped_dirs, report()), and the marked
               directories it reads must come before every unmarked one, since they replace the
               BV-BRC records of the same genomes. None (every caller written before the marker)
               refuses a marked directory: ValueError, so a call site that was not taught the
               marker stops instead of reading or skipping it unannounced.
               Unmarked directories are read whatever their records' source; the vote's source
               gate judges those (consensus_vote.split_by_source).
    The index keys the rows of a marked directory apart from the directory's own path, so code
    that does not know the marker never finds such a row and parses the file itself (and refuses
    it: an unknown schema).

    Call ensure() once per batch with every genome the batch needs. Lookups also work without it,
    one record at a time. Within one store a genome is read once: a record replaced on disk while
    a run is going does not change that run. Safe to use from threads; a forked or pickled copy
    opens its own connections. Integer ids are those of the index file: the same in every process
    that uses it, not between two index files."""

    def __init__(self, dirs=DEFAULT_DIRS, index=DEFAULT_INDEX, fetch_dir=None, log=print,
                 set_cache=1024, source_cache=128, accept=None):
        note_scratch(*(k for k, v, d in (("records", dirs, DEFAULT_DIRS), ("index", index, DEFAULT_INDEX))
                       if v is d))
        dirs = [dirs] if isinstance(dirs, (str, os.PathLike)) else list(dirs)
        self.dirs = [os.path.realpath(d) for d in dirs]
        for d in self.dirs:
            if not os.path.isdir(d):
                raise FileNotFoundError(f"record directory {d} does not exist")
        self.fetch_dir = None if fetch_dir is None else os.path.realpath(fetch_dir)
        if self.fetch_dir and dir_schema(self.fetch_dir) is not None:
            raise ValueError(f"{self.fetch_dir} is marked for {dir_schema(self.fetch_dir)!r} records "
                             f"({DIR_MARKER}): BV-BRC records are never fetched into it")
        if self.fetch_dir and self.fetch_dir not in self.dirs:
            os.makedirs(self.fetch_dir, exist_ok=True)
            self.dirs.append(self.fetch_dir)
        if not self.dirs:
            raise ValueError("no record directory")
        self.markers = {d: dir_schema(d) for d in self.dirs}
        bad = {d: m for d, m in self.markers.items() if m is not None and m not in SCHEMAS}
        if bad:
            raise ValueError(f"record directories marked for unknown schemas: {bad}")
        self.skipped_dirs = []
        if accept is None:
            # a caller that names no source predates the marked directories: it must not read one
            # (or skip one) without saying so, so a missed call site stops instead of mixing
            marked = [d for d in self.dirs if self.markers[d] is not None]
            if marked:
                raise ValueError(f"record directories {marked} are marked for "
                                 f"{sorted({self.markers[d] for d in marked})} records "
                                 f"({DIR_MARKER}): open the store with accept=(sources), which "
                                 f"reads them when their source is accepted and skips them "
                                 f"otherwise")
        else:
            accept = tuple(sorted(set([accept] if isinstance(accept, str) else accept)))
            if not accept or any(a not in SOURCE_SCHEMA for a in accept):
                raise ValueError(f"accept must name sources of {sorted(SOURCE_SCHEMA)}, not {accept!r}")
            keep = []
            for d in self.dirs:
                m = self.markers[d]
                (keep if m is None or SCHEMAS[m].source in accept else self.skipped_dirs).append(d)
            self.dirs = keep
            if not self.dirs:
                raise ValueError(f"no record directory of the accepted sources {accept} "
                                 f"(skipped {self.skipped_dirs})")
            if "bvbrc" in accept and all(self.markers[d] is not None for d in self.dirs):
                # only marked directories: every BV-BRC genome would read as having no record, and
                # a vote would drop its BV-BRC neighbours under a stamp that says it read them
                raise ValueError(f"no BV-BRC record directory among {self.dirs}: accept {accept} "
                                 f"reads BV-BRC records, so list their directory too (after the "
                                 f"marked ones)")
            first_plain = next((i for i, d in enumerate(self.dirs) if self.markers[d] is None), None)
            late = ([d for d in self.dirs[first_plain:] if self.markers[d] is not None]
                    if first_plain is not None else [])
            if late:
                raise ValueError(f"RASTtk (local) record directories {late} come after a BV-BRC "
                                 f"record directory: list them first, they replace its records")
        self.accept = accept
        # the index key of each directory: a marked one apart from its path (class docstring)
        self._dkey = {d: d if m is None else f"{d}#schema={m}" for d, m in self.markers.items()}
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

    @property
    def overlay_sources(self):
        """The sources of the marked directories this store reads (sorted; () for none): what a
        caller must name in its stamps, since those records replace BV-BRC's."""
        return tuple(sorted({SCHEMAS[self.markers[d]].source for d in self.dirs
                             if self.markers.get(d) is not None}))

    def overlay_vote_steps(self):
        """{vote steps (tuple): number of records} over every record in the marked RASTtk (local)
        directories this store reads (each indexed on the way): what a build compares with the
        steps it declares, since the records, not the build, decide which names vote."""
        gids = sorted({f[:-8] for d in self.dirs if self.markers.get(d) == SCHEMA_RASTTK_LOCAL
                       for f in os.listdir(d) if f.endswith(".json.gz")})
        if not gids:
            return {}
        self.ensure(gids, strict=True)
        out = Counter()
        for g in gids:
            p = self.provenance(g)
            if p["source"] != RASTTK_LOCAL:
                raise FunctionStoreError(f"{g}: a record in a RASTtk (local) directory reads as "
                                         f"{p['source']!r}")
            out[tuple(p["rasttk_local"]["vote_steps"])] += 1
        return dict(out)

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
                    dk = self._dkey[d]
                    old = con.execute("SELECT rid FROM record WHERE dir=? AND gid=?", (dk, gid)).fetchone()
                    for tab in ("record", "content", "source") if old else ():
                        con.execute(f"DELETE FROM {tab} WHERE rid=?", old)
                    rid = con.execute("INSERT INTO record(dir, gid, size, mtime_ns, meta) VALUES(?,?,?,?,?)",
                                      (dk, gid, size, mt, meta)).lastrowid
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
            "(SELECT value FROM json_each(?))", (self._dkey[d], json.dumps(list(gids))))}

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
            why = (f"its SEED annotation did not run {FAMILY_STAGE}" if rec.meta["schema"] == SCHEMA_SEED
                   else "its RASTtk (local) annotation (k-mer stages only) assigns no PGFam")
            raise KeyUnavailable(f"genome {gid}: {why}, so its PGFams are unknown (not absent)")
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

    def require(self, gids, key, what="genome", sources=None):
        """The genomes' key sets, {gid: frozenset}, or an error naming the first one this store
        cannot answer for: MissingGenome (no record in any directory) or KeyNotCarried (a record
        that carries no value of `key`), or, with `sources`, SourceNotAccepted (a record of an
        annotation source not in `sources`). For the genomes whose CONTENT a build is made of -- the
        built reps of a function-keyed vote -- where an absent or empty record must never pass
        as 'this genome has no genes': the build would be made of relatives alone, or of
        nothing. A relative is a different matter: the vote's keep filter drops one without a
        record and counts it (consensus_vote.keep_filter)."""
        out = {}
        for gid in dict.fromkeys(str(g) for g in gids):
            got = self.keys(gid, key)            # MissingGenome when there is no record
            src = self.provenance(gid)["source"]
            if sources is not None and src not in sources:
                raise SourceNotAccepted(f"the record of {what} {gid} is a {src} annotation, and this "
                                        f"build accepts {tuple(sources)}")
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
            return _Sources(str(gid), schema_of(rec.meta["schema"]).source,
                            self.to_names("string", sids), orjson.loads(zlib.decompress(blob)), parts)
        return self._srcs.get(str(gid), make)

    def source(self, gid, value, key):
        """The SourceFeature a genome contributes for a key it carries; KeyNotCarried otherwise.
          string  fv1's source feature: the first one with a PGFam, else the first.
          role    among the strings holding the function: one with a PGFam first, then (a RASTtk
                  (local) record) one not named by a weak step (WEAK_STEPS), then one that is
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
        """Where the genome's annotation comes from: genome_id, source ('bvbrc' | 'seed' |
        'rasttk_local', from the schema: SCHEMAS), schema, record_source, snapshot, at (fetch or
        annotation time, Central), path, sha256 (of the record file), pgfams_available, the row
        counts, n_functions, n_functions_with_pgfam; for 'seed' also seed: {server_url,
        organism_name, genetic_code, stages, ...}; for 'rasttk_local' also rasttk_local:
        {vote_steps, n_rows_own, n_no_sequence, n_blank, n_kmer_v1, n_bvbrc_named_not_used,
        n_functions_kmer_v1_only, image, run_folder, annotator_sha256, genes_fetched_at}."""
        rec = self._resolve(gid)
        return {"genome_id": str(gid), "source": schema_of(rec.meta["schema"]).source,
                "path": record_path(rec.dir, gid), **rec.meta}

    def record(self, gid, verify=False):
        """The whole JSON record, read from disk (a SEED record's gene list is only here).
        verify: the file must still be the one this store indexed (its sha256): a record replaced
        on disk while a run is going raises FunctionStoreError instead of being read, so a run that
        builds content from the record (consensus_vote.rasttk_rep_dict) reads one version only."""
        rec = self._resolve(gid)
        path = record_path(rec.dir, gid)
        with open(path, "rb") as fh:
            raw = fh.read()
        if verify:
            want, got = rec.meta.get("sha256"), hashlib.sha256(raw).hexdigest()
            if got != want:
                raise FunctionStoreError(
                    f"genome {gid}: the record {path} changed on disk after this store indexed it "
                    f"(sha256 {got[:12]}, indexed {str(want)[:12]}); a run reads one version of "
                    f"each record")
        return json.loads(gzip.decompress(raw))

    def is_near_empty(self, gid, max_functions=NEAR_EMPTY_MAX_FUNCTIONS):
        """True when this genome's record is near-empty (NEAR_EMPTY_MAX_FUNCTIONS): no PGFam row
        at all and fewer than `max_functions` distinct function strings. Read from the index row,
        so no record file is opened. MissingGenome when the store has no record for it -- "no
        record" and "a record that says almost nothing" are different things, and the vote's keep
        filter already counts the first.

        A record of a re-annotated genome (RASTtk (local)) carries no PGFam either, so what
        decides it there is the name count: of the 312 records the local RASTtk run wrote, 311
        pass (81 to 2,884 names, median 1,106) and one does not, 2841811.3, whose 160 genes gave
        81 names."""
        m = self._resolve(gid).meta
        return not m["n_rows_with_pgfam"] and m["n_functions"] < int(max_functions)

    def near_empty(self, gids, max_functions=NEAR_EMPTY_MAX_FUNCTIONS):
        """The near-empty genomes among `gids`, sorted (is_near_empty); a genome with no record
        is left out, since it is not a record this store can judge."""
        out = []
        for g in dict.fromkeys(str(x) for x in gids):
            try:
                if self.is_near_empty(g, max_functions):
                    out.append(g)
            except MissingGenome:
                continue
        return sorted(out)

    def available(self):
        """Every genome id with a record file in the store's directories, now."""
        return {f[:-8] for d in self.dirs for f in os.listdir(d) if f.endswith(".json.gz")}

    def report(self):
        """What this store has read and what it could not (JSON-ready)."""
        metas = [r.meta for r in self._recs.values()]
        return {
            "dirs": self.dirs, "index": self.index, "genomes": len(metas),
            "accept": list(self.accept) if self.accept is not None else None,
            "skipped_dirs": list(self.skipped_dirs),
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
        p.add_argument("--accept", action="append", choices=sorted(SOURCE_SCHEMA),
                       help="annotation source read from marked directories (repeatable; needed "
                            "when a --dir is marked, e.g. --accept bvbrc --accept rasttk_local)")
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
    st = FunctionStore(dirs, a.index, fetch_dir, accept=a.accept)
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
