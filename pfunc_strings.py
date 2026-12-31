#!/usr/bin/env python
"""
pfunc_strings.py -- E3 feature probabilities in the FUNCTION namespace: the same estimator as
pfunc_estimator.py (PE), keyed on function strings or single functions instead of BV-BRC PGFams.

    q_f = (sum_j w_j 1[K_f & K(g_j)] + alpha * has * pi_c(K_f)) / (sum_j w_j + alpha * has)

Everything but the key is PE's: the neighbour rule (PE.neighbours_from_decisions, species dedup,
K = 100, tau = 0.02, reps first, the stage-0 filter and the no-survivor fallback), the clade
back-off (family, else order, >= MIN_CLADE = 3 member species, at most MAX_CLADE_SPECIES = 100 in
the sha1 cap order), alpha = 2, MIN_N = 1, and the clamps. The arithmetic is PE's own
`e3_probabilities`, called with a key view of a function_strings.FunctionStore, so a comparison of
the three keys is a comparison of keys alone (tests/test_pfunc_strings.py::test_same_arithmetic_as_pe_on_equivalent_sets).

KEYS (function_strings.KEYS)
  'role'    THE key (Andrew, 2026-12-22, about 12:53 PM CST: "yes split multi-function proteins
            into their constituent function strings"): each single function of a feature's product
            text, split with ModelSEED's rule and matched on normalize_role. EC digits stay in the
            key, so 'X (EC 1.2.3.4)' and 'X' are different keys (the model builder's own
            behavior; function_strings docstring).
  'string'  the whole product text: a comparison arm only.
  'pgfam'   PE's key. reweight_asv(key='pgfam') and estimator_metadata(key='pgfam') delegate to PE
            unchanged, so ONE flag switches a builder between the namespaces and the shipped
            default (PGFam) is reproduced exactly, byte for byte, as long as that flag is not set.
            Nothing in this module changes any released output: no existing file imports it.

WHAT A FEATURE'S KEY SET IS
  In the PGFam namespace a feature's family is looked up (its own PGFAM alias, else a product match
  over the source genomes: PE.resolve_feature_pgfams). In the function namespace the feature's own
  product text IS the key, so resolve_feature_keys needs no lookup and no source genome, and a
  feature is unresolved only when it carries no function string at all. One multi-function feature
  therefore has several role keys, as a set-valued feature (PE's 'any of the feature's PGFams'
  rule, which is this module's 'any of the feature's roles').

THE CLADE CATALOGUE (build_clade_catalogue)
  The PGFam catalogue's member universe is the shared PGFam cache; here it is the FunctionStore's
  records. Same output shape and same guarantees, plus:
    - resumable: every batch is appended to <out>.partial.json, and a rebuild of the same store
      continues from it instead of resolving the taxids again -- only when that file (or the
      finished catalogue it resumes from) carries this fix's taxdump stamp for the same dump;
    - taxonomy: species, genus, family and order come from the NCBI taxdump WITH merged.dmp
      (ncbi_taxdump), a retired taxon id mapped to its current id first, and _meta.taxdump is
      ncbi_taxdump.taxdump_stamp (its marker is what catalogue_taxonomy_ok requires);
    - dated: 'generated' in Central time, and the record snapshots counted;
    - digest-stamped: store_digest() hashes the records' (genome, size, mtime) rows, so
      catalogue_is_current() can tell whether records were added or rewritten since. The PGFam
      catalogue stamps its cache's size and mtime; a directory of 50,000+ files needs the digest.
    - genus: the catalogue also stores each genome's genus, which the PGFam one does not. The
      clade ranks are unchanged (CLADE_RANKS = family, order); the genus is for diagnostics and
      for `exclude_genus`, which a leakage-controlled benchmark needs (its holdout blocks genera).
  A genome whose record holds no function string is excluded from the member universe and counted,
  as the PGFam catalogue excludes an empty PGFam list: counting it would assert that the genome
  lacks every function.

COVERAGE
  A clade member or neighbour without a record is NOT silently dropped: e3_probabilities counts it
  (n_members_no_record / n_neighbours_no_record, the names and the weight shares of what was lost,
  member_coverage and neighbour_weight_coverage), the prior is dropped when fewer than MIN_CLADE
  members are usable, and strict=True raises MissingGenome instead. With the store still being
  filled, those counts say how much of each clade the catalogue could actually price.

Public API
  KEY_DEFAULT, KEYS, K, TAU, ALPHA, MIN_CLADE, MIN_N, HITS_USED, CLADE_RANKS, MAX_CLADE_SPECIES
  estimator_id(key) ; estimator_metadata(key=..., dedup=..., mode=..., min_n=..., content=...)
  neighbours_from_decisions / neighbours_from_hits / stage0_hits / prior_anchor  (PE's own)
  store_digest(dirs, gids=None) ; build_clade_catalogue(...) ; load_clade_catalogue(path)
  plain_dirs(dirs): the unmarked record directories, the only ones a catalogue is built from
  catalogue_meta(path) ; catalogue_is_current(cat_or_meta, dirs) ; catalogue_drift(cat, dirs)
  catalogue_taxonomy_ok(meta) ; catalogue_taxonomy_message(...) ; catalogue_rebuild_command(...)
  taxdump_paths() ; load_taxdb(...) ; resolve_taxid(taxid, taxdb)
  CladeCatalogue ; clade_members(anchor, catalogue, ...)
  key_sets(store, key) ; e3_probabilities(feature_keys, neighbours, members, keys, ...)
  resolve_feature_keys(genome_obj, key=...) ; source_digest(src) ; source_digests(gids, sources)
  required_genomes(rec, catalogue, ...) ; reweight_asv(genome_obj, rec, sources, ..., key=...)
  probability_description(...)
CLI
  pfunc_strings.py build-catalogue [--dir D ...] [--index I] [--out P] [--ids F] [--no-resume]
  pfunc_strings.py rebuild-command [--out P]
  pfunc_strings.py show-catalogue --out P

Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from collections import Counter

import function_strings as F
import ncbi_taxdump as NT
import pfunc_estimator as P

ROOT = os.path.dirname(os.path.abspath(__file__))

# --------------------------------------------------------------------------- constants (PE's)
KEYS = F.KEYS                       # ('pgfam', 'string', 'role')
KEY_DEFAULT = "role"                # Andrew, 2026-12-22: split; 'string' is a comparison arm
FUNCTION_KEYS = ("string", "role")  # the keys this module estimates in; 'pgfam' delegates to PE
K = P.K                             # 100 neighbours
TAU = P.TAU                         # 0.02
ALPHA = P.ALPHA                     # 2.0 (re-validated on the pilot groups only; see RESULTS)
MIN_CLADE = P.MIN_CLADE             # >= 3 member species
MIN_N = P.MIN_N                     # E3 prices every selection size, n = 1 included
HITS_USED = P.HITS_USED             # first 100 hits
MAX_CLADE_SPECIES = P.MAX_CLADE_SPECIES
CLADE_RANKS = P.CLADE_RANKS         # ('family', 'order'); 'genus' is stored, never a clade rank
CLADE_FIELDS = ("species", "genus", "family", "order")
ESTIMATOR_NAME = P.ESTIMATOR_NAME

# The neighbour rule is PE's, unchanged and not re-implemented.
neighbours_from_decisions = P.neighbours_from_decisions
neighbours_from_hits = P.neighbours_from_hits
stage0_hits = P.stage0_hits
prior_anchor = P.prior_anchor
apply_to_genome = P.apply_to_genome
species_key = P.species_key

DEFAULT_CATALOGUE = F.DEFAULT_CATALOGUE     # beside the records and their index (function_strings:
#                                             WHERE THE STORE IS; env PRGR_FUNCTION_CATALOGUE)

ALL_ZERO_REASON = "every estimate was 0 (the base probability is kept)"
NO_KEY_REASON = "no feature carries a function string"


def estimator_id(key=KEY_DEFAULT):
    """The estimator's id string, PE.ESTIMATOR_ID with the key named ('E3|K=100|tau=0.02|
    family->order|alpha=2|role'). key='pgfam' returns PE.ESTIMATOR_ID itself."""
    if key == "pgfam":
        return P.ESTIMATOR_ID
    _check_function_key(key)
    return f"{ESTIMATOR_NAME}|K={K}|tau={TAU}|family->order|alpha={ALPHA:g}|{key}"


def _check_function_key(key):
    if key not in FUNCTION_KEYS:
        raise ValueError(f"key must be one of {FUNCTION_KEYS} here (PGFams are "
                         f"pfunc_estimator's); got {key!r}")
    return key


# =========================================================================== taxonomy
def taxdump_paths(directory=None):
    """(nodes.dmp, names.dmp, merged.dmp) of ONE NCBI dump: ncbi_taxdump.taxdump_paths().
    PRGR_TAXDUMP_DIR (or `directory`), else this repository's own copies, else the live prFBA
    checkout's (the worktrees do not carry the dumps: they are untracked). merged.dmp must sit
    beside the chosen nodes.dmp or beside its real path; a dump without it raises
    ncbi_taxdump.MergedDmpMissing (never a quiet two-file load), no dump at all
    ncbi_taxdump.TaxdumpNotFound (a FileNotFoundError). The name is kept for the callers of the
    earlier (nodes, names) pair; each must unpack three values now."""
    return NT.taxdump_paths(directory)


def load_taxdb(nodes_dmp=None, names_dmp=None, merged_dmp=None):
    """ncbi_taxdump.load_taxdb (taxopy WITH merged.dmp, keep_files=True, cached per process and
    dump) on taxdump_paths() when neither nodes_dmp nor names_dmp is given; a (nodes, names) pair
    takes merged.dmp from beside nodes.dmp unless merged_dmp is given, and one of the two alone is
    a ValueError (two dumps are never paired). Because ncbi_taxdump keeps the TaxDb it returns,
    dropping one's own reference frees nothing: a caller done with the taxonomy also calls
    ncbi_taxdump.release_taxdb()."""
    if nodes_dmp is None and names_dmp is None:
        nodes_dmp, names_dmp, dflt = taxdump_paths()
        merged_dmp = merged_dmp or dflt
    return NT.load_taxdb(nodes_dmp, names_dmp, merged_dmp)


_TAXDB = None


def _auto_taxdb():
    """load_taxdb() ONCE per process (PE._auto_taxdb's rule): taxdb='auto' is passed per anchor,
    and reading the dumps costs tens of seconds. A caller that is done with the taxonomy frees it
    in two steps, as prepare_pfunc does for PE: it sets `pfunc_strings._TAXDB = None` AND calls
    ncbi_taxdump.release_taxdb(), because the TaxDb also stays in ncbi_taxdump.load_taxdb's
    per-process cache (clearing _TAXDB alone frees no memory)."""
    global _TAXDB
    if _TAXDB is None:
        _TAXDB = load_taxdb()
    return _TAXDB


def resolve_taxid(taxid, taxdb):
    """(species_taxid, genus, family, order) for an NCBI taxid; missing ranks are None, and an
    unknown taxid (a deleted taxon, or any taxopy failure) gives four Nones. PE.resolve_taxid plus
    the genus: a retired id is mapped to its current id first (ncbi_taxdump.current_taxid_in, the
    TaxDb's own merged.dmp map), so the species taxid is always a current id, never the retired
    id that taxopy keeps as the first element of its lineage."""
    import taxopy
    if taxid is None:
        return (None, None, None, None)
    try:
        t = taxopy.Taxon(NT.current_taxid_in(taxdb, int(taxid)), taxdb)
        rn = t.rank_name_dictionary
        sp = t.rank_taxid_dictionary.get("species")
        return (int(sp) if sp is not None else None, rn.get("genus") or None,
                rn.get("family") or None, rn.get("order") or None)
    except Exception:
        return (None, None, None, None)


_taxid_of = P._taxid_of


# =========================================================================== store digest
def store_digest(dirs=None, gids=None, store=None):
    """What the catalogue was built from: {'n_records', 'sha256', 'by_dir', 'dirs', 'newest'}.

    sha256 is over the lines '<genome_id> <size> <mtime_ns>\\n' of every record file, in the
    order (directory as given, then genome id), so adding, removing or rewriting one record
    changes it. `gids` restricts the digest to a genome list (an explicit build list);
    `store` (a FunctionStore) supplies the directories. A directory marked for RASTtk (local)
    records (function_strings.DIR_MARKER) is left out: the catalogue is built over the BV-BRC
    records alone (build_clade_catalogue), so a build that also reads such a directory still
    finds its catalogue current."""
    dirs = plain_dirs(dirs or (store.dirs if store else F.DEFAULT_DIRS))
    want = None if gids is None else {str(g) for g in gids}
    h = hashlib.sha256()
    by_dir, n, newest = {}, 0, 0
    for d in dirs:
        names = sorted(f[:-8] for f in os.listdir(d) if f.endswith(".json.gz"))
        if want is not None:
            names = [g for g in names if g in want]
        by_dir[d] = len(names)
        for g in names:
            st = os.stat(F.record_path(d, g))
            h.update(f"{g} {st.st_size} {st.st_mtime_ns}\n".encode())
            newest = max(newest, st.st_mtime_ns)
            n += 1
    return {"dirs": dirs, "by_dir": by_dir, "n_records": n, "sha256": h.hexdigest(),
            "newest_record": (time.strftime("%Y-%m-%dT%H:%M:%S%z", time.localtime(newest / 1e9))
                              if newest else None)}


# =========================================================================== clade catalogue
class CladeCatalogue:
    """genomes {gid: (species_taxid, genus, family, order)} -- the clade member universe, the
    FunctionStore's records that hold at least one function string -- and taxa {taxid: (...)}
    for anchors outside it. Same role as PE.CladeCatalogue, one field wider; the per-rank
    species index is built lazily. As PE's, a catalogue built before the merged.dmp fix
    (catalogue_taxonomy_ok False) loads and can be inspected (its _meta, catalogue_drift), but
    ranks_for and the species index raise PE.CatalogueTaxonomyError instead of answering."""

    def __init__(self, genomes, taxa=None, meta=None):
        self.genomes = {str(g): tuple(v) for g, v in genomes.items()}
        self.taxa = {int(t): tuple(v) for t, v in (taxa or {}).items()}
        self.meta = meta or {}
        self.path = None
        self._index = None
        self._species = None
        self.n_taxdb_lookups = 0

    @property
    def taxonomy_ok(self):
        """catalogue_taxonomy_ok(self.meta), read at every call."""
        return catalogue_taxonomy_ok(self.meta)

    @property
    def species_keys(self):
        """PE.CladeCatalogue.species_keys: every species taxid this catalogue answers with (its
        genomes' and its stored 'taxa''s, plus those of the taxopy lookups ranks_for stored since);
        PE.excluded_species_ids excludes such an id as it is, reading no dump."""
        if self._species is None:
            self._build_index()
        return self._species

    def require_taxonomy(self):
        """Raise P.CatalogueTaxonomyError (with the rebuild command) for a catalogue built before
        the merged.dmp fix; the message makes no claim about what the caller wrote."""
        if not self.taxonomy_ok:
            st = self.meta.get("store") or {}
            raise P.CatalogueTaxonomyError(catalogue_taxonomy_message(
                f"the function-namespace clade catalogue {self.path or '(given in memory)'}",
                catalogue_rebuild_command(P.rebuilt_catalogue_path(self.path or DEFAULT_CATALOGUE),
                                          st.get("dirs"), self.meta.get("index") or F.DEFAULT_INDEX)
                + " --no-resume", tail=None,
                new_path=P.rebuilt_catalogue_path(self.path or DEFAULT_CATALOGUE)))

    def _build_index(self):
        self.require_taxonomy()
        idx = {r: {} for r in CLADE_RANKS}
        for g, v in self.genomes.items():
            sp = v[0]
            if sp is None:
                continue
            for r in CLADE_RANKS:
                lab = v[CLADE_FIELDS.index(r)]
                if lab is not None:
                    idx[r].setdefault(lab, {}).setdefault(sp, []).append(g)
        self._index = {}
        for r, labs in idx.items():
            self._index[r] = {}
            for lab, sps in labs.items():
                order_sp = sorted(sps, key=lambda s: hashlib.sha1(str(s).encode()).hexdigest())
                self._index[r][lab] = [(s, sorted(sps[s])) for s in order_sp]
        self._species = {v[0] for v in (*self.genomes.values(), *self.taxa.values())
                         if v[0] is not None}

    def ranks_for(self, genome_id, taxdb=None):
        """(species, genus, family, order) of a genome: its own entry, else its prefix taxid in
        'taxa', else a taxopy lookup when `taxdb` is given ('auto' loads the dump, with
        merged.dmp, once). P.CatalogueTaxonomyError for a catalogue built before the fix."""
        self.require_taxonomy()
        g = str(genome_id)
        v = self.genomes.get(g)
        if v is not None:
            return v
        t = _taxid_of(g)
        if t is not None and t in self.taxa:
            return self.taxa[t]
        if taxdb is not None and t is not None:
            if isinstance(taxdb, str) and taxdb == "auto":
                taxdb = _auto_taxdb()
            v = resolve_taxid(t, taxdb)
            self.taxa[t] = v
            if self._species is not None and v[0] is not None:
                self._species.add(v[0])
            self.n_taxdb_lookups += 1
            return v
        return (None, None, None, None)


def _as_catalogue(catalogue):
    if isinstance(catalogue, CladeCatalogue):
        return catalogue
    if isinstance(catalogue, dict) and "genomes" in catalogue:
        return CladeCatalogue(catalogue["genomes"], catalogue.get("taxa"), catalogue.get("_meta"))
    return CladeCatalogue(catalogue)


def clade_members(anchor_gid, catalogue, exclude_species=None, exclude_genomes=None,
                  exclude_genus=None, taxdb=None, min_clade=MIN_CLADE,
                  max_species=MAX_CLADE_SPECIES):
    """The anchor's clade: (rank | None, [member genome ids]), PE.clade_members' rule exactly
    (family, back off to order; one genome per species, the smallest id; at most `max_species`
    species in the sha1 order; a rank with fewer than `min_clade` members is skipped, and no
    admissible rank means no prior), on this catalogue's genomes. `exclude_genus` is the extra
    exclusion the PGFam catalogue cannot do (its genomes carry no genus): a genus-blocked
    benchmark removes the source's whole genus, not only its species.

    `exclude_species` may hold retired NCBI ids, as in PE.clade_members (PE.excluded_species_ids):
    an id that is one of the catalogue's species keys is excluded as it is, with no dump read; any
    other id is excluded together with its current id, through the merged.dmp of the catalogue's
    stamped dump when that file is here unchanged, else the default dump's (said once on stderr;
    TaxdumpNotFound with neither). So a source filed under a retired id loses its own species,
    keyed here by the current id. A hand-built catalogue maps a non-key id with the default dump;
    with none found it raises when PRGR_TAXDUMP_DIR is set and compares the raw id (said once)
    when it is not. `exclude_genus` holds names and needs no mapping (resolve_taxid gives a retired
    id the current id's genus)."""
    cat = _as_catalogue(catalogue)
    if cat._index is None:
        cat._build_index()
    v = cat.ranks_for(anchor_gid, taxdb=taxdb)
    exs = P.excluded_species_ids(exclude_species, cat.meta, cat.species_keys)
    exg = {str(g) for g in (exclude_genomes or ())}
    exgen = {str(x) for x in (exclude_genus or ()) if x}
    for rank in CLADE_RANKS:
        lab = v[CLADE_FIELDS.index(rank)]
        if lab is None:
            continue
        members = []
        for sp, gl in cat._index[rank].get(lab, ()):
            if sp in exs:
                continue
            g = next((x for x in gl
                      if x not in exg and (not exgen or cat.genomes[x][1] not in exgen)), None)
            if g is None:
                continue
            members.append(g)
            if len(members) >= max_species:
                break
        if len(members) >= min_clade:
            return rank, members
    return None, []


def build_clade_catalogue(store=None, dirs=None, index=F.DEFAULT_INDEX, out_path=DEFAULT_CATALOGUE,
                          taxdb=None, gids=None, resume=True, batch=5000, parse_workers=1,
                          log=print):
    """Build (or continue) the function-namespace clade catalogue from a FunctionStore.

    One pass over the store's records: each genome is indexed (FunctionStore.ensure, which parses
    only files the index does not already hold), kept when its record carries at least one
    function string, and given (species, genus, family, order) from the taxid in its genome id
    through taxopy on taxdump_paths() WITH merged.dmp -- the same dump as the hit lineage and the
    PGFam catalogue -- a retired taxid mapped to its current id first (resolve_taxid).

    _meta.taxdump is ncbi_taxdump.taxdump_stamp of the dump used (PE.taxdump_of: a taxopy TaxDb
    passed in stamps the files it was read from and is refused when read without merged.dmp; with
    no taxdb, or a test double, the stamp names taxdump_paths(), which must then exist). The dump
    is looked up before anything is read or written.

    Resumable: after every batch the resolved rows are appended to <out_path>.partial.json, which
    carries the same taxdump stamp. A later call with the same store reads it (or, without one,
    the finished catalogue at out_path), skips those genomes and resolves only the new ones, so a
    catalogue can be built while the fetch is still running and finished afterwards with the same
    command (resume=False starts again). A resume source is used only when its _meta.taxdump
    passes ncbi_taxdump.stamp_is_current_rule (made with merged.dmp and mapped ids) and names the
    same dump (ncbi_taxdump.same_dump); otherwise the build starts again from every record and
    logs one line saying why: rows of a catalogue made before the fix give a genome filed under a
    retired taxid no species (or a species of its own), and rows of another dump are another
    taxonomy.

    Returns the _meta dict. The file is {'_meta', 'genomes', 'taxa'}, written atomically;
    'genomes' holds only usable members (a record with no function string is excluded and
    counted), 'taxa' every prefix taxid seen, for anchors outside the store.
    """
    t0 = time.time()
    _note_default(out_path)
    dump = P.taxdump_of(taxdb, default=taxdump_paths)    # before anything is read or written
    stamp = NT.taxdump_stamp(dump)
    st = store or F.FunctionStore(dirs or F.DEFAULT_DIRS, index, log=log, accept=("bvbrc",))
    if st.overlay_sources or st.skipped_dirs:
        raise ValueError(f"the clade catalogue is built over BV-BRC (and SEED) record directories "
                         f"only; this store lists marked ones ({st.overlay_sources or 'skipped'}: "
                         f"{[d for d in st.dirs if F.dir_schema(d)] or st.skipped_dirs}), whose "
                         f"records store_digest leaves out. Build it without them")
    ids = sorted({str(g) for g in gids} if gids is not None else st.available())
    part_path = out_path + ".partial.json"
    genomes, taxa, done, empty = {}, {}, set(), []
    src = next((p for p in (part_path, out_path) if resume and os.path.exists(p)), None)
    part = None
    if src:
        with open(src) as fh:
            part = json.load(fh)
        why = _resume_refusal(part, stamp)
        if why:
            if log:
                log(f"[fv-catalogue] not resuming from {src}: {why}; every record is resolved again")
            src = part = None
    if src:
        genomes = {g: tuple(v) for g, v in part["genomes"].items()}
        taxa = {int(t): tuple(v) for t, v in part["taxa"].items()}
        empty = list(part.get("empty", ()))      # a finished catalogue keeps only the count, so
        done = set(genomes) | set(empty)         # its empty records are examined again (no taxid)
        if log:
            log(f"[fv-catalogue] resuming from {src}: {len(genomes)} genomes, "
                f"{len(empty)} empty, {len(taxa)} taxa")
    todo = [g for g in ids if g not in done]
    if log:
        log(f"[fv-catalogue] {len(ids)} records in the store, {len(todo)} to resolve")
    if todo and taxdb is None:
        if log:
            log(f"[fv-catalogue] loading the taxdump {dump[0]} with merged.dmp ...")
        taxdb = load_taxdb(*dump)
    n_bad_id = 0
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        rep = st.ensure(chunk, parse_workers=parse_workers)
        absent = set(rep["absent"])
        for g in chunk:
            if g in absent:                      # the record vanished between listing and reading
                continue
            if not st.provenance(g)["n_functions"]:
                empty.append(g)
                continue
            t = _taxid_of(g)
            if t is None:
                n_bad_id += 1
                genomes[g] = (None, None, None, None)
                continue
            if t not in taxa:
                taxa[t] = resolve_taxid(t, taxdb)
            genomes[g] = taxa[t]
        _atomic_json({"_meta": {"taxdump": stamp},          # what makes it resumable
                      "genomes": {g: list(v) for g, v in genomes.items()},
                      "taxa": {str(t): list(v) for t, v in taxa.items()},
                      "empty": sorted(empty), "at": F.now_ct()}, part_path)
        if log:
            log(f"[fv-catalogue] {min(i + batch, len(todo))}/{len(todo)} resolved "
                f"({time.time() - t0:.0f}s)")
    if gids is None:                             # a genome whose record is not in the store now
        keep = set(ids)                          # (a set: `g not in ids` on the list is O(n^2),
        for g in list(genomes):                  # 10^10 comparisons over the full store)
            if g not in keep:
                del genomes[g]
    # the digest stamps the records this build actually walked, not the directory as it is when
    # the build ends: while the fetch keeps adding records, catalogue_is_current() is then False
    # (by design -- the new genomes are not members yet) until the catalogue is rebuilt.
    dig = store_digest(st.dirs, gids=ids, store=st)
    merged = NT.load_merged(dump[2])     # the retired-id counts: merged.dmp alone (1.9 MB)
    meta = {
        "what": "E3 clade catalogue, FUNCTION namespace: FunctionStore genome -> NCBI species "
                "taxid, genus, family, order",
        "key_space": list(FUNCTION_KEYS),
        "source": "function_strings.FunctionStore records",
        "store": dig,
        "index": st.index,
        "taxdump": stamp,
        "taxid_rule_text": NT.TAXID_RULE_TEXT,
        "n_taxa_retired": sum(1 for t in taxa if t in merged),
        "n_genomes_retired_taxid": sum(1 for g in genomes if _taxid_of(g) in merged),
        "n_records": len(ids),
        "n_genomes": len(genomes),
        "n_records_without_function_string_excluded": len(empty),
        "records_without_function_string": sorted(empty)[:1000],
        "n_genome_id_without_numeric_taxid": n_bad_id,
        "n_unresolved_taxid": sum(1 for v in genomes.values() if v == (None, None, None, None)),
        "n_without_species_rank": sum(1 for v in genomes.values() if v[0] is None),
        "n_without_genus": sum(1 for v in genomes.values() if v[1] is None),
        "n_without_family": sum(1 for v in genomes.values() if v[2] is None),
        "n_without_order": sum(1 for v in genomes.values() if v[3] is None),
        "n_taxa": len(taxa),
        "n_resolved_this_run": len(todo),
        "seconds_total": round(time.time() - t0, 1),
        "generated": F.now_ct(),
        "generator": "pfunc_strings.build_clade_catalogue",
    }
    _atomic_json({"_meta": meta, "genomes": {g: list(v) for g, v in genomes.items()},
                  "taxa": {str(t): list(v) for t, v in taxa.items()}}, out_path)
    if os.path.exists(part_path):
        os.remove(part_path)
    if log:
        log(f"[fv-catalogue] wrote {out_path}: {len(genomes)} genomes, {len(taxa)} taxa, "
            f"digest {dig['sha256'][:16]} ({time.time() - t0:.0f}s)")
    return meta


def _resume_refusal(part, stamp):
    """Why the rows of a resume source (a partial file or a finished catalogue, as json-loaded)
    must not be reused by a build stamped `stamp`, or None when they may."""
    old = (part.get("_meta") or {}).get("taxdump") if isinstance(part, dict) else None
    if not NT.stamp_is_current_rule(old):
        return (f"it was made before the NCBI merged.dmp fix (its _meta.taxdump has no "
                f"ncbi_taxdump.{NT.TAXID_RULE} marker), so genomes filed under a retired taxon id "
                f"have no species there or one of their own")
    if not NT.same_dump(old, stamp):
        return "it was made from another NCBI taxdump (size or mtime of a file differ)"
    return None


def _atomic_json(obj, path):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = f"{path}.tmp{os.getpid()}"
    with open(tmp, "w") as fh:
        json.dump(obj, fh, separators=(",", ":"))
    os.replace(tmp, path)


def _note_default(path):
    """Say once that the default catalogue is the scratch one (function_strings.note_scratch)."""
    if path is DEFAULT_CATALOGUE:
        F.note_scratch("catalogue")


def load_clade_catalogue(path=DEFAULT_CATALOGUE) -> CladeCatalogue:
    """The function-namespace catalogue at `path`. ValueError for any other file: the PGFam
    catalogue (pfunc_estimator's: species, family, order) read with this module's fields would
    take a genome's order for its family."""
    _note_default(path)
    with open(path) as fh:
        obj = json.load(fh)
    genomes = obj.get("genomes") if isinstance(obj, dict) else None
    if not isinstance(genomes, dict) or any(len(v) != len(CLADE_FIELDS) for v in genomes.values()):
        raise ValueError(f"{path} is not a function-namespace clade catalogue (genomes with "
                         f"{', '.join(CLADE_FIELDS)}; the PGFam one has no genus)")
    cat = CladeCatalogue(obj["genomes"], obj.get("taxa"), obj.get("_meta"))
    cat.path = os.path.abspath(path)
    return cat


def catalogue_meta(path=DEFAULT_CATALOGUE):
    """The catalogue's _meta only (streamed with ijson: it is written first). {} when absent."""
    import ijson
    _note_default(path)
    if not os.path.exists(path):
        return {}
    with open(path, "rb") as fh:
        for k, v in ijson.kvitems(fh, "", use_float=True):
            if k == "_meta":
                return v or {}
    return {}


def catalogue_taxonomy_ok(meta):
    """pfunc_estimator.catalogue_taxonomy_ok for the function namespace: True for a catalogue made
    by the merged.dmp fix (ncbi_taxdump marker in _meta.taxdump) or one with no 'taxdump' key
    (hand-built); False for one made before it. Independent of catalogue_is_current (store drift),
    and not bypassed by any staleness allowance."""
    return P.catalogue_taxonomy_ok(meta)


# How a run is given another function-namespace catalogue (NEW: the path, when known)
GIVE_CATALOGUE = ("--content-catalogue NEW for the builders, --catalogue NEW for "
                  "prepare_function_records.py, or PRGR_FUNCTION_CATALOGUE=NEW for every step")


def catalogue_taxonomy_message(source="the function-namespace clade catalogue", rebuild=None,
                               tail="Nothing was written.", new_path=None):
    """P.catalogue_taxonomy_message with this module's rebuild command (default catalogue,
    --no-resume) and GIVE_CATALOGUE. Pass `new_path` (the --out of `rebuild`) with `rebuild`.
    `tail` as there: None for a refusal at the moment of use."""
    if rebuild is None:
        new_path = P.rebuilt_catalogue_path(DEFAULT_CATALOGUE)
        rebuild = catalogue_rebuild_command(new_path) + " --no-resume"
    return P.catalogue_taxonomy_message(source, rebuild, tail=tail, new_path=new_path,
                                        give=GIVE_CATALOGUE)


def catalogue_is_current(cat_or_meta, dirs=None, gids=None):
    """True when the store's records are exactly those the catalogue was built from (same
    store_digest sha256). False also for a catalogue built from other directories. While the
    fetch adds records this is False by design: the catalogue then misses them as members, and
    anchors among them resolve through 'taxa' or taxopy instead -- rebuild with
    catalogue_rebuild_command() (the partial file makes that cheap)."""
    meta = cat_or_meta.meta if isinstance(cat_or_meta, CladeCatalogue) else (cat_or_meta or {})
    old = (meta.get("store") or {})
    dirs = dirs or old.get("dirs") or F.DEFAULT_DIRS
    try:
        now = store_digest(dirs, gids=gids)
    except OSError:
        return False
    return bool(old.get("sha256")) and old["sha256"] == now["sha256"]


def plain_dirs(dirs):
    """The real paths of the record directories that carry no DIR_MARKER (the BV-BRC and SEED
    record directories), in order: what the clade catalogue is built from and compared with."""
    return [os.path.realpath(d) for d in dirs if F.dir_schema(d) is None]


def catalogue_drift(cat, dirs):
    """How the record files in `dirs` differ from those a loaded catalogue was built from:
    {current (catalogue_is_current), n_records_then, n_records_now, n_added (records of genomes the
    catalogue does not know, so never clade members), n_removed (members whose record is gone),
    added, removed (up to 20 ids)}. current False with n_added = n_removed = 0: records were
    rewritten. A record without a function string that the catalogue excluded and does not name (it
    names 1,000 at most) counts as added."""
    known = set(cat.genomes) | set(cat.meta.get("records_without_function_string") or ())
    now = {f[:-8] for d in plain_dirs(dirs) for f in os.listdir(d) if f.endswith(".json.gz")}
    added, removed = sorted(now - known), sorted(set(cat.genomes) - now)
    return {"current": catalogue_is_current(cat, dirs),
            "n_records_then": (cat.meta.get("store") or {}).get("n_records"), "n_records_now": len(now),
            "n_added": len(added), "n_removed": len(removed), "added": added[:20], "removed": removed[:20]}


def catalogue_rebuild_command(out_path=DEFAULT_CATALOGUE, dirs=None, index=F.DEFAULT_INDEX):
    """The one command that (re)builds this catalogue once the fetch is complete. Resumable:
    it reuses <out>.partial.json (or the finished catalogue), so a second run only resolves the
    records added since -- unless that file was made before the merged.dmp fix or from another
    dump, which build_clade_catalogue then ignores (and says so). Append --no-resume to start
    again regardless."""
    from shlex import quote as q
    py = os.path.expanduser("~/Documents/py_venv/bin/python")
    ds = "".join(f"--dir {q(d)} " for d in plain_dirs(dirs or ()))   # never a marked directory
    return (f"systemd-run --user --unit=prgr-fvb-catalogue -p Nice=10 -p MemoryMax=24G "
            f"-p {q('WorkingDirectory=' + ROOT)} {P.taxdump_env_flag()}--collect --wait --pipe "
            f"{q(py)} {q(os.path.join(ROOT, 'pfunc_strings.py'))} build-catalogue "
            f"{ds}--index {q(index or F.DEFAULT_INDEX)} --out {q(os.path.abspath(out_path))}")


# =========================================================================== estimator
def key_sets(store, key=KEY_DEFAULT):
    """The {genome: key set} mapping e3_probabilities reads: a FunctionStore's KeyView (which
    returns None for a genome with no record, as PE.PGFamStore.get does), or a plain mapping
    passed straight through (tests)."""
    if isinstance(store, F.FunctionStore):
        return store.view(_check_function_key(key) if key in FUNCTION_KEYS else key)
    return store


def require_records(store, gids, key=KEY_DEFAULT, what="built rep", sources=None):
    """Raise for a genome whose CONTENT a build is made of and that the key source cannot answer
    for: FunctionStore.require (MissingGenome with no record, KeyNotCarried with a record that
    carries no value of `key`), or the same two errors over a KeyView or a {gid: set} mapping.
    The built reps of a function-keyed build go through this before it is priced, so an absent
    record is never priced as a genome with no genes. sources: the annotation sources the build
    accepts; a FunctionStore then also refuses a rep whose record is of another source
    (SourceNotAccepted)."""
    req = getattr(store, "require", None)
    if callable(req):
        return req(gids, key, what=what) if sources is None else req(gids, key, what=what,
                                                                    sources=tuple(sources))
    sets = key_sets(store, key)
    out = {}
    for gid in dict.fromkeys(str(g) for g in gids):
        got = sets.get(gid)
        if got is None:
            raise F.MissingGenome(f"no {key} record for {what} {gid} in the key source given "
                                  f"({type(store).__name__})")
        if not got:
            raise F.KeyNotCarried(f"{what} {gid} carries no {key} value, so a build must not "
                                  f"read it as a genome with no genes")
        out[gid] = got
    return out


def e3_probabilities(feature_keys, neighbours, members, keys, key=KEY_DEFAULT, alpha=ALPHA,
                     min_clade=MIN_CLADE, empty_as_missing=True, strict=False):
    """E3 q for each feature in the function namespace.

    feature_keys: {fid: set of key values} (resolve_feature_keys); an empty set gets no q.
    neighbours:   [(gid, w)] from the PE neighbour rule; members: clade_members' genome ids.
    keys:         a FunctionStore (its view of `key` is used), a KeyView, or {gid: set}.

    The arithmetic is PE.e3_probabilities itself, so the only difference from the shipped
    estimator is which key the sets hold. On top of its diagnostics this adds the coverage
    accounting the fv1 store needs while it is still being filled:
      n_neighbours_no_record / n_members_no_record  genomes with no record at all,
      n_members_empty_annotation                    records that hold no function string,
      members_missing / neighbours_missing          up to 20 ids of each, named,
      member_coverage                               usable members / members asked for,
      neighbour_weight_coverage                     kept weight / total weight.
    strict=True raises function_strings.MissingGenome instead of counting (no silent
    fallback either way: with strict=False every loss is in the diagnostics).
    """
    view = key_sets(keys, key)
    gids = [str(g) for g, _ in neighbours] + [str(g) for g in (members or ())]
    if strict:
        missing = [g for g in gids if view.get(g) is None]
        if missing:
            raise F.MissingGenome(f"{len(missing)} of {len(gids)} genomes have no function "
                                  f"record, e.g. {missing[:5]}")
    q, diag = P.e3_probabilities(feature_keys, neighbours, members, view, alpha=alpha,
                                 min_clade=min_clade, empty_as_missing=empty_as_missing)
    nb_missing = [str(g) for g, _ in neighbours if view.get(str(g)) is None]
    mem_missing = [str(g) for g in (members or ()) if view.get(str(g)) is None]
    nm = len(members or ())
    wt = diag["weight_total"]
    # 'usable' counts the members with a record and an annotation, whether or not the prior was
    # then admitted (PE reports n_members_used = 0 when it was dropped, which hides the coverage)
    usable = nm - diag["n_members_missing"] - diag["n_members_empty"]
    diag.update({
        "key": key,
        "n_neighbours_no_record": len(nb_missing),
        "n_members_no_record": len(mem_missing),
        "n_members_empty_annotation": diag["n_members_empty"],
        "n_members_usable": usable,
        "neighbours_missing": sorted(nb_missing)[:20],
        "members_missing": sorted(mem_missing)[:20],
        "member_coverage": (usable / nm) if nm else None,
        "neighbour_weight_coverage": ((wt - diag["weight_missing"]) / wt) if wt else None,
    })
    return q, diag


def filter_by_source(neighbours, members, store, sources_allowed):
    """Drop the neighbours and clade members whose ANNOTATION SOURCE this build does not accept
    (genome_source.source_of on each record), so the pricing reads the same relatives the vote
    read: without this a run with the shipped --content-sources bvbrc would refuse a
    SEED-annotated relative in the vote and still price from its key set (measured, 2026-12-22).

    Returns (kept neighbours, kept members, diagnostics). A genome with no record or a bad
    record is KEPT here and counted: e3_probabilities already counts and reports the genomes it
    cannot read, and refusing one for a source we could not determine would hide a missing
    record behind a source refusal. A record whose source genome_source cannot name
    (GenomeSourceError) is refused as 'unknown': the filter fails closed. Nothing is dropped
    silently.
    """
    import genome_source as GS
    allow = tuple(sorted(sources_allowed))
    for s in allow:
        if s not in GS.SOURCES:
            raise ValueError(f"unknown annotation source {s!r} (genome_source.SOURCES)")
    ref_nb, ref_mem, unknown = Counter(), Counter(), []
    w_ref = 0.0

    def ok(gid, counter):
        try:
            src = GS.source_of(str(gid), store=store)
        except (F.MissingGenome, F.BadRecord):
            unknown.append(str(gid))
            return True
        except GS.GenomeSourceError:
            counter["unknown"] += 1
            return False
        if src in allow:
            return True
        counter[src] += 1
        return False

    nb = []
    for g, w in neighbours:
        if ok(g, ref_nb):
            nb.append((g, w))
        else:
            w_ref += float(w)
    mem = [g for g in (members or ()) if ok(g, ref_mem)]
    wt = sum(float(w) for _g, w in neighbours)
    diag = {
        "content_sources": list(allow),
        "n_neighbours_refused_source": sum(ref_nb.values()),
        "n_members_refused_source": sum(ref_mem.values()),
        "refused_source_counts": {**{f"neighbour:{k}": v for k, v in ref_nb.items()},
                                  **{f"member:{k}": v for k, v in ref_mem.items()}},
        "refused_source_weight_share": (w_ref / wt) if wt else 0.0,
        "n_source_unknown_kept": len(unknown),
    }
    return nb, mem, diag


# =========================================================================== genome objects
def filter_near_empty(neighbours, members, store, near_empty=None, exempt=()):
    """Drop the neighbours and clade members whose record is near-empty
    (function_strings.is_near_empty), so the pricing reads the relatives the vote voted with:
    without this a build with --content-near-empty drop would leave a near-empty relative out of
    the vote and still price from its key set, as the source gate's absence once did
    (filter_by_source, measured 2026-12-22).

    Returns (kept neighbours, kept members, diagnostics). near_empty None or 'keep' drops nothing
    and adds no diagnostics, so every build that does not ask for the rule is unchanged. A genome
    with no record, or one whose record cannot be read, is KEPT and counted here
    (n_near_empty_unknown_kept): e3_probabilities already reports the genomes it cannot read, and
    refusing one for a record we could not judge would hide a missing record behind this rule.

    `exempt`: ids this rule must never drop -- the BUILT REPS, exactly as the vote exempts them
    (consensus_vote.split_near_empty). A rep is in its own neighbour list and may hold its own
    species slot, so dropping it here would price the genome from fewer relatives than the vote
    voted with, which is the opposite of what this filter is for.

    'refused_near_empty_weight_share' here is the share of THIS pricing's neighbour weight (E3's
    reps_first=True list, after the source gate); the vote's field of the same name is the share
    of the vote's own neighbour weight before any filter. The two lists differ, so the two numbers
    are not expected to be equal. 'n_members_refused_near_empty' counts what this filter took out
    of the clade list, before E3's own check for members with an empty key set.
    """
    import consensus_vote as CV
    if CV.check_near_empty(near_empty) == "keep":
        return list(neighbours), list(members or ()), {}
    unknown = []
    keep_always = {str(g) for g in exempt or ()}

    def ok(gid):
        if str(gid) in keep_always:
            return True
        try:
            return not store.is_near_empty(str(gid))
        except (F.MissingGenome, F.BadRecord):
            unknown.append(str(gid))
            return True
    nb = [(g, w) for g, w in neighbours if ok(g)]
    mem = [g for g in (members or ()) if ok(g)]
    wt = sum(float(w) for _g, w in neighbours)
    w_ref = wt - sum(float(w) for _g, w in nb)
    return nb, mem, {
        "near_empty": "drop",
        "n_neighbours_refused_near_empty": len(neighbours) - len(nb),
        "n_members_refused_near_empty": len(members or ()) - len(mem),
        "refused_near_empty_weight_share": (w_ref / wt) if wt else 0.0,
        "n_near_empty_unknown_kept": len(unknown),
    }


def resolve_feature_keys(genome_obj, key=KEY_DEFAULT, wide_hypothetical=False):
    """{fid: frozenset of key values} for a built genome's features, and the counts.

    The feature's own function strings are the key: for 'string' the stripped strings
    themselves, for 'role' the normalised single functions of each (function_strings.roles,
    ModelSEED's split_role + normalize_role). No PGFam lookup and no source genome are needed,
    unlike PE.resolve_feature_pgfams, so a feature is unresolved only when it carries no
    function string. Hypothetical proteins stay in the sets, as they do in the vote (the count
    is reported; wide_hypothetical=True counts the pilot's wider 'ends with hypothetical
    protein' rule).

    counts: features, resolved, unresolved, n_keys (distinct values), n_multi_role_features,
    n_parts_without_key (string parts with no letter or digit), n_hypothetical_features.
    """
    _check_function_key(key)
    out, counts, allk = {}, Counter(), set()
    for f in genome_obj.get("features") or ():
        fid = f.get("id")
        counts["features"] += 1
        vals, multi = set(), 0
        hypo = False
        for fn in P._functions(f):
            s = str(fn).strip()
            if not s:
                continue
            if F.is_hypothetical(s, wide=wide_hypothetical):
                hypo = True
            if key == "string":
                vals.add(s)
            else:
                rs = F.roles(s)
                counts["n_parts_without_key"] += sum(
                    1 for p in F.split_role(s) if not F.normalize_role(p))
                if len(rs) > 1:
                    multi = 1
                vals.update(r.key for r in rs)
        if vals:
            out[fid] = frozenset(vals)
            counts["resolved"] += 1
            counts["n_multi_role_features"] += multi
            counts["n_hypothetical_features"] += int(hypo)
            allk |= vals
        else:
            counts["unresolved"] += 1
    counts["n_keys"] = len(allk)
    for k in ("features", "resolved", "unresolved", "n_keys", "n_multi_role_features",
              "n_parts_without_key", "n_hypothetical_features"):
        counts.setdefault(k, 0)
    return out, dict(counts)


SOURCE_DIGEST_METHOD = ("sha256 of the JSON list (compact, ensure_ascii=False) of the sorted "
                        "distinct function strings over the genome's features")


def source_digest(src):
    """Digest of what the function-keyed E3 reads from one source genome: its function strings
    (PE.source_digest's analogue, which also hashes the PGFAM aliases this estimator ignores).
    A changed product string changes it; feature order does not."""
    fns = sorted({str(fn).strip() for f in src.get("features") or ()
                  for fn in P._functions(f) if str(fn).strip()})
    blob = json.dumps(fns, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def source_digests(genome_ids, sources):
    return {str(g): source_digest(s) for g, s in zip(genome_ids, sources)}


# =========================================================================== per ASV
def required_genomes(rec, catalogue, key=KEY_DEFAULT, dedup="species", K=K, tau=TAU, taxdb=None,
                     hits_used=HITS_USED, anchors=None, reps_first=True, exclude_species=None,
                     exclude_genomes=None, exclude_genus=None):
    """The genome ids reweight_asv will look up for this ASV (neighbours + clade members), so a
    run can call FunctionStore.ensure() once per batch. PE.required_genomes' contract, on this
    catalogue; [] for a record without reps."""
    if not rec or not rec.get("selected"):
        return set()
    nb = neighbours_from_decisions(rec, dedup=dedup, K=K, tau=tau, hits_used=hits_used,
                                   reps_first=reps_first)
    out = {g for g, _ in nb}
    for a in (anchors if anchors else [str(rec["selected"][0]["genome_id"])]):
        _rank, mem = clade_members(str(a), catalogue, taxdb=taxdb, exclude_species=exclude_species,
                                   exclude_genomes=exclude_genomes, exclude_genus=exclude_genus)
        out |= set(mem)
    return out


def reweight_asv(genome_obj, rec, sources, store, catalogue, n_built, key=KEY_DEFAULT, mode="e3",
                 min_n=MIN_N, dedup="species", K=K, tau=TAU, alpha=ALPHA, taxdb=None,
                 built_ids=None, hits_used=HITS_USED, digests=None, strict=False,
                 exclude_species=None, exclude_genomes=None, exclude_genus=None,
                 sources_allowed=None, near_empty=None):
    """Price one built genome with E3 in the function namespace, in place: PE.reweight_asv's
    contract and diagnostics, with the feature's own function strings as the key.

    key='pgfam' delegates to PE.reweight_asv with the arguments it takes (the shipped path,
    unchanged: that is the single switch a builder needs, and it is not flipped here).

    No-op (returns ({'applied': False, 'reason': ...}, {})) for mode 'kn', n_built < min_n, a
    record without reps, a genome whose features carry no function string, or when no estimate
    can be formed. Features whose estimate is 0 keep the build's base probability, as in PE
    (a merged feature is carried by a built source genome, so 0 means the catalogue and the
    genome dict disagree about the carrier).

    sources_allowed (the build's --content-sources, e.g. ('bvbrc',)) drops the neighbours and
    clade members whose annotation source the build does not accept, so the pricing reads the
    relatives the vote read (filter_by_source; counted in the diagnostics). None (every caller
    before the switch existed) filters nothing.

    near_empty (the build's --content-near-empty) does the same for the relatives whose record is
    near-empty (filter_near_empty); None or 'keep' filters nothing. A built REP that is
    near-empty is left alone, as in the vote: the genome is made of it.

    Returns (diagnostics, replaced) -- replaced = {fid: the probability E3 overwrote}. Raises
    function_strings.MissingGenome / KeyNotCarried for a built rep the key source cannot answer
    for (require_records).
    """
    if key == "pgfam":
        return P.reweight_asv(genome_obj, rec, sources, store, catalogue, n_built, mode=mode,
                              min_n=min_n, dedup=dedup, K=K, tau=tau, alpha=alpha, taxdb=taxdb,
                              built_ids=built_ids, hits_used=hits_used, digests=digests)
    _check_function_key(key)
    if mode not in ("e3", "kn"):
        raise ValueError(f"mode must be 'e3' or 'kn', not {mode!r}")
    base = {"estimator": ESTIMATOR_NAME if mode == "e3" else "kn", "estimator_id": estimator_id(key),
            "key": key, "mode": mode, "n_built": int(n_built), "min_n": int(min_n)}
    if mode == "kn":
        return {**base, "applied": False, "reason": "mode kn"}, {}
    if n_built < min_n:
        return {**base, "applied": False, "reason": f"n_built {n_built} < min_n {min_n}"}, {}
    if not rec or not rec.get("selected"):
        return {**base, "applied": False, "reason": "no selected reps"}, {}
    ninfo = {}
    nb = neighbours_from_decisions(rec, dedup=dedup, K=K, tau=tau, info=ninfo,
                                  hits_used=hits_used)
    reps = [str(s["genome_id"]) for s in rec["selected"]]
    if built_ids is not None:
        built = [str(g) for g in built_ids]
        bset = set(built)
        reps_not_built = [g for g in reps if g not in bset]
        anchor_built = reps[0] in bset
    else:
        built = [str((s or {}).get("id")) for s in sources or ()]
        reps_not_built, anchor_built = None, None
    # the reps this genome's content came from must be in the key source (see require_records):
    # pricing a genome whose own record is absent would read it as a genome with no genes
    require_records(store, built, key, what="built rep", sources=sources_allowed)
    anchor = prior_anchor(rec, built_ids)
    cat = _as_catalogue(catalogue)
    rank, mem = clade_members(anchor, cat, taxdb=taxdb, exclude_species=exclude_species,
                              exclude_genomes=exclude_genomes, exclude_genus=exclude_genus)
    a_sp, a_gen, a_fam, a_ord = cat.ranks_for(anchor)
    sdiag = {}
    if sources_allowed is not None:
        nb, mem, sdiag = filter_by_source(nb, mem, store, sources_allowed)
    nb, mem, ndiag = filter_near_empty(nb, mem, store, near_empty, exempt=built)
    sdiag = {**sdiag, **ndiag}
    fk, counts = resolve_feature_keys(genome_obj, key=key)
    q, ediag = e3_probabilities(fk, nb, mem, store, key=key, alpha=alpha, strict=strict)
    diag = {**base, **sdiag, "dedup": dedup, "K": K, "tau": tau, "alpha": alpha,
            "anchor": anchor, "anchor_selected": reps[0], "anchor_built": anchor_built,
            "reps_not_built": reps_not_built,
            "anchor_in_catalogue": anchor in cat.genomes,
            "anchor_taxid_in_catalogue_taxa": _taxid_of(anchor) in cat.taxa,
            "anchor_genus": a_gen, "anchor_family": a_fam, "anchor_order": a_ord,
            "clade_rank": rank if ediag["clade_used"] else None,
            "clade_rank_before_store": rank, "neighbour_build": ninfo,
            "feature_resolution": counts, **ediag,
            "source_digests": (dict(digests) if digests is not None
                               else source_digests(built, sources or ()))}
    if not fk:
        return {**diag, "applied": False, "reason": NO_KEY_REASON}, {}
    if not q:
        return {**diag, "applied": False,
                "reason": "no estimate (no usable neighbour, no clade)"}, {}
    zero = sorted(f for f, v in q.items() if v <= 0.0)
    if zero:
        q = {f: v for f, v in q.items() if v > 0.0}
    diag["n_zero_kept_base"] = len(zero)
    if not q:
        return {**diag, "applied": False, "reason": ALL_ZERO_REASON}, {}
    old = apply_to_genome(genome_obj, q)
    changed = sum(1 for f, v in old.items() if v is None or abs(float(v) - q[f]) > 1e-12)
    diag.update(applied=True, reason=None, n_features_changed=changed,
                mean_base=round(sum(float(v or 0) for v in old.values()) / len(old), 6),
                mean_e3=round(sum(q.values()) / len(q), 6))
    return diag, old


# =========================================================================== metadata
UNPRICED = ("features without a function string, or whose estimate is 0 although a built source "
            "genome carries them")

# The base probability E3 replaces in a consensus-vote build: the vote's initial p, NOT k/n
# (PE.gating_rule_text / PE.VOTE_INITIAL_DESCRIPTION, which word it in the PGFam namespace). The
# vote has been the default gene content since 2026-12-20, so every text below takes the build's
# _meta['content'] stamp: without it a function-keyed vote build would stamp "E3 replaces k/n",
# which its genomes contradict. The wording is key-neutral (how the vote forms that initial p in
# the function namespace is consensus_vote's own stamp, not this module's).
VOTE_BASE = "the consensus vote's initial probability (consensus_vote.py step 7)"


def gating_rule_text(key=KEY_DEFAULT, min_n=MIN_N, base="k/n", content=None,
                     e3_n1=P.E3_N1_DEFAULT):
    """The manifest _meta.pfunc 'gating_rule' sentence for a function-keyed build. `content` is
    the build's _meta['content'] stamp: a consensus-vote stamp names the vote's initial
    probability as the base and ends with PE's VOTE_FALLBACK_CLAUSE (the union genomes of a vote
    build), as PE.gating_rule_text does; an explicit `base` wins over both. e3_n1 'off' (the
    builders' default since 2026-12-30): a genome built from one source genome has p = 1 on
    every feature and E3 prices from n = 2."""
    vote = P.is_vote_content(content)
    if vote and base == "k/n":
        base = VOTE_BASE
    tail = P.VOTE_FALLBACK_CLAUSE if vote else ""
    if P.check_e3_n1(e3_n1) == "off":
        m = max(2, int(min_n))
        mid = "" if m == 2 else f"; 2 <= n < {m}: probability = {base}"
        return (f"E3 ({key}) replaces {base} when >= {m} source genomes were built; a genome "
                f"built from ONE source genome has p = 1 on every feature (no E3 at n = 1, "
                f"--e3-n1 off){mid}; a feature it does not price ({UNPRICED}) keeps {base}{tail}")
    if int(min_n) >= 2:
        return (f"E3 ({key}) replaces {base} only when >= {min_n} source genomes were built; "
                f"otherwise, and for {UNPRICED}, probability = {base}{tail}")
    return (f"E3 ({key}) replaces {base} at every selection size (n >= 1); a feature it does not "
            f"price ({UNPRICED}) keeps {base}{tail}")


def estimator_metadata(key=KEY_DEFAULT, dedup="species", mode="e3", min_n=MIN_N, base="k/n",
                       catalogue=None, store=None, content=None, e3_n1=P.E3_N1_DEFAULT):
    """The dict a build stamps into its manifest _meta, PE.estimator_metadata's shape with the
    key named and the function-namespace provenance added. key='pgfam' returns
    PE.estimator_metadata(...) unchanged, so a build that does not set the key flag stamps
    exactly what it stamps today -- `content` included, or a vote build's stamp would lose its
    gating rule (PE.gating_rule_text(min_n, content)). e3_n1 'off' adds 'e3_n1': 'off' (absent
    = 'on', the stamp written before the setting existed)."""
    if key == "pgfam":
        return P.estimator_metadata(dedup=dedup, mode=mode, min_n=min_n, content=content,
                                    e3_n1=e3_n1)
    _check_function_key(key)
    if mode != "e3":                   # a k/n build carries no E3 parameters and no key; PE's own
        return P.estimator_metadata(dedup=dedup, mode=mode, min_n=min_n, content=content)
    ns = {"string": "whole function strings (the RAST product text, stripped)",
          "role": ("single functions: ModelSEED's split_role on ' / ', ' @ ' and '; ', matched "
                   "on normalize_role (EC digits included in the key)")}[key]
    meta = {
        "estimator": ESTIMATOR_NAME,
        "estimator_id": estimator_id(key),
        "key": key,
        "gating_rule": gating_rule_text(key, min_n, base, content, e3_n1),
        **({"e3_n1": "off"} if P.check_e3_n1(e3_n1) == "off" else {}),
        "K": K, "tau": TAU, "alpha": ALPHA, "min_clade_species": MIN_CLADE,
        "clade_ranks": list(CLADE_RANKS), "max_clade_species": MAX_CLADE_SPECIES,
        "hits_used": HITS_USED, "neighbour_dedup": dedup, "min_n": int(min_n),
        "prior_anchor": P.estimator_metadata()["prior_anchor"],
        "stage0": {"cov_min": P.COV_MIN, "swed_max": P.SWED_MAX, "family_floor": P.FAMILY_FLOOR},
        "function_namespace": f"{key}: {ns}",
        "feature_key_rule": "the feature's own function strings (no PGFam lookup)",
        "clamp": {"to_one_at": P.Q_ONE, "to_zero_at": P.Q_ZERO},
        "source_digest": SOURCE_DIGEST_METHOD,
        "arithmetic": "pfunc_estimator.e3_probabilities (the shipped one), on function keys",
        "source": "region_validation/shared_reference/scripts/pfunc_estimators.py (Stage E, "
                  "selected E3); alpha and MIN_CLADE re-validated in the function namespace on "
                  "the 263 pilot groups only",
    }
    if catalogue is not None:
        cat = _as_catalogue(catalogue)
        meta["catalogue"] = {"path": cat.path, "n_genomes": len(cat.genomes),
                             "generated": (cat.meta or {}).get("generated"),
                             "store": (cat.meta or {}).get("store"),
                             "taxdump": (cat.meta or {}).get("taxdump")}
    if store is not None and isinstance(store, F.FunctionStore):
        meta["record_store"] = {"dirs": store.dirs, "index": store.index}
    return meta


def probability_description(pfunc_meta=None, entry_pfunc=None, base_description=None,
                            content=None, entry_content=None):
    """What Feature.probability means in a function-keyed build, for the metadata writers.
    `pfunc_meta` is the manifest _meta['pfunc'] stamp; a stamp without this module's key falls
    back to PE.probability_description, so nothing a released build stamps reads differently.

    `content` / `entry_content` are the build's and the ASV's gene-content stamps, as PE takes
    them: with a consensus-vote stamp the base probability a feature keeps is the vote's initial
    p, not k/n, unless this genome fell back to the union (entry_content['applied'] false), and a
    build that passed them to PE must keep passing them here or its text changes meaning."""
    m = pfunc_meta or {}
    key = m.get("key") or (m.get("function_namespace") or "").split(":")[0]
    if key not in FUNCTION_KEYS:
        return P.probability_description(pfunc_meta, entry_pfunc, content, entry_content)
    vote = P.is_vote_content(content) and (entry_content is None or entry_content.get("applied"))
    base = base_description or (VOTE_BASE if vote else P.KN_DESCRIPTION)
    e3 = (f"E3 estimate ({m.get('estimator_id', estimator_id(key))}, neighbour dedup "
          f"{m.get('neighbour_dedup')}): the identity-weighted share of the ASV's 16S neighbours "
          f"(selected references, then stage-0 hits; w = exp(-(id1 - id)/{m.get('tau', TAU)})) "
          f"whose annotation carries the feature's {key}, shrunk toward the anchor's NCBI family "
          f"(else order) prevalence of that {key} (alpha = {m.get('alpha', ALPHA)})")
    off = P.e3_n1_of(m) == "off"
    if off and (entry_pfunc or {}).get("n1_uniform"):
        return P.N1_UNIFORM_VOTE_DESCRIPTION if vote else P.N1_UNIFORM_DESCRIPTION
    if entry_pfunc is None and off:
        return (f"{e3}, for every genome built from >= {max(2, int(m.get('min_n', MIN_N)))} "
                f"source genomes; a genome built from ONE source genome has p = 1 on every "
                f"feature (no E3 at n = 1, --e3-n1 off); {UNPRICED} keep the {base}; replaced "
                f"values are kept in provenance/{{asv}}.json")
    if entry_pfunc is None:
        return (f"{e3}, for every genome (n >= {m.get('min_n', MIN_N)}); {UNPRICED} keep the "
                f"{base}; replaced values are kept in provenance/{{asv}}.json")
    if entry_pfunc.get("applied"):
        return (f"{e3}, for the {entry_pfunc.get('n_features_estimated')} features it priced; the "
                f"other features keep the {base}")
    return f"{base}; E3 not applied ({entry_pfunc.get('reason')})"


# =========================================================================== CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description="Function-namespace E3: clade catalogue.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build-catalogue", help="build or continue the clade catalogue")
    b.add_argument("--dir", action="append", help=f"record directory (default {F.DEFAULT_DIRS})")
    b.add_argument("--index", default=F.DEFAULT_INDEX)
    b.add_argument("--out", default=DEFAULT_CATALOGUE)
    b.add_argument("--ids", help="file of genome ids (default: every record in the store)")
    b.add_argument("--parse-workers", type=int, default=1)
    b.add_argument("--batch", type=int, default=5000)
    b.add_argument("--no-resume", action="store_true",
                   help="resolve every record again: ignore <out>.partial.json and the finished "
                        "<out>. Without it the build resumes from <out>.partial.json, else from "
                        "the finished <out>, but only from a file made by the merged.dmp fix from "
                        "the same taxdump; otherwise it says so and resolves every record again.")
    r = sub.add_parser("rebuild-command", help="print the command that rebuilds the catalogue")
    r.add_argument("--out", default=DEFAULT_CATALOGUE)
    s = sub.add_parser("show-catalogue", help="the catalogue's _meta and whether it is current")
    s.add_argument("--out", default=DEFAULT_CATALOGUE)
    a = ap.parse_args(argv)
    if a.cmd == "rebuild-command":
        print(catalogue_rebuild_command(a.out))
        return 0
    if a.cmd == "show-catalogue":
        m = catalogue_meta(a.out)
        if not m:
            print(json.dumps({"path": os.path.abspath(a.out), "exists": False}, indent=1))
            return 1
        print(json.dumps({k: (v if k != "records_without_function_string" else len(v))
                          for k, v in m.items()} | {"current": catalogue_is_current(m),
                                                    "taxonomy_ok": catalogue_taxonomy_ok(m)},
                         indent=1))
        return 0
    gids = None
    if a.ids:
        with open(a.ids) as fh:
            gids = fh.read().split()
    meta = build_clade_catalogue(dirs=a.dir or F.DEFAULT_DIRS, index=a.index, out_path=a.out,
                                 gids=gids, resume=not a.no_resume, batch=a.batch,
                                 parse_workers=a.parse_workers)
    print(json.dumps({k: (v if k != "records_without_function_string" else len(v))
                      for k, v in meta.items()}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
