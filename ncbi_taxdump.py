"""The NCBI taxdump of PrGR in ONE place: its files, its retired taxon ids, and hit lineages.

Why this module exists (2026-12-28). NCBI retires a taxon id by merging it into another and
lists the pair in merged.dmp (old id -> current id). PrGR read nodes.dmp and names.dmp WITHOUT
merged.dmp, so a BV-BRC genome filed under a retired id got an EMPTY lineage at alignment time:
it counted as its own species (one species could be selected or vote twice), it gave its query no
genus, it was missing from the E3 clade catalogue, the domain filter counted it in neither
domain, and held-out rules that compare raw ids kept references of the source's own taxon under
the old id (~/prfba_funcvote/merged_taxid/MERGED_TAXID_RESULT.md, 2026-12-25).

The rules here:

* `taxdump_paths()` returns (nodes, names, merged) from ONE directory. merged.dmp must sit beside
  the nodes.dmp that is used, or beside that file's real path (a worktree links the live tree's
  dumps). A dump without merged.dmp is an error, never a quiet two-file load.
* `current_taxid()` maps a retired id to its current id from merged.dmp alone (1.9 MB, no taxopy).
  The 2026-06-05 dump has no chains (no current id is itself retired), so one lookup is enough;
  a chain is still followed, with a guard against loops.
* `load_taxdb()` loads taxopy WITH merged.dmp. taxopy then gives a retired id the current id's
  names, rank and parent, but keeps the OLD id as the first element of its lineage, so a
  species-rank old id keeps itself as `rank_taxid_dictionary['species']`. Anything keyed by a
  taxid must therefore go through `current_taxid()` first; `lineage()` does.
* `lineage()` is the alignment's lineage format (edlib_biopython_hits.enrich_and_write): Kingdom =
  superkingdom or kingdom or domain, then Phylum .. Species. The producer and the repair use the
  same function, so a repaired hit carries exactly what a fresh alignment would write.
* `LineageRepair` fills, in memory, the lineage of every stored hit whose taxid is retired and
  whose lineage is empty. Nothing else is touched (other records stay the same objects), and the
  hit's `taxon_id` stays the BV-BRC id (the genome-id prefix convention). Its `report()` goes
  into the audit's and the manifest's _meta as `lineage_repair`.
* A cache made from the dump (the E3 clade catalogues, the domain map, a lineage repair) is
  stamped with `taxdump_stamp()`. Its positive marker `taxid_rule == TAXID_RULE` says it was made
  with merged.dmp AND with retired ids mapped; `stamp_is_current_rule()` is the test. A stamp
  without the marker is refused by the caches' loaders (made before this fix).

Taxon ids that are in neither nodes.dmp nor merged.dmp (deleted taxa, e.g. 2461416; delnodes.dmp
is not read) stay unresolved, as before; the repair counts them.
"""
from __future__ import annotations

import os
import re

ROOT = os.path.dirname(os.path.abspath(__file__))
LIVE_TREE = os.path.expanduser("~/Documents/prFBA")

RANKS = ("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")

#: the positive marker of every cache made by this fix (stamped as taxdump['taxid_rule'])
TAXID_RULE = "ncbi-merged-v1"
TAXID_RULE_TEXT = (
    "NCBI taxdump nodes.dmp + names.dmp + merged.dmp (taxopy, keep_files); a retired taxon id is "
    "resolved through merged.dmp to its current id before any lookup or comparison "
    f"(ncbi_taxdump.{TAXID_RULE}, 2026-12-28)")
REPAIR_RULE = (
    "ncbi_taxdump.LineageRepair: a stored hit whose taxon id (taxon_id, else the genome-id "
    "prefix) is a retired id in merged.dmp and whose lineage is empty gets the lineage of its "
    "current id, in the alignment's format (ncbi_taxdump.lineage); taxon_id is kept; every "
    "other hit and record is left as stored")

_HIT_LIST = re.compile(r"^top\d+$")


class TaxdumpNotFound(FileNotFoundError):
    """No nodes.dmp / names.dmp where they were looked for."""


class MergedDmpMissing(RuntimeError):
    """nodes.dmp and names.dmp were found but no merged.dmp beside them. Deliberately NOT a
    FileNotFoundError: callers that treat an absent dump as 'not on this machine' must not
    treat a dump without merged.dmp that way."""


# ------------------------------------------------------------------------------ the files
def merged_beside(nodes):
    """merged.dmp beside `nodes`, else beside the file `nodes` resolves to; None if neither."""
    for d in (os.path.dirname(os.path.abspath(nodes)), os.path.dirname(os.path.realpath(nodes))):
        p = os.path.join(d, "merged.dmp")
        if os.path.exists(p):
            return p
    return None


def _merged_for(nodes, where):
    m = merged_beside(nodes)
    if m is None:
        raise MergedDmpMissing(
            f"{where} holds nodes.dmp and names.dmp but no merged.dmp beside them (nor beside "
            f"{os.path.realpath(nodes)}). PrGR needs merged.dmp of the same NCBI dump: without it "
            f"every genome filed under a retired taxon id gets an empty lineage. Copy or link "
            f"merged.dmp next to nodes.dmp (the live tree has it: {LIVE_TREE}/merged.dmp).")
    return m


def taxdump_paths(directory=None):
    """(nodes.dmp, names.dmp, merged.dmp) of ONE dump.

    `directory` (or, without it, the PRGR_TAXDUMP_DIR environment variable) is explicit: its
    files are used or the call fails. Otherwise this tree's root, then the live prFBA checkout,
    whichever holds nodes.dmp and names.dmp first (the worktrees do not carry the dumps: they are
    git-ignored). merged.dmp must sit beside the chosen nodes.dmp or beside its real path; a
    chosen dump without it raises MergedDmpMissing (it is never skipped for the next candidate,
    and never paired with another dump's merged.dmp)."""
    explicit = directory or os.environ.get("PRGR_TAXDUMP_DIR")
    cands = [explicit] if explicit else [ROOT, LIVE_TREE]
    for d in cands:
        n, m = os.path.join(d, "nodes.dmp"), os.path.join(d, "names.dmp")
        if os.path.exists(n) and os.path.exists(m):
            return n, m, _merged_for(n, d)
    how = "the given directory" if directory else ("PRGR_TAXDUMP_DIR" if explicit else "")
    raise TaxdumpNotFound(f"no nodes.dmp / names.dmp in {cands}"
                          + (f" ({how})" if how else " (set PRGR_TAXDUMP_DIR)"))


def paths_with_merged(nodes, names, merged=None):
    """Complete a (nodes, names) pair that a caller chose: merged.dmp beside nodes (or its real
    path) unless given. Raises MergedDmpMissing rather than pairing two dumps."""
    if merged is None:
        merged = _merged_for(nodes, os.path.dirname(os.path.abspath(nodes)))
    return nodes, names, merged


def file_stamp(path):
    """{path, size, mtime_ns} of a dump file (os.stat follows a symlink to the real file)."""
    st = os.stat(path)
    return {"path": path, "size": st.st_size, "mtime_ns": st.st_mtime_ns}


def taxdump_stamp(paths=None):
    """The stamp of a cache made from the dump: the three files and the positive marker."""
    n, m, g = paths or taxdump_paths()
    return {"nodes": file_stamp(n), "names": file_stamp(m), "merged": file_stamp(g),
            "taxid_rule": TAXID_RULE}


def stamp_is_current_rule(stamp):
    """True when a taxdump stamp says the cache was made with merged.dmp and mapped ids (the
    marker of this fix). A stamp from before it (merged None, or merged named but no marker,
    e.g. the 12-25 trial catalogues) is False."""
    return (isinstance(stamp, dict) and stamp.get("taxid_rule") == TAXID_RULE
            and bool(stamp.get("merged")))


def same_dump(a, b):
    """Whether two taxdump stamps name the same three files' content (size and mtime of the file
    a symlink points to; the path is where it was read, not what it is). A stamp that records a
    file as a bare path (no size) only matches by that path."""
    for k in ("nodes", "names", "merged"):
        x, y = (a or {}).get(k), (b or {}).get(k)
        if isinstance(x, dict) and isinstance(y, dict):
            if (x.get("size"), x.get("mtime_ns")) != (y.get("size"), y.get("mtime_ns")):
                return False
        elif x != y:
            return False
    return True


# ------------------------------------------------------------------------------ retired ids
_MERGED_CACHE: dict = {}


def load_merged(path=None):
    """{old id: current id} from merged.dmp (cached per real path)."""
    path = path or taxdump_paths()[2]
    key = os.path.realpath(path)
    got = _MERGED_CACHE.get(key)
    if got is None:
        got = {}
        with open(path) as fh:
            for line in fh:
                f = line.split("\t")
                if len(f) >= 3 and f[0].strip():
                    got[int(f[0])] = int(f[2])
        _MERGED_CACHE[key] = got
    return got


def as_taxid(taxid):
    """An int taxon id, or None for None / '' / anything that is not an integer. An integral
    float (562.0, as a pandas column with NaN holds ints) is that integer; NaN and 562.5 are None."""
    import numbers
    if taxid is None or isinstance(taxid, bool):
        return None
    if isinstance(taxid, numbers.Real) and not isinstance(taxid, numbers.Integral):
        f = float(taxid)
        return int(f) if f.is_integer() else None
    try:
        return int(str(taxid).strip())
    except (TypeError, ValueError):
        return None


def current_taxid(taxid, merged=None):
    """The current NCBI id of `taxid`: its merged.dmp target when it is retired, else itself
    (int). None when it is not an integer. `merged` is a {old: new} map (default: the dump's)."""
    t = as_taxid(taxid)
    if t is None:
        return None
    m = load_merged() if merged is None else merged
    seen = set()
    while t in m and t not in seen:   # no chains in the 2026-06-05 dump; followed anyway
        seen.add(t)
        t = m[t]
    return t


def is_retired(taxid, merged=None):
    t = as_taxid(taxid)
    m = load_merged() if merged is None else merged
    return t is not None and t in m


def taxid_of_genome(genome_id):
    """The NCBI taxid a BV-BRC genome id carries (its prefix before the first '.'), or None."""
    return as_taxid(str(genome_id).split(".")[0]) if genome_id is not None else None


def hit_taxid(h):
    """A hit's NCBI taxid: `taxon_id`, else the genome-id prefix (as edlib_biopython_hits)."""
    t = as_taxid(h.get("taxon_id"))
    return t if t is not None else taxid_of_genome(h.get("genome_id"))


# ------------------------------------------------------------------------------ taxopy
_TAXDB_CACHE: dict = {}


def load_taxdb(nodes=None, names=None, merged=None):
    """taxopy TaxDb WITH merged.dmp (cached per process and per dump; keep_files=True: never
    delete the dump files). Without arguments the dump is `taxdump_paths()`; with nodes/names
    and no merged, merged.dmp is taken from beside nodes. Several GB of RAM and ~30-60 s."""
    if nodes is None and names is None:
        nodes, names, dflt = taxdump_paths()
        merged = merged or dflt
    elif nodes is None or names is None:
        raise ValueError("load_taxdb: give both nodes and names, or neither")
    nodes, names, merged = paths_with_merged(nodes, names, merged)
    key = tuple(os.path.realpath(p) for p in (nodes, names, merged))
    db = _TAXDB_CACHE.get(key)
    if db is None:
        import taxopy
        db = taxopy.TaxDb(nodes_dmp=nodes, names_dmp=names, merged_dmp=merged, keep_files=True)
        _TAXDB_CACHE[key] = db
    return db


def release_taxdb():
    """Forget every TaxDb this process cached, so its several GB can be freed. Callers that
    used to free their own TaxDb by clearing a module global (`P._TAXDB = None`) call this
    too, because `load_taxdb` keeps a reference. Returns how many were dropped."""
    n = len(_TAXDB_CACHE)
    _TAXDB_CACHE.clear()
    import gc
    gc.collect()
    return n


def current_taxid_in(taxdb, taxid):
    """current_taxid through a TaxDb's own merged map (getattr: test doubles carry none)."""
    t = as_taxid(taxid)
    if t is None:
        return None
    m = getattr(taxdb, "oldtaxid2newtaxid", None) or {}
    seen = set()
    while t in m and t not in seen:
        seen.add(t)
        t = m[t]
    return t


def empty_lineage():
    return {r: None for r in RANKS}


def lineage_or_none(taxid, taxdb):
    """The alignment-format lineage of a taxid (retired ids mapped first), or None when the dump
    does not hold it (a deleted taxon) or it is not an integer."""
    import taxopy
    from taxopy.exceptions import TaxidError
    t = current_taxid_in(taxdb, taxid)
    if t is None:
        return None
    try:
        rd = taxopy.Taxon(t, taxdb).rank_name_dictionary
    except TaxidError:
        return None
    return {
        "Kingdom": rd.get("superkingdom") or rd.get("kingdom") or rd.get("domain"),
        "Phylum": rd.get("phylum"), "Class": rd.get("class"), "Order": rd.get("order"),
        "Family": rd.get("family"), "Genus": rd.get("genus"), "Species": rd.get("species"),
    }


class LineageResolver:
    """taxid -> alignment-format lineage, cached per taxid; an unknown taxid gives the all-None
    lineage (as stored hits always had) and is counted in `unresolved`."""

    def __init__(self, taxdb):
        self.taxdb = taxdb
        self.cache: dict = {}
        self.unresolved: set = set()

    def __call__(self, taxid):
        if taxid is None:
            return empty_lineage()
        if taxid in self.cache:
            return self.cache[taxid]
        lin = lineage_or_none(taxid, self.taxdb)
        if lin is None:
            self.unresolved.add(taxid)
            lin = empty_lineage()
        self.cache[taxid] = lin
        return lin


def is_empty_lineage(lin):
    return not lin or not any((lin or {}).values())


# ------------------------------------------------------------------------------ hit repair
def _hit_lists(rec):
    for k, v in rec.items():
        if _HIT_LIST.match(k) and isinstance(v, list):
            yield k, v


def retired_empty_hits(records, merged=None):
    """[(record key, list key, index, taxid)] of the hits a repair would fill: a retired taxid
    and an empty lineage. Reads merged.dmp only."""
    m = load_merged() if merged is None else merged
    out = []
    for key, rec in records.items():
        if not isinstance(rec, dict):
            continue
        for lk, hits in _hit_lists(rec):
            for i, h in enumerate(hits):
                if isinstance(h, dict) and is_empty_lineage(h.get("lineage")):
                    t = hit_taxid(h)
                    if t is not None and t in m:
                        out.append((key, lk, i, t))
    return out


class LineageRepair:
    """Fill the empty lineages of retired-id hits in a {query: record} hit map, in memory.

    `repair(records)` returns a NEW top-level dict; a record with nothing to repair is the same
    object as before, a repaired one is a copy whose hit list is a copy whose repaired hits are
    copies with the new lineage (the input is never modified). The taxdump is loaded only when a
    retired-id hit is found. `report()` is the `_meta.lineage_repair` record."""

    def __init__(self, paths=None, taxdb=None, log=print):
        self.paths = paths
        self._taxdb = taxdb
        self.log = log or (lambda *a, **k: None)
        self.n_records = 0
        self.n_records_repaired = 0
        self.n_hits = 0
        self.n_hits_repaired = 0
        self.retired_taxids: set = set()
        self.n_hits_left_empty = 0
        self.unresolved_retired: set = set()
        self._stamp = None
        self.ran = False

    def _paths(self):
        if self.paths is None:
            self.paths = taxdump_paths()
        return self.paths

    def _db(self):
        if self._taxdb is None:
            n, m, g = self._paths()
            self.log(f"[lineage] loading the NCBI taxdump {n} with merged.dmp (~30 s, ~2.7 GB) ...")
            self._taxdb = load_taxdb(n, m, g)
        return self._taxdb

    def repair(self, records):
        paths = self._paths()
        self._stamp = taxdump_stamp(paths)
        merged = load_merged(paths[2])
        todo = retired_empty_hits(records, merged)
        self.ran = True
        self.n_records += sum(1 for r in records.values() if isinstance(r, dict))
        self.n_hits += sum(len(v) for r in records.values() if isinstance(r, dict)
                           for _, v in _hit_lists(r))
        if not todo:
            self._count_left_empty(records)
            return dict(records)
        resolver = LineageResolver(self._db())
        by_rec: dict = {}
        for key, lk, i, t in todo:
            by_rec.setdefault(key, []).append((lk, i, t))
        out = dict(records)
        for key, items in by_rec.items():
            rec = dict(records[key])
            lists = {}
            for lk, i, t in items:
                if lk not in lists:
                    lists[lk] = list(rec[lk])
                lin = resolver(t)
                self.retired_taxids.add(t)
                if is_empty_lineage(lin):
                    self.unresolved_retired.add(t)
                    continue
                lists[lk][i] = {**lists[lk][i], "lineage": dict(lin)}
                self.n_hits_repaired += 1
            rec.update(lists)
            out[key] = rec
            self.n_records_repaired += 1
        self._count_left_empty(out)
        self.log(f"[lineage] {self.n_hits_repaired} hits of {len(self.retired_taxids)} retired "
                 f"taxon ids in {self.n_records_repaired} records given their current id's "
                 f"lineage ({self.n_hits_left_empty} hits keep an empty lineage)")
        return out

    def _count_left_empty(self, records):
        n = 0
        for rec in records.values():
            if isinstance(rec, dict):
                for _, hits in _hit_lists(rec):
                    n += sum(1 for h in hits if isinstance(h, dict)
                             and is_empty_lineage(h.get("lineage")))
        self.n_hits_left_empty = n

    def report(self):
        return {"rule": REPAIR_RULE, "taxid_rule": TAXID_RULE,
                "taxdump": self._stamp or taxdump_stamp(self._paths()),
                "n_records": self.n_records, "n_records_repaired": self.n_records_repaired,
                "n_hits": self.n_hits, "n_hits_repaired": self.n_hits_repaired,
                "n_retired_taxids": len(self.retired_taxids),
                "n_retired_taxids_unresolved": len(self.unresolved_retired),
                "n_hits_empty_lineage_after": self.n_hits_left_empty}


def repair_is_current(report):
    """True when an audit's or manifest's `lineage_repair` record comes from this fix."""
    return (isinstance(report, dict) and report.get("taxid_rule") == TAXID_RULE
            and stamp_is_current_rule(report.get("taxdump")))


def audit_unrepaired_entries(audit, merged=None):
    """[(query, genome_id)] of the audit entries (selected[] and decisions[]) that look made from
    unrepaired hits: a retired genome-id taxid and no family, genus or species. merged.dmp only."""
    m = load_merged() if merged is None else merged
    out = []
    for q, rec in audit.items():
        if not isinstance(rec, dict) or str(q).startswith("_"):
            continue
        for part in ("selected", "decisions"):
            for e in rec.get(part) or []:
                if not isinstance(e, dict):
                    continue
                t = as_taxid(e.get("taxon_id"))
                if t is None:
                    t = taxid_of_genome(e.get("genome_id"))
                if t is not None and t in m and not any(e.get(k) for k in ("family", "genus", "species")):
                    out.append((q, e.get("genome_id")))
    return out
