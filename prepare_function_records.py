#!/usr/bin/env python
"""
prepare_function_records.py -- get the function-string store (function_strings.py) ready for a
deployment-scale PrGR build: install it in its permanent place, say where it is and whether its
clade catalogue is current, and find (and, only when asked, fetch) the records a build needs.

WHAT A BUILD NEEDS. A record is looked up, never fetched, while the genomes are built, so each one
has to be in the store before the build starts:
  tied      every genome of an ASV's exact-tie pool: the selection keeps the gene-richest genome of
            a species, so it counts the genes of all of them (--hits with --selection-key role or
            string; a prebuilt --selection has settled that)
  selected  the references the genome is built from (a build refuses an ASV whose reference has no
            record)
  voting    the neighbours that vote, and with --content-pricing e3 the ones that price (the two
            lists can hold different genomes of one species)
  clade     --content-pricing e3: the members of the family or order of every selected reference
A genome without a record is dropped from the vote or the prior and counted, which changes the
result; one of the first two kinds stops the run or the ASV.

IN THE BUILDERS (build_synthetic_genomes.py, build_synthetic_genomes_parallel.py; RecordPrep here)
  --content-function-dry-run [FILE]   list what is missing, by kind, and stop. Nothing is fetched or
      built and no audit is written (the record index, a cache, takes in records that are new on
      disk). FILE gets the missing ids, one per line. Exit code 1 when any is missing, else 0.
  --content-function-fetch            fetch the missing ones from BV-BRC (read-only, genome ids
      only, --content-function-fetch-workers requests at once), then build. Two passes: the tied
      genomes before the selection, the others after it, when the references are known. A record is
      written only when BV-BRC's answer was complete. A genome BV-BRC has no annotation for is
      counted and reported; any other failure stops the run before the build, and the same command
      then goes on from there.
  Without either option nothing is fetched and nothing changes.
Fetched genomes are not clade members until the catalogue is rebuilt. For a build priced with e3
(--content-pricing), fetch and rebuild first, then build:
  1. BUILDER ... --content-function-dry-run missing.txt
  2. function_strings.py index --ids missing.txt --fetch
  3. prepare_function_records.py status        (prints the command that rebuilds the catalogue)
  4. BUILDER ... --content-function-fetch      (what the settled references still need: usually nothing)

COMMANDS
  prepare_function_records.py install [--mode copy|hardlink|symlink] [--to DIR]
                                      [--records D] [--index I] [--catalogue C] [--workers N]
      Put the present store (default: the scratch one, function_strings.SCRATCH_PATHS) in DIR
      (default: function_strings.STORE_HOME). `records` appears last, so a build started meanwhile
      still uses the old place, and an interrupted install goes on when it is run again.
        copy      independent files. Needed when DIR is on another file system.
        hardlink  no space for the records, which survive the removal of the old names; the index
                  is copied. The same file system only.
        symlink   no space at all, but everything stays where it was.
      Size and modification time are kept, so the index needs no parsing again and the catalogue's
      digest still holds; both are checked. The old store is only read.
  prepare_function_records.py status [--dir D ...] [--index I] [--catalogue C]
      Where each part is and why (option, environment, repository, scratch), its size, how many
      records the index holds, and whether the catalogue is current, with the command that rebuilds
      it when it is not. Exit code 0 only when it is.

Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sqlite3
import sys
from concurrent.futures import ThreadPoolExecutor

import function_strings as F
import pfunc_strings as PS
import select_references as S

KINDS = ("tied", "selected", "voting", "clade")
MODES = ("copy", "hardlink", "symlink")
PGFAM = "pgfam"                       # the shipped key: it reads no function record
# BV-BRC fetches of 2026-12-20/23 (168,367 records): 10 to 17 genomes per second at 8 requests at
# once, so about 1.3 per second and request; 67 kB of record and 29 kB of index per genome
RATE_PER_WORKER = 1.3
BYTES_PER_GENOME = (67_000, 29_000)


# =========================================================================== what a build needs
def tied_genomes(hits):
    """{asv: [genome ids]}: the genomes whose gene count the exact selection asks for, i.e. each
    ASV's exact-tie pool. Read off the selection itself (run here without counts), so it cannot
    drift from it: which genomes are in the pool does not depend on the counts."""
    if not S.DEFAULT_KNOBS["select_all"]:
        raise ValueError("the legacy reducer (select_all=False) reads gene sets one after the other, "
                         "depending on the ones before: its genomes cannot be listed in advance")
    out = {}
    for asv, rec in hits.items():
        asked = {}
        S.select_representatives(rec, gene_count_fn=lambda g: asked.setdefault(str(g)))   # None
        out[asv] = list(asked)
    return out


def needed_genomes(records, key, catalogue=None, open_ties=None):
    """{kind: genome ids} a function-string vote on `records` ({asv: audit record}) looks up:
    'selected', 'voting' and, with a clade catalogue (--content-pricing e3), 'clade'.
    build_synthetic_genomes.content_required_genomes plus the selected references.

    open_ties {asv: tied genomes}: ASVs whose reference is not settled yet (the gene count of a
    tied genome is unknown): the clades of all of them are then included."""
    import consensus_vote as CV
    out = {k: set() for k in KINDS[1:]}
    for asv, rec in records.items():
        if not rec.get("selected"):
            continue
        reps = [str(s["genome_id"]) for s in rec["selected"]]
        out["selected"].update(reps)
        out["voting"] |= CV.required_genomes(rec, key=key)
        if catalogue is not None:
            out["voting"].update(g for g, _ in PS.neighbours_from_decisions(rec, dedup="species"))
            for anchor in {*reps, *(open_ties or {}).get(asv, ())}:   # any can anchor the prior
                out["clade"].update(PS.clade_members(anchor, catalogue, taxdb="auto")[1])
    return out


class RecordPrep:
    """The records of one run: found in the store, counted by kind and, with fetch=True, fetched.

    dirs / index / catalogue: as the builders take them (None: the defaults). key, selection_key,
    pricing: --content-key ('pgfam' for a run whose vote reads no function record), --selection-key
    and --content-pricing. fetch_dir: where fetched records go; default the record directory, when
    there is one, and it is added to `dirs` (read last) when it is another. Without `fetch` (a dry
    run) an existing one is read, so that an earlier fetch's records are not listed as missing, and
    nothing is written to it. strict_ties: a tied genome that stays without a record stops the run
    (the selection would). accept: the build's content sources, so the store reads (or skips) a
    marked RASTtk (local) directory exactly as the build's own stores do (FunctionStore(accept=)):
    a re-annotated genome counts as answered by its RASTtk (local) record only when the build reads
    that record."""

    def __init__(self, *, dirs=None, index=None, catalogue=None, key=PGFAM, selection_key=PGFAM,
                 pricing="q", fetch=False, fetch_dir=None, workers=2, strict_ties=True, log=print,
                 accept=("bvbrc",)):
        if key == PGFAM and selection_key == PGFAM:
            raise SystemExit("[records] --content-function-fetch / --content-function-dry-run need "
                             "--content-key or --selection-key role or string: this run reads no "
                             "function record")
        if not 1 <= int(workers) <= F.MAX_WORKERS:
            raise SystemExit(f"[records] --content-function-fetch-workers must be 1 to "
                             f"{F.MAX_WORKERS} (BV-BRC requests at once), not {workers}")
        self.dirs = [os.path.abspath(d) for d in F.or_default(dirs, "records")]
        self.index = os.path.abspath(F.or_default(index, "index"))
        self.key, self.selection_key, self.pricing = key, selection_key, pricing
        self.fetch, self.workers, self.strict_ties = bool(fetch), int(workers), strict_ties
        self.log = log or (lambda *a: None)
        self.fetch_dir = None
        if fetch:
            if fetch_dir is None and len(self.dirs) > 1:
                raise SystemExit(f"[records] {len(self.dirs)} record directories: say which one takes "
                                 f"the fetched records with --content-function-fetch-dir")
            self.fetch_dir = os.path.abspath(fetch_dir or self.dirs[0])
            # a directory named as the store must exist (a mistyped one would be filled from
            # scratch); the default one and an explicit fetch directory may be new
            if not os.path.isdir(self.fetch_dir) and (fetch_dir or dirs is None):
                os.makedirs(self.fetch_dir)
                self.log(f"[records] created {self.fetch_dir}")
            if os.path.realpath(self.fetch_dir) not in map(os.path.realpath, self.dirs):
                self.dirs.append(self.fetch_dir)
        elif fetch_dir is not None and os.path.isdir(fetch_dir) \
                and os.path.realpath(fetch_dir) not in map(os.path.realpath, self.dirs):
            # a dry run creates nothing, but it must count what an earlier, interrupted fetch into
            # that directory already stored, or it lists records the store has
            self.dirs.append(os.path.abspath(fetch_dir))
            self.log(f"[records] reading {os.path.abspath(fetch_dir)} too (an earlier fetch's "
                     f"records); nothing is written there")
        self._store = self._catalogue = None
        self._cat_path = catalogue
        self.accept = tuple(accept)
        self.kinds = {k: set() for k in KINDS}
        self.missing_before, self.absent, self.empty = set(), set(), set()
        self.reasons, self.fetched, self._seen = {}, set(), set()
        self.drift = None                       # pfunc_strings.catalogue_drift, e3 pricing only

    @property
    def store(self):
        if self._store is None:
            self._store = F.FunctionStore(self.dirs, self.index, fetch_dir=self.fetch_dir, log=self.log,
                                          accept=self.accept)
        return self._store

    @property
    def catalogue(self):
        """The loaded clade catalogue of an e3-priced run (hand it to prepare_content), else None."""
        if self._catalogue is None and self.key != PGFAM and self.pricing == "e3":
            self._catalogue = PS.load_clade_catalogue(
                os.path.abspath(F.or_default(self._cat_path, "catalogue")))
        return self._catalogue

    def _ensure(self, gids):
        """Look the genomes up; fetch those without a record when the run asked for it."""
        want = set(gids) - self._seen
        self._seen |= want
        if not want:
            return
        rep = self.store.ensure(want)
        self.empty.update(rep["empty"])
        self.missing_before.update(rep["absent"])
        self.absent.update(rep["absent"])
        if not (self.fetch and rep["absent"]):
            return
        self.log(f"[records] fetching {len(rep['absent'])} records from BV-BRC into {self.fetch_dir} "
                 f"({self.workers} requests at once)")
        got = self.store.ensure(rep["absent"], fetch=True, workers=self.workers)
        new = set(rep["absent"]) - set(got["absent"])
        self.fetched |= new
        self.absent -= new
        self.reasons.update(got["fetch_failed"])
        again = {g: r for g, r in got["fetch_failed"].items() if not F.no_record_to_fetch(r)}
        if again:
            raise SystemExit(f"[records] {len(again)} of {len(rep['absent'])} records could not be "
                             f"fetched, e.g. {dict(list(again.items())[:3])}. The {len(new)} "
                             f"fetched ones are in {self.fetch_dir}: run the same command again to go "
                             f"on from there. Nothing was built.")

    def before_selection(self, hits):
        """The tied genomes of a selection on function-string keys. Returns tied_genomes(hits)
        ({} for the pgfam selection key, which reads no record)."""
        if self.selection_key == PGFAM:
            return {}
        ties = tied_genomes(hits)
        self.kinds["tied"] = {g for t in ties.values() for g in t}
        self._ensure(self.kinds["tied"])
        lost = self._unusable("tied")
        if lost and self.strict_ties:
            why = {g: self.reasons.get(g, "its record holds no function string") for g in lost[:10]}
            text = (f"{len(lost)} tied genomes have no usable record, so the selection cannot count "
                    f"their genes: {why}. --selection-no-strict counts them as unknown instead.")
            if self.fetch:
                raise SystemExit(f"[records] {text} Nothing was built.")
            self.log(f"[records] WARNING: a build stops: {text}")
        return ties

    def _unusable(self, kind):
        """The genomes of a kind that no (further) fetch can give a usable record: one without a
        function string, and after a fetch those BV-BRC has none for."""
        return sorted(self.kinds[kind] & (self.empty | (self.absent if self.fetch else set())))

    def after_selection(self, records, open_ties=None):
        """The genomes the vote (and the e3 pricing) of these audit records look up."""
        if self.key != PGFAM:
            self.kinds.update(needed_genomes(records, self.key, self.catalogue, open_ties))
            self.kinds["tied"].update(g for t in (open_ties or {}).values() for g in t)
            self._ensure(set().union(*self.kinds.values()))
        for line in self.lines():
            self.log(f"[records] {line}")
        lost = self._unusable("selected")
        if lost:
            self.log(f"[records] WARNING: {len(lost)} selected references have no usable record: the "
                     f"build refuses their ASVs. {lost[:10]}")
        if self.catalogue is not None:
            self.drift = PS.catalogue_drift(self.catalogue, self.dirs)
        if self.drift and not self.drift["current"]:
            self.log(f"[records] the clade catalogue is NOT current: {self.drift['n_added']:,} genomes of "
                     f"the store are not in it ({len(self.fetched - set(self.catalogue.genomes)):,} of them "
                     f"fetched now), so they are no clade members in this build, and "
                     f"{self.drift['n_removed']:,} are gone. To change that, stop, rebuild it and build "
                     f"again:\n    "
                     f"{PS.catalogue_rebuild_command(self.catalogue.path, self.dirs, self.index)}")

    def lines(self):
        """The counts, one line per kind."""
        r = self.report()
        out = [f"{k:<9}{r['needed'][k]:>8,} needed{r['missing_before'][k]:>8,} without a record"
               + (f"{r['missing'][k]:>8,} after the fetch" if self.fetch else "")
               for k in (*KINDS, "all")]
        if self.empty:
            out.append(f"{len(self.empty):,} records hold no function string, e.g. {sorted(self.empty)[:5]}")
        return out

    def report(self):
        """The counts for the manifest (JSON-ready): needed, missing_before (this preparation) and
        missing (after it) by kind, the fetch, and why BV-BRC gave no record (20 examples)."""
        kinds = {**self.kinds, "all": set().union(*self.kinds.values())}

        def count(ids=None):
            return {k: len(v if ids is None else v & ids) for k, v in kinds.items()}
        return {"dirs": self.dirs, "index": self.index, "fetch": self.fetch, "fetch_dir": self.fetch_dir,
                "workers": self.workers if self.fetch else None, "n_fetched": len(self.fetched),
                "needed": count(), "missing_before": count(self.missing_before),
                "missing": count(self.absent), "n_empty_records": len(self.empty),
                "n_records_not_in_catalogue": self.drift and self.drift["n_added"],
                "no_record_reasons": {g: self.reasons[g] for g in sorted(self.reasons)[:20]}}


def dry_run(prep, hits=None, audit=None, provider=None, tiebreak=True, listing=None,
            genome_cache_dir=None):
    """What a build of these inputs is missing: print it and write the ids to `listing`. Returns the
    exit code, 1 when any record is missing. Nothing is fetched, and nothing else is written but the
    record index.

    hits: the selection is done here, in memory, on `provider` (the selection's gene provider, not
    strict); audit: a prebuilt selection. While a tied genome has no record the reference of its
    ASV is open: its clade genomes are then listed for every tied genome, so the list can hold a
    few more than the build will need, never fewer."""
    open_ties = {}
    if audit is None:
        ties = prep.before_selection(hits) if tiebreak else {}
        count = S.gene_count_from_provider(provider) if provider is not None and tiebreak else None
        if count is not None:
            open_ties = {a: t for a, t in (ties or tied_genomes(hits)).items()
                         if len(t) > 1 and any(count(g) is None for g in t)}
        audit, _summary = S.build_audit(hits, gene_provider=provider, gene_count_fn=count)
    prep.after_selection(audit, open_ties)
    if open_ties:
        prep.log(f"[records] {len(open_ties):,} ASVs have a tied genome of unknown gene count: their "
                 f"references may change once it is there")
    if genome_cache_dir is not None:
        reps = {str(s["genome_id"]) for r in audit.values() for s in r.get("selected") or ()}
        n = sum(1 for g in reps if not os.path.exists(os.path.join(genome_cache_dir, f"{g}.json")))
        prep.log(f"[records] {n:,} of {len(reps):,} selected references have no genome dict in "
                 f"{genome_cache_dir}: every build fetches those from BV-BRC itself")
    miss = sorted(prep.absent)
    if listing:
        listing = os.path.abspath(listing)
        with open(listing, "w") as fh:
            fh.writelines(f"{g}\n" for g in miss)
        prep.log(f"[records] wrote {listing}: {len(miss):,} genome ids")
    if miss:
        rec, ix = (len(miss) * b / 1e6 for b in BYTES_PER_GENOME)
        prep.log(f"[records] DRY RUN: {len(miss):,} records are missing, e.g. {miss[:5]}. "
                 f"--content-function-fetch would fetch them: about "
                 f"{len(miss) / RATE_PER_WORKER / prep.workers / 60:,.0f} min at {prep.workers} requests "
                 f"at once, {rec:,.0f} MB of records and {ix:,.0f} MB of index")
    else:
        prep.log("[records] DRY RUN: every record this build needs is in the store")
    return int(bool(miss))


# =========================================================================== install
def _put(src, dst, mode):
    """One record file, its size and modification time kept. Skipped when it is there already."""
    st = os.stat(src)
    try:
        have = os.stat(dst)
        if (have.st_size, have.st_mtime_ns) == (st.st_size, st.st_mtime_ns):
            return 0
    except FileNotFoundError:
        pass
    tmp = f"{dst}.tmp"
    if os.path.lexists(tmp):
        os.remove(tmp)
    if mode == "hardlink":
        os.link(src, tmp)
    else:
        shutil.copy2(src, tmp)
    os.replace(tmp, dst)
    return 1


def _copy_index(src, dst, old_dir, new_dir):
    """A consistent copy of a live index (SQLite's own backup), its rows moved from the directory
    old_dir to new_dir. Returns the number of rows moved."""
    tmp = f"{dst}.partial"
    for f in (tmp, f"{tmp}-journal", f"{tmp}-wal", f"{tmp}-shm"):
        if os.path.exists(f):
            os.remove(f)
    a, b = sqlite3.connect(f"file:{src}?mode=ro", uri=True, timeout=600), sqlite3.connect(tmp)
    try:
        a.backup(b)
        b.execute("PRAGMA journal_mode=DELETE")          # one file again, before it is renamed
        v = b.execute("SELECT v FROM meta WHERE k='version'").fetchone()[0]
        if v != F.INDEX_VERSION:
            raise SystemExit(f"[install] {src} has layout version {v}, this code {F.INDEX_VERSION}: "
                             f"install without it (--index none), it is rebuilt from the records")
        n = b.execute("UPDATE record SET dir=? WHERE dir=?", (new_dir, old_dir)).rowcount
        b.commit()
    finally:
        a.close()
        b.close()
    os.replace(tmp, dst)
    return n


def install(home=F.STORE_HOME, mode="copy", records=None, index=None, catalogue=None, workers=8,
            log=print):
    """Put a store into `home` (module docstring). records / index / catalogue: the store to take,
    default the scratch one; 'none' leaves the index or the catalogue out. Returns the report."""
    if mode not in MODES:
        raise ValueError(f"mode must be one of {MODES}, not {mode!r}")
    src = {k: os.path.realpath(v or F.SCRATCH_PATHS[k]) if v != "none" else None
           for k, v in (("records", records), ("index", index), ("catalogue", catalogue))}
    home = os.path.realpath(home)                    # FunctionStore resolves links too, and the index
    dst = F.store_paths(home)                        # and the catalogue name the directory
    gone = [p for p in src.values() if p is not None and not os.path.exists(p)]
    if src["records"] is None or gone:
        raise SystemExit(f"[install] nothing to install from: {gone or 'no record directory'}")
    if os.path.lexists(dst["records"]):
        raise SystemExit(f"[install] {dst['records']} exists already: a store is installed once. New "
                         f"records are fetched into it (--content-function-fetch)")
    t = F.now_ct()
    if mode == "symlink":
        os.makedirs(home, exist_ok=True)
        for k in ("index", "catalogue", "records"):
            if src[k] is not None:
                if os.path.lexists(dst[k]):
                    raise SystemExit(f"[install] {dst[k]} exists already")
                os.symlink(src[k], dst[k])
        log(f"[install] linked {home} to {src}: the files stay where they are")
        return {"home": home, "mode": mode, "from": src, "at": t}
    names = sorted(f for f in os.listdir(src["records"]) if f.endswith(".json.gz"))
    size = {"records": sum(os.stat(os.path.join(src["records"], f)).st_blocks for f in names) * 512,
            **{k: os.path.getsize(src[k]) for k in ("index", "catalogue") if src[k] is not None}}
    disk = home                                      # what is there of it now: its file system
    while not os.path.exists(disk):
        disk = os.path.dirname(disk)
    if mode == "hardlink" and os.stat(src["records"]).st_dev != os.stat(disk).st_dev:
        raise SystemExit(f"[install] {src['records']} and {home} are on different file systems, where a "
                         f"hard link is impossible: use --mode copy ({sum(size.values()) / 1e9:.1f} GB)")
    part = f"{dst['records']}.partial"
    need = sum(size.values()) - (size["records"] if mode == "hardlink" else 0)
    done = (sum(e.stat().st_blocks for e in os.scandir(part)) * 512
            if mode == "copy" and os.path.isdir(part) else 0)
    free = shutil.disk_usage(disk).free
    log(f"[install] {len(names):,} records ({size['records'] / 1e9:.1f} GB), index and catalogue "
        f"({(sum(size.values()) - size['records']) / 1e9:.1f} GB) from {src['records']}; {mode} into "
        f"{home} needs {(need - done) / 1e9:.1f} GB, {free / 1e9:.0f} GB free")
    if need - done > free:
        raise SystemExit("[install] not enough space. Nothing was installed.")
    os.makedirs(part, exist_ok=True)
    with ThreadPoolExecutor(workers) as ex:
        n_new = sum(ex.map(lambda f: _put(os.path.join(src["records"], f), os.path.join(part, f), mode),
                           names))
    gids = [f[:-8] for f in names]
    was, now = PS.store_digest([src["records"]], gids=gids), PS.store_digest([part])
    if was["sha256"] != now["sha256"]:
        raise SystemExit(f"[install] the records in {part} do not match {src['records']} "
                         f"({now['n_records']} and {was['n_records']} files): some changed meanwhile, or "
                         f"{part} holds others. Run it again, or remove that directory first.")
    rep = {"home": home, "mode": mode, "from": src, "at": t, "n_records": len(names),
           "n_records_put_now": n_new, "bytes": size, "records_sha256": now["sha256"]}
    if src["index"] is not None:
        rep["n_index_rows"] = _copy_index(src["index"], dst["index"], src["records"], dst["records"])
        log(f"[install] index: {rep['n_index_rows']:,} records in it now belong to {dst['records']}")
    if src["catalogue"] is not None:
        with open(src["catalogue"]) as fh:
            cat = json.load(fh)
        st = cat["_meta"]["store"]
        # the digest is over names, sizes and times, which are kept; only the places change
        cat["_meta"]["installed"] = {"from": src["catalogue"], "at": t, "mode": mode,
                                     "store_dirs_then": st["dirs"], "index_then": cat["_meta"].get("index")}
        move = {src["records"]: dst["records"]}
        st["dirs"] = [move.get(d, d) for d in st["dirs"]]
        st["by_dir"] = {move.get(d, d): n for d, n in st["by_dir"].items()}
        if src["index"] is not None:
            cat["_meta"]["index"] = dst["index"]
        PS._atomic_json(cat, dst["catalogue"])
    os.replace(part, dst["records"])                 # last: from here on the defaults are `home`'s
    log(f"[install] {home} is in place ({n_new:,} records put there now)")
    return rep


# =========================================================================== status
def status(dirs=None, index=None, catalogue=None):
    """Where the store is and whether its catalogue is current (JSON-ready; module docstring)."""
    given = {"records": dirs, "index": index, "catalogue": catalogue}
    at = {k: F.or_default(v, k) for k, v in given.items()}
    out = {"origin": {k: "option" if v else F.DEFAULT_ORIGIN[k] for k, v in given.items()}}
    dirs = [os.path.realpath(d) for d in at["records"]]
    out["records"], files = [], {}
    for d in dirs:
        if not os.path.isdir(d):
            out["records"].append({"dir": d, "exists": False})
            continue
        files[d] = {e.name[:-8]: e.stat() for e in os.scandir(d) if e.name.endswith(".json.gz")}
        out["records"].append({"dir": d, "n_records": len(files[d]),
                               **({"marked": F.dir_schema(d)} if F.dir_schema(d) else {}),
                               "gb_on_disk": round(sum(s.st_blocks for s in files[d].values()) * 512e-9, 2)})
    ix, cat = (os.path.realpath(at[k]) for k in ("index", "catalogue"))
    out["index"] = {"path": ix, "exists": os.path.exists(ix)}
    if out["index"]["exists"]:
        con = sqlite3.connect(f"file:{ix}?mode=ro", uri=True, timeout=600)
        try:
            # a marked directory's rows are keyed '<dir>#schema=<schema>' (FunctionStore)
            n = sum((s := files[d].get(g)) is not None and (s.st_size, s.st_mtime_ns) == (size, mt)
                    for d in files
                    for g, size, mt in con.execute(
                        "SELECT gid, size, mtime_ns FROM record WHERE dir=?",
                        (d if F.dir_schema(d) is None else f"{d}#schema={F.dir_schema(d)}",)))
        finally:
            con.close()
        out["index"].update(gb=round(os.path.getsize(ix) / 1e9, 2), n_records_current=n,
                            n_records_to_index=sum(map(len, files.values())) - n)
    out["catalogue"] = {"path": cat, "exists": os.path.exists(cat), "current": False}
    if out["catalogue"]["exists"] and len(files) == len(dirs):
        c = PS.load_clade_catalogue(cat)
        out["catalogue"].update(n_genomes=len(c.genomes), generated=c.meta.get("generated"),
                                **PS.catalogue_drift(c, dirs))      # unmarked directories only
    if not out["catalogue"]["current"]:
        out["catalogue"]["rebuild"] = PS.catalogue_rebuild_command(cat, dirs, ix)
    return out


# =========================================================================== CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("install", help="put the present store in its permanent place")
    p.add_argument("--mode", choices=MODES, default="copy")
    p.add_argument("--to", default=F.STORE_HOME, metavar="DIR", help="default %(default)s")
    for k in ("records", "index", "catalogue"):
        p.add_argument(f"--{k}", help=f"the {k} to take (default {F.SCRATCH_PATHS[k]}"
                                      + ("" if k == "records" else "; 'none' leaves it out") + ")")
    p.add_argument("--workers", type=int, default=8, help="files at once (default %(default)s)")
    q = sub.add_parser("status", help="where the store is; is the clade catalogue current?")
    q.add_argument("--dir", action="append", help="record directory, repeatable")
    q.add_argument("--index")
    q.add_argument("--catalogue")
    a = ap.parse_args(argv)
    if a.cmd == "install":
        print(json.dumps(install(a.to, a.mode, a.records, a.index, a.catalogue, a.workers), indent=1))
        return 0
    rep = status(a.dir, a.index, a.catalogue)
    print(json.dumps(rep, indent=1), flush=True)
    c = rep["catalogue"]
    print("[status] the clade catalogue is " + (
        "current" if c["current"] else "NOT current: " + (
            f"{c['n_added']:,} records were added and {c['n_removed']:,} removed since it was built"
            if c.get("n_added") or c.get("n_removed") else
            "records were rewritten since it was built" if "n_added" in c else
            "it, or a record directory, does not exist")), file=sys.stderr)
    return 0 if c["current"] else 1


if __name__ == "__main__":
    sys.exit(main())
