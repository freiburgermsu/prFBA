#!/usr/bin/env python
"""
build_d100.py -- run build_synthetic_genomes_parallel.py unchanged in its selection and
merge logic, with four run-time patches the depth-100 deployment build needs:

 1. BV-BRC User-Agent. build_synthetic_genomes._api_json (the 'fast' genome builder used
    by the cache warm step) called urllib with the bare Python User-Agent, which BV-BRC now
    answers with HTTP 403 (re-verified 2026-10-29: bare UA -> 403, the header below -> 200;
    prefetch_gene_families.fetch_pgfams already sends it). Without this every selected genome
    missing from bvbrc_cache/kbase_genome_cache fails to fetch and is silently dropped from
    its ASV's merge. The patch sends the same header as prefetch_gene_families. Since
    2026-11-13 _api_json carries only fast_build_genome's genome row: the CDS rows come from
    prefetch_gene_families.fetch_patric_cds_rows (paged), whose transport sends the header
    itself, and _api_json sends prefetch_gene_families.USER_AGENT too, so this patch is now
    redundant; it is kept (same header, same requests) so the wrapper's behaviour is unchanged.
 2. --tieset SIDE.json (from tieset_gene_cache.py): wraps gene_count_fn and counts queries
    for genomes outside the tie set; if any occur the small cache could differ from the
    shared one, so the run ABORTS before writing the selection. With --selection no
    selection runs (no gene_count_fn query), so the guard is not applicable: it is not
    installed and the log says so.
 3. gc.freeze() before the merge ProcessPool forks, so the workers' cyclic GC does not touch
    (and copy-on-write duplicate) the parent's hits/audit objects -- at depth 100 those are
    ~5x the 20-hit size. Output is unaffected.
 4. Atomic genome-cache writes. build_synthetic_genomes.build_genome writes
    bvbrc_cache/kbase_genome_cache/{gid}.json in place; a kill mid-write (e.g. MemoryMax) would
    leave a truncated file in that SHARED cache, which every later build would fail to parse and
    silently drop from its merge. The patch writes {gid}.json.tmp.<pid>.<thread> and os.replace()s
    it; reads and the fetched content are unchanged.

BV-BRC PATRIC annotation only (since 2026-11-13, no option to include RefSeq): every source
genome dict (cached or fetched, patch 4's path included) passes through
build_synthetic_genomes.bvbrc_only (only features whose PATRIC_id is the genome's own,
'fig|<genome id>.'), and the manifest _meta records 'annotation'. The shipped
synthetic_genomes_d100 builds (2026-10-29/30) merged PATRIC and the imported RefSeq CDSs; they
are reproducible only from git at or before 3ce12d0, not with this code.

Every other argument goes to build_synthetic_genomes_parallel.py as-is (see its --help),
including --selection AUDIT (build from a prebuilt audit, no selection run) and the
feature-probability flags --pfunc {kn,e3} (default e3 since the 10k-panel gate passed,
2026-11-12; --pfunc kn keeps k/n everywhere), --pfunc-min-n, --pfunc-dedup,
--pfunc-pgfam-cache (the SHARED PGFam cache, not the --gene-cache tie-set file),
--pfunc-catalogue, --pfunc-allow-stale-catalogue, --pfunc-no-fetch, --pfunc-fetch-workers, and
--e3-n1 {off,on} (default off since 2026-12-30: a genome built from one source genome has p = 1 on
every feature, no E3; on = E3 at n = 1 too, as from 2026-12-17 to 2026-12-30). In e3 mode the E3 store is built in the parent before the merge pool forks, so patch 3's
gc.freeze() also covers it; this file's sha256 joins the manifest's _meta.pfunc code record.

Gene content: --content {union,vote} (default vote since 2026-12-20, build_synthetic_genomes.
CONTENT_DEFAULT), --content-key (default role for a vote since 2026-12-30, priced by
--content-pricing e3 with --pfunc kn; --content-key pgfam for the PGFam vote, priced by --pfunc;
build_synthetic_genomes.resolve_content_defaults), the function-store flags and --content-no-fetch
pass through as well. A tie-set (union) build must pass
--content union explicitly: --content vote, the default included, REFUSES --tieset (the tie-set guard
certifies the small cache only for the union build; nothing is written): build a vote set from
the union's audit with --selection AUDIT --content vote (no selection runs, no tie-set). It also
refuses a non-empty --out-dir, because a vote build is a NEW build and would otherwise replace an
existing build's files one ASV at a time. This file's sha256 also joins the vote's
_meta.content_meta code record.

The prFBA root is this file's real location (../), so a worktree runs its own code; in the
live tree that is /home/freiburger/Documents/prFBA, as before.

    python deployment_d100/build_d100.py --tieset GC.tieset.json --content union \
        --hits H --gene-cache GC --out-dir OUT --selection-out SEL --procs 8 --io-workers 8

Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import gc
import json
import os
import subprocess
import sys
import threading
import time
import urllib.request

PRFBA = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))   # /home/freiburger/Documents/prFBA
sys.path.insert(0, PRFBA)

import build_synthetic_genomes as BSG            # noqa: E402
import build_synthetic_genomes_parallel as BSGP  # noqa: E402
import select_references as S                    # noqa: E402

UA = {"User-Agent": BSG.PF.USER_AGENT}   # prefetch_gene_families.USER_AGENT (one source)


def _api_json_ua(core, query, timeout=60, retries=3):
    url = f"{BSG.API}/{core}/?{query}&http_accept=application/json"
    last = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as resp:
                return json.load(resp)
        except Exception as exc:
            last = exc
            time.sleep(1.5 * (attempt + 1))
    raise last


def _build_genome_atomic(gid, cache_dir, builder):
    """build_synthetic_genomes.build_genome with an atomic cache write (same reads/fetches,
    the same helpers: BV-BRC PATRIC annotation only on the cache-read and the fresh path)."""
    os.makedirs(cache_dir, exist_ok=True)
    path = os.path.join(cache_dir, f"{gid}.json")
    if os.path.exists(path):
        return BSG.load_source_genome(path)
    g = BSG.fetch_source_genome(gid, builder)
    tmp = f"{path}.tmp.{os.getpid()}.{threading.get_ident()}"
    with open(tmp, "w") as f:
        json.dump(g, f)
    os.replace(tmp, path)
    return g


def _pop_arg(argv, name):
    if name in argv:
        i = argv.index(name)
        val = argv[i + 1]
        del argv[i:i + 2]
        return val
    return None


def _content_of(argv):
    """The --content value the parallel builder will see in a pass-through argv, parsed with
    the builders' own --content arguments (build_synthetic_genomes.add_content_args): the LAST
    occurrence wins, '--content=vote' and abbreviations are read as argparse reads them, and
    the builders' default applies when absent."""
    import argparse
    ap = argparse.ArgumentParser(add_help=False)
    BSG.add_content_args(ap)
    return ap.parse_known_args(argv)[0].content


def _out_dir_of(argv):
    """The --out-dir the parallel builder will see (same parsing rules as _content_of)."""
    import argparse
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument("--out-dir", default=None)
    return ap.parse_known_args(argv)[0].out_dir


def main():
    argv = sys.argv[1:]
    tieset_path = _pop_arg(argv, "--tieset")
    from_selection = any(a == "--selection" or a.startswith("--selection=") for a in argv)
    if _content_of(argv) == "vote":
        if tieset_path:
            raise SystemExit("[build_d100] refusing --tieset with --content vote (the default since "
                             "2026-12-20): the tie-set guard certifies the small gene cache only for "
                             "the union build. Pass --content union for a tie-set build, or build a "
                             "vote set from the union's selection audit (--selection AUDIT --content "
                             "vote, no --tieset). Nothing was written.")
        # a vote build is a NEW build: never write into an existing one (a union build, or an
        # earlier vote build), whose files it would replace one ASV at a time
        od = _out_dir_of(argv)
        if od and os.path.isdir(od) and os.listdir(od):
            raise SystemExit(f"[build_d100] refusing --content vote into the non-empty --out-dir "
                             f"{od} ({len(os.listdir(od))} entries): a vote build is a new build "
                             f"and would overwrite what is there. Give a NEW output directory "
                             f"(ending in _d100 for the depth-100 standard, e.g. "
                             f"synthetic_genomes_vote_bvbrc_d100). Nothing was written.")
    sys.argv = [os.path.join(PRFBA, "build_synthetic_genomes_parallel.py")] + argv
    # the E3 code record in the manifest (_meta.pfunc.code_provenance) includes this wrapper
    me = os.path.abspath(__file__)
    if me not in BSG.PFUNC_PROVENANCE_FILES:
        BSG.PFUNC_PROVENANCE_FILES.append(me)

    # provenance of the code that runs
    try:
        head = subprocess.run(["git", "-C", PRFBA, "rev-parse", "HEAD"], capture_output=True,
                              text=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", PRFBA, "status", "--porcelain", "--",
                                "build_synthetic_genomes.py", "build_synthetic_genomes_parallel.py",
                                "select_references.py", "prefetch_gene_families.py",
                                "pfunc_estimator.py"],
                               capture_output=True, text=True).stdout.strip()
    except Exception:
        head, dirty = "?", "?"
    print(f"[build_d100] prFBA HEAD {head} | pipeline files dirty: {dirty or 'no'} | "
          f"merge module {BSG.KB.__file__}", flush=True)

    # 1. BV-BRC User-Agent for the fast genome builder
    BSG._api_json = _api_json_ua
    print("[build_d100] patched build_synthetic_genomes._api_json with the BV-BRC User-Agent", flush=True)
    BSG.build_genome = _build_genome_atomic
    print("[build_d100] patched build_synthetic_genomes.build_genome: atomic genome-cache writes", flush=True)

    # 2. tie-set guard on gene_count_fn (selection runs only with --hits)
    stats = {"queries": 0, "outside": 0, "examples": []}
    if tieset_path and from_selection:
        print(f"[build_d100] tie-set guard not applicable with --selection (no selection run, "
              f"no gene_count_fn queries); --tieset {tieset_path} ignored", flush=True)
    elif tieset_path:
        tie = set(json.load(open(tieset_path))["tieset"])
        orig = S.gene_count_from_provider

        def guarded(provider):
            f = orig(provider)

            def count(gid):
                stats["queries"] += 1
                if str(gid) not in tie:
                    stats["outside"] += 1
                    if len(stats["examples"]) < 10:
                        stats["examples"].append(str(gid))
                return f(gid)
            return count
        S.gene_count_from_provider = guarded
        orig_exact = BSGP.exact_select

        def exact_select_checked(*a, **k):
            audit, summary = orig_exact(*a, **k)
            print(f"[build_d100] tie-set guard: {stats['queries']} gene_count_fn queries, "
                  f"{stats['outside']} outside the {len(tie)}-genome tie set", flush=True)
            if stats["outside"]:
                raise SystemExit(f"[abort] gene_count_fn queried {stats['outside']} genomes outside the "
                                 f"tie set (e.g. {stats['examples']}): the small cache is not "
                                 f"equivalent to the shared one; nothing was written")
            return audit, summary
        BSGP.exact_select = exact_select_checked
        print(f"[build_d100] tie-set guard on ({len(tie)} genomes from {tieset_path})", flush=True)

    # 3. freeze the parent's objects before the merge pool forks
    _PPE = BSGP.ProcessPoolExecutor

    def ppe_frozen(*a, **k):
        gc.collect()
        gc.freeze()
        print(f"[build_d100] gc.freeze() before forking the merge pool "
              f"({gc.get_freeze_count()} objects frozen)", flush=True)
        return _PPE(*a, **k)
    BSGP.ProcessPoolExecutor = ppe_frozen

    rc = BSGP.main()
    print(f"[build_d100] modelseedpy imported: {'modelseedpy' in sys.modules}", flush=True)
    return rc


if __name__ == "__main__":
    sys.exit(main())
