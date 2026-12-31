#!/usr/bin/env python
"""
build_synthetic_genomes_parallel.py — maximally-parallel driver for the per-ASV synthetic
KBase genomes, reproducing the shape of the prior codiffusion_bioreactor/genome_objects run
(functions + KBase aliases + RAST ontology + per-function probability, NO sequences) but
keyed per ASV.

It reuses the tested single-genome + per-ASV merge code in build_synthetic_genomes.py and
parallelizes the two expensive, independent axes on this 64-core box:

  1. EXACT selection  — build the reference-selection audit with the BV-BRC PGFam gene
     provider (exact gene-set novelty), NOT the estimator. The estimated audit on disk is
     refused by design; this regenerates the authoritative gene_data="bvbrc" audit.
  2. WARM the genome cache (threaded, network-bound) — fetch every SELECTED genome_id's
     fast source dict once (2 BV-BRC calls each; BV-BRC PATRIC annotation only), cached to
     bvbrc_cache/kbase_genome_cache/{gid}.json (new files only; existing ones are filtered on read).
  3. MERGE per ASV (process pool, CPU-bound) — union the selected genomes' genes by FUNCTION
     via LocalGenomeConverter.create_synthetic_genome, tag core/accessory provenance, and
     write {asv}.json + genome_objects/{asv}.json + taxonomies/{asv}.json + provenance/{asv}.json.

Caches are warmed BEFORE the process pool so workers are read-only on the cache (no fetch
race). Abstained ASVs (n_selected == 0) get a manifest entry, no genome.

--selection AUDIT builds from a prebuilt exact audit instead of --hits (skips step 1; an
'estimated' audit is refused unless --allow-estimated, as in build_synthetic_genomes.py).

Retired NCBI taxon ids (2026-12-28; build_synthetic_genomes.py RETIRED NCBI TAXON IDS): with
--hits the stored hit lineages of genomes under a retired id are repaired in memory before the
domain filter and the selection (BSG.selection_hits), and the repair's report goes into the
audit's and the manifest's _meta.lineage_repair (also for a --limit run, which writes no audit);
a --selection audit selected from unrepaired lineages is refused (BSG.audit_lineage_check), and
the manifest then carries the verdict, the audit's current lineage_repair or None, with an audit
record that is not current kept as lineage_repair_in_audit. Checking a --selection audit without
a current lineage_repair (every audit made before the fix) reads merged.dmp, so it needs the
NCBI dump: PRGR_TAXDUMP_DIR when set, else this tree, else the live checkout (only merged.dmp is
read, but nodes.dmp and names.dmp must sit beside it); without one the run stops before anything
is written. An --out-dir that holds a build made before the fix (its manifest _meta has no
lineage_repair), whose lineage_repair is a value the fix never writes (neither None nor a current
record: BSG.manifest_lineage_ok), or whose manifest exists but cannot be parsed, is refused (BSG.
lineage_outdir_guard, run before the content and domain out-dir guards): use a new --out-dir.

BV-BRC PATRIC annotation only (since 2026-11-13; no option to include RefSeq): every source
genome dict, cached or fetched by the warm step, passes through build_synthetic_genomes.
bvbrc_only (see that module's docstring); the manifest _meta records 'annotation'. Builds made
up to git 3ce12d0 also merged the imported RefSeq CDSs and are reproducible only from git at or
before 3ce12d0.

--pfunc e3 (the DEFAULT, kn for a function-string vote) replaces k/n by E3 for ASVs with >= --pfunc-min-n built source genomes
(1 since 2026-12-17: every selection size; see build_synthetic_genomes.py), except a genome built from ONE source genome,
which has p = 1 on every feature under --e3-n1 off (the default since 2026-12-30; --e3-n1 on prices it by E3 as from
2026-12-17 to 2026-12-30); --pfunc kn keeps k/n everywhere (genome, provenance and taxonomy
files byte-identical to the same code's build without E3; the manifest _meta gains a minimal
'pfunc' key). In every
mode the manifest _meta also gains 'selection_stamp' (sha256/size/mtime_ns of the audit; None
for a --hits --limit run, which writes no audit) and 'source_digests', the record of
OUT/pfunc/source_digests.json ({genome_id: source_digest} of every built source genome, computed
in the workers on the dicts they loaded): what reweight_build_e3.py checks for drift. An e3 run
first checks the E3 clade catalogue (exists and matches the PGFam cache; else it stops before
selection with the rebuild command). Before the merge pool, the parent collects the genomes
E3 needs (neighbours of every n_selected >= min_n ASV from the audit + clade members of every
rep, since the prior is anchored on the first rep that builds), streams their PGFam
sets out of the shared cache once, fetches the missing ones into OUT/pfunc/pgfam_fetched.json,
saves the slim store to OUT/pfunc/pgfam_store.json, and hands the store to the workers through
the pool initializer of a fork-context pool (inherited copy-on-write, read-only; nothing is
re-loaded per worker).

--content vote (the default since 2026-12-20; --content union for the merge; see build_synthetic_genomes.py GENE CONTENT)
with --content-key pgfam: the parent builds the
PGFam store (one pass, shared with E3), then computes each answered ASV's vote up to its carriers
and warms the genome cache for the selected genomes plus each voted family's rank-0 carrier (the
expected donor) BEFORE the pool forks; a worker whose donor walk goes further down loads a cached
carrier or fetches it with an atomic write. The store and the content context reach the workers
through the fork-context pool initializer, as E3's do. Serial and parallel builds are
byte-identical (tests/test_consensus_vote.py).

--content-key role / string (role is the DEFAULT of a vote build since 2026-12-30, priced by
--content-pricing e3 with --pfunc kn; --content-key pgfam --e3-n1 on reproduces the earlier default;
build_synthetic_genomes.py CONTENT KEY, resolve_content_defaults) votes on
function strings instead of PGFam ids: the parent builds ONE function_strings store (records,
read-only) before the pool forks, and because that vote has no donor walk the warm step is the
plain one (the selected genomes). Serial and parallel builds are byte-identical for these keys
too (tests/test_consensus_vote_strings.py). Before a deployment-scale run,
--content-function-dry-run lists the records the store lacks, and --content-function-fetch fetches
them (prepare_function_records.py); without it none is fetched.

    python build_synthetic_genomes_parallel.py \
        --hits    /home/freiburger/Documents/EmilyKin/bvbrc_alignment_hits/asv_top20_alignment_hits.json \
        --out-dir /home/freiburger/Documents/EmilyKin/synthetic_genomes \
        --procs 56 --io-workers 32          # drop nothing for the full 3,950-ASV run
        # --limit 5                          # smoke test on the first 5 ASVs

Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import argparse
import json
import multiprocessing
import os
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed

import build_synthetic_genomes as BSG
import ncbi_taxdump as NT
import select_references as S

# ---- worker globals (set per process in _winit) ----
_CACHE_DIR = None
_PFUNC = None
_CONTENT = None


def _winit(out_dir, cache_dir, pfunc=None, content=None):
    """Per-worker: silence the headless matplotlib taxonomy viz, contain the merger's
    hardcoded relative side-effect dirs under out_dir, and stash the genome cache dir and the
    (read-only) pfunc and content contexts. With the fork context used in e3 / vote mode, they
    are inherited, not pickled."""
    global _CACHE_DIR, _PFUNC, _CONTENT
    _CACHE_DIR = cache_dir
    _PFUNC = pfunc
    _CONTENT = content
    BSG._patch_taxonomy_viz()
    os.chdir(out_dir)
    for d in ("genome_objects", "taxonomies", "provenance", "ASVset_taxonomies"):
        os.makedirs(d, exist_ok=True)


def _wbuild(task):
    """Build one ASV's synthetic genome (runs in a worker, cwd == out_dir). Returns
    (asv, entry, {genome_id: source_digest} of its built source genomes)."""
    asv, rec = task
    dg = {}
    try:
        return asv, BSG.build_for_asv(asv, rec, genome_cache_dir=_CACHE_DIR, builder="fast",
                                      pfunc=_PFUNC, digests=dg, content=_CONTENT), dg
    except Exception as exc:  # never let one ASV kill the pool
        return asv, {"status": "failed", "tier": rec.get("tier"), "error": str(exc)[:300]}, {}


def exact_select(hits, gene_cache, gene_tiebreak=True, provider=None):
    """Authoritative selection with exact gene-set novelty (BV-BRC PGFam provider).

    `provider` (BSG.selection_provider, --selection-key role/string) selects on function-string
    keys from the function-record store instead; None keeps the PGFam provider and this run."""
    provider = provider if provider is not None else S.bvbrc_gene_provider(gene_cache)
    where = (f"gene cache: {gene_cache}" if getattr(provider, "key", None) is None
             else f"{provider.key} keys, record index: {provider.store.index}")
    print(f"[select] exact gene-set novelty over {len(hits)} ASVs "
          f"({where}) | P3 gene-tiebreak={'on' if gene_tiebreak else 'OFF'} ...", flush=True)
    t0 = time.perf_counter()
    # P3: gene-richest-conspecific species-dedup tie-break (fetch-free, from the loaded cache)
    gcf = S.gene_count_from_provider(provider) if gene_tiebreak else None
    audit, summary = S.build_audit(hits, gene_provider=provider, gene_count_fn=gcf)
    print(f"[select] done in {time.perf_counter()-t0:.0f}s | "
          f"abstain={summary['abstained']} mean_handful={summary['mean_handful']} "
          f"tiers={summary['tiers']}", flush=True)
    return audit, summary


def warm_cache(gids, cache_dir, io_workers):
    """Fetch every selected genome's fast source dict once (threaded, resumable)."""
    os.makedirs(cache_dir, exist_ok=True)
    todo = [g for g in gids if not os.path.exists(os.path.join(cache_dir, f"{g}.json"))]
    print(f"[warm] {len(gids)} selected genomes | cached={len(gids)-len(todo)} "
          f"to_fetch={len(todo)} threads={io_workers}", flush=True)
    if not todo:
        return 0, 0
    t0 = time.perf_counter()
    done = err = 0
    with ThreadPoolExecutor(max_workers=io_workers) as ex:
        futs = {ex.submit(BSG.build_genome, g, cache_dir, "fast"): g for g in todo}
        for fut in as_completed(futs):
            try:
                fut.result()
            except Exception:
                err += 1
            done += 1
            if done % 200 == 0 or done == len(todo):
                el = time.perf_counter() - t0
                print(f"[warm] {done}/{len(todo)} ({el:.0f}s, {done/max(el,1):.1f}/s) err={err}",
                      flush=True)
    print(f"[warm] fetched {len(todo)} in {time.perf_counter()-t0:.0f}s (err={err})", flush=True)
    return len(todo), err


def expected_donors(rec, sets):
    """The rank-0 carrier of each family the vote would vote for this ASV (consensus_vote steps
    1-4 on the run's PGFam store), for the parent's cache warm; set() when nothing is usable."""
    CV = BSG._cv()
    kept, _d = CV.keep_filter(CV.vote_neighbours(rec), sets)
    if not kept:
        return set()
    _q, voted = CV.vote(kept, sets)
    return {lst[0] for lst in CV.carriers(kept, sets, voted, topc=1).values() if lst}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--hits", help="asv_top20_alignment_hits.json (SW hits) -> exact selection + build")
    src.add_argument("--selection", help="a prebuilt exact selection audit to build from (skips selection)")
    ap.add_argument("--allow-estimated", action="store_true",
                    help="(with --selection) permit an audit whose _meta.gene_data is 'estimated'")
    ap.add_argument("--out-dir", required=True,
                    help="output directory. One that holds a build made before the NCBI "
                         "merged.dmp fix (its manifest _meta has no lineage_repair), whose "
                         "lineage_repair is a value the fix never writes (neither None nor a "
                         "current record), or whose manifest exists but cannot be parsed, is "
                         "refused: use a new --out-dir; "
                         "so is one built with other content, selection or domain-filter "
                         "settings")
    ap.add_argument("--gene-cache", default="bvbrc_cache/genome_gene_families.json",
                    help="warm PGFam cache from prefetch_gene_families.py (exact novelty)")
    ap.add_argument("--genome-cache-dir", default="bvbrc_cache/kbase_genome_cache")
    ap.add_argument("--selection-out", default=None,
                    help="where to write the exact audit (default: alongside --hits)")
    ap.add_argument("--procs", type=int, default=max(1, (os.cpu_count() or 8) - 4),
                    help="merge worker processes")
    ap.add_argument("--io-workers", type=int, default=32, help="cache-warm threads")
    ap.add_argument("--no-gene-tiebreak", action="store_true",
                    help="disable the P3 gene-richest-conspecific species-dedup tie-break "
                         "(reproduces the pre-P3 'old' selection for comparison)")
    ap.add_argument("--limit", type=int, default=0, help="first N ASVs (smoke test)")
    BSG.add_pfunc_args(ap, default=None)
    BSG.add_content_args(ap)
    BSG.add_selection_args(ap)
    args = BSG.resolve_content_defaults(ap.parse_args())

    out_dir = os.path.abspath(args.out_dir)
    cache_dir = os.path.abspath(args.genome_cache_dir)
    gene_cache = os.path.abspath(args.gene_cache)
    # E3 (the default) needs a current clade catalogue: fail now, not after selection/warm
    preflight = BSG.pfunc_preflight(args.pfunc, args.pfunc_catalogue, args.pfunc_pgfam_cache,
                                    allow_stale=args.pfunc_allow_stale_catalogue)
    # no build from before the merged.dmp fix in out_dir: checked FIRST, because such a folder
    # cannot be continued under any settings (the content and domain guards below would
    # otherwise advise passing the settings it was built with)
    BSG.lineage_outdir_guard(out_dir)
    BSG.content_outdir_guard(out_dir, args.content, key=args.content_key,
                             sources=BSG.CONTENT_SOURCE_SETS[args.content_sources],
                             pricing=args.content_pricing, selection_key=args.selection_key,
                             rasttk_steps=BSG.content_rasttk_steps(args),
                             near_empty=BSG.content_near_empty(args), pfunc=args.pfunc,
                             e3_n1=args.e3_n1)
    dom = S.domain_filter_from_args(args)        # None without --domain-filter species
    if not args.selection:                       # (a --selection audit's mode is checked once read)
        BSG.domain_outdir_guard(out_dir, args.domain_filter)
    prep = BSG.function_record_prep(args)        # None without --content-function-fetch / -dry-run
    content_pre = BSG.content_preflight(args.content, args.pfunc_pgfam_cache, builder="fast",
                                        key=args.content_key, pfunc_mode=args.pfunc,
                                        function_dirs=args.content_function_dir,
                                        function_index=args.content_function_index,
                                        sources=BSG.CONTENT_SOURCE_SETS[args.content_sources],
                                        pricing=args.content_pricing,
                                        catalogue=args.content_catalogue,
                                        rasttk_steps=BSG.content_rasttk_steps(args),
                                        near_empty=BSG.content_near_empty(args))
    # the hit records, read (lineage-repaired, then domain-filtered) ONCE: the dry run, the
    # tied-genome records and the selection all read these; the repair's report goes into the
    # audit's and the manifest's _meta.lineage_repair
    hits, lineage_report = BSG.selection_hits(args, dom) if args.hits else (None, None)
    if args.content_function_dry_run is not None:
        return BSG.function_records_dry_run(args, prep, gene_cache=gene_cache,
                                            gene_tiebreak=not args.no_gene_tiebreak, hits=hits)
    # the selection's gene key: None for the shipped PGFam provider (--selection-key pgfam)
    sel_provider = BSG.selection_provider(
        args.selection_key, function_dirs=args.content_function_dir,
        function_index=args.content_function_index, hypothetical=args.selection_hypothetical,
        strict=not args.selection_no_strict,
        accept=BSG.CONTENT_SOURCE_SETS[args.content_sources])
    if args.selection:
        # ---- 1'. a prebuilt audit (no selection run) ----
        selection_out = os.path.abspath(args.selection)
        sel_stamp = BSG.file_stamp(selection_out)      # the audit as read
        audit = BSG._load(selection_out)
        sel_meta = audit.pop("_meta", {}) or {}
        gene_data = sel_meta.get("gene_data", "unknown")
        if gene_data == "estimated" and not args.allow_estimated:
            raise SystemExit("[build] refusing to build from an ESTIMATED selection audit "
                             "(pass --hits for the exact pipeline, or --allow-estimated)")
        BSG.check_selection_gene_data(gene_data, args.selection_key, *BSG.selection_overlay(args))
        BSG.check_audit_domain_filter(sel_meta, audit, source=selection_out)
        # an audit selected from hit lineages made without merged.dmp is refused (whole audit,
        # before --limit); the verdict (the audit's current repair record, or None) goes into
        # the manifest, with a non-current audit record kept beside it (BSG.lineage_stamp)
        lineage_report = BSG.audit_lineage_check(sel_meta, audit, source=selection_out)
        BSG.domain_outdir_guard(out_dir, S.domain_filter_mode(sel_meta))
        if args.limit:
            audit = {a: audit[a] for a in list(audit)[:args.limit]}
        print(f"[select] prebuilt audit {selection_out} (gene_data={gene_data}, "
              f"{len(audit)} ASVs)", flush=True)
    else:
        selection_out = os.path.abspath(args.selection_out) if args.selection_out else (
            os.path.join(os.path.dirname(os.path.abspath(args.hits)), "asv_reference_selection.json"))
        gene_data = BSG.selection_gene_data(args.selection_key, args.selection_hypothetical,
                                            *BSG.selection_overlay(args))
        BSG.check_provider_overlay(sel_provider, args)
        sel_stamp = None      # set once the audit is written (a --limit run writes none)

    # ---- 1. exact selection ----
    if prep is not None and not args.selection and not args.no_gene_tiebreak:
        prep.before_selection(hits)              # the tied genomes' records (their gene counts)
    if not args.selection and dom is not None and sel_provider is None:
        # The PGFam cache this builder reads was warmed by prefetch_gene_families.py on the
        # UNFILTERED hits; the filter can make other genomes tie (the next hits, once a
        # contaminant at rank 1 is gone), and the P3 tie-break reads counts from the cache
        # without fetching. Cover the filtered candidates first, as the serial builder's
        # exact_selection does, so the two builders select alike. Only the missing ones are fetched.
        import prefetch_gene_families as PF
        PF.populate_cache(hits, gene_cache, workers=args.io_workers)
    if not args.selection:
        audit, summary = exact_select(hits, gene_cache, gene_tiebreak=not args.no_gene_tiebreak,
                                      provider=sel_provider)
    if not args.selection and not args.limit:  # only persist the authoritative full audit; preserve any estimated one
        if os.path.exists(selection_out):
            try:
                old = json.load(open(selection_out))
                if (old.get("_meta", {}) or {}).get("gene_data") == "estimated":
                    bak = selection_out.replace(".json", ".estimated.json")
                    shutil.move(selection_out, bak)
                    print(f"[select] backed up prior estimated audit -> {bak}", flush=True)
            except Exception:
                pass
        sel_file_meta = {"gene_data": gene_data,
                         "generated_from": os.path.abspath(args.hits),
                         "summary": summary}
        if sel_provider is not None:
            sel_file_meta["gene_provider"] = {**sel_provider.report(),
                                              "dirs": sel_provider.store.dirs,
                                              "index": sel_provider.store.index}
        sel_file_meta["lineage_repair"] = lineage_report
        if dom is not None:
            sel_file_meta["domain_filter"] = dom.report()
        with open(selection_out, "w") as f:
            json.dump({"_meta": sel_file_meta, **audit}, f, indent=1)
        sel_stamp = BSG.file_stamp(selection_out)      # the audit as written
        print(f"[select] wrote exact audit -> {selection_out}", flush=True)

    gids = sorted({str(s["genome_id"]) for r in audit.values() for s in r["selected"]})
    tasks = [(a, audit[a]) for a in audit if audit[a]["n_selected"] > 0]
    abstains = {a: {"status": "abstain", "tier": audit[a]["tier"], "flags": audit[a]["flags"],
                    "midas_taxonomy": audit[a].get("midas_taxonomy")}
                for a in audit if audit[a]["n_selected"] == 0}
    if prep is not None:                         # the selected, voting and clade genomes' records
        prep.after_selection(dict(tasks))
    code_files = BSG.PFUNC_PROVENANCE_FILES + [os.path.abspath(__file__)]
    if content_pre is None or args.content_key != BSG.CONTENT_KEY_DEFAULT:
        # ---- 2. warm the genome cache for every selected genome (threaded) ----
        # (a function-string vote has no donor walk, so the reps are all it reads: warm now)
        warm_cache(gids, cache_dir, args.io_workers)
    os.makedirs(out_dir, exist_ok=True)
    for d in ("genome_objects", "taxonomies", "provenance", "ASVset_taxonomies"):
        os.makedirs(os.path.join(out_dir, d), exist_ok=True)
    # ---- 3a. --pfunc e3: one PGFam store for the whole run, built before the pool forks
    #          (--content vote: the vote's genomes join the same single store pass) ----
    # --content-pricing e3 needs the clade members too, which takes the catalogue: prepare_content
    # loads it once and collects them itself, so the single ensure() pass still happens pre-fork
    content_need = (BSG.content_required_genomes(dict(tasks), key=args.content_key)
                    if content_pre is not None and args.content_pricing == "q" else None)
    pfunc, pfunc_meta = BSG.prepare_pfunc(
        dict(tasks), out_dir, mode=args.pfunc, min_n=args.pfunc_min_n, dedup=args.pfunc_dedup,
        pgfam_cache=os.path.abspath(args.pfunc_pgfam_cache),
        catalogue=os.path.abspath(args.pfunc_catalogue), fetch=not args.pfunc_no_fetch,
        fetch_workers=args.pfunc_fetch_workers,
        allow_stale=args.pfunc_allow_stale_catalogue, preflight=preflight,
        code_files=code_files,
        # a function-string vote looks up no PGFam set, so E3's store stays E3's
        extra_genomes=content_need if args.content_key == BSG.CONTENT_KEY_DEFAULT else None,
        e3_n1=args.e3_n1)
    content, content_meta = BSG.prepare_content(
        dict(tasks), out_dir, mode=args.content, pfunc=pfunc,
        pgfam_cache=os.path.abspath(args.pfunc_pgfam_cache), fetch=not args.pfunc_no_fetch,
        fetch_donors=not args.content_no_fetch, fetch_workers=args.pfunc_fetch_workers,
        need=content_need, code_files=code_files, key=args.content_key,
        function_dirs=args.content_function_dir, function_index=args.content_function_index,
        sources=BSG.CONTENT_SOURCE_SETS[args.content_sources], pricing=args.content_pricing,
        content_catalogue=(prep and prep.catalogue) or args.content_catalogue,
        records_fetched=prep is not None, rasttk_steps=BSG.content_rasttk_steps(args),
        near_empty=BSG.content_near_empty(args), e3_n1=args.e3_n1)
    # Nothing reads the NCBI taxdump past this point, in the parent or in a worker. E3 and the
    # function-namespace pricing released it when they were prepared; this also covers a
    # --pfunc kn run whose lineage repair loaded it (a hit under a retired taxon id): the pool
    # below forks without ncbi_taxdump.load_taxdb's cache holding it (a --domain-filter species
    # run's TaxdumpDomains keeps its own reference).
    NT.release_taxdb()
    if content.vote and content.key == BSG.CONTENT_KEY_DEFAULT:
        # ---- 2'. --content vote: store -> vote/donors -> warm (reps + expected donors) ----
        # the expected donor of a voted family is its rank-0 carrier (the benchmark fetched only
        # those, and every benchmark donor was rank 0); a worker that walks further down loads a
        # cached carrier or fetches it with an atomic write (consensus_vote.atomic_cache_loader)
        donors0 = set()
        for _a, rec in tasks:
            donors0 |= expected_donors(rec, content.store)
        print(f"[content] warm: {len(gids)} selected genomes + {len(donors0 - set(gids))} "
              f"expected donors (rank-0 carriers)", flush=True)
        warm_cache(sorted(set(gids) | (donors0 if not args.content_no_fetch else set())),
                   cache_dir, args.io_workers)
    print(f"[build] {len(tasks)} ASVs to build | {len(abstains)} abstain | "
          f"procs={args.procs} | pfunc={args.pfunc} | e3-n1={args.e3_n1} | content={args.content}"
          + (f" | content-key={args.content_key} | content-pricing={args.content_pricing}"
             if args.content == "vote" else "")
          + (f" | content-sources={args.content_sources}" if args.content_sources != "bvbrc" else "")
          + f" | selection-key={args.selection_key}"
          + f" | out={out_dir}", flush=True)

    manifest, built, failed = {}, 0, 0
    run_digests, dig_conflicts = {}, set()
    t0 = time.perf_counter()
    pool_kw = {}
    if pfunc.e3 or content.vote:
        # fork: the workers inherit the (read-only) PGFam store and catalogue instead of
        # unpickling a copy each
        pool_kw["mp_context"] = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(max_workers=args.procs, initializer=_winit,
                             initargs=(out_dir, cache_dir, pfunc if pfunc.e3 else None,
                                       content if content.vote else None),
                             **pool_kw) as ex:
        for i, (asv, entry, dg) in enumerate(ex.map(_wbuild, tasks, chunksize=4), 1):
            manifest[asv] = entry
            built += entry["status"] == "built"
            failed += entry["status"] == "failed"
            if entry["status"] == "built":
                BSG.merge_source_digests(run_digests, dg, dig_conflicts)
            if i % 100 == 0 or i == len(tasks):
                print(f"[build] {i}/{len(tasks)} built={built} failed={failed} "
                      f"({time.perf_counter()-t0:.0f}s, {i/max(time.perf_counter()-t0,1):.1f}/s)",
                      flush=True)

    manifest.update(abstains)
    if pfunc.e3:
        pfunc_meta.update(BSG.pfunc_counts(manifest.values()))
    dig_meta = BSG.write_source_digests(out_dir, run_digests, dig_conflicts)
    man_path = os.path.join(out_dir, "synthetic_genome_manifest.json")
    man_meta = {"selection": (selection_out if (args.selection or not args.limit)
                              else "(limit run)"),
                "selection_stamp": sel_stamp,
                "gene_data": gene_data, "annotation": content.annotation_stamp,
                "builder": "fast",
                "n_asvs": len(audit), "built": built,
                "abstain": len(abstains), "failed": failed,
                "source_digests": dig_meta, "pfunc": pfunc_meta}
    BSG.selection_stamp(man_meta, args.selection_key, sel_provider)
    BSG.domain_stamp(man_meta, sel_meta.get("domain_filter") if args.selection
                     else (dom.report() if dom is not None else None))
    # this run's repair (--hits), or the verdict on the prebuilt audit with its own record kept
    # when that is not current (--selection)
    BSG.lineage_stamp(man_meta, lineage_report, audit_meta=sel_meta if args.selection else None)
    BSG.content_stamp(man_meta, content, content_meta, manifest.values())
    if prep is not None:
        man_meta["function_records"] = prep.report()
    with open(man_path, "w") as f:
        json.dump({"_meta": man_meta, **manifest}, f, indent=1)
    dt = time.perf_counter() - t0
    print(f"[build] DONE: built={built} abstain={len(abstains)} failed={failed} in {dt:.0f}s "
          f"-> {man_path}", flush=True)


if __name__ == "__main__":
    sys.exit(main())
