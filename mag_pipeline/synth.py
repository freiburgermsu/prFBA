"""mag_pipeline.synth: step 1, MAG -> synthetic probabilistic genome (DESIGN.md section 3).

For the MAGs of one iteration:
  1. skani search against GTDB r226 (mag_skani_hits search, top 100, --min-af 0) into a FRESH
     iter<k>/skani directory (never --resume: a stale raw TSV would be reused silently), in
     calls of at most SKANI_MAX_QUERIES (50) MAGs: above 50 query files skani 0.3.2 builds its
     full marker index, which also changes hits (DESIGN 6). Each record's hits are kept in the
     canonical order (canonical_record): skani lists exact-ANI ties in a run-dependent order;
  2. translate every hit to a BV-BRC genome id (refs.translate_hits);
  3. select references with the genome-scale ANI_KNOBS (select_references.select_representatives,
     exact-tie union; the 16S DEFAULT_KNOBS are never used for MAGs);
  4. build each selected MAG's synthetic genome with build_synthetic_genomes.build_for_asv
     (fast builder, BV-BRC PATRIC annotation only) into iter<k>/synth;
  5. fetch the selected references' DNA into the reference store (the stand-in for the
     synthetic genome in every alignment step).

Feature probabilities are k/n over the selected references (pfunc=None). With one reference
per MAG (exact ANI ties essentially never occur against GTDB species representatives) every
probability is 1.0; E3 is not used because its gates and decay are 16S constants and it needs
n >= 2 (DESIGN.md section 3.4). The --knob option overrides ANI_KNOBS entries (for example
select_all_window) to widen the selection; it is off by default and recorded in the outputs.

MAGs not re-searched in iteration k (unchanged since k-1) are carried forward: their hit,
selection and manifest records are copied from iteration k-1 with carried_from set.
"""
from __future__ import annotations

import contextlib
import os
import shutil

from . import common as C
from . import refs as R
from . import runs as RU

import mag_skani_hits as MSH            # noqa: E402
import select_references as S           # noqa: E402

PFUNC_NOTE = ("k/n over the selected references; E3 not applied to MAGs (16S-calibrated "
              "gates and decay; needs n >= 2). With n = 1 every feature probability is 1.0.")


# MAG-only knob (not a select_references knob): a hit may anchor the MAG only if it explains
# at least this share of the best-explaining hit's AF_query (DESIGN.md section 3, item 3a).
MAG_KNOBS = {"anchor_af_rel": 0.5}


def knobs_with(overrides=None):
    k = {**MSH.ANI_KNOBS, **MAG_KNOBS}
    for key, val in (overrides or {}).items():
        if key not in k and key not in S.DEFAULT_KNOBS:
            raise KeyError(f"unknown selection knob {key!r}")
        k[key] = val
    return k


def majority_filter(rec, rel, floor_identity):
    """Keep only hits that explain a comparable share of the MAG: AF_query >= max(15,
    rel * the largest AF_query among hits at or above the family floor). Without it the
    selector's highest-ANI rule can anchor a contaminated MAG on its minority organism (pilot
    R2A_B_H2O: maxbin2.Bin.054_sub chose a 98.0% ANI reference covering 23% of the MAG over a
    97.4% one covering 68%). Dropped hits stay in hits_mapped.json (the audit's competitor
    candidates). Returns (filtered record, info)."""
    top = rec.get("top20") or []
    cand = [h for h in top if h["identity"] >= floor_identity]
    if not cand or not rel or rel <= 0:
        return rec, {"anchor_af_threshold": None, "n_minority_hits": 0, "minority_best": None,
                     "minority_anchor_avoided": False}
    amax = max(h["af_query"] for h in cand)
    thr = max(R.AF_SELECT_MIN, rel * amax)
    keep = [dict(h) for h in top if h["af_query"] >= thr]
    drop = [h for h in top if h["af_query"] < thr and h["identity"] >= floor_identity
            and h["af_query"] >= R.AF_SELECT_MIN]
    for i, h in enumerate(keep, 1):
        h["rank"] = i
    out = dict(rec, top20=keep, best_identity=R._best_identity(keep))
    mb = max(drop, key=lambda h: h["identity"]) if drop else None
    avoided = bool(mb and (out["best_identity"] is None or mb["identity"] > out["best_identity"]))
    info = {"anchor_af_threshold": round(thr, 3), "n_minority_hits": len(drop),
            "minority_best": ({"genome_id": mb["genome_id"], "identity": mb["identity"],
                               "af_query": mb["af_query"], "organism": mb.get("organism")}
                              if mb else None),
            "minority_anchor_avoided": avoided}
    return out, info


def parse_knob(text):
    """'name=value' -> (name, value) with value parsed as bool/int/float/str."""
    key, sep, raw = text.partition("=")
    if not sep:
        raise ValueError(f"--knob expects name=value, got {text!r}")
    low = raw.strip().lower()
    if low in ("true", "false"):
        return key.strip(), low == "true"
    for cast in (int, float):
        with contextlib.suppress(ValueError):
            return key.strip(), cast(raw)
    return key.strip(), raw


# ------------------------------------------------------------------------- search
SKANI_MAX_QUERIES = 50      # skani 0.3.2 builds its full marker index above 50 query files
                            # (~38 GB RSS), and the index reports different very-low-AF hits
                            # than the no-index mode (DESIGN 6, 2026-12-03): every call stays
                            # at or below this many MAGs
SKANI_FULL_INDEX_MARK = "Full index option detected"     # skani's log line in that mode
CANONICAL_HIT_ORDER = "(-ani, -af_query, -af_ref, genome_id)"


def _hit_key(h):
    """Sort key of a hit in the canonical order (CANONICAL_HIT_ORDER)."""
    return (-float(h.get("ani") or 0.0), -float(h.get("af_query") or 0.0),
            -float(h.get("af_ref") or 0.0), str(h.get("genome_id")))


def canonical_record(rec):
    """A mag_skani_hits record with its hits in the canonical order (-ANI, -AF_query, -AF_ref,
    genome id) and ranks renumbered from 1. skani lists hits of exactly equal ANI in an order
    that can differ between runs. Selection takes the exact-ANI-tie union, so that order does
    not decide which references are selected; the canonical order makes records comparable
    byte for byte and fixes the choices that do depend on it: the record's best hit (below) and
    contig_audit.build_panel's pick among equal-identity hit-list competitors of one genus.
    mag_skani_hits sorts hits by ANI alone, so only the order within exact-ANI ties changes.
    The record-level best hit (mag_skani_hits.best_hit: the highest-ANI hit with af_pass, else
    the highest-ANI hit) is re-derived in the same order, so it names the first such hit; its
    ANI, AF pass and best_identity stay as they were. A record without hits is returned
    unchanged. The input is not mutated."""
    top = (rec or {}).get("top20") or []
    if not top:
        return rec
    hits = [dict(h, rank=i) for i, h in enumerate(sorted(top, key=_hit_key), 1)]
    out = dict(rec, top20=hits)
    if "best_ref" in rec:
        good = [h for h in hits if h.get("af_pass")]
        b = (good or hits)[0]
        out.update(best_ref=b.get("genome_id"), best_ani=b.get("ani"),
                   best_align_score=b.get("ani"), best_af_query=b.get("af_query"),
                   best_af_ref=b.get("af_ref"), af_pass=bool(good),
                   best_identity=(round(b["ani"] / 100.0, 4) if good else None))
    return out


def _assert_no_full_index(skani_dir):
    """Fail if a skani log in skani_dir says it built its full marker index."""
    for f in sorted(os.listdir(skani_dir)):
        p = os.path.join(skani_dir, f)
        if not (f.endswith(".log") and os.path.isfile(p)):
            continue
        with open(p, errors="replace") as fh:
            if any(SKANI_FULL_INDEX_MARK in line for line in fh):
                raise RuntimeError(f"{p}: skani built its full marker index (more than "
                                   f"{SKANI_MAX_QUERIES} query files?); its hits differ from "
                                   f"the no-index mode")


def _skani_call(fastas, outdir, *, topk, threads, db, db_name):
    """One mag_skani_hits search of `fastas` into outdir (query links in outdir/query)."""
    qdir = os.path.join(outdir, "query")
    os.makedirs(qdir, exist_ok=True)
    for f in fastas:
        os.symlink(os.path.abspath(f), os.path.join(qdir, os.path.basename(f)))
    cmd = [C.PYTHON, os.path.join(C.PRFBA, "mag_skani_hits.py"), "--skani", C.SKANI, "search",
           "--mags", qdir, "--db", db, "--db-name", db_name, "--db-kind", "gtdb",
           "--outdir", outdir, "--topk", str(topk), "--min-af-search", "0",
           "--threads", str(threads)]
    for t in C.GTDB_TAXONOMY:
        cmd += ["--taxonomy", t]
    C.run(cmd, log_path=os.path.join(outdir, "search.log"))
    _assert_no_full_index(outdir)
    return C.read_json(os.path.join(outdir, f"mag_top{topk}_skani_hits.{db_name}.json"))


def skani_search(bins, outdir, mags=None, *, topk=100, threads=16, db=C.GTDB_SKANI_DB,
                 db_name=C.GTDB_DB_NAME, chunk=SKANI_MAX_QUERIES):
    """mag_skani_hits search of the given MAGs (default: every FASTA in `bins`) into outdir,
    which must be new or empty, in calls of at most `chunk` (<= SKANI_MAX_QUERIES) MAGs, so
    skani never builds its full marker index (a call whose log says it did fails). Up to
    `chunk` MAGs run as one call in outdir itself (outdir/query, search.log and
    mag_skani_hits' outputs, as before); more run as calls in outdir/c<NNN>/ (MAGs in sorted
    order). Either way the hits JSON outdir/mag_top<topk>_skani_hits.<db_name>.json holds every
    MAG's record in the canonical hit order (canonical_record), and outdir/skani_calls.json
    lists the calls. MAGs missing from `bins` are refused before anything is created. Returns
    ({mag: hit record}, path of that hits JSON)."""
    if not 1 <= chunk <= SKANI_MAX_QUERIES:
        raise ValueError(f"chunk {chunk} outside 1..{SKANI_MAX_QUERIES}")
    if os.path.isdir(outdir) and os.listdir(outdir):
        raise FileExistsError(f"skani outdir {outdir} is not empty (each search gets a fresh "
                              f"directory; delete it to redo the search)")
    C.check_writable(outdir)
    wanted = set(mags) if mags is not None else None
    fastas = sorted((f for f in C.list_fastas(bins)
                     if wanted is None or C.fasta_stem(f) in wanted), key=C.fasta_stem)
    if wanted is not None and len(fastas) != len(wanted):
        raise FileNotFoundError(f"MAGs not found in {bins}: "
                                f"{sorted(wanted - set(map(C.fasta_stem, fastas)))}")
    os.makedirs(outdir, exist_ok=True)
    parts = [fastas[i:i + chunk] for i in range(0, len(fastas), chunk)] or [[]]
    calls, raw = [], {}
    for i, part in enumerate(parts):
        d = outdir if len(parts) == 1 else os.path.join(outdir, f"c{i:03d}")
        got = _skani_call(part, d, topk=topk, threads=threads, db=db, db_name=db_name)
        dup = set(got) & set(raw)
        if dup:
            raise RuntimeError(f"skani call {d} returned MAGs of another call: {sorted(dup)[:5]}")
        raw.update(got)
        calls.append({"dir": d, "n_queries": len(part),
                      "mags": [C.fasta_stem(f) for f in part]})
    raw = {m: canonical_record(raw[m]) for m in sorted(raw)}
    hits_json = os.path.join(outdir, f"mag_top{topk}_skani_hits.{db_name}.json")
    C.write_json(hits_json, raw)
    C.write_json(os.path.join(outdir, "skani_calls.json"),
                 {"n_queries": len(fastas), "chunk": chunk, "calls": calls,
                  "hit_order": CANONICAL_HIT_ORDER, "created": C.now_ct()})
    return raw, hits_json


# ---------------------------------------------------------------------- selection
def select(mapped, knobs):
    """{mag: translated hit record} -> {mag: select_representatives record}; the record
    gains translation_flags and n_unmapped_hits."""
    out = {}
    for mag, rec in mapped.items():
        rec2, info = majority_filter(rec, knobs.get("anchor_af_rel"), knobs["family_floor"])
        r = S.select_representatives(rec2, knobs=knobs)
        r.update(info)
        r["translation_flags"] = rec.get("translation_flags", [])
        r["n_unmapped_hits"] = len(rec.get("unmapped_hits", []))
        r["best_identity_search"] = rec.get("best_identity_search")
        out[mag] = r
    return out


def own_refs(sel_rec):
    return [str(s["genome_id"]) for s in (sel_rec or {}).get("selected", [])]


# -------------------------------------------------------------------------- build
@contextlib.contextmanager
def _cwd(path):
    old = os.getcwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(old)


def _ensure_cached(gids):
    """{gid: error} of the references refs.ensure_genome could not place in the genome cache,
    each failure retried once (a BV-BRC hiccup); every other gid has its cache file."""
    def errors(got, asked):
        out = {}
        for g in asked:
            r = got.get(g) or {"error": "refs.ensure_genomes returned no result"}
            if "error" in r:
                out[g] = r["error"]
            elif not os.path.exists(R.genome_path(g)):    # build_genome would fetch it
                out[g] = f"FileNotFoundError: {R.genome_path(g)} absent after refs.ensure_genome"
        return out
    bad = errors(R.ensure_genomes(gids), gids)
    if bad:
        C.log(f"genome cache: retrying {sorted(bad)} once", "step1")
        bad = errors(R.ensure_genomes(sorted(bad)), sorted(bad))
        for g in sorted(bad):
            C.log(f"genome {g}: not in the cache after one retry ({bad[g]}); built without it",
                  "step1")
    return bad


def build(selection, synth_dir, mags, *, gene_seqs_store="default"):
    """Build the synthetic genomes of `mags` (those with a selection) into synth_dir.
    Every source genome is one refs.ensure_genome placed in the genome cache (atomically, or
    as a link to the shared cache): build_for_asv is never handed a reference without its
    cache file, since its build_genome would fetch it and write the cache non-atomically. A
    reference still missing after one retry is recorded as build_for_asv records a reference
    it cannot build (the entry's 'failed' list; with no reference left, its 'failed' entry)
    and in 'fetch_errors'. Returns ({mag: manifest entry}, {gid: source digest}, conflicting
    gids).

    Gene DNA (since 2026-12-10): with a gene_seqs store (default common.GENE_SEQS_STORE; None
    or "" turns it off) every source missing from the store is fetched first (gene_seqs.ensure),
    and each genome is built under gene_seqs.patch, so its features carry their source genes'
    DNA and protein. Functions, aliases and k/n are unchanged (analysis/gene_dna checks). The
    entry's gene_dna field records the store, per-source counts, sources the store still
    lacks, and the built object's coverage."""
    import build_synthetic_genomes as BSG
    from . import gene_seqs as G
    store = C.GENE_SEQS_STORE if gene_seqs_store == "default" else gene_seqs_store
    for d in ("genome_objects", "taxonomies", "provenance"):
        os.makedirs(os.path.join(synth_dir, d), exist_ok=True)
    C.check_writable(os.path.join(synth_dir, "manifest.json"))
    need = sorted({g for m in mags for g in own_refs(selection[m])})
    failed = _ensure_cached(need)
    dna_errors = G.ensure(store, [g for g in need if g not in failed]) if store else {}
    entries, digests, conflicts = {}, {}, set()
    with _cwd(synth_dir):
        BSG._patch_taxonomy_viz()
        for m in sorted(mags):
            rec = selection[m]
            if not rec["n_selected"]:
                entries[m] = {"status": "abstained", "tier": rec["tier"], "flags": rec["flags"]}
                continue
            gids = own_refs(rec)
            keep = [s for s in rec["selected"] if str(s["genome_id"]) not in failed]
            dig, src_dna = {}, {}
            if keep:        # a copy: the selection record (selection.json) keeps every ref
                with (G.patch(store, src_dna) if store else contextlib.nullcontext()):
                    e = BSG.build_for_asv(m, dict(rec, selected=keep),
                                          genome_cache_dir=C.GENOME_CACHE, builder="fast",
                                          pfunc=None, digests=dig)
            else:           # build_for_asv's entry when no source genome could be built
                e = {"status": "failed", "tier": rec["tier"], "selected": gids, "failed": [],
                     "reason": "no source genome could be built"}
            BSG.merge_source_digests(digests, dig, conflicts)
            if e.get("status") == "built":
                e["genome_path"] = os.path.join(synth_dir, e["genome_file"])
                e["provenance_path"] = os.path.join(synth_dir, e["provenance_file"])
                e["genome_object_path"] = os.path.join(synth_dir, "genome_objects", f"{m}.json")
                if store:
                    e["gene_dna"] = dict(G.entry_summary(store, src_dna, e["genome_object_path"]),
                                         fetch_errors={g: dna_errors[g][:200] for g in gids
                                                       if g in dna_errors})
            elif "selected" in e:
                e["selected"] = gids
            lost = [{"genome_id": g, "error": failed[g][:200]} for g in gids if g in failed]
            e["failed"] = sorted(lost + list(e.get("failed") or []),
                                 key=lambda f: gids.index(str(f["genome_id"])))
            e["fetch_errors"] = {g: failed[g] for g in gids if g in failed}
            entries[m] = e
            C.log(f"{m}: {e['status']} tier={e.get('tier')} n={e.get('n_genomes')} "
                  f"features={e.get('n_features')}", "step1")
    return entries, digests, conflicts


# -------------------------------------------------------------------------- step 1
def run_step1(run_dir, k, *, mags=None, topk=100, threads=16, knobs=None, fetch_dna=True):
    """Step 1 for iteration k of a run. mags=None searches every MAG in iter<k>/bins; otherwise
    only `mags` are searched and built and the others are carried from iteration k-1.
    Writes iter<k>/{skani/, hits_mapped.json, selection.json, synth/, step1.json}."""
    it = RU.iter_dir(run_dir, k)
    bins = RU.bins_dir(run_dir, k)
    all_mags = RU.list_mags(bins)
    search = sorted(all_mags if mags is None else set(mags))
    carried = sorted(set(all_mags) - set(search))
    unknown = set(search) - set(all_mags)
    if unknown:
        raise KeyError(f"MAGs not in {bins}: {sorted(unknown)}")
    kn = knobs_with(knobs)
    prev = RU.iter_dir(run_dir, k - 1) if carried else None
    if carried and (k == 0 or not os.path.isfile(os.path.join(prev, "selection.json"))):
        raise FileNotFoundError(f"cannot carry {len(carried)} MAGs: no iteration {k - 1}")

    mapped, tstats, hits_json = {}, {}, None
    if search:
        raw, hits_json = skani_search(bins, os.path.join(it, "skani"), search, topk=topk,
                                      threads=threads)
        missing = set(search) - set(raw)
        if missing:
            raise RuntimeError(f"skani returned no record for {sorted(missing)}")
        mapped, tstats = R.translate_hits(raw)
    sel = select(mapped, kn)
    manifest = {}
    synth_dir = os.path.join(it, "synth")
    if search:
        entries, digests, conflicts = build(sel, synth_dir, search)
        manifest.update(entries)
    else:
        digests, conflicts = {}, set()
    if carried:
        p_mapped = C.read_json(os.path.join(prev, "hits_mapped.json"))
        p_sel = C.read_json(os.path.join(prev, "selection.json"))
        p_man = C.read_json(os.path.join(prev, "synth", "manifest.json"))
        for m in carried:
            mapped[m] = p_mapped[m]
            sel[m] = dict(p_sel[m], carried_from=p_sel[m].get("carried_from", f"iter{k - 1}"))
            manifest[m] = dict(p_man[m], carried_from=p_man[m].get("carried_from",
                                                                   f"iter{k - 1}"))
    refs_dna = {}
    if fetch_dna:
        refs_dna = R.ensure_ref_contigs({g for m in all_mags for g in own_refs(sel[m])})
    for m in all_mags:
        if manifest.get(m, {}).get("status") == "built":
            manifest[m]["own_refs"] = own_refs(sel[m])
            manifest[m]["ref_contigs"] = {g: refs_dna.get(g) for g in own_refs(sel[m])}

    import build_synthetic_genomes as BSG
    code = C.code_provenance()
    meta = {
        "stage": "mag_pipeline step 1", "iteration": k, "created": C.now_ct(),
        "builder": "fast", "annotation": BSG.ANNOTATION_STAMP,
        "pfunc": {"mode": "kn", "note": PFUNC_NOTE},
        "knobs": kn, "knob_overrides": knobs or {},
        "db": {"name": C.GTDB_DB_NAME, "path": C.GTDB_SKANI_DB, "topk": topk},
        "searched": search, "carried": carried,
        "source_digests": (BSG.write_source_digests(synth_dir, digests, conflicts)
                           if search else None),
        "code": code,
    }
    os.makedirs(synth_dir, exist_ok=True)
    C.write_json(os.path.join(synth_dir, "manifest.json"), {"_meta": meta, **manifest})
    C.write_json(os.path.join(it, "hits_mapped.json"), mapped)
    C.write_json(os.path.join(it, "selection.json"), sel)
    tiers = {}
    for m in all_mags:
        tiers[sel[m]["tier"]] = tiers.get(sel[m]["tier"], 0) + 1
    summary = {
        "iteration": k, "n_mags": len(all_mags), "searched": len(search),
        "carried": len(carried), "tiers": tiers,
        "built": sorted(m for m in all_mags if manifest[m].get("status") == "built"),
        "abstained": sorted(m for m in all_mags if manifest[m].get("status") == "abstained"),
        "failed": sorted(m for m in all_mags
                         if manifest[m].get("status") not in ("built", "abstained")),
        "translation": tstats,
        "hits_stamp": C.file_stamp(hits_json) if hits_json else None,
        "ref_dna_missing": sorted(g for g, p in refs_dna.items() if not p),
        "created": C.now_ct(),
        # DESIGN 2 provenance: the input files this iteration read. The bin FASTAs it searched
        # (carried MAGs were not read; their stamps are in the step1.json of the iteration that
        # searched them) and, when it searched any, the GTDB -> BV-BRC accession map
        # (refs.translate_hits) and the GTDB taxonomy files (the skani search), ~13 MB. The
        # GB-scale skani database is not hashed: the manifest's _meta.db names it.
        "input_stamps": {
            "bins": {m: C.file_stamp(os.path.join(bins, f"{m}.fa")) for m in search},
            "acc_map": C.file_stamp(C.ACC_MAP) if search else None,
            "gtdb_taxonomy": [C.file_stamp(t) for t in C.GTDB_TAXONOMY] if search else None,
        },
        "code": code,
    }
    C.write_json(os.path.join(it, "step1.json"), summary)
    C.log(f"iter{k}: {len(summary['built'])} built, {len(summary['abstained'])} abstained, "
          f"{len(summary['failed'])} failed; tiers {tiers}", "step1")
    return summary


# ----------------------------------------------------------------------------- CLI
def add_cli(sub):
    p = sub.add_parser("init", help="create a run directory and stage a sample's bins")
    p.add_argument("--run-dir", required=True)
    p.add_argument("--salterns-sample", help="use the local salterns rollout paths for SAMPLE")
    p.add_argument("--sample", help="sample name (with --bins-src)")
    p.add_argument("--bins-src", help="directory of bin FASTAs (with --sample)")
    p.add_argument("--input", action="append", default=[], metavar="KEY=VALUE",
                   help="extra or overriding input (assembly, contig2bin, depth_table, ...): a path, made absolute, "
                        "except the names sample, own_library and read_platform, kept as given")
    p.add_argument("--force", action="store_true")
    p.add_argument("--reset", action="store_true",
                   help="delete a refine loop's state (refine_state.json, iter<k> for k >= 1, "
                        "final/) and replace iter0; an existing run.json still needs --force")
    p.set_defaults(fn=_cli_init)

    p = sub.add_parser("step1", help="step 1: skani -> BV-BRC references -> synthetic genomes")
    p.add_argument("--run-dir", required=True)
    p.add_argument("--iter", type=int, default=0)
    p.add_argument("--mags", nargs="*", help="only these MAGs (others carried from iter-1)")
    p.add_argument("--topk", type=int, default=100)
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--knob", action="append", default=[], metavar="NAME=VALUE",
                   help="override an ANI_KNOBS entry (off by default; recorded)")
    p.add_argument("--redo", action="store_true", help="delete iter<k>/skani and synth first")
    p.set_defaults(fn=_cli_step1)


def _cli_init(a):
    if a.salterns_sample:
        inputs = RU.salterns_inputs(a.salterns_sample)
    elif a.sample and a.bins_src:
        inputs = {"sample": a.sample, "bins_src": os.path.abspath(a.bins_src)}
    else:
        raise SystemExit("give --salterns-sample, or --sample with --bins-src")
    for kv in a.input:
        key, sep, val = kv.partition("=")
        if not sep:
            raise SystemExit(f"--input expects KEY=VALUE, got {kv!r}")
        inputs[key] = val if key in RU.NON_PATH_INPUTS else os.path.abspath(val)
    RU.init_run(a.run_dir, inputs, force=a.force, reset=a.reset)


def _cli_step1(a):
    it = RU.iter_dir(a.run_dir, a.iter)
    if a.redo:
        for d in ("skani", "synth"):
            p = os.path.join(it, d)
            if os.path.isdir(p):
                C.check_writable(p)
                shutil.rmtree(p)
    run_step1(a.run_dir, a.iter, mags=a.mags or None, topk=a.topk, threads=a.threads,
              knobs=dict(parse_knob(x) for x in a.knob))
