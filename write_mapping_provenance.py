#!/usr/bin/env python
"""
write_mapping_provenance.py — run-level provenance + abstention report for one
16S ASV -> reference-genome -> synthetic-genome mapping run.

Reads the alignment hits, the exact selection audit and the synthetic-genome build
manifest, and writes into --genome-dir:

  mapping_provenance.json   pipeline commit + script hashes, every input (md5/size/mtime),
                            per-stage method + parameters (alignment scoring, selection knobs,
                            tier thresholds, abstain rules), environment, and result summaries;
                            'taxdump' (ncbi_taxdump.taxdump_stamp) names the NCBI dump whose
                            merged.dmp gave anchor_taxon_id_current, whenever it was read (any
                            anchor with a taxon id)
  asv_mapping_summary.csv   one row per ASV (built AND abstained): tier, flags, anchor genome,
                            every selected source genome, KBase-genome stats, abstain reason;
                            anchor_taxon_id is the BV-BRC taxon id as the selection recorded it,
                            and only when some anchor's id is one NCBI retired (merged.dmp) the
                            column anchor_taxon_id_current beside it holds every anchor's current
                            NCBI id (ncbi_taxdump.current_taxid; merged.dmp only), so a run with
                            no retired anchor writes the same columns as before. merged.dmp comes
                            from ncbi_taxdump.taxdump_paths() (PRGR_TAXDUMP_DIR, else this tree's
                            root, else the live prFBA tree); no dump or no merged.dmp refuses the
                            run (exit 1) before anything is written
  abstained_asvs.csv        every abstained ASV: machine flags + the per-hit exclusion
  abstained_asvs.md         stage/reason evidence + a plain-English explanation

    ~/Documents/py_venv/bin/python write_mapping_provenance.py \
        --hits       .../bvbrc_alignment_hits/asv_top20_alignment_hits_gpu.json \
        --selection  .../bvbrc_alignment_hits/asv_reference_selection_gpu.54d1150.json \
        --genome-dir .../synthetic_genomes_54d1150 \
        --asv-fasta .../new_data/dna-sequences_codif_all.fasta \
        --taxonomy-csv .../new_data/taxonomy_codif_all.csv \
        [--alignment-stats .../gpu_exhaustive_full_stats.json] [--build-log LOG] [--prefetch-gaps JSON]
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import os
import platform
import re
import subprocess
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
# a plain import, like P and S: with HERE first on sys.path it is this tree's, unless a process
# already loaded ANOTHER tree's ncbi_taxdump (then that copy, and that tree's root in
# taxdump_paths(); edlib_biopython_hits loads its own tree's by path, this script does not)
import ncbi_taxdump as NT  # noqa: E402  the current NCBI id of a retired taxon id (merged.dmp)
import pfunc_estimator as P  # noqa: E402
import select_references as S  # noqa: E402

PIPELINE_SCRIPTS = [
    "gpu_align.py", "align_hits.py", "edlib_biopython_hits.py", "prefetch_gene_families.py",
    "select_references.py", "build_synthetic_genomes.py", "build_synthetic_genomes_parallel.py",
    "write_mapping_provenance.py", "upload_kbase_genomes.py", "pfunc_estimator.py",
    "reweight_build_e3.py", "consensus_vote.py",
    # the function-string vote, its pricing and its records (2026-12-23)
    "function_strings.py", "pfunc_strings.py", "genome_source.py", "prepare_function_records.py",
    # the NCBI taxdump trio, retired taxon ids and the hit-lineage format and repair (2026-12-28)
    "ncbi_taxdump.py",
    # the RASTtk (local) records of the near-empty BV-BRC genomes (2026-12-28)
    "rasttk_local_records.py",
]


def _is_string_vote(content):
    """True for the stamp of a consensus vote on function strings (--content-key role/string)."""
    if not P.is_vote_content(content):
        return False
    import consensus_vote as CV
    return CV.content_key_of(content) in CV.STRING_KEYS


def build_method_text(man_meta):
    """The 4_synthetic_genome_build 'method' sentence: which functions were merged (the
    manifest _meta['annotation']: BV-BRC (PATRIC) annotations for a stamped build, the mixed
    PATRIC + RefSeq text for a build made before the stamp) and the feature-probability
    estimator recorded in _meta['pfunc'] (absent or kn: the original k/n text). A consensus-vote
    build (_meta['content'] 'VOTE|...') is described as the vote -- on function strings with the
    uploader's own texts (upload_kbase_genomes: key, annotation sources, pricing); a union build
    (no _meta['content']) gets the text it always had."""
    content = (man_meta or {}).get("content")
    if _is_string_vote(content):
        import upload_kbase_genomes as U
        return ("build_synthetic_genomes_parallel.py --content vote "
                f"{U.string_builder_options(content, (man_meta or {}).get('gene_data'))}: per-ASV "
                f"{U.string_sources_text(content)} ({content}); the taxonomy, abstention and the "
                "reps are the exact-tie selection's (bvbrc_to_kbase_genome.LocalGenomeConverter."
                "create_synthetic_genome on the reps, features replaced), the functions being "
                f"{U.string_functions_text(content)}, each feature tagged probability = "
                f"{U.string_probability_text(content, U.pricing_meta(man_meta))}, "
                "selection_provenance core/accessory over the reps (values no rep carries "
                "'unknown'), source_genome_count")
    if P.is_vote_content(content):
        # the key and --pfunc are named: since 2026-12-30 a vote build with no --content-key is
        # the function-string (role) vote, so the PGFam vote is no longer the bare default
        pfm = (man_meta or {}).get("pfunc") or {}
        pf = {"E3": " --pfunc e3", "kn": " --pfunc kn"}.get(pfm.get("estimator"), "")
        if pfm.get("estimator") == P.ESTIMATOR_NAME:
            # named: the builders' --e3-n1 default is off since 2026-12-30 (on before)
            pf += f" --e3-n1 {P.e3_n1_of(pfm)}"
        return ("build_synthetic_genomes_parallel.py --content vote --content-key pgfam"
                f"{pf}: per-ASV consensus vote "
                f"({content}; consensus_vote.py): the identity-weighted share q of the ASV's 16S "
                "neighbours (first 100 hits, stage 0, one per species, w = exp(-(id1 - id)/0.02)) "
                "whose BV-BRC PGFam set holds each family; families with q >= 0.5 enter with the "
                "function strings of their first carrier holding the family (donor), plus the "
                "selected genomes' PGFam-less functions; the taxonomy, abstention and the reps are "
                "the exact-tie selection's (bvbrc_to_kbase_genome.LocalGenomeConverter."
                "create_synthetic_genome on the reps, features replaced), the functions being "
                f"{P.functions_description(man_meta)}, each feature tagged probability = "
                f"{P.probability_description((man_meta or {}).get('pfunc'), content=content)}, "
                "selection_provenance core/accessory over the reps (donor-only functions 'unknown'), "
                "source_genome_count")
    return ("build_synthetic_genomes_parallel.py: per-ASV union of the selected genomes' genes by "
            "function (bvbrc_to_kbase_genome.LocalGenomeConverter.create_synthetic_genome), the "
            f"functions being {P.functions_description(man_meta)}, each "
            f"feature tagged probability = {P.probability_description((man_meta or {}).get('pfunc'))}, "
            "selection_provenance core/accessory, source_genome_count")


# --------------------------------------------------------------------------- helpers
def _sh(cmd, cwd=HERE):
    try:
        return subprocess.check_output(cmd, cwd=cwd, text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return None


def _hash(path, algo="md5", chunk=1 << 24):
    h = hashlib.new(algo)
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def _file_record(path, hash_it=True, hash_limit_mb=2048):
    if not path or not os.path.exists(path):
        return {"path": path, "exists": False}
    st = os.stat(path)
    rec = {"path": os.path.abspath(path), "exists": True, "size_bytes": st.st_size,
           "mtime": dt.datetime.fromtimestamp(st.st_mtime).astimezone().isoformat(timespec="seconds")}
    if hash_it and st.st_size <= hash_limit_mb * (1 << 20):
        rec["md5"] = _hash(path)
    elif hash_it:
        rec["md5"] = f"(skipped: > {hash_limit_mb} MB)"
    return rec


def _git_info():
    info = {"repo": HERE,
            "commit": _sh(["git", "rev-parse", "HEAD"]),
            "commit_short": _sh(["git", "rev-parse", "--short", "HEAD"]),
            "commit_date": _sh(["git", "log", "-1", "--format=%cI"]),
            "commit_subject": _sh(["git", "log", "-1", "--format=%s"]),
            "branch": _sh(["git", "rev-parse", "--abbrev-ref", "HEAD"]),
            "remote": _sh(["git", "remote", "get-url", "origin"])}
    dirty = _sh(["git", "status", "--porcelain", "--", "*.py", "*.sh"]) or ""
    info["uncommitted_pipeline_changes"] = [l for l in dirty.splitlines() if l.strip()]
    info["clean"] = not info["uncommitted_pipeline_changes"]
    return info


def _script_hashes():
    out = {}
    for s in PIPELINE_SCRIPTS:
        p = os.path.join(HERE, s)
        if os.path.exists(p):
            out[s] = {"sha256": _hash(p, "sha256"),
                      "last_commit": _sh(["git", "log", "-1", "--format=%h %cI", "--", s])}
    return out


RECORD_DEPTH = 20                 # hits kept per record; --record-depth (100 for the depth-100 standard)
ALIGN_SCRIPT = "gpu_align.py"     # the aligner that wrote the hits; --alignment-script


def _alignment_code_status(hits_path):
    """Document whether the aligner's code changed between the commit current when the hits
    were produced and HEAD (for gpu_align.py, its production --full / run_full path)."""
    mtime = dt.datetime.fromtimestamp(os.stat(hits_path).st_mtime).astimezone().isoformat()
    then = _sh(["git", "log", "-1", "--format=%h", f"--before={mtime}", "--", ALIGN_SCRIPT])
    head = _sh(["git", "rev-parse", "--short", "HEAD"])
    rec = {"hits_mtime": mtime, "aligner": ALIGN_SCRIPT, "aligner_commit_at_hits_time": then,
           "head": head}
    if not then:
        return rec
    if ALIGN_SCRIPT != "gpu_align.py":
        diff = _sh(["git", "diff", then, "HEAD", "--", ALIGN_SCRIPT]) or ""
        rec["changed_since"] = bool(diff.strip())
        rec["verdict"] = (f"{ALIGN_SCRIPT} is byte-identical to the version that produced the hits"
                          if not diff.strip() else
                          f"{ALIGN_SCRIPT} changed since the hits were produced: compare "
                          f"`git diff {then} HEAD -- {ALIGN_SCRIPT}` before trusting these hits")
        return rec
    diff = _sh(["git", "diff", then, "HEAD", "--", "gpu_align.py"]) or ""
    hunks = [l for l in diff.splitlines() if l.startswith("@@")]
    rec["diff_hunks_since"] = hunks
    rec["run_full_touched"] = any("run_full" in h for h in hunks)
    # the changed lines: do any of them lie inside run_full()?
    src = open(os.path.join(HERE, "gpu_align.py")).read().splitlines()
    rf = next((i for i, l in enumerate(src, 1) if l.startswith("def run_full(")), None)
    rec["run_full_starts_at_line"] = rf
    changed_lines = []
    for h in hunks:
        m = re.match(r"@@ -\d+(?:,\d+)? \+(\d+)(?:,(\d+))? @@", h)
        if m:
            a = int(m.group(1)); n = int(m.group(2) or 1)
            changed_lines.append([a, a + n - 1])
    rec["changed_line_ranges_in_head"] = changed_lines
    rec["changes_inside_run_full"] = bool(rf and any(a >= rf for a, _ in changed_lines))
    rec["verdict"] = ("gpu_align.py --full path (run_full) is byte-identical to the version that produced "
                      "the hits; re-alignment would reproduce the same file"
                      if not rec["changes_inside_run_full"] and not rec["run_full_touched"]
                      else "run_full changed since the hits were produced: RE-ALIGN before trusting these hits")
    return rec


def _sw_constants():
    src = open(os.path.join(HERE, "gpu_align.py")).read()
    out = {}
    for name in ("MATCH", "MISMATCH", "GAP_OPEN", "GAP_EXT", "MAXQ"):
        m = re.search(rf"^{name}\s*=\s*(-?\d+)", src, re.M)
        if m:
            out[name.lower()] = int(m.group(1))
    return out


def _environment():
    import importlib.metadata as md
    pk = {}
    for p in ["edlib", "biopython", "cupy-cuda13x", "cupy", "torch", "transformers", "numpy",
              "pandas", "requests", "taxopy", "modelseedpy", "cobrakbase"]:
        try:
            pk[p] = md.version(p)
        except Exception:
            pass
    gpu = _sh(["nvidia-smi", "--query-gpu=name,driver_version", "--format=csv,noheader"])
    return {"python": sys.version.split()[0], "interpreter": sys.executable,
            "platform": platform.platform(), "hostname": platform.node(),
            "cpu_count": os.cpu_count(), "gpu": gpu, "packages": pk}


def _parse_build_log(path):
    if not path or not os.path.exists(path):
        return None
    txt = open(path, errors="replace").read()
    keep = [l for l in txt.splitlines()
            if l.startswith(("[prefetch]", "  coverage:", "[select]", "[warm]", "[build]", "===", "PREFETCH", "NEWDATA"))]
    return keep[-40:]


# --------------------------------------------------------------------------- abstain reasoning
def _reason_category(stage, reason):
    if stage == "tier_floor":
        return "below_family_threshold"
    if stage == "reliability_gate" and reason and reason.startswith("coverage"):
        return "low_coverage"
    if stage == "reliability_gate" and reason and "SW-edlib" in reason:
        return "sw_edlib_discordant"
    if stage == "identity_floor":
        return "below_identity_floor"
    return stage or "unknown"


CATEGORY_TEXT = {
    "below_family_threshold": "best 16S identity is below the family threshold (t_family) — no reference "
                              "genome is close enough for a genome-level model; a model would inject false metabolism",
    "low_coverage": "alignment covers < cov_min of the ASV (partial / local alignment, not a bona fide 16S match)",
    "sw_edlib_discordant": "Smith-Waterman and edlib identities disagree by > swed_max (method-discordant — "
                           "possible chimera or low-complexity artefact)",
    "below_identity_floor": "hit identity is below the per-hit family floor",
}


def _explain(asv, rec, knobs):
    bi = rec.get("best_identity") or 0.0
    flags = rec.get("flags") or []
    decisions = rec.get("decisions") or []
    stages = Counter(_reason_category(d.get("stage"), d.get("reason")) for d in decisions)
    top = next((d for d in decisions if d.get("rank") == 1), decisions[0] if decisions else {})
    dom = rec.get("domain_filter") or {}
    # a filtered record: its hits, best identity and top hit are the ones the filter KEPT
    if dom.get("hits_dropped"):
        top = min(decisions, key=lambda d: d.get("rank") or 10**9) if decisions else {}
    kept = " among the hits the domain filter kept" if dom.get("hits_dropped") else ""
    if "abstain_below_family" in flags or rec.get("tier") == "below":
        why = (f"Best 16S identity to any BV-BRC reference{kept} is {bi:.2%} (top hit: "
               f"{top.get('organism')}, genome {top.get('genome_id')}), below the family threshold of "
               f"{knobs['t_family']:.1%}. No reference genome{' of its domain' if kept else ''} is close "
               f"enough for a genome-level model, so the pipeline abstains rather than inject another "
               f"organism's metabolism.")
        bb = dom.get("best_identity_before")
        if kept and bb is not None and bb > bi:
            why += (f" Before the filter its best hit was at {bb:.2%}, a genome of the dropped domain "
                    f"({dom.get('dropped_domain')}).")
        cat = "below_family_threshold"
    elif "abstain_reliability" in flags:
        parts = ", ".join(f"{n} hit(s) {CATEGORY_TEXT.get(c, c)}" for c, n in stages.most_common())
        why = (f"Best identity {bi:.2%} passes the family floor ({rec.get('tier')} tier), but every one of the "
               f"{len(decisions)} top-{RECORD_DEPTH} hits{' the domain filter kept' if kept else ''} failed "
               f"the reliability gate: {parts}. Top hit "
               f"{top.get('organism')} ({top.get('genome_id')}): {top.get('reason')}.")
        cat = stages.most_common(1)[0][0] if stages else "reliability"
    else:
        parts = ", ".join(f"{n}x {c}" for c, n in stages.most_common())
        why = f"No reference survived selection (flags={flags}); exclusion stages: {parts}."
        cat = stages.most_common(1)[0][0] if stages else "unknown"
    if dom.get("hits_dropped"):
        why += (f" Before selection the domain filter dropped {dom['hits_dropped']} of its "
                f"{dom.get('hits_in')} hits, those of {dom.get('dropped_domain')} "
                f"({dom.get('species_bacteria')} bacterial against {dom.get('species_archaea')} "
                f"archaeal species among the hits).")
    return cat, why, stages, top


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hits", required=True)
    ap.add_argument("--selection", required=True)
    ap.add_argument("--genome-dir", required=True)
    ap.add_argument("--asv-fasta", default=None)
    ap.add_argument("--taxonomy-csv", default=None)
    ap.add_argument("--alignment-stats", default=None)
    ap.add_argument("--build-log", default=None)
    ap.add_argument("--gene-cache", default=os.path.join(HERE, "bvbrc_cache", "genome_gene_families.json"))
    ap.add_argument("--genome-cache-dir", default=os.path.join(HERE, "bvbrc_cache", "kbase_genome_cache"))
    ap.add_argument("--prefetch-gaps", default=None, help="JSON with the candidate genome_ids whose PGFam "
                    "gene sets could not be fetched (and their classification)")
    ap.add_argument("--build-command", default=None, help="exact command line used for the build")
    ap.add_argument("--dataset-name", default="codiffusion_bioreactor 16S V4-V5 ASVs (codif_all)")
    ap.add_argument("--alignment-method", default=(
        "exhaustive GPU Smith-Waterman (gpu_align.py --full): every ASV vs every unique "
        "BV-BRC 16S reference; top-20 by local-SW score with deterministic tie-break, "
        "then Biopython re-alignment for identity / coverage; edlib identity recorded for the "
        "SW-vs-edlib reliability check"))
    ap.add_argument("--record-depth", type=int, default=20, help="hits kept per record (100: depth-100 standard)")
    ap.add_argument("--alignment-script", default="gpu_align.py",
                    help="the aligner whose version is checked against the hits file (align_hits.py for depth 100)")
    args = ap.parse_args()
    global RECORD_DEPTH, ALIGN_SCRIPT
    RECORD_DEPTH, ALIGN_SCRIPT = args.record_depth, args.alignment_script

    gdir = os.path.abspath(args.genome_dir)
    man_path = os.path.join(gdir, "synthetic_genome_manifest.json")
    manifest = json.load(open(man_path))
    sel = json.load(open(args.selection))
    hits = json.load(open(args.hits))
    sel_meta = sel.pop("_meta", {})
    man_meta = manifest.get("_meta", {})
    knobs = dict(S.DEFAULT_KNOBS)
    dom_mode = S.domain_filter_mode(sel_meta)        # 'none' for every audit made without it
    gene_data = str(sel_meta.get("gene_data") or "")
    strings_sel = gene_data.startswith("functions:")

    asvs = [a for a in sel if not a.startswith("_")]
    flag_counts = Counter(f for a in asvs for f in (sel[a].get("flags") or []))
    tier_counts = Counter(sel[a].get("tier") for a in asvs)
    handful = Counter(sel[a].get("n_selected", 0) for a in asvs)

    # ---- abstained ASVs ----
    abst_rows = []
    for a in asvs:
        rec = sel[a]
        if rec.get("n_selected", 0) > 0:
            continue
        cat, why, stages, top = _explain(a, rec, knobs)
        abst_rows.append({
            "asv": a, "rel_ab": rec.get("rel_ab"), "asv_len": rec.get("asv_len"),
            "best_identity": rec.get("best_identity"), "tier": rec.get("tier"),
            "flags": ";".join(rec.get("flags") or []), "reason_category": cat,
            "n_hits_evaluated": len(rec.get("decisions") or []),
            "exclusion_stage_counts": ";".join(f"{c}={n}" for c, n in stages.most_common()),
            "top_hit_genome_id": top.get("genome_id"), "top_hit_organism": top.get("organism"),
            "top_hit_identity": top.get("identity"), "top_hit_coverage": top.get("coverage"),
            "top_hit_edlib_agreement": top.get("edlib_agreement"), "top_hit_family": top.get("family"),
            "top_hit_exclusion_reason": top.get("reason"),
            "midas_taxonomy": rec.get("midas_taxonomy"), "explanation": why,
        })
    abst_cat = Counter(r["reason_category"] for r in abst_rows)

    # ---- per-ASV summary (all) ----
    # anchor_taxon_id stays the BV-BRC id the selection recorded; anchor_taxon_id_current (merged.dmp
    # only) is added beside it only when some anchor's id is retired, so other CSVs are unchanged
    anchor_tids = [((sel[a].get("selected") or [{}])[0]).get("taxon_id") for a in asvs]
    merged, taxdump = {}, None       # taxdump: the stamp of the dump whose merged.dmp was read
    if any(t is not None for t in anchor_tids):
        try:
            paths = NT.taxdump_paths()
            merged = NT.load_merged(paths[2])
        except (NT.TaxdumpNotFound, NT.MergedDmpMissing) as exc:
            raise SystemExit(f"[provenance] REFUSED: {gdir}: {exc}. asv_mapping_summary.csv must "
                             f"give every anchor's current NCBI taxon id (BV-BRC still files some "
                             f"genomes under ids NCBI retired). Nothing was written.")
        taxdump = NT.taxdump_stamp(paths)
    retired_anchor = any(NT.is_retired(t, merged) for t in anchor_tids)
    sum_rows = []
    for a in asvs:
        rec = sel[a]; m = manifest.get(a, {})
        selected = rec.get("selected") or []
        anchor = selected[0] if selected else {}
        row = {
            "asv": a, "status": m.get("status", "abstain" if not selected else "?"),
            "rel_ab": rec.get("rel_ab"), "asv_len": rec.get("asv_len"),
            "best_identity": rec.get("best_identity"), "tier": rec.get("tier"),
            "flags": ";".join(rec.get("flags") or []), "consensus_family": rec.get("consensus_family"),
            "n_selected": rec.get("n_selected", 0),
            "anchor_genome_id": anchor.get("genome_id"), "anchor_organism": anchor.get("organism"),
            "anchor_identity": anchor.get("identity"), "anchor_taxon_id": anchor.get("taxon_id"),
            **({"anchor_taxon_id_current": NT.current_taxid(anchor.get("taxon_id"), merged)}
               if retired_anchor else {}),
            "selected_genome_ids": "|".join(str(s.get("genome_id")) for s in selected),
            "selected_roles": "|".join(str(s.get("role")) for s in selected),
            "selected_confidence": "|".join(str(s.get("confidence")) for s in selected),
            "n_gene_set_empty": sum(1 for s in selected if s.get("gene_set_empty")),
            "n_equivalent_genomes": (rec.get("provenance") or {}).get("n_equivalent_genomes"),
            "est_union_genes": (rec.get("provenance") or {}).get("est_union_genes"),
            "scientific_name": m.get("scientific_name"), "taxonomy": m.get("taxonomy"),
            "n_features": m.get("n_features"), "n_source_genomes_built": m.get("n_genomes"),
            "build_failed_sources": json.dumps(m.get("failed")) if m.get("failed") else "",
            "genome_file": m.get("genome_file"), "provenance_file": m.get("provenance_file"),
            "midas_taxonomy": rec.get("midas_taxonomy"),
            "abstain_reason": next((r["explanation"] for r in abst_rows if r["asv"] == a), ""),
        }
        if dom_mode != S.DOMAIN_FILTER_DEFAULT:      # filtered audits only: other CSVs unchanged
            d = rec.get("domain_filter") or {}
            row.update({
                "domain_filter_decision": d.get("decision"), "domain": d.get("domain"),
                "species_bacteria": d.get("species_bacteria"),
                "species_archaea": d.get("species_archaea"),
                "hits_dropped": d.get("hits_dropped"),
                "dropped_genome_ids": "|".join(str(h.get("genome_id"))
                                               for h in d.get("dropped_hits") or []),
            })
        sum_rows.append(row)

    # ---- inputs ----
    inputs = {
        "asv_fasta": _file_record(args.asv_fasta),
        "taxonomy_csv": _file_record(args.taxonomy_csv),
        "alignment_hits": _file_record(args.hits),
        "selection_audit": _file_record(args.selection),
        "pgfam_gene_cache": _file_record(args.gene_cache, hash_it=False),
        # dot files are not genomes: a vote build's overlay holds the .prfba_vote_overlay marker
        # (d100_pipeline.sh); the shared cache has none, so its count is unchanged
        "kbase_genome_cache_dir": {"path": args.genome_cache_dir,
                                   "n_cached_genomes": sum(1 for f in os.listdir(args.genome_cache_dir)
                                                           if not f.startswith("."))
                                   if os.path.isdir(args.genome_cache_dir) else None},
        "build_manifest": _file_record(man_path),
    }
    if args.asv_fasta and os.path.exists(args.asv_fasta):
        inputs["asv_fasta"]["n_sequences"] = sum(1 for l in open(args.asv_fasta) if l.startswith(">"))

    astats = json.load(open(args.alignment_stats)) if args.alignment_stats and os.path.exists(args.alignment_stats) else None
    prefetch_gaps = json.load(open(args.prefetch_gaps)) if args.prefetch_gaps and os.path.exists(args.prefetch_gaps) else None
    n_hits_asvs = sum(1 for a in hits if not a.startswith("_"))

    # ---- KBase genome stats from manifest ----
    built = [a for a in asvs if manifest.get(a, {}).get("status") == "built"]
    nfeat = [manifest[a].get("n_features") for a in built if manifest[a].get("n_features") is not None]
    ngen = Counter(manifest[a].get("n_genomes") for a in built)

    prov = {
        "generated_at": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
        "generated_by": f"{os.path.basename(__file__)} (prFBA)",
        "dataset": {"name": args.dataset_name, "n_asvs": len(asvs),
                    "n_asvs_in_hits_file": n_hits_asvs, "genome_dir": gdir},
        "pipeline": {"git": _git_info(), "scripts": _script_hashes(),
                     "kbase_converter": _file_record(os.path.join(os.path.dirname(HERE), "codiffusion_bioreactor",
                                                                  "bvbrc_to_kbase_genome.py")),
                     "build_command": args.build_command},
        "inputs": inputs,
        # the NCBI dump whose merged.dmp gave anchor_taxon_id_current (whenever it was read)
        **({"taxdump": taxdump} if taxdump is not None else {}),
        "stages": {
            "1_alignment": {
                "method": args.alignment_method,
                "scoring": _sw_constants(),
                "reference_db": {"n_refs": (astats or {}).get("n_refs"),
                                 "source": "BV-BRC 16S rRNA genes (model_inputs/BV_BRC_16S.json), unique sequences"},
                "stats": astats,
                "code_status_vs_head": _alignment_code_status(args.hits),
            },
            "2_gene_family_prefetch": ({
                "method": f"none: the selection's gene sets are function-string keys ({gene_data}), read "
                          "from the function-record store (select_references.function_gene_provider; "
                          "prepare_function_records.py fetches missing records before the build), so no "
                          "PGFam gene set is prefetched",
                # the builders write _meta.gene_provider; select_references.py's own CLI, function_store
                "gene_provider": sel_meta.get("gene_provider") or sel_meta.get("function_store"),
            } if strings_sel else {
                "method": "prefetch_gene_families.py: BV-BRC PGFam gene sets (BV-BRC PATRIC annotation; "
                          "RefSeq features carry no PGFam) for every stage-7 candidate genome "
                          "(cached in bvbrc_cache/genome_gene_families.json); genomes with an empty set are "
                          "16S-only / no assembly and are kept by the union as taxonomic reps flagged gene_set_empty",
                "unfetchable_candidates": prefetch_gaps,
            }),
            "3_selection": {
                "method": ("select_references.py exact-tie de-duplicated union (DEFAULT_KNOBS) with the P3 "
                           "gene-richest-conspecific species-dedup tie-break; exact gene-set novelty from "
                           + (f"the function-string provider (gene_data={gene_data})" if strings_sel
                              else "the BV-BRC PGFam provider (gene_data=bvbrc)")
                           + S.domain_filter_text(dom_mode)),
                **({"domain_filter": sel_meta.get("domain_filter")}
                   if dom_mode != S.DOMAIN_FILTER_DEFAULT else {}),
                "selection_mode": "exact-tie", "p3_gene_tiebreak": True, "guarded": False,
                "gene_data": sel_meta.get("gene_data"),
                "knobs": knobs,
                "tier_thresholds": {"species": knobs["t_species"], "genus": knobs["t_genus"],
                                    "family": knobs["t_family"], "below_family_abstains": True},
                "abstain_rules": {
                    "abstain_below_family": f"best identity < t_family ({knobs['t_family']}) -> no genome-level model",
                    "abstain_reliability": f"every top-{RECORD_DEPTH} hit"
                                           + (" the domain filter kept" if dom_mode != S.DOMAIN_FILTER_DEFAULT else "")
                                           + " fails the reliability gate: coverage < cov_min "
                                           f"({knobs['cov_min']}) OR |SW - edlib identity| > swed_max ({knobs['swed_max']}) "
                                           f"OR identity < family_floor ({knobs['family_floor']})",
                    **({"abstain_after_domain_filter": "flag only, beside the rule that abstained: the "
                        "domain filter had dropped hits of the other domain, and the hits left gave "
                        "no reference"} if dom_mode != S.DOMAIN_FILTER_DEFAULT else {}),
                },
                "summary": sel_meta.get("summary"),
                "tier_counts": dict(tier_counts), "handful_size_counts": {str(k): v for k, v in sorted(handful.items())},
                "flag_counts": dict(flag_counts),
                "audit_file": os.path.abspath(args.selection),
                "per_asv_audit_fields": "asv_len, best_identity, midas_taxonomy, rel_ab, tier, consensus_family, "
                                        "n_selected, flags, selected[] (genome_id, identity, role, confidence, "
                                        "est_genes, gene_set_empty, equivalent_genomes[]), provenance{}, "
                                        f"decisions[] (every top-{RECORD_DEPTH} hit: disposition, stage, reason)"
                                        + ("; with the domain filter, decisions[] holds the hits it kept, and "
                                           "domain_filter{} (decision, domain, dropped_domain, species_bacteria, "
                                           "species_archaea, hits_in, hits_dropped, hits_other_domain, "
                                           "hits_unknown_taxid, dropped_hits[], best_identity_before) the rest"
                                           if dom_mode != S.DOMAIN_FILTER_DEFAULT else ""),
            },
            "4_synthetic_genome_build": {
                "method": build_method_text(man_meta),
                "manifest_meta": man_meta,
                "n_built": len(built), "n_abstain": man_meta.get("abstain"), "n_failed": man_meta.get("failed"),
                "n_source_genomes_per_synthetic_genome": {str(k): v for k, v in sorted(ngen.items())},
                "features_per_genome": {"min": min(nfeat) if nfeat else None, "max": max(nfeat) if nfeat else None,
                                        "median": sorted(nfeat)[len(nfeat) // 2] if nfeat else None},
                "outputs": {"genome_json": f"{gdir}/{{asv}}.json (KBaseGenomes.Genome-shaped)",
                            "per_asv_provenance": f"{gdir}/provenance/{{asv}}.json (source genomes, equivalents, "
                                                  "core/accessory functions, function prevalence"
                                                  + ("; vote genomes also: donor_genomes, content "
                                                     "diagnostics, and with E3 probability_initial, pfunc"
                                                     if P.is_vote_content((man_meta or {}).get("content"))
                                                     else "; E3 genomes also: probability_kn, pfunc diagnostics"
                                                     if ((man_meta or {}).get("pfunc") or {}).get("estimator")
                                                     == P.ESTIMATOR_NAME else "") + ")",
                            "taxonomy": f"{gdir}/taxonomies/{{asv}}.json", "manifest": man_path},
                "build_log_excerpt": _parse_build_log(args.build_log),
            },
        },
        "abstention": {"n_abstained": len(abst_rows), "by_reason_category": dict(abst_cat),
                       "category_definitions": CATEGORY_TEXT,
                       "report_csv": os.path.join(gdir, "abstained_asvs.csv"),
                       "report_md": os.path.join(gdir, "abstained_asvs.md")},
        "environment": _environment(),
    }

    with open(os.path.join(gdir, "mapping_provenance.json"), "w") as f:
        json.dump(prov, f, indent=1)

    with open(os.path.join(gdir, "asv_mapping_summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sum_rows[0].keys()))
        w.writeheader(); w.writerows(sum_rows)

    with open(os.path.join(gdir, "abstained_asvs.csv"), "w", newline="") as f:
        cols = list(abst_rows[0].keys()) if abst_rows else ["asv"]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader(); w.writerows(abst_rows)

    # markdown report
    g = prov["pipeline"]["git"]
    L = [f"# Abstained ASVs — {prov['dataset']['name']}", "",
         f"prFBA commit `{g.get('commit_short')}` ({g.get('commit_date')}), generated {prov['generated_at']}.", "",
         f"**{len(abst_rows)} of {len(asvs)} ASVs ({len(abst_rows)/max(len(asvs),1):.1%}) received no synthetic genome.** "
         f"An ASV is abstained when no BV-BRC 16S reference passes the selection gates; the pipeline "
         f"prefers no model over a model built from another organism's genome.", "",
         "## Rules", "",
         f"- `abstain_below_family`: best identity < t_family = {knobs['t_family']} (16S family threshold, Yarza 2014).",
         f"- `abstain_reliability`: every top-{RECORD_DEPTH} hit failed the reliability gate — coverage < {knobs['cov_min']} "
         f"(partial/local alignment), |SW − edlib identity| > {knobs['swed_max']} (method-discordant / possible "
         f"chimera), or identity < family_floor = {knobs['family_floor']}.", "",
         *([f"Every ASV's hit list went through the domain filter first: its hits of the domain "
            f"(Bacteria or Archaea) with fewer distinct NCBI species were dropped, equal counts "
            f"dropping nothing. `abstain_after_domain_filter` marks an abstained ASV that had lost "
            f"hits that way ({sum(1 for a in asvs if 'abstain_after_domain_filter' in (sel[a].get('flags') or []))} "
            f"ASVs here).", ""] if dom_mode != S.DOMAIN_FILTER_DEFAULT else []),
         "## Counts by reason", "", "| reason category | n | definition |", "|---|---:|---|"]
    for c, n in abst_cat.most_common():
        L.append(f"| {c} | {n} | {CATEGORY_TEXT.get(c, '')} |")
    tot_ab = sum((r["rel_ab"] or 0) for r in abst_rows)
    L += ["", f"Summed relative abundance of abstained ASVs (as recorded in the hits file): {tot_ab:.4g}", "",
          "## Per-ASV", "",
          "| ASV | rel_ab | len | best id | tier | MiDAS taxonomy | top hit (BV-BRC) | reason | explanation |",
          "|---|---:|---:|---:|---|---|---|---|---|"]
    for r in sorted(abst_rows, key=lambda x: -(x["rel_ab"] or 0)):
        mt = (r["midas_taxonomy"] or "")
        if isinstance(mt, (list, dict)):
            mt = json.dumps(mt)
        L.append(f"| `{r['asv']}` | {r['rel_ab'] if r['rel_ab'] is not None else ''} | {r['asv_len']} | "
                 f"{r['best_identity']} | {r['tier']} | {str(mt)[:80]} | {r['top_hit_organism']} ({r['top_hit_genome_id']}) "
                 f"id={r['top_hit_identity']} cov={r['top_hit_coverage']} | {r['reason_category']} | {r['explanation']} |")
    with open(os.path.join(gdir, "abstained_asvs.md"), "w") as f:
        f.write("\n".join(L) + "\n")

    print(f"[provenance] {len(asvs)} ASVs | built={len(built)} abstained={len(abst_rows)} "
          f"{dict(abst_cat)} | tiers={dict(tier_counts)} | flags={dict(flag_counts)}")
    print(f"[provenance] wrote mapping_provenance.json, asv_mapping_summary.csv, abstained_asvs.csv/.md -> {gdir}")
    print(f"[provenance] alignment code status: {prov['stages']['1_alignment']['code_status_vs_head'].get('verdict')}")


if __name__ == "__main__":
    main()
