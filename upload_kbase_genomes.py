#!/usr/bin/env python
"""
upload_kbase_genomes.py — save the per-ASV synthetic genomes of a build directory to a KBase
narrative workspace as KBaseGenomes.Genome objects (+ one KBaseSearch.GenomeSet grouping them),
carrying the full mapping provenance in each object's metadata + workspace provenance record.

  * resumable: objects already present in the workspace (by name) are skipped
  * batched save_objects (by cumulative size), bisecting a failing batch to isolate bad objects
  * each Genome is made typespec-valid for KBaseGenomes.Genome-11.1 without losing information:
      - empty assembly_ref / taxon_ref are dropped (they are optional; '' is not a valid ws ref)
      - legacy ontology_terms {src: [term,...]} -> {src: {term: [event_idx]}} + ontology_events
      - per-feature prFBA fields (probability, selection_provenance, source_genome_count) are
        ALSO written into the spec-sanctioned inference_data list so they survive any consumer
      - notes/taxon_assignments summarise the mapping provenance
  * per-object workspace metadata: asv, tier, best identity, anchor + every source genome,
    flags, prFBA commit; provenance action: prFBA service/commit, selection knobs, external_data
    = the BV-BRC source genomes
  * writes kbase_upload_log.json (asv -> UPA) into the genome dir
  * E3 builds (manifest _meta.pfunc.estimator == 'E3') also record the estimator: provenance
    method_params[0]['feature_probability'] = the manifest's _meta.pfunc stamp, and ws
    metadata 'probability_estimator' ('E3', or 'k/n (E3 not applied: <reason>)' for that
    genome); a k/n build (or one made before E3) uploads exactly as before. Objects are named
    by ASV and an existing name is skipped (resume), so uploading an E3 rebuild of a build
    already in a workspace needs a NEW workspace (--ws-id), new object names, or --new-version.
  * functions: a BV-BRC PATRIC-only build (manifest _meta.annotation, every build since
    2026-11-13) is described as BV-BRC (PATRIC) annotations in the RAST ontology event, the notes,
    the provenance description + method_params[0]['function_annotation'], ws metadata
    'function_annotation' and the GenomeSet description.
  * REFUSES any other build (since 2026-11-13; only BV-BRC's own annotation is used): a manifest
    without that stamp (every build made at or before prFBA 3ce12d0, which merged PATRIC and
    RefSeq features) exits non-zero before the token is read or KBase is contacted, in every
    mode including --dry-run, so nothing is uploaded and no kbase_upload_log.json is written.
    There is no override; rebuild it. (The mixed-build description text is kept in the helpers
    below but is no longer reachable from main.) The stamp certifies the query, not that every
    source genome was fetched complete: see bvbrc_cache/CORRECTIONS_2026-11-13.json.
  * FEATURE GATE (since 2026-11-13, after the stamp gate, also before any token/network use and
    in every mode): every built genome's {asv}.json (the file uploaded) is streamed, one at a
    time (--gate-workers processes), and the build is REFUSED (exit 1, nothing uploaded or
    logged) if any feature or CDS (also non_coding_features / mrnas) has no PATRIC_id alias, an
    empty one, or one that does not start with 'fig|<g>.' for a g in that ASV's source genomes
    (provenance/{asv}.json 'genomes', which must equal the manifest entry's 'genomes'). The
    stamp records which query a build used, not where each feature came from: a stamped build
    from a cache file holding RefSeq rows with ANOTHER genome's patric_id (294.202's RefSeq CDSs
    carry fig|294.71.peg.N) passed the old non-empty filter and the stamp gate alike. There is
    no override; rebuild the ASVs it names. The gate is per ASV (a merged feature does not record
    which source it came from, so an id of ANY of the ASV's sources passes); the per-genome rule
    is build_synthetic_genomes.bvbrc_only's. On the 2026-11-13 d100 BV-BRC-only builds it took
    28-37 s (8 processes; 3,225 / 3,755 genomes) and refused EmilyKin's on 7ac9047b alone.
  * CONSENSUS-VOTE builds (manifest _meta.content 'VOTE|...', build_synthetic_genomes.py --content
    vote): the feature gate accepts a PATRIC_id of the ASV's source genomes OR of its donor
    genomes (provenance/{asv}.json 'genomes' + 'donor_genomes'), for those builds only; every
    text that names the gene content (RAST ontology event method, notes, provenance method and
    method_params[0]['gene_content'], ws metadata 'gene_content', the probability text, the
    GenomeSet description) follows the manifest; a union build (no _meta.content) uploads with
    exactly the text it had before.
  * FUNCTION-STRING builds (2026-12-23; a consensus vote on --content-key role or string, never the
    default): both gates and every text follow what the manifest declares, read through
    genome_source.py. A build declares its annotation sources three times (_meta.annotation, the
    'sources=' field of _meta.content, content_meta.annotation_sources) and the three must agree:
    BV-BRC alone, or BV-BRC and the SEED server (--content-sources bvbrc+seed). The feature gate
    accepts a gene id of any genome the build lists as a source of that ASV, i.e. its reference
    genomes ('genomes') and the relatives that carry a voted function the references do not
    ('source_relatives'), under the convention of its annotation: 'fig|<g>.' for BV-BRC, and
    '<g>.<type>.<n>' for a SEED-annotated relative, only when the build declares 'seed'. The
    relatives' sources read from the ids must match the manifest's counts, every listed relative
    must have given the genome a gene, and every manifest entry must be this build's own vote (its
    'rule_id' is _meta.content; check_entry_content). The texts name the
    key, the sources, the relatives (external_data and method_params[0]['source_relatives']) and
    what priced the features. Every other id, and a SEED gene in a build that does not declare
    'seed', refuses the build. These genomes are PrGR (probabilistic genome reconstruction)
    genomes and their texts say so; the older texts keep their wording.
    A build with --content-sources bvbrc+rasttk_local (2026-12-28) reads the RASTtk (local)
    records of the BV-BRC genomes BV-BRC left almost unnamed: their gene ids '<g>.peg.<n>' (no
    'fig|') are accepted for its relatives and for the references provenance 'rasttk_local_reps'
    names (read as that record, so none of their BV-BRC genes may appear), the counts by source
    and of kmer_v1-warned features must equal the manifest's, and the texts name the local RASTtk
    names, the re-annotated references and the steps that voted.
  * --new-version (2026-11-15): upload a REBUILD of ASVs whose genomes are already in the
    workspace as a NEW VERSION of each same-named object (Workspace.save_objects with the same
    name saves version n+1), so the workspace keeps one object per ASV with its history. Chosen
    because an earlier GenomeSet stores its genome refs WITH versions (ws/obj/ver; checked on
    261948/6467/1 and 275568/3757/1, every ref '/1'), so a new version does not change what it
    resolves to. Default mode is unchanged (an existing name is adopted, never re-saved).
      - stamp: each object's ws metadata 'genome_json_sha256' = sha256 of the uploaded {asv}.json
        file (hashed by the feature gate, re-checked on the bytes actually uploaded), plus
        'build_id', 'previous_version' (the ws/obj/ver it supersedes) and 'uploader_commit';
        the same in the provenance record.
      - resume: an ASV is done only when the LATEST version of its object carries this build's
        stamp; anything else (the earlier build's version, a missing stamp) is saved again as a
        new version. kbase_upload_log.json is rebuilt from the workspace, not trusted by name.
      - guards (exit 1 before any save): a same-named object must be a KBaseGenomes.Genome whose
        metadata 'asv' is that ASV, and with --prior-upload-log OLD_LOG it must be one of the
        objects (ws/obj) that earlier upload recorded, so no other object (e.g. a 20-hit build
        under other names) can receive a version.
      - the GenomeSet is written only when every built genome is verified in the workspace (a
        re-list after the uploads), from those exact ws/obj/ver refs; an existing set of the same
        name is reused if its refs already match, refused if it was made from another build dir.
      - --dry-run reads the token and the workspace and saves nothing: per-object predicted
        version, totals, and the GenomeSet it would write.
  * --dataset-label: the dataset named in each genome's notes (default: the codiffusion text).
  * NCBI taxon ids (2026-12-28): BV-BRC files some genomes under a taxon id NCBI has retired and
    merged into another (merged.dmp: old -> current). The genome object's taxon_assignments
    {'ncbi': ...} and the ws metadata 'anchor_ncbi_taxon_id' carry the anchor's CURRENT NCBI id
    (ncbi_taxdump.current_taxid; merged.dmp only, no taxopy). Only for an anchor filed under a
    retired id, the raw BV-BRC id is kept as ws metadata 'anchor_bvbrc_taxon_id', the notes say
    which id is which, and each such selected genome in the provenance's method_params[0]
    'selected' gains 'ncbi_taxon_id_current' beside its 'taxon_id' (the BV-BRC id as the
    selection recorded it), with method_params[0]['taxon_ids'] saying so. A genome whose id is
    not retired uploads exactly as before. merged.dmp is read from ncbi_taxdump.taxdump_paths()
    (PRGR_TAXDUMP_DIR, else this tree's root, else the live prFBA tree) right after the build's
    own gates (annotation stamp, feature gate) and before any token or network use; a dump
    without it refuses the upload (exit 1, nothing uploaded), and so do the object builders
    (to_kbase_genome, ws_meta, ws_provenance) when called without a map and no dump is found.

    ~/Documents/py_venv/bin/python upload_kbase_genomes.py --genome-dir DIR --ws-id 261948 [--limit 3]
    ... --new-version --prior-upload-log OLD_BUILD/kbase_upload_log.json --genomeset-name NAME
"""
from __future__ import annotations

import argparse
import concurrent.futures
import datetime as dt
import hashlib
import json
import os
import statistics
import subprocess
import sys
import time
import copy
from collections import Counter

import requests

import consensus_vote as CV   # what a _meta.content stamp says: its key, sources and pricing
import genome_source as GS    # which annotation a gene id and an annotation stamp belong to
import ncbi_taxdump as NT     # the current NCBI id of a retired BV-BRC taxon id (merged.dmp)
# (a plain import, like CV/GS/P/S beside it: a process that already loaded ANOTHER tree's
#  ncbi_taxdump gets that copy here, and so that tree's root in taxdump_paths().
#  edlib_biopython_hits loads its own tree's copy by path, but the uploader does not import
#  the aligner. Run as a script, as the pipeline runs it, it gets this tree's.)
import pfunc_estimator as P   # probability_description: what Feature.probability means
import select_references as S  # domain_filter_text: the selection's domain-filter clause

WS_URL = "https://kbase.us/services/ws"
TOKEN_FILE = os.path.expanduser("~/.kbase/token")
GENOME_TYPE = "KBaseGenomes.Genome"
GENOMESET_TYPE = "KBaseSearch.GenomeSet"
PRFBA_FEATURE_KEYS = ("probability", "selection_provenance", "source_genome_count")
GATE_COLLECTIONS = ("features", "cdss", "non_coding_features", "mrnas")   # every one checked
GATE_EXAMPLES = 3            # example offending PATRIC_ids kept per ASV for the message
DEFAULT_DATASET = "codiffusion bioreactor, V4-V5"   # the dataset named in each genome's notes
STAMP_KEY = "genome_json_sha256"   # --new-version: ws metadata key holding the build stamp
LIST_PAGE = 5000             # list_objects page size (the service caps a call at 10,000)

try:                         # the feature gate parses every built genome once: orjson if present
    import orjson as _orjson

    def _json_bytes(b):
        return _orjson.loads(b)
except ImportError:          # pragma: no cover - the venv has orjson
    def _json_bytes(b):
        return json.loads(b)


# --------------------------------------------------------------------------- ws client
class WS:
    def __init__(self, token, url=WS_URL):
        self.url, self.h = url, {"Authorization": token}

    def call(self, method, params, timeout=3600, retries=3):
        last = None
        for i in range(retries):
            try:
                r = requests.post(self.url, json={"method": method, "params": params, "version": "1.1", "id": "1"},
                                  headers=self.h, timeout=timeout)
                j = r.json()
                if "error" in j:
                    raise RuntimeError(j["error"].get("message") or j["error"].get("error") or str(j["error"])[:2000])
                return j["result"][0] if j.get("result") else None
            except (requests.ConnectionError, requests.Timeout, ValueError) as exc:  # transient
                last = exc
                time.sleep(5 * (i + 1))
        raise RuntimeError(f"transient failure after {retries} tries: {last}")

    def existing(self, ws_id, type_prefix=None):
        out = {}
        params = {"ids": [ws_id], "limit": 10000}
        if type_prefix:
            params["type"] = type_prefix
        for o in self.call("Workspace.list_objects", [params]) or []:
            out[o[1]] = f"{o[6]}/{o[0]}/{o[4]}"
        return out

    def object_infos(self, ws_id, type_prefix=None, page=LIST_PAGE):
        """{name: object_info} of the LATEST version of every (non-deleted, visible) object in
        ws_id (of type_prefix; None = every type), WITH user metadata (info[10]); paged by
        object id, so a workspace over the service's per-call cap is listed whole. Read-only."""
        out, min_id = {}, 1
        while True:
            params = {"ids": [ws_id], "includeMetadata": 1, "minObjectID": min_id, "limit": page}
            if type_prefix:
                params["type"] = type_prefix
            rows = self.call("Workspace.list_objects", [params]) or []
            for o in rows:
                out[o[1]] = o
            if len(rows) < page:
                return out
            min_id = max(o[0] for o in rows) + 1

    def element_refs(self, ref):
        """{element key: stored ref} of a GenomeSet (only that subset is fetched). Read-only."""
        r = self.call("Workspace.get_objects2", [{"objects": [{"ref": ref, "included": ["/elements/*/ref"]}]}])
        return {k: e.get("ref") for k, e in ((r["data"][0]["data"] or {}).get("elements") or {}).items()}


def now_kbase():
    """KBase provenance timestamp: YYYY-MM-DDThh:mm:ss+hhmm."""
    return dt.datetime.now().astimezone().strftime("%Y-%m-%dT%H:%M:%S%z")


# --------------------------------------------------------------------------- genome transform
def _fix_ontology(feat, event_idx):
    ot = feat.get("ontology_terms")
    if not isinstance(ot, dict):
        return False
    changed = False
    for src, terms in list(ot.items()):
        if isinstance(terms, list):
            ot[src] = {str(t): [event_idx] for t in terms}
            changed = True
        elif isinstance(terms, dict):
            for t, v in list(terms.items()):
                if not isinstance(v, list):
                    terms[t] = [event_idx]; changed = True
    return changed


def annotation_meta(annotation):
    """The manifest _meta subset pfunc_estimator.functions_description reads."""
    return {"annotation": annotation} if annotation else {}


UNION_SOURCES_TEXT = "the exact-tie de-duplicated union (+P3 tie-break) of BV-BRC 16S-matched reference genomes"
VOTE_SOURCES_TEXT = ("the consensus vote (identity-weighted BV-BRC PGFam vote over the ASV's 16S "
                     "neighbours, q >= 0.5; consensus_vote.py) anchored on the exact-tie "
                     "de-duplicated selection (+P3 tie-break) of BV-BRC 16S-matched reference genomes")


def is_vote_build(content):
    """True for a manifest _meta['content'] naming the consensus vote (a union build has none)."""
    return P.is_vote_content(content)


def gene_content_text(content):
    """The manifest-driven sentence for what the genome's functions are drawn from."""
    if is_string_build(content):
        return f"{string_sources_text(content)} [{content}]"
    if is_vote_build(content):
        return f"{VOTE_SOURCES_TEXT} [{content}]"
    return UNION_SOURCES_TEXT


# ---- function-string builds: every text below is written from the content stamp, the manifest
# entry and the pricing stamp, and none of it is reached by a union or a PGFam-vote build
STRING_UNITS = {"role": "single functions (each function string split into its functions)",
                "string": "whole function strings"}
STRING_UNIT = {"role": "single function", "string": "function string"}
ANNOTATED_BY = {"bvbrc": "BV-BRC (PATRIC, RASTtk)",
                "seed": "the SEED server (GenomeAnnotation, protein route)",
                "rasttk_local": ("RASTtk run locally (offline container, k-mer stages only) on the "
                                 "BV-BRC proteins of genomes BV-BRC left almost unnamed")}
SPELLING = "in the spelling most of the voting neighbours use"   # role keys only (F.spell)
SEED_URL = "https://tutorial.theseed.org"
# a SEED record may hold strings the server did not give (seed_annotate.py's fill and same-species
# borrowing; record_origins says which), and the build does not carry the origin of each gene
FUNCTIONS_SEED = ("the function strings the SEED server (tutorial.theseed.org, GenomeAnnotation "
                  "protein route) gave the proteins of the relatives annotated there (the record of "
                  "such a relative may also hold strings of an earlier annotation, or borrowed from "
                  "a genome of its species: seed_annotate.py)")


# a BV-BRC genome whose own PATRIC CDS proteins RASTtk named again, locally (rasttk_local_records.py)
FUNCTIONS_RASTTK_LOCAL = ("the function names RASTtk's k-mer stages (kmer_v2, and kmer_v1 when the "
                          "build lets them vote), run locally in an offline container, gave the "
                          "BV-BRC PATRIC CDS proteins of the genomes BV-BRC left almost unnamed "
                          "(not BV-BRC's annotation: no PGFams, BV-BRC's own names of these genes "
                          "unused; gene ids '<genome>.peg.<n>' without 'fig|'; a kmer_v1 name "
                          "carries the warning 'function_stage:kmer_v1')")


def rasttk_reps_of(entry_content):
    """The built references of one genome that the build read as their RASTtk (local) record
    (manifest entry content 'rasttk_local_reps'; () for every other build)."""
    return tuple((entry_content or {}).get("rasttk_local_reps") or ())


def is_string_build(content):
    """True for the stamp of a consensus vote on function strings (--content-key role / string);
    False for a union build and for the PGFam vote."""
    return is_vote_build(content) and CV.content_key_of(content) in CV.STRING_KEYS


def annotated_by_text(sources):
    return " or ".join(ANNOTATED_BY[s] for s in sources)


def string_sources_text(content):
    """VOTE_SOURCES_TEXT for a function-string build: the key, the annotation sources and, when
    the build asked for it, the near-empty rule. A reader of the description learns in words
    which neighbours were left out, not only from the rule id the text quotes."""
    near = ("" if CV.content_near_empty_of(content) == CV.NEAR_EMPTY_DEFAULT else
            f"; a neighbour whose annotation record is near-empty (no PGFam family and fewer "
            f"than {_cv_near_empty_max()} distinct function names) is left out of the vote and q "
            f"is shared over the neighbours left")
    return (f"the consensus vote (identity-weighted vote on the "
            f"{STRING_UNITS[CV.content_key_of(content)]} of the ASV's 16S neighbours, as annotated "
            f"by {annotated_by_text(CV.content_sources_of(content))}, q >= 0.5{near}; no donor "
            f"genomes and no unvoted additions; consensus_vote.py) anchored on the exact-tie "
            f"de-duplicated selection (+P3 tie-break) of BV-BRC 16S-matched reference genomes")


def _cv_near_empty_max():
    import function_strings as F
    return F.NEAR_EMPTY_MAX_FUNCTIONS


def vote_applied(entry_content):
    """True when the vote made THIS genome (its manifest entry's 'content' summary); False for
    an ASV that kept the union genome."""
    return bool((entry_content or {}).get("applied"))


def genome_sources(content, entry_content=None, genomes=None):
    """The annotation sources behind ONE genome of a function-string build, from its manifest entry
    'content' (or the sources the build declares, without one): its references' BV-BRC
    annotation, 'seed' when a SEED-annotated relative voted on it, and 'rasttk_local' when a
    RASTtk (local)-named relative voted on it or a reference was read as its RASTtk (local)
    record. `genomes`: its built references (manifest entry 'genomes'); when every one of them was
    read as its RASTtk (local) record and no BV-BRC-annotated neighbour voted, the genome holds no
    BV-BRC name and 'bvbrc' is not among its sources (without `genomes` it always is)."""
    if entry_content is None:
        return CV.content_sources_of(content)
    kept = entry_content["n_kept_by_source"] if vote_applied(entry_content) else {}
    # a reference read as its RASTtk (local) record gives its genes under that annotation, in the
    # vote genome and in the union genome alike
    reps = set(rasttk_reps_of(entry_content))
    own = {"rasttk_local"} if reps else set()
    all_rtl = bool(reps) and genomes is not None and {str(g) for g in genomes} <= reps
    return tuple(sorted({*(() if all_rtl else ("bvbrc",)), *own,
                         *(s for s, n in kept.items() if n)}))


def string_functions_text(content, entry_content=None, genomes=None):
    """P.functions_description for a function-string build (or one of its genomes, with its
    entry 'content' and built references `genomes`): the annotations the functions come from
    (genome_sources), and what a feature holds. The union genome of such a build is made of its
    references' whole strings: their BV-BRC dicts, or the names of a reference read as its RASTtk
    (local) record."""
    srcs = genome_sources(content, entry_content, genomes)
    if "bvbrc" in srcs:
        out = P.FUNCTIONS_BVBRC + "".join(
            f"; and {t}" for s, t in (("seed", FUNCTIONS_SEED), ("rasttk_local", FUNCTIONS_RASTTK_LOCAL))
            if s in srcs)
    else:       # every reference read as its RASTtk (local) record, and no BV-BRC voter
        out = f"RASTtk (local) names only: {FUNCTIONS_RASTTK_LOCAL}" + (
            f"; and {FUNCTIONS_SEED}" if "seed" in srcs else "")
    if entry_content is not None and not vote_applied(entry_content):
        return out
    return out + ("; a string that names several functions is split into its single functions, "
                  f"one feature each, {SPELLING}" if CV.content_key_of(content) == "role" else
                  "; one feature per string")


def string_probability_text(content, pfunc_meta, entry_pfunc=None, entry_content=None):
    """P.probability_description for a function-string build. pfunc_meta is pricing_meta()'s
    stamp, which must be the pricing the content stamp names (ValueError otherwise)."""
    key, pricing = CV.content_key_of(content), CV.content_pricing_of(content)
    if entry_content is not None and not vote_applied(entry_content):
        return f"{P.KN_DESCRIPTION} (the union genome: the consensus vote was not applied)"
    check_pricing(content, pfunc_meta)
    base = (f"consensus vote's q for its {STRING_UNIT[key]} (the identity-weighted share of the "
            f"voting 16S neighbours whose annotation carries it)")
    if pricing == "q":
        return f"the {base}, at every selection size"
    import pfunc_strings as PS
    text = PS.probability_description(pfunc_meta, entry_pfunc, base_description=base,
                                      content=content, entry_content=entry_content)
    if (entry_pfunc or {}).get("applied"):
        text += "; replaced initial values are kept in provenance 'probability_initial'"
    return text


def string_estimator_tag(content, entry_pfunc, entry_content):
    """probability_estimator_tag for a genome of a function-string build."""
    if not vote_applied(entry_content):
        return "k/n (union genome: the vote was not applied)"
    pricing = CV.content_pricing_of(content)
    if pricing == "q":
        return "the vote's q"
    if (entry_pfunc or {}).get("n1_uniform"):
        return f"1.0 (n = 1: no {pricing}, --e3-n1 off)"
    if (entry_pfunc or {}).get("applied"):
        return pricing
    return f"the vote's q ({pricing} not applied: {(entry_pfunc or {}).get('reason')})"[:200]


def function_annotation_text(content, entry_content, genomes=None):
    """ws metadata 'function_annotation' of one genome of a function-string build: whose
    annotation its functions come from, with the SEED-annotated share when it has one.
    `genomes`: its built references (manifest entry 'genomes'), for genome_sources."""
    only = "BV-BRC PATRIC (RASTtk) only"
    if CV.content_sources_of(content) == ("bvbrc",):
        return only
    if "rasttk_local" in CV.content_sources_of(content):
        return rasttk_annotation_text(entry_content, only, genomes, content)
    if not vote_applied(entry_content):
        return f"{only} (union genome: the vote was not applied)"
    kept = entry_content["n_kept_by_source"]
    if not kept.get("seed"):
        return f"{only} (no SEED-annotated genome among this ASV's voting neighbours)"
    return (f"BV-BRC PATRIC (RASTtk) and SEED server; SEED-annotated voting neighbours: "
            f"{kept['seed']} of {sum(kept.values())}; functions with a SEED gene id: "
            f"{entry_content['n_values_from_seed_relatives']} of {entry_content['n_functions']}")


def rasttk_annotation_text(entry_content, only, genomes=None, content=None):
    """function_annotation_text for a build that reads RASTtk (local) records."""
    reps = rasttk_reps_of(entry_content)
    rep_text = (f"; references read as their RASTtk (local) names: {len(reps)}" if reps else "")
    both = ("BV-BRC PATRIC (RASTtk) and RASTtk (local)"
            if "bvbrc" in genome_sources(content, entry_content, genomes) else "RASTtk (local) only")
    if not vote_applied(entry_content):
        return (f"{only if not reps else both} (union genome: the vote was not applied)"
                f"{rep_text}")
    kept = entry_content["n_kept_by_source"]
    n_rtl = (entry_content["n_values_from_rasttk_local_relatives"]
             + entry_content["n_values_from_rasttk_local_reps"])
    if not kept.get("rasttk_local") and not reps:
        return f"{only} (no RASTtk (local)-named genome among this ASV's voting neighbours)"
    return (f"{both}; RASTtk (local)-named voting neighbours: "
            f"{kept.get('rasttk_local', 0)} of {sum(kept.values())}{rep_text}; functions with a "
            f"RASTtk (local) gene id: {n_rtl} of {entry_content['n_functions']}, "
            f"{entry_content['n_values_kmer_v1']} of them kmer_v1 names")


def string_ontology_event(content, commit):
    """(method, description) of the RAST ontology event of a voted function-string genome."""
    key, by = CV.content_key_of(content), annotated_by_text(CV.content_sources_of(content))
    return (f"PrGR synthetic genome: consensus vote on the {STRING_UNITS[key]} of the ASV's "
            f"16S-matched neighbour genomes, as annotated by {by}; only functions that won the vote",
            f"term keys are the {STRING_UNIT[key]}s carried in feature.functions"
            + (f", {SPELLING}" if key == "role" else "") + "; prFBA " + commit)


def union_genome_ontology_event(commit, rasttk_reps=()):
    """(method, description) for an ASV of a function-string build that kept the union genome:
    whole BV-BRC strings of its references, whatever sources the build's vote accepted, or, for
    the references the build read as their RASTtk (local) record (`rasttk_reps`), its names."""
    if rasttk_reps:
        return ("PrGR synthetic genome: union of the functions of the selected 16S-matched "
                "reference genomes, BV-BRC (PATRIC) annotation, or RASTtk (local) names for "
                f"{', '.join(rasttk_reps)} (the consensus vote was not applied)",
                "term keys are the BV-BRC (PATRIC, RASTtk) and RASTtk (local) function strings "
                "carried in feature.functions; prFBA " + commit)
    return ("PrGR synthetic genome: union of the BV-BRC (PATRIC) annotation functions of the "
            "selected 16S-matched reference genomes (the consensus vote was not applied)",
            "term keys are the BV-BRC (PATRIC, RASTtk) function strings carried in "
            "feature.functions; prFBA " + commit)


def count_by_source_text(counts):
    """'3 (2 BV-BRC, 1 SEED-annotated)' for {'bvbrc': 2, 'seed': 1}; '0' for none."""
    names = {"bvbrc": "BV-BRC", "seed": "SEED-annotated", "rasttk_local": "RASTtk (local)-named"}
    got = {s: int(n) for s, n in (counts or {}).items() if n}
    return str(sum(got.values())) + (
        " (" + ", ".join(f"{got[s]} {names[s]}" for s in sorted(got)) + ")" if got else "")


def selection_key_text(gene_data):
    """What follows 'P3 gene tie-break' when the selection's gene sets were function strings: the
    manifest's gene_data word says so ('functions:role', '+overlay=rasttk_local' when the
    re-annotated genomes were selected on their RASTtk (local) names). '' for 'bvbrc' (the PGFam
    sets)."""
    gd = str(gene_data)
    if not gd.startswith("functions:"):
        return ""
    word = "+".join(t for t in gd.split("+") if not t.startswith(("overlay=", "rasttk_steps=")))
    return (f" on {word} gene sets"
            + (" (RASTtk (local) names for the genomes BV-BRC left almost unnamed)"
               if "+overlay=rasttk_local" in gd else ""))


def check_pricing(content, pfunc_meta):
    """ValueError unless `pfunc_meta` is the stamp of the pricing a function-string build's
    content stamp names, so that no text describes a probability by another estimator."""
    key, pricing = CV.content_key_of(content), CV.content_pricing_of(content)
    m = pfunc_meta or {}
    got = ("q" if m.get("estimator") == "q" else f"{m.get('estimator')}[{m.get('key')}]")
    if got != pricing or m.get("key") != key:
        raise ValueError(f"the content stamp names the pricing {pricing!r} on the {key!r} key, but "
                         f"the pricing stamp is {m.get('estimator_id')!r} (key {m.get('key')!r})")


def pricing_meta(man_meta):
    """The stamp of what priced a build's features. For a union or PGFam-vote build it is the
    manifest's _meta['pfunc'], unchanged. A function-string build is priced by the vote itself
    or by --content-pricing, and its _meta['pfunc'] only says that the PGFam estimator was off
    ('kn'): the stamp is content_meta['pricing_estimator'] (E3 on the build's key), or one that
    says 'the vote's q'. ValueError when the manifest's stamps disagree."""
    man_meta = man_meta or {}
    content, pfunc = man_meta.get("content"), man_meta.get("pfunc")
    if not is_string_build(content):
        return pfunc
    if CV.content_pricing_of(content) == "q":
        out = {"estimator": "q", "estimator_id": CV.Q_PRICING_ID, "key": CV.content_key_of(content),
               "gating_rule": (pfunc or {}).get("gating_rule")}
    else:
        out = (man_meta.get("content_meta") or {}).get("pricing_estimator")
    check_pricing(content, out)
    return out


def ncbi_taxon_ids(taxon_id, merged=None):
    """(ncbi, bvbrc_retired) for a selected genome's taxon id as the selection recorded it (the
    BV-BRC genome-id prefix). When NCBI retired that id (merged.dmp), ncbi is its CURRENT id and
    bvbrc_retired the recorded id; otherwise ncbi is the recorded id unchanged and bvbrc_retired
    None (so a genome whose id is not retired uploads exactly as before). (None, None) for no id.
    `merged`: a {retired: current} map; None (the default) reads the dump's with
    require_merged_map(), which refuses ('[upload] REFUSED ... Nothing was uploaded.') when no
    dump or no merged.dmp is found. No dump is read for no id or one that is not an integer."""
    if taxon_id is None:
        return None, None
    if merged is None and NT.as_taxid(taxon_id) is not None:
        merged = require_merged_map()
    cur = NT.current_taxid(taxon_id, merged)
    if cur is None or cur == NT.as_taxid(taxon_id):
        return taxon_id, None
    return cur, taxon_id


def retired_taxon_text(genome_id, ncbi, bvbrc):
    """The notes sentence of an anchor that BV-BRC files under a retired NCBI taxon id."""
    return (f"NCBI taxon id {ncbi} (taxon_assignments 'ncbi', ws metadata anchor_ncbi_taxon_id) is "
            f"the current id of the anchor genome {genome_id}, which BV-BRC files under taxon id "
            f"{bvbrc} (ws metadata anchor_bvbrc_taxon_id), an id NCBI retired and merged into "
            f"{ncbi} (NCBI taxdump merged.dmp).")


TAXON_IDS_TEXT = ("selected[].taxon_id is the BV-BRC taxon id as the selection recorded it (the "
                  "genome-id prefix); selected[].ncbi_taxon_id_current, given only where NCBI "
                  "retired that id, is its current NCBI id (NCBI taxdump merged.dmp)")


def require_merged_map(gdir=None):
    """{retired NCBI taxon id: current id} from the dump's merged.dmp (ncbi_taxdump.taxdump_paths:
    PRGR_TAXDUMP_DIR, else this tree's root, else the live prFBA tree), read by main() after the
    build's own gates and before any token or network use, and by the object builders when they
    are given no map. A dump without merged.dmp (or no dump) refuses the upload (SystemExit:
    exit status 1): the taxon ids uploaded must be current ones. `gdir`, when given, prefixes
    the message as in the uploader's other refusals."""
    try:
        return NT.load_merged(NT.taxdump_paths()[2])
    except (NT.TaxdumpNotFound, NT.MergedDmpMissing) as exc:
        where = f"{gdir}: " if gdir else ""
        raise SystemExit(f"[upload] REFUSED: {where}{exc}. The genomes' NCBI taxon ids "
                         f"(taxon_assignments 'ncbi', anchor_ncbi_taxon_id) must be current ones, "
                         f"and BV-BRC still files some genomes under ids NCBI retired. "
                         f"Nothing was uploaded.")


def to_kbase_genome(g, *, asv, sel, man, commit, keep_extra_keys=True, pfunc_meta=None,
                    annotation=None, dataset=DEFAULT_DATASET, content=None, merged=None):
    """pfunc_meta: the build manifest's _meta['pfunc'] (None for builds made before E3, or
    estimator 'kn': the probability text is then the original k/n sentence, unchanged), or for a
    function-string build the stamp pricing_meta() returns.
    annotation: the manifest's _meta['annotation'] (BV-BRC PATRIC-only builds); None for a
    build made before it, whose functions mix PATRIC and RefSeq and are described so.
    dataset: the dataset the ASV comes from, as named in the notes.
    content: the manifest's _meta['content'] (None for a union build: the text is unchanged; a
    consensus-vote stamp names the vote in the method and the notes, a function-string one also
    its key, its annotation sources and its relatives).
    merged: the {retired: current} NCBI taxon-id map (main passes require_merged_map's; None reads
    the dump's through require_merged_map, which refuses without one):
    taxon_assignments 'ncbi' is the anchor's current id, and an anchor filed under a retired id
    gets one more notes sentence naming both ids (ncbi_taxon_ids)."""
    g = copy.deepcopy(g)
    for k in ("assembly_ref", "taxon_ref"):
        if k in g and not g[k]:
            g.pop(k)
    ts = now_kbase()
    # the vote texts apply to THIS genome only when the vote was applied to it (manifest entry
    # 'content'); an ASV where a vote build fell back to the union genome (D6, an error) is
    # described as the union genome it is
    m_content = (man or {}).get("content")
    vote_on = is_vote_build(content) and vote_applied(m_content)
    strings = is_string_build(content)
    fdesc = (string_functions_text(content, m_content or {}, (man or {}).get("genomes"))
             if strings else
             P.functions_description(annotation_meta(annotation)))
    if not g.get("ontology_events"):
        if strings:
            method, desc = (string_ontology_event(content, commit) if vote_on else
                            union_genome_ontology_event(commit, rasttk_reps_of(m_content)))
        elif P.is_bvbrc_only_build(annotation_meta(annotation)) and vote_on:
            method = ("prFBA synthetic genome: consensus vote over the BV-BRC (PATRIC) annotation "
                      "PGFams of the ASV's 16S-matched neighbour genomes (donor genomes' functions), "
                      "plus the selected reference genomes' PGFam-less functions")
            desc = ("term keys are the BV-BRC (PATRIC, RASTtk) function strings carried in "
                    "feature.functions; prFBA " + commit)
        elif P.is_bvbrc_only_build(annotation_meta(annotation)):
            method = ("prFBA synthetic genome: union of the BV-BRC (PATRIC) annotation functions of the "
                      "selected 16S-matched reference genomes")
            desc = ("term keys are the BV-BRC (PATRIC, RASTtk) function strings carried in "
                    "feature.functions; prFBA " + commit)
        else:
            method = ("prFBA synthetic genome: union of the BV-BRC genome_feature CDS products (PATRIC "
                      "and imported RefSeq annotations) of the selected 16S-matched reference genomes")
            desc = ("term keys are the function strings carried in feature.functions (BV-BRC PATRIC "
                    "and RefSeq products; build made before the BV-BRC-only rule); prFBA " + commit)
        g["ontology_events"] = [{"id": "RAST", "method": method,
                                 "method_version": commit, "timestamp": ts,
                                 "description": desc}]
    ev = len(g["ontology_events"]) - 1
    for coll in ("features", "cdss", "non_coding_features", "mrnas"):
        for f in g.get(coll) or []:
            _fix_ontology(f, ev)
            if coll == "features":
                inf = [x for x in (f.get("inference_data") or []) if x.get("category") != "prFBA"]
                for k in PRFBA_FEATURE_KEYS:
                    if k in f:
                        inf.append({"category": "prFBA", "type": k, "evidence": str(f[k])})
                if inf:
                    f["inference_data"] = inf
            if not keep_extra_keys:
                for k in PRFBA_FEATURE_KEYS:
                    f.pop(k, None)
    selected = sel.get("selected") or []
    anchor = selected[0] if selected else {}
    srcs = ", ".join(f"{s.get('genome_id')} ({s.get('organism')}, id={s.get('identity')}, {s.get('role')})" for s in selected)
    if vote_on and strings:
        from_text = (f"{gene_content_text(content)}: {srcs}. Relatives that carry voted functions "
                     f"the references do not: "
                     f"{count_by_source_text(m_content['source_relatives_by_source'])}.")
    elif vote_on:
        donors = f" Donor genomes of voted families: {m_content.get('n_donor_genomes')}."
        from_text = f"{gene_content_text(content)}: {srcs}.{donors}"
    elif is_vote_build(content):
        from_text = (f"{UNION_SOURCES_TEXT} (consensus vote not applied: "
                     f"{(m_content or {}).get('reason')}): {srcs}.")
    else:
        from_text = f"{UNION_SOURCES_TEXT}: {srcs}."
    if strings:
        what = "PrGR"
        ptext = string_probability_text(content, pfunc_meta, (man or {}).get("pfunc"), m_content or {})
        carries = ("functions + RAST ontology + the gene id and family aliases of each function's "
                   "source gene only"
                   + (" (a SEED gene id has no 'fig|')"
                      if vote_on and m_content["source_relatives_by_source"].get("seed") else "")
                   + (" (a RASTtk (local) gene id has no 'fig|' and no family alias)"
                      if (vote_on and m_content["source_relatives_by_source"].get("rasttk_local"))
                      or rasttk_reps_of(m_content) else ""))
    else:
        what = "prFBA"
        ptext = P.probability_description(pfunc_meta, (man or {}).get("pfunc"), content=content,
                                          entry_content=m_content)
        carries = "functions + RAST ontology + PATRIC/PGFam aliases only"
    g["notes"] = (f"{what} synthetic genome for 16S ASV {asv} ({dataset}). Built by prFBA commit "
                  f"{commit} from {from_text} Tier={sel.get('tier')}, best identity={sel.get('best_identity')}, "
                  f"flags={sel.get('flags')}. Functions: {fdesc}. Feature.probability = {ptext} "
                  f"(also in inference_data category=prFBA). No sequences: {carries}.")
    ncbi, bvbrc = ncbi_taxon_ids(anchor.get("taxon_id"), merged)
    if bvbrc is not None:        # a retired BV-BRC taxon id only: other notes unchanged
        g["notes"] += " " + retired_taxon_text(anchor.get("genome_id"), ncbi, bvbrc)
    if ncbi is not None:
        g["taxon_assignments"] = {"ncbi": str(ncbi)}
    g.setdefault("warnings", [])
    return g


def is_e3_build(pfunc_meta):
    """True for a build whose manifest _meta.pfunc names the E3 estimator. Only those builds
    get the extra 'feature_probability' / 'probability_estimator' provenance, so a k/n build
    (or one made before E3) uploads exactly as before."""
    return bool(pfunc_meta) and pfunc_meta.get("estimator") == P.ESTIMATOR_NAME


def probability_estimator_tag(entry_pfunc, entry_content=None):
    """Short ws-metadata value: which estimator set THIS genome's feature probabilities.
    entry_content: the ASV's manifest 'content' summary in a vote build (None otherwise). E3
    prices every selection size since 2026-12-17, so a vote genome E3 did not price kept the
    vote's initial p. Since 2026-12-30 (--e3-n1 off, the builders' default) a genome built from
    one source genome is not priced by E3: '1.0 (n = 1)' again."""
    pf = entry_pfunc or {}
    if pf.get("n1_uniform"):
        return "1.0 (n = 1: no E3, --e3-n1 off)"
    if pf.get("applied"):
        return "E3"
    if entry_content and entry_content.get("applied"):
        return f"vote initial p (E3 not applied: {P.vote_e3_reason(pf.get('reason'))})"[:200]
    return f"k/n (E3 not applied: {pf.get('reason')})"[:200]


def ws_meta(asv, sel, man, commit, rel_ab, pfunc_meta=None, annotation=None, content=None,
            relatives=None, gene_data="bvbrc", merged=None):
    """relatives: {genome id: 'bvbrc' or 'seed'}, the source relatives of a function-string
    build's genome (the feature gate's result). gene_data: the manifest's word for the gene sets
    the selection's tie-break read ('bvbrc' = the PGFam sets of every released build).
    merged: the {retired: current} NCBI taxon-id map (None: the dump's, as in to_kbase_genome):
    anchor_ncbi_taxon_id is the anchor's current id; anchor_bvbrc_taxon_id (the raw BV-BRC id) is
    added only when that id is retired."""
    selected = sel.get("selected") or []
    anchor = selected[0] if selected else {}
    ncbi, bvbrc = ncbi_taxon_ids(anchor.get("taxon_id"), merged)
    m = {
        "asv": asv, "prFBA_commit": commit[:12],
        "selection": f"exact-tie dedup union + P3 gene tie-break{selection_key_text(gene_data)} "
                     "(select_references.DEFAULT_KNOBS)"
                     + (" + species-count domain filter" if sel.get("domain_filter") else ""),
        "tier": str(sel.get("tier")), "best_identity": str(sel.get("best_identity")),
        "asv_len": str(sel.get("asv_len")), "rel_abundance": str(rel_ab),
        "n_source_genomes": str(len(selected)),
        "source_genomes": "|".join(str(s.get("genome_id")) for s in selected)[:800],
        "anchor_genome": str(anchor.get("genome_id")), "anchor_organism": str(anchor.get("organism"))[:200],
        "anchor_identity": str(anchor.get("identity")), "anchor_ncbi_taxon_id": str(ncbi),
        # a retired BV-BRC taxon id only (ncbi above is then its current id): others unchanged
        **({"anchor_bvbrc_taxon_id": str(bvbrc)} if bvbrc is not None else {}),
        "consensus_family": str(sel.get("consensus_family")),
        "flags": ",".join(sel.get("flags") or [])[:800],
        "n_features": str(man.get("n_features")),
        "n_equivalent_genomes": str(man.get("n_equivalent_genomes")),
        "midas_taxonomy": (json.dumps(sel.get("midas_taxonomy")) if not isinstance(sel.get("midas_taxonomy"), str)
                           else sel.get("midas_taxonomy"))[:800],
    }
    dom = sel.get("domain_filter")
    if dom:                               # domain-filtered selections only
        m["domain_filter"] = (f"{dom.get('decision')}: domain {dom.get('domain')}, "
                              f"{dom.get('species_bacteria')} bacterial / "
                              f"{dom.get('species_archaea')} archaeal species, "
                              f"{dom.get('hits_dropped')} of {dom.get('hits_in')} hits dropped")[:800]
    strings = is_string_build(content)
    if strings:                           # function-string builds only
        check_pricing(content, pfunc_meta)
        m["probability_estimator"] = string_estimator_tag(
            content, (man or {}).get("pfunc"), (man or {}).get("content"))
        m["n_source_relatives"] = str(len(relatives or {}))
        m["source_relatives"] = "|".join(sorted(relatives or {}))[:800] or None
        m["seed_annotated_relatives"] = "|".join(
            sorted(g for g, s in (relatives or {}).items() if s == "seed"))[:800] or None
        if "rasttk_local" in CV.content_sources_of(content):   # those builds only
            m["rasttk_local_relatives"] = "|".join(
                sorted(g for g, s in (relatives or {}).items() if s == "rasttk_local"))[:800] or None
            m["rasttk_local_references"] = "|".join(
                rasttk_reps_of((man or {}).get("content")))[:800] or None
    elif is_e3_build(pfunc_meta):         # E3 builds only: k/n uploads keep their metadata
        m["probability_estimator"] = probability_estimator_tag(
            (man or {}).get("pfunc"), (man or {}).get("content") if is_vote_build(content) else None)
    if is_vote_build(content):            # vote builds only: union uploads keep their metadata
        mc = (man or {}).get("content") or {}
        m["gene_content"] = (f"consensus vote ({content})" if mc.get("applied") else
                             f"union (vote not applied: {mc.get('reason')})")[:800]
    if strings:
        m["function_annotation"] = function_annotation_text(content, (man or {}).get("content"),
                                                            (man or {}).get("genomes"))
    elif P.is_bvbrc_only_build(annotation_meta(annotation)):   # stamped builds only
        m["function_annotation"] = "BV-BRC PATRIC (RASTtk) only"
    return {k: v for k, v in m.items() if v not in (None, "None")}


def string_builder_options(content, gene_data):
    """The builder flags of a function-string build, as its manifest declares them."""
    out = f"--content-key {CV.content_key_of(content)}"
    sources = CV.content_sources_of(content)
    if sources != ("bvbrc",):
        out += f" --content-sources {'+'.join(sources)}"
    steps = CV.content_rasttk_steps_of(content)
    if steps is not None and steps != CV.RASTTK_STEPS_DEFAULT:
        out += f" --content-rasttk-steps {'+'.join(steps)}"
    if CV.content_near_empty_of(content) != CV.NEAR_EMPTY_DEFAULT:
        out += f" --content-near-empty {CV.content_near_empty_of(content)}"
    # always named: the builders' default for a function-string key is e3 since 2026-12-30 and
    # was q before, so a flag left out would describe another build to a reader of either era
    out += f" --content-pricing {'q' if CV.content_pricing_of(content) == 'q' else 'e3'}"
    if CV.content_pricing_of(content) != "q":
        # always named for an E3-priced build: the default is off since 2026-12-30, on before
        out += f" --e3-n1 {CV.content_e3_n1_of(content)}"
    if selection_key_text(gene_data):
        out += f" --selection-key {gene_data[len('functions:'):].split('+')[0]}"
    return out


def pgfam_vote_builder_options(pfunc_meta):
    """The builder flags of a PGFam vote build, as its manifest _meta['pfunc'] declares them:
    '--content-key pgfam' and its --pfunc, with --e3-n1 when E3 priced it. All are named: since
    2026-12-30 a vote build with no --content-key is the role vote and --e3-n1 defaults to off,
    so a bare '--content vote' describes another build (write_mapping_provenance
    .build_method_text prints the same text)."""
    pfm = pfunc_meta or {}
    out = "--content-key pgfam" + {P.ESTIMATOR_NAME: " --pfunc e3", "kn": " --pfunc kn"}.get(
        pfm.get("estimator"), "")
    if pfm.get("estimator") == P.ESTIMATOR_NAME:
        out += f" --e3-n1 {P.e3_n1_of(pfm)}"
    return out


def relative_external_data(gid, source):
    """The KBase ExternalDataUnit of one source relative of a function-string genome."""
    what = "relative that carries voted functions the reference genomes do not (consensus vote): "
    if source == "bvbrc":
        return {"resource_name": "BV-BRC", "resource_url": "https://www.bv-brc.org",
                "data_id": gid, "data_url": f"https://www.bv-brc.org/view/Genome/{gid}",
                "description": what + "its BV-BRC PATRIC features carry functions of this genome"}
    if source == "rasttk_local":
        return {"resource_name": "BV-BRC", "resource_url": "https://www.bv-brc.org",
                "data_id": gid, "data_url": f"https://www.bv-brc.org/view/Genome/{gid}",
                "description": what + "RASTtk (local) names of its BV-BRC PATRIC CDS proteins, not "
                               f"BV-BRC's, carry functions of this genome (gene ids '{gid}.peg.*')"}
    return {"resource_name": "SEED server", "resource_url": SEED_URL, "data_id": gid,
            "description": what + "its SEED server annotation (GenomeAnnotation, protein route), "
                           f"not BV-BRC's, carries functions of this genome (gene ids '{gid}.*')"}


def ws_provenance(asv, sel, prov, commit, hits_path, sel_path, gdir, pfunc_meta=None,
                  annotation=None, content=None, entry_content=None, donor_genomes=None,
                  relatives=None, gene_data="bvbrc", merged=None, genomes=None):
    """pfunc_meta: the manifest _meta['pfunc']; for an E3 build it is recorded as
    method_params[0]['feature_probability'] (estimator, parameters, gating rule, code sha256
    and git state, counts). A k/n build's provenance is unchanged. annotation: the manifest
    _meta['annotation']; a BV-BRC PATRIC-only build records it as
    method_params[0]['function_annotation'] and says so in the description.
    content / entry_content / donor_genomes (consensus-vote builds only): the manifest
    _meta['content'] stamp, the ASV's manifest 'content' summary and its provenance
    'donor_genomes'. When the vote was applied to this genome, its donor genomes (whose BV-BRC
    PATRIC features the object holds) are listed in method_params[0]['donor_genomes'] and, the
    ones that are not selected reps, in external_data (role 'donor genome of voted families');
    method_params[0]['gene_content_applied'] says whether the vote was applied.
    relatives (function-string builds only): {genome id: 'bvbrc' or 'seed'}, the genome's source
    relatives; listed with their annotation in method_params[0]['source_relatives'] and in
    external_data, a SEED-annotated one under the SEED server. gene_data: the manifest's own word
    for the gene sets behind the selection's P3 tie-break.
    merged: the {retired: current} NCBI taxon-id map (None: the dump's, as in to_kbase_genome):
    a selected genome whose recorded taxon_id NCBI retired also gets 'ncbi_taxon_id_current', and
    then method_params[0]['taxon_ids'] says which is which; nothing changes for other genomes."""
    selected = sel.get("selected") or []
    strings = is_string_build(content)
    knobs = ((prov.get("stages") or {}).get("3_selection") or {}).get("knobs") or {}
    rtl_reps = set(rasttk_reps_of(entry_content))
    ext = [{"resource_name": "BV-BRC", "resource_url": "https://www.bv-brc.org",
            "data_id": str(s.get("genome_id")), "data_url": f"https://www.bv-brc.org/view/Genome/{s.get('genome_id')}",
            "description": f"source reference genome: {s.get('organism')}; 16S identity={s.get('identity')}, "
                           f"coverage={s.get('coverage')}, role={s.get('role')}, confidence={s.get('confidence')}"
                           + ("; its functions are RASTtk (local) names of its BV-BRC PATRIC CDS "
                              "proteins, not BV-BRC's" if str(s.get("genome_id")) in rtl_reps else "")}
           for s in selected]
    gitinfo = (prov.get("pipeline") or {}).get("git") or {}
    taxon_ids = [ncbi_taxon_ids(s.get("taxon_id"), merged) for s in selected]
    out = [{
        "time": now_kbase(), "service": "prFBA", "service_ver": commit,
        "method": "gpu_align.py --full -> select_references (exact-tie dedup union + P3) -> build_synthetic_genomes_parallel.py",
        "method_params": [{"asv": asv, "selection_knobs": knobs, "p3_gene_tiebreak": True, "gene_data": gene_data,
                           "alignment_scoring": ((prov.get("stages") or {}).get("1_alignment") or {}).get("scoring"),
                           "tier": sel.get("tier"), "best_identity": sel.get("best_identity"),
                           "flags": sel.get("flags"), "selected": [
                               {**{k: s.get(k) for k in ("genome_id", "organism", "taxon_id", "identity",
                                                         "coverage", "role", "confidence", "est_genes",
                                                         "gene_set_empty")},
                                **({"ncbi_taxon_id_current": cur} if retired is not None else {})}
                               for s, (cur, retired) in zip(selected, taxon_ids)]}],
        "script": "upload_kbase_genomes.py", "script_ver": commit, "script_command_line": " ".join(sys.argv),
        "description": f"{'PrGR' if strings else 'prFBA'} 16S ASV -> reference-genome -> synthetic-genome "
                       f"mapping; {'prFBA ' if strings else ''}commit {commit} "
                       f"({gitinfo.get('commit_date')}); repo {gitinfo.get('remote')}",
        "external_data": ext,
        "custom": {"alignment_hits": hits_path, "selection_audit": sel_path,
                   "mapping_provenance": os.path.join(gdir, "mapping_provenance.json"),
                   "per_asv_provenance": os.path.join(gdir, "provenance", f"{asv}.json"),
                   "genome_json": os.path.join(gdir, f"{asv}.json")},
    }]
    if any(r is not None for _c, r in taxon_ids):   # a retired BV-BRC taxon id only
        out[0]["method_params"][0]["taxon_ids"] = TAXON_IDS_TEXT
    dom = sel.get("domain_filter")
    if dom:                     # domain-filtered selections only: other provenance unchanged
        out[0]["method"] = out[0]["method"].replace(
            "select_references (exact-tie dedup union + P3)",
            "select_references --domain-filter species (exact-tie dedup union + P3)")
        out[0]["method_params"][0]["domain_filter"] = {
            **{k: v for k, v in dom.items() if k != "dropped_hits"},
            "dropped_genome_ids": [str(h.get("genome_id")) for h in dom.get("dropped_hits") or []],
            "rule": S.DOMAIN_FILTER_RULE}
    if strings:
        check_pricing(content, pfunc_meta)
        out[0]["method_params"][0]["feature_probability"] = (
            pfunc_meta if vote_applied(entry_content) else
            # the union genome of a function-string build: its pricing covers vote genomes only
            {**P.estimator_metadata(mode="kn"),
             "gating_rule": "k/n: the union genome (the consensus vote was not applied: "
                            f"{(entry_content or {}).get('reason')})"})
    elif is_e3_build(pfunc_meta):
        fp = pfunc_meta
        if is_vote_build(content) and not (entry_content or {}).get("applied"):
            # the vote fell back to the union genome: it was priced as in a union build, so its
            # provenance carries the union gating rule, not the run's vote one (a copy: the
            # run-level pfunc_meta is shared by every object; review 2026-12-17)
            fp = {**pfunc_meta, "gating_rule": P.gating_rule_text(
                pfunc_meta.get("min_n", P.MIN_N), None, P.e3_n1_of(pfunc_meta))}
        out[0]["method_params"][0]["feature_probability"] = fp
    if is_vote_build(content):
        out[0]["method"] += (f" --content vote {string_builder_options(content, gene_data)}"
                             if strings else
                             f" --content vote {pgfam_vote_builder_options(pfunc_meta)}"
                             ) + " (consensus_vote.py)"
        out[0]["method_params"][0]["gene_content"] = content
        applied = vote_applied(entry_content)
        out[0]["method_params"][0]["gene_content_applied"] = (
            True if applied else f"no: union genome ({(entry_content or {}).get('reason')})")
        if strings:
            rel = dict(sorted((relatives or {}).items()))
            out[0]["method_params"][0].update({
                "content_key": CV.content_key_of(content),
                "content_sources": list(CV.content_sources_of(content)),
                "source_relatives": [{"genome_id": g, "annotation": s} for g, s in rel.items()]})
            if "rasttk_local" in CV.content_sources_of(content):
                out[0]["method_params"][0]["rasttk_local_references"] = sorted(rtl_reps)
            reps = {str(s.get("genome_id")) for s in selected}
            # a reference that is its own relative is listed again only for its SEED annotation
            ext.extend(relative_external_data(g, s) for g, s in rel.items()
                       if s != "bvbrc" or g not in reps)
        elif applied:
            donors = [str(g) for g in (donor_genomes or [])]
            out[0]["method_params"][0]["donor_genomes"] = donors
            reps = {str(s.get("genome_id")) for s in selected}
            ext.extend({"resource_name": "BV-BRC", "resource_url": "https://www.bv-brc.org",
                        "data_id": g, "data_url": f"https://www.bv-brc.org/view/Genome/{g}",
                        "description": "donor genome of voted families (consensus vote): its "
                                       "BV-BRC PATRIC features carry functions of this genome"}
                       for g in donors if g not in reps)
    if strings:                 # this genome's own sources, not every one the build declares
        out[0]["method_params"][0]["function_annotation"] = GS.annotation_stamp(
            genome_sources(content, entry_content or {}, genomes))
        out[0]["description"] += "; functions: " + string_functions_text(content, entry_content or {},
                                                                         genomes)
    elif P.is_bvbrc_only_build(annotation_meta(annotation)):
        out[0]["method_params"][0]["function_annotation"] = annotation
        out[0]["description"] += "; functions: " + P.FUNCTIONS_BVBRC
    return out


# --------------------------------------------------------------------------- upload
def save_batch(ws, ws_id, objs, log, keep_extra_keys, stats):
    """Save a batch; on failure bisect to isolate the offending object(s). An object whose extra
    feature keys are rejected is rebuilt without them from its batch entry, with the same inputs
    as main built it from (the NCBI taxon-id map 'merged' included)."""
    if not objs:
        return
    t0 = time.perf_counter()
    try:
        infos = ws.call("Workspace.save_objects", [{"id": ws_id, "objects": [o["obj"] for o in objs]}])
        dt_ = time.perf_counter() - t0
        for o, info in zip(objs, infos):
            log[o["asv"]] = {"name": info[1], "upa": f"{info[6]}/{info[0]}/{info[4]}", "type": info[2],
                             "size_bytes": info[9], "saved_at": info[3]}
        stats["n"] += len(objs); stats["bytes"] += sum(o["nbytes"] for o in objs); stats["calls"] += 1
        mb = sum(o["nbytes"] for o in objs) / 1e6
        print(f"[upload] +{len(objs)} ({mb:.0f} MB in {dt_:.0f}s, {mb/max(dt_,1e-6):.1f} MB/s) "
              f"total={stats['n']}", flush=True)
    except Exception as exc:
        msg = str(exc)
        if len(objs) > 1:
            print(f"[upload] batch of {len(objs)} failed ({msg[:160]}); bisecting", flush=True)
            h = len(objs) // 2
            save_batch(ws, ws_id, objs[:h], log, keep_extra_keys, stats)
            save_batch(ws, ws_id, objs[h:], log, keep_extra_keys, stats)
        else:
            o = objs[0]
            if keep_extra_keys and ("dditional" in msg or "not allowed" in msg or "unexpected" in msg.lower()):
                print(f"[upload] {o['asv']}: extra feature keys rejected -> retrying with them stripped", flush=True)
                o2 = dict(o); o2["obj"] = dict(o["obj"]); o2["obj"]["data"] = to_kbase_genome(
                    o["raw"], asv=o["asv"], sel=o["sel"], man=o["man"], commit=o["commit"], keep_extra_keys=False,
                    pfunc_meta=o.get("pfunc_meta"), annotation=o.get("annotation"),
                    content=o.get("content"),
                    dataset=o.get("dataset", DEFAULT_DATASET), merged=o.get("merged"))
                stats["stripped"] += 1
                return save_batch(ws, ws_id, [o2], log, False, stats)
            log[o["asv"]] = {"error": msg[:2000]}
            stats["failed"] += 1
            print(f"[upload] FAILED {o['asv']}: {msg[:300]}", flush=True)


def require_committed_vote_build(content, prov, gdir, dry_run=False):
    """Refuse (SystemExit) a real upload of a consensus-vote build whose mapping_provenance.json
    does not record a clean git state (pipeline.git.clean is True): its commit becomes every
    object's prFBA_commit metadata and provenance service_ver / script_ver, which cannot be
    corrected in KBase without new versions (review 2026-12-17: a build from the uncommitted
    port would cite 19ea8ac, which holds none of it). A --dry-run only warns; a union build (no
    content stamp) is not checked, so its uploads are unchanged. Commit (and push) the code,
    then rebuild and rerun write_mapping_provenance.py."""
    if not is_vote_build(content):
        return
    git = ((prov or {}).get("pipeline") or {}).get("git") or {}
    if git.get("clean") is True and git.get("commit"):
        return
    dirty = git.get("uncommitted_pipeline_changes") or []
    msg = (f"[upload] {gdir} is a consensus-vote build made from code that is not committed "
           f"(mapping_provenance.json pipeline.git: commit {git.get('commit_short') or git.get('commit')!r}, "
           f"clean {git.get('clean')!r}, {len(dirty)} uncommitted pipeline file(s)"
           + (f": {', '.join(dirty[:8])}{' ...' if len(dirty) > 8 else ''}" if dirty else "")
           + "). KBase would record that commit as the code of every object. Commit and push the "
           "code, rebuild, rerun write_mapping_provenance.py, then upload.")
    if dry_run:
        print(msg.replace("[upload]", "[upload] WARNING (dry run; a real upload is refused):"))
        return
    raise SystemExit(msg + " Nothing was uploaded.")


def require_bvbrc_only_build(man_meta, gdir):
    """Refuse (SystemExit with a message, exit status 1) a build whose manifest _meta lacks the
    BV-BRC PATRIC-only annotation stamp (pfunc_estimator.ANNOTATION_STAMP): every build made at
    or before prFBA 3ce12d0 merged BV-BRC's PATRIC and imported RefSeq features. main() calls it
    before reading the token or contacting KBase, so nothing is uploaded or logged."""
    if P.is_bvbrc_only_build(man_meta):
        return
    raise SystemExit(
        f"[upload] REFUSED: {gdir} is not a BV-BRC PATRIC-only build (manifest _meta.annotation = "
        f"{(man_meta or {}).get('annotation')!r}, expected {P.ANNOTATION_STAMP!r}). It was made at "
        f"or before prFBA 3ce12d0 and its genomes merge PATRIC and RefSeq features; prFBA uploads "
        f"BV-BRC (PATRIC) annotations only. Rebuild it (deployment_d100/README.md section 10). "
        f"Nothing was uploaded.")


def require_declared_sources(man_meta, gdir):
    """The STAMP GATE: returns the annotation sources this build may hold, or refuses it
    (SystemExit, exit status 1) before any token or network use. A union or PGFam-vote build is
    BV-BRC only and must carry that stamp (require_bvbrc_only_build, unchanged). A
    function-string build declares its sources in its content stamp; its annotation stamp must be
    genome_source's for exactly those sources, and content_meta.annotation_sources must list the
    same ones."""
    man_meta = man_meta or {}
    content, stamp = man_meta.get("content"), man_meta.get("annotation")
    refused = f"[upload] REFUSED: {gdir}: "
    try:
        strings = is_string_build(content)
        declared = CV.content_sources_of(content) if strings else ("bvbrc",)
        pricing_meta(man_meta)
    except ValueError as exc:
        raise SystemExit(f"{refused}{exc}. Nothing was uploaded.")
    stamped = GS.sources_of_stamp(stamp)
    if stamped in (None, ("bvbrc",)):
        require_bvbrc_only_build(man_meta, gdir)      # refuses every stamp but BV-BRC's own
    listed = ((man_meta.get("content_meta") or {}).get("annotation_sources") or {}).get("accepted")
    if stamped != declared or (strings and tuple(sorted(listed or ())) != declared):
        raise SystemExit(
            f"{refused}its stamps disagree about whose annotation it holds: _meta.annotation says "
            f"{'+'.join(stamped)}, _meta.content declares {'+'.join(declared)}"
            + (f", content_meta.annotation_sources lists {listed}" if strings else
               " (only a function-string vote, --content-key role or string, can use other sources)")
            + ". Rebuild it. Nothing was uploaded.")
    return declared


def _patric_id_owner(pid):
    """'fig|294.71.peg.2281' -> 'fig|294.71.' (the genome a PATRIC id belongs to, for messages)."""
    if not isinstance(pid, str) or not pid.startswith("fig|"):
        return repr(pid)
    parts = pid[4:].split(".")
    return "fig|" + ".".join(parts[:2]) + "." if len(parts) >= 3 else pid


def patric_id_violations(genome, source_ids):
    """Check one built genome object against the BV-BRC-own rule: every feature (and CDS,
    non-coding feature, mRNA) carries at least one ['PATRIC_id', id] alias and every such id
    starts with 'fig|<g>.' (pfunc_estimator.patric_id_prefix) for a g in source_ids. Returns
    {n_checked, n_bad, missing, empty, foreign: {'fig|<owner>.': n}, examples: [...]}; n_bad = 0
    means it passes."""
    prefixes = tuple(P.patric_id_prefix(g) for g in source_ids)
    n_checked = n_bad = missing = empty = 0
    foreign, examples = Counter(), []
    for coll in GATE_COLLECTIONS:
        for f in genome.get(coll) or ():
            n_checked += 1
            pids = [a[1] for a in (f.get("aliases") or ())
                    if isinstance(a, (list, tuple)) and len(a) >= 2 and a[0] == "PATRIC_id"]
            why = []
            if not pids:
                missing += 1
                why.append("no PATRIC_id")
            for pid in pids:
                if not isinstance(pid, str) or not pid:
                    empty += 1
                    why.append(f"PATRIC_id {pid!r}")
                elif not (prefixes and pid.startswith(prefixes)):
                    foreign[_patric_id_owner(pid)] += 1
                    why.append(pid)
            if why:
                n_bad += 1
                if len(examples) < GATE_EXAMPLES:
                    examples.append(f"{coll}/{f.get('id')}: {', '.join(why)}")
    return {"n_checked": n_checked, "n_bad": n_bad, "missing": missing, "empty": empty,
            "foreign": dict(foreign), "examples": examples}


def _gene_id_owner(source, gid):
    """The genome a gene id belongs to, as its prefix (for messages): _patric_id_owner for a
    BV-BRC id, 'bin.27.peg.4' -> 'bin.27.' for a SEED one; the id itself when it has neither
    shape."""
    if source == "bvbrc" or gid.startswith(GS.FIG):
        return _patric_id_owner(gid)
    parts = gid.rsplit(".", 2)
    return f"{parts[0]}." if len(parts) == 3 else repr(gid)


def check_entry_content(content, entry_content):
    """ValueError unless a function-string build's manifest entry holds what the texts of its
    genome are written from: whether the vote made it ('applied', true, or false with its
    'reason'), that the vote was this build's ('rule_id' is the manifest's _meta.content), and
    for a voted genome the counts by annotation source. The gate asks before the upload starts,
    so no text describes a genome by another vote and none fails after part of the build is
    saved."""
    c = entry_content if isinstance(entry_content, dict) else {}
    if not isinstance(c.get("applied"), bool) or not (c["applied"] or c.get("reason")):
        raise ValueError("the manifest entry's 'content' does not say whether the vote made this "
                         "genome ('applied', and the 'reason' when it did not)")
    if c.get("rule_id") != content:
        raise ValueError(f"the manifest entry was made by {c.get('rule_id')!r}, not by this "
                         f"build's vote (_meta.content {content!r})")
    absent = [k for k, t in (("n_kept_by_source", dict), ("source_relatives_by_source", dict),
                             ("n_values_from_seed_relatives", int), ("n_functions", int))
              if c["applied"] and not isinstance(c.get(k), t)]
    if "rasttk_local" in (CV.content_sources_of(content) or ()):
        # a build that reads RASTtk (local) records counts what they gave, and names the
        # references it read as such a record (applied or not: the union genome is theirs too)
        absent += [k for k, t in (("n_values_from_rasttk_local_relatives", int),
                                  ("n_values_from_rasttk_local_reps", int))
                   if c["applied"] and not isinstance(c.get(k), t)]
    if "rasttk_local" in (CV.content_sources_of(content) or ()):
        # the features warned as kmer_v1 names: the vote's count, or the union genome's
        # (mark_weak_rasttk), which the feature gate compares with the genome
        if not isinstance(c.get("n_values_kmer_v1"), int):
            absent.append("n_values_kmer_v1")
        reps = c.get("rasttk_local_reps")
        if not (isinstance(reps, list) and all(isinstance(g, str) and g for g in reps)):
            absent.append("rasttk_local_reps")
    if CV.content_near_empty_of(content) == "drop":
        # a build that leaves near-empty relatives out counts what it left out, so the per-genome
        # texts and the run report cannot be written from a build that did not record it
        absent += [k for k, t in (("n_refused_near_empty", int), ("n_near_empty_reps", int))
                   if c["applied"] and not isinstance(c.get(k), t)]
    if absent:
        raise ValueError(f"the manifest entry's 'content' does not count its source relatives by "
                         f"annotation source (no usable {', '.join(absent)})")


def gene_id_violations(genome, genomes, relatives, sources, rasttk_reps=()):
    """patric_id_violations for a function-string build: every feature (and CDS, non-coding
    feature, mRNA) names at least one gene of a source genome (genome_source.gene_ids), and every
    gene it names is, under its own annotation's convention (genome_source.gene_owner), a
    gene of a genome this ASV lists: BV-BRC genes of `genomes` (the built references) and
    `relatives`, and SEED genes of `relatives` only, since a reference's own features are read
    from its BV-BRC dict. RASTtk (local) genes (a build that reads those records) belong to the
    references in `rasttk_reps` (provenance 'rasttk_local_reps': read as their RASTtk (local)
    record, so none of their BV-BRC genes may be there) and to `relatives`.
    `sources`: the annotation sources the build declares; a gene of any
    other annotation is a violation ('undeclared') even when the genome is listed.
    Returns patric_id_violations' fields plus undeclared {source: n} and, as {genome id: number
    of 'features' that carry one of its genes}, bvbrc_genomes (BV-BRC genes), seed_relatives
    (SEED genes) and rasttk_local_genomes (RASTtk (local) genes), and kmer_v1_warned, the
    'features' carrying the kmer_v1 warning. The warning (WEAK_WARNING) is a violation on an
    entry that names no RASTtk (local) gene of a listed genome (only such a name can be a kmer_v1
    one), and on a CDS whose feature (parent_gene) does not carry it, or the reverse."""
    rtl = set(rasttk_reps)
    warned = {ft.get("id"): WEAK_WARNING in (ft.get("warnings") or ())
              for ft in genome.get("features") or ()}
    listed = {"bvbrc": {*(set(genomes) - rtl), *relatives}, "seed": set(relatives),
              "rasttk_local": {*rtl, *relatives}}
    held = {s: Counter() for s in GS.SOURCES}
    n_checked = n_bad = missing = empty = weak = 0
    foreign, undeclared, examples = Counter(), Counter(), []
    for coll in GATE_COLLECTIONS:
        for f in genome.get(coll) or ():
            n_checked += 1
            is_weak = WEAK_WARNING in (f.get("warnings") or ())
            if coll == "features" and is_weak:
                weak += 1
            ids, why, owners = GS.gene_ids(f), [], set()
            if not ids:
                missing += 1
                why.append("no gene id")
            for source, gid in ids:
                if not isinstance(gid, str) or not gid:
                    empty += 1
                    why.append(f"{source} gene id {gid!r}")
                    continue
                if source not in sources:
                    undeclared[source] += 1
                    why.append(f"{gid} ({source}, not declared)")
                    continue
                own = GS.gene_owner(gid, source)
                if own in listed[source]:
                    owners.add((source, own))
                else:
                    foreign[_gene_id_owner(source, gid)] += 1
                    why.append(gid)
            if coll == "features":
                for source, own in owners:
                    held[source][own] += 1
            if is_weak and not any(src == "rasttk_local" for src, _own in owners):
                why.append("the kmer_v1 warning on an entry with no RASTtk (local) gene id")
            parent = f.get("parent_gene") if coll == "cdss" else None
            if parent is not None and parent in warned and warned[parent] != is_weak:
                why.append(f"the kmer_v1 warning {'only' if is_weak else 'not'} on the CDS of "
                           f"feature {parent}")
            if why:
                n_bad += 1
                if len(examples) < GATE_EXAMPLES:
                    examples.append(f"{coll}/{f.get('id')}: {', '.join(why)}")
    return {"n_checked": n_checked, "n_bad": n_bad, "missing": missing, "empty": empty,
            "foreign": dict(foreign), "undeclared": dict(undeclared),
            "bvbrc_genomes": dict(held["bvbrc"]), "seed_relatives": dict(held["seed"]),
            "rasttk_local_genomes": dict(held["rasttk_local"]), "kmer_v1_warned": weak,
            "examples": examples}


def relatives_by_source(genome, genomes, relatives, held, entry_content, rasttk_reps=()):
    """{relative: 'bvbrc', 'seed' or 'rasttk_local'} of one voted function-string genome, from its
    gene ids (`held`: gene_id_violations' result; a relative with no SEED or RASTtk (local) gene
    is a BV-BRC one), checked against what the builder counted from the annotation records
    (manifest entry 'content', which check_entry_content passed). ValueError, so that no text
    names a wrong source, when they differ, when a listed relative gave the genome no gene, or
    when a relative that is no reference gave genes of both annotations (the vote reads one record
    per relative). With RASTtk (local) records (a build that declares them): the features with
    such a gene id must be the counted ones (relatives', and `rasttk_reps`'), no genome may give
    both BV-BRC and RASTtk (local) genes (a reference included), and the features warned as
    kmer_v1 names must be the counted ones."""
    bvbrc, seed = held["bvbrc_genomes"], held["seed_relatives"]
    rtl = held.get("rasttk_local_genomes") or {}
    want, n_want = (entry_content["source_relatives_by_source"],
                    entry_content["n_values_from_seed_relatives"])
    out = {g: "seed" if g in seed else "rasttk_local" if g in rtl else "bvbrc" for g in relatives}
    got = Counter(out.values())
    if got != Counter({s: int(n) for s, n in want.items() if n}):
        raise ValueError(f"the gene ids show source relatives {dict(got)}, the manifest counts "
                         f"{dict(want)}")
    if sum(seed.values()) != n_want:
        raise ValueError(f"{sum(seed.values())} features carry a SEED gene id, the manifest counts "
                         f"{n_want}")
    if "n_values_from_rasttk_local_relatives" in entry_content:
        from_rel = sum(n for g, n in rtl.items() if g in relatives and g not in rasttk_reps)
        from_reps = sum(n for g, n in rtl.items() if g in rasttk_reps)
        if (from_rel, from_reps) != (entry_content["n_values_from_rasttk_local_relatives"],
                                     entry_content["n_values_from_rasttk_local_reps"]):
            raise ValueError(f"{from_rel} + {from_reps} features carry a RASTtk (local) gene id of "
                             f"a relative + a reference, the manifest counts "
                             f"{entry_content['n_values_from_rasttk_local_relatives']} + "
                             f"{entry_content['n_values_from_rasttk_local_reps']}")
        if held.get("kmer_v1_warned") != entry_content["n_values_kmer_v1"]:
            raise ValueError(f"{held.get('kmer_v1_warned')} features carry the kmer_v1 warning, "
                             f"the manifest counts {entry_content['n_values_kmer_v1']} kmer_v1 names")
    elif rtl:
        raise ValueError(f"it holds RASTtk (local) genes of {', '.join(sorted(rtl)[:3])}, but its "
                         f"manifest entry counts none")
    mixed = sorted(g for g in rtl if g in bvbrc)
    if mixed:
        raise ValueError(f"it holds BV-BRC and RASTtk (local) genes of the same genome(s) "
                         f"{', '.join(mixed[:3])}")
    silent = sorted(g for g in out if g not in seed and g not in bvbrc and g not in rtl)
    if silent:
        raise ValueError(f"no feature holds a gene of its listed source relative(s) "
                         f"{', '.join(silent[:3])}")
    both = sorted(g for g in out if g in seed and g in bvbrc and g not in genomes)
    if both:
        raise ValueError(f"it holds BV-BRC and SEED genes of the same relative(s) "
                         f"{', '.join(both[:3])}")
    n = len(genome.get("features") or ())
    if n != entry_content["n_functions"]:
        raise ValueError(f"it has {n} features, the manifest counts "
                         f"{entry_content['n_functions']} functions")
    return out


def _read_source_relatives(gdir, asv):
    """provenance/{asv}.json 'source_relatives' of a voted function-string genome: the genomes
    whose records gave it a function its references do not carry. ValueError when the list is
    absent, or when the file also names donor genomes, which this vote does not have."""
    with open(os.path.join(gdir, "provenance", f"{asv}.json"), "rb") as fh:
        prov = _json_bytes(fh.read())
    rel = prov.get("source_relatives")
    if not (isinstance(rel, list) and all(isinstance(g, str) and g for g in rel)):
        raise ValueError("no source-relative list ('source_relatives')")
    if prov.get("donor_genomes"):
        raise ValueError("'donor_genomes' is not empty, but a function-string vote has no donors")
    return rel


# the warning a kmer_v1-named feature carries (consensus_vote._new_feature, mark_weak_rasttk)
WEAK_WARNING = CV._fs().WEAK_FUNCTION_WARNING


def _read_rasttk_reps(gdir, asv):
    """provenance/{asv}.json 'rasttk_local_reps' (a build that reads RASTtk (local) records): the
    built references it read as such a record. ValueError when absent or malformed."""
    with open(os.path.join(gdir, "provenance", f"{asv}.json"), "rb") as fh:
        prov = _json_bytes(fh.read())
    reps = prov.get("rasttk_local_reps")
    if not (isinstance(reps, list) and all(isinstance(g, str) and g for g in reps)):
        raise ValueError("no list of references read as RASTtk (local) records ('rasttk_local_reps')")
    return reps


def check_string_genome(genome, genomes, relatives, sources, entry_content):
    """The feature gate for one parsed genome of a function-string build: gene_id_violations,
    after every listed genome passed genome_source.classify (a reference must be a BV-BRC genome,
    a relative a genome of a declared source), plus 'relatives' {genome id: source} when nothing
    is wrong. {'error': ...} when it cannot be checked."""
    refused = [a.reason for a in ([GS.classify(g) for g in genomes]
                                  + [GS.classify(g, allow=sources) for g in relatives]) if not a.ok]
    if refused:
        return {"error": f"it lists a genome this build cannot use: {'; '.join(refused[:3])}"}
    rtl_reps = rasttk_reps_of(entry_content)
    if rtl_reps and ("rasttk_local" not in sources or not set(rtl_reps) <= set(genomes)):
        return {"error": f"its manifest entry names references read as RASTtk (local) records "
                         f"({', '.join(rtl_reps[:3])}) that are not its references, or a build "
                         f"that does not declare rasttk_local"}
    res = gene_id_violations(genome, genomes, relatives, sources, rtl_reps)
    if not res["n_bad"] and vote_applied(entry_content):
        try:
            res["relatives"] = relatives_by_source(genome, genomes, relatives, res, entry_content,
                                                   rtl_reps)
        except ValueError as exc:
            return {"error": str(exc)}
    elif not res["n_bad"] and "rasttk_local" in sources:
        # the union genome: RASTtk (local) genes only of the references read as such records
        # (gene_id_violations' lists) and none of their BV-BRC genes, and as many features warned
        # as kmer_v1 names as the builder's mark_weak_rasttk counted (which of them, only the
        # records know; gene_id_violations refuses a warning on any other gene)
        mixed = sorted(g for g in res["rasttk_local_genomes"] if g in res["bvbrc_genomes"])
        if mixed:
            return {"error": f"it holds BV-BRC and RASTtk (local) genes of the same genome(s) "
                             f"{', '.join(mixed[:3])}"}
        want = entry_content.get("n_values_kmer_v1")
        if res["kmer_v1_warned"] != want:
            return {"error": f"{res['kmer_v1_warned']} features carry the kmer_v1 warning, the "
                             f"manifest counts {want} (union genome)"}
    return res


def _read_source_genomes(gdir, asv, with_donors=False):
    """provenance/{asv}.json 'genomes' (the built source genomes of the ASV); with_donors:
    (genomes, donor_genomes) (a consensus-vote build's donors; [] when absent)."""
    with open(os.path.join(gdir, "provenance", f"{asv}.json"), "rb") as fh:
        prov = _json_bytes(fh.read())
    g = prov.get("genomes") if isinstance(prov, dict) else None
    if not with_donors:
        return g
    d = prov.get("donor_genomes") if isinstance(prov, dict) else None
    return g, (d if isinstance(d, list) else [])


def _donor_genomes(gdir, asv, content, entry):
    """provenance/{asv}.json 'donor_genomes' of a PGFam-vote build's ASV where the vote was
    applied (None otherwise: union builds and fallback genomes read nothing, and a
    function-string vote has no donors)."""
    if is_string_build(content) or not (
            is_vote_build(content) and ((entry or {}).get("content") or {}).get("applied")):
        return None
    return _read_source_genomes(gdir, asv, with_donors=True)[1]


def check_built_genome(job):
    """The feature gate for one built ASV: job = (gdir, asv, manifest entry 'genomes' or None),
    then True for a PGFam-vote build (its donors' ids pass too), or, for a function-string build,
    False and (declared sources, _meta.content, manifest entry 'content' or None).
    Returns (asv, result): result is patric_id_violations' dict (check_string_genome's for a
    function-string build) plus 'sources', or
    {'error': ...} when the genome cannot be checked (no provenance source list, a list that
    differs from the manifest entry's, or an unreadable genome file); an error refuses the build
    too. Top-level, so a process pool can run it."""
    gdir, asv, man_genomes = job[:3]
    allow_donors = len(job) > 3 and bool(job[3])
    declared, content, entry_content = job[4] if len(job) > 4 else (None, None, None)
    donors, relatives = [], []
    if declared is not None:
        try:
            check_entry_content(content, entry_content)
        except ValueError as exc:
            return asv, {"error": str(exc)}
    try:
        if allow_donors:
            srcs, donors = _read_source_genomes(gdir, asv, with_donors=True)
        else:
            srcs = _read_source_genomes(gdir, asv)
        if declared is not None and vote_applied(entry_content):
            relatives = _read_source_relatives(gdir, asv)
        if declared is not None and "rasttk_local" in declared:
            got = _read_rasttk_reps(gdir, asv)
            if got != list(rasttk_reps_of(entry_content)):
                raise ValueError(f"'rasttk_local_reps' {got} differs from the manifest entry's "
                                 f"{list(rasttk_reps_of(entry_content))}")
    except (OSError, ValueError) as exc:
        return asv, {"error": f"provenance/{asv}.json unreadable ({type(exc).__name__}: {exc})"}
    if not (isinstance(srcs, list) and srcs and all(isinstance(g, str) and g for g in srcs)):
        return asv, {"error": f"provenance/{asv}.json has no source-genome list ('genomes')"}
    if man_genomes is not None and list(man_genomes) != srcs:
        return asv, {"error": f"provenance/{asv}.json 'genomes' differs from the manifest entry's"}
    try:
        with open(os.path.join(gdir, f"{asv}.json"), "rb") as fh:
            raw = fh.read()
        genome = _json_bytes(raw)
    except (OSError, ValueError) as exc:
        return asv, {"error": f"{asv}.json unreadable ({type(exc).__name__}: {exc})"}
    if declared is not None:
        res = check_string_genome(genome, srcs, relatives, declared, entry_content)
        if res.get("error"):
            return asv, res
    else:
        res = patric_id_violations(genome, srcs + [g for g in donors
                                                   if isinstance(g, str) and g and g not in srcs])
    res["sources"] = len(srcs)
    if allow_donors:
        res["donors"] = len(donors)
    res["sha256"] = hashlib.sha256(raw).hexdigest()   # the --new-version stamp (same pass)
    return asv, res


def require_own_patric_ids(gdir, manifest, workers=8, log=print, return_digests=False):
    """The FEATURE GATE: refuse (SystemExit, exit status 1) a build in which any built genome
    holds a feature whose PATRIC_id is missing, empty, or not 'fig|<g>.' for one of that ASV's
    source genomes (check_built_genome; every 'built' manifest entry, whatever --limit or the
    workspace already holds). The genomes are streamed one file at a time, by `workers`
    processes (serially for small builds). main() calls it after require_bvbrc_only_build and
    before reading the token or contacting KBase, so a refused build uploads and logs nothing.
    Returns {n_genomes, n_checked} when every genome passes, plus 'digests' {asv: sha256 of
    {asv}.json} with return_digests (the --new-version stamp, from the same read).
    A consensus-vote build (manifest _meta['content'] 'VOTE|...') also accepts the PATRIC ids of
    each ASV's donor genomes (provenance 'donor_genomes'); any other build is gated on its
    source genomes only, exactly as before. A function-string build is gated on the genomes AND
    the annotation sources it declares (check_string_genome), and the result gains 'relatives'
    {asv: {genome id: 'bvbrc', 'seed' or 'rasttk_local'}} for the texts of the genomes the vote
    made."""
    content = (manifest.get("_meta") or {}).get("content")
    strings = is_string_build(content)
    declared = CV.content_sources_of(content) if strings else None
    vote = is_vote_build(content) and not strings
    jobs = [(gdir, a, (e.get("genomes") if isinstance(e.get("genomes"), list) else None))
            + ((True,) if vote else (False, (declared, content, e.get("content"))) if strings else ())
            for a, e in manifest.items()
            if not a.startswith("_") and isinstance(e, dict) and e.get("status") == "built"]
    t0 = time.perf_counter()
    if workers and workers > 1 and len(jobs) >= 4 * workers:
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
            results = list(ex.map(check_built_genome, jobs, chunksize=8))
    else:
        results = [check_built_genome(j) for j in jobs]
    bad = [(a, r) for a, r in results if r.get("error") or r.get("n_bad")]
    src_keys = "'genomes' + 'donor_genomes'" if vote else "'genomes'"
    n_checked = sum(r.get("n_checked", 0) for _, r in results)
    if bad:
        lines = []
        for a, r in bad[:20]:
            if r.get("error"):
                lines.append(f"  {a}: cannot be checked: {r['error']}")
                continue
            kinds = []
            if r["foreign"]:
                kinds.append("another genome's id " + ", ".join(
                    f"{k} x{v}" for k, v in sorted(r["foreign"].items(), key=lambda kv: -kv[1])[:5]))
            if r["empty"]:
                kinds.append(f"empty id x{r['empty']}")
            if r["missing"]:
                kinds.append(f"no {'gene id' if strings else 'PATRIC_id'} x{r['missing']}")
            if r.get("undeclared"):
                kinds.append("a gene id of an annotation the build does not declare " + ", ".join(
                    f"{k} x{v}" for k, v in sorted(r["undeclared"].items())))
            eg = f"; e.g. {'; '.join(r['examples'])}" if r["examples"] else ""
            lines.append(f"  {a}: {r['n_bad']} of {r['n_checked']} features/CDSs "
                         f"({'; '.join(kinds)}){eg}")
        more = f"\n  ... and {len(bad) - 20} more" if len(bad) > 20 else ""
        if strings:
            raise SystemExit(
                f"[upload] REFUSED: {len(bad)} of {len(jobs)} built genomes in {gdir} hold features "
                f"whose gene id is not a gene of a genome the build lists as a source of the ASV, "
                f"under an annotation it declares ({'+'.join(declared)}; provenance/<asv>.json "
                f"'genomes' + 'source_relatives' + 'rasttk_local_reps'; BV-BRC ids are "
                f"'fig|<g>.', SEED and RASTtk (local) ids '<g>.<type>.<n>'):\n" + "\n".join(lines)
                + more + "\nRebuild those ASVs; a build that is to hold SEED-annotated relatives is "
                "made with --content-sources bvbrc+seed, one that reads RASTtk (local) records "
                "with --content-sources bvbrc+rasttk_local. Nothing was uploaded.")
        raise SystemExit(
            f"[upload] REFUSED: {len(bad)} of {len(jobs)} built genomes in {gdir} hold features "
            f"whose PATRIC_id is not 'fig|<g>.' for one of the ASV's source genomes "
            f"(provenance/<asv>.json {src_keys}), i.e. not BV-BRC's own PATRIC annotation of a "
            f"source genome:\n" + "\n".join(lines) + more + "\nRebuild those ASVs with the "
            f"current builder (build_synthetic_genomes.bvbrc_only keeps a genome's own PATRIC ids "
            f"only, since 2026-11-13). Nothing was uploaded.")
    out = {"n_genomes": len(jobs), "n_checked": n_checked}
    if strings:
        out["relatives"] = {a: r["relatives"] for a, r in results if "relatives" in r}
        n_seed = [sum(r["seed_relatives"].values()) for _, r in results]
        n_rtl = [sum(r["rasttk_local_genomes"].values()) for _, r in results]
        log(f"[upload] feature gate: {len(jobs)} built genomes, {n_checked} features/CDSs, every "
            f"gene id is a listed source genome's own (declared sources {'+'.join(declared)}; "
            f"{sum(n_seed)} features of {sum(1 for n in n_seed if n)} genomes carry a SEED gene id"
            + (f"; {sum(n_rtl)} features of {sum(1 for n in n_rtl if n)} genomes a RASTtk (local) "
               f"gene id, {sum(r['kmer_v1_warned'] for _, r in results)} of them kmer_v1 names"
               if "rasttk_local" in declared else "")
            + f"; {time.perf_counter() - t0:.0f}s)")
    else:
        log(f"[upload] feature gate: {len(jobs)} built genomes, {n_checked} features/CDSs, every "
            f"PATRIC_id is a source genome's own ({time.perf_counter() - t0:.0f}s)")
    if return_digests:
        out["digests"] = {a: r["sha256"] for a, r in results}
    return out


# --------------------------------------------------------------------------- --new-version
def object_name(asv):
    """The workspace object name of an ASV's genome (the ASV id; an all-digit id gets 'ASV_')."""
    return asv if not asv.isdigit() else f"ASV_{asv}"


def upa_of(info):
    """object_info -> 'ws/obj/ver'."""
    return f"{info[6]}/{info[0]}/{info[4]}"


def build_id(man_meta, gdir):
    """A short label of the build for the ws metadata (informational: the resume stamp is the
    per-genome sha256). A consensus-vote build also names its gene-content rule, so two versions
    of one object are told apart by what their genes are, not only by the estimator (a union
    build's label is unchanged)."""
    sha = ((man_meta or {}).get("selection_stamp") or {}).get("sha256") or "?"
    est = (pricing_meta(man_meta) or {}).get("estimator_id") or "k/n"
    content = (man_meta or {}).get("content")
    tail = f"|{content}" if is_vote_build(content) else ""
    return f"{os.path.basename(gdir.rstrip('/'))}|selection sha256 {sha[:12]}|{est}{tail}"[:300]


def uploader_commit():
    """git short HEAD of this script's checkout, '+dirty' when this file differs from HEAD."""
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        head = subprocess.run(["git", "-C", here, "rev-parse", "--short", "HEAD"], capture_output=True,
                              text=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", here, "diff", "--quiet", "HEAD", "--",
                                os.path.basename(__file__)], capture_output=True).returncode != 0
    except (OSError, subprocess.CalledProcessError):
        return "unknown"
    return head + ("+dirty" if dirty else "")


def load_prior_objects(path):
    """The objects ('ws/obj', no version) an earlier upload recorded in its kbase_upload_log.json:
    with --new-version only these may receive a new version."""
    with open(path) as fh:
        prior = json.load(fh)
    out = {"/".join(str(e["upa"]).split("/")[:2]) for a, e in prior.items()
           if not a.startswith("_") and isinstance(e, dict) and e.get("upa")}
    if not out:
        raise SystemExit(f"[upload] REFUSED: --prior-upload-log {path} records no uploaded object. "
                         f"Nothing was uploaded.")
    return out


def plan_new_versions(asvs, digests, infos, prior_objs=None):
    """The --new-version plan for the built ASVs `asvs`. digests: {asv: sha256 of {asv}.json};
    infos: {name: object_info WITH metadata} of the latest version of every object in the
    workspace, any type (WS.object_infos). Returns a dict:
      done      {asv: 'ws/obj/ver'}  the latest version already carries this build's stamp
      todo      [asv]                to save (in asvs order): a new version of the same-named
                                     object, or a new object when the name is free
      prev      {asv: 'ws/obj/ver' or None}  for todo: the version it supersedes
      next_ver  {asv: int}           for todo: the version save_objects should return
      refusals  [str]                same-named objects that must not receive a version: not a
                                     KBaseGenomes.Genome, metadata 'asv' is not the ASV, or (with
                                     prior_objs) not an object the earlier upload recorded"""
    plan = {"done": {}, "todo": [], "prev": {}, "next_ver": {}, "refusals": []}
    for a in asvs:
        info = infos.get(object_name(a))
        if info is None:
            plan["todo"].append(a)
            plan["prev"][a], plan["next_ver"][a] = None, 1
            continue
        meta, here = info[10] or {}, upa_of(info)
        why = []
        if not str(info[2]).startswith(GENOME_TYPE + "-"):
            why.append(f"type {info[2]}")
        if meta.get("asv") != a:
            why.append(f"metadata asv {meta.get('asv')!r}")
        if not why and meta.get(STAMP_KEY) == digests[a]:
            plan["done"][a] = here       # this build's version (also an object this mode created)
            continue
        if prior_objs is not None and "/".join(here.split("/")[:2]) not in prior_objs:
            why.append("not an object recorded by --prior-upload-log")
        if why:
            plan["refusals"].append(f"{object_name(a)} -> {here}: {'; '.join(why)}")
        else:
            plan["todo"].append(a)
            plan["prev"][a], plan["next_ver"][a] = here, int(info[4]) + 1
    return plan


def stamp_new_version(obj, *, digest, build, prev, uploader):
    """Add the --new-version stamp to a save_objects ObjectSaveData (in place; returned): ws
    metadata STAMP_KEY / build_id / previous_version / uploader_commit, and the same in the
    provenance record (method_params[0] and custom)."""
    obj["meta"].update({STAMP_KEY: digest, "build_id": build,
                        "previous_version": prev or "none (new object)", "uploader_commit": uploader})
    p = obj["provenance"][0]
    p["method_params"][0][STAMP_KEY] = digest
    p.setdefault("custom", {}).update({STAMP_KEY: digest, "build_id": build,
                                       "previous_version": prev or "", "uploader_commit": uploader})
    if prev:
        p["description"] += (f"; saved as a new version of {prev}, the earlier upload of this ASV "
                             f"(objects referencing that version by ws/obj/ver still resolve to it)")
    return obj


def genomeset_for_name(ws, ws_id, name, gdir):
    """--new-version: the latest object_info of the object named `name` in ws_id, or None if the
    name is free. Refuses (SystemExit) when that object is not a KBaseSearch.GenomeSet made from
    this build dir (its metadata 'genome_dir'), so an earlier build's set, or any other object,
    never receives a version."""
    info = (ws.call("Workspace.get_object_info3", [{"objects": [{"wsid": ws_id, "name": name}],
                                                    "includeMetadata": 1, "ignoreErrors": 1}])
            or {}).get("infos", [None])[0]
    if info is None:
        return None
    if not (str(info[2]).startswith(GENOMESET_TYPE + "-") and (info[10] or {}).get("genome_dir") == gdir[:800]):
        raise SystemExit(f"[upload] REFUSED: workspace {ws_id} already holds {name!r} ({upa_of(info)}, "
                         f"{info[2]}, genome_dir {(info[10] or {}).get('genome_dir')!r}), not a GenomeSet "
                         f"made from {gdir}. Choose another --genomeset-name. Nothing was uploaded.")
    return info


def genomeset_elements(upas, sel):
    """GenomeSet elements {asv: {ref, metadata}} for {asv: 'ws/obj/ver'}."""
    elements = {}
    for a, ref in upas.items():
        s = sel.get(a, {}); sel_ = s.get("selected") or []
        elements[a] = {"ref": ref, "metadata": {
            "tier": str(s.get("tier")), "best_identity": str(s.get("best_identity")),
            "anchor_genome": str(sel_[0].get("genome_id")) if sel_ else "",
            "source_genomes": "|".join(str(x.get("genome_id")) for x in sel_)[:800],
            "rel_abundance": str(s.get("rel_ab"))}}
    return elements


def genomeset_description(man_meta, n_genomes, commit, gdir):
    """The default GenomeSet description (the codiffusion V4-V5 text), written from the manifest."""
    content, gene_data = man_meta.get("content"), man_meta.get("gene_data")
    strings = is_string_build(content)
    return (f"{'PrGR' if strings else 'prFBA'} synthetic genomes for the codiffusion bioreactor 16S "
            f"V4-V5 ASVs: {n_genomes} of "
            f"{man_meta.get('n_asvs')} ASVs ({man_meta.get('abstain')} abstained: no BV-BRC reference passed the selection "
            f"gates). prFBA commit {commit}; selection = exact-tie de-duplicated union + P3 gene tie-break"
            f"{selection_key_text(gene_data)}{S.domain_filter_text(S.domain_filter_mode(man_meta))}; "
            + (f"gene content = {gene_content_text(content)}; " if is_vote_build(content) else "")
            + "functions = "
            + (string_functions_text(content) if strings else P.functions_description(man_meta))
            + f"; see mapping_provenance.json / abstained_asvs.md in {gdir}.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome-dir", required=True)
    ap.add_argument("--ws-id", type=int, required=True)
    ap.add_argument("--selection", default=None, help="selection audit JSON (default: manifest _meta.selection)")
    ap.add_argument("--provenance", default=None, help="mapping_provenance.json (default: <genome-dir>/mapping_provenance.json)")
    ap.add_argument("--batch-mb", type=float, default=100.0)
    ap.add_argument("--batch-n", type=int, default=25)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--no-genomeset", action="store_true")
    ap.add_argument("--genomeset-name", default=None)
    ap.add_argument("--genomeset-description", default=None,
                    help="GenomeSet description (default: the codiffusion V4-V5 text)")
    ap.add_argument("--strip-extra-keys", action="store_true", help="drop the raw prFBA per-feature keys "
                    "(they are always duplicated into inference_data)")
    ap.add_argument("--gate-workers", type=int, default=8,
                    help="processes for the feature gate's pass over the build (default 8)")
    ap.add_argument("--dataset-label", default=DEFAULT_DATASET,
                    help=f"the dataset named in each genome's notes (default {DEFAULT_DATASET!r})")
    ap.add_argument("--new-version", action="store_true",
                    help="save each genome as a NEW VERSION of the same-named object; resume by the "
                         "build stamp (sha256 of {asv}.json) in the latest version's metadata")
    ap.add_argument("--prior-upload-log", default=None,
                    help="--new-version: the earlier upload's kbase_upload_log.json; only the objects "
                         "it records may receive a new version")
    args = ap.parse_args()
    if args.prior_upload_log and not args.new_version:
        ap.error("--prior-upload-log needs --new-version")
    nv = args.new_version

    gdir = os.path.abspath(args.genome_dir)
    manifest = json.load(open(os.path.join(gdir, "synthetic_genome_manifest.json")))
    man_meta = manifest.get("_meta", {})
    annotation = man_meta.get("annotation")  # None for builds made before the BV-BRC-only rule
    content = man_meta.get("content")        # None for a union build (every build before --content)
    require_declared_sources(man_meta, gdir)  # exits non-zero, before any token/network use
    pfunc_meta = pricing_meta(man_meta)      # None for builds made before E3 -> k/n text
    gene_data = man_meta.get("gene_data") or "not recorded in the manifest"
    gate = require_own_patric_ids(gdir, manifest, workers=args.gate_workers,   # likewise
                                  return_digests=nv)
    # after the build's own gates, still before any token/network use: the current NCBI ids of
    # retired ones (a dump without merged.dmp refuses, exit 1)
    merged = require_merged_map(gdir)
    digests = gate.get("digests") or {}
    relatives = gate.get("relatives") or {}  # function-string builds: {asv: {genome id: source}}
    prior_objs = load_prior_objects(args.prior_upload_log) if args.prior_upload_log else None
    sel_path = os.path.abspath(args.selection or man_meta["selection"])
    sel = json.load(open(sel_path)); sel_meta = sel.pop("_meta", {})
    hits_path = sel_meta.get("generated_from")
    prov_path = args.provenance or os.path.join(gdir, "mapping_provenance.json")
    prov = json.load(open(prov_path)) if os.path.exists(prov_path) else {}
    commit = ((prov.get("pipeline") or {}).get("git") or {}).get("commit") or "unknown"
    require_committed_vote_build(content, prov, gdir, dry_run=args.dry_run)   # before any token use
    built = [a for a in manifest if not a.startswith("_") and manifest[a].get("status") == "built"]
    gs_name = args.genomeset_name or f"codiffusion_synthetic_genomes_prFBA_{commit[:7]}"
    upl = uploader_commit() if nv else None
    bid = build_id(man_meta, gdir) if nv else None

    token = open(TOKEN_FILE).read().strip()
    ws = WS(token)
    info = ws.call("Workspace.get_workspace_info", [{"id": args.ws_id}])
    print(f"[ws] {info[1]} (id {info[0]}, owner {info[2]}, {info[8].get('narrative_nice_name')}) | prFBA {commit[:12]}")

    log_path = os.path.join(gdir, "kbase_upload_log.json")
    log = json.load(open(log_path)) if os.path.exists(log_path) else {}
    log["_meta"] = {"workspace_id": args.ws_id, "workspace_name": info[1], "prFBA_commit": commit,
                    "genome_dir": gdir, "selection_audit": sel_path, "started": log.get("_meta", {}).get("started") or now_kbase(),
                    "command": " ".join(sys.argv)}
    plan, gs_state = None, None
    if nv:
        log["_meta"].update({"mode": "new-version", "uploader_commit": upl, "build_id": bid,
                             "prior_upload_log": os.path.abspath(args.prior_upload_log) if args.prior_upload_log else None})
        infos = ws.object_infos(args.ws_id, None)     # every type: a same-named non-Genome is refused
        print(f"[ws] {sum(str(o[2]).startswith(GENOME_TYPE + '-') for o in infos.values())} Genome objects "
              f"already present ({len(infos)} objects, latest versions)")
        plan = plan_new_versions(built, digests, infos, prior_objs)
        if plan["refusals"]:
            raise SystemExit(f"[upload] REFUSED: {len(plan['refusals'])} same-named objects in workspace "
                             f"{args.ws_id} must not receive a new version:\n  " + "\n  ".join(plan["refusals"][:20])
                             + ("\n  ..." if len(plan["refusals"]) > 20 else "") + "\nNothing was uploaded.")
        if not args.no_genomeset:
            gs_state = genomeset_for_name(ws, args.ws_id, gs_name, gdir)   # refuses a foreign one
        for a in built:          # the log follows the workspace: verified stamps only
            if a in plan["done"]:
                log[a] = {"name": object_name(a), "upa": plan["done"][a], STAMP_KEY: digests[a], "verified": True}
            else:
                log.pop(a, None)
        todo = list(plan["todo"])
        n_ver = sum(1 for a in todo if plan["prev"][a])
        print(f"[plan] {len(built)} built genomes: {len(plan['done'])} already carry this build's stamp "
              f"(resume), {len(todo)} to save = {n_ver} new versions of existing objects + "
              f"{len(todo) - n_ver} new objects | build {bid} | uploader {upl}", flush=True)
    else:
        existing = ws.existing(args.ws_id, GENOME_TYPE)
        print(f"[ws] {len(existing)} Genome objects already present")
        for a, upa in existing.items():           # adopt anything already there (resume)
            if a in manifest and a not in log:
                log[a] = {"name": a, "upa": upa, "adopted": True}
        todo = [a for a in built if a not in existing and not (a in log and log[a].get("upa"))]
    if args.limit:
        todo = todo[:args.limit]
    print(f"[upload] {len(todo)} genomes to upload (batch <= {args.batch_mb} MB / {args.batch_n} objects)"
          + (" [DRY RUN]" if args.dry_run else ""), flush=True)

    stats = {"n": 0, "bytes": 0, "calls": 0, "failed": 0, "stripped": 0}
    batch, bsize, t_all = [], 0, time.perf_counter()
    keep = not args.strip_extra_keys
    dry = []
    for i, asv in enumerate(todo, 1):
        with open(os.path.join(gdir, f"{asv}.json"), "rb") as fh:
            b = fh.read()
        raw = json.loads(b)
        s = sel.get(asv, {}); m = manifest[asv]
        rel_ab = s.get("rel_ab")
        data = to_kbase_genome(raw, asv=asv, sel=s, man=m, commit=commit, keep_extra_keys=keep,
                               pfunc_meta=pfunc_meta, annotation=annotation, dataset=args.dataset_label,
                               content=content, merged=merged)
        name = object_name(asv)
        obj = {"type": GENOME_TYPE, "name": name, "data": data,
               "meta": ws_meta(asv, s, m, commit, rel_ab, pfunc_meta=pfunc_meta,
                               annotation=annotation, content=content,
                               relatives=relatives.get(asv), gene_data=gene_data, merged=merged),
               "provenance": ws_provenance(asv, s, prov, commit, hits_path, sel_path, gdir,
                                           pfunc_meta=pfunc_meta, annotation=annotation,
                                           content=content, entry_content=m.get("content"),
                                           donor_genomes=_donor_genomes(gdir, asv, content, m),
                                           relatives=relatives.get(asv), gene_data=gene_data,
                                           merged=merged, genomes=m.get("genomes"))}
        if nv:
            d = hashlib.sha256(b).hexdigest()
            if d != digests[asv]:           # the file changed after the gate read it
                log[asv] = {"error": f"{asv}.json changed after the feature gate (sha256 {d[:12]} != "
                                     f"{digests[asv][:12]}); not uploaded"}
                stats["failed"] += 1
                print(f"[upload] FAILED {asv}: {log[asv]['error']}", flush=True)
                continue
            stamp_new_version(obj, digest=d, build=bid, prev=plan["prev"][asv], uploader=upl)
        nbytes = len(json.dumps(data))
        if args.dry_run:
            if nv:
                prev = plan["prev"][asv]
                dry.append((asv, nbytes))
                print(f"[dry] {name} {nbytes/1e6:.1f} MB -> " + (
                    f"version {plan['next_ver'][asv]} of {'/'.join(prev.split('/')[:2])} (supersedes {prev})"
                    if prev else "new object, version 1"), flush=True)
                if len(dry) == 1:
                    print(f"[dry] example metadata ({name}): {obj['meta']}", flush=True)
            else:
                print(f"[dry] {name} {nbytes/1e6:.1f} MB meta={obj['meta']}")
            continue
        if batch and (bsize + nbytes > args.batch_mb * 1e6 or len(batch) >= args.batch_n):
            save_batch(ws, args.ws_id, batch, log, keep, stats)
            json.dump(log, open(log_path, "w"), indent=1)
            batch, bsize = [], 0
            el = time.perf_counter() - t_all
            print(f"[upload] {stats['n']}/{len(todo)} | {stats['bytes']/1e9:.2f} GB | {el/60:.1f} min | "
                  f"eta {el/max(stats['n'],1)*(len(todo)-stats['n'])/60:.0f} min | failed={stats['failed']}", flush=True)
        batch.append({"asv": asv, "obj": obj, "nbytes": nbytes, "raw": raw, "sel": s, "man": m, "commit": commit,
                      "pfunc_meta": pfunc_meta, "annotation": annotation, "dataset": args.dataset_label,
                      "content": content, "merged": merged})   # save_batch's stripped retry rebuilds
        bsize += nbytes
    if batch and not args.dry_run:
        save_batch(ws, args.ws_id, batch, log, keep, stats)
        json.dump(log, open(log_path, "w"), indent=1)
    print(f"[upload] done: saved={stats['n']} failed={stats['failed']} stripped_extra_keys={stats['stripped']} "
          f"calls={stats['calls']} {stats['bytes']/1e9:.2f} GB in {(time.perf_counter()-t_all)/60:.1f} min", flush=True)

    if args.dry_run:
        if nv and dry:
            sizes = sorted(n for _, n in dry)
            vers = Counter(plan["next_ver"][a] for a, _ in dry)
            print(f"[dry] would save {len(dry)} genomes, {sum(sizes)/1e9:.2f} GB (per genome MB: min "
                  f"{sizes[0]/1e6:.2f}, median {statistics.median(sizes)/1e6:.2f}, max {sizes[-1]/1e6:.2f}); "
                  f"versions to be created: {dict(sorted(vers.items()))}; already done: {len(plan['done'])}; "
                  f"failed: {stats['failed']}", flush=True)
        if nv and not args.no_genomeset:
            print(f"[dry] GenomeSet {gs_name!r}: " + (
                f"exists as {upa_of(gs_state)} (made from this build dir): reused if its refs match, else a new version"
                if gs_state else "new object") + f", {len(built)} elements whose refs would be the exact "
                f"ws/obj/ver of the saved versions; written only once every built genome is verified", flush=True)
            print(f"[dry] GenomeSet description: {args.genomeset_description}", flush=True)
        return

    upas = None
    if nv:                       # verify against the workspace, then the set is built from it
        plan2 = plan_new_versions(built, digests, ws.object_infos(args.ws_id, None), prior_objs)
        for a, u in plan2["done"].items():
            e = log.get(a) if isinstance(log.get(a), dict) and log[a].get("upa") == u else {}
            log[a] = {**e, "name": object_name(a), "upa": u, STAMP_KEY: digests[a], "verified": True,
                      **({"previous_version": plan["prev"][a]} if plan["prev"].get(a) else {})}
        json.dump(log, open(log_path, "w"), indent=1)
        missing = [a for a in built if a not in plan2["done"]]
        print(f"[verify] {len(plan2['done'])} of {len(built)} built genomes carry this build's stamp in "
              f"their latest version" + (f"; {len(missing)} do not (e.g. {missing[:3]})" if missing else ""),
              flush=True)
        if plan2["refusals"] or stats["failed"] or (missing and not args.limit):
            raise SystemExit(f"[upload] INCOMPLETE: failed={stats['failed']}, not verified={len(missing)}, "
                             f"refusals={len(plan2['refusals'])}; the GenomeSet was not written. Re-run to resume.")
        if missing:
            print(f"[upload] GenomeSet not written: {len(missing)} built genomes are not uploaded yet "
                  f"(--limit); re-run without --limit to finish", flush=True)
            return
        upas = plan2["done"]

    # ---- GenomeSet grouping every uploaded genome ----
    if args.no_genomeset:
        return
    if upas is None:
        upas = {a: e["upa"] for a, e in log.items() if not a.startswith("_") and e.get("upa")}
    elements = genomeset_elements(upas, sel)
    if not elements:
        return
    n_abst = man_meta.get("abstain")
    gs = {"description": (args.genomeset_description
                          or genomeset_description(man_meta, len(elements), commit, gdir)),
          "elements": elements}
    gs_prov = [{"time": now_kbase(), "service": "prFBA", "service_ver": commit, "method": "upload_kbase_genomes.py",
                "script": "upload_kbase_genomes.py", "script_ver": commit, "script_command_line": " ".join(sys.argv),
                "description": gs["description"], "input_ws_objects": [e["ref"] for e in elements.values()],
                "custom": {"mapping_provenance": prov_path, "selection_audit": sel_path, "alignment_hits": str(hits_path)}}]
    gs_meta = {"n_genomes": str(len(elements)), "n_asvs": str(man_meta.get("n_asvs")), "n_abstained": str(n_abst),
               "prFBA_commit": commit[:12], "genome_dir": gdir[:800]}
    if nv:
        gs_meta.update({"upload_mode": "new-version", "uploader_commit": upl, "build_id": bid})
        gs_prov[0]["custom"].update({"uploader_commit": upl, "build_id": bid})
        if gs_state is not None and ws.element_refs(upa_of(gs_state)) == {a: e["ref"] for a, e in elements.items()}:
            log["_genomeset"] = {"name": gs_state[1], "upa": upa_of(gs_state), "n_elements": len(elements),
                                 "reused": True}
            json.dump(log, open(log_path, "w"), indent=1)
            print(f"[upload] GenomeSet {gs_state[1]} -> {upa_of(gs_state)} already holds these "
                  f"{len(elements)} refs; not saved again", flush=True)
            return
    info = ws.call("Workspace.save_objects", [{"id": args.ws_id, "objects": [
        {"type": GENOMESET_TYPE, "name": gs_name, "data": gs, "meta": gs_meta, "provenance": gs_prov}]}])[0]
    log["_genomeset"] = {"name": info[1], "upa": f"{info[6]}/{info[0]}/{info[4]}", "n_elements": len(elements)}
    json.dump(log, open(log_path, "w"), indent=1)
    print(f"[upload] GenomeSet {info[1]} -> {log['_genomeset']['upa']} ({len(elements)} genomes)", flush=True)


if __name__ == "__main__":
    main()
