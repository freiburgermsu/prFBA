"""mag_pipeline.cluster: steps 8-9 (DESIGN.md section 9). The fragments that steps 6 and 7 left
unexplained are clustered by their top reference hits, and each large-enough cluster gets one
synthetic genome built from the references its members agree on.

Pool (step 8 input). From the run directory:
  * contigs (the unbinned contigs >= 1 kb of steps 6 and 7) that step 6 did not credit and step 7
    did not route to their own genome: the rows of recruit/contig_assignments.tsv whose status is
    not RECRUITED or CLUSTER_CREDIT (AMBIGUOUS, LOW_IDENTITY, LOW_COVERAGE, DECOY,
    REMOVED_RETURN_BLOCKED, COMP_COV_OUTLIER, UNCLASSIFIED stay in the pool) and whose
    fragments/routing.tsv row (matched by original contig id) does not have route 'own_genome';
    plus routing.tsv rows with no step-6 row (step 7's pool is the assembly minus the bins, so it
    can hold contigs step 6 did not list) unless routed 'own_genome'. fragments.py writes routes
    'own_genome' and 'pool'; any other value is counted (summary) and treated as not routed. A
    missing routing.tsv is an error unless --without-step7 (the floor L* is unset until the length
    study reports; the summary records it). Sequences come from run.json inputs 'assembly' (then
    'assembly_sub1kb') by original contig id (the part after the first '|'), or --contigs-fasta.
    A step 7 that did not route its whole pool (fragments/summary.json 'pilot', or pool.json
    n_sampled / routing.tsv rows < n_pool) is refused unless --allow-partial-step7 (recorded):
    its unrouted contigs would be clustered although a full step 7 might give them their own
    genome. A missing fragments/summary.json is recorded, not refused;
  * read pairs of recruit/read_assignments.parquet whose status is not RECRUITED or
    CLUSTER_CREDIT (read with pyarrow.compute one row group at a time). read_ordinal is the
    0-based index of the pair in run.json inputs reads1/reads2 (recruit.py: the raw pair ordinal);
    --reads1/--reads2 point elsewhere. A pair is one fragment of length len(mate1) + len(mate2).
    Step 6's read table holds the pairs with no mate on a binned contig, so pairs that assembled
    into pool contigs (or into contigs step 7 gave their own genome) are in the pool as well.
  Output fragment ids: contigs keep their step-6 (else step-7) names; read pairs are
  '<sample>__reads|<ordinal>'.

Top hits. minimap2 against REFDB with step 8's flags (CONTIG_MM_EXTRA / READ_MM_EXTRA: -c -N 1000 -p 0.2, i.e.
fragsearch.PRODUCTION_MM_EXTRA with -N raised from 50 to 1000 on 2026-12-10 and -p lowered from 0.5 to 0.2 on
2026-12-11, STEP8_N_CAP / STEP8_P, step 8 only) and a split index (-I 4G --split-prefix; DESIGN 11):
  * contigs: -x map-ont;
  * reads: -x sr plus --secondary=yes and --frag=no. minimap2 2.28's sr preset sets
    --secondary=no, so with the -c -N -p flags alone a read keeps only its primary alignment and its
    top-hit set is one genome (probe 2026-12-03: 4 genomes at 1-5% divergence -> 1 PAF row per
    mate without the flag, 3-4 with it; mag_read_lca's CPU backend passes it too). With adjacent
    '/1' '/2' names the sr preset's --frag=yes pairs the mates (SAM flags 65/129), so mates are
    mapped independently (--frag=no) and joined here by name: per genome, score = sum of both
    mates' aggregated AS, identity = (matches1 + matches2) / (aligned columns 1 + 2), where
    aligned columns exclude gaps (fragsearch.aggregate_blocks' identity since 2026-12-03 16:16
    CST; before that it was PAF col10 / col11, gaps included).
A PAF mapped elsewhere (refdb.poplar_script, for read-scale queries; --reads-paf/--contigs-paf
after --stop-after pool) is imported instead of mapping when its minimap2.log (beside it) shows
this kind's preset, step 8's flags (-N 1000 since 2026-12-10: a -N 50 PAF is refused) and a split
index (--split-prefix), and its last run mapped
exactly the pool's query count (contigs, or 2 x pairs; logged once per index part plus once in
the merge); it must also be bound to this run's targets (bind_import_targets: targets.json from
refdb.poplar_script with the same targets digest and gid order, or a targets.tsv listing the
same genome ids in order), and a query sha256 recorded by the job (done.json query_sha256 or
query.sha256) must equal the pool's. The -N of the CMD line sets the capped count. Every PAF
(mapped here or imported) must list the pool's queries in order with the pool's lengths, and hit
only genomes of the target list. A local mapping refuses to start unless MemAvailable covers
map_need_gb (one index part + the query batch) plus 40 GB (--no-mem-guard); the targets it
used are saved as work/targets.tsv, which the CLI reuses when a run resumes.
Per (fragment, genome) the blocks are folded by fragsearch.aggregate_blocks (overlap-filtered,
score = sum AS). Top-hit set = genomes with score >= 0.9 x the fragment's best. No PAF row:
'no_hit'. More than 50 genomes: 'uninformative'. Both are recorded, not clustered.
Cap rule (CAP_RULE). A query with >= 50 secondary rows reached minimap2's -N cap and may have
lost genomes (the literal > 50 rule rarely fires for a single read mate). The fragment is
'uninformative' as well when a dropped genome could reach its top-hit set: cap_upper_bound (a
dropped genome scored at most the capped query's lowest kept AS there, and what the other
queries report elsewhere) >= 0.9 x best. Otherwise it is kept. This is a truncation detector,
not a completeness guarantee: minimap2 keeps the -N best chains by chain score, not by AS, so
the lowest kept AS is a proxy (probe 2026-12-03: 10 of 168 capped pairs the rule kept lost one
genome of ~17). summary.json counts capped, cap_uninformative and capped_kept per kind.

Vectors. W[f, g] = score(f, g) / best(f) over the top-hit set; idf(g) = log(N / df(g)) over the
N informative fragments; rows L2-normalised (scipy sparse). A row whose genomes all have idf 0
(present in every fragment's set) would have no direction: it falls back to its unweighted W row
(counted in summary.json, n_zero_idf_fallback).

Clustering. Spherical k-means = sklearn MiniBatchKMeans on the L2-normalised rows (seed 1729,
n_init 3). k0 = number of genomes that are the best hit of >= 10 informative fragments; k is
chosen by the mean cosine silhouette on a <= 20,000-row subsample (each k fitted on the
subsample) over k in [ceil(k0/2), 2 k0] (clamped to [2, n - 1]; at most 24 values, geometric,
always including k0, when the range is wider); ties go to the smaller k; k = 1 when no k >= 2 is
possible. k0 = 0 (no genome is the best hit of 10 informative fragments): nothing is clustered,
the informative fragments get status 'unclustered' (K0_ZERO_POLICY; a single cluster of sparse
unrelated hits would otherwise build a genome). The chosen k is then fitted on all informative
rows; clusters are numbered by size.
The cosine silhouette is computed exactly from cluster sums (rows are unit vectors: mean
distance of x to cluster c = 1 - x.S_c/|c|), so the full-data value is cheap; clusters.tsv's
'silhouette' is the mean silhouette of the cluster's members, and summary.json holds the
selection curve, the global values and k0.

Rule candidates (RULES; DESIGN 9 notes of 2026-12-03: why the k rule is being re-chosen). The
paragraphs above are rule 'genome' (unchanged; DEFAULT_RULE names the rule production runs, and
only that one line changes when the tuning decision switches it, TUNING.md section 6). The
others are pre-declared, and their constants are fixed (they are scored on fresh tuning
designs, never tuned on the pilots):
  * 'nbhd-pre-90' / '-85' / '-80': reference neighbourhoods = connected components (single
    linkage) of the vocab genomes (every genome in an informative fragment's top-hit set), with
    an edge when skani ANI >= tau (90, 85, 80) and max(AF_query, AF_ref) >= NBHD_AF_MIN (15).
    Rows are projected onto neighbourhoods (W'[f, n] = max over g in n of W[f, g]), then the
    same tf-idf (idf over neighbourhoods) and L2 rows; k0 = number of neighbourhoods holding
    the best hit of >= K0_MIN_BEST informative fragments; k by the same silhouette rule over
    k_candidates(k0); the final spherical k-means as above.
  * 'nbhd-post-85': the 'genome' clustering, then clusters whose lead genomes (first consensus
    reference: max support, then mean identity, then gid) lie in one tau = 85 neighbourhood are
    merged (union-find) and renumbered by size; the silhouette is recomputed for the merged
    labels in the genome-level space.
  * 'cohit': neighbourhoods from the data, no ANI: g and h are joined when >= COHIT_MIN
    (= K0_MIN_BEST) informative fragments hold both and co / (df_g + df_h - co) >=
    COHIT_JACCARD (0.10); components, then exactly as 'nbhd-pre-*'.
  * 'refset': no k-means: an informative fragment's key is the sorted genome ids of its top-hit
    set whose stored weight equals 1 (score = best exactly); one cluster per key, numbered by
    size; no k0, curve or silhouette.
Step 9 is the same for every rule (genome-level support over each cluster's members). The ANI
rules read edges from an 'ani' stage after 'tophits' (reference_ani: one 'skani triangle' over
the vocab genomes' target FASTAs, all pairs skani reports, tau and AF applied here, cached by
the genome listing, skani version and options); other rules skip it (summary.json 'ani':
needed false; a 'genome' run writes no ani record and keeps its stage fingerprints). The rule,
its constants (rule_constants(rule)), n_neighbourhoods, k0, k and the curve go to summary.json;
rule_binding(rule) and calibration_label(rule=...) bind a calibration to the rule that ran.
cluster_with_rule() and consensus_with_status() are the disk-free entry points of the tuning
harness.

Consensus (step 9), per cluster with >= 20 members or >= 5 kb: support(g) = share of members
whose top-hit set holds g; consensus = genomes with support >= 0.5 x the cluster's max support,
up to 5, by support, then mean identity (over the members holding g), then genome id. Tier from
the members' mean identity to the top genome: species >= 0.95, genus >= 0.85, family >= 0.80,
else abstain (compared with a 1e-6 tolerance: identities are float32, float32(0.95) < 0.95).
top_gids / supports list the consensus rule's output for every cluster; n_consensus =
len(top_gids). Built with synth.build (build_for_asv, fast builder, k/n over the consensus
references, pfunc None) into clusters/synth/; supports, mean identities and the cluster's
numbers are added to each genome's provenance file and manifest entry. Genome keys
'<sample>__cluster.<NNNN>'. Genomes are built one key at a time: a key whose build raises is
build_failed and the rest go on. A build that loaded only part of its consensus references
(build_for_asv calls it 'built' once one loads) is stored as status 'partial' with
selected_refs, built_refs and missing_refs (fragments.build_genomes' rule); its cluster row reads
build_failed (no genome_key), summary.json lists it with a warning, and the same command builds
it again (the consensus stage is entered again; keys that failed outright are built again with
it, and a record with only those is reused as before: --redo consensus builds them). An entry is
reused only when it is 'built' from exactly its consensus references and its genome file
exists. One fsynced JSON line per key goes to
synth/progress.jsonl, folded into synth/progress.json when a build starts after a crash and when
it ends (a line cut short is skipped, so that key is built again). Cluster
status: too_small | abstained | built | build_failed | not_built (--no-build). Every genome
carries calibration 'uncalibrated' until validation/cluster_sim passes: its CALIBRATION.json,
written only by a passing full run that matches the pre-registration record, counts only for
the rule constants (rule_constants()) and the cluster.py and fragsearch.py (sha256,
rule_binding()) it was validated with. The tier labels are not certified by it (the label then
reads 'cluster_sim_pass <date> (tier not certified)').

Outputs (DESIGN 9): clusters/fragment_clusters.parquet (fragment kind length cluster n_tophits
best_gid best_identity status; status clustered | unclustered | no_hit | uninformative; kind
contig | read_pair), clusters/clusters.tsv (cluster n_members bp k0 silhouette top_gids supports
tier n_consensus genome_key status), clusters/synth/, clusters/summary.json. Intermediate files and
per-stage records live in clusters/work/; stages (pool, map, tophits, ani, cluster, consensus)
are skipped when their record exists with the same settings and inputs, refused when it exists
with others (--redo STAGE reruns it and every later stage). The consensus stage is entered again
when build is on and its record holds partial builds.

Interpreter: ~/Documents/py_venv/bin/python. Times in logs are US Central.
"""
from __future__ import annotations

import array
import collections
import contextlib
import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import time

import numpy as np

from . import common as C
from . import fragsearch as F

STAGE = "cluster"
STAGES = ("pool", "map", "tophits", "ani", "cluster", "consensus")

CREDITED = frozenset({"RECRUITED", "CLUSTER_CREDIT"})
OWN_GENOME_ROUTES = frozenset({"own_genome"})
KNOWN_ROUTES = ("own_genome", "pool")          # what fragments.py writes

TOPHIT_RATIO = 0.9            # top-hit set: score >= 0.9 x best (DESIGN 9)
MAX_TOPHITS = 50              # more genomes: 'uninformative'
K0_MIN_BEST = 10              # k0: genomes that are the best hit of >= 10 fragments
SIL_SAMPLE = 20_000           # silhouette subsample for k selection
K_GRID_MAX = 24               # most k values evaluated in [k0/2, 2 k0]
SEED = 1729
KMEANS_N_INIT = 3
KMEANS_BATCH = 4096
MIN_MEMBERS = 20              # consensus only for clusters with >= 20 members ...
MIN_BP = 5000                 # ... or >= 5 kb
SUPPORT_REL = 0.5             # consensus: support >= 0.5 x max support
MAX_CONSENSUS = 5
TIERS = (("species", 0.95), ("genus", 0.85), ("family", 0.80))

TIER_TOL = 1e-6               # identities are stored as float32: float32(0.95) < 0.95
CAP_RULE = "bound-2026-12-03"  # cap-truncation detector (tophits_from_pafs); None: off
K0_ZERO_POLICY = "unclustered-2026-12-03"   # k0 = 0: nothing is clustered (cluster_tophits)

# step-8 rule candidates (DESIGN 9, 2026-12-03 notes). Pre-declared: the definitions and their
# constants are fixed; the tuning study chooses among them, it never tunes them. DEFAULT_RULE is
# what production runs and what calibration_label() checks by default.
RULES = ("genome", "nbhd-pre-90", "nbhd-pre-85", "nbhd-pre-80", "nbhd-post-85", "cohit",
         "refset")
DEFAULT_RULE = "nbhd-pre-85"
NBHD_TAU = {"nbhd-pre-90": 90.0, "nbhd-pre-85": 85.0, "nbhd-pre-80": 80.0,
            "nbhd-post-85": 85.0}    # skani ANI (%) of a neighbourhood edge: ANI >= tau ...
NBHD_AF_MIN = 15.0            # ... and max(AF_query, AF_ref) >= 15 (%)
COHIT_MIN = K0_MIN_BEST       # 'cohit': >= 10 informative fragments hold both genomes ...
COHIT_JACCARD = 0.10          # ... and co / (df_g + df_h - co) >= 0.10
# skani triangle: sparse rows (-E) and every pair skani reports (--min-af 0: AF >= 15 and tau are
# applied here, so one triangle serves every tau); skani's defaults otherwise (-c 125, -s 80
# screen, learned ANI). The options are part of the ANI cache key and of rule_constants().
SKANI_TRIANGLE_OPTIONS = ("-E", "--min-af", "0")
# peak RSS of skani triangle (-t 4, FM 2026-12-03, GNU time): 57 genomes 0.21 Gbp 0.14 GB,
# 78 / 0.30 Gbp 0.16 GB, 150 / 0.52 Gbp 0.24 GB, 200 / 0.67 Gbp 0.26 GB (~0.08 + 0.28 GB per
# Gbp); the guard asks for twice that, at least 1 GB (beyond 0.67 Gbp it is an extrapolation)
SKANI_TRIANGLE_GB = (0.08, 0.28)
SKANI_TRIANGLE_SAFETY = 2.0

CONTIG_PRESET = "map-ont"
READ_PRESET = "sr"
#: Step 8's minimap2 cap: -N 1000 (Andrew 2026-12-09 ~9:40 PM CST, "raising N to 1000 is worthwhile so do it
#: for the full data/samples"; edit of this frozen file approved 2026-12-10 ~12:15 AM CST, step 8 only). Step 7
#: and the frozen studies keep fragsearch.PRODUCTION_MM_EXTRA (-N 50); the last frozen cluster.py (-N 50, sha256
#: 1b2aa994...) is in runs/code_snapshots/prod_v3_2026-12-06. This file no longer matches CALIBRATION.json, so
#: calibration_label() gives 'uncalibrated' until cluster_sim is rerun.
STEP8_N_CAP = "1000"


def _with_n_cap(extra, n):
    ex = list(extra)
    ex[ex.index("-N") + 1] = str(n)
    return tuple(ex)


#: Step 8's -p: 0.2, reads and contigs. analysis/lost_mates: minimap2's -p acts on chain scores, so at -p 0.5 it
#: drops secondaries whose alignment score is close to the best. On SF2_A_H2O, against a -p 0.01 map:
#:   reads (Andrew 2026-12-10 ~11:10 PM CST, "Adopt -p 0.2, test contigs too"; this file's edit approved with it):
#:     -p 0.5 changes the top-hit set of 0.66% of informative pairs; -p 0.2 equals -p 0.01 outside the capped
#:     stratum, for +26% PAF rows;
#:   contigs (Amendment 2, Result 3; Andrew 2026-12-11 ~10:20 AM CST chose -p 0.2, approving this edit): -p 0.5
#:     changes 3.17% of informative contigs (161 get another best genome), -p 0.2 0.67%, for 1.6x rows at the
#:     same time and memory (the map is index-bound).
STEP8_P = "0.2"


def _with_flag(extra, flag, value):
    ex = list(extra)
    ex[ex.index(flag) + 1] = str(value)
    return tuple(ex)


CONTIG_MM_EXTRA = _with_flag(_with_n_cap(F.PRODUCTION_MM_EXTRA, STEP8_N_CAP), "-p", STEP8_P)
READ_MM_EXTRA = (*CONTIG_MM_EXTRA, "--secondary=yes", "--frag=no")

KIND_CONTIG, KIND_PAIR = 0, 1
KIND_NAMES = ("contig", "read_pair")
TH_OK, TH_NO_HIT, TH_UNINFORMATIVE = 0, 1, 2
FRAGMENT_STATUS = {TH_OK: "clustered", TH_NO_HIT: "no_hit", TH_UNINFORMATIVE: "uninformative"}
STATUS_UNCLUSTERED = "unclustered"   # informative, but k0 = 0 left nothing to cluster

FRAGMENT_COLUMNS = ("fragment", "kind", "length", "cluster", "n_tophits", "best_gid",
                    "best_identity", "status")
CLUSTER_COLUMNS = ("cluster", "n_members", "bp", "k0", "silhouette", "top_gids", "supports",
                   "tier", "n_consensus", "genome_key", "status")

# memory guard of the local mapping (DESIGN 10; CLAUDE.md: FM keeps 20 GB available; 40 before Andrew's
# 2026-12-10 ~11:10 PM CST "Lower to 20 GB")
KEEP_FREE_GB = 20
MINIBATCH_BP = 500_000_000            # minimap2's default -K: query bases per batch
BATCH_GB = {"read_pair": 10.0,        # a full read batch with -N 50 secondaries and CIGARs
            "contig": 2.0}            # (refdb.poplar_script adds 10 GB for a read batch)

CALIBRATION_FILE = os.path.join(C.PKG, "validation", "cluster_sim", "CALIBRATION.json")
UNCALIBRATED = "uncalibrated"
PFUNC_NOTE = ("k/n over the cluster's consensus references (pfunc None); E3 not applied "
              "(16S-calibrated). Consensus supports are in the provenance file.")


# ================================================================================ helpers
def rule_spec(rule=DEFAULT_RULE):
    """{name, kind, tau, ani, kmeans} of a step-8 rule: kind 'genome' | 'nbhd-pre' | 'nbhd-post'
    | 'cohit' | 'refset'; ani: the rule needs reference_ani edges; kmeans: it runs k-means.
    ValueError for a name outside RULES."""
    if rule not in RULES:
        raise ValueError(f"unknown clustering rule {rule!r}; one of {RULES}")
    kind = ("nbhd-pre" if rule.startswith("nbhd-pre-") else
            "nbhd-post" if rule.startswith("nbhd-post-") else rule)
    return dict(name=rule, kind=kind, tau=NBHD_TAU.get(rule),
                ani=kind in ("nbhd-pre", "nbhd-post"), kmeans=kind != "refset")


def skani_version():
    """`skani --version` of common.SKANI (cached), e.g. 'skani 0.3.2'."""
    return C.tool_version(C.SKANI, "--version")


def ani_tool():
    """What every ANI value of the nbhd rules depends on: the skani binary's version and the
    triangle options (part of the cache key and of rule_constants)."""
    return dict(tool="skani triangle", version=skani_version(),
                options=list(SKANI_TRIANGLE_OPTIONS))


def rule_params(rule=DEFAULT_RULE):
    """The constants a rule adds to the shared ones ({} for 'genome'). Tokens: nodes
    'informative_tophit_genomes' (every genome in an informative fragment's top-hit set),
    linkage 'single' (connected components), projection 'max' (W'[f, n] = max over g in n),
    k0_unit 'neighbourhood', merge 'lead_genome' (nbhd-post: clusters whose lead genome shares a
    neighbourhood are merged), refset_key 'best_score_ties' (stored weight == 1)."""
    s = rule_spec(rule)
    nb = dict(nbhd_nodes="informative_tophit_genomes", nbhd_linkage="single")
    if s["kind"] == "nbhd-pre":
        return dict(nb, nbhd_tau=s["tau"], nbhd_af_min=NBHD_AF_MIN, ani=ani_tool(),
                    projection="max", k0_unit="neighbourhood")
    if s["kind"] == "nbhd-post":
        return dict(nb, nbhd_tau=s["tau"], nbhd_af_min=NBHD_AF_MIN, ani=ani_tool(),
                    merge="lead_genome", lead_order="support,mean_identity,gid")
    if s["kind"] == "cohit":
        return dict(nb, cohit_min=COHIT_MIN, cohit_jaccard=COHIT_JACCARD, projection="max",
                    k0_unit="neighbourhood")
    if s["kind"] == "refset":
        return dict(refset_key="best_score_ties", kmeans=False)
    return {}


def rule_constants(rule=DEFAULT_RULE):
    """Every constant that defines the step 8-9 rule (top hits, cap rule, vectors, k selection,
    consensus, tiers, minimap2 flags) plus the clustering rule's name and its own constants
    (rule_params: tau, NBHD_AF_MIN and the skani version and options, or COHIT_MIN and
    COHIT_JACCARD). cluster_sim's pre-registration and CALIBRATION.json record it;
    calibration_label() accepts a calibration only for the same constants and code."""
    return _jsonable(dict(
        tophit_ratio=TOPHIT_RATIO, max_tophits=MAX_TOPHITS, cap_rule=CAP_RULE,
        k0_min_best=K0_MIN_BEST, k0_zero_policy=K0_ZERO_POLICY, silhouette_sample=SIL_SAMPLE,
        k_grid_max=K_GRID_MAX, seed=SEED, kmeans_n_init=KMEANS_N_INIT, kmeans_batch=KMEANS_BATCH,
        min_members=MIN_MEMBERS, min_bp=MIN_BP, support_rel=SUPPORT_REL,
        max_consensus=MAX_CONSENSUS, tiers=TIERS, tier_tol=TIER_TOL,
        contig_minimap2=[CONTIG_PRESET, *CONTIG_MM_EXTRA],
        read_minimap2=[READ_PRESET, *READ_MM_EXTRA],
        rule=rule_spec(rule)["name"], rule_params=rule_params(rule)))


_CODE_SHA = {}


def code_sha256():
    """sha256 of this module's source (cached per process)."""
    if "v" not in _CODE_SHA:
        _CODE_SHA["v"] = C.sha256_file(os.path.abspath(__file__).replace(".pyc", ".py"))
    return _CODE_SHA["v"]


def fragsearch_sha256():
    """sha256 of fragsearch.py's source (cached per process). fragsearch.aggregate_blocks
    defines every score and identity this module ranks, so a calibration is bound to it too
    (its identity definition changed on 2026-12-03 at 16:16 CST and moved 3,550 pilot
    identities)."""
    if "f" not in _CODE_SHA:
        _CODE_SHA["f"] = C.sha256_file(os.path.abspath(F.__file__).replace(".pyc", ".py"))
    return _CODE_SHA["f"]


def rule_binding(rule=DEFAULT_RULE):
    """What a run used and a calibration is bound to: rule_constants(rule) and the sha256 of
    cluster.py and fragsearch.py (summary.json 'rule' holds the binding of the rule that
    clustered; CALIBRATION.json carries the same keys)."""
    return {"constants": rule_constants(rule), "cluster_py_sha256": code_sha256(),
            "fragsearch_py_sha256": fragsearch_sha256()}


def calibration_label(path=CALIBRATION_FILE, rule=DEFAULT_RULE):
    """'cluster_sim_pass <date> (tier not certified)' when validation/cluster_sim wrote a
    passing CALIBRATION.json for exactly this rule (rule_constants(rule): the clustering rule's
    name and constants included), this cluster.py and this fragsearch.py (sha256,
    rule_binding()); 'uncalibrated' otherwise (also on any error: never raises). cluster_sim
    does not certify tier labels (README section 2, amendment A4), so the suffix stays unless a
    record says tier 'certified'."""
    try:
        if not os.path.isfile(path):
            return UNCALIBRATED
        rec = C.read_json(path)
        if rec.get("passed") is not True:
            return UNCALIBRATED
        if rec.get("rule_constants") != rule_constants(rule):
            C.log(f"{path}: calibrated for other rule constants: uncalibrated", STAGE)
            return UNCALIBRATED
        if rec.get("cluster_py_sha256") != code_sha256():
            C.log(f"{path}: calibrated for another cluster.py: uncalibrated", STAGE)
            return UNCALIBRATED
        if rec.get("fragsearch_py_sha256") != fragsearch_sha256():
            C.log(f"{path}: calibrated for another fragsearch.py: uncalibrated", STAGE)
            return UNCALIBRATED
        lab = f"cluster_sim_pass {rec.get('date') or ''}".strip()
        return lab if rec.get("tier") == "certified" else lab + " (tier not certified)"
    except Exception:                       # noqa: BLE001 - a label must never stop a run
        return UNCALIBRATED


def tier_of(identity, tiers=TIERS, tol=TIER_TOL):
    """Tier of a mean identity; thresholds are compared with `tol` because identities are
    stored as float32 (float32(0.95) = 0.94999999)."""
    if identity is None or identity != identity:
        return "below"
    for name, thr in tiers:
        if identity >= thr - tol:
            return name
    return "below"


def _mem_available_gb():
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1048576
    return float("inf")


def guard_memory(need_gb, what, keep_free_gb=KEEP_FREE_GB):
    """Refuse (RuntimeError) unless MemAvailable >= need_gb + keep_free_gb (fragments.py's
    guard, copied). Returns the available GB."""
    avail = _mem_available_gb()
    if avail < need_gb + keep_free_gb:
        raise RuntimeError(f"{what}: only {avail:.0f} GB available; needs ~{need_gb:.1f} GB and "
                           f"{keep_free_gb} GB must stay free (--no-mem-guard to override)")
    C.log(f"{what}: {avail:.0f} GB available (need ~{need_gb:.1f}, keep {keep_free_gb})", STAGE)
    return round(avail, 1)


def map_need_gb(kind, target_bp, split_index, query_bp):
    """Expected peak RSS (GB) of map_queries: one index part (refdb.part_rss_gb: 0.4 + 7.2 GB
    per Gbp of part, measured; the whole target set without a split index) plus the query batch
    (BATCH_GB scaled by the share of a full -K 500M batch the query fills). The pilot's reads
    (0.40 Gbp of targets in 200M parts, 49,542 pairs) peaked at 1.73 GB; the model says 2.1."""
    from . import refdb as RD
    part = RD.part_rss_gb(target_bp, split_index or str(max(int(target_bp), 1)))
    batch = BATCH_GB[kind] * min(1.0, float(query_bp) / MINIBATCH_BP)
    return round(part + batch, 2)


def _target_bp_estimate(targets):
    """Bases of the target FASTAs, from their sizes (gzipped files x 4, DNA FASTA's usual
    ratio): the memory guard's input (it caps at one index part anyway)."""
    return sum(os.path.getsize(p) * (4 if str(p).endswith(".gz") else 1) for p in targets)


TARGET_LISTING_COLUMNS = ("gid", "path", "size", "mtime_ns")


def save_targets_listing(path, targets):
    """The map stage's exact target list (TARGET_LISTING_COLUMNS, in mapping order): what an
    import is bound to and what the CLI reuses when a run resumes without --targets-list."""
    rows = []
    for p in targets:
        st = os.stat(p)
        rows.append(dict(gid=C.fasta_stem(p), path=os.path.abspath(p), size=st.st_size,
                         mtime_ns=st.st_mtime_ns))
    C.write_tsv(path, rows, TARGET_LISTING_COLUMNS)
    return path


def _stamp(path, small=64 << 20):
    """{path, size, sha256} for files below 64 MB (content, so a rewrite with the same bytes
    is the same input), else {path, size, mtime_ns}; None if missing."""
    if not path or not os.path.exists(path):
        return None
    st = os.stat(path)
    out = {"path": os.path.abspath(path), "size": st.st_size}
    if st.st_size < small:
        out["sha256"] = C.sha256_file(path)
    else:
        out["mtime_ns"] = st.st_mtime_ns
    return out


def targets_digest(targets):
    """{n, bytes, sha256 of the sorted absolute paths} of a target list (resume check)."""
    paths = sorted(os.path.abspath(os.fspath(p)) for p in targets)
    h = hashlib.sha256("\n".join(paths).encode()).hexdigest()
    return {"n": len(paths), "bytes": sum(os.path.getsize(p) for p in paths), "sha256": h}


def _jsonable(x):
    return json.loads(json.dumps(x, sort_keys=True, default=str))


def _fingerprint(params):
    return hashlib.sha256(json.dumps(_jsonable(params), sort_keys=True).encode()).hexdigest()[:16]


def _redo_set(redo):
    if not redo:
        return set()
    if redo not in STAGES:
        raise ValueError(f"--redo must be one of {STAGES}")
    return set(STAGES[STAGES.index(redo):])


def _stage_conflict(work, name, params, redo):
    """The stored record of stage `name` when it is not redone and has the same params, None
    when there is none or the stage is redone; RuntimeError when it exists with other params
    (rerun with --redo). run() calls it before earlier stages do costly work (the cluster
    stage before the ani stage's skani run)."""
    path = os.path.join(work, f"{name}.json")
    if name in redo or not os.path.exists(path):
        return None
    rec = C.read_json(path)
    if rec.get("fingerprint") != _fingerprint(params):
        raise RuntimeError(
            f"{path}: stage '{name}' exists with other settings or inputs "
            f"(stored {rec.get('params')}, now {_jsonable(params)}); rerun with --redo {name}")
    return rec


def _load_stage(work, name, params, redo):
    """The stored record of a finished stage run with the same params, None when the stage must
    run; RuntimeError when it exists with other params (rerun with --redo)."""
    rec = _stage_conflict(work, name, params, redo)
    if rec is not None:
        C.log(f"stage {name}: reusing {os.path.join(work, f'{name}.json')}", STAGE)
    return rec


def _save_stage(work, name, params, result):
    rec = dict(stage=name, params=_jsonable(params), fingerprint=_fingerprint(params),
               finished=C.now_ct(), **result)
    C.write_json(os.path.join(work, f"{name}.json"), rec)
    return rec


def _save_npz(path, **arrays):
    with C.atomic_open(path, "wb") as fh:
        np.savez(fh, **arrays)


def _load_npz(path):
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k] for k in z.files}


def threadpool(threads):
    """Cap sklearn/BLAS/OpenMP threads (they take every core by default)."""
    try:
        from threadpoolctl import threadpool_limits
        return threadpool_limits(limits=max(1, int(threads)))
    except Exception:                      # noqa: BLE001 - no threadpoolctl: no cap possible
        return contextlib.nullcontext()


# ==================================================================================== pool
@contextlib.contextmanager
def _text_lines(path):
    """Text lines of a (gzipped) file; gz goes through pigz/gzip -dc when available."""
    if path.endswith(".gz"):
        exe = shutil.which("pigz") or shutil.which("gzip")
        if exe:
            p = subprocess.Popen([exe, "-dc", path], stdout=subprocess.PIPE, text=True,
                                 bufsize=1 << 20)
            try:
                yield p.stdout
            finally:
                p.stdout.close()
                p.wait()
            return
        fh = gzip.open(path, "rt")
    else:
        fh = open(path)
    with fh:
        yield fh


def _mate_base(header):
    name = header[1:].split(None, 1)[0] if header.startswith("@") else header.split(None, 1)[0]
    return name[:-2] if name.endswith(("/1", "/2")) else name


def extract_pairs(reads1, reads2, ordinals, out_fa):
    """Write the wanted pairs (0-based raw ordinals) of two FASTQs to out_fa as
    '>r<j>/1', '>r<j>/2' (j = position in the sorted ordinal array). Mate names are checked
    on the first 1,000 pairs and every 100,000th. Returns (sorted ordinals, pair lengths)."""
    want = np.unique(np.asarray(ordinals, dtype=np.int64))
    lens = np.zeros(len(want), dtype=np.int64)
    if len(want) == 0:
        with C.atomic_open(out_fa) as out:
            pass
        return want, lens
    if want[0] < 0:
        raise ValueError("negative read ordinal")
    j, nxt, n_seen = 0, int(want[0]), 0
    with C.atomic_open(out_fa) as out, _text_lines(reads1) as f1, _text_lines(reads2) as f2:
        while True:
            h1 = f1.readline()
            if not h1:
                break
            s1 = f1.readline().rstrip("\n")
            f1.readline()
            f1.readline()
            h2 = f2.readline()
            if not h2:
                raise ValueError(f"{reads2} has fewer records than {reads1}")
            s2 = f2.readline().rstrip("\n")
            f2.readline()
            f2.readline()
            o = n_seen
            n_seen += 1
            if (o < 1000 or o % 100_000 == 0) and _mate_base(h1) != _mate_base(h2):
                raise ValueError(f"pair {o}: mate names differ ({h1.strip()} / {h2.strip()})")
            if o == nxt:
                out.write(f">r{j}/1\n{s1}\n>r{j}/2\n{s2}\n")
                lens[j] = len(s1) + len(s2)
                j += 1
                if j == len(want):
                    break
                nxt = int(want[j])
    if j < len(want):
        raise ValueError(f"{len(want) - j} read ordinals (from {int(want[j])}) lie beyond the "
                         f"{n_seen} pairs of {reads1}: is read_ordinal the raw pair ordinal?")
    return want, lens


def original_id(name):
    """'<mag or sample__unbinned>|<original id>' -> original id; a bare name is returned as is."""
    return C.split_contig_name(name)[1] if C.SEP in name else name


def extract_contigs(names, sources, out_fa, expected_lengths=None):
    """Write the contigs `names` (pipeline names) to out_fa as '>c<i>' in the order they are
    found while streaming the source FASTAs (each matched by original id = header's first
    word). Returns (names in pool order, lengths). Missing contigs or length mismatches raise."""
    by_orig = {}
    for n in names:
        o = original_id(n)
        if o in by_orig:
            raise ValueError(f"two pool contigs share the original id {o!r}: "
                             f"{by_orig[o]!r}, {n!r}")
        by_orig[o] = n
    order, lens = [], []
    with C.atomic_open(out_fa) as out:
        for src in sources:
            if not by_orig:
                break
            for name, _, seq in C.read_fasta(src):
                full = by_orig.pop(name, None)
                if full is None:
                    continue
                exp = (expected_lengths or {}).get(full)
                if exp not in (None, "") and int(exp) != len(seq):
                    raise ValueError(f"{full}: length {len(seq)} in {src} but {exp} in the "
                                     f"step-6/7 table (wrong assembly?)")
                out.write(f">c{len(order)}\n{seq}\n")
                order.append(full)
                lens.append(len(seq))
                if not by_orig:
                    break
    if by_orig:
        ex = sorted(by_orig.values())[:5]
        raise KeyError(f"{len(by_orig)} pool contigs not found in {sources}, e.g. {ex}")
    return order, np.asarray(lens, dtype=np.int64)


def routed_own_genome(row):
    """True when a fragments/routing.tsv row gave the fragment its own genome (DESIGN 8.3):
    route 'own_genome'. Every other route (fragments.py writes only 'pool') leaves it in the
    step-8 pool."""
    return (row.get("route") or "").strip() in OWN_GENOME_ROUTES


def read_pool_ordinals(ra_path):
    """Non-credited pairs of recruit/read_assignments.parquet, one row group at a time with
    pyarrow.compute (no Python object per row). Returns (sorted unique ordinals, status counts,
    n_rows, n_credited)."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    pf = pq.ParquetFile(ra_path)
    cred_set = pa.array(sorted(CREDITED), pa.string())
    parts, counts, n_rows, n_cred = [], collections.Counter(), 0, 0
    for g in range(pf.num_row_groups):
        t = pf.read_row_group(g, columns=["read_ordinal", "status"])
        st = t.column("status")
        cred = pc.fill_null(pc.is_in(st, value_set=cred_set), False)
        for vc in pc.value_counts(st).to_pylist():
            counts["" if vc["values"] is None else vc["values"]] += int(vc["counts"])
        n_rows += t.num_rows
        n_cred += int(pc.sum(cred).as_py() or 0)
        keep = pc.filter(t.column("read_ordinal"), pc.invert(cred))
        if keep.null_count:
            raise ValueError(f"{ra_path}: {keep.null_count} null read_ordinal values")
        parts.append(np.asarray(keep.to_numpy(zero_copy_only=False), dtype=np.int64))
    ords = np.concatenate(parts) if parts else np.zeros(0, np.int64)
    if len(ords) > 1 and not np.all(ords[1:] > ords[:-1]):
        ords = np.unique(ords)
    return ords, dict(counts), n_rows, n_cred


def pool_contigs(ca_rows, routing_rows=None):
    """The pool's contig names (step-6 order, then step-7-only rows in routing order), their
    expected lengths and the bookkeeping. Rows are matched by original contig id (the part after
    the first '|'), so '<sample>__unbinned|<id>' and '<mag>|<id>' names meet."""
    by_orig = {}
    for r in ca_rows:
        o = original_id(r["contig"])
        if o in by_orig:
            raise ValueError(f"contig_assignments.tsv: original contig {o!r} listed twice "
                             f"({by_orig[o]['contig']!r}, {r['contig']!r})")
        by_orig[o] = r
    route_of, by_route = None, collections.Counter()
    if routing_rows is not None:
        route_of = {}
        for r in routing_rows:
            o = original_id(r["fragment"])
            if o in route_of:
                raise ValueError(f"routing.tsv: original contig {o!r} routed twice")
            route_of[o] = r
            by_route[(r.get("route") or "").strip()] += 1
    names, exp_len, credited, routed = [], {}, [], []
    status_counts = collections.Counter()
    for o, r in by_orig.items():
        st = (r.get("status") or "").strip()
        status_counts[st] += 1
        if st in CREDITED:
            credited.append(r["contig"])
            continue
        rr = route_of.get(o) if route_of is not None else None
        if rr is not None and routed_own_genome(rr):
            routed.append(r["contig"])
            continue
        names.append(r["contig"])
        exp_len[r["contig"]] = r.get("length")
    only7 = collections.Counter()
    n_credited_in_routing = 0
    for o, rr in (route_of or {}).items():
        r6 = by_orig.get(o)
        if r6 is not None:
            n_credited_in_routing += (r6.get("status") or "").strip() in CREDITED
            continue
        if routed_own_genome(rr):
            only7["own_genome"] += 1
            continue
        only7[(rr.get("route") or "").strip() or "(empty)"] += 1
        names.append(rr["fragment"])
        exp_len[rr["fragment"]] = rr.get("length")
    unknown = {k: v for k, v in by_route.items() if k not in KNOWN_ROUTES}
    info = dict(n_rows=len(ca_rows), status_counts=dict(status_counts), n_credited=len(credited),
                n_routed_own_genome=len(routed), n_pool=len(names),
                routing=None if route_of is None else dict(
                    n_rows=len(route_of), by_route=dict(by_route), unknown_routes=unknown,
                    n_step7_only_pooled=sum(v for k, v in only7.items() if k != "own_genome"),
                    n_step7_only_by_route=dict(only7),
                    n_credited_in_step6_but_routed=int(n_credited_in_routing)))
    if unknown:
        C.log(f"routing.tsv: routes other than {KNOWN_ROUTES}: {unknown} (left in the pool)", STAGE)
    if only7:
        C.log(f"routing.tsv: {sum(only7.values())} fragments have no step-6 row "
              f"({dict(only7)}); the non-own_genome ones join the pool", STAGE)
    return names, exp_len, info


STEP7_SUMMARY_KEYS = ("pilot", "pilot_restrictions", "floors", "floor_source", "study_report",
                      "transfer_assumption", "reads", "warnings")


def step7_state(run_dir):
    """Whether step 7 routed its whole pool (what step 8 may cluster): {routing, n_routing,
    summary, pool_json, n_pool, n_sampled, pilot, partial, reasons, step7 (the
    STEP7_SUMMARY_KEYS of fragments/summary.json)}. partial when fragments/summary.json says
    pilot (--max-fragments or --refdb-gids), or when step 7 routed fewer fragments than its
    pool (pool.json n_sampled, or routing.tsv's rows, < n_pool): the unrouted contigs would be
    clustered here although a full step 7 might give them their own genome. A missing
    summary.json or pool.json is recorded (None), not a refusal."""
    fdir = os.path.join(run_dir, "fragments")
    rt, sp, pp = (os.path.join(fdir, x) for x in ("routing.tsv", "summary.json", "pool.json"))
    n_rt = None
    if os.path.isfile(rt):
        with open(rt) as fh:
            n_rt = max(0, sum(1 for line in fh if line.strip()) - 1)
    s7 = C.read_json(sp) if os.path.isfile(sp) else None
    pj = C.read_json(pp) if os.path.isfile(pp) else None
    n_pool, n_samp = (pj or {}).get("n_pool"), (pj or {}).get("n_sampled")
    reasons = []
    if s7 is not None and s7.get("pilot"):
        reasons.append(f"fragments/summary.json says pilot ({s7.get('pilot_restrictions')})")
    if n_pool is not None and n_samp is not None and n_samp < n_pool:
        reasons.append(f"fragments/pool.json: {n_samp} of {n_pool} pool contigs were routed")
    if n_pool is not None and n_rt is not None and n_rt < n_pool:
        reasons.append(f"routing.tsv has {n_rt} rows for a step-7 pool of {n_pool} contigs")
    return dict(routing=rt if n_rt is not None else None, n_routing=n_rt,
                summary=sp if s7 is not None else None, pool_json=pp if pj is not None else None,
                n_pool=n_pool, n_sampled=n_samp,
                pilot=None if s7 is None else bool(s7.get("pilot")),
                partial=bool(reasons), reasons=reasons,
                step7=None if s7 is None else {k: s7.get(k) for k in STEP7_SUMMARY_KEYS
                                               if k in s7})


def build_pool(run_dir, work, *, require_step7=True, use_reads=True, reads1=None, reads2=None,
               contigs_fasta=None, max_read_pairs=None, seed=SEED):
    """Select the pool from the run's step-6/7 tables and write its query FASTAs. Returns the
    pool record (counts, exclusions, inputs); arrays go to work/pool.npz."""
    run = C.read_json(os.path.join(run_dir, "run.json"))
    inputs = run.get("inputs") or {}
    sample = run.get("sample") or inputs.get("sample")
    ca_path = os.path.join(run_dir, "recruit", "contig_assignments.tsv")
    ra_path = os.path.join(run_dir, "recruit", "read_assignments.parquet")
    rt_path = os.path.join(run_dir, "fragments", "routing.tsv")
    if not os.path.isfile(ca_path):
        raise FileNotFoundError(f"{ca_path} missing: run step 6 (recruit) first")
    routing_rows = None
    if os.path.isfile(rt_path):
        routing_rows = C.read_tsv(rt_path)
    elif require_step7:
        raise FileNotFoundError(f"{rt_path} missing: run step 7 first, or pass --without-step7 "
                                f"(every non-credited contig is then clustered; recorded)")
    pool_names, exp_len, cinfo = pool_contigs(C.read_tsv(ca_path), routing_rows)
    sources = [contigs_fasta] if contigs_fasta else [p for p in (inputs.get("assembly"),
                                                                 inputs.get("assembly_sub1kb"))
                                                     if p and os.path.isfile(p)]
    if pool_names and not sources:
        raise FileNotFoundError("no assembly FASTA for the pool contigs (run.json inputs "
                                "'assembly' / 'assembly_sub1kb', or --contigs-fasta)")
    qc = os.path.join(work, "queries_contigs.fa")
    contig_names, contig_len = extract_contigs(pool_names, sources, qc, exp_len)
    cinfo["sources"] = sources

    read_info, ordinals, read_len = None, np.zeros(0, np.int64), np.zeros(0, np.int64)
    qr = os.path.join(work, "queries_reads.fa.gz")
    if use_reads:
        if not os.path.isfile(ra_path):
            raise FileNotFoundError(f"{ra_path} missing (pass --no-reads to cluster contigs only)")
        pool_ord, st_counts, n_rows, n_cred = read_pool_ordinals(ra_path)
        n_pool_all = len(pool_ord)
        if max_read_pairs and n_pool_all > max_read_pairs:
            rng = np.random.default_rng(seed)
            pool_ord = np.sort(rng.choice(pool_ord, size=int(max_read_pairs), replace=False))
        r1 = reads1 or inputs.get("reads1")
        r2 = reads2 or inputs.get("reads2")
        if len(pool_ord) and not (r1 and r2 and os.path.isfile(r1) and os.path.isfile(r2)):
            raise FileNotFoundError(f"reads1/reads2 not found ({r1}, {r2})")
        ordinals, read_len = extract_pairs(r1, r2, pool_ord, qr)
        read_info = dict(n_rows=int(n_rows), status_counts=st_counts, n_credited=int(n_cred),
                         n_pool_before_cap=int(n_pool_all), n_pool=int(len(ordinals)),
                         max_read_pairs=max_read_pairs, reads1=_stamp(r1), reads2=_stamp(r2),
                         bp=int(read_len.sum()))
    _save_npz(os.path.join(work, "pool.npz"), contig_names=np.asarray(contig_names, dtype=str),
              contig_len=contig_len, read_ordinal=ordinals, read_len=read_len)
    return dict(sample=sample, n_contigs=len(contig_names), contig_bp=int(contig_len.sum()),
                n_read_pairs=int(len(ordinals)), contigs=cinfo, reads=read_info,
                step7_routing=(rt_path if routing_rows is not None else None),
                queries={"contigs": qc, "reads": qr if use_reads else None})


def load_pool(work):
    z = _load_npz(os.path.join(work, "pool.npz"))
    z["contig_names"] = [str(x) for x in z["contig_names"]]
    return z


# ================================================================================= mapping
def map_queries(query_fa, targets, out_paf, *, kind, threads=4, split_index="4G", tmp_dir=None):
    """minimap2 of one query FASTA against the targets with step 8's flags of its kind."""
    if kind == "contig":
        preset, extra = CONTIG_PRESET, CONTIG_MM_EXTRA
    elif kind == "read_pair":
        preset, extra = READ_PRESET, READ_MM_EXTRA
    else:
        raise ValueError(kind)
    return F.map_fragments(query_fa, targets, out_paf, preset=preset, threads=threads,
                           split_index=split_index or None, extra=extra, tmp_dir=tmp_dir)


VALUE_FLAGS = frozenset({"-x", "-N", "-p", "-t", "-I", "-K", "-k", "-w"})


def _flag_pairs(tokens):
    """[(flag, value or None)] of a minimap2 option list (VALUE_FLAGS take the next token)."""
    out, i = [], 0
    while i < len(tokens):
        f = tokens[i]
        if f in VALUE_FLAGS and i + 1 < len(tokens):
            out.append((f, tokens[i + 1]))
            i += 2
        else:
            out.append((f, None))
            i += 1
    return out


def _opt(cmd, flag):
    """Value after the last `flag` in a tokenised command line, None when absent."""
    val = None
    for i, t in enumerate(cmd[:-1]):
        if t == flag:
            val = cmd[i + 1]
    return val


def _last_log_run(log):
    """(CMD tokens, n index parts, sequences mapped) of the last finished minimap2 run in a log
    (map_fragments appends one run per call; the poplar job's log holds one). A run ends at its
    '[M::main] CMD:' line and starts after the previous run's '[M::main] Real time' line."""
    cmd, parts, mapped = None, 0, 0
    cur_parts, cur_mapped = 0, 0
    with open(log, errors="replace") as fh:
        for line in fh:
            if "loaded/built the index for" in line:
                cur_parts += 1
            elif "[M::worker_pipeline" in line and " mapped " in line:
                with contextlib.suppress(ValueError, IndexError):
                    cur_mapped += int(line.split(" mapped ", 1)[1].split()[0])
            elif "[M::main] CMD:" in line:
                cmd, parts, mapped = line.split("CMD:", 1)[1].split(), cur_parts, cur_mapped
            elif "[M::main] Real time" in line:
                cur_parts, cur_mapped = 0, 0
    return cmd, parts, mapped


def _listing_gids(path):
    """Genome ids (first column, in order) of a target listing: refdb.poplar_script's remote
    targets.tsv (gid<TAB>path, no header), its local <script>.targets.tsv or a work/targets.tsv
    (header starting 'gid')."""
    out = []
    with open(path) as fh:
        for i, line in enumerate(fh):
            f = line.rstrip("\n").split("\t")
            if not f[0] or f[0].startswith("#") or (i == 0 and f[0] == "gid"):
                continue
            out.append(f[0])
    return out


def bind_import_targets(paf, targets):
    """Check that an imported PAF was mapped against exactly `targets` (a PAF of a subset or of
    another REFDB state is refused). Evidence, first found: targets.json beside the PAF
    (refdb.poplar_script: cluster_targets_digest = targets_digest of its local target files,
    and gids_sha256 of its gid order) must equal this run's digest and gid order; else a
    listing (targets.tsv beside it, or <paf>.targets.tsv) must list this run's genome ids in
    this run's order. Neither: refused. Returns {how, path}."""
    d = os.path.dirname(os.path.abspath(paf))
    gids = [C.fasta_stem(t) for t in targets]
    tj = os.path.join(d, "targets.json")
    if os.path.isfile(tj):
        rec = C.read_json(tj)
        want = rec.get("cluster_targets_digest")
        have = targets_digest(targets)
        if want is None:
            raise ValueError(f"{tj}: no cluster_targets_digest (written by another version?)")
        if {k: want.get(k) for k in ("n", "bytes", "sha256")} != have:
            raise ValueError(f"{paf}: mapped against other targets ({tj}: {want['n']} files, "
                             f"{want['bytes']} bytes; this run: {have['n']} files, "
                             f"{have['bytes']} bytes, sha256 equal: "
                             f"{want.get('sha256') == have['sha256']}). Pass the job's own list "
                             f"(--targets-list <launcher>.targets.tsv) or remap")
        gsha = hashlib.sha256("\n".join(gids).encode()).hexdigest()
        if rec.get("gids_sha256") and rec["gids_sha256"] != gsha:
            raise ValueError(f"{tj}: the same files in another order (the index partition and "
                             f"so the hits depend on it); pass the targets in gid order")
        return dict(how="targets.json", path=tj, n=len(gids))
    for lp in (os.path.join(d, "targets.tsv"), os.path.abspath(paf) + ".targets.tsv"):
        if os.path.isfile(lp):
            lg = _listing_gids(lp)
            if lg != gids:
                miss, extra = sorted(set(gids) - set(lg)), sorted(set(lg) - set(gids))
                raise ValueError(
                    f"{paf}: its target listing {lp} ({len(lg)} genomes) is not this run's "
                    f"{len(gids)} targets in order ({len(miss)} missing, e.g. {miss[:3]}; "
                    f"{len(extra)} extra, e.g. {extra[:3]})")
            return dict(how="listing", path=lp, n=len(gids))
    raise FileNotFoundError(
        f"{paf}: no record of the targets it was mapped against (targets.json from "
        f"refdb.poplar_script, or targets.tsv / {os.path.basename(paf)}.targets.tsv); a PAF of "
        f"a subset of the targets would otherwise pass")


def paf_import_record(paf, kind, *, n_queries=None, targets=None):
    """Check a PAF mapped elsewhere (refdb.poplar_script's hits.paf.gz) before it replaces this
    run's mapping of `kind`. Its minimap2 log (<paf>.log as fragsearch.map_fragments writes it,
    else minimap2.log beside it as the poplar job does) must hold a '[M::main] CMD:' line (the
    last run counts) with this kind's preset, every frozen flag (values equal) and a split index
    (--split-prefix, DESIGN 11), and minimap2.version (when present) must equal the local
    binary's version. n_queries (the pool's query count: contigs, or 2 x read pairs): the log's
    run must have mapped exactly that many sequences (with --split-prefix minimap2 logs each
    batch once per index part and once more in the merge). targets: bind_import_targets.
    query_sha256: from done.json or query.sha256 beside the PAF when present (compared by the
    caller), else 'unverified'. Returns the record stored in the map stage (path, stamps, CMD,
    -I, -N, targets binding). Query order, lengths and target genomes are also checked when the
    PAF is read (tophits_from_pafs)."""
    paf = os.path.abspath(paf)
    if not os.path.isfile(paf):
        raise FileNotFoundError(paf)
    d = os.path.dirname(paf)
    logs = [paf + ".log", os.path.join(d, "minimap2.log")]      # map_fragments', poplar job's
    log = next((x for x in logs if os.path.isfile(x)), None)
    if log is None:
        raise FileNotFoundError(f"neither {logs[0]} nor {logs[1]}: an imported PAF needs its "
                                f"run's minimap2 log (the CMD line) to check the flags")
    cmd, n_parts, n_mapped = _last_log_run(log)
    if not cmd:
        raise ValueError(f"{log}: no '[M::main] CMD:' line (minimap2 did not finish?)")
    preset, extra = ((CONTIG_PRESET, CONTIG_MM_EXTRA) if kind == "contig"
                     else (READ_PRESET, READ_MM_EXTRA))
    problems = []
    if _opt(cmd, "-x") != preset:
        problems.append(f"-x {_opt(cmd, '-x')} (want {preset})")
    for flag, val in _flag_pairs(list(extra)):
        if val is None and flag not in cmd:
            problems.append(f"{flag} missing")
        elif val is not None and _opt(cmd, flag) != val:
            problems.append(f"{flag} {_opt(cmd, flag)} (want {val})")
    if "--split-prefix" not in cmd:
        problems.append("--split-prefix missing (DESIGN 11: always a split index)")
    if problems:
        raise ValueError(f"{log}: the imported {kind} PAF was mapped with other flags: "
                         f"{'; '.join(problems)}")
    if n_queries is not None:
        if n_parts < 1 or n_mapped != int(n_queries) * (n_parts + 1):
            raise ValueError(
                f"{log}: its run mapped {n_mapped} sequences over {n_parts} index part(s); the "
                f"pool's {kind} queries are {n_queries} (expected {n_queries} x "
                f"{n_parts + 1}): a PAF of another query file?")
    vf = os.path.join(d, "minimap2.version")
    version = open(vf).read().strip() if os.path.isfile(vf) else None
    local = C.tool_version(C.MINIMAP2, "--version")
    if version is not None and local and not local.startswith("unavailable") \
            and version != local:
        raise ValueError(f"{vf}: minimap2 {version}, the local binary is {local}")
    binding = bind_import_targets(paf, targets) if targets is not None else None
    done = (C.read_json(os.path.join(d, "done.json"))
            if os.path.isfile(os.path.join(d, "done.json")) else None)
    qsha = (done or {}).get("query_sha256")
    qf = os.path.join(d, "query.sha256")
    if qsha is None and os.path.isfile(qf):
        qsha = (open(qf).read().split() or [None])[0]
    n_cap = _opt(cmd, "-N")
    return dict(path=paf, stamp=_stamp(paf), log=_stamp(log), cmd=" ".join(cmd), preset=preset,
                split_index=_opt(cmd, "-I"), threads=_opt(cmd, "-t"),
                n_cap=int(n_cap) if n_cap else 5, minimap2=version or "unrecorded",
                n_index_parts=n_parts, n_sequences_mapped=n_mapped, targets_binding=binding,
                job_query_sha256=qsha or "unverified", done=done)


# ================================================================================ top hits
def _paf_block(f):
    """fragsearch's PAF-row parse (its Block shape), copied so that this module's PAF iterator
    does not need fragsearch.iter_paf's set of every query name (GBs at read scale)."""
    tags = {}
    for t in f[12:]:
        if t[2:5] in (":i:", ":A:"):
            tags[t[:2]] = t[5:]
    return F.Block(target=f[5], genome=F.genome_of(f[5]), qs=int(f[2]), qe=int(f[3]),
                   strand=f[4], ts=int(f[7]), te=int(f[8]), matches=int(f[9]), blen=int(f[10]),
                   mapq=int(f[11]), tp=tags.get("tp", "P"), AS=int(tags.get("AS", 0)),
                   ms=int(tags.get("ms", tags.get("AS", 0))), s1=int(tags.get("s1", 0)))


def iter_paf_runs(path):
    """Yield (query, qlen, [Block]) per run of consecutive rows of one query (callers check the
    order of their own query indices)."""
    cur, qlen, blocks = None, None, []
    with C.open_text(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            if f[0] != cur:
                if cur is not None:
                    yield cur, qlen, blocks
                cur, qlen, blocks = f[0], int(f[1]), []
            blocks.append(_paf_block(f))
    if cur is not None:
        yield cur, qlen, blocks


def genome_hits(blocks):
    """{gid: (score, matches, aligned_columns)} of one query via fragsearch.aggregate_blocks.
    aligned_columns = matches / identity, which recovers fragsearch's sum of aligned columns
    (gaps excluded; identity = matches / aligned columns since 2026-12-03 16:16 CST) exactly,
    because both are integers. The third element was PAF col11 (block length, gaps included)
    under the earlier identity; the pilot's identities moved accordingly (README section 4)."""
    out = {}
    for g, h in F.aggregate_blocks(blocks).items():
        m = float(h["matches"])
        ident = float(h["identity"])
        out[g] = (float(h["score"]), m, float(round(m / ident)) if ident > 0 else 0.0)
    return out


def merge_mates(*mates):
    """Per-genome sum of (score, matches, aligned_columns) over the mates of a pair."""
    out = {}
    for h in mates:
        for g, (s, m, b) in h.items():
            if g in out:
                s0, m0, b0 = out[g]
                out[g] = (s0 + s, m0 + m, b0 + b)
            else:
                out[g] = (s, m, b)
    return out


def decide_tophits(hits, *, ratio=TOPHIT_RATIO, max_tophits=MAX_TOPHITS):
    """hits {gid: (score, matches, aligned_columns)} -> (status, n_top, best_gid, best_identity, top)
    with top = [(gid, score / best, identity)] sorted by score, identity, gid (the best first;
    fragsearch.to_record's order). status TH_NO_HIT when nothing scores > 0, TH_UNINFORMATIVE
    when more than max_tophits genomes reach ratio x best (top is then empty)."""
    if not hits:
        return TH_NO_HIT, 0, None, None, []
    best = max(v[0] for v in hits.values())
    if best <= 0:
        return TH_NO_HIT, 0, None, None, []
    thr = ratio * best - 1e-9
    top = [(g, s / best, (m / b) if b > 0 else 0.0) for g, (s, m, b) in hits.items() if s >= thr]
    top.sort(key=lambda t: (-t[1], -t[2], str(t[0])))
    if len(top) > max_tophits:
        return TH_UNINFORMATIVE, len(top), top[0][0], top[0][2], []
    return TH_OK, len(top), top[0][0], top[0][2], top


def cap_upper_bound(queries):
    """Upper bound of the merged score of a genome that minimap2's -N cap may have dropped from
    a fragment's hit lists, None when no query reached the cap. queries: [(hits, capped, low)]
    per query of the fragment (a contig: one; a pair: its mates), hits {gid: (score, ...)} from
    genome_hits, capped = the query has >= -N secondary rows, low = its lowest kept AS.

    A genome missing from a capped query scored at most `low` there; on a query whose list is
    not capped it scored what that list says (0 when absent: the list is complete). The bound
    is the largest such sum over the genomes reported on some query but missing from a capped
    one, and over a genome reported nowhere (the sum of the capped queries' `low`). `low` is a
    proxy, not a guarantee: minimap2 keeps the -N best chains by chain score (s1), not by AS,
    so a dropped genome can out-score the lowest kept AS (probe 2026-12-03: 10 of 168 capped
    pairs that this rule kept lost one genome of ~17; DESIGN 9 note)."""
    if not any(c for _, c, _ in queries):
        return None
    ub = float(sum(lo for _, c, lo in queries if c))          # reported nowhere
    for g in set().union(*(h.keys() for h, _, _ in queries)):
        s, partial = 0.0, False
        for h, c, lo in queries:
            v = h.get(g)
            if v is not None:
                s += v[0]
            elif c:
                s += lo
                partial = True
        if partial and s > ub:
            ub = s
    return ub


class _TopHitBuilder:
    """Accumulates per-fragment decisions into compact arrays (array module, 4 bytes an entry)."""

    def __init__(self, n, ratio, max_tophits, cap_rule=None):
        self.n = n
        self.ratio, self.max_tophits, self.cap_rule = ratio, max_tophits, cap_rule
        self.status = np.full(n, TH_NO_HIT, dtype=np.int8)
        self.n_top = np.zeros(n, dtype=np.int32)
        self.best_g = np.full(n, -1, dtype=np.int32)
        self.best_id = np.full(n, np.nan, dtype=np.float32)
        self.capped = np.zeros(n, dtype=bool)
        self.cap_trunc = np.zeros(n, dtype=bool)
        self.rows, self.gidx = array.array("q"), array.array("i")
        self.w, self.ident = array.array("f"), array.array("f")
        self.vocab, self._gi = [], {}

    def gi(self, g):
        i = self._gi.get(g)
        if i is None:
            i = self._gi[g] = len(self.vocab)
            self.vocab.append(g)
        return i

    def add(self, row, hits, capped, queries=None):
        """queries: [(hits, capped, low)] per query (cap_upper_bound), for the cap rule."""
        st, n_top, bg, bid, top = decide_tophits(hits, ratio=self.ratio,
                                                 max_tophits=self.max_tophits)
        if st == TH_OK and capped and self.cap_rule and queries:
            ub = cap_upper_bound(queries)
            best = max(v[0] for v in hits.values())
            if ub is not None and ub >= self.ratio * best - 1e-9:
                st, top = TH_UNINFORMATIVE, []          # the set may be truncated
                self.cap_trunc[row] = True
        self.status[row] = st
        self.n_top[row] = n_top
        self.capped[row] = capped
        if bg is not None:
            self.best_g[row] = self.gi(bg)
            self.best_id[row] = bid
        for g, w, idn in top:
            self.rows.append(row)
            self.gidx.append(self.gi(g))
            self.w.append(w)
            self.ident.append(idn)

    def arrays(self):
        rows = np.frombuffer(self.rows, dtype=np.int64) if len(self.rows) else np.zeros(0, np.int64)
        if len(rows) > 1 and np.any(np.diff(rows) < 0):
            raise AssertionError("top-hit rows not in pool order")
        indptr = np.zeros(self.n + 1, dtype=np.int64)
        np.cumsum(np.bincount(rows, minlength=self.n), out=indptr[1:])
        return dict(status=self.status, n_top=self.n_top, best_g=self.best_g,
                    best_id=self.best_id, capped=self.capped, cap_trunc=self.cap_trunc,
                    indptr=indptr,
                    gidx=np.frombuffer(self.gidx, dtype=np.int32).copy(),
                    w=np.frombuffer(self.w, dtype=np.float32).copy(),
                    ident=np.frombuffer(self.ident, dtype=np.float32).copy(),
                    vocab=np.asarray(self.vocab, dtype=str))


def _n_cap(extra):
    ex = list(extra)
    return int(ex[ex.index("-N") + 1]) if "-N" in ex else 5


def _query_info(blocks, hits, cap):
    """(hits, capped, lowest kept AS) of one query's PAF rows (cap_upper_bound's input)."""
    return (hits, sum(1 for x in blocks if x.tp == "S") >= cap,
            float(min(x.AS for x in blocks)) if blocks else 0.0)


def tophits_from_pafs(n_contigs, n_pairs, contig_paf=None, read_paf=None, *,
                      ratio=TOPHIT_RATIO, max_tophits=MAX_TOPHITS, cap_contig=None,
                      cap_read=None, contig_len=None, pair_len=None, allowed_genomes=None,
                      cap_rule="module"):
    """Top-hit arrays over the pool (rows: contigs 0..n_contigs-1 = 'c<i>', then pairs
    n_contigs + j = 'r<j>/1|2'). Fragments without a PAF row stay TH_NO_HIT. Returns the dict
    of arrays (see _TopHitBuilder.arrays).

    Checks (a PAF of another query file or target set is refused): queries in pool order and in
    range; with contig_len / pair_len, a contig's PAF length equals its pool length and a pair's
    mates add up to the pair's length (one mate: at most it); with allowed_genomes, every hit
    genome is in that set. cap_contig / cap_read: the -N of the minimap2 run (default: the
    frozen flags' 50).

    Cap rule (cap_rule; 'module': this module's CAP_RULE at call time, None: off). A query with
    >= -N secondary rows ('capped') may have lost genomes. An informative fragment with a capped
    query becomes 'uninformative' (cap_trunc) when cap_upper_bound - what a dropped genome could
    have scored - reaches ratio x best, i.e. when a dropped genome could belong to its top-hit
    set; otherwise it is kept (its set is complete up to the bound's proxy)."""
    rule = CAP_RULE if cap_rule == "module" else cap_rule
    b = _TopHitBuilder(n_contigs + n_pairs, ratio, max_tophits, cap_rule=rule)
    cap_c = cap_contig if cap_contig is not None else _n_cap(CONTIG_MM_EXTRA)
    cap_r = cap_read if cap_read is not None else _n_cap(READ_MM_EXTRA)

    def genomes_ok(paf, q, hits):
        if allowed_genomes is not None:
            bad = [g for g in hits if g not in allowed_genomes]
            if bad:
                raise ValueError(f"{paf}: query {q} hits {bad[:3]}, not in the target list "
                                 f"(mapped against other targets?)")
        return hits

    if contig_paf and n_contigs:
        last = -1
        for q, qlen, blocks in iter_paf_runs(contig_paf):
            if not q.startswith("c"):
                raise ValueError(f"{contig_paf}: unexpected query {q}")
            i = int(q[1:])
            if i <= last or i >= n_contigs:
                raise ValueError(f"{contig_paf}: query {q} out of order or out of range")
            if contig_len is not None and int(qlen) != int(contig_len[i]):
                raise ValueError(f"{contig_paf}: {q} is {qlen} bp, the pool's c{i} "
                                 f"{int(contig_len[i])} bp (PAF of another query file?)")
            last = i
            qi = _query_info(blocks, genomes_ok(contig_paf, q, genome_hits(blocks)), cap_c)
            b.add(i, qi[0], qi[1], [qi])
    if read_paf and n_pairs:
        cur, acc, last, qsum, mates_seen = None, [], -1, 0, set()

        def close():
            if pair_len is not None and len(acc) == 2 and qsum != int(pair_len[cur]):
                raise ValueError(f"{read_paf}: pair r{cur} mates add up to {qsum} bp, the "
                                 f"pool's pair {int(pair_len[cur])} bp (PAF of another query "
                                 f"file?)")
            b.add(n_contigs + cur, merge_mates(*(a[0] for a in acc)), any(a[1] for a in acc),
                  acc)

        for q, qlen, blocks in iter_paf_runs(read_paf):
            base, _, mate = q.rpartition("/")
            if not base.startswith("r") or mate not in ("1", "2"):
                raise ValueError(f"{read_paf}: unexpected query {q}")
            j = int(base[1:])
            if j != cur:
                if cur is not None:
                    close()
                if j <= last or j >= n_pairs:
                    raise ValueError(f"{read_paf}: pair {j} out of order or out of range "
                                     f"(its mates must be adjacent)")
                cur, acc, last, qsum, mates_seen = j, [], j, 0, set()
            if mate in mates_seen:
                raise ValueError(f"{read_paf}: {q} appears in two separate runs of rows "
                                 f"(rows of one query must be adjacent)")
            mates_seen.add(mate)
            if pair_len is not None and int(qlen) > int(pair_len[j]):
                raise ValueError(f"{read_paf}: {q} is {qlen} bp, longer than the pool's pair "
                                 f"r{j} ({int(pair_len[j])} bp)")
            qsum += int(qlen)
            acc.append(_query_info(blocks, genomes_ok(read_paf, q, genome_hits(blocks)), cap_r))
        if cur is not None:
            close()
    return b.arrays()


# =========================================================================== reference ANI
SKANI_TRIANGLE_COLUMNS = ("Ref_file", "Query_file", "ANI", "Align_fraction_ref",
                          "Align_fraction_query")


def parse_skani_triangle(source):
    """Edges [(g, h, ani, af_query, af_ref)] of `skani triangle -E` output (a path, gzipped or
    not, or an iterable of lines): g = skani's query genome, h = its reference genome (FASTA
    file stems), ani and both aligned fractions in %. Columns are found by header name (skani
    0.3.2 prints Align_fraction_ref before Align_fraction_query). Self pairs are dropped; the
    list is sorted by (g, h). No filter on ANI or AF: callers apply tau and NBHD_AF_MIN."""
    if isinstance(source, (str, os.PathLike)):
        with C.open_text(os.fspath(source)) as fh:
            lines = fh.read().splitlines()
    else:
        lines = [x.rstrip("\n") for x in source]
    lines = [x for x in lines if x.strip()]
    if not lines:
        return []
    head = lines[0].split("\t")
    miss = [c for c in SKANI_TRIANGLE_COLUMNS if c not in head]
    if miss:
        raise ValueError(f"not skani triangle -E output: no column(s) {miss} in {head[:7]}")
    ir, iq, ia, ifr, ifq = (head.index(c) for c in SKANI_TRIANGLE_COLUMNS)
    out = []
    for i, line in enumerate(lines[1:], 2):
        f = line.split("\t")
        if len(f) < len(head):
            raise ValueError(f"skani triangle output line {i}: {len(f)} fields, {len(head)} "
                             f"in the header")
        g, h = C.fasta_stem(f[iq]), C.fasta_stem(f[ir])
        if g != h:
            out.append((g, h, float(f[ia]), float(f[ifq]), float(f[ifr])))
    out.sort(key=lambda e: (e[0], e[1]))
    return out


def _fasta_of(path_of, g):
    p = path_of(g) if callable(path_of) else path_of.get(g)
    if not p:
        raise KeyError(f"no FASTA for genome {g} (path_of)")
    return os.path.abspath(os.fspath(p))


def ani_cache_key(gids, path_of):
    """(sha256, listing) of an ANI computation: sha256 over the sorted [gid, path, size,
    mtime_ns] rows of the genomes' FASTAs (path_of: {gid: path} or a callable), the skani
    version and SKANI_TRIANGLE_OPTIONS. Threads are not part of it (they change no value)."""
    rows = []
    for g in sorted({str(x) for x in gids}):
        p = _fasta_of(path_of, g)
        st = os.stat(p)
        rows.append([g, p, int(st.st_size), int(st.st_mtime_ns)])
    blob = json.dumps({"genomes": rows, "ani": ani_tool()}, sort_keys=True)
    return hashlib.sha256(blob.encode()).hexdigest(), rows


def ani_need_gb(total_bp):
    """Peak-RSS estimate (GB) of one skani triangle over total_bp bases: SKANI_TRIANGLE_SAFETY
    x the fit of SKANI_TRIANGLE_GB (measured on 57-200 panel genomes, 0.21-0.67 Gbp, at -t 4),
    at least 1 GB."""
    a, b = SKANI_TRIANGLE_GB
    return round(max(1.0, SKANI_TRIANGLE_SAFETY * (a + b * float(total_bp) / 1e9)), 2)


def _run_measured(cmd, log_path):
    """Run cmd (stdout and stderr to log_path); (exit code, seconds, peak RSS GB of that process
    alone: os.wait4's rusage, not RUSAGE_CHILDREN, which keeps the largest child of the whole
    process, e.g. an earlier minimap2)."""
    C.check_writable(log_path)
    t0 = time.time()
    with open(log_path, "a") as lh:
        lh.write(f"[{C.now_ct()}] {' '.join(map(str, cmd))}\n")
        lh.flush()
        p = subprocess.Popen([str(c) for c in cmd], stdout=lh, stderr=subprocess.STDOUT)
        _, status, ru = os.wait4(p.pid, 0)
    p.returncode = rc = os.waitstatus_to_exitcode(status)
    return rc, time.time() - t0, ru.ru_maxrss / 1048576


def reference_ani(gids, path_of, *, threads=4, cache_dir, mem_guard=True, force=False):
    """ANI among the genomes `gids` for the nbhd rules: one `skani triangle` (common.SKANI;
    -t threads, SKANI_TRIANGLE_OPTIONS = sparse -E rows of every pair skani reports, the FASTAs
    from path_of ({gid: path} or a callable) listed with -l), parsed by parse_skani_triangle
    to edges [(g, h, ani, af_query, af_ref)] (genome = file stem; tau and the AF rule are the
    caller's). Cached under cache_dir as skani_triangle.<key16>.tsv.gz + .json, keyed by
    ani_cache_key (the genomes' gid, path, size and mtime_ns, skani's version, the options): a
    record with the same key whose output still has its recorded sha256 is reused without
    running skani, unless force (run() passes it for --redo ani), which runs skani and rewrites
    the cache. mem_guard: guard_memory(ani_need_gb) first. Seconds and peak RSS (of the skani
    process alone) are logged and recorded. Returns (edges, record)."""
    key, listing = ani_cache_key(gids, path_of)
    C.check_writable(os.path.join(cache_dir, "x"))
    os.makedirs(cache_dir, exist_ok=True)
    base = os.path.join(cache_dir, f"skani_triangle.{key[:16]}")
    out, rec_path = base + ".tsv.gz", base + ".json"
    if not force and os.path.isfile(out) and os.path.isfile(rec_path):
        try:
            rec = C.read_json(rec_path)
        except ValueError:
            rec = {}
        if rec.get("key") == key and (rec.get("output") or {}).get("sha256") == \
                C.sha256_file(out):
            edges = parse_skani_triangle(out)
            C.log(f"skani triangle: {rec.get('n_genomes')} genomes, {len(edges)} pairs from the "
                  f"cache {out}", STAGE)
            return edges, dict(rec, cached=True)
    stems = [r[0] for r in listing]
    total_bp = sum(r[2] * (4 if r[1].endswith(".gz") else 1) for r in listing)
    rec = dict(key=key, n_genomes=len(listing),
               genomes_sha256=hashlib.sha256("\n".join(stems).encode()).hexdigest(),
               total_bp_estimate=int(total_bp), ani=ani_tool(), threads=int(threads),
               cmd=None, seconds=0.0, peak_rss_gb=None, memory_guard=None)
    if len(listing) >= 2:
        need = ani_need_gb(total_bp)
        if mem_guard:
            rec["memory_guard"] = dict(need_gb=need, keep_free_gb=KEEP_FREE_GB,
                                       available_gb=guard_memory(need, "skani triangle"))
        lst, raw, log = base + ".list", f"{base}.tsv.part{os.getpid()}", base + ".log"
        with C.atomic_open(lst) as fh:
            fh.write("".join(f"{r[1]}\n" for r in listing))
        cmd = [C.SKANI, "triangle", "-t", str(max(1, int(threads))), *SKANI_TRIANGLE_OPTIONS,
               "-l", lst, "-o", raw]
        C.log("run: " + " ".join(map(str, cmd)), STAGE)
        try:
            rc, secs, peak = _run_measured(cmd, log)
            if rc != 0 or not os.path.isfile(raw):
                raise RuntimeError(f"skani triangle failed (exit {rc}); see {log}")
            with open(raw) as src, C.atomic_open(out) as dst:
                shutil.copyfileobj(src, dst)
        finally:
            with contextlib.suppress(OSError):
                os.remove(raw)
        rec.update(cmd=" ".join(map(str, cmd)), seconds=round(secs, 2),
                   peak_rss_gb=round(peak, 3), log=log)
    else:                                   # nothing to compare: an empty table, no skani run
        with C.atomic_open(out) as dst:
            dst.write("\t".join(SKANI_TRIANGLE_COLUMNS) + "\n")
    edges = parse_skani_triangle(out)
    rec.update(output=dict(path=out, size=os.path.getsize(out), sha256=C.sha256_file(out)),
               n_pairs=len(edges), created=C.now_ct(), cached=False)
    C.write_json(rec_path, rec)
    C.log(f"skani triangle: {len(listing)} genomes ({total_bp / 1e9:.3f} Gbp), {len(edges)} "
          f"pairs in {rec['seconds']} s, peak RSS {rec['peak_rss_gb']} GB", STAGE)
    return edges, dict(rec, cached=False)


# ========================================================================= neighbourhoods
def _informative(th):
    """(ok_rows, sub_indptr, ent): the informative fragments' pool rows, the CSR row pointer of
    their top-hit entries and those entries' positions in th's entry arrays."""
    ok_rows = np.flatnonzero(th["status"] == TH_OK)
    starts, ends = th["indptr"][ok_rows], th["indptr"][ok_rows + 1]
    cnt = ends - starts
    sub_indptr = np.zeros(len(ok_rows) + 1, dtype=np.int64)
    np.cumsum(cnt, out=sub_indptr[1:])
    return ok_rows, sub_indptr, _ranges(starts, cnt)


def vocab_genomes(th):
    """Sorted genome ids of every genome in an informative fragment's top-hit set: the
    neighbourhood nodes of the nbhd and cohit rules and the genomes of the ani stage (th's
    vocab also holds best hits of uninformative fragments, which are not nodes)."""
    _, _, ent = _informative(th)
    return sorted({str(th["vocab"][i]) for i in np.unique(th["gidx"][ent])})


def components(nodes, pairs, n_total):
    """Single-linkage neighbourhoods: connected components of the vocab indices `nodes` joined
    by `pairs` ((i, j) vocab indices; a pair touching a non-node is ignored). Returns
    (comp, n_comp): comp[i] = neighbourhood id of vocab index i (ids 0.. in the order of each
    component's smallest vocab index), -1 outside the nodes."""
    import scipy.sparse as sp
    from scipy.sparse.csgraph import connected_components
    nodes = np.unique(np.asarray(nodes, dtype=np.int64))
    comp = np.full(int(n_total), -1, dtype=np.int64)
    m = len(nodes)
    if m == 0:
        return comp, 0
    pos = np.full(int(n_total), -1, dtype=np.int64)
    pos[nodes] = np.arange(m)
    P = np.asarray(list(pairs), dtype=np.int64).reshape(-1, 2)
    a, b = pos[P[:, 0]], pos[P[:, 1]]
    keep = (a >= 0) & (b >= 0)
    A = sp.coo_matrix((np.ones(int(keep.sum())), (a[keep], b[keep])), shape=(m, m)).tocsr()
    n_comp, lab = connected_components(A, directed=False)
    _, first = np.unique(lab, return_index=True)
    remap = np.empty(n_comp, dtype=np.int64)
    remap[np.argsort(first, kind="stable")] = np.arange(n_comp)
    comp[nodes] = remap[lab]
    return comp, int(n_comp)


def ani_pairs(vocab, nodes, ani_edges, tau, af_min=NBHD_AF_MIN):
    """Vocab-index pairs of the ANI edges that join two nodes: skani ANI >= tau and
    max(AF_query, AF_ref) >= af_min. Returns (pairs, counts)."""
    gi = {str(g): i for i, g in enumerate(vocab)}
    node_set = {int(i) for i in nodes}
    pairs, n_nodes_pairs, n_tau = [], 0, 0
    for g, h, ani, afq, afr in ani_edges:
        i, j = gi.get(str(g)), gi.get(str(h))
        if i is None or j is None or i == j or i not in node_set or j not in node_set:
            continue
        n_nodes_pairs += 1
        if float(ani) < tau:
            continue
        n_tau += 1
        if max(float(afq), float(afr)) < af_min:
            continue
        pairs.append((i, j))
    return pairs, dict(n_pairs_reported=n_nodes_pairs, n_pairs_ani_ge_tau=n_tau,
                       n_edges=len(pairs))


def cohit_pairs(sub_indptr, gcol, n_genomes, *, min_co=COHIT_MIN, jaccard=COHIT_JACCARD):
    """Vocab-index pairs (g, h) that >= min_co informative fragments hold together, with
    co / (df_g + df_h - co) >= jaccard (rows: the informative top-hit sets as CSR
    (sub_indptr, gcol); df = number of those sets holding the genome). Returns (pairs, counts)."""
    import scipy.sparse as sp
    n = len(sub_indptr) - 1
    gcol = np.asarray(gcol, dtype=np.int64)
    if n == 0 or len(gcol) == 0:
        return [], dict(n_pairs_co_min=0, n_edges=0)
    B = sp.csr_matrix((np.ones(len(gcol)), gcol, np.asarray(sub_indptr, dtype=np.int64)),
                      shape=(n, int(n_genomes)))
    df = np.bincount(gcol, minlength=int(n_genomes)).astype(np.int64)
    Co = (B.T @ B).tocoo()
    r, c = Co.row.astype(np.int64), Co.col.astype(np.int64)
    co = np.rint(Co.data).astype(np.int64)
    m = (r < c) & (co >= min_co)
    r, c, co = r[m], c[m], co[m]
    keep = co / (df[r] + df[c] - co) >= jaccard
    return (list(zip(r[keep].tolist(), c[keep].tolist())),
            dict(n_pairs_co_min=int(m.sum()), n_edges=int(keep.sum())))


NBHD_GROUPS_LISTED = 100       # multi-genome neighbourhoods listed in the record (largest first)


def neighbourhoods(th, rule, *, ani_edges=None):
    """The neighbourhoods of an nbhd or cohit rule over the informative top-hit genomes:
    (comp, record) with comp[vocab index] = neighbourhood id (-1 for genomes in no informative
    set). nbhd rules: ANI edges (reference_ani) with ANI >= tau and max AF >= NBHD_AF_MIN;
    'cohit': cohit_pairs. Single linkage (components)."""
    s = rule_spec(rule)
    G = len(th["vocab"])
    ok_rows, sub_indptr, ent = _informative(th)
    gcol = th["gidx"][ent]
    nodes = np.unique(gcol)
    if s["kind"] in ("nbhd-pre", "nbhd-post"):
        if ani_edges is None:
            raise ValueError(f"rule {rule!r} needs ani_edges (reference_ani)")
        pairs, counts = ani_pairs(th["vocab"], nodes, ani_edges, s["tau"])
    elif s["kind"] == "cohit":
        pairs, counts = cohit_pairs(sub_indptr, gcol, G)
    else:
        raise ValueError(f"rule {rule!r} has no neighbourhoods")
    comp, n_comp = components(nodes, pairs, G)
    sizes = np.bincount(comp[nodes], minlength=n_comp) if n_comp else np.zeros(0, int)
    multi = [int(x) for x in np.argsort(-sizes, kind="stable") if sizes[x] > 1]
    groups = [sorted(str(th["vocab"][i]) for i in np.flatnonzero(comp == x))
              for x in multi[:NBHD_GROUPS_LISTED]]
    return comp, dict(n_nodes=int(len(nodes)), n_neighbourhoods=n_comp,
                      n_singletons=int((sizes == 1).sum()),
                      largest=int(sizes.max()) if n_comp else 0, n_multi=len(multi),
                      groups=groups, edges=counts)


def project_rows(sub_indptr, gcol, w, comp, n_comp):
    """Rows (CSR sub_indptr, gcol, w) projected onto neighbourhoods: W'[f, n] = max over g in n
    of W[f, g]. Returns (indptr, cols, w') with each row's columns ascending."""
    n = len(sub_indptr) - 1
    cnt = np.diff(np.asarray(sub_indptr, dtype=np.int64))
    if n == 0 or int(cnt.sum()) == 0:
        return np.zeros(n + 1, np.int64), np.zeros(0, np.int64), np.zeros(0, np.float64)
    col = comp[np.asarray(gcol, dtype=np.int64)]
    if (col < 0).any():
        raise ValueError("a top-hit genome outside the neighbourhood nodes")
    nc = max(int(n_comp), 1)
    key = np.repeat(np.arange(n, dtype=np.int64), cnt) * nc + col
    uniq, inv = np.unique(key, return_inverse=True)
    wmax = np.full(len(uniq), -np.inf)
    np.maximum.at(wmax, inv, np.asarray(w, dtype=np.float64))
    indptr = np.zeros(n + 1, dtype=np.int64)
    np.cumsum(np.bincount(uniq // nc, minlength=n), out=indptr[1:])
    return indptr, uniq % nc, wmax


def merge_by_lead(th, rows, labels, comp):
    """'nbhd-post': clusters whose lead genomes lie in one neighbourhood are merged (union-find
    over the clusters), then renumbered by size (relabel_by_size). A cluster's lead genome is
    its first consensus reference in consensus_clusters' order (max support, then mean
    identity, then gid). Returns (labels, record)."""
    labels = np.asarray(labels, dtype=np.int64)
    K = int(labels.max()) + 1 if len(labels) else 0
    if K == 0:
        return labels, dict(n_clusters_kmeans=0, n_clusters_merged=0, n_merge_groups=0,
                            merge_groups=[])
    cls = consensus_clusters(th, rows, labels, np.zeros(len(th["status"]), dtype=np.int64))
    gi = {str(g): i for i, g in enumerate(th["vocab"])}
    # dense labels give every cluster a member, hence a reference; an empty one merges with none
    lead = [c["refs"][0]["genome_id"] if c["refs"] else None for c in cls]
    nb = [int(comp[gi[g]]) if g is not None else -1 - c for c, g in enumerate(lead)]
    parent = list(range(K))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    first = {}
    for c in range(K):
        if nb[c] in first:
            ra, rb = find(c), find(first[nb[c]])
            parent[max(ra, rb)] = min(ra, rb)
        else:
            first[nb[c]] = c
    root = np.array([find(c) for c in range(K)], dtype=np.int64)
    merged = relabel_by_size(root[labels])
    groups = collections.defaultdict(list)
    for c in range(K):
        groups[int(root[c])].append(c)
    mg = [dict(clusters=v, leads=[lead[c] for c in v], neighbourhood=nb[v[0]])
          for v in groups.values() if len(v) > 1]
    return merged, dict(n_clusters_kmeans=K, n_clusters_merged=int(merged.max()) + 1,
                        n_merge_groups=len(mg), merge_groups=mg)


def refset_labels(th, ok_rows):
    """'refset': one cluster per key = the sorted genome ids of a fragment's top-hit entries
    whose stored weight is exactly 1 (score == best, as stored); labels by size
    (relabel_by_size). Returns (labels, n_keys, n_tied: fragments whose key holds > 1 genome)."""
    ok_rows = np.asarray(ok_rows, dtype=np.int64)
    n = len(ok_rows)
    if n == 0:
        return np.zeros(0, np.int64), 0, 0
    starts, ends = th["indptr"][ok_rows], th["indptr"][ok_rows + 1]
    cnt = ends - starts
    ent = _ranges(starts, cnt)
    vocab = th["vocab"]
    G = len(vocab)
    rank = np.empty(G, dtype=np.int64)
    rank[np.argsort(np.asarray(vocab, dtype=str), kind="stable")] = np.arange(G)
    top = np.asarray(th["w"])[ent] == np.float32(1.0)
    r_t = np.repeat(np.arange(n, dtype=np.int64), cnt)[top]
    g_t = rank[np.asarray(th["gidx"])[ent][top]]
    order = np.lexsort((g_t, r_t))
    r_t, g_t = r_t[order], g_t[order]
    bounds = np.searchsorted(r_t, np.arange(n + 1))
    nk = np.diff(bounds)
    if (nk == 0).any():
        raise AssertionError("an informative fragment without a top-hit entry of weight 1")
    lab = np.empty(n, dtype=np.int64)
    single = nk == 1
    lab[single] = g_t[bounds[:-1][single]]
    tied = np.flatnonzero(~single)
    keys = {}
    for i in tied:
        t = tuple(g_t[bounds[i]:bounds[i + 1]].tolist())
        lab[i] = G + keys.setdefault(t, len(keys))
    labels = relabel_by_size(lab)
    return labels, int(labels.max()) + 1, int(len(tied))


# ================================================================================= vectors
def tfidf_rows(indptr, gidx, w, n_genomes):
    """X = rows of W * idf, L2-normalised (scipy CSR, float64), for the rows given by the CSR
    (indptr, gidx, w). idf(g) = log(N / df(g)), N = number of rows. Rows that become all-zero
    use their unweighted W row. Returns (X, idf, df, n_fallback)."""
    import scipy.sparse as sp
    n = len(indptr) - 1
    B = sp.csr_matrix((np.asarray(w, dtype=np.float64), np.asarray(gidx), np.asarray(indptr)),
                      shape=(n, n_genomes))
    df = np.bincount(np.asarray(gidx, dtype=np.int64), minlength=n_genomes)
    idf = np.zeros(n_genomes, dtype=np.float64)
    nz = df > 0
    if n:
        idf[nz] = np.log(n / df[nz])
    X = B.multiply(idf[np.newaxis, :]).tocsr()
    X.eliminate_zeros()
    norms = np.sqrt(np.asarray(X.multiply(X).sum(axis=1)).ravel())
    zero = norms == 0
    n_fb = int(zero.sum())
    if n_fb:
        keep = sp.diags((~zero).astype(np.float64))
        X = (keep @ X + sp.diags(zero.astype(np.float64)) @ B).tocsr()
        norms = np.sqrt(np.asarray(X.multiply(X).sum(axis=1)).ravel())
    inv = np.zeros_like(norms)
    inv[norms > 0] = 1.0 / norms[norms > 0]
    X = (sp.diags(inv) @ X).tocsr()
    return X, idf, df, n_fb


# ============================================================================== clustering
def k_candidates(k0, n, grid_max=K_GRID_MAX):
    """k values to evaluate: [ceil(k0/2), 2 k0] clamped to [2, n - 1]; a geometric grid of at
    most grid_max values (always holding k0 or the nearest end) when the range is wider."""
    if k0 < 1 or n < 3:
        return []
    lo = max(2, math.ceil(k0 / 2))
    hi = min(2 * k0, n - 1)
    if hi < lo:
        return []
    if hi - lo + 1 <= grid_max:
        return list(range(lo, hi + 1))
    grid = {int(round(x)) for x in np.geomspace(lo, hi, grid_max)}
    grid.add(min(max(k0, lo), hi))
    return sorted(grid)


def relabel_by_size(labels):
    """Renumber labels 0.. by decreasing size (ties: earliest first member); empty ones vanish."""
    labels = np.asarray(labels)
    if labels.size == 0:
        return labels.astype(np.int64)
    uniq, first, counts = np.unique(labels, return_index=True, return_counts=True)
    order = np.lexsort((first, -counts))
    remap = np.empty(uniq.max() + 1, dtype=np.int64)
    remap[uniq[order]] = np.arange(len(uniq))
    return remap[labels]


def spherical_kmeans(X, k, seed=SEED, *, batch_size=KMEANS_BATCH, n_init=KMEANS_N_INIT,
                     max_iter=100):
    """MiniBatchKMeans on L2-normalised rows (cosine k-means); labels renumbered by size."""
    n = X.shape[0]
    if k <= 1 or n <= 1:
        return np.zeros(n, dtype=np.int64)
    import warnings
    from sklearn.cluster import MiniBatchKMeans
    k = min(int(k), n)
    km = MiniBatchKMeans(n_clusters=k, random_state=seed, batch_size=min(batch_size, n),
                         n_init=n_init, max_iter=max_iter, reassignment_ratio=0.01)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")      # 'fewer distinct points than clusters' on duplicates
        labels = km.fit_predict(X)
    return relabel_by_size(labels)


def silhouette_values(X, labels, *, chunk=20_000):
    """Exact per-row cosine silhouette (sklearn's definition: 0 in singleton clusters) for
    L2-normalised rows, from cluster sums: the mean cosine distance of x to cluster c is
    1 - x.S_c / |c|, and to its own cluster without itself 1 - (x.S_own - x.x) / (|own| - 1).
    None when fewer than 2 clusters are non-empty."""
    import scipy.sparse as sp
    labels = np.asarray(labels, dtype=np.int64)
    n = X.shape[0]
    if n == 0:
        return None
    K = int(labels.max()) + 1
    sizes = np.bincount(labels, minlength=K)
    present = sizes > 0
    if present.sum() < 2:
        return None
    M = sp.csr_matrix((np.ones(n), (labels, np.arange(n))), shape=(K, n))
    S = (M @ X).tocsr()
    selfdot = np.asarray(X.multiply(X).sum(axis=1)).ravel()
    out = np.zeros(n, dtype=np.float64)
    for a in range(0, n, chunk):
        b = min(n, a + chunk)
        D = (X[a:b] @ S.T).toarray()
        own = labels[a:b]
        r = np.arange(b - a)
        so = sizes[own]
        a_i = np.where(so > 1, 1.0 - (D[r, own] - selfdot[a:b]) / np.maximum(so - 1, 1), 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            md = 1.0 - D / sizes[np.newaxis, :]
        md[:, ~present] = np.inf
        md[r, own] = np.inf
        b_i = md.min(axis=1)
        den = np.maximum(a_i, b_i)
        s = np.where(den > 0, (b_i - a_i) / np.where(den > 0, den, 1.0), 0.0)
        s[so <= 1] = 0.0
        out[a:b] = s
    return out


def mean_silhouette(X, labels):
    s = silhouette_values(X, labels)
    return None if s is None else float(s.mean())


def choose_k(X, k0, *, seed=SEED, sample_max=SIL_SAMPLE, grid_max=K_GRID_MAX):
    """k by mean cosine silhouette on a <= sample_max-row subsample (each k fitted on it).
    Returns (k, curve [{k, silhouette, n_clusters}], subsample size)."""
    n = X.shape[0]
    if n > sample_max:
        rng = np.random.default_rng(seed)
        idx = np.sort(rng.choice(n, size=sample_max, replace=False))
        Xs = X[idx]
    else:
        Xs = X
    m = Xs.shape[0]
    curve = []
    for k in k_candidates(k0, m, grid_max):
        lab = spherical_kmeans(Xs, k, seed)
        sil = mean_silhouette(Xs, lab)
        curve.append(dict(k=int(k), silhouette=sil, n_clusters=int(lab.max()) + 1 if m else 0))
        C.log(f"k={k}: silhouette {sil if sil is None else round(sil, 4)} "
              f"({curve[-1]['n_clusters']} non-empty)", STAGE)
    valid = [c for c in curve if c["silhouette"] is not None]
    if not valid:
        return 1, curve, m
    best = max(valid, key=lambda c: (c["silhouette"], -c["k"]))
    return best["k"], curve, m


def cluster_tophits(th, *, rule=DEFAULT_RULE, ani_edges=None, seed=SEED, sample_max=SIL_SAMPLE,
                    grid_max=K_GRID_MAX, k0_min_best=K0_MIN_BEST, threads=4):
    """Vectors, k selection and the final fit over the informative fragments of a top-hit
    array dict, under clustering rule `rule` (RULES; module docstring). Returns (record,
    arrays {rows, labels, sil}). ani_edges: [(g, h, ani, af_query, af_ref)] (reference_ani)
    for the nbhd rules. 'genome' is the code path of the runs made before the rule candidates.

    k0 = 0 (no genome - nbhd and cohit rules: no neighbourhood - is the best hit of >=
    k0_min_best informative fragments; K0_ZERO_POLICY): nothing is clustered - k is 0, rows is
    empty and the informative fragments get status 'unclustered' (one k = 1 cluster of
    unrelated sparse hits would build a genome from whatever references the mixture shares).
    'refset' has no k0: every informative fragment is clustered by its key."""
    spec = rule_spec(rule)
    if spec["ani"] and ani_edges is None:
        raise ValueError(f"rule {rule!r} needs ani_edges (reference_ani)")
    if spec["kind"] == "refset":
        return _cluster_refset(th, rule)
    ok_rows = np.flatnonzero(th["status"] == TH_OK)
    n, G = len(ok_rows), len(th["vocab"])
    starts, ends = th["indptr"][ok_rows], th["indptr"][ok_rows + 1]
    cnt = ends - starts
    sub_indptr = np.zeros(n + 1, dtype=np.int64)
    np.cumsum(cnt, out=sub_indptr[1:])
    ent = _ranges(starts, cnt)
    comp, nbrec, projected = None, None, spec["kind"] in ("nbhd-pre", "cohit")
    if spec["kind"] != "genome":
        comp, nbrec = neighbourhoods(th, rule, ani_edges=ani_edges)
    if projected:
        n_comp = nbrec["n_neighbourhoods"]
        p_indptr, p_cols, p_w = project_rows(sub_indptr, th["gidx"][ent], th["w"][ent], comp,
                                             n_comp)
        best_counts = (np.bincount(comp[th["best_g"][ok_rows]], minlength=n_comp) if n
                       else np.zeros(n_comp, int))
    else:
        best_counts = np.bincount(th["best_g"][ok_rows], minlength=G) if n else np.zeros(G, int)
    k0 = int((best_counts >= k0_min_best).sum())
    t0 = time.time()
    rec = dict(n_informative=int(n), n_genomes=int(G), k0=k0, k0_min_best=k0_min_best,
               n_unclustered=0, k0_zero_policy=K0_ZERO_POLICY)
    rec.update(rule=rule, rule_params=rule_params(rule),
               n_neighbourhoods=None if nbrec is None else nbrec["n_neighbourhoods"],
               neighbourhoods=nbrec)
    if n == 0 or k0 < 1:
        unit = "neighbourhood" if projected else "genome"
        rec.update(k=0, curve=[], n_subsample=0, silhouette_subsample=None, silhouette_full=None,
                   n_zero_idf_fallback=0, n_clusters=0, seconds=0.0, n_unclustered=int(n),
                   not_clustered_reason=(
                       "no informative fragment" if n == 0 else
                       f"k0 = 0: no {unit} is the best hit of >= {k0_min_best} informative "
                       f"fragments; the {n} informative fragments stay unclustered"))
        if n:
            C.log(rec["not_clustered_reason"], STAGE)
        return rec, dict(rows=np.zeros(0, np.int64), labels=np.zeros(0, np.int64),
                         sil=np.zeros(0))
    with threadpool(threads):
        if projected:
            X, idf, df, n_fb = tfidf_rows(p_indptr, p_cols, p_w, n_comp)
        else:
            X, idf, df, n_fb = tfidf_rows(sub_indptr, th["gidx"][ent], th["w"][ent], G)
        k, curve, m = choose_k(X, k0, seed=seed, sample_max=sample_max, grid_max=grid_max)
        labels = spherical_kmeans(X, k, seed)
        if spec["kind"] == "nbhd-post":
            n_km = int(labels.max()) + 1
            labels, rec["merge"] = merge_by_lead(th, ok_rows, labels, comp)
            C.log(f"{rule}: {n_km} k-means clusters -> {int(labels.max()) + 1} after merging "
                  f"lead genomes of one neighbourhood", STAGE)
        sil = silhouette_values(X, labels)
    sel = next((c["silhouette"] for c in curve if c["k"] == k), None)
    rec.update(k=int(k), curve=curve, n_subsample=int(m), silhouette_subsample=sel,
               silhouette_full=None if sil is None else float(sil.mean()),
               n_zero_idf_fallback=n_fb, n_clusters=int(labels.max()) + 1,
               idf=dict(n_genomes_in_sets=int((df > 0).sum()),
                        n_idf_zero=int(((df > 0) & (idf == 0)).sum())),
               seconds=round(time.time() - t0, 1))
    if projected:
        rec["idf"]["columns"] = "neighbourhoods"
    return rec, dict(rows=ok_rows, labels=labels,
                     sil=sil if sil is not None else np.full(n, np.nan))


def _cluster_refset(th, rule):
    """cluster_tophits for 'refset' (no vectors, no k-means, no k0, no silhouette)."""
    t0 = time.time()
    ok_rows = np.flatnonzero(th["status"] == TH_OK)
    n = len(ok_rows)
    labels, n_keys, n_tied = refset_labels(th, ok_rows)
    rec = dict(n_informative=int(n), n_genomes=int(len(th["vocab"])), k0=None,
               k0_min_best=None, n_unclustered=0, k0_zero_policy=None, rule=rule,
               rule_params=rule_params(rule), n_neighbourhoods=None, neighbourhoods=None,
               k=int(n_keys), curve=[], n_subsample=0, silhouette_subsample=None,
               silhouette_full=None, n_zero_idf_fallback=0, n_clusters=int(n_keys),
               n_tied_keys=n_tied, idf=None, seconds=round(time.time() - t0, 1))
    if n == 0:
        rec["not_clustered_reason"] = "no informative fragment"
    return rec, dict(rows=ok_rows if n else np.zeros(0, np.int64), labels=labels,
                     sil=np.full(n, np.nan))


def cluster_with_rule(th, rule, *, seed=SEED, ani_edges=None, threads=4):
    """The tuning harness's entry point (no disk I/O): rule `rule` over the informative
    fragments of th (tophits_from_pafs' arrays, or tophits.npz loaded with vocab as str).
    Returns (rows, labels, record): pool rows of the clustered fragments, their clusters
    (0.. by size) and cluster_tophits' record (k0, k, curve, n_neighbourhoods, ...). The k-means
    rules use `seed` (production: SEED); ani_edges (reference_ani) for the nbhd rules. Step 9
    for these labels: consensus_with_status(th, rows, labels, lengths) (or consensus_clusters),
    lengths = the pool's fragment lengths (contig_len then read_len)."""
    rec, arr = cluster_tophits(th, rule=rule, ani_edges=ani_edges, seed=seed, threads=threads)
    return arr["rows"], arr["labels"], rec


def _ranges(starts, counts):
    """Concatenated index ranges [s, s + c) as one int64 array."""
    counts = np.asarray(counts, dtype=np.int64)
    tot = int(counts.sum())
    if tot == 0:
        return np.zeros(0, dtype=np.int64)
    rep = np.repeat(np.asarray(starts, dtype=np.int64)
                    - np.concatenate(([0], np.cumsum(counts)[:-1])),
                    counts)
    return rep + np.arange(tot, dtype=np.int64)


# =============================================================================== consensus
def consensus_clusters(th, rows, labels, lengths, *, min_members=MIN_MEMBERS, min_bp=MIN_BP,
                       support_rel=SUPPORT_REL, max_consensus=MAX_CONSENSUS, tiers=TIERS):
    """Per cluster: n_members, bp, the consensus references with their supports and mean
    identities, the tier and whether the cluster is eligible. rows: pool rows of the clustered
    fragments; labels: their clusters; lengths: pool fragment lengths."""
    vocab = th["vocab"]
    G = len(vocab)
    labels = np.asarray(labels, dtype=np.int64)
    K = int(labels.max()) + 1 if len(labels) else 0
    starts, ends = th["indptr"][rows], th["indptr"][rows + 1]
    cnt = ends - starts
    ent = _ranges(starts, cnt)
    lab_e = np.repeat(labels, cnt)
    key = lab_e * G + th["gidx"][ent].astype(np.int64)
    uniq, inv, n_hold = np.unique(key, return_inverse=True, return_counts=True)
    idsum = np.bincount(inv, weights=th["ident"][ent].astype(np.float64), minlength=len(uniq))
    cl_of, g_of = uniq // G, uniq % G
    bounds = np.searchsorted(cl_of, np.arange(K + 1))
    sizes = np.bincount(labels, minlength=K)
    bp = np.bincount(labels, weights=np.asarray(lengths)[rows].astype(np.float64), minlength=K)
    gid_rank = np.empty(G, dtype=np.int64)
    gid_rank[np.argsort(np.asarray(vocab, dtype=str), kind="stable")] = np.arange(G)
    out = []
    for c in range(K):
        a, b = bounds[c], bounds[c + 1]
        g = g_of[a:b]
        sup = n_hold[a:b] / sizes[c]
        mid = idsum[a:b] / n_hold[a:b]
        order = np.lexsort((gid_rank[g], -mid, -sup))
        top = []
        if len(order):
            thr = support_rel * sup[order[0]] - 1e-12
            top = [i for i in order if sup[i] >= thr][:max_consensus]
        refs = [dict(genome_id=str(vocab[g[i]]), support=float(sup[i]),
                     mean_identity=float(mid[i]), n_members_hit=int(n_hold[a + i]))
                for i in top]
        top_id = refs[0]["mean_identity"] if refs else None
        eligible = bool(sizes[c] >= min_members or bp[c] >= min_bp)
        out.append(dict(cluster=c, n_members=int(sizes[c]), bp=int(bp[c]), refs=refs,
                        top_identity=top_id, tier=tier_of(top_id, tiers) if refs else "below",
                        eligible=eligible))
    return out


def unbuilt_status(cl):
    """A consensus_clusters record's status before any build: 'too_small' (not eligible),
    'abstained' (tier below family, or no reference) or 'not_built' (a genome would be built:
    the selection cluster_sim scores)."""
    if not cl["eligible"]:
        return "too_small"
    if cl["tier"] == "below" or not cl["refs"]:
        return "abstained"
    return "not_built"


def consensus_with_status(th, rows, labels, lengths):
    """Step 9 for given labels without disk I/O (the tuning harness's consensus):
    consensus_clusters(th, rows, labels, lengths) with each record's unbuilt_status() added as
    'status' - what run() writes to clusters.tsv with --no-build. lengths: pool fragment lengths
    indexed by pool row (np.concatenate([pool['contig_len'], pool['read_len']]))."""
    out = consensus_clusters(th, rows, labels, lengths)
    for cl in out:
        cl["status"] = unbuilt_status(cl)
    return out


def selection_record(key, cl, lineage_fn=None, *, calibration=UNCALIBRATED, rule=None):
    """A select_representatives-shaped record of a cluster's consensus (what synth.build /
    build_for_asv read: selected[].genome_id, n_selected, tier, flags, consensus_family)."""
    sel, fams = [], set()
    for i, r in enumerate(cl["refs"], 1):
        lin = (lineage_fn(r["genome_id"]) or {}) if lineage_fn is not None else {}
        fams.add(lin.get("Family"))
        sel.append(dict(rank=i, genome_id=r["genome_id"], taxon_id=F.taxon_of(r["genome_id"]),
                        organism=(lin.get("organism") or lin.get("Species") or lin.get("Genus")
                                  or r["genome_id"]),
                        identity=round(r["mean_identity"], 4), support=round(r["support"], 6),
                        n_members_hit=r["n_members_hit"],
                        lineage={k: lin.get(k) for k in F.LINEAGE_KEYS},
                        lineage_source=lin.get("source") or ("given" if lin else "none")))
    fam = next(iter(fams)) if len(fams) == 1 else None
    flags = ["cluster_consensus"] + ([UNCALIBRATED] if calibration == UNCALIBRATED else [])
    block = dict(cluster=cl["cluster"], n_members=cl["n_members"], bp=cl["bp"],
                 supports={r["genome_id"]: round(r["support"], 6) for r in cl["refs"]},
                 mean_identity={r["genome_id"]: round(r["mean_identity"], 6)
                                for r in cl["refs"]},
                 n_members_hit={r["genome_id"]: r["n_members_hit"] for r in cl["refs"]},
                 rule=dict(support_rel=SUPPORT_REL, max_consensus=MAX_CONSENSUS,
                           tiers=TIERS, min_members=MIN_MEMBERS, min_bp=MIN_BP))
    if rule is not None:                   # the step-8 rule that made the cluster
        block["clustering_rule"] = rule
    return dict(fragment=key, select_mode="cluster_consensus", tier=cl["tier"],
                n_selected=len(sel), selected=sel, best_identity=(
                    round(cl["top_identity"], 4) if cl["top_identity"] is not None else None),
                flags=flags, consensus_family=fam, calibration=calibration, cluster=block)


def genome_key(sample, cluster):
    return f"{sample}{C.MAG_SEP}cluster.{cluster:04d}"


BUILT, PARTIAL = "built", "partial"


def _fsync_path(path):
    fd = os.open(path or ".", os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def _durable_json(path, obj, indent=None):
    """C.write_json, fsynced (fragments._durable's rule, copied): written to a hidden sibling,
    fsynced, renamed onto path and the directory fsynced, so a power cut leaves the old file or
    the whole new one (C.atomic_open renames without fsync)."""
    d, base = os.path.split(os.path.abspath(path))
    C.check_writable(path)
    os.makedirs(d, exist_ok=True)
    tmp = os.path.join(d, f".{base}.part{os.getpid()}")
    try:
        with open(tmp, "w") as fh:
            json.dump(obj, fh, indent=indent, default=C._json_default)
            fh.write("\n")
        _fsync_path(tmp)
        os.replace(tmp, path)
    except BaseException:
        with contextlib.suppress(OSError):
            os.remove(tmp)
        raise
    _fsync_path(d)
    return path


def _load_build_progress(prog_path, log_path):
    """(entries, digests, conflicts, n_log_lines) of an interrupted build: progress.json (the
    compacted state) plus the lines of progress.jsonl appended since, one per key (a line cut
    short by a crash is skipped, so that key is built again). fragments._load_progress, copied;
    there is no build key here: an entry is reused only when it matches its selection
    (_build_reusable). An unreadable progress.json counts as empty (its keys are rebuilt)."""
    import build_synthetic_genomes as BSG
    entries, digests, conflicts = {}, {}, set()
    if os.path.isfile(prog_path):
        try:
            prog = C.read_json(prog_path)
        except ValueError as exc:
            C.log(f"{prog_path} is unreadable ({exc}): its keys are built again", STAGE)
            prog = {}
        entries = dict(prog.get("entries") or {})
        digests = dict(prog.get("digests") or {})
        conflicts = set(prog.get("conflicts") or [])
    n_lines = n_torn = 0
    if os.path.isfile(log_path):
        with open(log_path, "rb") as fh:
            for raw in fh:
                if not raw.strip():
                    continue
                try:
                    d = json.loads(raw)
                    key, e = d["genome_key"], d["entry"]
                except (ValueError, KeyError, TypeError):
                    n_torn += 1
                    continue
                entries[key] = e
                BSG.merge_source_digests(digests, d.get("digests") or {}, conflicts)
                conflicts |= set(d.get("conflicts") or [])
                n_lines += 1
        C.log(f"build progress: {n_lines} key(s) replayed from {log_path}"
              + (f", {n_torn} line(s) cut short ignored (those keys are built again)"
                 if n_torn else ""), STAGE)
    return entries, digests, conflicts, n_lines + n_torn


def _compact_build_progress(prog_path, log_path, entries, digests, conflicts):
    """Fold everything into progress.json (durably), then drop progress.jsonl."""
    _durable_json(prog_path, {"updated": C.now_ct(), "entries": entries, "digests": digests,
                              "conflicts": sorted(conflicts)})
    if os.path.exists(log_path):
        os.remove(log_path)
        _fsync_path(os.path.dirname(os.path.abspath(log_path)))


def _append_build_progress(log_path, fh, line):
    """One fsynced JSON line per key built (O(1) per key; fragments._append_progress)."""
    new = fh is None
    if new:
        C.check_writable(log_path)
        fh = open(log_path, "a")
    fh.write(json.dumps(line, default=C._json_default, separators=(",", ":")) + "\n")
    fh.flush()
    os.fsync(fh.fileno())
    if new:
        _fsync_path(os.path.dirname(os.path.abspath(log_path)))
    return fh


def _build_reusable(e, gids, synth_dir):
    """An earlier entry is reused only when it is 'built' from exactly its consensus references
    (consensus_gids and the builder's 'genomes'), and its genome file exists."""
    return bool(e) and e.get("status") == BUILT and e.get("consensus_gids") == gids \
        and sorted(map(str, e.get("genomes") or [])) == sorted(map(str, gids)) \
        and os.path.isfile(os.path.join(synth_dir, e.get("genome_file") or ""))


def build_cluster_genomes(selection, synth_dir, *, calibration=UNCALIBRATED, meta_extra=None,
                          builder=None):
    """synth.build of every cluster selection into synth_dir, one key at a time, then the
    cluster block (supports, mean identities, members, the references built and missing) goes
    into each built genome's provenance file and manifest entry. An earlier entry (manifest, or
    the progress of an interrupted run) is kept only when _build_reusable: 'built' from exactly
    its consensus references with its genome file present. A key whose build raises is
    build_failed (its error kept) and the others go on. A build that loaded only part of its
    consensus references (build_for_asv says 'built' once one loads) gets status 'partial'
    with selected_refs and missing_refs (fragments.build_genomes' rule); it is not reused, so
    the next call builds it again. After each key one fsynced JSON line goes to
    synth_dir/progress.jsonl (O(1) per key); progress.json is compacted from it when a call
    starts after a crash (a line cut short is skipped: that key is built again) and when the
    builds end, and both are removed once manifest.json (fsynced) holds every entry. The source
    digests (pfunc/source_digests.json, _meta.source_digests) are written whenever a key was
    built or progress files of an interrupted call were found, so a call that died between its
    last build and its manifest loses none. Returns {key: entry}. builder: synth.build's
    signature (tests)."""
    from . import synth as SY
    import build_synthetic_genomes as BSG
    builder = builder or SY.build
    man_path = os.path.join(synth_dir, "manifest.json")
    prog_path = os.path.join(synth_dir, "progress.json")
    log_path = os.path.join(synth_dir, "progress.jsonl")
    C.check_writable(man_path)
    os.makedirs(synth_dir, exist_ok=True)
    old = C.read_json(man_path) if os.path.isfile(man_path) else {}
    # progress files exist only between a call's first build and its manifest: an earlier call
    # died, and the digests of what it built are in them (written below even when nothing is
    # left to build; review W6c-A, 9:05 PM CST)
    resumed = os.path.isfile(prog_path) or os.path.isfile(log_path)
    p_entries, p_digests, p_conflicts, n_log = _load_build_progress(prog_path, log_path)
    if n_log:                                   # a crash left journal lines: fold them in first
        _compact_build_progress(prog_path, log_path, p_entries, p_digests, p_conflicts)
    prev = {**{k: v for k, v in old.items() if k != "_meta"}, **p_entries}
    entries, todo = {}, []
    for k, rec in sorted(selection.items()):
        gids = [s["genome_id"] for s in rec["selected"]]
        e = prev.get(k)
        if _build_reusable(e, gids, synth_dir):
            entries[k] = e
        else:
            todo.append(k)
    sd_path = os.path.join(synth_dir, BSG.PFUNC_DIR, BSG.SOURCE_DIGESTS)
    write_digests = bool(todo) or resumed
    digests = C.read_json(sd_path) if write_digests and os.path.isfile(sd_path) else {}
    digests.update(p_digests)                   # the kept genomes' digests stay recorded
    conflicts = set(p_conflicts)
    fh = None
    try:
        for k in todo:
            dig, conf = {}, set()
            try:
                built, dig, conf = builder(selection, synth_dir, [k])
                dig, conf = dict(dig or {}), set(conf or ())
                e = dict(built.get(k) or {"status": "build_failed",
                                          "error": "the builder returned no entry"})
                BSG.merge_source_digests(digests, dig, conflicts)
                conflicts |= conf
            except Exception as exc:            # noqa: BLE001 - one key must not stop the rest
                e = {"status": "build_failed", "error": f"{type(exc).__name__}: {exc}"}
                C.log(f"{k}: build failed ({e['error']})", STAGE)
            e["consensus_gids"] = [s["genome_id"] for s in selection[k]["selected"]]
            got = set(map(str, e.get("genomes") or []))
            e["selected_refs"] = list(e["consensus_gids"])
            e["missing_refs"] = [g for g in e["consensus_gids"] if str(g) not in got]
            if e.get("status") == BUILT and e["missing_refs"]:
                e["status"] = PARTIAL
                C.log(f"{k}: built from {len(e['consensus_gids']) - len(e['missing_refs'])} of "
                      f"{len(e['consensus_gids'])} consensus references (missing "
                      f"{e['missing_refs']}): partial, built again on the next run", STAGE)
            entries[k] = e
            fh = _append_build_progress(log_path, fh, {"genome_key": k, "entry": e,
                                                       "digests": dig,
                                                       "conflicts": sorted(conf)})
    finally:
        if fh is not None:
            fh.close()
    if todo:
        _compact_build_progress(prog_path, log_path, entries, digests, conflicts)
    for k, e in entries.items():
        rec = selection[k]
        e["consensus_gids"] = [s["genome_id"] for s in rec["selected"]]
        e["cluster"] = rec["cluster"]
        e["calibration"] = calibration
        if e.get("status") in (BUILT, PARTIAL):
            built_refs = [str(g) for g in e.get("genomes") or []]
            e["built_refs"] = built_refs
            e["selected_refs"] = list(e["consensus_gids"])
            e["missing_refs"] = [g for g in e["consensus_gids"] if str(g) not in set(built_refs)]
            pp = os.path.join(synth_dir, e.get("provenance_file") or "")
            if os.path.isfile(pp):
                prov = C.read_json(pp)
                prov["cluster"] = dict(rec["cluster"], calibration=calibration,
                                       consensus=rec["selected"], status=e["status"],
                                       built_refs=built_refs, missing_refs=e["missing_refs"])
                C.write_json(pp, prov, indent=None)
    partial = sorted(k for k, e in entries.items() if e.get("status") == PARTIAL)
    meta = {"stage": "mag_pipeline step 9 (cluster consensus genomes)", "created": C.now_ct(),
            "builder": "fast", "annotation": BSG.ANNOTATION_STAMP,
            "pfunc": {"mode": "kn", "note": PFUNC_NOTE}, "calibration": calibration,
            "source_digests": (BSG.write_source_digests(synth_dir, digests, conflicts)
                               if write_digests
                               else (old.get("_meta") or {}).get("source_digests")),
            "rebuilt": todo, "kept": sorted(set(entries) - set(todo)),
            "failed": sorted(k for k in todo if entries[k].get("status") not in (BUILT, PARTIAL)),
            "partial": partial,
            "partial_missing_refs": {k: entries[k].get("missing_refs") for k in partial},
            "code": C.code_provenance(), **(meta_extra or {})}
    _durable_json(man_path, {"_meta": meta, **{k: entries[k] for k in sorted(entries)}},
                  indent=1)
    for p in (prog_path, log_path):             # the manifest now holds every entry
        with contextlib.suppress(FileNotFoundError):
            os.remove(p)
    return entries


# ================================================================================= outputs
def write_fragment_table(path, pool, th, rows, labels, sample, *, chunk=1_000_000):
    """clusters/fragment_clusters.parquet with exactly FRAGMENT_COLUMNS (chunked writer)."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    C.check_writable(path)
    nc = len(pool["contig_names"])
    n = nc + len(pool["read_ordinal"])
    cluster = np.full(n, -1, dtype=np.int64)
    cluster[rows] = labels
    lengths = np.concatenate([pool["contig_len"], pool["read_len"]]).astype(np.int64)
    vocab = th["vocab"]
    schema = pa.schema([("fragment", pa.string()), ("kind", pa.string()), ("length", pa.int64()),
                        ("cluster", pa.int32()), ("n_tophits", pa.int32()),
                        ("best_gid", pa.string()), ("best_identity", pa.float64()),
                        ("status", pa.string())])
    assert tuple(schema.names) == FRAGMENT_COLUMNS
    tmp = f"{path}.tmp.{os.getpid()}"
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    try:
        with pq.ParquetWriter(tmp, schema, compression="zstd") as w:
            for a in range(0, max(n, 1), chunk):
                b = min(n, a + chunk)
                if b <= a:
                    break
                idx = np.arange(a, b)
                names = [pool["contig_names"][i] if i < nc
                         else f"{sample}__reads{C.SEP}{int(pool['read_ordinal'][i - nc])}"
                         for i in idx]
                kind = [KIND_NAMES[KIND_CONTIG] if i < nc else KIND_NAMES[KIND_PAIR] for i in idx]
                bg = th["best_g"][a:b]
                bid = th["best_id"][a:b].astype(np.float64)
                cl = cluster[a:b]
                st = th["status"][a:b]
                stn = [STATUS_UNCLUSTERED if (x == TH_OK and c < 0) else FRAGMENT_STATUS[int(x)]
                       for x, c in zip(st, cl)]
                w.write_table(pa.table({
                    "fragment": pa.array(names, pa.string()),
                    "kind": pa.array(kind, pa.string()),
                    "length": pa.array(lengths[a:b], pa.int64()),
                    "cluster": pa.array(cl.astype(np.int32), pa.int32(), mask=cl < 0),
                    "n_tophits": pa.array(th["n_top"][a:b].astype(np.int32), pa.int32()),
                    "best_gid": pa.array([str(vocab[x]) if x >= 0 else None for x in bg],
                                         pa.string()),
                    "best_identity": pa.array(np.round(bid, 6), pa.float64(), mask=np.isnan(bid)),
                    "status": pa.array(stn, pa.string()),
                }, schema=schema))
        os.replace(tmp, path)
    except BaseException:
        with contextlib.suppress(OSError):
            os.remove(tmp)
        raise
    return n


def cluster_silhouettes(labels, sil):
    """Mean silhouette of each cluster's members (clusters.tsv 'silhouette'); NaN everywhere
    when no silhouette exists (refset, or a single cluster)."""
    labels = np.asarray(labels, dtype=np.int64)
    K = int(labels.max()) + 1 if len(labels) else 0
    sil_by = np.full(K, np.nan)
    if K:
        tot = np.bincount(labels, weights=np.nan_to_num(sil), minlength=K)
        sil_by = tot / np.maximum(np.bincount(labels, minlength=K), 1)
        if np.all(np.isnan(sil)):
            sil_by[:] = np.nan
    return sil_by


def cluster_rows(clusters, k0, sil_by_cluster, statuses, keys):
    out = []
    for cl in clusters:
        c = cl["cluster"]
        s = sil_by_cluster[c] if c < len(sil_by_cluster) else None
        out.append(dict(cluster=c, n_members=cl["n_members"], bp=cl["bp"], k0=k0,
                        silhouette=None if s is None or s != s else round(float(s), 6),
                        top_gids=[r["genome_id"] for r in cl["refs"]],
                        supports=[f"{r['support']:.4f}" for r in cl["refs"]],
                        tier=cl["tier"], n_consensus=len(cl["refs"]),
                        genome_key=keys.get(c), status=statuses[c]))
    return out


# ====================================================================================== run
def cluster_stage_params(tophits_fingerprint, rule=DEFAULT_RULE, ani_fingerprint=None):
    """Settings of the cluster stage (its fingerprint). For 'genome' exactly the eight keys of
    the runs made before the rule candidates, so those runs resume unchanged; any other rule
    adds its name, rule_params(rule) and the ani stage's fingerprint (None without one)."""
    p = dict(tophits=tophits_fingerprint, seed=SEED, sample_max=SIL_SAMPLE,
             grid_max=K_GRID_MAX, k0_min_best=K0_MIN_BEST, n_init=KMEANS_N_INIT,
             batch=KMEANS_BATCH, k0_zero_policy=K0_ZERO_POLICY)
    if rule_spec(rule)["name"] != "genome":
        p.update(rule=rule, rule_params=rule_params(rule), ani=ani_fingerprint)
    return p


def ani_stage_params(th, th_rec, targets):
    """(settings of the 'ani' stage, the vocab genomes, {gid: target FASTA}). The settings are
    the top-hit fingerprint, the genome list, the files (targets_digest) and the skani version
    and options - not the rule, so every tau reads the same edges. Cheap (no skani run): run()
    takes their fingerprint to check the cluster stage before the ani stage runs. ValueError
    for a vocab genome without a target FASTA (stem = gid)."""
    gids = vocab_genomes(th)
    path_of = {C.fasta_stem(t): os.path.abspath(t) for t in targets}
    miss = [g for g in gids if g not in path_of]
    if miss:
        raise ValueError(f"{len(miss)} top-hit genomes have no target FASTA (e.g. {miss[:3]})")
    p_ani = dict(tophits=th_rec["fingerprint"], n_genomes=len(gids),
                 genomes_sha256=hashlib.sha256("\n".join(gids).encode()).hexdigest(),
                 files=targets_digest([path_of[g] for g in gids]) if gids else None,
                 ani=ani_tool())
    return p_ani, gids, path_of


def ani_stage(work, th, th_rec, targets, *, threads=4, redo=(), mem_guard=True):
    """The 'ani' stage (nbhd rules only): reference_ani over vocab_genomes(th) with the target
    FASTAs (stem = gid; a vocab genome without one is an error), cached in work/ani/; settings
    ani_stage_params. With 'ani' in redo (--redo ani, or an earlier stage) skani runs again,
    its cache in work/ani/ bypassed. Returns (stage record, edges)."""
    p_ani, gids, path_of = ani_stage_params(th, th_rec, targets)
    rec = _load_stage(work, "ani", p_ani, redo)
    if rec is not None:
        out = (rec.get("output") or {})
        if not out.get("path") or not os.path.isfile(out["path"]) \
                or C.sha256_file(out["path"]) != out.get("sha256"):
            raise RuntimeError(f"stage ani: its output {out.get('path')} is missing or changed; "
                               f"rerun with --redo ani")
        return rec, parse_skani_triangle(out["path"])
    edges, res = reference_ani(gids, path_of, threads=threads,
                               cache_dir=os.path.join(work, "ani"), mem_guard=mem_guard,
                               force="ani" in redo)
    return _save_stage(work, "ani", p_ani, res), edges


def run(run_dir, *, targets, lineage_fn=None, threads=4, split_index="4G", tmp_dir=None,
        require_step7=True, use_reads=True, reads1=None, reads2=None, contigs_fasta=None,
        max_read_pairs=None, build=True, redo=None, targets_source=None, stop_after=None,
        contigs_paf=None, reads_paf=None, allow_partial_step7=False, mem_guard=True,
        rule=DEFAULT_RULE):
    """Steps 8-9 for one run directory; writes <run>/clusters/. `targets` is the explicit list
    of REFDB FASTAs (records '<gid>|<contig>' or renamed on the fly from the file stem; the file
    stem is the genome id) and lineage_fn maps a genome id to {'Family', 'Genus', 'Species', ...}
    (labels only). stop_after: return after that stage (e.g. 'pool': the query FASTAs exist, to
    be mapped elsewhere). contigs_paf / reads_paf: import that kind's PAF (paf_import_record,
    bound to `targets` and to the pool's query count) instead of mapping it; the map stage's
    record pins the files, so a resumed run passes them again (or --redo map). The targets of
    the map stage are saved as clusters/work/targets.tsv (gid, path, size, mtime_ns).
    allow_partial_step7: cluster although step 7 was a pilot or routed only part of its pool
    (step7_state; recorded). mem_guard: refuse to map locally (and to run skani triangle)
    unless MemAvailable covers map_need_gb (ani_need_gb) plus KEEP_FREE_GB. rule: the step-8
    clustering rule (RULES); the nbhd rules run the 'ani' stage (ani_stage: skani triangle over
    the vocab genomes' target FASTAs), the others skip it (summary.json 'ani' needed false, no
    record), and a 'genome' run keeps the stage settings of the runs made before the rule
    candidates. A run clustered under another rule is refused before the ani stage (so before
    skani) unless the cluster stage is redone; a stored ani stage with other settings is refused
    there first, with its own hint (--redo ani); --stop-after ani skips the cluster-stage check
    (the ani stage still refuses other settings); with 'ani' in the redo set skani runs again
    instead of reading its cache."""
    if stop_after is not None and stop_after not in STAGES:
        raise ValueError(f"stop_after must be one of {STAGES}")
    spec = rule_spec(rule)
    t_start = time.time()
    run_dir = os.path.abspath(run_dir)
    out = os.path.join(run_dir, "clusters")
    work = os.path.join(out, "work")
    C.check_writable(os.path.join(work, "x"))
    os.makedirs(work, exist_ok=True)
    rd = _redo_set(redo)
    run_json = C.read_json(os.path.join(run_dir, "run.json"))
    sample = run_json.get("sample") or (run_json.get("inputs") or {}).get("sample") or "sample"
    s7 = step7_state(run_dir)
    if s7["partial"]:
        if not allow_partial_step7:
            raise RuntimeError("step 7 did not route its whole pool: " + "; ".join(s7["reasons"])
                               + ". Rerun step 7 in full, or pass --allow-partial-step7 "
                                 "(recorded) to cluster the unrouted contigs anyway")
        C.log("partial step 7 allowed: " + "; ".join(s7["reasons"]), STAGE)
    elif s7["routing"] and s7["summary"] is None:
        C.log("fragments/summary.json missing: whether step 7 was a pilot cannot be checked "
              "(recorded)", STAGE)

    # ---- pool
    p_pool = dict(require_step7=require_step7, use_reads=use_reads, max_read_pairs=max_read_pairs,
                  seed=SEED, reads1=reads1, reads2=reads2, contigs_fasta=contigs_fasta,
                  credited=sorted(CREDITED), own_routes=sorted(OWN_GENOME_ROUTES),
                  inputs={k: _stamp(os.path.join(run_dir, *k.split("/")))
                          for k in ("recruit/contig_assignments.tsv",
                                    "recruit/read_assignments.parquet", "fragments/routing.tsv")})
    pool_rec = _load_stage(work, "pool", p_pool, rd)
    if pool_rec is None:
        C.log("building the pool", STAGE)
        res = build_pool(run_dir, work, require_step7=require_step7, use_reads=use_reads,
                         reads1=reads1, reads2=reads2, contigs_fasta=contigs_fasta,
                         max_read_pairs=max_read_pairs)
        pool_rec = _save_stage(work, "pool", p_pool, res)
    pool = load_pool(work)
    nc, nr = len(pool["contig_names"]), len(pool["read_ordinal"])
    C.log(f"pool: {nc} contigs ({int(pool['contig_len'].sum())} bp), {nr} read pairs", STAGE)
    q_c, q_r = os.path.join(work, "queries_contigs.fa"), os.path.join(work, "queries_reads.fa.gz")
    if stop_after == "pool":
        res = {"stopped_after": "pool", "run_dir": run_dir, "pool": pool_rec,
               "queries": {"contigs": q_c if nc else None, "reads": q_r if nr else None,
                           "contigs_sha256": C.sha256_file(q_c) if nc else None,
                           "reads_sha256": C.sha256_file(q_r) if nr else None}}
        C.write_json(os.path.join(work, "stopped_after_pool.json"), res)
        C.log(f"stopped after pool: queries {res['queries']}", STAGE)
        return res

    # ---- map
    tdig = targets_digest(targets)
    if contigs_paf and not nc or reads_paf and not nr:
        raise ValueError("a PAF was given for a kind the pool does not hold")
    imports = {k: paf_import_record(v, kind, n_queries=nq, targets=targets)
               for k, v, kind, nq in (("contigs", contigs_paf, "contig", nc),
                                      ("reads", reads_paf, "read_pair", 2 * nr)) if v}
    p_map = dict(pool=pool_rec["fingerprint"], targets=tdig,
                 contig=[CONTIG_PRESET, *CONTIG_MM_EXTRA], reads=[READ_PRESET, *READ_MM_EXTRA])
    if imports:
        p_map["imports"] = {k: dict(stamp=v["stamp"], cmd=v["cmd"],
                                    targets=(v["targets_binding"] or {}).get("how"))
                            for k, v in imports.items()}
    map_rec = _load_stage(work, "map", p_map, rd)
    paf_c, paf_r = os.path.join(work, "contigs.paf.gz"), os.path.join(work, "reads.paf.gz")
    if map_rec is None:
        save_targets_listing(os.path.join(work, "targets.tsv"), targets)
        res = {"targets": dict(tdig, source=targets_source,
                               listing=os.path.join(work, "targets.tsv")),
               "split_index": split_index, "threads": threads}
        for k, kind, q, paf, n, qbp in (("contigs", "contig", q_c, paf_c, nc,
                                         int(pool["contig_len"].sum())),
                                        ("reads", "read_pair", q_r, paf_r, nr,
                                         int(pool["read_len"].sum()))):
            if not n:
                continue
            if k in imports:
                qsha = C.sha256_file(q)
                job_sha = imports[k]["job_query_sha256"]
                if job_sha != "unverified" and job_sha != qsha:
                    raise ValueError(f"{imports[k]['path']}: its job mapped a query with sha256 "
                                     f"{job_sha}, the pool's {q} is {qsha}")
                res[k] = dict(imported=imports[k], query_sha256=qsha)
                C.log(f"{k}: imported {imports[k]['path']} ({imports[k]['cmd']}; targets "
                      f"{(imports[k]['targets_binding'] or {}).get('how')}; job query sha256 "
                      f"{'equal' if job_sha == qsha else job_sha})", STAGE)
            else:
                mem = None
                if mem_guard:
                    need = map_need_gb(kind, _target_bp_estimate(targets), split_index, qbp)
                    mem = dict(need_gb=need, keep_free_gb=KEEP_FREE_GB,
                               available_gb=guard_memory(need, f"map {k}"))
                res[k] = map_queries(q, targets, paf, kind=kind, threads=threads,
                                     split_index=split_index, tmp_dir=tmp_dir)
                res[k]["memory_guard"] = mem
        map_rec = _save_stage(work, "map", p_map, res)
    if stop_after == "map":
        return {"stopped_after": "map", "run_dir": run_dir, "map": map_rec}

    def paf_of(k, local):
        imp = (map_rec.get(k) or {}).get("imported")
        return (imp["path"], imp["n_cap"]) if imp else (local, None)

    # ---- top hits
    p_th = dict(map=map_rec["fingerprint"], ratio=TOPHIT_RATIO, max_tophits=MAX_TOPHITS,
                cap_rule=CAP_RULE)
    th_rec = _load_stage(work, "tophits", p_th, rd)
    th_path = os.path.join(work, "tophits.npz")
    if th_rec is None:
        t0 = time.time()
        (pc_path, cap_c), (pr_path, cap_r) = paf_of("contigs", paf_c), paf_of("reads", paf_r)
        th = tophits_from_pafs(nc, nr, pc_path if nc else None, pr_path if nr else None,
                               cap_contig=cap_c, cap_read=cap_r, contig_len=pool["contig_len"],
                               pair_len=pool["read_len"],
                               allowed_genomes={C.fasta_stem(t) for t in targets},
                               cap_rule=CAP_RULE)
        _save_npz(th_path, **th)
        th_rec = _save_stage(work, "tophits", p_th, dict(counts=_tophit_counts(th, nc),
                                                         seconds=round(time.time() - t0, 1)))
    th = _load_npz(th_path)
    th["vocab"] = np.asarray([str(x) for x in th["vocab"]], dtype=object)
    C.log(f"top hits: {th_rec['counts']}", STAGE)
    if stop_after == "tophits":
        return {"stopped_after": "tophits", "run_dir": run_dir, "tophits": th_rec}

    # ---- the cluster stage's settings are known before the ani stage runs (its fingerprint is
    # that of ani_stage_params): a run clustered under another rule is refused here, before
    # skani (--redo cluster reclusters it). A stored ani stage with other settings is refused
    # first, with its own hint (--redo ani also reclusters; --redo cluster would only lead to
    # that refusal). --stop-after ani stops before the cluster stage: it skips this check.
    if stop_after != "ani":
        p_ani0 = ani_stage_params(th, th_rec, targets)[0] if spec["ani"] else None
        if p_ani0 is not None:
            _stage_conflict(work, "ani", p_ani0, rd)
        _stage_conflict(work, "cluster", cluster_stage_params(
            th_rec["fingerprint"], rule, _fingerprint(p_ani0) if p_ani0 is not None else None),
            rd)

    # ---- ani (reference ANI among the vocab genomes; the nbhd rules only)
    ani_rec, ani_edges = None, None
    if spec["ani"]:
        ani_rec, ani_edges = ani_stage(work, th, th_rec, targets, threads=threads, redo=rd,
                                       mem_guard=mem_guard)
    else:
        C.log(f"stage ani: not needed by rule {rule!r}", STAGE)
    if stop_after == "ani":
        return {"stopped_after": "ani", "run_dir": run_dir,
                "ani": ani_rec if ani_rec is not None else {"needed": False, "rule": rule}}

    # ---- cluster
    p_cl = cluster_stage_params(th_rec["fingerprint"], rule,
                                ani_rec["fingerprint"] if ani_rec is not None else None)
    cl_rec = _load_stage(work, "cluster", p_cl, rd)
    cl_path = os.path.join(work, "clustering.npz")
    if cl_rec is None:
        rec, arr = cluster_tophits(th, rule=rule, ani_edges=ani_edges, threads=threads)
        _save_npz(cl_path, **arr)
        cl_rec = _save_stage(work, "cluster", p_cl, rec)
    if stop_after == "cluster":
        return {"stopped_after": "cluster", "run_dir": run_dir, "cluster": cl_rec}
    arr = _load_npz(cl_path)
    rows, labels, sil = arr["rows"], arr["labels"].astype(np.int64), arr["sil"]
    sil_by = cluster_silhouettes(labels, sil)

    # ---- consensus (+ build)
    calib = calibration_label(rule=rule)
    p_co = dict(cluster=cl_rec["fingerprint"], min_members=MIN_MEMBERS, min_bp=MIN_BP,
                support_rel=SUPPORT_REL, max_consensus=MAX_CONSENSUS, tiers=TIERS,
                tier_tol=TIER_TOL, build=build, calibration=calib)
    co_rec = _load_stage(work, "consensus", p_co, rd)
    if co_rec is not None and build and co_rec.get("partial"):
        # partial builds are built again by the same command (fragments' rule); a record with
        # plain build failures only is reused as before (--redo consensus builds them again)
        C.log(f"stage consensus: {len(co_rec['partial'])} cluster genome(s) were built from part "
              f"of their consensus references last time: building them again", STAGE)
        co_rec = None
    lengths = np.concatenate([pool["contig_len"], pool["read_len"]])
    clusters = consensus_clusters(th, rows, labels, lengths)
    if co_rec is None:
        selection, statuses, keys, partial = {}, {}, {}, {}
        for cl in clusters:
            c = cl["cluster"]
            statuses[c] = unbuilt_status(cl)
            if statuses[c] == "not_built":
                key = genome_key(sample, c)
                selection[key] = selection_record(key, cl, lineage_fn, calibration=calib,
                                                  rule=rule)
                keys[c] = key
        C.write_json(os.path.join(work, "selection.json"), selection)
        entries = {}
        if build and selection:
            entries = build_cluster_genomes(
                selection, os.path.join(out, "synth"), calibration=calib,
                meta_extra={"run_dir": run_dir, "k": cl_rec.get("k"), "k0": cl_rec.get("k0"),
                            "rule": rule})
            for c, key in list(keys.items()):
                e = entries.get(key) or {}
                st = e.get("status")
                statuses[c] = "built" if st == BUILT else "build_failed"
                if st == PARTIAL:   # clusters.tsv keeps its status vocabulary; summary says partial
                    partial[key] = dict(cluster=c, built_refs=e.get("built_refs") or [],
                                        missing_refs=e.get("missing_refs") or [])
                if st != BUILT:
                    keys.pop(c)
        else:
            for c in list(keys):
                keys.pop(c)
        co_rec = _save_stage(work, "consensus", p_co, dict(
            statuses={str(c): s for c, s in statuses.items()},
            keys={str(c): k for c, k in keys.items()},
            n_selection=len(selection), partial=partial))
    statuses = {int(c): s for c, s in co_rec["statuses"].items()}
    keys = {int(c): k for c, k in co_rec["keys"].items()}
    partial = co_rec.get("partial") or {}

    # ---- outputs
    crow = cluster_rows(clusters, cl_rec.get("k0"), sil_by, statuses, keys)
    C.write_tsv(os.path.join(out, "clusters.tsv"), crow, CLUSTER_COLUMNS)
    nfrag = write_fragment_table(os.path.join(out, "fragment_clusters.parquet"), pool, th, rows,
                                 labels, sample)
    st_counts, tier_counts = {}, {}
    for r in crow:
        st_counts[r["status"]] = st_counts.get(r["status"], 0) + 1
        if r["status"] in ("built", "build_failed", "not_built", "abstained"):
            tier_counts[r["tier"]] = tier_counts.get(r["tier"], 0) + 1
    warnings = []
    if partial:
        miss = sorted({g for v in partial.values() for g in v.get("missing_refs") or []})
        warnings.append(f"{len(partial)} cluster genome(s) were built from only part of their "
                        f"consensus references ({len(miss)} reference genome(s) could not be "
                        f"loaded, e.g. {miss[:3]}): their clusters read build_failed and have "
                        f"no genome_key; rerun the same command to build them again")
    n_failed = st_counts.get("build_failed", 0) - len(partial)
    if n_failed > 0:
        warnings.append(f"{n_failed} cluster genome(s) failed to build: rerun with --redo "
                        f"consensus to build them again (built genomes are kept)")
    clustering = {k: cl_rec.get(k) for k in ("n_informative", "n_genomes", "k0", "k0_min_best",
                                             "curve", "k", "n_subsample",
                                             "silhouette_subsample", "silhouette_full",
                                             "n_zero_idf_fallback", "n_clusters", "idf",
                                             "n_unclustered", "not_clustered_reason",
                                             "seconds")}
    # the stored record of a 'genome' run made before the rule candidates has no rule keys
    clustering.update(rule=rule, rule_params=cl_rec.get("rule_params", rule_params(rule)),
                      n_neighbourhoods=cl_rec.get("n_neighbourhoods"),
                      neighbourhoods=cl_rec.get("neighbourhoods"), merge=cl_rec.get("merge"),
                      n_tied_keys=cl_rec.get("n_tied_keys"))
    ani_keys = ("key", "n_genomes", "total_bp_estimate", "ani", "threads", "cmd", "seconds",
                "peak_rss_gb", "memory_guard", "output", "n_pairs", "cached", "fingerprint")
    ani_summary = (dict(needed=True, **{k: ani_rec.get(k) for k in ani_keys})
                   if ani_rec is not None else dict(needed=False, rule=rule))
    summary = {
        "stage": "mag_pipeline steps 8-9 (cluster)", "created": C.now_ct(), "run_dir": run_dir,
        "sample": sample, "calibration": calib,
        "tier_calibration": ("not certified: cluster_sim scores gene capture, not the tier "
                             "labels (validation/cluster_sim README 5)"),
        "step7": {"routing": pool_rec.get("step7_routing"), "summary": s7["step7"],
                  "summary_file": s7["summary"], "pool_json": s7["pool_json"],
                  "n_pool": s7["n_pool"], "n_sampled": s7["n_sampled"],
                  "n_routing": s7["n_routing"], "partial": s7["partial"],
                  "partial_reasons": s7["reasons"],
                  "allow_partial_step7": bool(allow_partial_step7),
                  "note": ("no routing.tsv: every non-credited contig was clustered "
                           "(--without-step7)") if not pool_rec.get("step7_routing") else (
                      "no fragments/summary.json: whether step 7 was a pilot was not checked"
                      if s7["summary"] is None else None)},
        "pool": {k: pool_rec.get(k) for k in ("n_contigs", "contig_bp", "n_read_pairs",
                                               "contigs", "reads")},
        "mapping": {k: map_rec.get(k) for k in ("targets", "split_index", "threads", "contigs",
                                                 "reads")},
        "tophits": th_rec.get("counts"),
        "ani": ani_summary,
        "clustering": clustering,
        "consensus": {"n_clusters": len(crow), "status_counts": st_counts,
                      "tier_counts": tier_counts, "n_genomes_built": st_counts.get("built", 0),
                      "built_keys": sorted(keys.values()),
                      "partial": sorted(partial),
                      "partial_missing_refs": {k: v.get("missing_refs")
                                               for k, v in sorted(partial.items())}},
        "warnings": warnings,
        "settings": dict(rule_constants(rule), build=build),
        "rule": rule_binding(rule),
        "outputs": {"fragment_clusters": os.path.join(out, "fragment_clusters.parquet"),
                    "n_fragments": nfrag, "clusters": os.path.join(out, "clusters.tsv"),
                    "synth": os.path.join(out, "synth") if build else None},
        "notes": ["read_ordinal is taken as the raw pair ordinal of reads1/reads2",
                  "transfer assumption: the cluster rule is validated on the panel "
                  "(validation/cluster_sim) and applied against REFDB"],
        "seconds": round(time.time() - t_start, 1),
        "code": C.code_provenance(),
    }
    C.write_json(os.path.join(out, "summary.json"), summary)
    C.log(f"done: {len(crow)} clusters {st_counts}; calibration {calib}", STAGE)
    return summary


def _tophit_counts(th, n_contigs):
    st = th["status"]
    kind = np.zeros(len(st), dtype=np.int8)
    kind[n_contigs:] = KIND_PAIR
    out = {}
    trunc = th.get("cap_trunc")
    if trunc is None:
        trunc = np.zeros(len(st), dtype=bool)
    for kc, kn in enumerate(KIND_NAMES):
        m = kind == kc
        out[kn] = {FRAGMENT_STATUS[s]: int(((st == s) & m).sum()) for s in FRAGMENT_STATUS}
        out[kn]["capped"] = int((th["capped"] & m).sum())
        # capped and set possibly truncated (-> uninformative) / capped but kept informative
        out[kn]["cap_uninformative"] = int((trunc & m).sum())
        out[kn]["capped_kept"] = int((th["capped"] & ~trunc & (st == TH_OK) & m).sum())
    out["n_genomes_hit"] = int(len(th["vocab"]))
    ok = st == TH_OK
    out["mean_tophits_informative"] = float(th["n_top"][ok].mean()) if ok.any() else None
    return out


# ===================================================================================== CLI
def add_cli(sub):
    p = sub.add_parser("cluster", help="steps 8-9: cluster the leftover fragments by top "
                                       "REFDB hits; one synthetic genome per cluster")
    p.add_argument("--run-dir", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--split-index", default="4G",
                   help="minimap2 -I per index part with --split-prefix (DESIGN 11); empty for "
                        "one in-memory index (small target sets only)")
    p.add_argument("--tmp-dir", help="--split-prefix directory (default: in clusters/work)")
    p.add_argument("--targets-list",
                   help="target FASTA paths or REFDB genome ids, one per line, or a listing TSV "
                        "with a 'gid' header and a path column (refdb.poplar_script's "
                        "<launcher>.targets.tsv, clusters/work/targets.tsv). Default: the "
                        "run's clusters/work/targets.tsv when the map stage ran before (unless "
                        "--redo pool/map), else refdb.targets()")
    p.add_argument("--lineages", help="JSON {gid: lineage} (default: refdb.lineage)")
    p.add_argument("--without-step7", action="store_true",
                   help="run without fragments/routing.tsv (no fragment has its own genome)")
    p.add_argument("--allow-partial-step7", action="store_true",
                   help="cluster although step 7 was a pilot or routed only part of its pool "
                        "(recorded)")
    p.add_argument("--no-reads", action="store_true", help="cluster contigs only")
    p.add_argument("--reads1")
    p.add_argument("--reads2")
    p.add_argument("--contigs-fasta", help="FASTA holding the pool contigs by original id")
    p.add_argument("--max-read-pairs", type=int,
                   help="deterministic subsample of the read pool (recorded)")
    p.add_argument("--no-build", action="store_true", help="consensus only, no genomes")
    p.add_argument("--redo", choices=STAGES,
                   help="rerun this stage and every later one (from 'ani' or earlier, skani "
                        "runs again: its cache in clusters/work/ani/ is bypassed)")
    p.add_argument("--stop-after", choices=STAGES,
                   help="stop after this stage ('pool': write the query FASTAs, e.g. to map "
                        "them on poplar with refdb.poplar_script)")
    p.add_argument("--contigs-paf", help="import this PAF (minimap2.log and the target record "
                                         "beside it) instead of mapping the contig queries")
    p.add_argument("--reads-paf", help="import this PAF (minimap2.log and the target record "
                                       "beside it) instead of mapping the read queries")
    p.add_argument("--no-mem-guard", action="store_true",
                   help=f"map even when MemAvailable is below the need + {KEEP_FREE_GB} GB")
    p.add_argument("--rule", choices=RULES, default=DEFAULT_RULE,
                   help=f"step-8 clustering rule (default {DEFAULT_RULE}; module docstring). "
                        "The nbhd rules run skani triangle over the top-hit genomes' target "
                        "FASTAs (stage 'ani'); a rule change on an existing run is refused "
                        "before skani runs unless --redo cluster (or --redo ani)")
    p.set_defaults(fn=_cli_cluster)
    q = sub.add_parser("cluster-launcher", help="write a systemd-run launcher for steps 8-9")
    q.add_argument("--run-dir", required=True)
    q.add_argument("--out", required=True, help="launcher script to write")
    q.add_argument("--threads", type=int, default=8)
    q.add_argument("--split-index", default="4G")
    q.add_argument("--targets-list")
    q.add_argument("--reads-paf", help="the reads were mapped elsewhere (poplar): import them")
    q.add_argument("--contigs-paf")
    q.add_argument("--unit")
    q.add_argument("--extra", default="", help="more `cluster` arguments, one string")
    q.set_defaults(fn=_cli_launcher)


def read_targets_list(path):
    """Target FASTAs of a list file, sorted by genome id: one path or REFDB genome id per line
    ('#' comments), or a listing TSV whose first line starts with 'gid' (columns gid and path:
    refdb.poplar_script's <launcher>.targets.tsv, clusters/work/targets.tsv, refdb listings);
    a listed path that is not a file falls back to its gid. Genome ids resolve through
    refdb.targets(gids=...)."""
    with open(path) as fh:
        lines = [x.rstrip("\n") for x in fh if x.strip() and not x.startswith("#")]
    paths, gids = [], []
    if lines and lines[0].split("\t")[0] == "gid":
        head = lines[0].split("\t")
        ip = head.index("path") if "path" in head else None
        for x in lines[1:]:
            f = x.split("\t")
            if ip is not None and len(f) > ip and os.path.isfile(f[ip]):
                paths.append(f[ip])
            else:
                gids.append(f[0])
    else:
        for x in lines:
            t = x.split()[0]
            (paths if os.path.isfile(t) else gids).append(t)
    if gids:
        from . import refdb
        paths += refdb.targets(gids=gids)
    return sorted(set(paths), key=lambda p: (C.fasta_stem(p), p))


def default_targets(run_dir, redo=None, refdb=None):
    """(targets, source) when no --targets-list is given: the run's saved map-stage list
    (clusters/work/targets.tsv) unless --redo pool/map, so a resumed run maps against what it
    mapped before although REFDB grows; else refdb.targets()."""
    saved = os.path.join(os.path.abspath(run_dir), "clusters", "work", "targets.tsv")
    if os.path.isfile(saved) and redo not in ("pool", "map"):
        return read_targets_list(saved), saved
    if refdb is None:
        from . import refdb
    return list(refdb.targets()), "refdb.targets()"


def _cli_cluster(a):
    try:
        from . import refdb
    except ImportError as exc:
        refdb, why = None, exc
    if a.targets_list:
        targets = read_targets_list(a.targets_list)
        source = os.path.abspath(a.targets_list)
    elif refdb is not None:
        targets, source = default_targets(a.run_dir, a.redo, refdb)
    else:
        raise SystemExit(f"refdb is not available ({why}); pass --targets-list and --lineages")
    C.log(f"targets: {len(targets)} from {source}", STAGE)
    if a.lineages:
        lineage_fn = C.read_json(a.lineages).get
    elif refdb is not None:
        n = refdb.ensure_lineages({C.fasta_stem(t) for t in targets})
        if n:
            C.log(f"refdb: resolved {n} missing lineages", STAGE)
        lineage_fn = refdb.lineage
    else:
        raise SystemExit(f"refdb is not available ({why}); pass --lineages")
    res = run(a.run_dir, targets=targets, lineage_fn=lineage_fn, threads=a.threads,
              split_index=a.split_index or None, tmp_dir=a.tmp_dir,
              require_step7=not a.without_step7, use_reads=not a.no_reads, reads1=a.reads1,
              reads2=a.reads2, contigs_fasta=a.contigs_fasta, max_read_pairs=a.max_read_pairs,
              build=not a.no_build, redo=a.redo, targets_source=source,
              stop_after=a.stop_after, contigs_paf=a.contigs_paf, reads_paf=a.reads_paf,
              allow_partial_step7=a.allow_partial_step7, mem_guard=not a.no_mem_guard,
              rule=a.rule)
    if a.stop_after:
        print(json.dumps({k: v for k, v in res.items() if k in ("stopped_after", "queries")},
                         indent=1))


# ================================================================================ launcher
#: mapping rates for the launcher's runtime estimate (FM, 4 threads, under load ~75-90 on 64):
#: contigs as fragments.RATES (index ~52 s per Gbp; ~1.6 s per Mbp of query per Gbp of target);
#: reads from the cluster_sim pilot 2026-12-03 (99,084 mates = 14.9 Mbp against 0.40 Gbp in two
#: 200M parts: ~4.3 s of mapping + merge -> ~0.72 s per Mbp per Gbp). Against all of REFDB a
#: query has more hits (up to -N 50 each), so the estimate is a lower bound x 1-3.
MAP_RATES = {"index_s_per_gbp": 52.0, "contig_s_per_mbp_gbp": 1.6, "read_s_per_mbp_gbp": 0.72,
             "threads_measured": 4}


def launcher(run_dir, script_path, *, threads=8, split_index="4G", targets=None,
             targets_source=None, reads_paf=None, contigs_paf=None, unit=None, extra_args=()):
    """Write a bash launcher that runs steps 8-9 for run_dir as a systemd-run --user unit
    (LimitNOFILE=1048576, nice 10, MemoryMax, MemorySwapMax=0) after checking FM's available
    memory (MemoryMax + KEEP_FREE_GB). The header carries the peak-RSS model (map_need_gb), a
    runtime range and the pool it was computed from: the pool stage must have run (cluster
    --stop-after pool), since the query sizes set the estimates. Nothing is started here.
    Returns (script_path, estimate dict)."""
    import shlex
    run_dir = os.path.abspath(run_dir)
    work = os.path.join(run_dir, "clusters", "work")
    pj = os.path.join(work, "pool.json")
    if not os.path.isfile(pj):
        raise FileNotFoundError(f"{pj} missing: run `cluster --run-dir {run_dir} --stop-after "
                                f"pool` first (the estimates need the pool's query sizes)")
    pool = C.read_json(pj)
    if targets is None:
        targets, targets_source = default_targets(run_dir)
    tbp = _target_bp_estimate(targets)
    contig_mbp = (pool.get("contig_bp") or 0) / 1e6
    read_mbp = ((pool.get("reads") or {}).get("bp") or 0) / 1e6
    local = [k for k, n, imp in (("contig", pool.get("n_contigs"), contigs_paf),
                                 ("read_pair", pool.get("n_read_pairs"), reads_paf))
             if n and not imp]
    qbp = {"contig": contig_mbp * 1e6, "read_pair": read_mbp * 1e6}
    need = max([map_need_gb(k, tbp, split_index, qbp[k]) for k in local] or [1.0])
    mem_max = int(math.ceil(need + 6))
    avail_need = mem_max + KEEP_FREE_GB
    gbp = tbp / 1e9
    scale = MAP_RATES["threads_measured"] / max(1, threads)
    secs = 0.0
    for k in local:
        rate = MAP_RATES["contig_s_per_mbp_gbp" if k == "contig" else "read_s_per_mbp_gbp"]
        mbp = contig_mbp if k == "contig" else read_mbp
        secs += MAP_RATES["index_s_per_gbp"] * gbp + rate * mbp * gbp * scale
    hours = (round(secs / 3600, 2), round(3 * secs / 3600, 2))
    unit = unit or "magp-cluster-" + "".join(
        ch if ch.isalnum() or ch in "_.-" else "_" for ch in os.path.basename(run_dir))
    args = ["--run-dir", run_dir, "--threads", str(threads), "--split-index", split_index]
    if targets_source and os.path.isfile(str(targets_source)):
        args += ["--targets-list", os.path.abspath(targets_source)]
    if reads_paf:
        args += ["--reads-paf", os.path.abspath(reads_paf)]
    if contigs_paf:
        args += ["--contigs-paf", os.path.abspath(contigs_paf)]
    args += list(extra_args)
    cmd = " ".join(shlex.quote(str(x)) for x in [C.PYTHON, "-m", "mag_pipeline", "cluster", *args])
    est = dict(target_gbp=round(gbp, 3), n_targets=len(targets), targets_source=targets_source,
               mapped_here=local, contig_mbp=round(contig_mbp, 2), read_mbp=round(read_mbp, 2),
               peak_gb=need, memory_max_gb=mem_max, need_available_gb=avail_need, hours=hours,
               rates=MAP_RATES)
    text = f"""#!/bin/bash
# mag_pipeline steps 8-9 (cluster) for {run_dir}
# generated {C.now_ct()} by mag_pipeline.cluster.launcher; the orchestrator runs it.
# targets: {len(targets)} FASTAs, ~{gbp:.2f} Gbp ({targets_source}); split index -I {split_index}
# pool: {pool.get('n_contigs')} contigs ({contig_mbp:.1f} Mbp), {pool.get('n_read_pairs')} read
#   pairs ({read_mbp:.1f} Mbp); mapped here: {', '.join(local) or 'nothing (imports)'}
# peak RSS ~{need} GB (one index part: 0.4 + 7.2 GB per Gbp of part, + the query batch);
#   MemoryMax {mem_max}G, MemorySwapMax=0; refuses unless MemAvailable >= {avail_need} GB
#   (MemoryMax + the {KEEP_FREE_GB} GB FM keeps free)
# runtime ~{hours[0]}-{hours[1]} h at {threads} threads (mapping; lower bound x 1-3, rates
#   {MAP_RATES}); clustering and the genome builds add minutes to an hour
# disk: the PAFs under {work} (~1/4 of the query size per -N 50 hit list, gzipped) + one
#   --split-prefix temp file per index part
set -euo pipefail
cd {shlex.quote(C.PRFBA)}
AVAIL=$(awk '/^MemAvailable:/ {{print int($2/1048576)}}' /proc/meminfo)
echo "FM now: $(uptime)"; echo "MemAvailable: $AVAIL GB"
if [ "$AVAIL" -lt {avail_need} ]; then echo "only $AVAIL GB available (< {avail_need}); not launching" >&2; exit 1; fi
systemd-run --user --unit={shlex.quote(unit)} --collect --nice=10 \\
  -p LimitNOFILE=1048576 -p MemoryMax={mem_max}G -p MemorySwapMax=0 \\
  --working-directory={shlex.quote(C.PRFBA)} \\
  {cmd}
echo "started {unit}; follow: journalctl --user -u {unit} -f ; result: {os.path.join(run_dir, 'clusters', 'summary.json')}"
"""
    with C.atomic_open(script_path) as fh:
        fh.write(text)
    os.chmod(script_path, 0o755)
    return script_path, est


def _cli_launcher(a):
    import shlex
    targets, source = (read_targets_list(a.targets_list), os.path.abspath(a.targets_list)) \
        if a.targets_list else (None, None)
    path, est = launcher(a.run_dir, a.out, threads=a.threads, split_index=a.split_index,
                         targets=targets, targets_source=source, reads_paf=a.reads_paf,
                         contigs_paf=a.contigs_paf, unit=a.unit,
                         extra_args=shlex.split(a.extra or ""))
    print(json.dumps({"launcher": path, **est}, indent=1, default=str))
