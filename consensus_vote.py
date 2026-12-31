#!/usr/bin/env python
"""
consensus_vote.py -- the consensus vote (CV): prFBA's identity-weighted PGFam vote over an ASV's
16S neighbours, as a gene-content rule for the 16S synthetic-genome builders
(build_synthetic_genomes.py / build_synthetic_genomes_parallel.py --content vote).

The rule is the benchmarked one, ported from the reference implementation
region_validation/shared_reference/picrust2_matching_review/consensus/ec_run.py (EC benchmark)
and flux_gem.py (genome build, stages hoods + genomes), Andrew's decisions of 2026-12-16/17:

  0. Abstention is the selector's (n_selected == 0); the vote runs only for answered ASVs.
  1. Neighbours (D3): pfunc_estimator.neighbours_from_decisions(rec, dedup='species',
     reps_first=False) over the first HITS_USED = 100 hits of the selection audit: stage 0
     (coverage >= 0.90, |SW - edlib| <= 0.02, identity >= 0.865), sorted (-identity,
     -align_score), one neighbour per species (before the K = 100 cap), w = exp(-(id1 - id)/tau),
     tau = 0.02, id1 = the best stage-0 survivor; no survivor -> the selected reps at w = 1.
     The benchmark called neighbours_from_hits(rec, reps=<exact-tie reps>, dedup='species',
     reps_first=False) on the raw hit record; build_for_asv holds the audit, and the two are
     equal on the d100 record shape (tests/test_consensus_vote.py T2).
  2. Keep filter: neighbours absent from the PGFam store or with an empty PGFam set are dropped
     and q is renormalized over the kept ones (flux_gem.py:98-99; ec_run.py:343). The dropped
     weight share is recorded, and the share of the kept weight whose PGFam set was fetched
     from BV-BRC for this run (D4: missing sets are fetched unless --pfunc-no-fetch).
  3. Vote: q_p = sum_j w_j 1[p in PGF(j)] / sum_j w_j over the kept neighbours (no prior, no
     shrinkage, no clamp); a family is voted when q_p >= THR = 0.5 - 1e-12 (D2). The numerator
     is accumulated per family in neighbour order and the denominator is numpy's sum of the
     weights, as np.bincount(...)/w.sum() does in the reference (flux_gem.py:107-110).
  4. Carriers: per voted family, the kept neighbours carrying it in -w order (stable: list order
     breaks ties), at most TOPC = 8 (flux_gem.py:123-130).
  5. Donor: the FIRST carrier, in that order, whose BV-BRC PATRIC genome dict has a feature
     with that pgfam_id; the family contributes the function strings of ALL of that donor's
     features in the family (flux_gem.py:201-212, 247-256). The reference fetched only rank 0;
     production walks down ranks 0..7, loading or fetching each carrier's dict as needed, and
     counts the fall-throughs. A family with no donor among its carriers is dropped and
     counted (D5).
  6. F2: function strings found only on PGFam-less features of a BUILT rep (per rep: functions
     of PGFam-less features minus functions of its PGFam features; union over the reps) are
     added (flux_gem.py:262-264).
  7. Initial probability: a voted function gets the max q over the families that donate it;
     an F2 function gets k/n over the built reps (the union build's value); a function that is
     both gets the max of the two (the reference combines by max, flux_gem.py:260-264).
     The released E3 then overrides it wherever E3 is nonzero, at EVERY selection size, n = 1
     included (Andrew, 2026-12-17 "proceed with E3 even for n=1"; pfunc_estimator.MIN_N = 1).
     A feature with no PGFam, no estimate or an E3 of 0 keeps its initial probability.
     The builders' --e3-n1 off (their default since 2026-12-30, Andrew's decision 5) runs no E3
     on a genome built from ONE rep: every feature of it has p = 1 (arm A of the n = 1 flux
     test), stamped 'p=E3(n>=2)/1(n=1)' (pricing_id), the tail stamped before 2026-12-17.

The genome object (rewrite_features) keeps the union merge's header (scientific_name, taxonomy,
source_id ...: the reps' taxonomic call) and replaces its features: one feature per function
of the vote, built exactly as codiffusion_bioreactor/bvbrc_to_kbase_genome.py's
create_synthetic_genome builds one (the first occurrence's type and aliases; ids {asv}_{i},
i = 1..N in order: the reps' kept functions in merge order, then the donor-only functions).
Pricing (D1) is done by the builder (build_synthetic_genomes.ContentContext.apply).

CONTENT KEY (Andrew, 2026-12-22: function strings are to reach the PGFam standard, "yes split
multi-function proteins into their constituent function strings"). The vote is keyed on one of
function_strings.KEYS. `pgfam` is the library default (KEY_DEFAULT: code that builds the vote
itself, e.g. port_check, the region-validation gates and mag_pipeline, keeps steps 1-7 unchanged);
the builders' CLI default of a vote build is `role` since 2026-12-30 (Andrew: "yes" to making the
function-string vote the default; build_synthetic_genomes.CONTENT_KEY_VOTE_DEFAULT), and
`--content-key pgfam` asks for the PGFam vote there.

  pgfam   steps 1-7 above, on BV-BRC PGFam ids (the CLI default vote of 2026-12-20 to 2026-12-30,
          and the PGFam vote deployments of 2026-12-18; the codiffusion deployment uploaded on
          2026-12-25 is a role vote).
  role    the single functions of the RAST product text (function_strings.roles: split_role,
          then normalize_role as the key, EC digits kept), one voted feature per single
          function -- the key Andrew named for the vote, the pricing and the selection.
  string  the whole raw product string, one vote per string: a comparison arm only.

NEAR-EMPTY RECORDS (`near_empty`, NEAR_EMPTY_DEFAULT = 'keep'). A BV-BRC record with no PGFam
row and almost no function name (function_strings.NEAR_EMPTY_MAX_FUNCTIONS) votes "absent" on
nearly every function, which says something about BV-BRC's annotation and nothing about the
genome. With near_empty='drop' such a relative is DROPPED AND COUNTED before the keep filter
(split_near_empty; diag n_refused_near_empty, its weight share and up to 20 ids), exactly as the
source gate drops a relative of a refused source. The default keeps them, so no build changes
unless it asks; the rule id names the choice ('near_empty=drop'), and a built REP is EXEMPT from
the drop (split_near_empty's `exempt`) and only counted (diag n_near_empty_reps): a rep is in its
own neighbour list, and without the exemption the rule would take a genome's own reference out of
the vote it anchors, leaving the genome without the functions only that reference carries.
Andrew, 2026-12-28: the BV-BRC genomes that are still near-empty after the local RASTtk
re-annotation are left out of the vote.

A string/role vote keeps stage 0, the neighbours, the weights and the threshold of the PGFam
vote, and differs in exactly what the units force (vote_strings):
  * keep filter: a relative is kept when the FunctionStore has a record for it with at least one
    value for the key (a missing record is never a silent drop: it is counted in the diagnostics
    and in prepare_content's store report);
  * no donor walk and no unvoted (F2) additions -- a function without a PGFam must WIN the vote
    to enter the genome (Andrew, 2026-12-22), so a genome's content is exactly the voted values;
  * source feature of a voted value: its first occurrence among the BUILT reps (the merge's
    rule), else the highest-weight kept relative carrying it (FunctionStore.source), whose fv1
    row (feature id, PGFam / FIGFAM / PLFAM, gene) becomes the feature's aliases -- no genome
    dict is loaded for it, so relatives outside the genome cache (and outside BV-BRC) can source
    a function;
  * the function TEXT of a role is the most frequent raw spelling among the kept relatives
    (FunctionStore.spell: one vote per genome, ties sorted); for 'string' it is the string;
  * initial probability = the vote's q for every feature. The shipped E3 prices PGFam features,
    so it is not applied; a pricing callable (ContentContext(price=...), wired to
    pfunc_strings.reweight_asv by the builder's --content-pricing e3) replaces q where it has an
    estimate, and the rule id names what priced the genome ('p=q(n>=1)' with no callable).

ANNOTATION SOURCES (`sources`, SOURCES_DEFAULT = ('bvbrc',)). A function-string vote can read a
relative annotated by the SEED server as well as a BV-BRC one (function_strings' two record
schemas), since neither the key nor the source rule needs a PGFam. It does so only when the build
says so: by default a SEED record among the store's relatives is DROPPED AND COUNTED
(split_by_source; diag n_refused_source, refused_source_counts and the weight share), so a store
that gains SEED records changes no build. The accepted set appears in the rule id only when it is
not the default, and diag counts the sources the kept relatives actually came from.

Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import hashlib
import json
import os
import threading
from collections import Counter

import numpy as np

import pfunc_estimator as P

# --------------------------------------------------------------------------- constants
K = P.K                    # 100 neighbours (frozen with tau; RULE:60)
TAU = P.TAU                # 0.02
HITS_USED = P.HITS_USED    # first 100 hits
DEDUP = "species"
REPS_FIRST = False
THR = 0.5 - 1e-12          # membership q >= THR (ec_run.py:44; flux_gem.py:47)
TOPC = 8                   # carriers kept per voted family (flux_gem.py:49)

RULE_NAME = "VOTE"
# The released pricing tails (Andrew, 2026-12-17 "proceed with E3 even for n=1"): E3 prices the
# vote genome at EVERY selection size, n = 1 included, and --pfunc kn leaves the vote's initial p
# everywhere. Up to that decision the tails were 'p=E3(n>=2)/1(n=1)' and 'p=initial(n>=2)/1(n=1)'.
# These are the tails of --e3-n1 on (the library default, pfunc_estimator.E3_N1_DEFAULT) and of
# every kn build; the builders' CLI default since 2026-12-30 is --e3-n1 off, whose e3 tail is
# 'p=E3(n>=2)/1(n=1)' (N1_TAIL below; pricing_id).
PRICING_IDS = {"e3": "p=E3(n>=1)", "kn": "p=initial(n>=1)"}
# The tail of an e3 build with --e3-n1 off (the builders' default since 2026-12-30): no E3 on a
# genome built from one rep, whose features all have p = 1. The same text as the tail stamped
# before 2026-12-17, which meant the same thing at n = 1.
N1_TAIL = "/1(n=1)"

# --------------------------------------------------------------------------- the content key
# What one vote is about (function_strings.KEYS). 'role' and 'string' are the function-string keys
# (module docstring, CONTENT KEY); 'role' is the builders' CLI default of a vote since 2026-12-30
# (build_synthetic_genomes.CONTENT_KEY_VOTE_DEFAULT; Andrew: "yes" to the function-string vote as
# the default), as in the codiffusion deployment uploaded on 2026-12-25. KEY_DEFAULT stays 'pgfam':
# it is the keyword default of rule_id and required_genomes, and the PGFam path's sentinel. The
# rule id carries the key's token, so a manifest says which one built it and the builders' out-dir
# guard can refuse to mix two keys in one directory.
KEY_DEFAULT = "pgfam"
KEYS = ("pgfam", "string", "role")
STRING_KEYS = ("string", "role")
KEY_TOKENS = {"pgfam": "PGFam", "string": "string", "role": "role"}
# The initial p of a string/role vote is the vote's q at every n, unless the build gives a pricing
# callable (pfunc_strings.reweight_asv: E3 in the function namespace); ContentContext.apply calls it.
Q_PRICING_ID = "p=q(n>=1)"
# Which annotation sources a function-string vote accepts among its relatives (genome_source.
# SOURCES). The shipped default is BV-BRC alone, so a store that also holds SEED records
# ('fv1-seed', seed_annotate.py) changes no build unless the build asks for them; a relative of a
# refused source is DROPPED AND COUNTED (diag n_refused_source), never silently ignored. The token
# appears in the rule id only when it is not the default, so every stamp written so far is
# unchanged.
SOURCES_DEFAULT = ("bvbrc",)
# What a vote does with a relative whose record is near-empty (function_strings.is_near_empty):
# 'keep' = count it as any other relative (the shipped behavior, so every build so far is
# unchanged), 'drop' = leave it out of the vote and the pricing, dropped and counted. Named in the
# rule id only when it is 'drop'.
NEAR_EMPTY_MODES = ("keep", "drop")
NEAR_EMPTY_DEFAULT = "keep"
_FS = None
_GS = None


def _fs():
    """function_strings, imported on first use (the pgfam vote needs nothing from it)."""
    global _FS
    if _FS is None:
        import function_strings
        _FS = function_strings
    return _FS


def _gs():
    """genome_source, imported on first use (the pgfam vote needs nothing from it)."""
    global _GS
    if _GS is None:
        import genome_source
        _GS = genome_source
    return _GS


def check_key(key):
    """The content key, or ValueError (no silent default)."""
    if key not in KEYS:
        raise ValueError(f"content key must be one of {KEYS}, not {key!r}")
    return key


def check_sources(sources):
    """The accepted annotation sources as a sorted tuple, or ValueError. SOURCES_DEFAULT
    ('bvbrc',) is the shipped set; ('bvbrc', 'seed') also admits SEED-annotated relatives."""
    got = tuple(sorted({s for s in (sources or ())}))
    if not got:
        raise ValueError("a vote accepts at least one annotation source "
                         f"{_gs().SOURCES}, not {sources!r}")
    for s in got:
        _gs().check_source(s)
    return got


def sources_token(sources):
    """The rule-id token of an accepted-source set: '' for the shipped default (so every stamp
    written so far is byte-identical), else 'sources=bvbrc+seed'."""
    got = check_sources(sources)
    return "" if got == tuple(sorted(SOURCES_DEFAULT)) else "sources=" + "+".join(got)


def content_sources_of(content):
    """The annotation sources a manifest _meta['content'] stamp was built with: SOURCES_DEFAULT
    for every stamp without a 'sources=' field (each one written so far), else the set it
    names. None when `content` is not a vote stamp."""
    if not is_vote_content(content):
        return None
    got = [f[len("sources="):] for f in content.split("|") if f.startswith("sources=")]
    if len(got) > 1:
        raise ValueError(f"content stamp {content!r} names {len(got)} source sets")
    return check_sources(got[0].split("+")) if got else tuple(sorted(SOURCES_DEFAULT))


def content_pricing_of(content):
    """The pricing a manifest _meta['content'] stamp names: the token of its 'p=' field, which is
    'q' for a function-string vote left at the vote's q, a pricing callable's own id ('E3[role]')
    for one priced by a hook, and the PGFam vote's --pfunc ('E3' with --pfunc e3, 'initial' with
    --pfunc kn; an e3 run with --pfunc-min-n m > 1 stamps 'p=E3(n>=m)/initial(n<m)' and reads
    back as 'E3', the estimator that priced it). None when `content` is not a vote stamp."""
    if not is_vote_content(content):
        return None
    got = [f[len("p="):] for f in content.split("|") if f.startswith("p=")]
    if len(got) != 1:
        raise ValueError(f"content stamp {content!r} names {len(got)} pricings")
    return got[0].split("(")[0]


def split_by_source(neighbours, store, sources=SOURCES_DEFAULT):
    """Split a neighbour list by the annotation source of each genome's record:
    (accepted [(gid, w)], refused [(gid, w, source)]). A genome with NO record is accepted here
    and counted by keep_filter as missing (one place counts one thing); a record whose source
    the build does not accept is refused and named. A record whose source genome_source cannot
    name (GenomeSourceError) is refused as 'unknown': the gate fails closed. With the shipped
    SOURCES_DEFAULT and a BV-BRC-only store nothing is ever refused."""
    allow, F = check_sources(sources), _fs()
    GS = _gs()
    ok, refused = [], []
    for g, w in neighbours:
        try:
            src = GS.source_of(str(g), store=store)
        except (F.MissingGenome, F.BadRecord):
            # no record (keep_filter counts it) or an unreadable one, which raises again in the
            # vote itself, so it is not swallowed here
            ok.append((g, w))
            continue
        except GS.GenomeSourceError:
            refused.append((g, w, "unknown"))       # a source this code cannot name: never used
            continue
        if src in allow:
            ok.append((g, w))
        else:
            refused.append((g, w, src))
    return ok, refused


def check_near_empty(mode, key=None, sources=None):
    """The near-empty rule of a vote, or ValueError: NEAR_EMPTY_MODES, and 'drop' only for a
    function-string key, since the PGFam vote reads PGFam sets and no record at all. `sources` is
    accepted for symmetry with check_rasttk_steps and is not restricted: a near-empty record of
    any accepted source is judged the same way."""
    if mode is None:
        return NEAR_EMPTY_DEFAULT
    if mode not in NEAR_EMPTY_MODES:
        raise ValueError(f"the near-empty rule must be one of {NEAR_EMPTY_MODES}, not {mode!r}")
    if mode == "drop" and key is not None and check_key(key) == "pgfam":
        raise ValueError("near_empty='drop' needs a function-string key: the PGFam vote reads the "
                         "BV-BRC PGFam cache, which holds no annotation record to judge")
    return mode


def content_near_empty_of(content):
    """The near-empty rule a vote stamp was built with: NEAR_EMPTY_DEFAULT for every stamp
    without a 'near_empty=' field (each one written before 2026-12-28), else the rule it names.
    None when `content` is not a vote stamp."""
    if not is_vote_content(content):
        return None
    got = [f[len("near_empty="):] for f in content.split("|") if f.startswith("near_empty=")]
    if len(got) > 1:
        raise ValueError(f"content stamp {content!r} names {len(got)} near-empty rules")
    return check_near_empty(got[0]) if got else NEAR_EMPTY_DEFAULT


def split_near_empty(neighbours, store, near_empty=NEAR_EMPTY_DEFAULT,
                     max_functions=None, exempt=()):
    """Split a neighbour list by whether each genome's record is near-empty:
    (kept [(gid, w)], dropped [(gid, w)]). With near_empty='keep' nothing is dropped. A genome
    with NO record is kept here and counted by keep_filter as missing (one place counts one
    thing), and so is one whose record cannot be read, which raises again in the vote itself.

    `exempt`: genome ids this rule must never drop, whatever their record holds -- the BUILT
    REFERENCES. A rep is in its own neighbour list (its rank-1 decision), so without this the
    rule would take the genome's own reference out of the vote it anchors: its own functions
    would then carry only the other relatives' weight, and the ones only it holds would fall
    below THR and vanish from a genome stamped as built from it."""
    if check_near_empty(near_empty) == "keep":
        return list(neighbours), []
    F = _fs()
    keep_always = {str(g) for g in exempt or ()}
    kw = {} if max_functions is None else {"max_functions": max_functions}
    ok, dropped = [], []
    for g, w in neighbours:
        if str(g) in keep_always:
            ok.append((g, w))
            continue
        try:
            near = store.is_near_empty(str(g), **kw)
        except (F.MissingGenome, F.BadRecord):
            ok.append((g, w))
            continue
        (dropped if near else ok).append((g, w))
    return ok, dropped


def pricing_id(pricing="e3", min_n=P.MIN_N, dedup="species", e3_n1=P.E3_N1_DEFAULT):
    """The pricing tail of the rule id, from the run's settings: --pfunc ('e3' or 'kn'), and for
    e3 its --pfunc-min-n, --pfunc-dedup and --e3-n1. The released settings (min_n 1, species
    dedup, e3_n1 'on', the library default) give PRICING_IDS exactly; E3 with min_n m > 1 leaves
    n < m at the initial p; a non-species E3 dedup is named. e3_n1 'off': p = 1 at n = 1
    ('p=E3(n>=2)/1(n=1)'; with min_n m > 2 'p=E3(n>=m)/initial(2<=n<m)/1(n=1)')."""
    if pricing not in PRICING_IDS:
        raise ValueError(f"pricing must be one of {sorted(PRICING_IDS)}, not {pricing!r}")
    if pricing == "kn":
        return PRICING_IDS["kn"]
    m = max(1, int(min_n))
    e3 = "E3" if dedup == "species" else f"E3[dedup={dedup}]"
    if P.check_e3_n1(e3_n1) == "off":
        if m <= 2:
            return f"p={e3}(n>=2){N1_TAIL}"
        return f"p={e3}(n>={m})/initial(2<=n<{m}){N1_TAIL}"
    if m == 1:
        return f"p={e3}(n>=1)"
    return f"p={e3}(n>={m})/initial(n<{m})"


def content_e3_n1_of(content):
    """The --e3-n1 a vote stamp was built with: 'off' when its 'p=' field ends with N1_TAIL (p = 1
    at n = 1; also every stamp written before 2026-12-17, which meant the same), 'on' otherwise
    (q- and initial-priced stamps included: no E3, so nothing at n = 1 differs). None when
    `content` is not a vote stamp."""
    if not is_vote_content(content):
        return None
    got = [f[len("p="):] for f in content.split("|") if f.startswith("p=")]
    if len(got) != 1:
        raise ValueError(f"content stamp {content!r} names {len(got)} pricings")
    return "off" if got[0].endswith(N1_TAIL) else "on"


# Which naming steps of the RASTtk (local) records vote (function_strings.RASTTK_STEPS; the
# records' vote_steps). Both is the default and adds nothing to the stamp; any other set is named
# ('rasttk_steps=kmer_v2'), so two builds that differ only in it never share a stamp.
RASTTK_STEPS_DEFAULT = ("kmer_v2", "kmer_v1")


def check_rasttk_steps(steps, sources):
    """The RASTtk (local) vote steps of a vote over `sources` as a tuple in RASTTK_STEPS order,
    or ValueError: None means the default, and only a vote that accepts 'rasttk_local' may name
    another set."""
    if steps is None:
        return RASTTK_STEPS_DEFAULT
    got = tuple(s for s in RASTTK_STEPS_DEFAULT if s in set(steps))
    if "kmer_v2" not in got or len(got) != len(set(steps)):
        raise ValueError(f"RASTtk (local) vote steps must be kmer_v2, with or without kmer_v1, "
                         f"not {steps!r}")
    if got != RASTTK_STEPS_DEFAULT and "rasttk_local" not in check_sources(sources):
        raise ValueError(f"RASTtk (local) vote steps {'+'.join(got)} need the source rasttk_local")
    return got


def content_rasttk_steps_of(content):
    """The RASTtk (local) vote steps a vote stamp was built with: None when its sources do not
    include 'rasttk_local' (or it is no vote stamp), RASTTK_STEPS_DEFAULT when it names none."""
    src = content_sources_of(content)
    if src is None or "rasttk_local" not in src:
        return None
    got = [f[len("rasttk_steps="):] for f in content.split("|") if f.startswith("rasttk_steps=")]
    if len(got) > 1:
        raise ValueError(f"content stamp {content!r} names {len(got)} RASTtk step sets")
    return check_rasttk_steps(got[0].split("+") if got else None, src)


def rule_id(pricing="e3", min_n=P.MIN_N, dedup="species", key=KEY_DEFAULT,
            sources=SOURCES_DEFAULT, rasttk_steps=None, near_empty=NEAR_EMPTY_DEFAULT,
            e3_n1=P.E3_N1_DEFAULT):
    """The manifest _meta.content stamp of a vote build. pricing: the build's --pfunc ('e3', the
    default: E3 on the vote genome at every n; 'kn': the vote's initial p at every n); min_n,
    dedup: the e3 run's --pfunc-min-n and --pfunc-dedup (pricing_id). key: the content key
    (KEYS) -- 'pgfam' gives the stamp of every build since 2026-12-16, byte for byte; a
    function-string key names its token, that there is no donor walk and no F2, and what priced
    the genome (`pricing` is then the pricing callable's id, 'q' with no callable). sources: the
    annotation sources the vote accepted among its relatives; the shipped default adds no field,
    so a role build whose relatives are BV-BRC's carries the stamp it carried before this
    option existed. rasttk_steps: the RASTtk (local) naming steps that vote (check_rasttk_steps;
    named only when not both). near_empty: what the vote does with a relative whose record is
    near-empty (check_near_empty; named only when 'drop'). e3_n1: 'off' = no E3 (no pricing
    callable) on a genome built from one rep, p = 1 there; named in the tail of an E3-priced stamp
    only (pricing_id; 'p=E3[role](n>=2)/1(n=1)'), so 'on' and every q / kn stamp are unchanged."""
    P.check_e3_n1(e3_n1)
    head = f"{RULE_NAME}|K={K}|tau={TAU}|{DEDUP}|reps_first={REPS_FIRST}|THR=0.5-1e-12"
    steps = check_rasttk_steps(rasttk_steps, sources)
    nempty = check_near_empty(near_empty, key=key)
    if check_key(key) == "pgfam":
        if check_sources(sources) != tuple(sorted(SOURCES_DEFAULT)):
            raise ValueError(f"the PGFam vote reads BV-BRC PGFam sets only, so it cannot accept "
                             f"{sources!r}: a SEED-annotated genome has no PGFam cache entry")
        return f"{head}|PGFam|TOPC={TOPC}|F2=reps|{pricing_id(pricing, min_n, dedup, e3_n1)}"
    if pricing not in (None, "q") and ("|" in str(pricing) or not str(pricing).strip()):
        # the stamp's fields are '|'-separated, as is pfunc_strings.estimator_id: a pricing
        # callable names itself with a short token here and keeps its full id in _meta.pfunc
        raise ValueError(f"a pricing id must be a short token without '|', not {pricing!r}")
    tail = (Q_PRICING_ID if pricing in (None, "q") else
            f"p={pricing}(n>=2){N1_TAIL}" if e3_n1 == "off" else f"p={pricing}(n>=1)")
    src = sources_token(sources)
    if steps != RASTTK_STEPS_DEFAULT:
        src += "|rasttk_steps=" + "+".join(steps)
    if nempty != NEAR_EMPTY_DEFAULT:
        src = (src + "|" if src else "") + f"near_empty={nempty}"
    return (f"{head}|{KEY_TOKENS[key]}|donors=none|F2=none" + (f"|{src}" if src else "")
            + f"|{tail}")


def content_key_of(content):
    """The content key a manifest _meta['content'] stamp was built with ('pgfam' for every stamp
    up to 2026-12-22), or None when `content` is not a vote stamp (a union build)."""
    if not is_vote_content(content):
        return None
    tokens = set(content.split("|"))
    found = [k for k, t in KEY_TOKENS.items() if t in tokens]
    if len(found) != 1:
        raise ValueError(f"content stamp {content!r} names {len(found)} content keys")
    return found[0]


RULE_ID = rule_id("e3")
assert RULE_ID.endswith(PRICING_IDS["e3"]) and rule_id("kn").endswith(PRICING_IDS["kn"])
REFERENCE = ("region_validation/shared_reference/picrust2_matching_review/consensus/"
             "{ec_run.py, flux_gem.py} (benchmark of 2026-12-11, committed 19ea8ac)")


is_vote_content = P.is_vote_content   # True for a manifest _meta.content stamp 'VOTE|...'
assert is_vote_content(RULE_ID) and is_vote_content(rule_id("kn"))
assert content_key_of(RULE_ID) == "pgfam" and content_key_of(None) is None
assert all(content_key_of(rule_id("q", key=k)) == k for k in STRING_KEYS)
# a build that accepts only BV-BRC relatives (the default) stamps what it stamped before the
# option existed, and every stamp -- old or new -- reads back as the source set it was built with
assert rule_id("q", key="role", sources=("bvbrc",)) == rule_id("q", key="role")
assert content_sources_of(RULE_ID) == ("bvbrc",) and content_sources_of("union") is None
assert all(content_sources_of(rule_id("q", key=k, sources=s)) == tuple(sorted(s))
           for k in STRING_KEYS for s in (("bvbrc",), ("bvbrc", "seed"), ("seed",)))
assert all(content_sources_of(rule_id("q", key=k, sources=s)) == tuple(sorted(s))
           for k in STRING_KEYS for s in (("bvbrc", "rasttk_local"), ("rasttk_local",),
                                          ("bvbrc", "rasttk_local", "seed")))
assert content_key_of(rule_id("q", key="role", sources=("bvbrc", "seed"))) == "role"
assert content_rasttk_steps_of(rule_id("q", key="role", sources=("bvbrc", "rasttk_local"))) == \
    RASTTK_STEPS_DEFAULT and content_rasttk_steps_of(RULE_ID) is None
assert content_rasttk_steps_of(rule_id("q", key="role", sources=("bvbrc", "rasttk_local"),
                                       rasttk_steps=("kmer_v2",))) == ("kmer_v2",)
# the near-empty rule: 'keep' adds no field, so every stamp written before 2026-12-28 reads back
# as the rule it was built with, and 'drop' is named whatever else the stamp carries
assert rule_id("q", key="role", near_empty="keep") == rule_id("q", key="role")
assert content_near_empty_of(RULE_ID) == "keep" and content_near_empty_of("union") is None
assert all(content_near_empty_of(rule_id("q", key=k, sources=s, near_empty=m)) == m
           for k in STRING_KEYS for s in (("bvbrc",), ("bvbrc", "rasttk_local"))
           for m in NEAR_EMPTY_MODES)
assert content_near_empty_of(rule_id("q", key="role", sources=("bvbrc", "rasttk_local"),
                                     rasttk_steps=("kmer_v2",), near_empty="drop")) == "drop"
assert content_rasttk_steps_of(rule_id("q", key="role", sources=("bvbrc", "rasttk_local"),
                                       rasttk_steps=("kmer_v2",), near_empty="drop")) == ("kmer_v2",)
assert content_sources_of(rule_id("q", key="role", near_empty="drop")) == ("bvbrc",)
assert content_pricing_of(rule_id("q", key="role", near_empty="drop")) == "q"
assert content_key_of(rule_id("q", key="role", near_empty="drop")) == "role"
assert rule_id("q", key="role", sources=("bvbrc", "rasttk_local"), rasttk_steps=("kmer_v2", "kmer_v1")) \
    == rule_id("q", key="role", sources=("bvbrc", "rasttk_local"))
# every stamp also reads back as the pricing it was built with (the out-dir guard compares it)
assert content_pricing_of(RULE_ID) == "E3" and content_pricing_of(rule_id("kn")) == "initial"
# --e3-n1: 'on' (the library default) stamps what was stamped before it existed; 'off' names p = 1
# at n = 1 in an E3-priced tail only, and every stamp reads back as the setting it was built with
assert rule_id("e3", e3_n1="on") == RULE_ID and rule_id("kn", e3_n1="off") == rule_id("kn")
assert rule_id("e3", e3_n1="off").endswith("|p=E3(n>=2)/1(n=1)")
assert rule_id("E3[role]", key="role", e3_n1="off").endswith("|p=E3[role](n>=2)/1(n=1)")
assert rule_id("q", key="role", e3_n1="off") == rule_id("q", key="role")
assert content_e3_n1_of(rule_id("e3", e3_n1="off")) == "off" and content_e3_n1_of(RULE_ID) == "on"
assert content_e3_n1_of("union") is None
assert content_pricing_of(rule_id("e3", e3_n1="off")) == "E3"
assert content_pricing_of(rule_id("E3[role]", key="role", e3_n1="off")) == "E3[role]"
assert content_pricing_of(rule_id("e3", min_n=2)) == "E3"
assert all(content_pricing_of(rule_id("q", key=k)) == "q" for k in STRING_KEYS)
assert content_pricing_of(rule_id("E3[role]", key="role")) == "E3[role]"
assert content_pricing_of("union") is None and content_pricing_of(None) is None


# =========================================================================== neighbours
def vote_neighbours(rec, info=None):
    """The vote's neighbour list [(gid, w)] from a selection-audit record (D3)."""
    return P.neighbours_from_decisions(rec, dedup=DEDUP, K=K, tau=TAU, reps_first=REPS_FIRST,
                                       info=info, hits_used=HITS_USED)


def required_genomes(rec, key=KEY_DEFAULT):
    """Genome ids whose PGFam sets a vote build of this ASV can look up: the vote's neighbours
    (reps_first=False) and E3's neighbours (reps_first=True; the vote genome is priced by E3 at
    every selection size). Both lists are needed: with reps_first=False a conspecific assembly can replace a
    rep's species slot (pfunc_estimator.required_genomes(..., reps_first=False) is the same
    neighbour set plus clade members). [] for a record without reps.

    A function-string key needs the vote's neighbours alone here: the PGFam E3 does not price
    it, so its reps_first=True list is not looked up. A function-string vote priced by E3 in the
    function namespace (--content-pricing e3, the CLI default for role / string since 2026-12-30)
    reads that estimator's own neighbours and clade members, which
    build_synthetic_genomes.content_required_genomes adds (pfunc_strings.required_genomes)."""
    if not rec or not rec.get("selected"):
        return set()
    out = {g for g, _ in vote_neighbours(rec)}
    if check_key(key) != "pgfam":
        return out
    out |= {g for g, _ in P.neighbours_from_decisions(rec, dedup=DEDUP, K=K, tau=TAU,
                                                      reps_first=True, hits_used=HITS_USED)}
    return out


def _get(sets, gid):
    if sets is None:
        return None
    return sets.get(str(gid))


def keep_filter(neighbours, sets, fetched=None):
    """Drop neighbours absent from `sets` (PGFamStore or {gid: set}) or with an empty set
    (flux_gem.py:98-99). Returns (kept [(gid, w)], diag). fetched: ids whose set was fetched from
    BV-BRC for this run (their share of the kept weight is recorded)."""
    kept, n_missing, n_empty, w_drop = [], 0, 0, 0.0
    for g, w in neighbours:
        s = _get(sets, g)
        if s is None:
            n_missing += 1
            w_drop += float(w)
        elif not len(s):
            n_empty += 1
            w_drop += float(w)
        else:
            kept.append((str(g), float(w)))
    wall = sum(float(w) for _, w in neighbours)
    wkept = sum(w for _, w in kept)
    wf = sum(w for g, w in kept if fetched and g in fetched)
    # id1's neighbour is fixed BEFORE the filter: the (first) neighbour of the largest weight,
    # w = 1 (the best stage-0 survivor, or the first rep in the no-survivor fallback); it may
    # itself be dropped, so the first kept neighbour is recorded separately
    id1 = None
    if neighbours:
        wmax = max(float(w) for _, w in neighbours)
        id1 = next(str(g) for g, w in neighbours if float(w) == wmax)
    diag = {"n_raw": len(neighbours), "n_neighbours": len(kept), "n_missing": n_missing,
            "n_empty": n_empty,
            "excluded_weight_share": (wall - wkept) / wall if wall else 0.0,
            "fetched_weight_share": wf / wkept if wkept else 0.0,
            "id1_neighbour": id1,
            "id1_neighbour_kept": bool(id1 is not None and any(g == id1 for g, _ in kept)),
            "first_kept_neighbour": kept[0][0] if kept else None}
    return kept, diag


# =========================================================================== vote
def vote(kept, sets):
    """q over the kept neighbours: {pgfam: q} (every family some kept neighbour carries), and
    the voted families [p with q >= THR] in sorted order."""
    if not kept:
        return {}, []
    w = np.array([x for _, x in kept], dtype=np.float64)
    num = {}
    for (g, wj) in kept:
        for p in _get(sets, g):
            num[p] = num.get(p, 0.0) + wj
    tot = w.sum()
    q = {p: float(v / tot) for p, v in num.items()}
    voted = sorted(p for p, x in q.items() if x >= THR)
    return q, voted


def carriers(kept, sets, voted, topc=TOPC):
    """{voted family: [carrier gids in -w order, at most topc]} (flux_gem.py:123-130)."""
    order = sorted(range(len(kept)), key=lambda j: -kept[j][1])
    vs = set(voted)
    cs = {p: [] for p in voted}
    for j in order:
        g = kept[j][0]
        for p in _get(sets, g):
            if p in vs and len(cs[p]) < topc:
                cs[p].append(g)
    return cs


# =========================================================================== genome dicts
def fam_fns(gd):
    """({pgfam: set of function strings}, function strings found only on PGFam-less features)
    of one genome dict (flux_gem.py:201-212: the top-level pgfam_id, empty strings skipped)."""
    by, with_pg, without = {}, set(), set()
    for ft in gd.get("features", []):
        fns = [f for f in (ft.get("functions") or []) if f]
        p = ft.get("pgfam_id")
        if p:
            by.setdefault(p, set()).update(fns)
            with_pg.update(fns)
        else:
            without.update(fns)
    return by, without - with_pg


def f2_functions(rep_dicts):
    """Function strings found only on PGFam-less features of a built rep, unioned over reps."""
    out = set()
    for gd in rep_dicts:
        out |= fam_fns(gd)[1]
    return out


def choose_donors(carrier_lists, load):
    """Walk each voted family's carriers (rank 0..) to the first whose dict (load(gid) -> dict
    or None) has a feature with that pgfam_id. Returns (donors {p: (gid, rank, sorted fns)},
    no_donor [p], diag). Genome dicts are loaded once per call."""
    ff, failed = {}, set()

    def fams_of(g):
        if g not in ff:
            gd = load(g)
            if gd is None:
                failed.add(g)
                ff[g] = None
            else:
                ff[g] = fam_fns(gd)[0]
        return ff[g]

    donors, no_donor, ranks = {}, [], Counter()
    for p in sorted(carrier_lists):
        found = None
        for rank, g in enumerate(carrier_lists[p]):
            by = fams_of(g)
            if by and by.get(p):
                found = (g, rank, sorted(by[p]))
                break
        if found is None:
            no_donor.append(p)
            continue
        donors[p] = found
        ranks[found[1]] += 1
    diag = {"n_no_donor": len(no_donor), "n_fallthrough": sum(v for r, v in ranks.items() if r > 0),
            "donor_rank_counts": {str(r): ranks[r] for r in sorted(ranks)},
            "carriers_unavailable": sorted(failed)}
    return donors, no_donor, diag


def vote_function_weights(q, donors, f2, kn):
    """The vote's function set with its initial probability (step 7): {fn: p0}, and
    {fn: 'vote' | 'f2' | 'vote+f2'} (which route brought it in)."""
    w, route = {}, {}
    for p, (_g, _r, fns) in donors.items():
        for fn in fns:
            w[fn] = max(w.get(fn, 0.0), q[p])
            route[fn] = "vote"
    for fn in f2:
        w[fn] = max(w.get(fn, 0.0), kn.get(fn, 0.0))
        route[fn] = "vote+f2" if route.get(fn) == "vote" else "f2"
    return w, route


def fn_digest(fns):
    """gem_flux_validation/scripts/gf_core.fn_digest: sha256 of the sorted function strings
    (one per line), first 16 hex digits. The benchmark's cons_digest."""
    h = hashlib.sha256()
    for f in sorted(fns):
        h.update(f.encode())
        h.update(b"\n")
    return h.hexdigest()[:16]


# =========================================================================== genome object
def _new_feature(asv, idx, source_feature, function):
    """One merged feature + its CDS exactly as bvbrc_to_kbase_genome.LocalGenomeConverter.
    create_synthetic_genome makes it (lines 1437-1490 at d1d167c) for a function first met on
    source_feature; feature id {asv}_{idx}."""
    feature_id = f"{asv}_{idx}"
    dna_length = len(source_feature.get("dna_sequence", ""))
    protein_seq = source_feature.get("protein_translation", "")
    protein_md5 = hashlib.md5(protein_seq.encode()).hexdigest() if protein_seq else ""
    ontology_terms = json.loads(json.dumps(source_feature.get("ontology_terms", {})))
    if "RAST" not in ontology_terms:
        ontology_terms["RAST"] = []
    if function not in ontology_terms["RAST"]:
        ontology_terms["RAST"].append(function)
    feat = {
        "id": feature_id,
        "type": source_feature.get("type", "gene"),
        "aliases": [list(a) if isinstance(a, list) else a
                    for a in (source_feature.get("aliases", []) or [])],
        "cdss": [f"{feature_id}.CDS"],
        "functions": [function],
        "dna_sequence": source_feature.get("dna_sequence", ""),
        "dna_sequence_length": dna_length,
        "location": [[f"{feature_id}.contig", 1, "+", dna_length]],
        "md5": hashlib.md5(source_feature.get("dna_sequence", "").encode()).hexdigest(),
        "ontology_terms": ontology_terms,
        "protein_md5": protein_md5,
        "protein_translation": protein_seq,
        "protein_translation_length": len(protein_seq),
        "warnings": [],
    }
    stage = source_feature.get("function_stage")       # store_feature's, RASTtk (local) only
    if stage and stage in _fs().WEAK_STEPS:
        feat["warnings"] = [_fs().WEAK_FUNCTION_WARNING]
    cds = dict(feat)
    cds["warnings"] = list(feat["warnings"])
    del cds["cdss"]
    cds["id"] = f"{feature_id}.CDS"
    cds["type"] = "CDS"
    cds["parent_gene"] = feature_id
    return feat, cds, dna_length, protein_md5


def rewrite_features(genome, asv, items, probability):
    """Replace the merged genome's features (in place) by one feature per (function,
    source_feature) in `items` (order = feature ids {asv}_1..N), with feature and CDS
    'probability' = probability[function]; contig_ids/contig_lengths/num_contigs/dna_size,
    cdss, feature_counts and md5 are rebuilt as the merge builds them. Every other key (the
    reps' taxonomy, scientific_name, source_id, gc_content, warnings ...) is kept."""
    genome["features"], genome["cdss"] = [], []
    genome["contig_ids"], genome["contig_lengths"] = [], []
    genome["num_contigs"], genome["dna_size"] = 0, 0
    md5s = []
    for i, (fn, src) in enumerate(items, 1):
        feat, cds, dl, pmd5 = _new_feature(asv, i, src, fn)
        genome["contig_ids"].append(f"{feat['id']}.contig")
        genome["contig_lengths"].append(dl)
        genome["num_contigs"] += 1
        genome["dna_size"] += dl
        if pmd5:
            md5s.append(pmd5)
        feat["probability"] = probability[fn]
        cds["probability"] = probability[fn]
        genome["features"].append(feat)
        genome["cdss"].append(cds)
    genome["feature_counts"] = {
        "CDS": len(genome["cdss"]), "gene": len(genome["features"]),
        "protein_encoding_gene": len(genome["features"]),
        "non_coding_features": len(genome.get("non_coding_features", [])),
    }
    md5s.sort()
    genome["md5"] = hashlib.md5(";".join(md5s).encode()).hexdigest()
    return genome


def first_occurrences(dicts):
    """{function: first source feature carrying it} over genome dicts in order (the merge's
    first-occurrence rule), and the functions in first-occurrence order."""
    first, order = {}, []
    for gd in dicts:
        for ft in gd.get("features", []):
            if not ft.get("functions"):
                continue
            for fn in ft["functions"]:
                if fn not in first:
                    first[fn] = ft
                    order.append(fn)
    return first, order


def vote_items(rep_dicts, donor_dicts, donors, weights):
    """[(function, source feature)] of the vote genome: the reps' functions that are in the vote
    (in merge order, first occurrence among the reps), then the donor-only functions (families
    in sorted order, functions sorted within a family; source = the donor's first feature of
    that family carrying the function)."""
    first, order = first_occurrences(rep_dicts)
    items = [(fn, first[fn]) for fn in order if fn in weights]
    have = {fn for fn, _ in items}
    for p in sorted(donors):
        g, _rank, fns = donors[p]
        gd = donor_dicts[g]
        for fn in fns:
            if fn in have:
                continue
            src = next(ft for ft in gd.get("features", [])
                       if ft.get("pgfam_id") == p and fn in (ft.get("functions") or []))
            items.append((fn, src))
            have.add(fn)
    missing = set(weights) - have
    if missing:   # cannot happen: every weight comes from a rep (F2) or a donor feature
        raise RuntimeError(f"{len(missing)} vote functions without a source feature")
    return items


# =========================================================================== donor dicts
def atomic_cache_loader(cache_dir, builder, fetch, load_source_genome, fetch_source_genome,
                        log=None):
    """load(gid) -> the BV-BRC PATRIC-only source genome dict of a carrier, or None: read from
    cache_dir/{gid}.json when present (load_source_genome: the PATRIC filter on read); else,
    when fetch, built with fetch_source_genome and cached atomically ({gid}.json.tmp.<pid>.
    <thread>, then os.replace, as deployment_d100/build_d100.py does), so two workers fetching
    the same carrier never leave a partial file. A cached file that cannot be read (e.g. a
    truncated file left by a non-atomic writer) is logged and, when fetch, fetched again and
    replaced atomically, so the walk does not fall past a carrier because of a damaged cache
    file. A failed fetch gives None (the walk moves to the next carrier); its temp file is
    removed."""
    def fetch_atomic(gid, path):
        g = fetch_source_genome(str(gid), builder)
        os.makedirs(cache_dir, exist_ok=True)
        tmp = f"{path}.tmp.{os.getpid()}.{threading.get_ident()}"
        try:
            with open(tmp, "w") as f:
                json.dump(g, f)
            os.replace(tmp, path)
        finally:
            if os.path.exists(tmp):
                try:
                    os.remove(tmp)
                except OSError:
                    pass
        return g

    def load(gid):
        path = os.path.join(cache_dir, f"{gid}.json")
        try:
            if os.path.exists(path):
                try:
                    return load_source_genome(path)
                except Exception as exc:  # noqa: BLE001
                    if log:
                        log(f"[vote] carrier {gid}: cached {path} unreadable "
                            f"({type(exc).__name__}: {str(exc)[:120]})"
                            + ("; fetching it again" if fetch else "; skipped (no fetch)"))
                    if not fetch:
                        return None
                    return fetch_atomic(gid, path)
            if not fetch:
                return None
            return fetch_atomic(gid, path)
        except Exception as exc:  # noqa: BLE001
            if log:
                log(f"[vote] carrier {gid} unavailable: {type(exc).__name__}: {str(exc)[:120]}")
            return None
    return load


# =========================================================================== one ASV
class NoUsableNeighbour(Exception):
    """D6: an answered ASV whose neighbours are all absent from the PGFam store or empty (for a
    function-string key: without a record in the function store, or with no value for the key)."""


def vote_content(rec, rep_dicts, sets, load, fetched=None):
    """The vote for one answered ASV, up to the function set (no genome object, no pricing).

    rec: the selection-audit record; rep_dicts: the BUILT reps' dicts (build order); sets: the
    PGFam store; load: gid -> genome dict or None (donor walk-down).
    Returns {'weights': {fn: p0}, 'route': {fn: route}, 'donors': {p: (gid, rank, fns)},
    'donor_dicts': {gid: dict}, 'diag': {...}}. Raises NoUsableNeighbour (D6)."""
    info = {}
    nb = vote_neighbours(rec, info=info)
    kept, kd = keep_filter(nb, sets, fetched)
    if not kept:
        raise NoUsableNeighbour(
            f"no usable neighbour ({kd['n_raw']} neighbours, {kd['n_missing']} absent from the "
            f"PGFam store, {kd['n_empty']} with an empty PGFam set)")
    q, voted = vote(kept, sets)
    cs = carriers(kept, sets, voted)
    cache = {}

    def load_once(g):
        if g not in cache:
            cache[g] = load(g)
        return cache[g]
    donors, no_donor, dd = choose_donors(cs, load_once)
    n = len(rep_dicts)
    prev = Counter()
    for gd in rep_dicts:
        prev.update({fn for ft in gd.get("features", []) for fn in (ft.get("functions") or [])})
    kn = {fn: c / n for fn, c in prev.items()} if n else {}
    f2 = f2_functions(rep_dicts)
    weights, route = vote_function_weights(q, donors, f2, kn)
    donor_ids = list(dict.fromkeys(g for p in sorted(donors) for g in [donors[p][0]]))
    diag = {"rule_id": None, "neighbour_build": info, **kd,
            "neighbours": [[g, w] for g, w in kept],
            "n_families_seen": len(q), "n_voted_families": len(voted),
            "voted_families": {p: q[p] for p in voted},
            "donors": {p: [g, r] for p, (g, r, _f) in sorted(donors.items())},
            "no_donor_families": no_donor, **dd,
            "donor_genomes": donor_ids,
            "f2_functions": sorted(f2), "n_f2": len(f2),
            "n_functions": len(weights),
            "n_functions_by_route": dict(Counter(route.values()))}
    return {"weights": weights, "route": route, "donors": donors,
            "donor_dicts": {g: cache[g] for g in donor_ids}, "diag": diag}


# =========================================================================== function-string keys
def value_keys(fn, key):
    """The key values one whole function string contributes: ['string'] -> the string itself;
    ['role'] -> the role keys of its single functions, in order (function_strings.roles:
    split_role, normalize_role; EC digits stay in the key, so 'X (EC 1.2.3.4)' and 'X' are two
    values)."""
    if check_key(key) == "string":
        return [fn]
    if key == "pgfam":
        raise ValueError("a PGFam id is not derived from a function string")
    return [r.key for r in _fs().roles(fn)]


def rep_first_occurrences(rep_dicts, key):
    """{key value: the first source feature carrying it} over the built reps in order, and the
    values in first-occurrence order -- the merge's first-occurrence rule, read through `key`.
    For 'string' this is first_occurrences() itself."""
    if check_key(key) == "string":
        return first_occurrences(rep_dicts)
    first, order = {}, []
    for gd in rep_dicts:
        for ft in gd.get("features", []):
            for fn in ft.get("functions") or ():
                for v in value_keys(fn, key):
                    if v not in first:
                        first[v] = ft
                        order.append(v)
    return first, order


def relative_sources(values, kept, sets):
    """{value: gid} -- the highest-weight kept relative carrying each value (weight order, list
    order breaking ties, as carriers() orders them). A value carried by no kept relative cannot
    have been voted, so it raises instead of being dropped."""
    order = sorted(range(len(kept)), key=lambda j: -kept[j][1])
    left, out = set(values), {}
    for j in order:
        if not left:
            break
        g = kept[j][0]
        have = _get(sets, g) or ()
        for v in [v for v in left if v in have]:
            out[v] = g
            left.discard(v)
    if left:
        raise RuntimeError(f"{len(left)} voted values are carried by no kept relative, "
                           f"e.g. {sorted(left)[:3]}")
    return out


# The gene-id alias store_feature writes per record source; each reads back as its source
# (genome_source.GENE_ID_ALIASES). A SEED gene keeps 'feature_id', so SEED builds stay the same.
STORE_FEATURE_ALIAS = {"bvbrc": "PATRIC_id", "seed": "feature_id", "rasttk_local": "RASTtk_local_id"}


def store_feature(sf):
    """A source feature in the fast builder's shape (fast_build_genome) from a FunctionStore
    SourceFeature, so _new_feature builds the same fields from a relative that no genome dict was
    loaded for. The aliases are fv1's row: the feature id (PATRIC_id for a BV-BRC record,
    feature_id for a SEED one, RASTtk_local_id for a RASTtk (local) one) then FIGFAM / PGFAM /
    PLFAM when the row has them, the order fast_build_genome writes. No sequences, as in every
    fast build. A RASTtk (local) feature also carries its naming step ('function_stage'), from
    which _new_feature warns about a kmer_v1 name."""
    try:
        src = STORE_FEATURE_ALIAS[sf.origin]
    except KeyError:
        raise ValueError(f"source feature of {sf.genome_id}: unknown record source {sf.origin!r}") from None
    aliases = [[src, sf.feature_id]]
    for value, tag in ((sf.figfam, "FIGFAM"), (sf.pgfam, "PGFAM"), (sf.plfam, "PLFAM")):
        if value:
            aliases.append([tag, value])
    out = {"type": "CDS", "functions": [sf.function], "aliases": aliases,
           "pgfam_id": sf.pgfam, "gene": sf.gene,
           "dna_sequence": "", "protein_translation": ""}
    if getattr(sf, "step", None) is not None:
        out["function_stage"] = sf.step
    return out


def rasttk_rep_dict(genome, store, steps=None):
    """A built rep's genome dict as its RASTtk (local) record names it: the header (id,
    scientific_name, taxonomy, gc_content ...) of the BV-BRC dict as loaded, and one feature per
    gene whose name votes (function_strings.rasttk_local_named: the record's vote steps), in
    store_feature's shape -- the RASTtk (local) gene id under RASTtk_local_id, its naming step,
    no PGFam (that record has none) and no sequence, as in every fast build. A gene RASTtk left
    blank gets no feature, as fast_build_genome drops a CDS without a product.

    The features come strongest step first, in gene order within a step (kmer_v2's genes, then
    kmer_v1's): the vote's first occurrences and the union merge take a function's FIRST feature,
    so a function (or, keyed on roles, a function inside any string) that kmer_v2 names anywhere
    in the genome comes from kmer_v2's first gene of it -- the gene the record's fn map gives
    (fid: the first gene of the strongest step) and FunctionStore.source gives when the same
    genome is a relative -- and only a function named by kmer_v1 alone comes from a kmer_v1 gene
    and carries the kmer_v1 warning.

    The record is read as the store indexed it (FunctionStore.record(verify=True): a record
    replaced on disk during the run stops the ASV), and `steps`, when given, must be the steps its
    names vote (the build's --content-rasttk-steps, checked once in the preflight).

    So a rep whose record the build reads as RASTtk (local) is that record everywhere in the
    build: the vote's first occurrences, the union merge, the prevalence tags and the provenance
    read the same names the vote counted. BV-BRC's own names of these genes are not used
    (n_bvbrc_named_not_used counts them). Returns a new dict; the genome cache is not touched,
    and the caller digests the dict as loaded."""
    F = _fs()
    gid = str(genome.get("id") or "")
    p = store.provenance(gid)
    if p["source"] != "rasttk_local":
        raise ValueError(f"{gid}: its record is {p['source']!r}, not RASTtk (local)")
    rec = store.record(gid, verify=True)
    if steps is not None and tuple(rec.get("vote_steps") or ()) != tuple(steps):
        raise ValueError(f"{gid}: its RASTtk (local) record votes {rec.get('vote_steps')}, the build "
                         f"reads {list(steps)}")
    feats = []
    for fid, fn, step in sorted(F.rasttk_local_named(rec),
                                key=lambda t: (F.RASTTK_STEPS.index(t[2]), F._natural(t[0]))):
        feats.append({"type": "CDS", "functions": [fn],
                      "aliases": [[STORE_FEATURE_ALIAS["rasttk_local"], fid]],
                      "pgfam_id": None, "gene": None, "dna_sequence": "",
                      "protein_translation": "", "function_stage": step})
    if not feats:
        raise ValueError(f"{gid}: its RASTtk (local) record names no gene that votes")
    out = {k: v for k, v in genome.items() if k not in ("features", "cdss", "non_coding_features",
                                                        "mrnas")}
    out["features"] = feats
    return out


def mark_weak_rasttk(genome, rep_dicts):
    """Add the kmer_v1 warning (function_strings.WEAK_FUNCTION_WARNING) to every feature and CDS
    of a MERGED genome that carries the RASTtk (local) gene id of a kmer_v1-named gene of the
    re-annotated reps (`rep_dicts`, rasttk_rep_dict's): the union merge copies a source feature's
    aliases but not its naming step, so the union genome of such reps would otherwise lose the
    warning the vote genome carries. In place; returns the number of features marked."""
    F = _fs()
    alias = STORE_FEATURE_ALIAS["rasttk_local"]
    weak = {a[1] for d in rep_dicts for ft in d.get("features") or ()
            if ft.get("function_stage") in F.WEAK_STEPS
            for a in ft.get("aliases") or () if a and a[0] == alias}
    n = 0
    for coll in ("features", "cdss"):
        for ft in genome.get(coll) or ():
            if any(a and a[0] == alias and a[1] in weak for a in ft.get("aliases") or ()):
                w = ft.setdefault("warnings", [])
                if F.WEAK_FUNCTION_WARNING not in w:
                    w.append(F.WEAK_FUNCTION_WARNING)
                n += coll == "features"
    return n


def vote_strings(rec, rep_dicts, sets, store, key, fetched=None, sources=SOURCES_DEFAULT,
                 near_empty=NEAR_EMPTY_DEFAULT, rep_ids=None):
    """The string/role vote for one answered ASV, up to its features (no genome object, no
    pricing). Same stage 0, neighbours, weights and threshold as the PGFam vote; a relative is
    kept when `sets` (a function_strings KeyView) has a non-empty value set for it; no donor walk
    and no F2 (module docstring, CONTENT KEY).

    rec: the selection-audit record; rep_dicts: the BUILT reps' dicts (build order); sets: the
    store's view of `key`; store: the FunctionStore itself (spelling and source features); key:
    'string' or 'role'; fetched: ids whose record came from BV-BRC for this run; sources: the
    annotation sources accepted among the relatives (SOURCES_DEFAULT = BV-BRC only, the shipped
    set: a relative whose record is a SEED one is then dropped and counted, never used quietly).
    near_empty: 'drop' leaves a relative whose record is near-empty out of the vote,
    dropped and counted (module docstring, NEAR-EMPTY RECORDS); 'keep' (the default) counts it as
    any other relative. A built REP that is near-empty is only counted, never dropped.
    Returns {'weights': {function text: q}, 'route': {text: 'vote'}, 'items': [(text, source
    feature)] in genome order, 'values': {text: key value}, 'relatives': {text: gid} for the
    texts a relative sourced, 'diag': {...}}. Raises NoUsableNeighbour (D6), or
    function_strings.MissingGenome / KeyNotCarried for a BUILT REP the store cannot answer for
    (store.require: never a genome built out of relatives alone)."""
    if check_key(key) == "pgfam":
        raise ValueError("vote_strings is for the function-string keys; the PGFam vote is "
                         "vote_content()")
    allow = check_sources(sources)
    nempty = check_near_empty(near_empty, key=key)
    F = _fs()
    # The genomes this content is MADE OF must be answerable: a built rep with no record, or with
    # a record carrying no value of this key, would leave the genome built from relatives alone
    # (or from nothing), which no stamp distinguishes from a rep that honestly has these genes.
    # A relative is a different matter: keep_filter drops one without a record and counts it.
    # the caller's own list of what it built wins (ContentContext.apply passes built_ids): a rep
    # dict without an 'id' would otherwise leave the exempt set here while staying in the
    # pricing's, and the two would stop exempting the same genomes
    rep_ids = ([str(g) for g in rep_ids] if rep_ids is not None
               else [d["id"] for d in rep_dicts or () if (d or {}).get("id")])
    store.require(rep_ids, key, what="built rep", sources=allow)
    near_empty_reps = ([] if nempty == NEAR_EMPTY_DEFAULT
                       else store.near_empty(rep_ids))
    info = {}
    nb = vote_neighbours(rec, info=info)
    nb, refused = split_by_source(nb, store, allow)
    # the near-empty rule runs on what the source gate let through, so a relative is counted under
    # one reason only, and before the keep filter, whose q is renormalized over what is left. The
    # BUILT REPS are exempt: the genome is made of them (split_near_empty, `exempt`).
    nb, nempty_dropped = split_near_empty(nb, store, nempty, exempt=rep_ids)
    w_all = (sum(float(w) for _g, w in nb) + sum(float(w) for _g, w, _s in refused)
             + sum(float(w) for _g, w in nempty_dropped))
    kept, kd = keep_filter(nb, sets, fetched)
    if not kept:
        # the near-empty clause only when the rule was asked for: a default build's reason text
        # is the one it had before the rule existed, byte for byte
        tail = ("" if nempty == NEAR_EMPTY_DEFAULT
                else f", {len(nempty_dropped)} with a near-empty record")
        exc = NoUsableNeighbour(
            f"no usable neighbour ({kd['n_raw'] + len(refused) + len(nempty_dropped)} neighbours, "
            f"{kd['n_missing']} without a {key} record, {kd['n_empty']} with an empty {key} set, "
            f"{len(refused)} from an annotation source this build does not accept "
            f"({', '.join(allow)}){tail})")
        # what the rule did on an ASV whose vote dies: the caller puts these in the manifest
        # entry, so counts() sees them for a not-applied ASV too
        if nempty != NEAR_EMPTY_DEFAULT:
            exc.near_empty_counts = {
                "near_empty": nempty,
                "n_refused_near_empty": len(nempty_dropped),
                "refused_near_empty": sorted({str(g) for g, _w in nempty_dropped})[:20],
                "n_near_empty_reps": len(near_empty_reps),
                "near_empty_reps": list(near_empty_reps)}
        raise exc
    q, voted = vote(kept, sets)
    # the function text of each voted value: the most frequent raw spelling among the kept
    # relatives (FunctionStore.spell; for 'string' the value itself). A voted value is carried by
    # at least half the kept weight, so every one of them is spelled or spell() raises.
    text = store.spell(voted, [g for g, _ in kept], key=key)
    first, order = rep_first_occurrences(rep_dicts, key)
    vset = set(voted)
    from_reps = [v for v in order if v in vset]
    rest = sorted(vset - set(from_reps))
    relatives = relative_sources(rest, kept, sets)
    items, values, rel_of_text = [], {}, {}
    for v in from_reps:
        items.append((text[v], first[v]))
        values[text[v]] = v
    for v in rest:
        g = relatives[v]
        items.append((text[v], store_feature(store.source(g, v, key))))
        values[text[v]] = v
        rel_of_text[text[v]] = g
    if len(values) != len(voted):
        raise RuntimeError(f"{len(voted)} voted {key} values spell as {len(values)} function "
                           f"texts (two values share a spelling)")
    weights = {t: q[v] for t, v in values.items()}
    route = {t: "vote" for t in values}
    src_of = {g: store.provenance(g)["source"] for g in set(relatives.values())}
    diag = {"rule_id": None, "content_key": key, "neighbour_build": info, **kd,
            "neighbours": [[g, w] for g, w in kept],
            # the source gate (SOURCES_DEFAULT: BV-BRC only), before the keep filter
            "content_sources": list(allow),
            "n_raw_before_source_filter": kd["n_raw"] + len(refused) + len(nempty_dropped),
            "n_refused_source": len(refused),
            "refused_source_counts": dict(Counter(s for _g, _w, s in refused)),
            "refused_source_weight_share": (sum(float(w) for _g, w, _s in refused) / w_all
                                            if w_all else 0.0),
            "refused_source_examples": [[g, s] for g, _w, s in refused[:20]],
            "n_kept_by_source": dict(Counter(store.provenance(g)["source"] for g, _w in kept)),
            # the near-empty rule (module docstring): its fields appear only when a build asks for
            # it, so every other build's entry is the one it was before the rule existed
            **({"near_empty": nempty,
                "n_refused_near_empty": len(nempty_dropped),
                "refused_near_empty_weight_share": (
                    sum(float(w) for _g, w in nempty_dropped) / w_all if w_all else 0.0),
                "refused_near_empty": sorted(str(g) for g, _w in nempty_dropped)[:20],
                # a built rep whose own record is near-empty: counted, never dropped (its genes
                # are its own, and the selector chose it)
                "n_near_empty_reps": len(near_empty_reps),
                "near_empty_reps": near_empty_reps}
               if nempty != NEAR_EMPTY_DEFAULT else {}),
            "n_values_seen": len(q), "n_voted_values": len(voted),
            "n_values_from_reps": len(from_reps), "n_values_from_relatives": len(rest),
            "source_relatives": sorted(set(relatives.values())),
            "source_relatives_by_source": dict(Counter(src_of.values())),
            "n_values_from_seed_relatives": sum(1 for t in rel_of_text
                                                if src_of.get(rel_of_text[t]) == "seed"),
            # RASTtk (local) builds only, so every other build's entries stay as they were
            **({"n_values_from_rasttk_local_relatives": sum(
                    1 for t in rel_of_text if src_of.get(rel_of_text[t]) == "rasttk_local"),
                # values whose feature is a re-annotated rep's (rasttk_rep_dict): its RASTtk id
                "n_values_from_rasttk_local_reps": sum(
                    1 for v in from_reps
                    if any(a[0] == STORE_FEATURE_ALIAS["rasttk_local"]
                           for a in first[v].get("aliases") or ())),
                "n_values_kmer_v1": sum(1 for _t, ft in items
                                        if ft.get("function_stage") in F.WEAK_STEPS)}
               if "rasttk_local" in allow else {}),
            "n_voted_hypothetical_wide": sum(1 for t in values if F.is_hypothetical(t, wide=True)),
            "n_functions": len(weights),
            "n_functions_by_route": dict(Counter(route.values()))}
    return {"weights": weights, "route": route, "items": items, "values": values,
            "relatives": rel_of_text, "diag": diag}


_SUMMARY_KEYS = ("applied", "reason", "rule_id", "content_key", "n_built", "n_raw",
                 "n_neighbours", "n_missing", "n_empty",
                 "excluded_weight_share", "fetched_weight_share", "n_voted_families",
                 "n_voted_values", "n_values_from_relatives", "n_voted_hypothetical_wide",
                 "n_refused_source", "n_kept_by_source", "source_relatives_by_source",
                 "near_empty", "n_refused_near_empty", "refused_near_empty",
                 "refused_near_empty_weight_share", "n_near_empty_reps", "near_empty_reps",
                 "n_values_from_seed_relatives", "n_values_from_rasttk_local_relatives",
                 "n_values_from_rasttk_local_reps", "n_values_kmer_v1", "rasttk_local_reps",
                 "n_no_donor", "n_fallthrough", "n_f2", "n_functions", "n_donor_genomes",
                 "pricing", "pricing_error", "e3_n1")


def summary(diag):
    """The compact per-ASV record for the manifest entry (full diagnostics: provenance)."""
    out = {k: diag[k] for k in _SUMMARY_KEYS if k in diag}
    if "donor_genomes" in diag:
        out["n_donor_genomes"] = len(diag["donor_genomes"])
    return out


def counts(entries):
    """Run-level counts over manifest entries' 'content' summaries (for _meta['content_run']).
    n_pricing_errors: vote genomes kept at their initial p because E3 raised (the vote itself
    stands; Andrew, 2026-12-17). A function-string build adds its own three counts (the PGFam
    keys stay absent there, and a PGFam build's counts are exactly the ones above)."""
    applied, reasons, nd, nf, nfa, npe = 0, Counter(), 0, 0, 0, 0
    pricing, nkeys, nrel, nhyp = Counter(), Counter(), 0, 0
    by_src, rel_src, nref, nseed = Counter(), Counter(), 0, 0
    nempty = Counter()              # the near-empty rule's counts, only when entries carry them
    rtl = Counter()                 # RASTtk (local) counts, written only when entries carry them
    for e in entries:
        c = (e or {}).get("content")
        if not c:
            continue
        if c.get("applied"):
            applied += 1
            nd += int(c.get("n_no_donor") or 0)
            nfa += int(c.get("n_fallthrough") or 0)
            nf += 1 if c.get("n_no_donor") else 0
            npe += 1 if c.get("pricing_error") else 0
            pricing.update(c.get("pricing") or {})
            nrel += int(c.get("n_values_from_relatives") or 0)
            nhyp += int(c.get("n_voted_hypothetical_wide") or 0)
            by_src.update(c.get("n_kept_by_source") or {})
            rel_src.update(c.get("source_relatives_by_source") or {})
            nref += int(c.get("n_refused_source") or 0)
            nseed += int(c.get("n_values_from_seed_relatives") or 0)
            for k in ("n_values_from_rasttk_local_relatives", "n_values_from_rasttk_local_reps",
                      "n_values_kmer_v1"):
                if k in c:
                    rtl[k] += int(c[k] or 0)
        else:
            r = str(c.get("reason"))
            reasons["error" if r.startswith("error:") else
                    ("no usable neighbour" if r.startswith("no usable neighbour") else r)] += 1
        # the near-empty rule: APPLIED OR NOT. An ASV whose vote died because the rule left it
        # without a usable relative is exactly where the rule changed the outcome most, so its
        # refusals belong in the run total too (vote_strings puts them on NoUsableNeighbour).
        if "n_refused_near_empty" in c:
            nempty["n_relatives_refused_near_empty"] += int(c["n_refused_near_empty"] or 0)
            nempty["n_asvs_with_a_refused_near_empty_relative"] += \
                1 if c["n_refused_near_empty"] else 0
            nempty["n_near_empty_reps"] += int(c.get("n_near_empty_reps") or 0)
            nempty["n_asvs_with_a_near_empty_rep"] += 1 if c.get("n_near_empty_reps") else 0
            if not c.get("applied"):
                nempty["n_asvs_not_voted_with_a_refused_near_empty_relative"] += \
                    1 if c["n_refused_near_empty"] else 0
        if "rasttk_local_reps" in c:        # applied or not: the union genome reads them too
            rtl["n_rasttk_local_reps"] += len(c["rasttk_local_reps"])
        if c.get("content_key"):
            nkeys[c["content_key"]] += 1
    out = {"n_applied": applied, "not_applied_by_reason": dict(reasons),
           "n_no_donor_families": nd, "n_asvs_with_no_donor_family": nf,
           "n_donor_fallthroughs": nfa, "n_pricing_errors": npe,
           "pricing_feature_counts": dict(pricing)}
    if nkeys:
        out.update({"content_keys": dict(nkeys), "n_values_sourced_from_relatives": nrel,
                    "n_voted_hypothetical_wide": nhyp,
                    # the annotation sources the run's relatives actually came from, and what the
                    # source gate refused (both per (ASV, relative), not per genome)
                    "kept_relatives_by_source": dict(by_src),
                    "source_relatives_by_source": dict(rel_src),
                    "n_relatives_refused_by_source": nref,
                    "n_values_sourced_from_seed_relatives": nseed})
        if nempty:
            out.update(dict(nempty))
        if rtl:
            out.update({"n_values_sourced_from_rasttk_local_relatives":
                        rtl["n_values_from_rasttk_local_relatives"],
                        "n_values_sourced_from_rasttk_local_reps":
                        rtl["n_values_from_rasttk_local_reps"],
                        "n_values_kmer_v1": rtl["n_values_kmer_v1"],
                        # built reps read as their RASTtk (local) record (rasttk_rep_dict), per
                        # (ASV, rep)
                        "n_rasttk_local_reps": rtl["n_rasttk_local_reps"]})
    return out
