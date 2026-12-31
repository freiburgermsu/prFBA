#!/usr/bin/env python
"""
genome_source.py -- may PrGR use this genome, and under whose rules?

Every reference genome PrGR has used so far is a BV-BRC genome: its id is '<taxon>.<assembly>',
its features carry a PATRIC id 'fig|<genome id>.peg.N', and its gene content is a set of BV-BRC
PGFam ids. A genome annotated by the SEED server (function_strings' 'fv1-seed' record) has none
of those: its id is ours, its gene ids are ours, and its gene content is a set of function
strings or single functions (roles). The live code's gates read the BV-BRC shape directly, so a
SEED genome is refused by them -- usually with a message about BV-BRC ids, which is right for
today's builds and wrong for a function-string build.

A third source re-annotates BV-BRC genomes: 'rasttk_local' (function_strings' 'fv1-rasttk-local'
record), BV-BRC's own PATRIC CDS proteins named again by RASTtk's k-mer stages in a local,
offline container. Its genome id is the BV-BRC one, its genes are BV-BRC's own CDS, and its
gene ids follow the SEED convention ('<genome id>.peg.N', the patric_id without 'fig|'), under
their own alias name, so a gene named by it never passes for one named by BV-BRC.

This module is the one place that answers the question for every source, so that the callers do
not each grow their own test:

  SOURCES = ("bvbrc", "seed", "rasttk_local")
  is_bvbrc_id(gid)                    '<digits>.<digits>' (mag_pipeline.refs.NUMERIC_GID's rule)
  check_id(gid, source)               the id is usable as a record / file name for that source
  alias_key(source)                   'PATRIC_id' for BV-BRC, 'SEED_id' for SEED,
                                      'RASTtk_local_id' for RASTtk (local)
  feature_prefix(gid, source)         'fig|<gid>.' for BV-BRC, '<gid>.' for SEED and RASTtk (local)
  is_own_feature_id(fid, gid, source) the feature is that genome's own
  gene_owner(fid, source)             the genome a gene id belongs to, or None
  gene_ids(feature)                   [(source, gene id)] of a built feature's gene-id aliases
  source_of(gid, store=..., record=...)   which source a genome's annotation record comes from
  classify(gid, allow=..., ...)       -> Acceptance(genome_id, source, ok, reason)
  require(gid, allow=..., ...)        -> source, or raises GenomeSourceRefused
  annotation_stamp(sources)           the manifest _meta['annotation'] text for a mixed build
  sources_of_stamp(stamp)             the sources such a text names, or None for any other text
  GATES, gates(source=...)            the live BV-BRC-only gates, with file and line, the
                                      manifest-stamp writers included

The SEED feature-id convention is this module's choice and nothing else's: '<genome id>.peg.N'
(and '<genome id>.rna.N'), i.e. a PATRIC id without the 'fig|'. function_strings.seed_record
refuses an id that starts with 'fig|', so a SEED gene can never pass for BV-BRC's. That also
holds for a genome BV-BRC has and the SEED server annotated again (seed_annotate.check_record_id
allows it), and for every RASTtk (local) record: all of them file a numeric genome id, and a
'fig|' id always names a gene with BV-BRC's own function. Which non-BV-BRC annotation a gene id
belongs to is said by its ALIAS NAME (GENE_ID_ALIASES), never by its shape: a SEED gene and a
RASTtk (local) gene of the same BV-BRC genome can have the same '<gid>.peg.N'.
The id's shape alone never shows a RASTtk (local) genome: its id is BV-BRC's (classify).

GATES lists the places that admitted BV-BRC genomes only in prFBA b7cdabc and what each needs
to accept a source='seed' record. One of them reads this module: upload_kbase_genomes.py, whose
two gates accept the sources a function-string build declares and refuse every other id. The
rest still refuse a SEED genome. The shipped default stays BV-BRC: allow=('bvbrc',) unless a
caller says otherwise.

Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import itertools
import json
import re
import sys
from typing import NamedTuple, Optional

SOURCES = ("bvbrc", "seed", "rasttk_local")
BVBRC_ID = re.compile(r"\d+\.\d+")              # mag_pipeline/refs.py:30 NUMERIC_GID
RECORD_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._+-]*")   # function_strings._GID (a file name)
ALIAS_KEYS = {"bvbrc": "PATRIC_id", "seed": "SEED_id", "rasttk_local": "RASTtk_local_id"}
# Feature alias name -> the source whose gene id it holds, for READING a built genome (gene_ids).
# 'feature_id' is the name consensus_vote.store_feature writes for a SEED gene; 'SEED_id' is
# alias_key's. BV-BRC's own dicts carry neither.
GENE_ID_ALIASES = {"PATRIC_id": "bvbrc", "SEED_id": "seed", "feature_id": "seed",
                   "RASTtk_local_id": "rasttk_local"}
# The record schema of each source (function_strings.SCHEMAS; a test keeps the two equal).
RECORD_SCHEMAS = {"bvbrc": "fv1", "seed": "fv1-seed", "rasttk_local": "fv1-rasttk-local"}
# Sources that annotate BV-BRC genomes (numeric ids) under the '<gid>.<type>.<n>' gene-id rule.
REANNOTATES_BVBRC = ("rasttk_local",)
FIG = "fig|"
SEED_GENE = re.compile(r"[A-Za-z_]+\.\d+")       # what follows '<genome id>.': 'peg.12', 'rna.3'


class GenomeSourceError(ValueError):
    """Base class of this module's errors."""


class GenomeSourceRefused(GenomeSourceError):
    """The genome is not from a source the caller accepts (the message names the gate)."""


class UnknownGenomeSource(GenomeSourceError):
    """Which source a genome's annotation comes from could not be decided from what was given."""


def check_source(source):
    if source not in SOURCES:
        raise GenomeSourceError(f"unknown genome source {source!r}: expected one of {SOURCES}")
    return source


def is_bvbrc_id(gid):
    """True for a BV-BRC genome id: digits, a dot, digits ('562.1234'). The live pipeline's own
    test (mag_pipeline/refs.py:30,144,205; fragsearch.py:150; refdb.py:146; novel_db.py:54;
    select_references.py:149; build_gtdb_bvbrc_map.py:178)."""
    return bool(BVBRC_ID.fullmatch(str(gid)))


def check_id(gid, source):
    """The genome id, checked for `source`; GenomeSourceError otherwise. A BV-BRC id must be
    numeric, and so must a RASTtk (local) one (a BV-BRC genome re-annotated); a SEED id must be a
    usable record / file name and must NOT be numeric, so that one of ours is never taken for a
    BV-BRC genome (and never sent to the BV-BRC API)."""
    check_source(source)
    gid = str(gid)
    if source == "bvbrc" or source in REANNOTATES_BVBRC:
        if not is_bvbrc_id(gid):
            raise GenomeSourceError(f"{gid!r} is not a BV-BRC genome id (<digits>.<digits>)")
        return gid
    if not RECORD_ID.fullmatch(gid):
        raise GenomeSourceError(f"{gid!r} cannot name a record (letters, digits and . _ + - only, "
                                f"not starting with a sign)")
    if is_bvbrc_id(gid):
        raise GenomeSourceError(f"{gid!r} has the shape of a BV-BRC genome id, so it must not name "
                                f"a SEED-annotated genome (every BV-BRC-only gate would accept it)")
    if gid.startswith(FIG):
        raise GenomeSourceError(f"{gid!r} starts with {FIG!r}, which is BV-BRC's feature prefix")
    return gid


def alias_key(source):
    """The KBase feature alias a genome object of this source carries its own gene ids under."""
    return ALIAS_KEYS[check_source(source)]


def feature_prefix(gid, source):
    """The prefix of every own feature id of a genome: 'fig|<gid>.' (BV-BRC, the prefix
    pfunc_estimator.patric_id_prefix builds) or '<gid>.' (SEED, this module's convention). A
    BV-BRC genome the SEED server annotated again keeps its numeric id (check_id refuses to NAME
    one of ours that way, which is a different question), so its SEED genes are '<gid>.peg.N'."""
    if check_source(source) == "seed" and is_bvbrc_id(gid):
        return f"{gid}."
    return (FIG if source == "bvbrc" else "") + f"{check_id(gid, source)}."    # rasttk_local: '<gid>.'


def is_own_feature_id(fid, gid, source):
    """True when `fid` is a feature id of genome `gid` under that source's convention. For
    'seed' an id that starts with 'fig|' is never own, whatever follows it, and the prefix must be
    followed by '<type>.<number>' and nothing else: our ids hold dots, so 'bin.27.peg.1' is a
    gene of 'bin.27' and not of a genome called 'bin'."""
    pre = feature_prefix(gid, source)
    if not isinstance(fid, str) or not fid.startswith(pre) or len(fid) == len(pre):
        return False
    return source == "bvbrc" or bool(SEED_GENE.fullmatch(fid[len(pre):]))


def gene_owner(fid, source):
    """The genome a gene id belongs to under that source's convention: the one `gid` for which
    is_own_feature_id(fid, gid, source) holds, or None when the id has not that shape."""
    if check_source(source) == "bvbrc":
        parts = fid[len(FIG):].split(".", 2) if isinstance(fid, str) and fid.startswith(FIG) else ()
        gid = ".".join(parts[:2])
        return gid if len(parts) == 3 and parts[2] and is_bvbrc_id(gid) else None
    parts = fid.rsplit(".", 2) if isinstance(fid, str) else ()
    ok = len(parts) == 3 and RECORD_ID.fullmatch(parts[0]) and SEED_GENE.fullmatch(".".join(parts[1:]))
    if ok and source in REANNOTATES_BVBRC and not is_bvbrc_id(parts[0]):
        ok = False                       # a re-annotated BV-BRC genome has a numeric id
    return parts[0] if ok else None


def gene_ids(feature):
    """[(source, gene id)] of a built genome feature: one entry per alias that names a gene of a
    source genome (GENE_ID_ALIASES), in alias order; [] when the feature names none. The ids are
    returned as they stand, an empty one or a non-string included, for the caller to judge."""
    return [(GENE_ID_ALIASES[a[0]], a[1]) for a in (feature.get("aliases") or ())
            if isinstance(a, (list, tuple)) and len(a) >= 2 and a[0] in GENE_ID_ALIASES]


def source_of(gid, *, store=None, record=None):
    """Which source a genome's annotation record comes from: 'bvbrc', 'seed' or 'rasttk_local'.

    record   a record dict: its 'source' field decides, and its 'schema' must be that source's
             (RECORD_SCHEMAS; a record without one is read as before only for 'bvbrc' / 'seed').
    store    a function_strings.FunctionStore: its provenance decides (MissingGenome propagates:
             a genome with no record has no source).
    With neither, UnknownGenomeSource -- the id's shape says what a genome is NOT (a numeric id
    cannot be ours), never what its annotation is: a BV-BRC genome may also be annotated again
    by the SEED server, and only the record says which annotation is in hand."""
    gid = str(gid)
    if record is not None:
        src, schema = record.get("source"), record.get("schema")
        if src == "seed":
            got = "seed"
        elif src == "fetched" or (isinstance(src, str) and src.startswith("converted:")):
            got = "bvbrc"
        elif src == "rasttk_local":
            got = "rasttk_local"
        else:
            raise UnknownGenomeSource(f"record of {gid}: source {src!r} is not one of {SOURCES}")
        if (schema is not None or got in REANNOTATES_BVBRC) and schema != RECORD_SCHEMAS[got]:
            raise UnknownGenomeSource(f"record of {gid}: source {src!r} with schema {schema!r}")
        return got
    if store is not None:
        return check_source(store.provenance(gid)["source"])
    raise UnknownGenomeSource(f"{gid}: pass the record or a FunctionStore to say where its "
                              f"annotation comes from")


class Acceptance(NamedTuple):
    """The answer about one genome. `ok` False: `reason` says why, naming the live gate."""
    genome_id: str
    source: Optional[str]
    ok: bool
    reason: Optional[str]

    def __bool__(self):
        return self.ok


def classify(gid, *, allow=("bvbrc",), store=None, record=None):
    """Acceptance for one genome id: its source (when it can be decided) and whether a caller
    that accepts the sources in `allow` may use it.

    With no store and no record, only the id's shape is read: a numeric id is BV-BRC's and is
    accepted when 'bvbrc' is allowed; any other id cannot be a BV-BRC genome, so it is accepted
    only when 'seed' is allowed, and its source is then reported as None (unconfirmed) rather
    than guessed. The shape never shows a RASTtk (local) genome (its id is BV-BRC's): a caller
    that must know whose annotation it has passes `record` or `store`, which read the source
    from the annotation itself."""
    allow = tuple(allow)
    for a in allow:
        check_source(a)
    gid = str(gid)
    src = None
    if record is not None or store is not None:
        try:
            src = source_of(gid, store=store, record=record)
        except GenomeSourceError as exc:
            return Acceptance(gid, None, False, str(exc))
    if src is None:
        src = "bvbrc" if is_bvbrc_id(gid) else None
    if src is not None and src not in allow:
        return Acceptance(gid, src, False,
                          f"{gid} is a {src} genome and this caller accepts {allow}")
    if src is None:
        if "seed" not in allow:
            return Acceptance(gid, None, False,
                              f"{gid} is not a BV-BRC genome id and this caller accepts {allow}: "
                              f"the live BV-BRC-only gates ({len(gates('bvbrc'))} places, "
                              f"genome_source.GATES) would refuse it")
        try:
            check_id(gid, "seed")
        except GenomeSourceError as exc:
            return Acceptance(gid, None, False, str(exc))
    return Acceptance(gid, src, True, None)


def require(gid, *, allow=("bvbrc",), store=None, record=None):
    """classify(), raising GenomeSourceRefused instead of returning a refusal. Returns the
    source ('bvbrc', 'seed', or None when only the id's shape was read)."""
    a = classify(gid, allow=allow, store=store, record=record)
    if not a.ok:
        raise GenomeSourceRefused(a.reason)
    return a.source


ANNOTATION_STAMPS = {
    # pfunc_estimator.ANNOTATION_STAMP, verbatim: the stamp every shipped build carries
    "bvbrc": "BV-BRC PATRIC only (eq(annotation,PATRIC); cached dicts filtered on read)",
    "seed": ("SEED server (tutorial.theseed.org GenomeAnnotation.run_pipeline, protein route with "
             "the real organism name)"),
    "rasttk_local": ("RASTtk (local offline container, k-mer stages kmer_v2 and kmer_v1 only, no "
                     "PGFams) on BV-BRC's own PATRIC CDS proteins; not BV-BRC's annotation"),
}


def annotation_stamp(sources):
    """The manifest _meta['annotation'] text for a build whose source genomes come from
    `sources`. One source gives that source's stamp, so a BV-BRC-only build keeps the exact
    string pfunc_estimator.is_bvbrc_only_build (pfunc_estimator.py:1524) tests for; a mixed
    build gets a new stamp, which that test then refuses, as it should until the gates below
    have learned about SEED records."""
    got = sorted({check_source(s) for s in sources})
    if not got:
        raise GenomeSourceError("a build has at least one source")
    if len(got) == 1:
        return ANNOTATION_STAMPS[got[0]]
    return " + ".join(ANNOTATION_STAMPS[s] for s in got)


def sources_of_stamp(stamp):
    """annotation_stamp read backwards: the sorted tuple of sources whose stamp `stamp` is, or
    None for any other text (no stamp, or one this module did not write) -- never a guess."""
    for n in range(1, len(SOURCES) + 1):
        for got in itertools.combinations(sorted(SOURCES), n):
            if stamp == annotation_stamp(got):
                return got
    return None


class Gate(NamedTuple):
    """One place in the live code that only BV-BRC genomes pass. `needs` says what it would
    have to do to accept a source='seed' record."""
    file: str
    line: int
    symbol: str
    source: str              # the source it admits today
    checks: str
    needs: str


# The gates, read in prFBA b7cdabc (2026-12-22). `line` is the line of the symbol's definition
# or of the test itself, in the tree that holds this file: renumbered 2026-12-30 on the landing
# branch, where 25 of the 42 no longer pointed into their symbol (lines had moved) and 5 more
# pointed at a docstring or an unrelated line inside it. tests/test_seed_annotate.py checks
# every one against this file's own checkout, so a gate that moves fails there. Nothing here is
# edited by this module or by seed_annotate.
GATES = (
    Gate("mag_pipeline/refs.py", 30, "NUMERIC_GID", "bvbrc",
         "the regex every reference id in the MAG route must match",
         "a source-aware id test (genome_source.classify) wherever it gates a genome rather than "
         "a BV-BRC API call"),
    Gate("mag_pipeline/refs.py", 144, "ensure_genome", "bvbrc",
         "raises 'not a BV-BRC genome id' before placing a genome in the pipeline cache",
         "accept a SEED genome by reading its record / genome dict from the function store "
         "instead of fetching it from BV-BRC"),
    Gate("mag_pipeline/refs.py", 205, "ensure_ref_contig", "bvbrc",
         "raises 'not a BV-BRC genome id' before fetching reference DNA",
         "take the contigs of a non-BV-BRC reference from the clearinghouse FASTA instead of "
         "BV-BRC genome_sequence"),
    Gate("mag_pipeline/refs.py", 50, "translate_record", "bvbrc",
         "a skani hit survives only if the GTDB accession maps to a numeric BV-BRC id",
         "keep a hit whose accession has a function record (a SEED-annotated clearinghouse "
         "genome) and carry the accession as the reference id"),
    Gate("mag_pipeline/fragments.py", 1050, "genome_key", "bvbrc",
         "raises 'not BV-BRC genome ids' when a fragment genome key is built",
         "accept the SEED id shape (genome_source.check_id)"),
    Gate("mag_pipeline/fragsearch.py", 158, "taxon_of", "bvbrc",
         "the taxon id of a reference is the integer before the dot of its BV-BRC id",
         "take the taxon from the reference's lineage record when its id is not numeric"),
    Gate("mag_pipeline/refdb.py", 252, "_scan", "bvbrc",
         "REFDB skips a FASTA whose file stem is not a numeric BV-BRC id",
         "index clearinghouse FASTAs under their accession, with the source recorded"),
    Gate("mag_pipeline/refdb.py", 1129, "lineage", "bvbrc",
         "a reference's taxon id comes from its numeric id",
         "as fragsearch.taxon_of"),
    Gate("mag_pipeline/novel_db.py", 242, "classify_hits", "bvbrc",
         "a hit resolves to a reference only through the GTDB->BV-BRC map or a numeric id",
         "resolve a hit to a SEED-annotated genome of the novel database"),
    Gate("build_synthetic_genomes.py", 241, "is_bvbrc_feature", "bvbrc",
         "a feature counts only with a ['PATRIC_id', 'fig|<gid>.*'] alias",
         "accept ['SEED_id', '<gid>.*'] for a genome whose record source is 'seed' "
         "(genome_source.is_own_feature_id)"),
    Gate("build_synthetic_genomes.py", 262, "bvbrc_only", "bvbrc",
         "every source genome dict, cached or fresh, is filtered to its own PATRIC features",
         "a source-aware own_features() that applies the same rule per source"),
    Gate("build_synthetic_genomes.py", 379, "fast_build_genome", "bvbrc",
         "builds each feature's aliases from the BV-BRC row (PATRIC_id, FIGFAM, PGFAM, PLFAM)",
         "a builder that makes the same dict from a function record's genes (SEED ids, no PGFam "
         "unless the family stage ran)"),
    Gate("pfunc_estimator.py", 1599, "patric_id_prefix", "bvbrc",
         "'fig|<genome id>.', the prefix the feature gates compare against",
         "genome_source.feature_prefix(gid, source)"),
    Gate("pfunc_estimator.py", 1594, "is_bvbrc_only_build", "bvbrc",
         "a build is usable only when its manifest carries the PATRIC-only stamp",
         "accept the mixed stamp (genome_source.annotation_stamp) once the gates below do"),
    # The stamp is the gate that protects re-weighting and upload, and in b7cdabc EVERY builder
    # wrote it unconditionally: a build whose source genomes were SEED-annotated would have
    # carried 'BV-BRC PATRIC only' and passed. These are the six writers. The two ASV builders
    # now stamp the sources their vote accepted. The three MAG steps and the re-weighter still
    # write the constant, and it is true of them (checked 2026-12-23): the MAG steps hand
    # build_for_asv no gene-content argument, so their genomes are unions of load_source_genome
    # dicts, and the re-weighter refuses a source build without the same stamp.
    # tests/test_upload_strings.py fails when either stops holding.
    Gate("build_synthetic_genomes.py", 3364, "main", "bvbrc",
         "writes _meta['annotation'] = ANNOTATION_STAMP (BV-BRC PATRIC only) on every build",
         "done after b7cdabc: ContentContext.annotation_stamp"),
    Gate("build_synthetic_genomes_parallel.py", 440, "main", "bvbrc",
         "writes the same BV-BRC-only stamp on a parallel build",
         "done after b7cdabc: ContentContext.annotation_stamp"),
    Gate("mag_pipeline/synth.py", 390, "run_step1", "bvbrc",
         "step 1's manifest carries the BV-BRC-only stamp",
         "true while its genomes are unions of BV-BRC dicts; stamp the sources the build really "
         "used as soon as they can be anything else"),
    Gate("mag_pipeline/fragments.py", 1928, "write_manifest", "bvbrc",
         "step 7's manifest carries the BV-BRC-only stamp",
         "true while its genomes are unions of BV-BRC dicts; stamp the sources the build really "
         "used as soon as they can be anything else"),
    Gate("mag_pipeline/cluster.py", 2238, "build_cluster_genomes", "bvbrc",
         "step 9's manifest carries the BV-BRC-only stamp",
         "true while its genomes are unions of BV-BRC dicts; stamp the sources the build really "
         "used as soon as they can be anything else"),
    Gate("reweight_build_e3.py", 689, "main", "bvbrc",
         "the re-weighted build is stamped BV-BRC-only again, whatever it was built from",
         "carry the source build's stamp through instead of rewriting it"),
    Gate("pfunc_estimator.py", 1610, "functions_description", "bvbrc",
         "the provenance text a build's features get names BV-BRC's PATRIC annotation",
         "name the annotation of each source (upload_kbase_genomes, write_mapping_provenance "
         "print this text)"),
    Gate("pfunc_estimator.py", 948, "PGFamStore", "bvbrc",
         "E3's gene-content store is a set of PGFam ids per genome, fetched from BV-BRC",
         "the role-keyed counterpart (function_strings.FunctionStore.view('role'), which has "
         "PGFamStore's reading interface)"),
    Gate("pfunc_estimator.py", 419, "build_clade_catalogue", "bvbrc",
         "the clade catalogue (E3's family prior) counts PGFams per clade from the PGFam cache",
         "a role-keyed catalogue built from the function store"),
    Gate("pfunc_estimator.py", 1213, "resolve_feature_pgfams", "bvbrc",
         "a built feature is priced only when its PGFam resolves from the source genomes",
         "resolve a feature's role keys from its function string, which needs no family"),
    Gate("pfunc_estimator.py", 1089, "e3_probabilities", "bvbrc",
         "E3 prices PGFam ids",
         "the same estimator over role keys"),
    Gate("consensus_vote.py", 548, "keep_filter", "bvbrc",
         "a neighbour with no PGFam set is dropped from the vote",
         "keep a neighbour that has function strings (the role-keyed vote)"),
    Gate("consensus_vote.py", 584, "vote", "bvbrc",
         "q is summed over PGFam sets",
         "q over role keys"),
    Gate("consensus_vote.py", 637, "choose_donors", "bvbrc",
         "the donor of a voted family is the first carrier whose dict has a feature with that "
         "pgfam_id",
         "the donor of a voted role is the carrier whose feature carries that role "
         "(FunctionStore.source(gid, role, 'role'))"),
    Gate("consensus_vote.py", 811, "atomic_cache_loader", "bvbrc",
         "donor dicts are BV-BRC PATRIC genome dicts, fetched from BV-BRC when absent",
         "load a SEED genome's dict from its function record instead of fetching"),
    Gate("select_references.py", 146, "_is_mag", "bvbrc",
         "a non-numeric genome id is treated as a MAG",
         "read the source instead of the id's shape"),
    Gate("select_references.py", 1351, "bvbrc_gene_provider", "bvbrc",
         "gene-set novelty and the P3 tie-break compare PGFam sets from the BV-BRC cache",
         "a role-keyed gene provider over the function store (the novelty and tie-break then "
         "compare single functions)"),
    Gate("reweight_build_e3.py", 197, "check_annotation", "bvbrc",
         "refuses to re-weight a build without the PATRIC-only stamp",
         "accept the mixed stamp"),
    Gate("upload_kbase_genomes.py", 1015, "require_bvbrc_only_build", "bvbrc",
         "refuses to upload a build without the PATRIC-only stamp",
         "done after b7cdabc (require_declared_sources): the mixed stamp passes for a "
         "function-string build whose content stamp declares the same sources"),
    Gate("upload_kbase_genomes.py", 1068, "patric_id_violations", "bvbrc",
         "every feature of an uploaded genome must carry a PATRIC id of one of its source "
         "genomes",
         "done after b7cdabc (gene_id_violations): a function-string build's features are checked "
         "with gene_ids and gene_owner against its genomes and source_relatives"),
    Gate("upload_kbase_genomes.py", 1423, "require_own_patric_ids", "bvbrc",
         "the feature gate over the whole build, before any token or network use",
         "done after b7cdabc: it returns {relative: source} per genome, read from the gene ids "
         "and compared with the manifest's counts"),
    Gate("upload_kbase_genomes.py", 766, "ws_meta", "bvbrc",
         "stamps 'function_annotation: BV-BRC PATRIC (RASTtk) only' on a stamped build",
         "done after b7cdabc (function_annotation_text): a mixed build names both annotations"),
    Gate("mag_pipeline/gene_seqs.py", 137, "patric_id", "bvbrc",
         "the gene DNA store keys a feature's DNA on its PATRIC_id alias",
         "key on the alias of the feature's own source (genome_source.alias_key)"),
    Gate("mag_pipeline/gene_seqs.py", 70, "fetch_genome", "bvbrc",
         "gene DNA comes from BV-BRC feature_sequence by md5",
         "take the DNA of a SEED-annotated genome from the contigs its genes were called on"),
    Gate("prefetch_gene_families.py", 122, "fetch_patric_cds_rows", "bvbrc",
         "the only source of gene content: BV-BRC's PATRIC CDS rows",
         "function_strings.FunctionStore, which reads both record schemas"),
    Gate("prefetch_gene_families.py", 112, "patric_cds_query", "bvbrc",
         "eq(annotation,PATRIC) on genome_feature: the query itself admits one annotation",
         "no counterpart: a SEED genome's content comes from its record, not from a query"),
    Gate("build_gtdb_bvbrc_map.py", 178, "GID_RE", "bvbrc",
         "the GTDB -> BV-BRC map (which mag_pipeline/refs.translate_record reads) keeps only "
         "numeric BV-BRC ids, at lines 580, 682 and 1126",
         "a second map from a GTDB accession to a SEED-annotated clearinghouse genome, or "
         "accessions carried through unmapped"),
    Gate("gem_flux_validation/scripts/gf_core.py", 140, "source_genome", "bvbrc",
         "the flux benchmark builds MSGenomes from BV-BRC PATRIC dicts",
         "build an MSGenome from a function record's strings (one feature per single function "
         "under the role key)"),
)


def gates(source="bvbrc"):
    """The gates that admit `source` only."""
    return tuple(g for g in GATES if g.source == check_source(source))


def main(argv=None):
    """`genome_source.py gates [--json]` prints the gate list; `genome_source.py check GID...`
    prints the acceptance of each id by shape alone."""
    argv = list(sys.argv[1:] if argv is None else argv)
    cmd = argv[0] if argv else "gates"
    if cmd == "gates":
        if "--json" in argv:
            print(json.dumps([g._asdict() for g in GATES], indent=1))
            return 0
        for g in GATES:
            print(f"{g.file}:{g.line}\t{g.symbol}\t{g.checks}\n\t\tneeds: {g.needs}")
        done = sum(g.needs.startswith("done") for g in GATES)
        print(f"{len(GATES)} places admitted BV-BRC genomes only in b7cdabc; {done} have changed since")
        return 0
    if cmd == "check":
        bad = 0
        for gid in argv[1:]:
            for allow in (("bvbrc",), ("bvbrc", "seed"), ("bvbrc", "rasttk_local")):
                a = classify(gid, allow=allow)
                print(f"{gid}\tallow={','.join(allow)}\t{'ok' if a.ok else 'refused'}\t"
                      f"source={a.source}\t{a.reason or ''}")
            bad += not classify(gid, allow=("bvbrc", "seed")).ok
        return 1 if bad else 0
    print(__doc__.strip().splitlines()[0])
    return 2


if __name__ == "__main__":
    sys.exit(main())
