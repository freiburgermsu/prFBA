#!/usr/bin/env python
"""
seed_annotate.py -- function strings for a genome BV-BRC has not annotated: a client for the
public SEED server's fast protein route (tutorial.theseed.org, GenomeAnnotation.run_pipeline).

It writes function_strings' 'fv1-seed' records, so a SEED-annotated genome takes part in the
role-keyed vote and pricing exactly like a BV-BRC one.

THE ROUTE (stages(), route A3n of the venue pilot)
  annotate_proteins_kmer_v2                     the signature k-mers
  annotate_proteins_kmer_v1   null-only         the FIGfam k-mers, on what v2 left blank
  annotate_proteins_phage     null-only
  annotate_proteins_similarity null-only        a BLAST against the GENUS protein database
  annotate_null_to_hypothetical
  annotate_families_patric                      optional (families=True): PGFam ids
On 40 BV-BRC genomes this route reproduced BV-BRC's own string for 99.38% of named genes, with
0.19% blank, in a median of 11 s, against 99.57% / 0.06% for the full workflow from contigs at
about 300 s (funcvote_rast/LOCAL_RASTTK_RESULT.md).

THE ORGANISM NAME IS PART OF THE DATA, NOT A LABEL
  The similarity stage picks its database from the FIRST TOKEN of scientific_name
  ('/opt/patric-common/data/NR/<genus>.fasta.nr'). With a placeholder name that stage searches
  nothing, silently: the same 40 genomes went from 0.19% to 2.14% blank, and 1,274 of the 1,281
  genes only the full workflow had named came back as soon as the real name was sent. So:
    * annotate() REFUSES an empty name, a placeholder, or a first token that cannot be a genus
      (PlaceholderName). There is no default name.
    * choose_name(gtdb_lineage, nearest_bvbrc_reference) is the way to get one for a MAG: it
      takes the GTDB genus when that genus is a real name, and the nearest BV-BRC reference's
      name when it is a GTDB placeholder (UBA1234, JAAXXX01, CAG-83), because RAST has no
      database for a placeholder genus -- but only when that reference is in the SAME GTDB
      genus (Andrew, 2026-12-22: a related genus's name was right for 9 of 18 checkable
      metabolic functions). Otherwise it chooses nothing and names the opt-in
      (allow_related_genus), leaving the genome to be annotated with no known genus, which
      check_quality flags 'genus_database_missing'.
    * a name whose first token is outside Latin-1 is refused too: the server encodes the name
      as Latin-1 and the call fails. transliterate=True sends transliterate_name(name) and
      records what was sent ('organism_name_note').
    * the name as sent, where it came from, and whether the genus database actually ran are kept
      in the record (organism_name, organism_name_basis / organism_name_note;
      quality.genus_database).

WHAT IT DOES WITH WHAT IT IS GIVEN
  proteins      {gene id: amino acids}. Ids are ours ('<genome id>.peg.N' by convention,
                genome_source.feature_prefix); 'fig|...' is refused by the record writer.
  contigs       [(name, DNA)] -> genes are called with pyrodigal under the genome's genetic
                code (call_genes; code 4 for Mollicutes changes the calls, so it is required,
                never guessed).
  existing      {gene id or protein sha256: function string} -- an annotation already in hand
                (for example the RAST table of GTDB proteins, which equals this route without
                kmer_v1 and without the organism name and leaves 3.3-4.4% of named genes blank,
                funcvote_rast/VAULT_SAMPLE_RESULT.md). Only the proteins it leaves blank are
                sent. existing_source names where those strings came from; it is required.
  borrow        the same-species backup of Andrew's decision (c), off unless asked for: a gene
                the SEED route could not name may take the function of a reciprocal best hit in
                a relative OF THE SAME SPECIES at >= 80% identity and >= 70% coverage (the gate
                of funcvote_rast/BORROW_RESULT.md). Reciprocity is judged over ALL the genome's
                proteins, as it was measured, not over its blank ones. A genus or family donor,
                a species that is only a placeholder ('Collinsella sp.') and the genome itself
                are refused, and every borrowed function carries its donor, identity and
                coverage in the record.

WHOLE STRINGS GO IN AND COME OUT WHOLE. Nothing here splits a function; the role key is taken
at the key (function_strings.roles), so the record keeps what the server said.

NO SILENT FALLBACK
  * a call that fails every attempt raises (SeedCallFailed); nothing is written;
  * a response that does not return every protein sent, exactly once, raises (ResponseMismatch);
  * a genome whose genes are all blank is NOT stored (EmptyAnnotation), and an all-blank
    response is not kept in calls_dir either: that is what a failed call looks like, and a rerun
    must ask again;
  * a PGFam is stored only when the family stage ran; function_strings then tells 'has none'
    from 'not computed';
  * blank shares are measured, not hidden: check_quality() flags a genome whose blank share is
    out of line with the batch or whose genus database did not run, and the flags go into the
    record and the report. It judges the SEED route's own result, before any borrowing.

WHAT LEAVES THIS MACHINE: the proteins, the organism name, the domain and the genetic code. The
genome id and the gene ids do not: a MAG's id carries its sample and project, so the request
uses 'genome' and 'p1', 'p2', ... and the answer is mapped back.

RESUMABLE. Every server response is written to calls_dir under a tag over everything that went
into the call (stages, name, domain, genetic code, the ids and the proteins). A rerun with the
same input reuses it and sends nothing; a rerun with any difference calls again.

API
  stages(families=False) ; ROUTE_A3N
  choose_name(gtdb_lineage, nearest_bvbrc_reference, allow_related_genus=False) -> ChosenName
  name_problem(name) -> None | str ; check_name(name)
  prepare_name(name, transliterate=False) -> (name to send, note or None)
  transliterate_name(name) -> (Latin-1 name, note or None)
  call_genes(contigs, genetic_code) -> [Gene]
  SeedClient(url=URL, timeout=..., retries=..., calls_dir=..., log=print)
      .run(genome_id, proteins, organism_name=..., domain=..., genetic_code=..., families=False,
           chunk=None, resume=True) -> SeedRun
  annotate(genome_id, client=..., records_dir=..., proteins=/contigs=, organism_name=...,
           domain=..., genetic_code=..., families=False, existing=..., existing_source=...,
           borrow=..., dry_run=False, overwrite=False, transliterate=False,
           name_basis=None) -> report dict
  check_quality(n_genes, n_blank, events, organism_name, batch_shares=None) -> Quality
  BorrowGate, DonorGenome, Borrowed
  borrow_backup(targets, donors, species=..., all_proteins=..., genome_id=..., gate=...)
  record_origins(record) ; borrowed_features(record)

CLI
  seed_annotate.py annotate --genome-id G (--proteins F | --proteins-json F | --contigs F)
      (--name N | --gtdb-lineage L [--nearest-reference JSON] [--allow-related-genus])
      --domain D --genetic-code N
      --records-dir D [--families] [--existing F --existing-source TAG] [--calls-dir D]
      [--chunk N] [--dry-run] [--overwrite] [--transliterate-name]
  seed_annotate.py check --records-dir D [GID ...]

At most 2 calls at once (MAX_CALLS), over every process of this module on the machine (SLOT_DIR).
Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import argparse
import contextlib
import fcntl
import gzip
import hashlib
import json
import os
import re
import sys
import threading
import time
import unicodedata
import urllib.error
import urllib.request
from typing import NamedTuple, Optional

import function_strings as F
import genome_source as GS

URL = "https://tutorial.theseed.org/services/genome_annotation"
METHOD = "GenomeAnnotation.run_pipeline"
MAX_CALLS = 2                 # SEED calls at once, at most (the pilot's etiquette)
SLOT_DIR = os.environ.get("PRGR_SEED_SLOTS") or os.path.expanduser("~/.cache/prgr_seed_slots")
TIMEOUT = 3600
RETRIES = 4
BACKOFF = 15                  # seconds; attempt k waits BACKOFF * k
NULL_ONLY = {"annotate_null_only": 1}
DOMAINS = ("Bacteria", "Archaea", "Eukaryota", "Virus")
FAMILY_STAGE = F.FAMILY_STAGE
GENE_TAG = "peg"              # '<genome id>.peg.N', a PATRIC id without the 'fig|'
MAX_BLANK_SHARE = 0.60        # a genome over this is flagged whatever the batch looks like
OUTLIER_K = 5.0               # flagged when the share is over median + K * MAD of the batch
MIN_MAD = 0.01                # floor of the MAD, so a batch of near-equal shares still has a limit
MIN_JUDGED = 50               # an all-blank call of at least this many proteins is a failed one
MIN_PROTEIN_AA = 1
#: the BV-BRC record stores, this repository's and the scratch one (function_strings: WHERE THE
#: STORE IS); a SEED record goes into neither
BVBRC_STORES = (F.store_paths(F.STORE_HOME)["records"], F.SCRATCH_PATHS["records"])
_SHA256 = re.compile(r"[0-9a-f]{64}")
CALL_META = ("genome_id", "route", "stages", "url", "called_at", "seconds", "n_sent", "attempts",
             "organism_name", "domain", "genetic_code", "chunk", "n_chunks")


class SeedError(RuntimeError):
    """Base class of this module's errors."""


class PlaceholderName(SeedError, ValueError):
    """The organism name is empty, a placeholder, or has no usable genus."""


class SeedCallFailed(SeedError):
    """Every attempt at one server call failed; nothing was written."""


class ResponseMismatch(SeedError):
    """The server did not return every protein sent, exactly once."""


class EmptyAnnotation(SeedError):
    """The annotation holds no function string at all, so it is not stored."""


class BorrowRefused(SeedError, ValueError):
    """A borrowing request that the same-species gate does not allow."""


# =========================================================================== the route
def stages(families=False, kmer_v1=True):
    """The protein route's stage list, as sent. families=True appends annotate_families_patric,
    which assigns PGFams (and only then may a record carry any). kmer_v1=False leaves that stage
    out, for comparison: without it and without the organism name the pilot's protein routes left
    4.6-4.8% of named genes blank, with it 2.1%, with it and the name 0.19%. (It is not
    ModelSEEDpy's RastClient route, which sends kmer_v2 and a hypothetical-only similarity stage.)"""
    out = [{"name": "annotate_proteins_kmer_v2", "kmer_v2_parameters": {}}]
    if kmer_v1:
        out.append({"name": "annotate_proteins_kmer_v1", "kmer_v1_parameters": dict(NULL_ONLY)})
    out += [{"name": "annotate_proteins_phage", "phage_parameters": dict(NULL_ONLY)},
            {"name": "annotate_proteins_similarity", "similarity_parameters": dict(NULL_ONLY)}]
    if families:
        out.append({"name": FAMILY_STAGE})
    out.append({"name": "annotate_null_to_hypothetical"})
    return out


ROUTE_A3N = "A3n"             # this route with the real organism name (the pilot's label)


# =========================================================================== the organism name
_PLACEHOLDERS = {"pilot genome", "test genome", "unknown", "unknown sp.", "unknown organism",
                 "unclassified", "unclassified bacterium", "metagenome", "genome", "bin", "mag",
                 "sample", "none", "na", "n/a", "sp.", "bacterium", "archaeon", "organism"}
#: a GTDB placeholder genus: an alphanumeric code (UBA1234, JAAXXX01), or a code with a dash
#: (CAG-83, Fen-1234, 2-02-FULL-50-16a). RAST has no NR database for any of them.
_PLACEHOLDER_GENUS = re.compile(r"^(?=.*\d)[A-Za-z0-9]+(?:[-_][A-Za-z0-9]+)*$")
#: a real genus that GTDB has split ('Leptospirillum_A'): the database is the unsplit name
_GTDB_SUFFIX = re.compile(r"^([A-Z][a-z]+)_[A-Z]{1,2}$")
#: first tokens that are real BV-BRC names but whose NR database is a catch-all, not a genus
WEAK_GENERA = ("uncultured", "candidatus", "unidentified")
_RANK = re.compile(r"^[a-z]__")


def _genus_of(name):
    return (str(name or "").strip().split() or [""])[0]


def _non_latin1(s):
    """The characters of `s` that are outside Latin-1, in order and without repeats."""
    out = []
    for ch in str(s or ""):
        try:
            ch.encode("latin-1")
        except UnicodeEncodeError:
            if ch not in out:
                out.append(ch)
    return out


def transliterate_name(name):
    """(`name` with every character outside Latin-1 replaced by its closest plain spelling, a
    note or None). The server's own encoding is Latin-1 -- a name whose first word holds
    anything else makes the call fail -- so the alternative to refusing such a name is to send a
    transliteration and record it. unicodedata's NFKD decomposition splits a letter into its
    base and its combining marks, the marks are dropped, and anything still outside Latin-1 is
    removed; (name, None) when the name is Latin-1 already."""
    s = str(name or "").strip()
    bad = _non_latin1(s)
    if not bad:
        return s, None
    out = "".join(c for c in unicodedata.normalize("NFKD", s)
                  if not unicodedata.combining(c) and not _non_latin1(c))
    out = " ".join(out.split())
    return out, {"given": s, "sent": out, "outside_latin1": bad,
                 "rule": "unicodedata NFKD, combining marks dropped, anything still outside "
                         "Latin-1 removed (the server encodes the name as Latin-1)"}


def name_problem(name):
    """None when `name` can be sent as scientific_name, else why not. The test is on the first
    token, because that is what the similarity stage turns into a database path."""
    s = str(name or "").strip()
    if not s:
        return "the organism name is empty"
    if s.casefold() in _PLACEHOLDERS:
        return f"{s!r} is a placeholder name"
    g = _genus_of(s)
    if g.casefold() in _PLACEHOLDERS:
        return f"the genus of {s!r} is the placeholder {g!r}"
    if len(g) < 3 or not g[:1].isalpha():
        return f"{g!r} cannot be a genus (the similarity stage reads the first token)"
    if _PLACEHOLDER_GENUS.match(g):
        return (f"{g!r} looks like a GTDB placeholder genus; RAST has no NR database for it, so "
                f"the similarity stage would search nothing")
    bad = _non_latin1(g)
    if bad:
        return (f"the genus {g!r} holds {''.join(bad)!r}, which is outside Latin-1: the server "
                f"encodes the name as Latin-1 and the call fails on it")
    return None


def check_name(name):
    """The name, or PlaceholderName naming the way to get one."""
    why = name_problem(name)
    if why:
        raise PlaceholderName(f"{why}. The similarity stage picks its protein database from the "
                              f"first token of the name, so a placeholder silently turns that "
                              f"stage off (funcvote_rast/LOCAL_RASTTK_RESULT.md). Pass a real "
                              f"name, one from choose_name(gtdb_lineage, "
                              f"nearest_bvbrc_reference), or -- for a name that is only outside "
                              f"Latin-1 -- transliterate=True, which sends "
                              f"transliterate_name(name) and records what was sent.")
    return str(name).strip()


def prepare_name(name, *, transliterate=False):
    """(the name to send, a note or None): check_name, with the one option it has. A name whose
    genus is outside Latin-1 is refused (the call would fail); transliterate=True sends
    transliterate_name(name) instead and returns the note, which the caller records with the
    genome (annotate writes it into the record as 'organism_name_note'). Any other kind of
    placeholder is refused whatever `transliterate` says."""
    if transliterate:
        new, note = transliterate_name(name)
        if note and not name_problem(new):
            return check_name(new), note
    return check_name(name), None


def _lineage_dict(lineage):
    """A GTDB lineage, as a string ('d__Bacteria;...;s__Escherichia coli') or a dict, as
    {rank: name} with the rank prefixes removed."""
    if isinstance(lineage, dict):
        return {k: _RANK.sub("", str(v or "").strip()) for k, v in lineage.items() if v}
    out = {}
    for part in str(lineage or "").split(";"):
        part = part.strip()
        if not part:
            continue
        m = re.match(r"^([a-z])__(.*)$", part)
        if m:
            out[{"d": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family",
                 "g": "genus", "s": "species"}.get(m.group(1), m.group(1))] = m.group(2).strip()
    return out


class ChosenName(NamedTuple):
    """What to send, and where it came from. `genus` is the first token the similarity stage
    will use; `weak_genus` marks a catch-all database ('uncultured', 'Candidatus');
    `same_gtdb_genus` whether a reference's name came from this genome's own GTDB genus (None
    when no reference was used); `flags` what a caller should record about the name."""
    name: str
    domain: str
    genus: str
    basis: str                  # 'gtdb_species' | 'gtdb_genus' | 'gtdb_unsplit' | 'reference'
                                # | 'reference_related_genus' (the opt-in)
    gtdb_genus: Optional[str]
    weak_genus: bool
    same_gtdb_genus: Optional[bool] = None
    flags: tuple = ()


def _ref_gtdb_genus(ref):
    """The GTDB genus a nearest-reference dict names: 'gtdb_genus', or the genus of a GTDB
    lineage it carries ('gtdb_lineage' / 'gtdb_taxonomy' / 'gtdb'). None when it names none --
    a BV-BRC genome's own name says nothing about which GTDB genus it sits in, so this has to be
    given, and 'not given' is never read as 'the same genus'."""
    g = _RANK.sub("", str(ref.get("gtdb_genus") or "").strip())
    if g:
        return g
    for k in ("gtdb_lineage", "gtdb_taxonomy", "gtdb"):
        if ref.get(k):
            got = _lineage_dict(ref[k]).get("genus")
            if got:
                return got
    return None


def choose_name(gtdb_lineage, nearest_bvbrc_reference=None, *, allow_related_genus=False):
    """A real organism name for a genome that has no name of its own (a MAG, a clearinghouse
    genome), from its GTDB lineage and, when that lineage's genus is a placeholder, the nearest
    BV-BRC reference.

    gtdb_lineage              the GTDB string or a {rank: name} dict.
    nearest_bvbrc_reference   {'genome_name' or 'organism': ..., 'genome_id': ...} of the
                              nearest BV-BRC genome (the selection's anchor, for example), with
                              the GTDB genus IT sits in ('gtdb_genus', or a GTDB lineage under
                              'gtdb_lineage' / 'gtdb_taxonomy'): rule 4 needs it.
    allow_related_genus       send a reference's name from another (or an unrecorded) GTDB genus
                              anyway. Off by default, because a name from a merely related genus
                              was right for only 9 of 18 checkable metabolic functions
                              (funcvote_rast/SEED_ROUTE_RESULT.md).
    Returns ChosenName; PlaceholderName when no source yields a genus RAST could know.
    The rules, in order:
      1. the GTDB species name, when its genus is a real name ('Escherichia coli');
      2. the GTDB genus alone, when there is no species name or it does not start with the genus;
      3. a GTDB-split genus ('Leptospirillum_A ferriphilum') with the suffix removed, which is
         the name the database is keyed on;
      4. the nearest BV-BRC reference's own name, when the GTDB genus is a placeholder
         (UBA1234) AND that reference is in the SAME GTDB genus as this genome (Andrew,
         2026-12-22): only then is the reference's genus this genome's genus under another name.
         Otherwise no name is chosen: the raised PlaceholderName carries flags
         ('genus_database_missing',) and the name it did not use, so the caller can annotate
         without a known genus -- the similarity stage then searches nothing and check_quality
         flags the genome -- or opt in with allow_related_genus=True.
    The domain comes from the lineage ('Bacteria' / 'Archaea'), else from the reference."""
    lin = _lineage_dict(gtdb_lineage)
    ref = nearest_bvbrc_reference or {}
    ref_name = str(ref.get("genome_name") or ref.get("organism") or "").strip()
    domain = lin.get("domain") or str(ref.get("superkingdom") or ref.get("domain") or "").strip()
    gtdb_genus = lin.get("genus") or None
    ref_genus = _ref_gtdb_genus(ref)
    same_genus = (None if not (gtdb_genus and ref_genus)
                  else ref_genus.casefold() == gtdb_genus.casefold())
    species, basis, name, flags = lin.get("species"), None, None, ()
    if species and gtdb_genus and species.split()[0] != gtdb_genus:
        species = None            # not a GTDB species name ('uncultured X sp.'): the genus is better
    unsplit = _GTDB_SUFFIX.match(gtdb_genus or "")
    used_ref = False
    if gtdb_genus and unsplit:                       # 'Leptospirillum_A' -> 'Leptospirillum'
        real = unsplit.group(1)
        name = (species or gtdb_genus).replace(gtdb_genus, real, 1)
        basis = "gtdb_unsplit"
    elif gtdb_genus and not name_problem(gtdb_genus):
        name, basis = (species or gtdb_genus), ("gtdb_species" if species else "gtdb_genus")
    elif ref_name and not name_problem(ref_name):
        used_ref = True
        if same_genus:
            name, basis = ref_name, "reference"
        elif allow_related_genus:
            name, basis, flags = ref_name, "reference_related_genus", ("related_genus_name",)
        else:
            raise _no_genus_database(gtdb_genus, ref, ref_name, ref_genus)
    if name is None or name_problem(name):
        raise PlaceholderName(
            f"no usable organism name: GTDB genus {gtdb_genus!r}"
            + (f" is a placeholder and the nearest reference {ref.get('genome_id')} has no usable "
               f"name either ({ref_name!r})" if ref_name else " is a placeholder and no nearest "
               "BV-BRC reference was given")
            + ". Give the nearest BV-BRC reference (its genus has an NR database), or a name.")
    if not domain:
        raise PlaceholderName(f"no domain for {name!r}: the server needs 'Bacteria' or 'Archaea' "
                              f"(give it in the lineage or the reference)")
    g = _genus_of(name)
    return ChosenName(name, check_domain(domain), g, basis, gtdb_genus,
                      g.casefold() in WEAK_GENERA, same_genus if used_ref else None, flags)


def _no_genus_database(gtdb_genus, ref, ref_name, ref_genus):
    """The PlaceholderName of rule 4's refusal: the one reference there is sits in another GTDB
    genus, or in none this call names. It carries the flag a caller records if it annotates the
    genome anyway, and the name it did not use."""
    why = (f"GTDB genus {ref_genus!r}, not this genome's {gtdb_genus!r}" if ref_genus
           else "no GTDB genus this call names ('gtdb_genus' / 'gtdb_lineage')")
    exc = PlaceholderName(
        f"no usable organism name: the nearest BV-BRC reference {ref.get('genome_id')} "
        f"({ref_name!r}) is in {why}, and a name from a merely related genus was right for only "
        f"9 of 18 checkable metabolic functions (funcvote_rast/SEED_ROUTE_RESULT.md), so it is "
        f"not used by itself. Annotate without a known genus, which leaves the similarity stage "
        f"searching nothing and flags the genome 'genus_database_missing' (check_quality), or "
        f"pass allow_related_genus=True to send this name anyway (recorded as basis "
        f"'reference_related_genus').")
    exc.flags = ("genus_database_missing",)
    exc.related_name, exc.related_genus = ref_name, ref_genus
    return exc


def check_domain(domain):
    d = str(domain or "").strip().capitalize()
    if d not in DOMAINS:
        raise PlaceholderName(f"domain {domain!r} is not one of {DOMAINS}")
    return d


def check_genetic_code(code):
    """The genetic code as an int. Required: code 4 (Mollicutes and others) changes the gene
    calls and the translations, and a wrong code cannot be told from a bad genome afterwards."""
    if isinstance(code, bool) or not isinstance(code, int):
        raise ValueError(f"genetic_code {code!r} must be an int (11 for most bacteria, 4 for "
                         f"Mollicutes); it is never guessed")
    if not 1 <= code <= 33:
        raise ValueError(f"genetic_code {code} is not an NCBI translation table (1-33)")
    return code


def check_record_id(genome_id):
    """The genome id a record may be written under. Ours ('<something>.peg.N' features) must
    pass genome_source.check_id(gid, 'seed'); a BV-BRC id is allowed too, because a BV-BRC
    genome may be annotated again by the SEED server (the vault comparison does exactly that)
    and its record then says source='seed'."""
    gid = str(genome_id)
    if GS.is_bvbrc_id(gid):
        return gid
    return GS.check_id(gid, "seed")


# =========================================================================== gene calling
class Gene(NamedTuple):
    id: str
    contig: str
    start: int
    end: int
    strand: str
    partial: bool
    aa: str


AA = set("ACDEFGHIKLMNPQRSTVWYBZX")
META_MIN_BP = 100000          # under this, pyrodigal runs in metagenomic mode (borrow/match.py)


def clean_protein(aa):
    """A protein as the server and the vault want it: upper case, no trailing '*', anything
    outside the amino-acid alphabet as 'X' (borrow/scripts/match.py clean())."""
    return "".join(c if c in AA else "X" for c in str(aa).rstrip("*").upper())


def call_genes(contigs, genetic_code, *, genome_id=None, meta_min_bp=META_MIN_BP, tag=GENE_TAG):
    """Call genes on [(contig name, DNA)] with pyrodigal under `genetic_code` and return
    [Gene]. A genome of at least meta_min_bp is trained on its own sequence, a smaller one is
    called in metagenomic mode (borrow/scripts/match.py's rule). Prodigal's metagenomic models
    each carry their own genetic code and the best-scoring one wins, whatever code was asked for,
    so only the models of `genetic_code` are offered (47 for code 11, 3 for code 4); a code with
    no model raises instead of being called under another one. Gene ids are
    '<genome_id>.<tag>.<n>' in contig order when genome_id is given (genome_source's SEED
    convention), else '<contig>_<start>_<end>_<strand>' (the borrowing test's ids)."""
    import pyrodigal
    code = check_genetic_code(genetic_code)
    seqs = [(str(n), str(s).upper().encode()) for n, s in contigs if s]
    if not seqs:
        raise ValueError("no contig sequence to call genes on")
    n_bp = sum(len(s) for _, s in seqs)
    if n_bp >= meta_min_bp:
        gf = pyrodigal.GeneFinder(meta=False)
        gf.train(*[s for _, s in seqs], translation_table=code)
    else:
        bins = [b for b in pyrodigal.METAGENOMIC_BINS if b.training_info.translation_table == code]
        if not bins:
            raise ValueError(f"{n_bp:,} bp is too little to train on (under {meta_min_bp:,}) and "
                             f"Prodigal has no metagenomic model for genetic code {code}")
        gf = pyrodigal.GeneFinder(meta=True, metagenomic_bins=pyrodigal.MetagenomicBins(bins))
    out = []
    for acc, s in seqs:
        for g in gf.find_genes(s):
            strand = "+" if g.strand > 0 else "-"
            gid = (f"{genome_id}.{tag}.{len(out) + 1}" if genome_id else
                   f"{acc}_{g.begin}_{g.end}_{strand}")
            out.append(Gene(gid, acc, g.begin, g.end, strand,
                            bool(g.partial_begin or g.partial_end),
                            clean_protein(g.translate())))
    if not out:
        raise ValueError(f"pyrodigal called no gene on {len(seqs)} contig(s) under code {code}")
    return out


def read_fasta(path):
    """[(id, sequence)] of a FASTA file; the id is the header up to the first whitespace. An
    empty or repeated id raises: a dict made of the pairs would silently lose a sequence."""
    out, name, buf = [], None, []
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(buf)))
                name, buf = line[1:].split()[0] if len(line) > 1 else "", []
            elif line:
                buf.append(line)
    if name is not None:
        out.append((name, "".join(buf)))
    seen = set()
    for i, _ in out:
        if not i or i in seen:
            raise ValueError(f"{path}: sequence id {i!r} is {'repeated' if i else 'empty'}")
        seen.add(i)
    return out


# =========================================================================== the client
class SeedRun(NamedTuple):
    """One genome's annotation as the server returned it (no record written yet)."""
    genome_id: str
    genes: list                 # [{'id', 'function' (None when blank), 'pgfam', 'plfam', ...}]
    stages: list
    organism_name: str
    domain: str
    genetic_code: int
    seconds: float
    events: list                # analysis_events, merged over the chunks
    n_sent: int
    n_blank: int
    attempts: int
    calls: list                 # [{'path', 'reused', 'seconds', 'n_sent', 'all_blank'}] per chunk
    url: str
    chunk_events: tuple = ()    # the same events, one list per chunk (check_quality reads these)

    @property
    def blank_share(self):
        return self.n_blank / self.n_sent if self.n_sent else float("nan")


@contextlib.contextmanager
def call_slot(n=MAX_CALLS, slot_dir=None, poll=0.5):
    """Hold one of the machine's `n` SEED call slots (an flock on SLOT_DIR/slot<k>), waiting for
    one to come free. The CLI annotates one genome per process, so a cap inside the process would
    not hold when several are started side by side. A killed process frees its slot."""
    d = slot_dir or SLOT_DIR
    os.makedirs(d, exist_ok=True)
    while True:
        for k in range(n):
            fh = open(os.path.join(d, f"slot{k}"), "w")
            try:
                fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError:
                fh.close()
                continue
            try:
                yield k
            finally:
                fh.close()
            return
        time.sleep(poll)


def _rpc(url, method, params, timeout):
    """One JSON-RPC call (the shape modelseedpy.core.rpcclient.RPCClient sends). Returns the
    'result' list. Raises urllib's HTTPError / URLError, or SeedError for a server error."""
    body = json.dumps({"method": method, "params": params, "version": "1.0",
                       "id": hashlib.sha1(os.urandom(16)).hexdigest()[:12], "context": {}}).encode()
    rq = urllib.request.Request(url, data=body, method="POST",
                                headers={"Content-Type": "application/json"})
    with call_slot(), urllib.request.urlopen(rq, timeout=timeout) as resp:
        raw = resp.read()
    try:
        out = json.loads(raw)
    except ValueError:
        raise SeedError(f"{url}: the response is not JSON ({raw[:200]!r})") from None
    if out.get("error"):
        raise SeedError(f"{url}: server error {json.dumps(out['error'])[:300]}")
    if "result" not in out:
        raise SeedError(f"{url}: no result in the response ({json.dumps(out)[:200]})")
    return out["result"]


_FAMILIES = {"PGFAM": "pgfam", "PLFAM": "plfam", "FIGFAM": "figfam"}


def parse_features(result, sent_ids):
    """The returned genome's features as gene dicts, in the order sent. ResponseMismatch unless
    every id sent came back exactly once. A family type this module does not know raises rather
    than being dropped (function_strings.seed_genes' rule)."""
    g = result[0] if isinstance(result, list) and result else result
    if not isinstance(g, dict) or not isinstance(g.get("features"), list):
        raise ResponseMismatch(f"the response holds no feature list ({str(g)[:200]})")
    by_id, events = {}, g.get("analysis_events") or []
    for f in g["features"]:
        fid = f.get("id")
        if fid in by_id:
            raise ResponseMismatch(f"feature {fid!r} came back more than once")
        fn = (f.get("function") or "").strip() or None
        rec = {"id": fid, "function": fn}
        for fam in f.get("family_assignments") or ():
            if not fam or fam[0] not in _FAMILIES:
                raise ResponseMismatch(f"{fid}: unknown family type {(fam or [None])[0]!r}")
            key = _FAMILIES[fam[0]]
            if rec.get(key):
                raise ResponseMismatch(f"{fid}: more than one {fam[0]}")
            rec[key] = fam[1]
        by_id[fid] = rec
    missing = [i for i in sent_ids if i not in by_id]
    sent = set(sent_ids)
    extra = [i for i in by_id if i not in sent]
    if missing or extra:
        raise ResponseMismatch(
            f"{len(sent_ids)} proteins sent, {len(by_id)} features returned: {len(missing)} not "
            f"returned (e.g. {missing[:3]}), {len(extra)} not sent (e.g. {extra[:3]})")
    return [by_id[i] for i in sent_ids], events


def similarity_databases(events):
    """The protein databases the similarity stages searched, from the analysis events:
    [(label, path)]. The phage stage reports ('all', '.../phage.fasta.nr'); the genus stage
    reports ('<genus>', '.../NR/<genus>.fasta.nr'), and reports NOTHING when the genome's genus
    has no database -- which is how a placeholder name shows up."""
    out = []
    for e in events or ():
        if (e.get("tool_name") or "") != "annotate_proteins_similarity":
            continue
        for p in e.get("parameters") or ():
            if isinstance(p, (list, tuple)) and len(p) >= 2:
                out.append((str(p[0]), str(p[1])))
    return out


def genus_database(events, organism_name):
    """The genus protein database the similarity stage used, or None when it searched none.
    None with a real name means RAST has no database for that genus (every gene the earlier
    stages left blank stays blank)."""
    g = _genus_of(organism_name).casefold()
    for label, path in similarity_databases(events):
        if "/NR/" in path and (label.casefold() == g or os.path.basename(path).casefold()
                               .startswith(g + ".")):
            return path
    return None


class Quality(NamedTuple):
    """The post-check of one annotated genome."""
    genome_id: str
    n_genes: int
    n_blank: int
    blank_share: float
    genus: str
    genus_database: Optional[str]
    flags: tuple
    batch: Optional[dict]

    @property
    def ok(self):
        return not self.flags


def _median(xs):
    xs = sorted(xs)
    n = len(xs)
    return float("nan") if not n else (xs[n // 2] if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2)


#: the analysis-event tool each stage reports under, where the two can be told apart (the phage
#: and similarity stages share 'annotate_proteins_similarity', so neither is checked this way)
STAGE_TOOLS = {"annotate_proteins_kmer_v2": "kmer_search",
               "annotate_proteins_kmer_v1": "KmerAnnotationByFigfam",
               "annotate_null_to_hypothetical": "annotate_null_to_hypothetical"}


def check_quality(genome_id, n_genes, n_blank, events, organism_name, *, batch_shares=None,
                  max_share=MAX_BLANK_SHARE, outlier_k=OUTLIER_K, expected_stages=None,
                  called=True, chunk_events=None, calls=None):
    """Flag a genome whose annotation looks wrong, without deciding anything: the flags are
    reported, never acted on. Flags:
      no_functions            every gene is blank (such a genome is never stored)
      blank_share_above_max   more than `max_share` of the genes have no function
      blank_share_outlier     the share is over median + outlier_k * MAD of `batch_shares`
                              (the batch's own shares, this genome's included)
      genus_database_missing  the similarity stage searched no database for the genome's genus,
                              so the name RAST was given is one it does not know
      weak_genus              the first token is 'uncultured' / 'Candidatus': the database is a
                              catch-all, not that organism's genus
      stage_no_event: <name>  a stage that was sent produced no analysis event
      all_blank_call          one call of at least MIN_JUDGED proteins came back with no function
                              at all (calls: SeedRun.calls)
    chunk_events (SeedRun.chunk_events) has the database and stage flags read per call, so that
    one bad call of a chunked genome is not covered by the good ones.
    called=False (a dry run, or a fill in which no protein had to be sent) leaves out the flags
    that read the server's events; the blank-share flags still apply.
    What the blank-share flags can and cannot see: the blank share follows the lineage far more
    than the call (0.8% to 67% over the 40 pilot genomes; 99.6% of those blanks are genes BV-BRC
    calls hypothetical). In a batch as mixed as the pilot the outlier limit is 82%, looser than
    the ceiling, so it only sharpens within a batch of similar genomes. The 2% of genes that a
    placeholder name costs is invisible to both: genus_database_missing is the flag for that."""
    share = n_blank / n_genes if n_genes else float("nan")
    flags, batch = [], None
    if n_genes and n_blank == n_genes:
        flags.append("no_functions")
    if n_genes and share > max_share:
        flags.append("blank_share_above_max")
    if batch_shares:
        xs = [float(x) for x in batch_shares]
        med = _median(xs)
        mad = _median([abs(x - med) for x in xs])
        limit = med + outlier_k * max(mad, MIN_MAD)
        batch = {"n": len(xs), "median": med, "mad": mad, "limit": limit}
        if len(xs) >= 5 and share > limit:
            flags.append("blank_share_outlier")
    db = None
    if called:
        groups = list(chunk_events) if chunk_events else [events]
        dbs = [genus_database(ev, organism_name) for ev in groups]
        db = dbs[0] if all(dbs) else None
        if db is None:
            flags.append("genus_database_missing")
        done = [{(e.get("tool_name") or "") for e in ev or ()} for ev in groups]
        for st in expected_stages or ():
            name = st["name"] if isinstance(st, dict) else str(st)
            tool = STAGE_TOOLS.get(name)
            if tool and not all(tool in d for d in done):
                flags.append(f"stage_no_event: {name}")
        if any(c.get("all_blank") and c["n_sent"] >= MIN_JUDGED for c in calls or ()):
            flags.append("all_blank_call")
    if _genus_of(organism_name).casefold() in WEAK_GENERA:
        flags.append("weak_genus")
    return Quality(str(genome_id), int(n_genes), int(n_blank), share, _genus_of(organism_name),
                   db, tuple(flags), batch)


class SeedClient:
    """The server, with retries, a call cache and a cap on how many calls run at once.

    url         the service endpoint.
    timeout     seconds for one HTTP call (the full-workflow runs take minutes; the protein
                route a median of 11 s).
    retries     attempts per chunk; attempt k sleeps BACKOFF * k before trying again. A 400 /
                403 / 404 is not retried (it is the request, not the server).
    calls_dir   where raw responses are kept, which is what makes a run resumable. None: no
                cache, every call goes to the server.
    transport   for tests: f(url, method, params, timeout) -> the server's 'result'.
    At most MAX_CALLS calls run at once: the semaphore covers every client of the process, and
    the default transport also takes a machine-wide slot (call_slot)."""

    _sem = threading.BoundedSemaphore(MAX_CALLS)

    def __init__(self, url=URL, *, timeout=TIMEOUT, retries=RETRIES, backoff=BACKOFF,
                 calls_dir=None, log=print, transport=None, sleep=time.sleep):
        self.url, self.timeout, self.retries, self.backoff = url, int(timeout), int(retries), backoff
        self.calls_dir = os.path.abspath(os.path.expanduser(calls_dir)) if calls_dir else None
        self.log = log or (lambda *a: None)
        self.transport = transport or _rpc
        self.sleep = sleep
        self.stats = {"calls": 0, "reused": 0, "attempts": 0, "failed": 0}
        if self.calls_dir:
            os.makedirs(self.calls_dir, exist_ok=True)

    # ------------------------------------------------------------------ the call cache
    def call_tag(self, genome_id, ids, proteins, st, organism_name, domain, genetic_code):
        """A short hash over everything that goes into a call. A rerun reuses a cached response
        only when all of it is the same, so a changed name, code, stage list or protein never
        comes back from the cache."""
        h = hashlib.sha256()
        h.update(json.dumps({"genome_id": str(genome_id), "url": self.url, "method": METHOD,
                             "stages": st, "organism_name": organism_name, "domain": domain,
                             "genetic_code": genetic_code}, sort_keys=True).encode())
        for i in ids:
            h.update(f"\n{i}\t{proteins[i]}".encode())
        return h.hexdigest()[:16]

    def _call_path(self, genome_id, tag, k, n):
        return os.path.join(self.calls_dir, f"{genome_id}.{tag}.{k + 1}of{n}.json.gz")

    @staticmethod
    def _read_call(path):
        with gzip.open(path, "rt") as fh:
            return json.load(fh)

    @staticmethod
    def _write_call(path, payload):
        tmp = f"{path}.tmp{os.getpid()}-{threading.get_ident()}"
        try:
            with gzip.open(tmp, "wt") as fh:
                json.dump(payload, fh)
            os.replace(tmp, path)
        finally:
            if os.path.exists(tmp):
                os.remove(tmp)

    # ------------------------------------------------------------------ one chunk
    def _one(self, genome_id, ids, proteins, st, organism_name, domain, genetic_code, k, n,
             resume, dry_run):
        path = self._call_path(genome_id, self.call_tag(genome_id, ids, proteins, st,
                                                        organism_name, domain, genetic_code),
                               k, n) if self.calls_dir else None
        if path and resume and os.path.exists(path):
            payload = self._read_call(path)
            genes, events = parse_features([payload["genome"]], ids)
            self.stats["reused"] += 1
            return genes, events, {"path": path, "reused": True, "n_sent": len(ids),
                                   "seconds": payload.get("seconds"), "attempts": 0,
                                   "all_blank": False}
        if dry_run:
            return ([{"id": i, "function": None} for i in ids], [],
                    {"path": path, "reused": False, "n_sent": len(ids), "seconds": 0.0,
                     "attempts": 0, "dry_run": True})
        # neutral ids: ours name the sample and the project, and the service is public
        wire = [f"p{j + 1}" for j in range(len(ids))]
        ours = dict(zip(wire, ids))
        genome = {"id": "genome", "scientific_name": organism_name, "domain": domain,
                  "genetic_code": genetic_code,
                  "features": [{"id": w, "type": "CDS", "protein_translation": proteins[i]}
                               for w, i in ours.items()]}
        params = [genome, {"stages": st}]
        last, attempts = None, 0
        for attempt in range(1, self.retries + 1):
            attempts = attempt
            self.stats["attempts"] += 1
            t0 = time.time()
            try:
                with self._sem:
                    result = self.transport(self.url, METHOD, params, self.timeout)
                sec = round(time.time() - t0, 2)
                g = result[0] if isinstance(result, list) and result else result
                genes, events = parse_features([g], wire)
                for rec in genes:
                    rec["id"] = ours[rec["id"]]
                self.stats["calls"] += 1
                all_blank = not any(rec["function"] for rec in genes)
                # a handful of proteins may honestly all be blank, so only a call of at least
                # MIN_JUDGED is read as a failed one and kept out of the cache
                if all_blank and len(ids) >= MIN_JUDGED:
                    self.log(f"[seed] {genome_id} chunk {k + 1}/{n}: none of {len(ids)} proteins "
                             f"got a function; the response is not kept, a rerun asks again")
                elif path:
                    self._write_call(path, {"genome_id": str(genome_id), "chunk": k + 1,
                                            "n_chunks": n, "n_sent": len(ids), "seconds": sec,
                                            "called_at": F.now_ct(), "url": self.url,
                                            "stages": st, "organism_name": organism_name,
                                            "domain": domain, "genetic_code": genetic_code,
                                            "attempts": attempt,
                                            "genome": {"features": [dict(f, id=ours[f["id"]])
                                                                    for f in g["features"]],
                                                       "analysis_events": events}})
                return genes, events, {"path": None if (all_blank and len(ids) >= MIN_JUDGED)
                                               else path, "reused": False,
                                       "n_sent": len(ids), "seconds": sec, "attempts": attempt,
                                       "all_blank": all_blank}
            except ResponseMismatch:
                raise
            except Exception as exc:                 # noqa: BLE001  (retried below, then raised)
                last = exc
                code = getattr(exc, "code", None)
                if isinstance(exc, urllib.error.HTTPError):
                    exc.close()
                self.log(f"[seed] {genome_id} chunk {k + 1}/{n} attempt {attempt}/{self.retries}: "
                         f"{type(exc).__name__}: {str(exc)[:200]}")
                if code in (400, 403, 404):
                    break
                if attempt < self.retries:
                    self.sleep(self.backoff * attempt)
        self.stats["failed"] += 1
        raise SeedCallFailed(f"{genome_id}: chunk {k + 1}/{n} ({len(ids)} proteins) failed after "
                             f"{attempts} attempt(s): {type(last).__name__}: "
                             f"{str(last)[:300]}") from last

    # ------------------------------------------------------------------ one genome
    def run(self, genome_id, proteins, *, organism_name, domain, genetic_code, families=False,
            stage_list=None, chunk=None, resume=True, dry_run=False):
        """Annotate one genome's proteins. proteins: {gene id: amino acids} (ids are the
        caller's; for a record they must not start with 'fig|'). Returns SeedRun.

        chunk: send at most that many proteins per call (each chunk is cached on its own, so an
        interrupted genome resumes at the chunk it stopped at). None sends them in one call,
        which is what the pilot measured (up to 7,648 proteins)."""
        name = check_name(organism_name)
        dom, code = check_domain(domain), check_genetic_code(genetic_code)
        st = list(stage_list) if stage_list else stages(families=families)
        if families and not any(s.get("name") == FAMILY_STAGE for s in st):
            raise ValueError(f"families=True but the stage list has no {FAMILY_STAGE}")
        prot = {}
        for i, aa in proteins.items():
            i = str(i)
            seq = clean_protein(aa)
            if len(seq) < MIN_PROTEIN_AA:
                raise ValueError(f"{genome_id}: gene {i!r} has no protein sequence")
            if i in prot:
                raise ValueError(f"{genome_id}: gene id {i!r} is repeated")
            prot[i] = seq
        if not prot:
            raise ValueError(f"{genome_id}: no protein to annotate")
        ids = list(prot)
        size = len(ids) if not chunk else max(1, int(chunk))
        blocks = [ids[i:i + size] for i in range(0, len(ids), size)]
        genes, events, calls, t0, attempts, per = [], [], [], time.time(), 0, []
        for k, block in enumerate(blocks):
            g, ev, info = self._one(genome_id, block, prot, st, name, dom, code, k, len(blocks),
                                    resume, dry_run)
            genes += g
            events += ev
            per.append(ev)
            calls.append(info)
            attempts += info.get("attempts") or 0
        n_blank = sum(1 for g in genes if not g.get("function"))
        return SeedRun(str(genome_id), genes, st, name, dom, code, round(time.time() - t0, 2),
                       events, len(genes), n_blank, attempts, calls, self.url, tuple(per))


# =========================================================================== borrowing (c)
class BorrowGate(NamedTuple):
    """The gate of funcvote_rast/BORROW_RESULT.md, chosen on 30 genomes and read once on 30
    others: a reciprocal best hit of at least 50 bits, 80% identity and 70% coverage of BOTH
    proteins, from a relative of the SAME SPECIES. Same-species borrowing agreed with BV-BRC's
    own family on 99.48% of genes; genus (95.96%) and family (98.05%) relatives did not reach
    the bar, so they are refused, not merely down-weighted.

    Reciprocity counts over ALL the genome's proteins, which is how it was measured: among
    same-species pairs that pass identity and coverage, the ones that are each other's best hit
    agree with BV-BRC's family on 99.36%, the rest on 93.8% (recomputed from the test's own
    hit tables, 12-22). So a back-check over the blank proteins alone would let the worse 1%
    through, and borrow_backup needs the genome's whole protein set."""
    min_identity: float = 0.80
    min_coverage: float = 0.70
    min_bits: float = 50.0
    rank: str = "species"


GATE = BorrowGate()


class DonorGenome(NamedTuple):
    """A relative offered as a donor. proteins: {gene id: (amino acids, function string, PGFam
    or None)}. `rank` is how it is related to the target; only 'species' is ever used."""
    genome_id: str
    species: str
    rank: str
    proteins: dict


class Borrowed(NamedTuple):
    """One borrowed function, with its evidence. Every field is written into the record."""
    function: str
    donor_genome: str
    donor_gene: str
    species: str
    identity: float
    coverage_query: float
    coverage_donor: float
    bits: float
    pgfam: Optional[str]

    def as_dict(self):
        d = self._asdict()
        for k in ("identity", "coverage_query", "coverage_donor", "bits"):
            d[k] = round(float(d[k]), 4)
        return d


BORROW_SCRIPTS = os.environ.get("PRGR_BORROW_SCRIPTS") or os.path.expanduser(
    "~/prfba_funcvote/borrow/scripts")


def _borrow_module():
    """borrow/scripts/match.py: the alignment and gate code of the borrowing test (bits(),
    clean(), the Biopython aligner and its identity / coverage rule, and the GPU all-pairs
    scorer). Imported, never copied, so the gate here is the gate that was measured."""
    import importlib.util
    path = os.path.join(BORROW_SCRIPTS, "match.py")
    if not os.path.isfile(path):
        raise BorrowRefused(f"the borrowing test's alignment code is not at {path} (set "
                            f"PRGR_BORROW_SCRIPTS); borrowing is not attempted without it")
    spec = importlib.util.spec_from_file_location("prgr_borrow_match", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _score_matrix(M, queries, refs, backend):
    """All-pairs local alignment scores (len(queries), len(refs)). 'gpu' uses gpusw through the
    borrowing test's sw_all (the same kernel and batching); 'cpu' uses the same Biopython
    aligner the test traced its hits with. 'auto' takes the GPU when cupy and gpusw import.
    Returns (scores, backend actually used)."""
    import numpy as np
    if backend == "auto":
        try:
            import cupy  # noqa: F401
            import gpusw  # noqa: F401
            backend = "gpu"
        except Exception:                            # noqa: BLE001  (reported, not hidden)
            backend = "cpu"
    if backend == "gpu":
        import cupy as cp
        from gpusw import Aligner
        cp.get_default_memory_pool().set_limit(size=5 * 1024 ** 3)   # the card is shared
        try:
            return M.sw_all(Aligner, list(queries), list(refs)), "gpu"
        finally:
            cp.get_default_memory_pool().free_all_blocks()
    if backend != "cpu":
        raise ValueError(f"backend {backend!r}: 'auto', 'gpu' or 'cpu'")
    A = M.aligner()
    S = np.zeros((len(queries), len(refs)), np.int32)
    for i, q in enumerate(queries):
        for j, r in enumerate(refs):
            S[i, j] = int(A.score(q, r))
    return S, "cpu"


def _real_species(species):
    """None when `species` names a species, else why it does not. 'Collinsella sp.' and
    'Collinsella bacterium X' are a genus and a placeholder: two genomes that carry such a name
    are not known to be the same species, so the gate cannot be applied to them."""
    parts = str(species or "").strip().split()
    if parts and parts[0].casefold() in WEAK_GENERA:
        parts = parts[1:]                    # 'Candidatus Aurora vandensis' -> 'Aurora vandensis'
    if len(parts) < 2:
        return f"{species!r} is a single word, not a species name"
    e = parts[1].strip(".").casefold()
    if e in ("sp", "spp", "bacterium", "archaeon", "cf", "aff", "endosymbiont", "symbiont"):
        return (f"{species!r} is a placeholder species ({parts[1]!r}): genomes sharing it are not "
                f"known to be the same species, and the gate is same-species only")
    return None


def borrow_backup(targets, donors, *, species, all_proteins, genome_id=None, gate=GATE,
                  backend="auto", log=print):
    """The backup of decision (c): a function for genes the SEED route could not name, taken
    from a relative of the SAME SPECIES.

    targets   {gene id: amino acids} -- ONLY genes with no function (the caller's job).
    donors    [DonorGenome]. A donor whose rank is not 'species', whose species is not the
              target's, or which IS the target genome, is refused and counted; it is never
              aligned against.
    species   the target genome's species; a placeholder ('X sp.') is refused (_real_species).
    all_proteins  {gene id: amino acids} of the WHOLE genome, `targets` included: the reciprocal
              best-hit test is over all of them, as it was measured (BorrowGate). Pass the same
              dict as `targets` only when the genome really has no named gene.
    Returns ({gene id: Borrowed}, report). The report counts every gene that was not borrowed
    by the reason it failed (no_match / not_reciprocal / failed_identity / failed_coverage /
    donor_blank), so nothing disappears quietly."""
    if not species or not str(species).strip():
        raise BorrowRefused("borrowing needs the target's species: the gate is same-species only")
    species = str(species).strip()
    why = _real_species(species)
    if why:
        raise BorrowRefused(why)
    if not all_proteins:
        raise BorrowRefused("borrowing needs the genome's whole protein set (all_proteins): the "
                            "reciprocal best-hit test is over all of its proteins, not only the "
                            "blank ones (BorrowGate)")
    missing = [i for i in targets if i not in all_proteins]
    if missing:
        raise BorrowRefused(f"{len(missing)} target gene(s) are not in all_proteins "
                            f"(e.g. {missing[:3]}): it must hold the whole genome")
    refused = []
    usable = []
    for d in donors:
        if genome_id is not None and str(d.genome_id) == str(genome_id):
            refused.append({"genome_id": d.genome_id,
                            "reason": "it is the target genome itself"})
        elif d.rank != gate.rank:
            refused.append({"genome_id": d.genome_id, "reason": f"rank {d.rank!r}, not "
                                                                f"{gate.rank!r}"})
        elif str(d.species).strip() != species:
            refused.append({"genome_id": d.genome_id,
                            "reason": f"species {d.species!r} is not the target's {species!r}"})
        elif not d.proteins:
            refused.append({"genome_id": d.genome_id, "reason": "no protein"})
        else:
            usable.append(d)
    report = {"species": species, "gate": gate._asdict(), "n_targets": len(targets),
              "n_proteins": len(all_proteins),
              "donors_used": [d.genome_id for d in usable], "donors_refused": refused,
              "n_borrowed": 0, "reasons": {}, "backend": None}
    if not targets or not usable:
        report["reasons"] = {"no_donor": len(targets)} if targets else {}
        return {}, report
    M = _borrow_module()
    q_ids = sorted(targets)
    Q = [clean_protein(targets[i]) for i in q_ids]
    # the back-check is over every protein of the genome, not only the blank ones
    back_ids = sorted(set(all_proteins) - set(q_ids))
    QB = Q + [clean_protein(all_proteins[i]) for i in back_ids]
    best, backend_used = {}, None
    reached = {i: 0 for i in q_ids}          # the furthest stage of the gate this gene got to
    for d in usable:
        d_ids = sorted(d.proteins)
        R = [clean_protein(d.proteins[j][0]) for j in d_ids]
        SB, backend_used = _score_matrix(M, QB, R, backend)
        S = SB[:len(Q)]
        bits = M.bits(S.max(1))
        hit = S.argmax(1)
        back = SB.max(0)         # each donor protein's best score against the WHOLE genome
        A = M.aligner()
        for i, qi in enumerate(q_ids):
            b = float(bits[i])
            if b < gate.min_bits:
                continue                      # stage 0: no match worth tracing
            j = int(hit[i])
            if S[i, j] < back[j]:             # not a reciprocal best hit (ties count as one)
                reached[qi] = max(reached[qi], 1)
                continue
            a, bseq = Q[i], R[j]
            if a == bseq:
                ident, cov_q, cov_d = 1.0, 1.0, 1.0
            else:
                _, ident, cov_q, cov_d = M.ident(A, a, bseq)
            if ident < gate.min_identity - 1e-12:
                reached[qi] = max(reached[qi], 2)
                continue
            if min(cov_q, cov_d) < gate.min_coverage - 1e-12:
                reached[qi] = max(reached[qi], 3)
                continue
            fn = (d.proteins[d_ids[j]][1] or "").strip()
            if not fn or F.is_hypothetical(fn, wide=True):
                reached[qi] = max(reached[qi], 4)    # the donor has no usable name either
                continue
            cand = Borrowed(fn, str(d.genome_id), d_ids[j], species, float(ident), float(cov_q),
                            float(cov_d), b, d.proteins[d_ids[j]][2] or None)
            cur = best.get(qi)
            if cur is None or _borrow_key(cand) < _borrow_key(cur):
                best[qi] = cand
    counts = {}
    for i in q_ids:
        if i not in best:
            r = _REASON_ORDER[reached[i]]
            counts[r] = counts.get(r, 0) + 1
    report.update(n_borrowed=len(best), reasons=counts, backend=backend_used)
    log(f"[borrow] {len(best)}/{len(q_ids)} blank genes borrowed from {len(usable)} same-species "
        f"donor(s) at >= {gate.min_identity:.0%} identity and {gate.min_coverage:.0%} coverage "
        f"({backend_used}); refused donors: {len(refused)}")
    return dict(best), report


#: why a blank gene was not borrowed, by how far through the gate it got
_REASON_ORDER = ("no_match", "not_reciprocal", "failed_identity", "failed_coverage", "donor_blank")


def _borrow_key(b):
    """Which of two candidate donors wins: the higher identity, then the higher bit score, then
    the lower donor genome and gene id (so the choice does not depend on donor order)."""
    return (-b.identity, -b.bits, b.donor_genome, b.donor_gene)


# =========================================================================== records
ORIGINS = ("seed", "existing", "borrowed")


def _sha_keyed(existing):
    """Split {gene id or sha256: function} into ({gene id: fn}, {sha256: fn})."""
    by_id, by_sha = {}, {}
    for k, v in (existing or {}).items():
        (by_sha if _SHA256.fullmatch(str(k)) else by_id)[str(k)] = (v or "").strip() or None
    return by_id, by_sha


def annotate(genome_id, *, client, records_dir, proteins=None, contigs=None, organism_name,
             domain, genetic_code, families=False, existing=None, existing_source=None,
             borrow=None, chunk=None, resume=True, dry_run=False, overwrite=False,
             batch_shares=None, snapshot=None, log=print, allow_bvbrc_dir=False,
             transliterate=False, name_basis=None):
    """Annotate one genome and write its 'fv1-seed' record into records_dir.

    Exactly one of proteins ({gene id: amino acids}) and contigs ([(name, DNA)]) is given; with
    contigs the genes are called first (call_genes, ids '<genome id>.peg.N').
    transliterate: send transliterate_name(organism_name) when the name is outside Latin-1
    (which the server cannot encode), instead of refusing it; what was sent is in the record as
    'organism_name_note'. name_basis: where the name came from (ChosenName.basis), recorded as
    'organism_name_basis' -- give it for a name choose_name chose, so that a reference's name
    from a related genus ('reference_related_genus', the opt-in) is visible in the record.
    existing / existing_source: fill mode (module docstring). borrow: a dict
    {'donors': [DonorGenome], 'species': ..., 'gate': BorrowGate, 'backend': ...} -- the
    same-species backup, off when it is None.
    dry_run: nothing is sent and nothing is written; the report says what would be.
    A borrowed PGFam enters the record's genes only when families=True (a record of a run
    without the family stage may carry none); it is in record['borrowed'] either way.
    The quality flags judge the SEED route's own result, before any borrowing or fill.
    records_dir must not be the BV-BRC record store (allow_bvbrc_dir to override): the two
    schemas live side by side there and the store reads first hit first.
    Returns a report dict: counts, the quality flags (over the proteins the SEED route was
    asked about), record_blank_share (the stored record's own share), the record path, the
    run's timings.
    Raises EmptyAnnotation when no gene has a function (nothing is written)."""
    genome_id = check_record_id(genome_id)
    if (not allow_bvbrc_dir and os.path.realpath(os.path.expanduser(records_dir))
            in {os.path.realpath(d) for d in BVBRC_STORES}):
        raise ValueError(f"{records_dir} is the BV-BRC record store: a SEED record belongs in its "
                         f"own directory (pass allow_bvbrc_dir=True to override)")
    if (proteins is None) == (contigs is None):
        raise ValueError(f"{genome_id}: give either proteins or contigs")
    if (existing is None) != (existing_source is None):
        raise ValueError(f"{genome_id}: existing and existing_source go together (where the "
                         f"strings come from is part of the record)")
    code = check_genetic_code(genetic_code)
    # the name is checked (and, when asked for, transliterated) ONCE: everything below sends and
    # records this one name, so the record cannot say a name the server never saw
    organism_name, name_note = prepare_name(organism_name, transliterate=transliterate)
    called = None
    if contigs is not None:
        called = call_genes(contigs, code, genome_id=str(genome_id))
        proteins = {g.id: g.aa for g in called}
    raw = {str(k): str(v) for k, v in proteins.items()}
    proteins = {k: clean_protein(v) for k, v in raw.items()}
    if not proteins:
        raise ValueError(f"{genome_id}: no protein to annotate")

    by_id, by_sha = _sha_keyed(existing)
    shas = {i: F.protein_sha256(aa) for i, aa in proteins.items()}
    # a store's fingerprints may be over the sequence as it came (the RAST vault's are), and
    # clean_protein rewrites selenocysteine and the like as X, so both hashes are looked up
    raw_shas = {i: F.protein_sha256(raw[i]) for i in proteins}
    have = {i: (by_id.get(i) or by_sha.get(shas[i]) or by_sha.get(raw_shas[i])) for i in proteins}
    todo = [i for i in proteins if not have[i]]
    # 'unused' means no gene of this genome carries that key, not that the string was blank
    used = ({i for i in proteins if i in by_id}
            | {shas[i] for i in proteins if shas[i] in by_sha}
            | {raw_shas[i] for i in proteins if raw_shas[i] in by_sha})
    report = {"genome_id": str(genome_id), "n_genes": len(proteins), "n_existing":
              sum(1 for v in have.values() if v), "n_sent": len(todo), "called_genes":
              len(called or ()), "organism_name": organism_name, "domain": domain,
              "organism_name_note": name_note, "organism_name_basis": name_basis,
              "genetic_code": code, "families": bool(families), "dry_run": bool(dry_run),
              "existing_source": existing_source, "record": None, "written": False,
              "n_existing_unused": len(set(by_id) | set(by_sha)) - len(used)}
    check_domain(domain)

    run = None
    if todo:
        run = client.run(genome_id, {i: proteins[i] for i in todo}, organism_name=organism_name,
                         domain=domain, genetic_code=code, families=families, chunk=chunk,
                         resume=resume, dry_run=dry_run)
        report.update(seconds=run.seconds, attempts=run.attempts, calls=run.calls)
        if not dry_run:         # on a dry run nothing was named, so these would read as 'all blank'
            report.update(n_blank_after_seed=run.n_blank, blank_share=run.blank_share)
    st = run.stages if run else stages(families=families)
    seed_fn = {g["id"]: g for g in (run.genes if run else ())}

    genes, origin = [], {}
    for i, aa in proteins.items():
        g = seed_fn.get(i) or {}
        fn = (g.get("function") or "").strip() or None
        if fn:
            src = "seed"              # the route named it, whether or not it was sent as blank
        elif have[i]:
            fn, src = have[i], "existing"
        else:
            src = None                # still blank: borrowing may fill it below
        rec = {"id": i, "sha256": shas[i], "function": fn}
        for k in ("pgfam", "plfam", "figfam"):
            if g.get(k):
                rec[k] = g[k]
        genes.append(rec)
        if src:
            origin[i] = src

    borrowed, borrow_report = {}, None
    if borrow and dry_run:
        # every gene is blank on a dry run, so borrowing would align the whole genome against the
        # donors and report a borrow for each: it is left for the real run
        borrow_report = {"skipped": "dry run: nothing was annotated, so there is no blank gene to "
                                    "borrow for", "donors": [str(d.genome_id) for d in
                                                             borrow["donors"]]}
    elif borrow:
        blanks = {g["id"]: proteins[g["id"]] for g in genes if not g["function"]}
        borrowed, borrow_report = borrow_backup(
            blanks, borrow["donors"], species=borrow.get("species"), all_proteins=proteins,
            genome_id=genome_id, gate=borrow.get("gate") or GATE,
            backend=borrow.get("backend", "auto"), log=log)
        for g in genes:
            b = borrowed.get(g["id"])
            if b is None:
                continue
            g["function"] = b.function
            if b.pgfam and families:
                # without the family stage a record may carry no PGFam at all, so a borrowed one
                # is kept only in record['borrowed'], never dropped unrecorded
                g["pgfam"] = b.pgfam
            origin[g["id"]] = "borrowed"
    report["borrow"] = borrow_report

    n_fn = sum(1 for g in genes if g["function"])
    counts = {o: sum(1 for v in origin.values() if v == o) for o in ORIGINS}
    counts["blank"] = len(genes) - n_fn
    report["origins"] = counts
    if dry_run:
        # nothing was annotated, so every gene is blank by construction: there is nothing to check
        report["quality"] = {"flags": (), "note": "dry run: nothing was sent or annotated"}
        report["would_write"] = os.path.join(os.path.abspath(records_dir),
                                             f"{genome_id}.json.gz")
        return report
    # The post-check judges THE SEED ROUTE'S OWN RESULT on the proteins it was asked about
    # (n_sent, as the pilot's blank shares are counted), so that a gene filled from `existing` or
    # borrowed from a relative cannot make a bad call look like a good one, and a fill that sent
    # nothing is not read as a perfect annotation. The record's own share is reported beside it.
    q = check_quality(genome_id, run.n_sent if run else len(genes),
                      run.n_blank if run else counts["blank"], run.events if run else [],
                      organism_name, batch_shares=batch_shares, expected_stages=st,
                      called=bool(run), chunk_events=run.chunk_events if run else None,
                      calls=run.calls if run else None)
    report["quality"] = _finite(q._asdict())
    report["record_blank_share"] = round(counts["blank"] / len(genes), 6)
    if q.flags:
        log(f"[seed] {genome_id}: {', '.join(q.flags)} ({q.n_blank}/{q.n_genes} of the proteins "
            f"the SEED route was asked about are blank)")
    if not n_fn:
        raise EmptyAnnotation(
            f"{genome_id}: {len(genes)} genes and no function string. A failed or empty call "
            f"looks exactly like this, so nothing is stored. Flags: {', '.join(q.flags) or '-'}")

    record = F.seed_record(genome_id, genes, organism_name=organism_name,
                           genetic_code=code, stages=st, server_url=client.url,
                           snapshot=snapshot)
    # seed_annotate's own additions; function_strings reads neither (its schema check ignores
    # keys it does not know, and the index stores only the fields it names)
    record["domain"] = check_domain(domain)
    record["route"] = ROUTE_A3N if not families else ROUTE_A3N + "+families"
    record["quality"] = report["quality"]
    record["origins"] = counts
    if name_note:
        record["organism_name_note"] = name_note
    if name_basis:
        record["organism_name_basis"] = str(name_basis)
    if any(v != "seed" for v in origin.values()):
        record["gene_origin"] = {i: o for i, o in sorted(origin.items()) if o != "seed"}
    if existing_source:
        record["existing_source"] = existing_source
    if borrowed:
        record["borrowed"] = {i: b.as_dict() for i, b in sorted(borrowed.items())}
        record["borrow_gate"] = (borrow.get("gate") or GATE)._asdict()
    if called:
        record["gene_calls"] = {"caller": "pyrodigal", "genetic_code": code,
                                "n_genes": len(called),
                                "contigs": sorted({g.contig for g in called})[:50]}
    path = F.write_record(record, records_dir, overwrite=overwrite)
    report.update(record=path, written=True, n_functions=len(record["fn"]),
                  n_rows_with_pgfam=record["n_rows_with_pgfam"])
    log(f"[seed] {genome_id}: {n_fn}/{len(genes)} genes named, {len(record['fn'])} distinct "
        f"strings -> {path}")
    return report


def _finite(obj):
    """The same structure with every non-finite float as None: a NaN would be written as the
    literal NaN, which is not JSON and which orjson (function_strings' reader) refuses."""
    if isinstance(obj, dict):
        return {k: _finite(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return type(obj)(_finite(v) for v in obj)
    if isinstance(obj, float) and (obj != obj or obj in (float("inf"), float("-inf"))):
        return None
    return obj


def record_origins(record):
    """{gene id: 'seed' | 'existing' | 'borrowed'} of a record this module wrote (every gene,
    the default filled in)."""
    marked = record.get("gene_origin") or {}
    return {i: marked.get(i, "seed" if g.get("function") else "blank")
            for i, g in (record.get("genes") or {}).items()}


def borrowed_features(record):
    """{gene id: Borrowed} of a record's borrowed functions ({} when none)."""
    return {i: Borrowed(**d) for i, d in (record.get("borrowed") or {}).items()}


# =========================================================================== CLI
def _load_proteins(args):
    if args.proteins:
        return {i: s for i, s in read_fasta(args.proteins)}, None
    if args.proteins_json:
        with open(args.proteins_json) as fh:
            return {str(k): str(v) for k, v in json.load(fh).items()}, None
    return None, read_fasta(args.contigs)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)

    a = sub.add_parser("annotate", help="annotate one genome and write its record")
    a.add_argument("--genome-id", required=True)
    src = a.add_mutually_exclusive_group(required=True)
    src.add_argument("--proteins", help="protein FASTA (header up to the first space = gene id)")
    src.add_argument("--proteins-json", help="{gene id: amino acids}")
    src.add_argument("--contigs", help="contig FASTA; genes are called with pyrodigal")
    a.add_argument("--name", help="the real organism name, genus first")
    a.add_argument("--gtdb-lineage", help="GTDB lineage; with --nearest-reference it chooses a name")
    a.add_argument("--nearest-reference", help="JSON of the nearest BV-BRC genome row, with the "
                                              "GTDB genus it sits in ('gtdb_genus')")
    a.add_argument("--allow-related-genus", action="store_true",
                   help="(--gtdb-lineage) send the nearest reference's name even when that "
                        "reference is in another GTDB genus; off by default (a related genus's "
                        "name was right for 9 of 18 checkable metabolic functions)")
    a.add_argument("--transliterate-name", action="store_true",
                   help="a name outside Latin-1, which the server cannot encode, is "
                        "transliterated and what was sent is recorded, instead of being refused")
    a.add_argument("--domain", help=f"one of {DOMAINS} (from the lineage when it is given)")
    a.add_argument("--genetic-code", type=int, required=True)
    a.add_argument("--families", action="store_true", help=f"also run {FAMILY_STAGE} (PGFams)")
    a.add_argument("--existing", help="JSON {gene id or protein sha256: function}: only the "
                                      "proteins it leaves blank are sent")
    a.add_argument("--existing-source", help="where those strings come from (required with it)")
    a.add_argument("--records-dir", required=True,
                   help="where the 'fv1-seed' record is written; NOT the BV-BRC record store")
    a.add_argument("--calls-dir", help="where raw responses are kept (makes a run resumable)")
    a.add_argument("--chunk", type=int, help="proteins per call (default: one call)")
    a.add_argument("--url", default=URL)
    a.add_argument("--timeout", type=int, default=TIMEOUT)
    a.add_argument("--retries", type=int, default=RETRIES)
    a.add_argument("--overwrite", action="store_true")
    a.add_argument("--dry-run", action="store_true", help="send nothing, write nothing")

    c = sub.add_parser("check", help="the blank-share post-check over records already written "
                                     "(exit 1 when any record is flagged)")
    c.add_argument("--records-dir", required=True, help="a directory of 'fv1-seed' records")
    c.add_argument("gids", nargs="*", help="default: every 'fv1-seed' record in the directory")

    args = ap.parse_args(argv)
    if args.cmd == "check":
        d = os.path.abspath(os.path.expanduser(args.records_dir))
        gids = args.gids or sorted(f[:-8] for f in os.listdir(d) if f.endswith(".json.gz"))
        recs = []
        for g in gids:
            with gzip.open(F.record_path(d, g), "rt") as fh:
                r = json.load(fh)
            if r.get("schema") == F.SCHEMA_SEED:
                recs.append(r)
        shares = [r["n_blank"] / r["n_rows"] for r in recs if r["n_rows"]]
        out = []
        for r in recs:
            # the blank-share flags again, now against the whole batch; the flags the annotation
            # run recorded (genus database, stages) are kept as they were: the events are gone
            q = check_quality(r["genome_id"], r["n_rows"], r["n_blank"], [], r["organism_name"],
                              batch_shares=shares, called=False)
            stored = tuple((r.get("quality") or {}).get("flags") or ())
            out.append({"genome_id": r["genome_id"], "n_genes": r["n_rows"],
                        "n_blank": r["n_blank"], "blank_share": round(q.blank_share, 4),
                        "organism_name": r["organism_name"],
                        "genus_database": (r.get("quality") or {}).get("genus_database"),
                        "flags": sorted(set(q.flags) | set(stored))})
        print(json.dumps({"records": len(out),
                          "blank_share_median": round(_median(shares), 4) if shares else None,
                          "flagged": [o for o in out if o["flags"]], "all": out}, indent=1))
        return 1 if any(o["flags"] for o in out) else 0

    proteins, contigs = _load_proteins(args)
    name, domain, basis = args.name, args.domain, None
    if not name:
        ref = json.loads(args.nearest_reference) if args.nearest_reference else None
        chosen = choose_name(args.gtdb_lineage, ref,
                             allow_related_genus=args.allow_related_genus)
        name, domain, basis = chosen.name, domain or chosen.domain, chosen.basis
        print(f"[seed] name {name!r} (genus {chosen.genus!r}, basis {chosen.basis}"
              + (f", flags {','.join(chosen.flags)}" if chosen.flags else "") + ")")
    client = SeedClient(args.url, timeout=args.timeout, retries=args.retries,
                        calls_dir=args.calls_dir)
    existing = None
    if args.existing:
        with open(args.existing) as fh:
            existing = json.load(fh)
    rep = annotate(args.genome_id, client=client, records_dir=args.records_dir,
                   proteins=proteins, contigs=contigs, organism_name=name, domain=domain,
                   genetic_code=args.genetic_code, families=args.families, existing=existing,
                   existing_source=args.existing_source, chunk=args.chunk,
                   dry_run=args.dry_run, overwrite=args.overwrite, name_basis=basis,
                   transliterate=args.transliterate_name)
    print(json.dumps({k: v for k, v in rep.items() if k != "calls"}, indent=1, default=str))
    return 0 if (rep["written"] or args.dry_run) else 1


if __name__ == "__main__":
    sys.exit(main())
