"""Offline tests for seed_annotate.py and genome_source.py: the route, the organism-name rules,
gene calling, the client's retries / resume / response checks, the records it writes (read back
through function_strings.FunctionStore), the fill mode, the blank-share post-check, and the
same-species borrowing backup of Andrew's decision (c) -- including that a genus donor and a
match below the gate are refused. No test reaches the SEED server: the client's transport is
replaced everywhere. The borrowing tests use the alignment and gate code of
~/prfba_funcvote/borrow/scripts/match.py (CPU backend) and are skipped where it is absent. Run:
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_seed_annotate.py
"""
import gzip
import json
import os
import sys
import urllib.error

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import function_strings as F  # noqa: E402
import genome_source as GS  # noqa: E402
import seed_annotate as SA  # noqa: E402

assert os.path.dirname(os.path.abspath(SA.__file__)) == ROOT
borrow_code = pytest.mark.skipif(
    not os.path.isfile(os.path.join(SA.BORROW_SCRIPTS, "match.py")),
    reason="the borrowing test's alignment code is not present")

NAME = "Collinsella sp. CLA-ER-H8"
GENUS_DB = "/opt/patric-common/data/NR/Collinsella.fasta.nr"
PHAGE_DB = "/opt/patric-common/data/phage_annotation/phage.nr/phage.fasta.nr"
# three real fv1 strings: one multi-function, one single, one hypothetical
FN = {"p1": "FMN adenylyltransferase (EC 2.7.7.2) / Riboflavin kinase (EC 2.7.1.26)",
      "p2": "DNA polymerase I (EC 2.7.7.7)",
      "p3": "hypothetical protein"}
AA = {"p1": "MKAIYNLSDFDFSHQGKVVTIGNFDGVHRGHQALLNEAVKQAQ",
      "p2": "MVQIPQNPLILVDGSSYLYRAYHAFPPLTNSAGEPTGAMYGVL",
      "p3": "MSDNQEKAWQFLSQNLDTDVIGKFLDAVNHNPDFFSKLSEQQR",
      "p4": "MTTFKEVLQSPLFNELSKNVAHSIVETFPDAEVSHDFRAWCDD"}


def events(genus_db=GENUS_DB, kmer_v1=True, null_to_hyp=True):
    """analysis_events in the shape the server returns them (route A3n of the venue pilot).
    genus_db None is what a placeholder name produces: the similarity stage reports no
    database and every gene the k-mer stages left blank stays blank."""
    out = [{"tool_name": "kmer_search", "parameters": ["-a", "-g", 200]}]
    if kmer_v1:
        out.append({"tool_name": "KmerAnnotationByFigfam", "parameters": ["annotate_null_only=1"]})
    out.append({"tool_name": "annotate_proteins_similarity", "parameters": [["all", PHAGE_DB]]})
    out.append({"tool_name": "annotate_proteins_similarity",
                "parameters": [["Collinsella", genus_db]] if genus_db else []})
    if null_to_hyp:
        out.append({"tool_name": "annotate_null_to_hypothetical", "parameters": []})
    return out


class FakeServer:
    """A transport for SeedClient: it names each protein from `functions` (by gene id), keeps
    every call it was given, and can be told to fail the first `fail` attempts.

    The client sends neutral ids ('p1', 'p2', ... per call) instead of ours, so the server is
    answered BY PROTEIN: `proteins` ({gene id: amino acids}, the AA of this module by default)
    maps what arrives back to the gene id `functions` is keyed on. A test whose proteins are not
    in AA passes its own map."""

    def __init__(self, functions=None, *, fail=0, error=None, families=None, evts=None,
                 drop=(), duplicate=None, proteins=None):
        self.functions = FN if functions is None else functions
        self.by_aa = {SA.clean_protein(v): k for k, v in (proteins or AA).items()}
        self.fail, self.error = fail, error or RuntimeError("server busy")
        self.families, self.evts = families or {}, evts
        self.drop, self.duplicate = set(drop), duplicate
        self.calls, self.attempts = [], 0

    def __call__(self, url, method, params, timeout):
        self.attempts += 1
        if self.attempts <= self.fail:
            raise self.error
        genome, opts = params[0], params[1]
        ours = [self.by_aa[f["protein_translation"]] for f in genome["features"]]
        self.calls.append({"url": url, "method": method, "genome": genome,
                           "stages": opts["stages"], "ids": ours,
                           "wire_ids": [f["id"] for f in genome["features"]]})
        feats = []
        for f, mine in zip(genome["features"], ours):
            if mine in self.drop:
                continue
            out = {"id": f["id"], "function": self.functions.get(mine)}
            fam = self.families.get(mine)
            if fam:
                out["family_assignments"] = [["PGFAM", fam, out["function"], "rel", 1]]
            feats.append(out)
            if self.duplicate == mine:
                feats.append(dict(out))
        return [{"id": genome["id"], "features": feats,
                 "analysis_events": events() if self.evts is None else self.evts}]


def client(tmp_path, server, **kw):
    return SA.SeedClient("https://seed.test/services/genome_annotation", transport=server,
                         calls_dir=str(tmp_path / "calls"), log=lambda *a: None,
                         sleep=lambda s: None, **kw)


def store(d):
    """A FunctionStore over one directory with a private index (nothing shared between tests)."""
    return F.FunctionStore([str(d)], index=None, log=lambda *a: None)


# =========================================================================== the route
def test_the_route_is_the_pilots_a3n():
    st = SA.stages()
    assert [s["name"] for s in st] == [
        "annotate_proteins_kmer_v2", "annotate_proteins_kmer_v1", "annotate_proteins_phage",
        "annotate_proteins_similarity", "annotate_null_to_hypothetical"]
    assert st[1]["kmer_v1_parameters"] == st[2]["phage_parameters"] == \
        st[3]["similarity_parameters"] == {"annotate_null_only": 1}
    assert st[0]["kmer_v2_parameters"] == {}


def test_families_stage_is_optional_and_comes_before_the_hypothetical_stage():
    st = SA.stages(families=True)
    assert [s["name"] for s in st[-2:]] == [F.FAMILY_STAGE, "annotate_null_to_hypothetical"]
    assert SA.FAMILY_STAGE not in [s["name"] for s in SA.stages()]
    assert [s["name"] for s in SA.stages(kmer_v1=False)] == [
        "annotate_proteins_kmer_v2", "annotate_proteins_phage", "annotate_proteins_similarity",
        "annotate_null_to_hypothetical"]


def test_the_stage_parameters_are_copies():
    a, b = SA.stages(), SA.stages()
    a[1]["kmer_v1_parameters"]["annotate_null_only"] = 0
    assert b[1]["kmer_v1_parameters"] == {"annotate_null_only": 1}


# =========================================================================== the organism name
@pytest.mark.parametrize("name", ["", "   ", "pilot genome", "Pilot Genome", "unknown",
                                  "metagenome", "bin", "UBA1234 sp002", "CAG-83 sp900",
                                  "JAAXXX01 sp1", "2-02-FULL-50-16a sp1", "x", "123.45"])
def test_a_placeholder_name_is_refused(name):
    assert SA.name_problem(name)
    with pytest.raises(SA.PlaceholderName) as ei:
        SA.check_name(name)
    assert "choose_name" in str(ei.value)


@pytest.mark.parametrize("name", [NAME, "Escherichia coli K-12", "uncultured Melioribacter sp.",
                                  "Candidatus Aurora vandensis strain LV9",
                                  "Leptospirillum ferriphilum"])
def test_a_real_name_passes(name):
    assert SA.name_problem(name) is None
    assert SA.check_name(f"  {name} ") == name


def test_choose_name_takes_the_gtdb_species_when_its_genus_is_real():
    c = SA.choose_name("d__Bacteria;p__Actinomycetota;g__Collinsella;s__Collinsella aerofaciens")
    assert (c.name, c.genus, c.basis, c.domain) == ("Collinsella aerofaciens", "Collinsella",
                                                    "gtdb_species", "Bacteria")
    assert not c.weak_genus
    g = SA.choose_name({"domain": "Archaea", "genus": "Methanolobus"})
    assert (g.name, g.basis, g.domain) == ("Methanolobus", "gtdb_genus", "Archaea")


def test_choose_name_unsplits_a_gtdb_genus_because_the_database_is_the_unsplit_name():
    c = SA.choose_name("d__Bacteria;g__Leptospirillum_A;s__Leptospirillum_A ferriphilum")
    assert (c.name, c.genus, c.basis, c.gtdb_genus) == (
        "Leptospirillum ferriphilum", "Leptospirillum", "gtdb_unsplit", "Leptospirillum_A")


def test_choose_name_falls_back_to_the_nearest_reference_of_the_same_gtdb_genus():
    """Rule 4: the reference's own name, but only when that reference sits in THIS genome's GTDB
    genus (Andrew, 2026-12-22) -- then its genus is this genome's genus under another name."""
    ref = {"genome_id": "1495066.10", "genome_name": "Pseudomonas capeferrum X",
           "gtdb_genus": "UBA1234"}
    c = SA.choose_name("d__Bacteria;g__UBA1234;s__UBA1234 sp002", ref)
    assert (c.name, c.genus, c.basis, c.gtdb_genus) == (
        "Pseudomonas capeferrum X", "Pseudomonas", "reference", "UBA1234")
    assert c.same_gtdb_genus is True and c.flags == ()
    # the reference may carry a lineage instead of the genus alone, and the rank prefix is ignored
    for key, val in (("gtdb_lineage", "d__Bacteria;g__UBA1234;s__UBA1234 sp900"),
                     ("gtdb_taxonomy", {"genus": "UBA1234"}), ("gtdb_genus", "g__uba1234")):
        got = SA.choose_name("d__Bacteria;g__UBA1234;s__UBA1234 sp002",
                             {k: v for k, v in [("genome_id", "1495066.10"),
                                                ("genome_name", "Pseudomonas capeferrum X"),
                                                (key, val)]})
        assert (got.name, got.basis, got.same_gtdb_genus) == ("Pseudomonas capeferrum X",
                                                              "reference", True)


@pytest.mark.parametrize("ref_extra,ref_genus", [
    ({}, None),                                                  # the reference names no genus
    ({"gtdb_genus": "UBA9999"}, "UBA9999"),                      # another placeholder genus
    ({"gtdb_lineage": "d__Bacteria;g__Pseudomonas"}, "Pseudomonas"),
])
def test_a_reference_from_another_or_an_unrecorded_gtdb_genus_chooses_no_name(ref_extra,
                                                                              ref_genus):
    """A merely related genus's name was right for 9 of 18 checkable metabolic functions, so it
    is not used by itself: no name is chosen, and the refusal names the flag and the opt-in."""
    ref = {"genome_id": "1495066.10", "genome_name": "Pseudomonas capeferrum X", **ref_extra}
    with pytest.raises(SA.PlaceholderName) as ei:
        SA.choose_name("d__Bacteria;g__UBA1234;s__UBA1234 sp002", ref)
    assert ei.value.flags == ("genus_database_missing",)
    assert ei.value.related_name == "Pseudomonas capeferrum X"
    assert ei.value.related_genus == ref_genus
    assert "allow_related_genus" in str(ei.value) and "9 of 18" in str(ei.value)
    # the caller may still opt in, and the name is then marked as what it is
    c = SA.choose_name("d__Bacteria;g__UBA1234;s__UBA1234 sp002", ref, allow_related_genus=True)
    assert (c.name, c.basis, c.flags) == ("Pseudomonas capeferrum X",
                                          "reference_related_genus", ("related_genus_name",))
    assert c.same_gtdb_genus is (False if ref_genus else None)


def test_a_reference_is_not_consulted_at_all_when_the_gtdb_genus_is_real():
    """Rules 1-3 do not look at the reference, so its GTDB genus is not needed there."""
    c = SA.choose_name("d__Bacteria;g__Collinsella;s__Collinsella aerofaciens",
                       {"genome_id": "x", "genome_name": "Pseudomonas capeferrum X"})
    assert (c.basis, c.name, c.same_gtdb_genus) == ("gtdb_species", "Collinsella aerofaciens",
                                                    None)


def test_choose_name_raises_when_nothing_gives_a_genus():
    with pytest.raises(SA.PlaceholderName) as ei:
        SA.choose_name("d__Bacteria;g__UBA1234;s__UBA1234 sp002")
    assert "nearest BV-BRC reference" in str(ei.value)
    with pytest.raises(SA.PlaceholderName):
        SA.choose_name("d__Bacteria;g__UBA1234", {"genome_name": "pilot genome"})
    with pytest.raises(SA.PlaceholderName):          # no domain to send
        SA.choose_name("g__Collinsella;s__Collinsella aerofaciens")


def test_a_weak_genus_is_allowed_but_marked():
    c = SA.choose_name("d__Bacteria;g__UBA1234;s__UBA1234 sp002",
                       {"genome_name": "uncultured Melioribacter sp. binchicken",
                        "gtdb_genus": "UBA1234"})
    assert c.weak_genus and c.genus == "uncultured" and c.basis == "reference"


# =========================================================================== Latin-1 names
#: the server encodes the name as Latin-1, so a first word outside it makes the call fail
NON_LATIN1 = "Cl\u0101dophora zh\u00f1\u4e2d sp. 1"


def test_a_first_word_outside_latin1_is_refused():
    assert SA._non_latin1(NON_LATIN1) == ["\u0101", "\u4e2d"]
    why = SA.name_problem(NON_LATIN1)
    assert why and "Latin-1" in why
    with pytest.raises(SA.PlaceholderName) as ei:
        SA.check_name(NON_LATIN1)
    assert "transliterate=True" in str(ei.value)
    # only the FIRST token decides, as everywhere else: a Latin-1 genus passes
    assert SA.name_problem("Escherichia zh\u4e2d") is None


def test_transliteration_is_the_alternative_and_is_recorded():
    sent, note = SA.transliterate_name(NON_LATIN1)
    assert sent == "Cladophora zhn sp. 1" and not SA._non_latin1(sent)
    assert note["given"] == NON_LATIN1 and note["sent"] == sent
    assert note["outside_latin1"] == ["\u0101", "\u4e2d"] and "NFKD" in note["rule"]
    assert SA.transliterate_name(NAME) == (NAME, None)         # Latin-1 already: nothing to say
    assert SA.prepare_name(NAME) == (NAME, None)
    assert SA.prepare_name(NAME, transliterate=True) == (NAME, None)
    got, note2 = SA.prepare_name(NON_LATIN1, transliterate=True)
    assert got == sent and note2 == note
    with pytest.raises(SA.PlaceholderName):                    # strict by default
        SA.prepare_name(NON_LATIN1)
    for bad in ("UBA1234 sp002", "", "metagenome"):            # transliteration is not an escape
        with pytest.raises(SA.PlaceholderName):
            SA.prepare_name(bad, transliterate=True)


def test_annotate_sends_and_records_the_name_it_was_allowed_to_send(tmp_path):
    srv = FakeServer()
    with pytest.raises(SA.PlaceholderName):
        _annotate(tmp_path, srv, organism_name=NON_LATIN1)
    assert srv.calls == []                                     # nothing was sent
    rep, _recs = _annotate(tmp_path, srv, organism_name=NON_LATIN1, transliterate=True,
                           name_basis="reference_related_genus")
    assert rep["organism_name"] == "Cladophora zhn sp. 1"
    assert srv.calls[0]["genome"]["scientific_name"] == rep["organism_name"]
    assert rep["organism_name_note"]["given"] == NON_LATIN1
    with gzip.open(rep["record"], "rt") as fh:
        rec = json.load(fh)
    assert rec["organism_name"] == "Cladophora zhn sp. 1"
    assert rec["organism_name_note"]["sent"] == "Cladophora zhn sp. 1"
    assert rec["organism_name_basis"] == "reference_related_genus"
    F.validate_record(rec, "mag_bin.1")


def test_a_species_name_that_is_not_the_genus_is_not_used():
    """The similarity stage keys on the FIRST token, so 'uncultured Melioribacter sp.' in the
    species field would send it to the catch-all database; the genus itself is the better name."""
    c = SA.choose_name("d__Bacteria;g__Melioribacter;s__uncultured Melioribacter sp.")
    assert (c.name, c.genus, c.basis, c.weak_genus) == ("Melioribacter", "Melioribacter",
                                                        "gtdb_genus", False)


@pytest.mark.parametrize("bad", ["", None, "bacteria?", "Viruses"])
def test_the_domain_is_checked(bad):
    with pytest.raises(SA.PlaceholderName):
        SA.check_domain(bad)
    assert SA.check_domain("bacteria") == "Bacteria"


@pytest.mark.parametrize("bad", [None, "11", 11.0, True, 0, 34])
def test_the_genetic_code_is_required_and_checked(bad):
    with pytest.raises(ValueError):
        SA.check_genetic_code(bad)
    assert SA.check_genetic_code(4) == 4


# =========================================================================== gene calling
def _orf(aa_len, seed=1):
    """A coding sequence: ATG, aa_len sense codons chosen deterministically, then TAA."""
    codons = ["GCT", "TTC", "GGT", "ATC", "AAA", "CTG", "ATG", "CCG", "CAG", "CGT", "TCT", "ACT",
              "GTT", "TGG", "TAC", "GAA", "GAC", "AAC", "CAC", "TGC"]
    return "ATG" + "".join(codons[(i * 7 + seed) % len(codons)] for i in range(aa_len)) + "TAA"


def _readthrough(n_orfs=60, aa_len=250, seed=3):
    """A contig of ORFs with an in-frame TGA every 30 codons: under code 11 they end there,
    under code 4 (Mollicutes) TGA is tryptophan and each ORF is one long gene."""
    import random
    rng = random.Random(seed)
    codons = ["GCT", "TTC", "GGT", "ATC", "AAA", "CTG", "ATG", "CCG", "CAG", "CGT", "TCT", "ACT",
              "GTT", "TGG", "TAC", "GAA", "GAC", "AAC", "CAC", "TGC", "AAT", "ATT", "TTA", "TTG",
              "GAT"]
    orf = lambda: "ATG" + "".join("TGA" if (i and i % 30 == 0) else rng.choice(codons)
                                  for i in range(aa_len)) + "TAA"
    return "".join("TTAGGAGGTAATTT" + orf() + "ATTTT" for _ in range(n_orfs))


def test_call_genes_uses_the_code_and_the_genomes_own_ids():
    dna = "".join("TT" + _orf(120, i) + "AA" for i in range(6))
    genes = SA.call_genes([("c1", dna)], 11, genome_id="mag_bin.1")
    assert genes and all(g.id.startswith("mag_bin.1.peg.") for g in genes)
    assert all(g.contig == "c1" and g.aa and "*" not in g.aa for g in genes)
    assert [g.id for g in genes] == [f"mag_bin.1.peg.{i + 1}" for i in range(len(genes))]
    with pytest.raises(ValueError):
        SA.call_genes([], 11)
    with pytest.raises(ValueError):
        SA.call_genes([("c1", dna)], "11")


@pytest.mark.parametrize("n_orfs,trained", [(140, True), (3, False)])
def test_the_genetic_code_asked_for_is_the_one_used(n_orfs, trained):
    """Code 4 must change the calls both ways: trained on the genome itself (>= 100 kb) and in
    metagenomic mode, where only the models of that code may be offered -- Prodigal's bins each
    carry their own code and the best-scoring one would otherwise win whatever was asked."""
    dna = _readthrough(n_orfs)
    assert (len(dna) >= SA.META_MIN_BP) is trained
    g11 = SA.call_genes([("c1", dna)], 11, genome_id="m.1")
    g4 = SA.call_genes([("c1", dna)], 4, genome_id="m.1")
    assert max(len(x.aa) for x in g4) > max(len(x.aa) for x in g11) + 50
    assert sum(x.aa.count("W") for x in g4) > 5 * sum(x.aa.count("W") for x in g11)


def test_a_code_with_no_metagenomic_model_raises_rather_than_using_another():
    with pytest.raises(ValueError) as ei:
        SA.call_genes([("c1", _readthrough(3))], 25, genome_id="m.1")
    assert "no metagenomic model" in str(ei.value)


def test_read_fasta_refuses_a_repeated_or_empty_id(tmp_path):
    p = tmp_path / "p.faa"
    p.write_text(">g1 x\nMKV\n>g1\nMTT\n")
    with pytest.raises(ValueError) as ei:
        SA.read_fasta(str(p))
    assert "repeated" in str(ei.value)
    (tmp_path / "q.faa").write_text(">\nMKV\n")
    with pytest.raises(ValueError):
        SA.read_fasta(str(tmp_path / "q.faa"))
    (tmp_path / "r.faa").write_text(">g1 x\nMKV\n>g2\nMTT\n")
    assert SA.read_fasta(str(tmp_path / "r.faa")) == [("g1", "MKV"), ("g2", "MTT")]


def test_clean_protein_is_the_borrowing_tests_rule():
    assert SA.clean_protein("mkv*") == "MKV"
    assert SA.clean_protein("MK-J1") == "MKXXX"


# =========================================================================== the client
def test_run_sends_the_route_the_name_and_the_code(tmp_path):
    srv = FakeServer()
    run = client(tmp_path, srv).run("mag_bin.1", AA, organism_name=NAME, domain="Bacteria",
                                    genetic_code=11)
    sent = srv.calls[0]
    assert sent["method"] == SA.METHOD
    assert sent["genome"]["scientific_name"] == NAME and sent["genome"]["domain"] == "Bacteria"
    assert sent["genome"]["genetic_code"] == 11
    assert [f["type"] for f in sent["genome"]["features"]] == ["CDS"] * 4
    assert sent["stages"] == SA.stages()
    assert [g["id"] for g in run.genes] == list(AA)
    assert run.n_sent == 4 and run.n_blank == 1 and run.blank_share == 0.25
    assert run.genes[0]["function"] == FN["p1"]              # whole string, never split
    assert SA.genus_database(run.events, NAME) == GENUS_DB


def test_run_refuses_a_placeholder_name_before_sending(tmp_path):
    srv = FakeServer()
    with pytest.raises(SA.PlaceholderName):
        client(tmp_path, srv).run("mag_bin.1", AA, organism_name="pilot genome",
                                  domain="Bacteria", genetic_code=11)
    assert srv.calls == []


def test_run_retries_with_backoff_then_succeeds(tmp_path):
    srv = FakeServer(fail=2)
    waits = []
    cl = SA.SeedClient("https://seed.test/x", transport=srv, calls_dir=str(tmp_path),
                       log=lambda *a: None, sleep=waits.append, backoff=15)
    run = cl.run("mag_bin.1", AA, organism_name=NAME, domain="Bacteria", genetic_code=11)
    assert run.attempts == 3 and waits == [15, 30]
    assert cl.stats["attempts"] == 3 and cl.stats["calls"] == 1


def test_run_gives_up_and_writes_nothing(tmp_path):
    srv = FakeServer(fail=99)
    cl = client(tmp_path, srv, retries=3)
    with pytest.raises(SA.SeedCallFailed) as ei:
        cl.run("mag_bin.1", AA, organism_name=NAME, domain="Bacteria", genetic_code=11)
    assert "3 attempt" in str(ei.value) and cl.stats["failed"] == 1
    assert not os.listdir(str(tmp_path / "calls"))


def test_a_bad_request_is_not_retried(tmp_path):
    err = urllib.error.HTTPError("u", 400, "Bad Request", {}, None)
    srv = FakeServer(fail=99, error=err)
    cl = client(tmp_path, srv, retries=5)
    with pytest.raises(SA.SeedCallFailed):
        cl.run("mag_bin.1", AA, organism_name=NAME, domain="Bacteria", genetic_code=11)
    assert srv.attempts == 1


def test_a_response_must_return_every_protein_exactly_once(tmp_path):
    for srv in (FakeServer(drop=["p2"]), FakeServer(duplicate="p1")):
        with pytest.raises(SA.ResponseMismatch):
            client(tmp_path, srv).run("mag_bin.1", AA, organism_name=NAME, domain="Bacteria",
                                      genetic_code=11)
    assert not os.listdir(str(tmp_path / "calls"))           # a bad response is never cached


def test_an_unknown_family_type_raises(tmp_path):
    bad = FakeServer()

    def transport(url, method, params, timeout):
        out = FakeServer.__call__(bad, url, method, params, timeout)
        out[0]["features"][0]["family_assignments"] = [["XFAM", "X_1", "", "", 1]]
        return out
    with pytest.raises(SA.ResponseMismatch):
        client(tmp_path, transport).run("mag_bin.1", AA, organism_name=NAME, domain="Bacteria",
                                        genetic_code=11)


def test_our_gene_ids_never_leave_the_machine(tmp_path):
    """A MAG's genome and gene ids name its sample and project, and the service is public: the
    request carries neutral ids and the answer is mapped back."""
    srv = FakeServer(proteins={f"SF2_A_H2O_bin.27.peg.{i + 1}": aa
                               for i, aa in enumerate(AA.values())},
                     functions={"SF2_A_H2O_bin.27.peg.1": FN["p1"]})
    prot = {f"SF2_A_H2O_bin.27.peg.{i + 1}": aa for i, aa in enumerate(AA.values())}
    run = client(tmp_path, srv).run("SF2_A_H2O_bin.27", prot, organism_name=NAME,
                                    domain="Bacteria", genetic_code=11)
    sent = srv.calls[0]["genome"]
    blob = json.dumps(sent)
    assert "SF2" not in blob and "bin.27" not in blob and sent["id"] == "genome"
    assert srv.calls[0]["wire_ids"] == ["p1", "p2", "p3", "p4"]
    assert [g["id"] for g in run.genes] == list(prot)              # mapped back
    assert run.genes[0]["function"] == FN["p1"]


def test_an_all_blank_call_is_not_cached_and_is_flagged(tmp_path):
    """A call that names nothing looks exactly like a failed one, so a big all-blank response is
    neither kept for a rerun nor passed off as an annotation."""
    many = {f"g{i}": AA["p4"][:20] + "K" * (i % 7) + AA["p4"][20:] for i in range(60)}
    srv = FakeServer(functions={}, proteins=many)
    cl = client(tmp_path, srv)
    run = cl.run("mag_bin.1", many, organism_name=NAME, domain="Bacteria", genetic_code=11)
    assert run.n_blank == 60 and not os.listdir(str(tmp_path / "calls"))
    assert run.calls[0]["all_blank"] and run.calls[0]["path"] is None
    q = SA.check_quality("mag_bin.1", 60, 60, events(), NAME, calls=run.calls)
    assert "all_blank_call" in q.flags and "no_functions" in q.flags
    cl.run("mag_bin.1", many, organism_name=NAME, domain="Bacteria", genetic_code=11)
    assert len(srv.calls) == 2                                    # a rerun asks again


def test_one_bad_chunk_is_not_covered_by_the_good_ones(tmp_path):
    """With the events of all the chunks merged, a chunk whose similarity stage searched no
    database disappears behind the others; they are read per call."""
    good, bad = events(), events(genus_db=None)
    q = SA.check_quality("g", 100, 5, good + bad, NAME, chunk_events=[good, bad],
                         expected_stages=SA.stages())
    assert q.flags == ("genus_database_missing",) and q.genus_database is None
    assert SA.check_quality("g", 100, 5, good + bad, NAME, expected_stages=SA.stages()).ok
    half = SA.check_quality("g", 100, 5, good + events(kmer_v1=False), NAME,
                            chunk_events=[good, events(kmer_v1=False)],
                            expected_stages=SA.stages())
    assert "stage_no_event: annotate_proteins_kmer_v1" in half.flags


def test_a_batch_of_similar_shares_still_has_a_limit():
    """With a MAD of zero the outlier test would never fire, however far out the genome is."""
    batch = [0.05] * 6 + [0.9]
    assert "blank_share_outlier" in SA.check_quality("g", 100, 90, events(), NAME,
                                                     batch_shares=batch).flags
    assert SA.check_quality("g", 100, 5, events(), NAME, batch_shares=batch).ok


@pytest.mark.parametrize("store", range(2))
def test_the_record_is_not_written_into_the_bvbrc_store(tmp_path, store):
    srv = FakeServer()
    with pytest.raises(ValueError) as ei:
        SA.annotate("mag_bin.1", client=client(tmp_path, srv), records_dir=SA.BVBRC_STORES[store],
                    proteins=AA, organism_name=NAME, domain="Bacteria", genetic_code=11,
                    log=lambda *a: None)
    assert "BV-BRC record store" in str(ei.value) and srv.calls == []


def test_chunking_splits_the_call_and_keeps_the_order(tmp_path):
    srv = FakeServer()
    run = client(tmp_path, srv).run("mag_bin.1", AA, organism_name=NAME, domain="Bacteria",
                                    genetic_code=11, chunk=3)
    assert [c["ids"] for c in srv.calls] == [["p1", "p2", "p3"], ["p4"]]
    assert [g["id"] for g in run.genes] == list(AA) and len(run.calls) == 2


def test_a_run_resumes_from_the_cached_calls(tmp_path):
    srv = FakeServer()
    cl = client(tmp_path, srv)
    kw = dict(organism_name=NAME, domain="Bacteria", genetic_code=11, chunk=3)
    first = cl.run("mag_bin.1", AA, **kw)
    assert len(srv.calls) == 2
    assert [c["wire_ids"] for c in srv.calls] == [["p1", "p2", "p3"], ["p1"]]   # neutral, per call
    again = SA.SeedClient("https://seed.test/services/genome_annotation", transport=srv,
                          calls_dir=str(tmp_path / "calls"), log=lambda *a: None)
    second = again.run("mag_bin.1", AA, **kw)
    assert len(srv.calls) == 2                               # nothing was sent again
    assert [g["function"] for g in second.genes] == [g["function"] for g in first.genes]
    assert all(c["reused"] for c in second.calls) and again.stats["reused"] == 2


@pytest.mark.parametrize("change", ["name", "code", "families", "protein", "domain"])
def test_a_changed_call_is_not_taken_from_the_cache(tmp_path, change):
    srv = FakeServer()
    cl = client(tmp_path, srv)
    kw = dict(organism_name=NAME, domain="Bacteria", genetic_code=11)
    cl.run("mag_bin.1", AA, **kw)
    prot = dict(AA)
    if change == "name":
        kw["organism_name"] = "Collinsella aerofaciens"
    elif change == "code":
        kw["genetic_code"] = 4
    elif change == "families":
        kw["families"] = True
    elif change == "domain":
        kw["domain"] = "Archaea"
    else:
        prot["p1"] = AA["p1"] + "KK"
    srv.by_aa = {SA.clean_protein(v): k for k, v in prot.items()}
    cl.run("mag_bin.1", prot, **kw)
    assert len(srv.calls) == 2


def test_proteins_are_checked_before_anything_is_sent(tmp_path):
    srv = FakeServer()
    cl = client(tmp_path, srv)
    kw = dict(organism_name=NAME, domain="Bacteria", genetic_code=11)
    with pytest.raises(ValueError):
        cl.run("mag_bin.1", {}, **kw)
    with pytest.raises(ValueError):
        cl.run("mag_bin.1", {"p1": ""}, **kw)
    assert srv.calls == []


# =========================================================================== records
def _annotate(tmp_path, srv, **kw):
    recs = tmp_path / "records"
    recs.mkdir(exist_ok=True)
    kw.setdefault("proteins", AA)
    kw.setdefault("organism_name", NAME)
    kw.setdefault("domain", "Bacteria")
    kw.setdefault("genetic_code", 11)
    return SA.annotate("mag_bin.1", client=client(tmp_path, srv), records_dir=str(recs),
                       log=lambda *a: None, **kw), recs


def test_the_record_is_a_function_store_seed_record(tmp_path):
    rep, recs = _annotate(tmp_path, FakeServer())
    assert rep["written"] and rep["record"] == str(recs / "mag_bin.1.json.gz")
    with gzip.open(rep["record"], "rt") as fh:
        rec = json.load(fh)
    F.validate_record(rec, "mag_bin.1")
    assert rec["schema"] == F.SCHEMA_SEED and rec["source"] == "seed"
    assert rec["organism_name"] == NAME and rec["genetic_code"] == 11 and rec["domain"] == "Bacteria"
    assert rec["stages"] == SA.stages() and rec["pgfams_available"] is False
    assert rec["n_rows"] == 4 and rec["n_blank"] == 1 and rec["n_rows_with_product"] == 3
    assert set(rec["fn"]) == set(FN.values())
    assert rec["genes"]["p3"]["sha256"] == F.protein_sha256(AA["p3"])
    assert rec["origins"] == {"seed": 3, "existing": 0, "borrowed": 0, "blank": 1}
    st = store(recs)
    assert st.keys("mag_bin.1", "string") == frozenset(FN.values())
    roles = st.keys("mag_bin.1", "role")
    assert "fmnadenylyltransferaseec2772" in roles and "riboflavinkinaseec27126" in roles
    assert len(roles) == 4                                   # p1 splits into two single functions
    with pytest.raises(F.KeyUnavailable):                    # 'has no PGFam' is not 'not computed'
        st.keys("mag_bin.1", "pgfam")
    assert st.provenance("mag_bin.1")["source"] == "seed"
    assert st.source("mag_bin.1", "riboflavinkinaseec27126", "role").function == FN["p1"]


def test_pgfams_are_stored_only_when_the_family_stage_ran(tmp_path):
    srv = FakeServer(families={"p1": "PGF_00000001", "p2": "PGF_00000002"})
    rep, recs = _annotate(tmp_path, srv, families=True)
    with gzip.open(rep["record"], "rt") as fh:
        rec = json.load(fh)
    assert rec["pgfams_available"] and rec["pgfams_all"] == ["PGF_00000001", "PGF_00000002"]
    assert rec["n_rows_with_pgfam"] == 2
    assert store(recs).keys("mag_bin.1", "pgfam") == {"PGF_00000001", "PGF_00000002"}


def test_a_family_without_the_family_stage_is_refused(tmp_path):
    srv = FakeServer(families={"p1": "PGF_00000001"})
    with pytest.raises(ValueError) as ei:
        _annotate(tmp_path, srv)                             # families=False: the stage is absent
    assert F.FAMILY_STAGE in str(ei.value)


def test_an_all_blank_annotation_is_not_stored(tmp_path):
    srv = FakeServer(functions={})
    with pytest.raises(SA.EmptyAnnotation) as ei:
        _annotate(tmp_path, srv)
    assert "nothing is stored" in str(ei.value)
    assert not os.listdir(str(tmp_path / "records"))


def test_a_record_is_not_replaced_unless_asked(tmp_path):
    rep, recs = _annotate(tmp_path, FakeServer())
    with pytest.raises(FileExistsError):
        _annotate(tmp_path, FakeServer())
    rep2, _ = _annotate(tmp_path, FakeServer(), overwrite=True)
    assert rep2["record"] == rep["record"]


def test_a_dry_run_sends_nothing_and_writes_nothing(tmp_path):
    srv = FakeServer()
    rep, recs = _annotate(tmp_path, srv, dry_run=True)
    assert srv.calls == [] and not os.listdir(str(recs))
    assert rep["dry_run"] and not rep["written"] and rep["n_sent"] == 4
    assert rep["would_write"].endswith("mag_bin.1.json.gz")
    assert rep["quality"]["flags"] == ()                     # no events to judge: no flags
    assert not os.listdir(str(tmp_path / "calls"))


def test_genes_called_from_contigs_are_annotated_and_recorded(tmp_path):
    dna = "".join("TT" + _orf(120, i) + "AA" for i in range(4))
    genes = SA.call_genes([("c1", dna)], 11, genome_id="mag_bin.1")
    srv = FakeServer(functions={g.id: FN["p2"] for g in genes},
                     proteins={g.id: g.aa for g in genes})
    rep, recs = _annotate(tmp_path, srv, proteins=None, contigs=[("c1", dna)])
    with gzip.open(rep["record"], "rt") as fh:
        rec = json.load(fh)
    assert rep["called_genes"] == len(genes) == rec["n_rows"]
    assert rec["gene_calls"]["caller"] == "pyrodigal" and rec["gene_calls"]["genetic_code"] == 11
    assert all(k.startswith("mag_bin.1.peg.") for k in rec["genes"])
    assert GS.is_own_feature_id(next(iter(rec["genes"])), "mag_bin.1", "seed")


def test_either_proteins_or_contigs(tmp_path):
    with pytest.raises(ValueError):
        _annotate(tmp_path, FakeServer(), proteins=None)
    with pytest.raises(ValueError):
        _annotate(tmp_path, FakeServer(), contigs=[("c1", "ATG")])


def test_a_bvbrc_style_id_is_refused_for_our_own_genomes():
    assert SA.check_record_id("1.1") == "1.1"                # re-annotating a BV-BRC genome
    assert SA.check_record_id("mag_bin.1") == "mag_bin.1"
    with pytest.raises(GS.GenomeSourceError):
        SA.check_record_id("fig|1.1")


# =========================================================================== fill mode
def test_fill_mode_sends_only_the_blank_proteins(tmp_path):
    srv = FakeServer(functions={"p3": FN["p3"], "p4": "Mobile element protein"})
    existing = {"p1": FN["p1"], F.protein_sha256(AA["p2"]): FN["p2"], "p3": "  ",
                "gone": "Nothing of ours"}
    rep, recs = _annotate(tmp_path, srv, existing=existing,
                          existing_source="rast_vault_2026-12")
    assert [c["ids"] for c in srv.calls] == [["p3", "p4"]]   # p1 by id, p2 by protein sha256
    assert rep["n_existing"] == 2 and rep["n_sent"] == 2 and rep["n_existing_unused"] == 1
    assert rep["origins"] == {"seed": 2, "existing": 2, "borrowed": 0, "blank": 0}
    with gzip.open(rep["record"], "rt") as fh:
        rec = json.load(fh)
    assert rec["existing_source"] == "rast_vault_2026-12"
    assert rec["gene_origin"] == {"p1": "existing", "p2": "existing"}
    assert SA.record_origins(rec) == {"p1": "existing", "p2": "existing", "p3": "seed",
                                      "p4": "seed"}
    assert set(rec["fn"]) == {FN["p1"], FN["p2"], FN["p3"], "Mobile element protein"}


def test_a_fingerprint_over_the_raw_sequence_still_matches(tmp_path):
    """The RAST vault hashes the sequence as it came; clean_protein rewrites U (selenocysteine,
    21 of the pilot's proteins) as X, so a fill keyed on the raw hash must still be found."""
    prot = {"p1": AA["p1"][:20] + "U" + AA["p1"][21:]}
    srv = FakeServer(functions={}, proteins=prot)
    rep, recs = _annotate(tmp_path, srv, proteins=prot,
                          existing={F.protein_sha256(prot["p1"]): FN["p2"]},
                          existing_source="rast_vault_2026-12")
    assert srv.calls == [] and rep["n_existing"] == 1 and rep["n_existing_unused"] == 0
    with gzip.open(rep["record"], "rt") as fh:
        rec = json.load(fh)
    assert rec["genes"]["p1"]["sha256"] == F.protein_sha256(SA.clean_protein(prot["p1"]))
    assert rec["genes"]["p1"]["function"] == FN["p2"]


def test_fill_mode_with_nothing_blank_sends_nothing(tmp_path):
    srv = FakeServer()
    rep, recs = _annotate(tmp_path, srv, existing={k: FN.get(k, "Mobile element protein")
                                                   for k in AA},
                          existing_source="rast_vault_2026-12")
    assert srv.calls == [] and rep["n_sent"] == 0 and rep["written"]
    assert rep["origins"]["existing"] == 4 and rep["quality"]["flags"] == ()
    assert rep["record_blank_share"] == 0.0 and rep["quality"]["n_genes"] == 4


def test_existing_needs_its_source(tmp_path):
    with pytest.raises(ValueError) as ei:
        _annotate(tmp_path, FakeServer(), existing={"p1": FN["p1"]})
    assert "existing_source" in str(ei.value)


# =========================================================================== the post-check
def test_the_blank_share_check_flags_an_abnormal_genome():
    ok = SA.check_quality("g", 1000, 50, events(), NAME)
    assert ok.ok and ok.blank_share == 0.05 and ok.genus_database == GENUS_DB
    high = SA.check_quality("g", 1000, 700, events(), NAME)
    assert "blank_share_above_max" in high.flags
    assert "no_functions" in SA.check_quality("g", 10, 10, events(), NAME).flags


def test_the_batch_comparison_finds_an_outlier():
    batch = [0.05, 0.06, 0.04, 0.05, 0.07, 0.30]
    out = SA.check_quality("g", 1000, 300, events(), NAME, batch_shares=batch)
    assert "blank_share_outlier" in out.flags and out.batch["n"] == 6
    inside = SA.check_quality("g", 1000, 60, events(), NAME, batch_shares=batch)
    assert "blank_share_outlier" not in inside.flags
    few = SA.check_quality("g", 1000, 300, events(), NAME, batch_shares=[0.05, 0.06])
    assert "blank_share_outlier" not in few.flags             # too few to call anything an outlier


def test_a_name_the_server_has_no_database_for_is_flagged():
    q = SA.check_quality("g", 1000, 50, events(genus_db=None), NAME)
    assert q.flags == ("genus_database_missing",) and q.genus_database is None
    weak = SA.check_quality("g", 1000, 50, events(genus_db="/opt/patric-common/data/NR/"
                                                  "uncultured.fasta.nr"),
                            "uncultured Melioribacter sp.")
    assert weak.flags == ("weak_genus",)


def test_a_stage_that_produced_no_event_is_flagged():
    q = SA.check_quality("g", 100, 5, events(kmer_v1=False), NAME, expected_stages=SA.stages())
    assert "stage_no_event: annotate_proteins_kmer_v1" in q.flags
    assert SA.check_quality("g", 100, 5, events(), NAME, expected_stages=SA.stages()).ok


def test_the_flags_reach_the_record_and_the_report(tmp_path):
    srv = FakeServer(evts=events(genus_db=None))
    rep, recs = _annotate(tmp_path, srv)
    assert "genus_database_missing" in rep["quality"]["flags"]
    with gzip.open(rep["record"], "rt") as fh:
        rec = json.load(fh)
    assert rec["quality"]["genus_database"] is None
    assert "genus_database_missing" in rec["quality"]["flags"]


def test_similarity_databases_reads_the_events():
    assert SA.similarity_databases(events()) == [("all", PHAGE_DB), ("Collinsella", GENUS_DB)]
    assert SA.genus_database(events(genus_db=None), NAME) is None
    assert SA.genus_database(events(), "Escherichia coli") is None


# =========================================================================== borrowing (c)
def _donor(gid, species, rank, proteins):
    return SA.DonorGenome(gid, species, rank, proteins)


SPECIES = "Collinsella aerofaciens"
LONG = ("MKAIYNLSDFDFSHQGKVVTIGNFDGVHRGHQALLNEAVKQAQEHHLPVTVMTFEPHPREFFAPDHAPARLTRLREKAELLAE"
        "LGVDHVLCVRFDHRFAALTAQNFVEDILVKHLHVKHLVVGDDFRFGHNRAGDFALLQAAGERYGFAVESIDDQRIDGVRVSST"
        "AVRQALAAGDLALAESLLGRPFSISGRVVHGDELGRTIGFPTANVALRRQVSPVKGVFAVEVHGLGEKPLPGVANIGTRPTVA"
        "GIRLLLEVHLFDFSGDLYGQRIRVVLGKKIRDEQKFDSLDALKAQIAKDEVTARRYFAGLSAHHHHHH")
DIFFERENT = "".join(c if i % 2 else "A" for i, c in enumerate(LONG))     # about 50% identity


@borrow_code
def test_a_same_species_donor_at_the_gate_is_borrowed_from():
    donors = [_donor("1.1", SPECIES, "species", {"d1": (LONG, FN["p2"], "PGF_00000002")})]
    got, rep = borrow({"q1": LONG}, donors)
    assert set(got) == {"q1"} and rep["n_borrowed"] == 1 and rep["reasons"] == {}
    b = got["q1"]
    assert (b.function, b.donor_genome, b.donor_gene, b.species) == (FN["p2"], "1.1", "d1",
                                                                     SPECIES)
    assert b.identity == 1.0 and b.coverage_query == 1.0 and b.coverage_donor == 1.0
    assert b.bits >= SA.GATE.min_bits and b.pgfam == "PGF_00000002"
    assert rep["donors_used"] == ["1.1"] and rep["donors_refused"] == []


@borrow_code
@pytest.mark.parametrize("rank,species", [("genus", SPECIES), ("family", SPECIES),
                                          ("species", "Collinsella stercoris")])
def test_a_donor_that_is_not_a_same_species_relative_is_refused(rank, species):
    donors = [_donor("2.1", species, rank, {"d1": (LONG, FN["p2"], None)})]
    got, rep = borrow({"q1": LONG}, donors)
    assert got == {} and rep["n_borrowed"] == 0 and rep["donors_used"] == []
    assert len(rep["donors_refused"]) == 1
    assert rep["donors_refused"][0]["genome_id"] == "2.1"
    assert ("rank" in rep["donors_refused"][0]["reason"]) == (rank != "species")
    assert rep["reasons"] == {"no_donor": 1}


@borrow_code
def test_a_match_below_the_identity_gate_is_refused():
    donors = [_donor("1.1", SPECIES, "species", {"d1": (DIFFERENT, FN["p2"], None)})]
    got, rep = borrow({"q1": LONG}, donors)
    assert got == {} and rep["reasons"] == {"failed_identity": 1}


@borrow_code
def test_a_match_below_the_coverage_gate_is_refused():
    donors = [_donor("1.1", SPECIES, "species", {"d1": (LONG + LONG, FN["p2"], None)})]
    got, rep = borrow({"q1": LONG}, donors)             # identical, but half the donor is covered
    assert got == {} and rep["reasons"] == {"failed_coverage": 1}


@borrow_code
def test_a_weak_hit_and_a_blank_donor_gene_are_counted():
    short = LONG[:12]
    got, rep = borrow({"q1": short}, [_donor("1.1", SPECIES, "species",
                                             {"d1": (short, FN["p2"], None)})])
    assert got == {} and rep["reasons"] == {"no_match": 1}       # under 50 bits
    got2, rep2 = borrow({"q1": LONG}, [_donor("1.1", SPECIES, "species",
                                              {"d1": (LONG, "FIG00438003: hypothetical protein",
                                                      None)})])
    assert got2 == {} and rep2["reasons"] == {"donor_blank": 1}


@borrow_code
def test_borrowing_needs_the_species():
    with pytest.raises(SA.BorrowRefused):
        borrow({"q1": LONG}, [], species="")


@pytest.mark.parametrize("species", ["Collinsella sp.", "Collinsella", "Collinsella bacterium X",
                                     "Candidatus Aurora", "Spiroplasma endosymbiont of X"])
def test_a_placeholder_species_is_refused(species):
    """Two genomes both called 'Collinsella sp.' are not known to be the same species, and the
    gate is same-species only (a genus donor agreed on 96.0%, below the bar)."""
    with pytest.raises(SA.BorrowRefused) as ei:
        borrow({"q1": LONG}, [_donor("1.1", species, "species", {"d1": (LONG, FN["p2"], None)})],
               species=species)
    assert "placeholder species" in str(ei.value) or "single word" in str(ei.value)


def test_the_genome_may_not_borrow_from_itself():
    donors = [_donor("mag.1", SPECIES, "species", {"d1": (LONG, FN["p2"], None)})]
    got, rep = borrow({"q1": LONG}, donors, genome_id="mag.1")
    assert got == {} and [r["reason"] for r in rep["donors_refused"]] == ["it is the target "
                                                                         "genome itself"]


def test_reciprocity_is_judged_over_the_whole_genome():
    """The donor protein's best hit must be the blank gene among ALL the genome's proteins. With
    the back-check over the blank ones alone, a donor gene that really belongs to a NAMED gene of
    the genome would be borrowed from: among same-species pairs that pass identity and coverage,
    the reciprocal ones agree with BV-BRC's family on 99.4% and the rest on 93.8%."""
    donors = [_donor("1.1", SPECIES, "species", {"d1": (LONG, FN["p2"], None)})]
    near = "".join("A" if (i % 12 == 5 and c != "A") else c for i, c in enumerate(LONG))
    blank = {"q_blank": near}                          # a near copy: passes identity and coverage
    whole = dict(blank, q_named=LONG)                  # the exact copy is already named
    got_alone, _ = borrow(blank, donors)
    got_whole, rep = borrow(blank, donors, all_proteins=whole)
    assert got_alone and got_whole == {} and rep["reasons"] == {"not_reciprocal": 1}
    assert rep["n_proteins"] == 2 and rep["n_targets"] == 1


def test_borrowing_needs_the_whole_protein_set():
    donors = [_donor("1.1", SPECIES, "species", {"d1": (LONG, FN["p2"], None)})]
    with pytest.raises(SA.BorrowRefused) as ei:
        SA.borrow_backup({"q1": LONG}, donors, species=SPECIES, all_proteins=None,
                         backend="cpu", log=lambda *a: None)
    assert "all_proteins" in str(ei.value)
    with pytest.raises(SA.BorrowRefused) as ei:
        SA.borrow_backup({"q1": LONG}, donors, species=SPECIES, all_proteins={"other": LONG},
                         backend="cpu", log=lambda *a: None)
    assert "not in all_proteins" in str(ei.value)


@borrow_code
def test_borrowed_functions_carry_their_evidence_into_the_record(tmp_path):
    srv = FakeServer(functions={"p1": FN["p1"], "p2": FN["p2"]})     # p3, p4 come back blank
    donors = [_donor("1.1", SPECIES, "species", {"d1": (AA["p3"], "Mobile element protein", None)}),
              _donor("9.9", SPECIES, "genus", {"d9": (AA["p4"], "Should not be used", None)})]
    rep, recs = _annotate(tmp_path, srv,
                          borrow={"donors": donors, "species": SPECIES, "backend": "cpu"})
    assert rep["borrow"]["n_borrowed"] == 1
    assert rep["origins"] == {"seed": 2, "existing": 0, "borrowed": 1, "blank": 1}
    with gzip.open(rep["record"], "rt") as fh:
        rec = json.load(fh)
    b = rec["borrowed"]["p3"]
    assert b["function"] == "Mobile element protein" and b["donor_genome"] == "1.1"
    assert b["donor_gene"] == "d1" and b["species"] == SPECIES
    assert b["identity"] == 1.0 and b["coverage_query"] == 1.0 and b["coverage_donor"] == 1.0
    assert rec["borrow_gate"] == SA.GATE._asdict()
    assert rec["gene_origin"] == {"p3": "borrowed"}
    assert "Mobile element protein" in rec["fn"]              # it takes part in the vote
    assert SA.borrowed_features(rec)["p3"].donor_gene == "d1"
    assert store(recs).keys("mag_bin.1", "string") == {FN["p1"], FN["p2"],
                                                       "Mobile element protein"}


def test_a_dry_run_does_not_borrow(tmp_path):
    donors = [_donor("1.1", SPECIES, "species", {"d1": (AA["p3"], "Mobile element protein", None)})]
    rep, recs = _annotate(tmp_path, FakeServer(), dry_run=True,
                          borrow={"donors": donors, "species": SPECIES, "backend": "cpu"})
    assert rep["borrow"]["skipped"].startswith("dry run") and rep["origins"]["borrowed"] == 0
    assert not os.listdir(str(recs))


@borrow_code
def test_borrowing_is_off_unless_asked_for(tmp_path):
    srv = FakeServer(functions={"p1": FN["p1"]})
    rep, _ = _annotate(tmp_path, srv)
    assert rep["borrow"] is None and rep["origins"]["borrowed"] == 0


def borrow(targets, donors, species=SPECIES, all_proteins=None, **kw):
    return SA.borrow_backup(targets, donors, species=species,
                            all_proteins=all_proteins or targets, backend="cpu",
                            log=lambda *a: None, **kw)


def test_the_gate_is_the_one_that_was_measured():
    assert SA.GATE == SA.BorrowGate(0.80, 0.70, 50.0, "species")


def test_the_borrowing_code_must_be_present(monkeypatch):
    monkeypatch.setattr(SA, "BORROW_SCRIPTS", "/nonexistent/borrow/scripts")
    with pytest.raises(SA.BorrowRefused) as ei:
        borrow({"q1": LONG}, [SA.DonorGenome("1.1", SPECIES, "species", {"d": (LONG, "F", None)})])
    assert "PRGR_BORROW_SCRIPTS" in str(ei.value)


# =========================================================================== genome_source
def test_only_bvbrc_ids_pass_the_shipped_default():
    assert GS.classify("562.1234").ok and GS.classify("562.1234").source == "bvbrc"
    bad = GS.classify("SF2_A_H2O_bin.27")
    assert not bad.ok and "BV-BRC-only gates" in bad.reason
    assert GS.classify("SF2_A_H2O_bin.27", allow=("bvbrc", "seed")).ok
    assert not GS.classify("562.1234", allow=("seed",)).ok
    with pytest.raises(GS.GenomeSourceRefused):
        GS.require("SF2_A_H2O_bin.27")
    assert GS.require("SF2_A_H2O_bin.27", allow=("bvbrc", "seed")) is None


def test_a_record_decides_the_source(tmp_path):
    rep, recs = _annotate(tmp_path, FakeServer())
    with gzip.open(rep["record"], "rt") as fh:
        rec = json.load(fh)
    assert GS.source_of("mag_bin.1", record=rec) == "seed"
    assert GS.source_of("1.1", record={"source": "fetched"}) == "bvbrc"
    with pytest.raises(GS.UnknownGenomeSource):
        GS.source_of("1.1")
    with pytest.raises(GS.GenomeSourceError):
        GS.source_of("1.1", record={"source": "guessed"})
    assert GS.source_of("mag_bin.1", store=store(recs)) == "seed"
    assert GS.classify("1.1", record=rec, allow=("bvbrc",)).ok is False   # a SEED record of 1.1


def test_feature_ids_follow_their_source():
    assert GS.feature_prefix("562.1", "bvbrc") == "fig|562.1."
    assert GS.feature_prefix("mag.1", "seed") == "mag.1."
    assert GS.is_own_feature_id("fig|562.1.peg.3", "562.1", "bvbrc")
    assert not GS.is_own_feature_id("fig|562.10.peg.3", "562.1", "bvbrc")
    assert not GS.is_own_feature_id("fig|562.1.", "562.1", "bvbrc")       # the prefix alone
    assert GS.is_own_feature_id("mag.1.peg.3", "mag.1", "seed")
    assert not GS.is_own_feature_id("fig|mag.1.peg.3", "mag.1", "seed")
    assert GS.alias_key("bvbrc") == "PATRIC_id" and GS.alias_key("seed") == "SEED_id"


def test_a_seed_id_may_not_look_like_a_bvbrc_one():
    with pytest.raises(GS.GenomeSourceError):
        GS.check_id("562.1234", "seed")
    with pytest.raises(GS.GenomeSourceError):
        GS.check_id("mag bin 1", "seed")
    with pytest.raises(GS.GenomeSourceError):
        GS.check_id("not-numeric", "bvbrc")
    with pytest.raises(GS.GenomeSourceError):
        GS.check_source("rast")


def test_the_bvbrc_only_stamp_is_unchanged_and_a_mixed_build_gets_a_new_one():
    import pfunc_estimator as P
    assert GS.annotation_stamp(["bvbrc"]) == P.ANNOTATION_STAMP
    assert P.is_bvbrc_only_build({"annotation": GS.annotation_stamp(["bvbrc"])})
    mixed = GS.annotation_stamp(["bvbrc", "seed"])
    assert not P.is_bvbrc_only_build({"annotation": mixed})
    assert "SEED server" in mixed
    with pytest.raises(GS.GenomeSourceError):
        GS.annotation_stamp([])


def test_every_listed_gate_names_a_real_line():
    """Each Gate's file:line must exist in the tree that holds genome_source.py (the checkout
    under test, not the live tree: a worktree checks its own files) and sit in (or on) the
    symbol it names, so the report's references can be followed. The line is the check itself,
    which is often inside the function rather than on its def."""
    import re
    root = os.path.dirname(os.path.abspath(GS.__file__))
    assert GS.GATES and GS.gates("bvbrc") == GS.GATES
    for g in GS.GATES:
        path = os.path.join(root, g.file)
        assert os.path.isfile(path), f"{g.file} is not in {root}"
        with open(path) as fh:
            lines = fh.read().splitlines()
        assert g.line <= len(lines), f"{g.file}:{g.line} is past the end of the file"
        here = lines[g.line - 1]
        enclosing = next((m.group(2) for m in
                          (re.match(r"^\s*(def|class)\s+(\w+)", l) for l in
                           reversed(lines[:g.line])) if m), None)
        assert g.symbol in here or g.symbol == enclosing, \
            f"{g.file}:{g.line} is neither {g.symbol} nor inside it (it is in {enclosing})"
