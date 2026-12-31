"""Offline tests for select_references.function_gene_provider: the function-string counterpart of
bvbrc_gene_provider (keys 'role' and 'string'), the places the key can reach a selection (the
union's P3 species-dedup tie-break, the legacy reducer's exact novelty), the hypothetical-protein
modes, and the rule that NOTHING changes unless a caller asks for the new provider.

No test touches the network: every record is written to a temporary store with
function_strings.write_record. The CLI repairs retired-taxid hit lineages (the merged.dmp fix) from
the NCBI dump: PRGR_TAXDUMP_DIR points at the tiny real-format dump tests/fixtures/taxdump_mini in
every test, so nothing reads the live tree's dumps. Run:
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_select_strings.py
"""
import json
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import function_strings as F  # noqa: E402
import ncbi_taxdump as NT  # noqa: E402
import select_references as S  # noqa: E402

assert os.path.dirname(os.path.abspath(S.__file__)) == ROOT
assert os.path.dirname(os.path.abspath(NT.__file__)) == ROOT

MINI = os.path.join(ROOT, "tests", "fixtures", "taxdump_mini")


@pytest.fixture(autouse=True)
def _mini_taxdump(monkeypatch):
    """The CLI's lineage repair (and the union's species-dedup fallback) read the tiny dump, never
    the live tree's; select_references' fallback merged map starts unloaded and is restored.
    tests/conftest.py does the same for sys.modules['select_references']; this pins THIS
    module's S."""
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    monkeypatch.setattr(S, "_DEDUP_MERGED", None)

HYP = "hypothetical protein"
FMN = "FMN adenylyltransferase (EC 2.7.7.2) / Riboflavin kinase (EC 2.7.1.26)"


# =========================================================================== fixtures
def record(gid, feats, snapshot="t"):
    """A valid 'fv1' record from [(function string, pgfam number or None, copies)]."""
    fn, n_rows, n_pg, allpg = {}, 0, 0, set()
    for i, (prod, pg, *rest) in enumerate(feats, 1):
        copies = rest[0] if rest else 1
        name = F._pgf_name(pg) if pg else None
        e = fn.setdefault(prod, {"n": 0, "fid": f"fig|{gid}.peg.{i}", "fid_pg": None, "pgfam": None,
                                 "pgfams": [], "figfam": None, "plfam": None, "gene": None})
        e["n"] += copies
        n_rows += copies
        if name:
            n_pg += copies
            allpg.add(name)
            if e["fid_pg"] is None:
                e.update(fid_pg=f"fig|{gid}.peg.{i}", pgfam=name)
            if name not in e["pgfams"]:
                e["pgfams"] = sorted(e["pgfams"] + [name])
    return {"genome_id": gid, "schema": "fv1", "snapshot": snapshot, "source": "fetched",
            "fetched_at": "t", "n_rows": n_rows, "n_rows_not_own": 0, "n_rows_with_product": n_rows,
            "n_rows_with_pgfam": n_pg, "pgfams_all": sorted(allpg), "fn": fn}


#: 'A' and 'B' are one BV-BRC species with the SAME 16S identity: only the gene counts can
#: separate them, and the two keys count them differently (A has more PGFams, B more roles).
#: 'C' is a second species whose named genes are A's, plus 300 hypothetical genes.
GENOMES = {
    "11.1": [(FMN, 1), ("Alpha (EC 1.1.1.1)", 2), ("Beta", 3), ("Gamma", 4), ("Delta", 5),
             ("Epsilon / Zeta", 6)],                                   # roles 8, pgfams 6
    "11.2": [("Alpha (EC 1.1.1.1)", 1), ("Eta / Theta / Iota", 2), ("Kappa / Lambda", 3),
             ("Mu / Nu", 4), ("Omicron / Pi", 4)],                     # roles 10, pgfams 4
    "22.1": [(FMN, 1), ("Alpha (EC 1.1.1.1)", 2), ("Beta", 3), ("Gamma", 4), ("Delta", 5),
             ("Epsilon / Zeta", 6), (HYP, None, 300)],                 # roles 9, pgfams 6
    "33.1": [("Xi", 7), (HYP, None, 5), ("FIG00438003: hypothetical protein", None, 2)],
}
LINEAGE = {"11.1": ("Fam", "Gen", "Gen one"), "11.2": ("Fam", "Gen", "Gen one"),
           "22.1": ("Fam", "Gen", "Gen two"), "33.1": ("Fam", "Gen", "Gen three")}


@pytest.fixture
def store(tmp_path):
    d = tmp_path / "records"
    for gid, feats in GENOMES.items():
        F.write_record(record(gid, feats), d)
    return F.FunctionStore(d, tmp_path / "ix.sqlite", log=None)


def hit(rank, gid, identity, score=None, cov=1.0):
    fam, gen, sp = LINEAGE[gid]
    return dict(rank=rank, genome_id=gid, taxon_id=int(gid.split(".")[0]), organism=sp,
                identity=identity, align_score=score if score is not None else identity * 1000,
                aligned_len=int(1000 * cov), edlib_identity=None,
                lineage={"Family": fam, "Genus": gen, "Species": sp})


def asv(*hits, asv_len=1000):
    return {"asv_len": asv_len, "best_identity": max(h["identity"] for h in hits),
            "midas_taxonomy": None, "rel_ab": None, "top20": list(hits)}


def picks(sel):
    return [s["genome_id"] for s in sel["selected"]]


# =========================================================================== the provider
def test_keys_match_the_store(store):
    for key in F.KEYS:
        p = S.function_gene_provider(key, store=store)
        for gid in GENOMES:
            assert p(gid) == store.keys(gid, key)
            assert p.count(gid) == len(store.keys(gid, key))
    assert S.FUNCTION_KEYS == F.KEYS


def test_hypothetical_modes(store):
    keep = S.function_gene_provider("role", store=store, hypothetical="keep")
    drop = S.function_gene_provider("role", store=store, hypothetical="drop")
    split = S.function_gene_provider("role", store=store, hypothetical="split")
    # 22.1: 300 hypothetical FEATURES collapse onto ONE role key (the danger this measures)
    assert len(keep("22.1")) == 9 and len(drop("22.1")) == 8 and len(split("22.1")) == 308
    assert keep("22.1") - drop("22.1") == {F.normalize_role(HYP)}
    # the wide rule also catches 'FIG00438003: hypothetical protein', whose ROLE key has no
    # spaces left for function_strings' own wide rule to match
    assert len(keep("33.1")) == 3 and len(drop("33.1")) == 1 and len(split("33.1")) == 8
    narrow = S.function_gene_provider("role", store=store, hypothetical="drop", wide=False)
    assert len(narrow("33.1")) == 2          # the FIG-prefixed one stays
    # whole strings behave the same way
    assert len(S.function_gene_provider("string", store=store, hypothetical="drop")("33.1")) == 1


def test_no_silent_fallback(store):
    p = S.function_gene_provider("role", store=store)
    with pytest.raises(F.MissingGenome):
        p("99.9")
    with pytest.raises(F.MissingGenome):
        p.count("99.9")
    soft = S.function_gene_provider("role", store=store, strict=False)
    assert soft("99.9") == frozenset() and soft.count("99.9") is None   # unknown, NOT 'no genes'
    assert soft.report()["missing"] == ["99.9"] and soft.report()["genomes_answered"] == 0
    for bad in (lambda: S.function_gene_provider("roles", store=store),
                lambda: S.function_gene_provider("role", store=store, hypothetical="ignore"),
                lambda: S.function_gene_provider("pgfam", store=store, hypothetical="drop")):
        with pytest.raises(ValueError):
            bad()


def test_empty_annotation_is_counted_not_hidden(store, tmp_path):
    F.write_record(record("44.1", []), store.dirs[0])
    # strict (the default): a record with no value of the key is not read as 'no genes'
    with pytest.raises(F.KeyNotCarried):
        S.function_gene_provider("role", store=store)("44.1")
    p = S.function_gene_provider("role", store=store, strict=False)
    assert p("44.1") == frozenset() and p.count("44.1") == 0      # counted, served as 0
    assert p.report()["empty"] == ["44.1"] and not p.report()["missing"]


def test_pgfams_not_computed_raise(tmp_path):
    rec = F.seed_record("s1", [{"id": "g1", "function": "Alpha", "protein": "MKV"}],
                        organism_name="Escherichia coli", genetic_code=11,
                        stages=[{"name": "call_features_CDS_genemark"}], server_url="u")
    F.write_record(rec, tmp_path / "r")
    st = F.FunctionStore(tmp_path / "r", tmp_path / "i.sqlite", log=None)
    assert S.function_gene_provider("role", store=st)("s1") == {"alpha"}
    with pytest.raises(F.KeyUnavailable):
        S.function_gene_provider("pgfam", store=st)("s1")
    soft = S.function_gene_provider("pgfam", store=st, strict=False)
    assert soft("s1") == frozenset() and soft.count("s1") is None
    assert soft.report()["unavailable"] == ["s1"]


def test_gene_count_from_provider_routes_to_the_providers_own_count(store):
    p = S.function_gene_provider("role", store=store)
    assert S.gene_count_from_provider(p) is p.count
    cache_backed = (lambda g: set())                     # a bvbrc_gene_provider-shaped provider
    cache_backed.cache = {"11.1": {"PGF_00000001"}}
    f = S.gene_count_from_provider(cache_backed)
    assert (f("11.1"), f("11.2")) == (1, None)           # unchanged for the PGFam provider


# =========================================================================== default unchanged
def test_the_default_selection_never_consults_a_gene_set(store):
    """Union mode (the shipped default) reads only gene_count_fn; a provider handed to it is
    never called, so the key cannot change the selection without --gene-tiebreak."""
    calls = []

    def watched(gid):
        calls.append(gid)
        return frozenset("x")

    rec = asv(hit(1, "11.1", 0.99), hit(2, "11.2", 0.99), hit(3, "22.1", 0.99))
    base = S.select_representatives(json.loads(json.dumps(rec)))
    with_provider = S.select_representatives(json.loads(json.dumps(rec)), gene_provider=watched)
    assert not calls
    assert picks(base) == picks(with_provider)
    assert json.dumps(base, sort_keys=True) != json.dumps(with_provider, sort_keys=True)  # gene_data only
    base["provenance"]["gene_data"] = with_provider["provenance"]["gene_data"]
    assert json.dumps(base, sort_keys=True) == json.dumps(with_provider, sort_keys=True)


def test_audit_is_byte_identical_with_every_key(store):
    """The audit of a default run is the same file whatever provider is passed, apart from the
    one `gene_data` word: the frozen fixtures of the other suites cannot move."""
    rec = asv(hit(1, "11.1", 0.99), hit(2, "11.2", 0.99), hit(3, "22.1", 0.995))
    out = {}
    for name, gp in [("none", None)] + [(k, S.function_gene_provider(k, store=store)) for k in F.KEYS]:
        a, _ = S.build_audit({"a1": json.loads(json.dumps(rec))}, gene_provider=gp)
        a["a1"]["provenance"]["gene_data"] = "<key>"
        out[name] = json.dumps(a, sort_keys=True)
    assert len(set(out.values())) == 1, {k: v[:200] for k, v in out.items()}


# =========================================================================== where the key bites
def test_union_species_dedup_tiebreak_follows_the_key(store):
    """P3 keeps the gene-richest conspecific, so the KEY decides which assembly of one species
    represents it: 11.1 has more PGFams, 11.2 more roles."""
    rec = asv(hit(1, "11.1", 0.99, score=990), hit(2, "11.2", 0.99, score=990))
    pg = S.function_gene_provider("pgfam", store=store)
    role = S.function_gene_provider("role", store=store)
    assert (pg.count("11.1"), pg.count("11.2")) == (6, 4)
    assert (role.count("11.1"), role.count("11.2")) == (8, 10)
    sel = {k: S.select_representatives(json.loads(json.dumps(rec)),
                                       gene_count_fn=S.gene_count_from_provider(p))
           for k, p in (("pgfam", pg), ("role", role))}
    assert picks(sel["pgfam"]) == ["11.1"] and picks(sel["role"]) == ["11.2"]
    for s in sel.values():
        assert [d["stage"] for d in s["decisions"] if d["disposition"] == "excluded"] == ["species_dedup"]
    # est_genes is the key's own count, and a gene-less genome stays distinguishable
    assert sel["role"]["selected"][0]["est_genes"] == 10
    assert not sel["role"]["selected"][0]["gene_set_empty"]


def test_legacy_novelty_and_the_hypothetical_collapse(store):
    """The legacy reducer's stage 7 uses the gene sets themselves. 22.1 is 11.1's named genes
    plus 300 hypothetical ones: under the shared hypothetical key it adds nothing and is dropped
    as redundant, while one key per hypothetical feature makes it the biggest contributor."""
    rec = asv(hit(1, "11.1", 0.99, score=990), hit(2, "22.1", 0.99, score=989))
    # the contamination budget is a share of the ANCHOR's gene count, which these toy genomes
    # make tiny; lift it so the test reads the NOVELTY rule alone
    legacy = {"select_all": False, "contam_species": 1.0}

    def run(p, knobs=legacy):
        return S.select_representatives(json.loads(json.dumps(rec)), knobs=knobs, gene_provider=p)

    def stages(sel):
        return [d["stage"] for d in sel["decisions"] if d["disposition"] == "excluded"]

    keep = run(S.function_gene_provider("role", store=store, hypothetical="keep"))
    assert picks(keep) == ["11.1"] and stages(keep) == ["marginal_gain"]
    split = run(S.function_gene_provider("role", store=store, hypothetical="split"))
    assert picks(split) == ["11.1", "22.1"]
    assert split["selected"][1]["est_novel_fraction"] == pytest.approx(300 / 308, abs=1e-3)
    # PGFams behave like the shared key here: 22.1's extra genes have no family
    assert picks(run(S.function_gene_provider("pgfam", store=store))) == ["11.1"]
    # under the shipped budget the split key still moves the decision: the 300 hypothetical genes
    # now count as novel, so the stage that drops 22.1 becomes the off-target budget
    assert stages(run(S.function_gene_provider("role", store=store, hypothetical="split"),
                      knobs={"select_all": False})) == ["contamination_budget"]


def test_non_strict_provider_in_the_legacy_reducer_blames_the_wrong_stage(store):
    """A genome with NO record, served through a strict=False provider, reaches the legacy
    reducer as an empty gene set and is excluded as 'no_gene_set' -- the documented limitation
    of the docstring: the audit blames BV-BRC's CDS set for an absent record. The genome is
    still named in provider.report()['missing'], so the run as a whole is not silent."""
    LINEAGE["66.1"] = ("Fam", "Gen", "Gen six")          # a hit whose record was never written
    try:
        rec = asv(hit(1, "11.1", 0.99, score=990), hit(2, "66.1", 0.99, score=989))
        soft = S.function_gene_provider("role", store=store, strict=False)
        sel = S.select_representatives(json.loads(json.dumps(rec)), knobs={"select_all": False},
                                       gene_provider=soft)
        assert picks(sel) == ["11.1"]
        assert [d["stage"] for d in sel["decisions"] if d["disposition"] == "excluded"] == ["no_gene_set"]
        assert soft.report()["missing"] == ["66.1"]      # not silent, but the reason above is wrong
        with pytest.raises(F.MissingGenome):             # the documented way to run it
            S.select_representatives(json.loads(json.dumps(rec)), knobs={"select_all": False},
                                     gene_provider=S.function_gene_provider("role", store=store))
    finally:
        del LINEAGE["66.1"]


def test_legacy_drops_a_genome_without_a_usable_gene_set(store):
    """A record with no function of the key: the strict provider refuses the run, and the
    counting one lets the legacy reducer drop that candidate as 'no_gene_set' -- which is the
    honest stage here, the record itself carrying no CDS function."""
    F.write_record(record("55.1", []), store.dirs[0])
    LINEAGE["55.1"] = ("Fam", "Gen", "Gen five")
    try:
        rec = asv(hit(1, "11.1", 0.99, score=990), hit(2, "55.1", 0.99, score=989))
        with pytest.raises(F.KeyNotCarried):
            S.select_representatives(rec, knobs={"select_all": False},
                                     gene_provider=S.function_gene_provider("role", store=store))
        sel = S.select_representatives(
            rec, knobs={"select_all": False},
            gene_provider=S.function_gene_provider("role", store=store, strict=False))
        assert picks(sel) == ["11.1"]
        assert [d["stage"] for d in sel["decisions"] if d["disposition"] == "excluded"] == ["no_gene_set"]
    finally:
        del LINEAGE["55.1"]


# =========================================================================== CLI
def _cli(tmp_path, store, *extra):
    hits = {"a1": asv(hit(1, "11.1", 0.99, score=990), hit(2, "11.2", 0.99, score=990))}
    hp, op = tmp_path / "hits.json", tmp_path / f"sel{len(os.listdir(tmp_path))}.json"
    hp.write_text(json.dumps(hits))
    argv = sys.argv
    sys.argv = ["select_references.py", "--hits", str(hp), "--out", str(op),
                "--gene-cache", str(tmp_path / "absent.json"),
                "--function-dirs", str(store.dirs[0]), "--function-index", str(store.index), *extra]
    try:
        S.main()
    finally:
        sys.argv = argv
    return json.load(open(op))


def test_cli_default_audit_has_no_new_fields(tmp_path, store):
    """No option of the function provider adds a field to the default audit. The one field every
    CLI audit now has is _meta.lineage_repair (the merged.dmp fix, 2026-12-28; its content is
    test_cli_audit_stamps_the_lineage_repair's), so _meta holds exactly the fields it held
    before, plus that one."""
    out = _cli(tmp_path, store)
    assert set(out["_meta"]) == {"generated_from", "scheme", "gene_data", "select_mode",
                                 "lineage_repair", "knobs", "summary"}
    assert out["_meta"]["gene_data"] == "estimated"
    assert "gene_tiebreak" not in out["_meta"] and "function_store" not in out["_meta"]
    assert [s["genome_id"] for s in out["a1"]["selected"]] == ["11.1"]   # genome_id tie-break


def test_cli_audit_stamps_the_lineage_repair(tmp_path, store):
    """Every CLI audit records the hits' lineage repair (here: no retired taxid, nothing
    repaired), and the records are those of the default selection."""
    out = _cli(tmp_path, store)
    rep = out["_meta"]["lineage_repair"]
    assert NT.repair_is_current(rep) and rep["n_hits_repaired"] == 0 and rep["n_hits"] == 2
    assert rep["taxdump"]["merged"]["path"] == os.path.join(MINI, "merged.dmp")


def test_cli_function_provider(tmp_path, store):
    out = _cli(tmp_path, store, "--gene-provider", "functions", "--gene-key", "role",
               "--gene-tiebreak")
    assert out["_meta"]["gene_data"] == "functions:role" and out["_meta"]["gene_tiebreak"] is True
    assert out["_meta"]["function_store"]["key"] == "role"
    assert not out["_meta"]["function_store"]["missing"]
    assert [s["genome_id"] for s in out["a1"]["selected"]] == ["11.2"]   # more roles than 11.1
    out = _cli(tmp_path, store, "--gene-provider", "functions", "--gene-key", "pgfam",
               "--gene-tiebreak")
    assert [s["genome_id"] for s in out["a1"]["selected"]] == ["11.1"]
    out = _cli(tmp_path, store, "--gene-provider", "functions", "--hypothetical", "split")
    assert out["_meta"]["gene_data"] == "functions:role+hypothetical=split"


if __name__ == "__main__":
    sys.exit(pytest.main([os.path.abspath(__file__), "-q"]))
