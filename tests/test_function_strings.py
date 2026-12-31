"""Offline tests for function_strings.py: the key functions (against function_maps.py and ModelSEEDpy
on real BV-BRC / SEED strings), the BV-BRC and SEED record schemas, the fetch guards, and
FunctionStore with its index. No test touches the network: the transport (function_strings._get, or
urlopen beneath it) is replaced. The tests marked `real` read a few records of the fv1 store and
are skipped where it is absent. Run:
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_function_strings.py
"""
import gzip
import hashlib
import importlib.util
import json
import multiprocessing as mp
import os
import pickle
import random
import re
import sqlite3
import sys
import threading
import urllib.error
from collections import Counter

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import consensus_vote as CV  # noqa: E402
import function_strings as F  # noqa: E402
import pfunc_estimator as P  # noqa: E402
import prefetch_gene_families as PF  # noqa: E402

assert os.path.dirname(os.path.abspath(F.__file__)) == ROOT
REAL_DIR = os.path.expanduser("~/prfba_funcvote/function_cache/fv1/records")
real = pytest.mark.skipif(not os.path.isdir(REAL_DIR), reason="fv1 store not present")

# strings of the fv1 store (2026-12-22), chosen to cover every separator, comment, EC and TC form
REAL = [
    "FMN adenylyltransferase (EC 2.7.7.2) / Riboflavin kinase (EC 2.7.1.26)",
    "L-proline glycine betaine binding ABC transporter protein ProX (TC 3.A.1.12.1) / Osmotic adaptation",
    "Proline/sodium symporter PutP (TC 2.A.21.2.1) @ Propionate/sodium symporter",
    "Isochorismate synthase (EC 5.4.4.2) @ Menaquinone-specific isochorismate synthase (EC 5.4.4.2)",
    "bsl7903; hypothetical protein",
    "Arginine decarboxylase (EC 4.1.1.19); Ornithine decarboxylase (EC 4.1.1.17); Lysine decarboxylase (EC 4.1.1.18)",
    "frameshifted; Derived by automated computational analysis using gene prediction method: Protein "
    "Homology.;hypothetical protein",
    "PREDICTED: similar to Fusion, derived from t(12;16) malignant liposarcoma (human), partial",
    "Bifunctional autolysin Atl / N-acetylmuramoyl-L-alanine amidase (EC 3.5.1.28)/ "
    "endo-beta-N-acetylglucosaminidase (EC 3.2.1.96)",
    "probable ppGpp-regulated growth inhibitor suppressor ChpR/ MazE",
    "two component transcriptional regulator, AraC /protein_id=",
    "Fmu (Sun) /eukaryotic nucleolar NOL1/Nop2p; tRNA and rRNA cytosine-C5-methylases",
    "Chorismate mutase I / Prephenate dehydratase # AroHI/PheAIp/ACT domain",
    "Phage integrase, site-specific serine recombinase # Pham23",
    "GTP pyrophosphokinase ## Bsu YwaC",
    "Class D beta-lactamase (EC 3.5.2.6) => LCR/NPS family, oxacillin-hydrolyzing",
    "Aminoglycoside 3'-phosphotransferase (EC 2.7.1.95) => APH(3')-I",
    "C5a peptidase (EC 3.4.21.-)",
    "Probable short-chain dehydrogenase/reductase sdr; oxidoreductase protein (EC 1.-.-.-)",
    "Phage lysin; N-acetylmuramoyl-L-alanine amidase, family 3 (EC:3.5.1.28)",
    "alpha keto acid dehydrogenase complex, E3 component, lipoamide dehydrogenase( EC:1.8.1.4 )",
    "Soluble lytic murein transglycosylase (EC 4.2.2.n1)",
    "ABC transporter-like sensor linked histidine kinase Cphy_3333",
    "Cysteine dioxygenase # *** Dlit ***",
    "Proposed precorrin-5* (C1)-methyltransferase @ Cobalt-precorrin-5B (C1)-methyltransferase (EC 2.1.1.195)",
    "Cell division protein FtsI [Peptidoglycan synthetase] (EC 2.4.1.129) / Transpeptidase, Penicillin "
    "binding protein transpeptidase domain",
    "3-oxoacyl-[acyl-carrier-protein] synthase, KASI (EC 2.3.1.41)",
    "MptB, dihydroneopterin 2�,3�-cyclic phosphate phosphodiesterase",
    "Hypothetical protein SAV2318", "FIG00438003: hypothetical protein", "Hypothetical protein",
    "hypothetical protein", "conserved hypothetical protein.", "PssE",
    "Siroheme synthase / Precorrin-2 oxidase (EC 1.3.1.76) / Sirohydrochlorin ferrochelatase (EC 4.99.1.4) / "
    "Uroporphyrinogen-III methyltransferase (EC 2.1.1.107)",
    "Biotin carboxylase of acetyl-CoA carboxylase (EC 6.3.4.14) @ Biotin carboxylase of propionyl-CoA "
    "carboxylase (EC 6.3.4.14) @ Biotin carboxylase (EC 6.3.4.14)",
    "[LysW]-aminoadipate semialdehyde transaminase @ [LysW]-glutamate semialdehyde transaminase / "
    "[LysW]-lysine hydrolase @ [LysW]-ornithine hydrolase",
    "Peptidase  M23B", "; Probable coniferyl aldehyde dehydrogenase (EC 1.2.1.68)",
    "Glycine betaine ABC transport system, permease protein OpuAB / Glycine betaine ABC transport system, "
    "permease protein OpuAB",
]
FMN = REAL[0]


# =========================================================================== key functions
def _function_maps():
    out = []
    for d in ("region_validation", "region_validation_d100"):
        path = os.path.join(ROOT, d, "picrust2_comparison", "scripts", "function_maps.py")
        spec = importlib.util.spec_from_file_location(f"function_maps_{d}", path)
        m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m)
        out.append(m)
    return out


def _assert_rules_equal(strings):
    from modelseedpy.core import annotationontology as AO
    from modelseedpy.core import msgenome as MG
    maps = _function_maps()
    for s in strings:
        parts = F.split_role(s)
        assert parts == AO.split_role(s), s
        for m in maps:
            assert parts == m.split_role(s) and F.EC_RE.findall(s) == m.EC_RE.findall(s), s
        for p in [s] + parts:
            assert F.normalize_role(p) == MG.normalize_role(p), p
            assert F.search_role(p) == AO.convert_to_search_role(p), p
            for m in maps:
                assert F.search_role(p) == m.convert_to_search_role(p), p


def test_key_rules_equal_modelseedpy_and_function_maps():
    _assert_rules_equal(REAL)


@real
def test_key_rules_equal_on_every_string_of_60_real_genomes():
    files = sorted(f for f in os.listdir(REAL_DIR) if f.endswith(".json.gz"))
    strings = set()
    for f in random.Random(7).sample(files, 60):
        strings.update(json.load(gzip.open(os.path.join(REAL_DIR, f)))["fn"])
    assert len(strings) > 5000
    _assert_rules_equal(strings)


def test_roles():
    assert F.roles(FMN) == [("fmnadenylyltransferaseec2772", "FMN adenylyltransferase (EC 2.7.7.2)"),
                            ("riboflavinkinaseec27126", "Riboflavin kinase (EC 2.7.1.26)")]
    assert [r.raw for r in F.roles("A b; C d @ E f / G h")] == ["A b", "C d", "E f", "G h"]
    assert len(F.roles(REAL[-1])) == 1                          # one function named twice
    assert [r.raw for r in F.roles("; Probable x")] == ["Probable x"]        # an empty first part
    assert F.roles("Foo ; - ; Bar") == [("foo", "Foo"), ("bar", "Bar")]    # '-' has no key
    assert F.roles("???") == [] and len(F.roles("a/b;c")) == 1


def test_ecs_and_hypothetical():
    assert F.ecs(FMN) == ["2.7.1.26", "2.7.7.2"]
    assert F.ecs("X (EC:3.5.1.28)") == ["3.5.1.28"]
    for s in ("C5a peptidase (EC 3.4.21.-)", "Y (EC 4.2.2.n1)", "Z( EC:1.8.1.4 )"):
        assert F.ecs(s) == []                                   # function_maps' rule reads none of them
    assert F.is_hypothetical("hypothetical protein") and F.is_hypothetical(" Hypothetical Protein ")
    assert F.is_hypothetical(F.normalize_role("Hypothetical protein"))          # as a role key
    for s in ("FIG00438003: hypothetical protein", "conserved hypothetical protein"):
        assert not F.is_hypothetical(s) and F.is_hypothetical(s, wide=True)
    assert not F.is_hypothetical("Hypothetical protein SAV2318", wide=True)


def test_protein_sha256_convention():
    want = hashlib.sha256(b"MKV").hexdigest()
    assert F.protein_sha256("mkv") == F.protein_sha256("MKV*") == F.protein_sha256("MKV\n") == want
    with pytest.raises(ValueError):
        F.protein_sha256("*")


# =========================================================================== fake BV-BRC
def rows_of(gid, feats):
    """PATRIC CDS rows from (product, pgfam[, plfam]) in feature_id order."""
    out = []
    for i, (prod, pg, *more) in enumerate(feats, 1):
        r = {"feature_id": f"PATRIC.{gid}.CDS.{i:06d}", "patric_id": f"fig|{gid}.peg.{i}",
             "feature_type": "CDS", "product": prod}
        if pg:
            r["pgfam_id"] = f"PGF_{pg:08d}"
        if more:
            r["plfam_id"] = more[0]
        out.append(r)
    return out


GENOMES = {
    "7.1": rows_of("7.1", [(FMN, 1), ("Foo bar", None), ("Foo bar", 2, "PLF_7_00000002"), ("Foo bar", 3),
                           ("hypothetical protein", None), ("Riboflavin kinase (EC 2.7.1.26)", None), ("", 9)]),
    "7.2": rows_of("7.2", [("riboflavin kinase (EC 2.7.1.26)", 1), ("Foo-bar", 2), ("Baz", None)]),
    "7.3": rows_of("7.3", [("riboflavin kinase (EC 2.7.1.26)", 4), ("Foo bar", 2), ("Qux; Baz", None)]),
    "8.1": rows_of("8.1", [("Lonely (EC 1.1.1.1)", None)]),     # annotated, no PGFam at all
}


class FakeAPI:
    """function_strings._get over GENOMES, one page of at most `page` rows at a time."""

    def __init__(self, genomes=GENOMES, fail=(), total=None, no_total=False, dup=False):
        self.g, self.fail, self.total, self.no_total, self.dup = genomes, set(fail), total, no_total, dup
        self.urls, self.active, self.peak, self.lock = [], 0, 0, threading.Lock()

    def __call__(self, url, **kw):
        with self.lock:
            self.urls.append(url)
            self.active += 1
            self.peak = max(self.peak, self.active)
        try:
            gid = re.search(r"eq\(genome_id,([^)]*)\)", url).group(1)
            n, start = map(int, re.search(r"&limit\((\d+),(\d+)\)", url).groups())
            if gid in self.fail:
                raise urllib.error.URLError("connection reset")
            rows = self.g.get(gid, [])
            page = rows[start:start + n]
            if self.dup and start:
                page = rows[start - 1:start - 1 + n]
            total = None if self.no_total else self.total(len(self.urls), len(rows)) if self.total else len(rows)
            return [dict(r) for r in page], total, 100
        finally:
            with self.lock:
                self.active -= 1


@pytest.fixture
def api(monkeypatch):
    def install(**kw):
        f = FakeAPI(**kw)
        monkeypatch.setattr(F, "_get", f)
        return f
    return install


@pytest.fixture
def store(tmp_path, api):
    api()
    st = F.FunctionStore([], tmp_path / "ix" / "i.sqlite", fetch_dir=tmp_path / "rec", log=None)
    rep = st.ensure(GENOMES, fetch=True)
    assert rep["fetched"] == 4 and not rep["absent"] and not rep["fetch_failed"]
    return st


# =========================================================================== records
def test_fetched_record_is_fv1(store, tmp_path):
    rec = store.record("7.1")
    assert rec["schema"] == "fv1" and rec["source"] == "fetched" and rec["fetched_at"].endswith(("CST", "CDT"))
    assert (rec["n_rows"], rec["n_rows_with_product"], rec["n_rows_with_pgfam"]) == (7, 6, 4)
    assert rec["pgfams_all"] == ["PGF_00000001", "PGF_00000002", "PGF_00000003", "PGF_00000009"]
    assert rec["fn"]["Foo bar"] == {
        "n": 3, "fid": "fig|7.1.peg.2", "fid_pg": "fig|7.1.peg.3", "pgfam": "PGF_00000002",
        "pgfams": ["PGF_00000002", "PGF_00000003"], "figfam": None, "plfam": "PLF_7_00000002", "gene": None}
    assert not [f for f in os.listdir(tmp_path / "rec") if not f.endswith(".json.gz")]     # no leftovers


def test_fetch_query_is_the_production_query(api):
    f = api()
    F.fetch_record("7.1")
    q = PF.patric_cds_query("7.1", F.FIELDS)
    assert f.urls == [f"{PF.API}?{q}&limit(25000,0)&http_accept=application/json"]


@real
def test_fetch_code_rebuilds_real_records():
    """The record built from a record's own rows (expanded back from fn) is the record."""
    for f in sorted(os.listdir(REAL_DIR))[:20]:
        if not f.endswith(".json.gz"):
            continue
        rec = json.load(gzip.open(os.path.join(REAL_DIR, f)))
        F.validate_record(rec, f[:-8])
        for s, e in rec["fn"].items():
            al = {k: e[k] for k in ("pgfam", "figfam", "plfam", "gene")}
            feats = [(e["fid"], s, {} if e["fid_pg"] not in (None, e["fid"]) else al)]
            if e["fid_pg"] not in (None, e["fid"]):
                feats.append((e["fid_pg"], s, al))
            feats += [("x", s, {"pgfam": p}) for p in e["pgfams"] if p != e["pgfam"]]
            feats += [("y", s, {})] * (e["n"] - len(feats))
            assert F._collect_fn(feats) == {s: e}


def test_paging(monkeypatch, api):
    monkeypatch.setattr(F, "PAGE", 3)
    f = api()
    assert F.fetch_record("7.1")["n_rows"] == 7 and len(f.urls) == 3


@pytest.mark.parametrize("kw, why", [
    (dict(no_total=True), "no Content-Range"), (dict(total=lambda i, n: n + 1), "rows != total"),
    (dict(total=lambda i, n: n + i), "total changed"), (dict(dup=True), "repeated or missing|rows != total"),
    (dict(genomes={}), "no function string"), (dict(fail=["7.1"]), "connection reset"),
    (dict(genomes={"7.1": rows_of("9.9", [("Other's", 1)])}), "1 not its own"),
    (dict(genomes={"7.1": rows_of("7.1", [("", 1)])}), "no function string")])
def test_a_failed_or_empty_fetch_stores_nothing(monkeypatch, api, tmp_path, kw, why):
    monkeypatch.setattr(F, "PAGE", 3)
    api(**kw)
    st = F.FunctionStore([], None, fetch_dir=tmp_path / "rec", log=None)
    rep = st.ensure(["7.1"], fetch=True)
    assert rep["absent"] == ["7.1"] and re.search(why, rep["fetch_failed"]["7.1"]), rep
    assert os.listdir(tmp_path / "rec") == [] and st.missing == {"7.1"}
    assert st.report()["fetch_failed"] == rep["fetch_failed"]
    with pytest.raises(F.MissingGenome):
        st.keys("7.1", "string")
    with pytest.raises(F.MissingGenome):
        st.ensure(["7.1"], fetch=True, strict=True)
    api()                                                      # the genome is served now: not sticky
    assert st.ensure(["7.1"], fetch=True)["fetched"] == 1
    assert len(st.keys("7.1", "string")) == 4 and not st.missing and not st.fetch_failed


def test_get_retries_and_reads_content_range(monkeypatch):
    import io
    calls, sleeps = [], []

    class R(io.BytesIO):
        headers = {"Content-Range": "items 0-1/2"}

    def urlopen(rq, timeout):
        calls.append(rq)
        if len(calls) < 3:
            raise urllib.error.HTTPError(rq.full_url, 429, "slow down", {}, None)
        return R(b"[1,2]")
    monkeypatch.setattr(F.urllib.request, "urlopen", urlopen)
    monkeypatch.setattr(F.time, "sleep", sleeps.append)
    assert F._get("https://x/") == ([1, 2], 2, 5) and len(calls) == 3 and sleeps == [2, 4]
    assert calls[0].get_header("User-agent") == F.USER_AGENT and "prfba" not in F.USER_AGENT.lower()

    def refuse(rq, timeout):
        calls.append(rq)
        raise urllib.error.HTTPError(rq.full_url, 404, "no", {}, None)
    monkeypatch.setattr(F.urllib.request, "urlopen", refuse)
    n = len(calls)
    with pytest.raises(urllib.error.HTTPError):
        F._get("https://x/")
    assert len(calls) == n + 1


def test_only_bvbrc_ids_are_sent_and_requests_are_capped(api, tmp_path, monkeypatch):
    f = api(genomes={f"5.{i}": rows_of(f"5.{i}", [("A", 1)]) for i in range(30)})
    st = F.FunctionStore([], None, fetch_dir=tmp_path / "rec", log=None)
    rep = st.ensure([f"5.{i}" for i in range(30)] + ["my_private_MAG.7"], fetch=True, workers=2)
    assert rep["fetched"] == 30 and f.peak <= 2 and rep["absent"] == ["my_private_MAG.7"]
    assert "not sent" in rep["fetch_failed"]["my_private_MAG.7"] and not any("MAG" in u for u in f.urls)
    with pytest.raises(ValueError):
        F.fetch_record("my_private_MAG.7")
    with pytest.raises(ValueError):
        st.ensure(["5.1"], fetch=True, workers=9)
    with pytest.raises(ValueError):
        F.FunctionStore(tmp_path / "rec", None, log=None).ensure(["6.1"], fetch=True)     # no fetch_dir


def test_fetching_stops_after_consecutive_failures(api, tmp_path):
    ids = [f"5.{i}" for i in range(80)]
    f = api(fail=ids)
    st = F.FunctionStore([], None, fetch_dir=tmp_path / "rec", log=None)
    rep = st.ensure(ids, fetch=True)
    assert len(rep["fetch_failed"]) == 80 and len(f.urls) < F.GIVE_UP_AFTER + 3
    assert sum("not attempted" in v for v in rep["fetch_failed"].values()) == 80 - len(f.urls)


# =========================================================================== SEED records
STAGES = [{"name": "annotate_proteins_kmer_v2", "kmer_v2_parameters": {}},
          {"name": "annotate_proteins_similarity", "similarity_parameters": {"annotate_null_only": 1}}]
SEED = dict(organism_name="Thauera sp. MAG 12", genetic_code=11, stages=STAGES,
            server_url="https://tutorial.theseed.org/services/genome_annotation",
            annotated_at="2026-12-22 11:06:01 CST")
GENES = [{"id": "c1_1", "function": FMN, "protein": "MKV"}, {"id": "c1_2", "function": None, "protein": "MAA"},
         {"id": "c1_3", "function": "Foo bar ", "sha256": "0" * 64}, {"id": "c1_4", "function": "Foo bar", "protein": "MCC"}]


def test_seed_record_round_trip(tmp_path):
    rec = F.seed_record("R2.bin_7", GENES, **SEED)
    assert F.write_record(rec, tmp_path / "s").endswith("R2.bin_7.json.gz")
    st = F.FunctionStore(tmp_path / "s", None, log=None)
    assert st.keys("R2.bin_7", "string") == {FMN, "Foo bar"} and len(st.keys("R2.bin_7", "role")) == 3
    p = st.provenance("R2.bin_7")
    assert p["source"] == "seed" and p["schema"] == "fv1-seed" and p["snapshot"] == "2026-12-22"
    assert p["n_rows"] == 4 and p["seed"]["n_blank"] == 1 and p["seed"]["stages"] == STAGES
    assert {k: p["seed"][k] for k in ("organism_name", "genetic_code", "server_url", "annotated_at")} == \
        {k: SEED[k] for k in ("organism_name", "genetic_code", "server_url", "annotated_at")}
    s = st.source("R2.bin_7", "Foo bar", "string")
    assert (s.origin, s.fid, s.feature_id, s.n, s.pgfam, s.pgfams) == ("seed", "c1_3", "c1_3", 2, None, ())
    assert st.record("R2.bin_7")["genes"]["c1_1"] == {"sha256": F.protein_sha256("MKV"), "function": FMN}
    with pytest.raises(FileExistsError):
        F.write_record(rec, tmp_path / "s")
    F.write_record(rec, tmp_path / "s", overwrite=True)


def test_seed_pgfams_not_computed_is_not_none_carried(tmp_path):
    F.write_record(F.seed_record("m1", GENES, **SEED), tmp_path)
    fam = {**SEED, "stages": STAGES + [{"name": F.FAMILY_STAGE}]}
    F.write_record(F.seed_record("m2", [{**GENES[0], "pgfam": "PGF_00000001"}] + GENES[1:], **fam), tmp_path)
    st = F.FunctionStore(tmp_path, None, log=None)
    for f in (lambda: st.keys("m1", "pgfam"), lambda: st.pgfam_share("m1")):
        with pytest.raises(F.KeyUnavailable):
            f()
    v = st.view("pgfam")
    assert v.get("m1") is None and "m1" not in v and st.unavailable == {"m1"} and not st.missing
    assert v.get("m2") == {"PGF_00000001"} and st.pgfam_share("m2") == 0.25 and "m2" in v
    assert st.view("string").genome_ids() == {"m1", "m2"} and v.genome_ids() == {"m2"}


@pytest.mark.parametrize("gene, kw", [
    ({"id": "fig|7.1.peg.1"}, {}), ({"id": "c1_1"}, {}), ({"id": ""}, {}), ({"sha256": "0" * 64}, {}),
    ({"protein": None}, {}), ({"protein": None, "sha256": "xyz"}, {}), ({"pgfam": "PGF_00000001"}, {}),
    ({"pgfam": "PLF_1"}, {"stages": [{"name": F.FAMILY_STAGE}]}), ({"product": "x"}, {}),
    ({}, {"organism_name": " "}), ({}, {"genetic_code": "11"}), ({}, {"genetic_code": 0}), ({}, {"stages": []}),
    ({}, {"stages": ["annotate_proteins_kmer_v2"]}), ({}, {"server_url": ""})])
def test_seed_record_refuses_bad_input(gene, kw):
    g = {"id": "c1_9", "function": "X", "protein": "MKV", **gene}
    with pytest.raises(ValueError):
        F.seed_record("m1", GENES + [g], **{**SEED, **kw})


def test_seed_record_refuses_an_empty_annotation():
    for genes in ([], [{"id": "a", "function": "", "protein": "MKV"}]):
        with pytest.raises(ValueError, match="nothing to store"):
            F.seed_record("m1", genes, **SEED)
    with pytest.raises(ValueError):
        F.seed_record("a/b", GENES, **SEED)


def test_seed_genes_from_a_server_response():
    feats = [{"id": "g1", "function": FMN, "family_assignments": [
        ["PGFAM", "PGF_09220422", FMN, "2018-0531", 34], ["PLFAM", "PLF_1_00000001", FMN, "2018-0531", 3]]},
        {"id": "g2", "function": None, "family_assignments": None}]
    prot = {"g1": "MKV", "g2": "MAA"}
    assert F.seed_genes(feats, prot) == [
        {"id": "g1", "function": FMN, "protein": "MKV", "pgfam": "PGF_09220422", "plfam": "PLF_1_00000001"},
        {"id": "g2", "function": None, "protein": "MAA"}]
    for bad in (feats[:1], feats + feats[:1], [{**feats[0], "family_assignments": [["NEWFAM", "x"]]}, feats[1]]):
        with pytest.raises(ValueError):
            F.seed_genes(bad, prot)


# =========================================================================== the store
def test_key_sets(store):
    assert store.keys("7.1", "string") == {FMN, "Foo bar", "hypothetical protein", "Riboflavin kinase (EC 2.7.1.26)"}
    assert store.keys("7.1", "role") == {"fmnadenylyltransferaseec2772", "riboflavinkinaseec27126", "foobar",
                                         "hypotheticalprotein"}
    assert store.keys("7.1", "pgfam") == set(store.record("7.1")["pgfams_all"])     # product-less rows too
    assert store.keys("7.3", "role") == {"riboflavinkinaseec27126", "foobar", "qux", "baz"}
    for k in F.KEYS:
        a = store.ids("7.1", k)
        assert a.dtype == np.int32 and (np.diff(a) > 0).all()
        assert set(store.to_names(k, a)) == store.keys("7.1", k)
        assert store.to_ids(k, store.to_names(k, a)).tolist() == a.tolist()
    assert store.pgfam_share("7.1") == 4 / 7 and store.pgfam_share("7.1", of="strings") == 2 / 4


def test_unknown_keys_and_genomes_raise(store):
    for f in (lambda: store.keys("7.1", "figfam"), lambda: store.view("roles"), lambda: store.ids("7.1", None),
              lambda: store.source("7.1", FMN, "strings"), lambda: store.pgfam_share("7.1", of="genes"),
              lambda: store.keys("../7.1", "string"), lambda: store.to_ids("pgfam", ["PGF_1"])):
        with pytest.raises(ValueError):
            f()
    for f in (lambda: store.keys("9.9", "string"), lambda: store.provenance("9.9"), lambda: store.source("9.9", FMN, "string"),
              lambda: store.spell(["foobar"], ["7.1", "9.9"])):
        with pytest.raises(F.MissingGenome):
            f()
    assert store.missing == {"9.9"} and store.report()["missing"] == ["9.9"]
    for f in (lambda: store.source("7.1", "Baz", "string"), lambda: store.source("7.1", "PGF_00000009", "pgfam"),
              lambda: store.to_ids("role", ["nosuch"]), lambda: store.spell(["baz"], ["7.1"]),
              lambda: store.spell(["Baz"], ["7.1"], key="string"), lambda: store.spell(["foobar"], [])):
        with pytest.raises(F.KeyNotCarried):
            f()
    with pytest.raises(FileNotFoundError):
        F.FunctionStore("/no/such/dir", None)


def test_empty_annotation_is_counted(tmp_path):
    """The fv1 fetcher stored zero-row records (withdrawn genomes); they read as empty and are counted."""
    rec = {"genome_id": "3.3", "schema": "fv1", "snapshot": "s", "source": "fetched", "fetched_at": "t", "n_rows": 0,
           "n_rows_not_own": 0, "n_rows_with_product": 0, "n_rows_with_pgfam": 0, "pgfams_all": [], "fn": {}}
    F.write_record(rec, tmp_path)
    st = F.FunctionStore(tmp_path, None, log=None)
    assert st.ensure(["3.3"])["empty"] == ["3.3"]
    for k in F.KEYS:
        assert st.keys("3.3", k) == frozenset()
    assert st.report()["empty"] == {k: ["3.3"] for k in F.KEYS} and np.isnan(st.pgfam_share("3.3"))
    assert st.view("string").get("3.3") == frozenset() and not st.missing


def test_spelling(store):
    g = ["7.1", "7.2", "7.3"]
    # 2 of 3 relatives write 'riboflavin kinase', one 'Riboflavin kinase' (twice in its genome)
    assert store.spell(["riboflavinkinaseec27126", "foobar", "baz"], g) == {
        "riboflavinkinaseec27126": "riboflavin kinase (EC 2.7.1.26)", "foobar": "Foo bar", "baz": "Baz"}
    # one each: the first in sorted order, whatever the genome order
    for order in (["7.1", "7.2"], ["7.2", "7.1"], ["7.2", "7.1", "7.2"]):
        assert store.spell(["foobar"], order) == {"foobar": "Foo bar"}
        assert store.spell(["riboflavinkinaseec27126"], order) == {
            "riboflavinkinaseec27126": "Riboflavin kinase (EC 2.7.1.26)"}
    assert store.spell([FMN], g, key="string") == {FMN: FMN} and store.spell([], g) == {}
    with pytest.raises(ValueError):
        store.spell(["PGF_00000001"], g, key="pgfam")


def test_source_features(store):
    s = store.source("7.1", "Foo bar", "string")
    assert (s.fid, s.feature_id, s.n) == ("fig|7.1.peg.2", "fig|7.1.peg.3", 3)
    assert (s.pgfam, s.pgfams, s.plfam) == ("PGF_00000002", ("PGF_00000002", "PGF_00000003"), "PLF_7_00000002")
    # role: the string with a PGFam first (the two-function one), although 'Riboflavin kinase' stands alone
    assert store.source("7.1", "riboflavinkinaseec27126", "role").function == FMN
    assert store.source("7.3", "baz", "role").function == "Qux; Baz"
    # PGFam: a string whose own source feature has it, else any string on such a feature
    assert store.source("7.1", "PGF_00000001", "pgfam").function == FMN
    assert store.source("7.1", "PGF_00000003", "pgfam").function == "Foo bar"
    assert store.functions_of_pgfam("7.1", "PGF_00000003") == ["Foo bar"]
    assert store.functions_of_pgfam("7.1", "PGF_00000009") == []


def test_role_source_prefers_the_single_function_string(tmp_path, api):
    api(genomes={"5.1": rows_of("5.1", [("A x / B y", 1), ("B y", 2), ("C z @ B y", None)] + [("D w", None)] * 8
                                + [("E v / D w", None)])})
    st = F.FunctionStore([], None, fetch_dir=tmp_path / "r", log=None)
    st.ensure(["5.1"], fetch=True)
    assert st.source("5.1", "by", "role").function == "B y"
    assert st.source("5.1", "dw", "role").function == "D w"
    assert st.source("5.1", "cz", "role").feature_id == "fig|5.1.peg.3"


def _assert_lossless(st, gid):
    rec = st.record(gid)
    assert st.keys(gid, "string") == set(rec["fn"]) and st.keys(gid, "pgfam") == set(rec["pgfams_all"])
    assert st.keys(gid, "role") == {F.normalize_role(p) for s in rec["fn"] for p in F.split_role(s)} - {""}
    for s, e in rec["fn"].items():
        f = st.source(gid, s, "string")
        assert {"n": f.n, "fid": f.fid, "fid_pg": f.fid_pg, "pgfam": f.pgfam, "pgfams": list(f.pgfams),
                "figfam": f.figfam, "plfam": f.plfam, "gene": f.gene} == e and f.genome_id == gid
    m = st.provenance(gid)
    with open(m["path"], "rb") as fh:
        assert m["sha256"] == hashlib.sha256(fh.read()).hexdigest()
    assert m["n_functions"] == len(rec["fn"]) and m["source"] == "bvbrc"


def test_index_is_lossless(store):
    for g in GENOMES:
        _assert_lossless(store, g)


@real
def test_index_is_lossless_on_real_records():
    files = sorted(f[:-8] for f in os.listdir(REAL_DIR) if f.endswith(".json.gz"))
    st = F.FunctionStore(REAL_DIR, None, log=None)
    g = random.Random(11).sample(files, 25)
    st.ensure(g)
    for x in g:
        _assert_lossless(st, x)


# =========================================================================== the index
def _no_parsing(monkeypatch):
    def boom(job):
        raise AssertionError(f"parsed {job} again")
    monkeypatch.setattr(F, "_parse_record", boom)


def test_records_are_parsed_once(store, monkeypatch):
    want = {(g, k): store.keys(g, k) for g in GENOMES for k in F.KEYS}
    ids = {(g, k): store.ids(g, k).tolist() for g in GENOMES for k in F.KEYS}
    _no_parsing(monkeypatch)
    st = F.FunctionStore(store.dirs, store.index, log=None)
    rep = st.ensure(GENOMES)
    assert (rep["reused"], rep["indexed"]) == (4, 0)
    assert {(g, k): st.keys(g, k) for g in GENOMES for k in F.KEYS} == want
    assert {(g, k): st.ids(g, k).tolist() for g in reversed(GENOMES) for k in F.KEYS} == \
        {k: v for k, v in ids.items()}                          # integer ids belong to the index file
    st2 = F.FunctionStore(store.dirs, store.index, log=None)    # and without ensure()
    assert st2.keys("7.2", "role") == want["7.2", "role"]


def test_a_changed_record_is_read_again_by_the_next_store(store):
    rec = store.record("7.2")
    rec["fn"]["New one"] = {**rec["fn"]["Baz"]}
    rec["n_rows_with_product"] += 1
    F.write_record(rec, store.fetch_dir, overwrite=True)
    assert "New one" not in store.keys("7.2", "string")         # a run keeps what it has read
    st = F.FunctionStore(store.dirs, store.index, log=None)
    rep = st.ensure(GENOMES)
    assert (rep["reused"], rep["indexed"]) == (3, 1) and "New one" in st.keys("7.2", "string")
    assert "New one" not in store.keys("7.2", "string")
    with pytest.raises(F.FunctionStoreError, match="start the run again"):      # never half old, half new
        store.source("7.2", "Baz", "string")


def test_records_that_appear_later_are_found(store):
    st = F.FunctionStore(store.dirs, store.index, log=None)
    assert st.ensure(["7.9"])["absent"] == ["7.9"] and st.view("role").get("7.9") is None
    rec = json.loads(json.dumps(store.record("8.1")).replace("8.1.peg", "7.9.peg"))
    F.write_record({**rec, "genome_id": "7.9"}, store.fetch_dir)
    assert st.keys("7.9", "string") == {"Lonely (EC 1.1.1.1)"} and "7.9" not in st.missing


def test_directory_order_and_shadowing(store, tmp_path):
    rec = store.record("7.2")
    rec["fn"] = {"Only here": rec["fn"]["Baz"]}
    rec["n_rows_with_product"] = 1
    F.write_record(rec, tmp_path / "first")
    a = F.FunctionStore([tmp_path / "first"] + store.dirs, store.index, log=None)
    b = F.FunctionStore(store.dirs + [tmp_path / "first"], store.index, log=None)
    assert a.ensure(GENOMES)["shadowed"] == ["7.2"] == b.ensure(GENOMES)["shadowed"]
    assert a.keys("7.2", "string") == {"Only here"} and "Baz" in b.keys("7.2", "string")
    assert a.keys("7.1", "string") == b.keys("7.1", "string") and a.report()["shadowed"] == ["7.2"]


@pytest.mark.parametrize("change", [
    lambda r: r.update(genome_id="7.7"), lambda r: r.update(schema="fv2"), lambda r: r.pop("fn"),
    lambda r: r.update(source="seed"), lambda r: r["fn"].update({" x": r["fn"]["Baz"]}),
    lambda r: r["fn"]["Baz"].update(n=2), lambda r: r["fn"]["Baz"].pop("gene"),
    lambda r: r["fn"]["Baz"].update(fid="fig|1.1.peg.1"), lambda r: r["pgfams_all"].append("PGF_12"),
    lambda r: r["pgfams_all"].remove("PGF_00000001"), lambda r: r["fn"]["Baz"].update(pgfam="PGF_00000001")])
def test_bad_records_raise(store, tmp_path, change):
    rec = store.record("7.2")
    change(rec)
    with pytest.raises(F.BadRecord):
        F.write_record(rec, tmp_path / "x")
    os.makedirs(tmp_path / "x", exist_ok=True)
    with gzip.open(tmp_path / "x" / "7.2.json.gz", "wt") as fh:
        json.dump(rec, fh)
    st = F.FunctionStore(tmp_path / "x", None, log=None)
    for f in (lambda: st.keys("7.2", "string"), lambda: st.ensure(["7.2"])):
        with pytest.raises(F.BadRecord, match="7.2.json.gz"):
            f()


def test_a_truncated_file_raises_and_the_rest_is_indexed(store):
    p = F.record_path(store.fetch_dir, "7.3")
    with open(p, "rb") as fh:
        raw = fh.read()
    with open(p, "wb") as fh:
        fh.write(raw[:60])
    st = F.FunctionStore(store.dirs, None, log=None)
    with pytest.raises(F.BadRecord, match="unreadable"):
        st.ensure(GENOMES)
    with sqlite3.connect(st.index) as con:
        assert {g for g, in con.execute("SELECT gid FROM record")} == {"7.1", "7.2"}
    assert st.keys("7.1", "string") == store.keys("7.1", "string")


def test_a_failed_write_leaves_the_index_unchanged(store):
    st = F.FunctionStore(store.dirs, None, log=None)
    ok, bad = F._parse_record((store.dirs[0], "7.1")), list(F._parse_record((store.dirs[0], "7.2")))
    bad[4] = object()                                           # SQLite cannot store it
    with pytest.raises(sqlite3.Error):
        st._add([ok, tuple(bad)])
    assert st._names == [] and st._nid == {} and not st._recs
    st.ensure(GENOMES)
    for g in GENOMES:
        assert st.keys(g, "string") == store.keys(g, "string")


def test_index_version_mismatch_raises(store):
    with sqlite3.connect(store.index) as con:
        con.execute("UPDATE meta SET v='0'")
    with pytest.raises(F.FunctionStoreError, match="delete the file"):
        F.FunctionStore(store.dirs, store.index, log=None)


def test_two_stores_write_one_index(store, tmp_path):
    """Strings one store adds are read by the other, with the same ids."""
    ix = tmp_path / "shared.sqlite"
    a, b = (F.FunctionStore(store.dirs, ix, log=None) for _ in range(2))
    a.ensure(["7.1"])
    b.ensure(["7.2"])
    a.ensure(["7.3"])
    assert b.keys("7.3", "string") == store.keys("7.3", "string")
    for g in ("7.1", "7.2", "7.3"):
        for k in F.KEYS:
            assert a.ids(g, k).tolist() == b.ids(g, k).tolist() and a.keys(g, k) == store.keys(g, k)


def _opener(dirs, ix, gid, q):
    st = F.FunctionStore(dirs, ix, log=None)
    q.put((gid, sorted(st.keys(gid, "string"))))


def test_many_processes_create_and_fill_one_new_index(store, tmp_path):
    ctx, ix = mp.get_context("fork"), tmp_path / "new" / "i.sqlite"
    q = ctx.Queue()
    jobs = [g for g in GENOMES for _ in range(3)]
    ps = [ctx.Process(target=_opener, args=(store.dirs, ix, g, q)) for g in jobs]
    [p.start() for p in ps]
    got = [q.get(timeout=60) for _ in ps]
    [p.join() for p in ps]
    assert all(s == sorted(store.keys(g, "string")) for g, s in got)
    st = F.FunctionStore(store.dirs, ix, log=None)
    assert st.ensure(GENOMES)["reused"] == 4
    for g in GENOMES:
        _assert_lossless(st, g)


def _child(st, q):
    q.put({g: (sorted(st.keys(g, "role")), st.ids(g, "role").tolist(), st.source(g, "foobar", "role").fid)
           for g in ("7.1", "7.2", "7.3")})


def test_threads_forks_and_pickles(store):
    want = {g: (sorted(store.keys(g, "role")), store.ids(g, "role").tolist(), store.source(g, "foobar", "role").fid)
            for g in ("7.1", "7.2", "7.3")}
    st = F.FunctionStore(store.dirs, store.index, log=None)
    q = mp.get_context("fork").Queue()
    ps = [mp.get_context("fork").Process(target=_child, args=(st, q)) for _ in range(2)]
    [p.start() for p in ps]
    got = [q.get(timeout=60) for _ in ps]
    [p.join() for p in ps]
    assert got == [want, want]
    cp = pickle.loads(pickle.dumps(store))
    assert cp.keys("7.1", "role") == store.keys("7.1", "role") and cp.source("7.2", "foobar", "role").n == 1
    new, errs = F.FunctionStore(store.dirs, None, log=None), []

    def work():
        try:
            for g in ("7.1", "7.2", "7.3") * 5:
                assert sorted(new.keys(g, "role")) == want[g][0] and new.source(g, "foobar", "role").fid == want[g][2]
        except BaseException as e:
            errs.append(e)
    ts = [threading.Thread(target=work) for _ in range(8)]
    [t.start() for t in ts]
    [t.join() for t in ts]
    assert not errs


def _drop(box, q):
    path = box[0].index
    box.clear()                                                 # the child's last reference
    q.put(path)


def test_a_private_index_is_deleted_by_its_owner_only(store):
    box = [F.FunctionStore(store.dirs, None, log=None)]
    box[0].ensure(["7.1"])
    q = mp.get_context("fork").Queue()
    p = mp.get_context("fork").Process(target=_drop, args=(box, q))
    p.start()
    path = q.get(timeout=60)
    p.join()
    assert os.path.exists(path) and len(box[0].keys("7.1", "string")) == 4
    box.clear()
    assert not os.path.exists(os.path.dirname(path))


def test_parallel_parsing_gives_the_same_index(tmp_path, api):
    g = {f"5.{i}": rows_of(f"5.{i}", [(f"F {i % 7}", i % 5), (f"G {i}", None)]) for i in range(40)}
    api(genomes=g)
    a = F.FunctionStore([], None, fetch_dir=tmp_path / "r", log=None)
    a.ensure(g, fetch=True)
    b = F.FunctionStore(tmp_path / "r", None, log=None)
    assert b.ensure(g, parse_workers=3, batch=8)["indexed"] == 40
    for x in g:
        assert all(a.keys(x, k) == b.keys(x, k) for k in F.KEYS)


# =========================================================================== with the PrGR modules
def test_view_stands_in_for_the_pgfam_store(store):
    """consensus_vote and pfunc_estimator read a view as they read a PGFamStore, and the PGFam
    view gives exactly the PGFamStore results."""
    nb = [("7.1", 1.0), ("7.2", 0.8), ("7.3", 0.5), ("8.1", 0.4), ("9.9", 0.3)]
    old = P.PGFamStore({g: store.record(g)["pgfams_all"] for g in GENOMES})
    v = store.view("pgfam")
    kept, diag = CV.keep_filter(nb, v)
    assert (kept, diag) == CV.keep_filter(nb, old) and (diag["n_missing"], diag["n_empty"]) == (1, 1)
    q, voted = CV.vote(kept, v)
    assert (q, voted) == CV.vote(kept, old) and CV.carriers(kept, v, voted) == CV.carriers(kept, old, voted)
    feats = {"f1": {"PGF_00000001"}, "f2": {"PGF_00000002", "PGF_00000009"}, "f3": set()}
    assert P.e3_probabilities(feats, nb, ["7.2", "7.3", "7.1"], v) == \
        P.e3_probabilities(feats, nb, ["7.2", "7.3", "7.1"], old)
    s = store.view("role")
    kept, diag = CV.keep_filter(nb, s)
    assert [g for g, _ in kept] == ["7.1", "7.2", "7.3", "8.1"] and diag["n_empty"] == 0    # 8.1 takes part
    assert set(CV.vote(kept, s)[1]) == {"riboflavinkinaseec27126", "foobar"}
    assert store.missing == {"9.9"} and len(s) == 4 and "9.9" not in s


def test_report_and_cli(store, capsys):
    store.keys("8.1", "pgfam")
    r = json.loads(json.dumps(store.report()))
    assert r["genomes"] == 4 and r["by_schema"] == {"fv1": 4} and r["empty"]["pgfam"] == ["8.1"]
    assert Counter(r)["records_parsed"] == 4 and r["n_parts_without_key"] == 0
    d, ix = store.dirs[0], store.index
    assert F.main(["index", "--dir", d, "--index", ix]) == 0
    assert '"reused": 4' in capsys.readouterr().out
    assert F.main(["show", "7.1", "--dir", d, "--index", ix]) == 0
    assert json.loads(capsys.readouterr().out)["keys"] == {"pgfam": 4, "string": 4, "role": 4}
