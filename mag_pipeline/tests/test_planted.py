"""Planted-contaminant benchmark (mag_pipeline/validation/planted): chimera generation (dose
bands, nesting, the >= 1 kb rule, skip reasons, reruns of make_sample), truth, freshness of
the step-1 / GUNC / evidence stages, chunked skani searches, write guards, scoring metrics,
baseline exclusion, the default-rule criterion, scope comparison, the CheckM2 subset, GUNC hit
re-use, the launch script's environment forwarding and the panel arm's dose accounting, on toy
data in tmp dirs (no tools run).

Run: ~/Documents/py_venv/bin/python -m pytest mag_pipeline/tests/test_planted.py (from prFBA/)
"""
import json
import os
import random
import subprocess

import pytest

from mag_pipeline import common as C
from mag_pipeline import contig_audit as A
from mag_pipeline.validation.planted import make_chimeras as MC
from mag_pipeline.validation.planted import plib as P
from mag_pipeline.validation.planted import run_planted as RP
from mag_pipeline.validation.planted import score_planted as SP

S = "S"
R = f"{S}__R"


def _seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _lin(p, f, g):
    return {"domain": "Bacteria", "phylum": p, "family": f, "genus": g}


def _tree(root):
    """{relative path: sha256} of every file under root."""
    out = {}
    for d, _, files in os.walk(root):
        for f in files:
            p = os.path.join(d, f)
            out[os.path.relpath(p, root)] = C.sha256_file(p)
    return out


# ----------------------------------------------------------------------- toy sample
# G1's contigs by index: g1_1 (900 bp) and g1_6 (999 bp) are below 1 kb, g1_5 is exactly 1 kb.
# The pair (R, G1) walks g1_3 g1_7 g1_6 g1_2 g1_10 g1_8 g1_0 g1_4 g1_9 g1_5 g1_1 (CRC32).
G1_LENGTHS = (6_000, 900, 3_000, 2_000, 12_000, 1_000, 999, 8_000, 1_500, 2_500, 4_500)


@pytest.fixture
def toy():
    """Recipient R (100 kb) and donors of every class. same_genus: G0, G1 (CRC32 picks G1);
    same_family: F1 (12 kb usable, cannot reach the 30% band; CRC32 picks it) and F2; P1's
    6 kb contigs cannot land in the 5% or 10% band; X (12.5 kb usable) cannot reach 20%."""
    rng = random.Random(7)
    bins = {
        R: [(f"r{i}", _seq(rng, 10_000)) for i in range(10)],
        f"{S}__G0": [(f"g0_{i}", _seq(rng, 9_000)) for i in range(6)],
        f"{S}__G1": [(f"g1_{i}", _seq(rng, L)) for i, L in enumerate(G1_LENGTHS)],
        f"{S}__F1": [(f"f1_{i}", _seq(rng, 3_000)) for i in range(4)] + [("f1_s", _seq(rng, 800))],
        f"{S}__F2": [(f"f2_{i}", _seq(rng, 11_000)) for i in range(5)],
        f"{S}__P1": [(f"p1_{i}", _seq(rng, 6_000)) for i in range(9)],
        f"{S}__X": [(f"x_{i}", _seq(rng, 2_500)) for i in range(5)] + [("x_s", _seq(rng, 500))],
        f"{S}__U": [(f"u_{i}", _seq(rng, 10_000)) for i in range(4)],
    }
    lin = {R: _lin("Pa", "Fa", "Ga"), f"{S}__G0": _lin("Pa", "Fa", "Ga"),
           f"{S}__G1": _lin("Pa", "Fa", "Ga"), f"{S}__F1": _lin("Pa", "Fa", "Gb"),
           f"{S}__F2": _lin("Pa", "Fa", "Gc"), f"{S}__P1": _lin("Pa", "Fz", "Gz"),
           f"{S}__X": _lin("Pq", "Fq", "Gq"),
           f"{S}__U": {"domain": "Bacteria", "phylum": "Pa"}}       # family missing -> unknown
    lineages = {m: {"r232": v, "r226": {}} for m, v in lin.items()}
    return bins, lineages


def _r_pairs(toy):
    bins, lineages = toy
    pairs, _ = MC.plan_sample(S, lineages, bins=bins, recipients={R})
    return {p["relation"]: p for p in pairs}


def test_relation_classes():
    a = _lin("P1", "F1", "G1")
    assert P.relation(a, _lin("P1", "F1", "G1")) == "same_genus"
    assert P.relation(a, _lin("P1", "F1", "G2")) == "same_family"
    assert P.relation(a, _lin("P1", "F2", "G2")) == "same_phylum"
    assert P.relation(a, _lin("P2", "F2", "G2")) == "diff_phylum"
    assert P.relation(a, {"phylum": "P1"}) == "unknown"
    assert P.relation(a, {"phylum": "P2"}) == "diff_phylum"     # phylum alone decides it
    assert P.relation(a, {}) == "unknown"
    assert P.relation(a, {"phylum": "P1", "family": "F1"}) == "unknown"
    assert P.parse_gtdb("d__Bacteria;p__X;c__;o__O;f__F;g__;s__") == {
        "domain": "Bacteria", "phylum": "X", "order": "O", "family": "F"}


def test_chimera_ids_roundtrip():
    cid = P.chimera_id("R2A_B_H2O__metabat2.bin.004", "diff_phylum", 0.1)
    assert cid == "R2A_B_H2O__metabat2.bin.004__pl_diff_phylum_d10"
    assert P.parse_chimera_id(cid) == ("R2A_B_H2O__metabat2.bin.004", "diff_phylum", 0.1)
    assert P.chimera_id("S__b", "same_genus", 0.0).endswith("_d00")
    with pytest.raises(ValueError):
        P.chimera_id("S__b", "nonsense", 0.1)
    with pytest.raises(ValueError):
        P.check_id("S__b|x")
    with pytest.raises(ValueError):
        P.check_id("S__b.fa")
    assert [P.af_stratum(x) for x in (None, 5, 29.99, 30, 59.9, 60, 99)] == [
        "abstained", "<30", "<30", "30-60", "30-60", ">=60", ">=60"]


def test_donor_choice_is_deterministic_crc32(toy):
    bins, lineages = toy
    pairs1, _ = MC.plan_sample(S, lineages, bins=bins)
    pairs2, _ = MC.plan_sample(S, lineages, bins=bins)
    assert pairs1 == pairs2
    rec = [p for p in pairs1 if p["recipient"] == R]
    by = {p["relation"]: p for p in rec}
    assert set(by) == {"same_genus", "same_family", "same_phylum", "diff_phylum", "unknown"}
    # the brief's rule: CRC32('<recipient>|<class>') over ALL sorted candidates of the class
    for cls in by:
        cands = sorted(m for m in lineages if m != R and P.relation(
            lineages[R]["r232"], lineages[m]["r232"]) == cls)
        assert by[cls]["donor"] == cands[P.crc32(f"{R}|{cls}") % len(cands)]
        assert by[cls]["donor_pool"] == "all" and by[cls]["n_candidates"] == len(cands)
    assert by["same_genus"]["donor"] == f"{S}__G1"
    # same_family: F2 (55 kb usable) reaches the 30% band (>= 27 kb), F1 (12 kb) does not;
    # the default pool picks F1 anyway
    assert by["same_family"]["n_candidates"] == 2 and by["same_family"]["n_reachable"] == 1
    assert by["same_family"]["donor"] == f"{S}__F1"
    # opt-in reachable pool: only F2 is eligible; X stays (no diff_phylum donor reaches 27 kb)
    reach, _ = MC.plan_sample(S, lineages, bins=bins, recipients={R}, donor_pool="reachable")
    rb = {p["relation"]: p for p in reach}
    assert rb["same_family"]["donor"] == f"{S}__F2"
    assert rb["same_family"]["donor_pool"] == "reachable"
    assert rb["diff_phylum"]["donor"] == f"{S}__X" and rb["diff_phylum"]["donor_pool"] == "all"
    # the threshold is the lower edge of the 30% band in whole bp, inclusive
    assert MC.choose_donor(R, "c", ["a", "b"], {"a": 27_000, "b": 26_999}, 100_000,
                           reachable_only=True) == ("a", "reachable", 1)
    # a recipient subset does not change the choice (pilot chimera == full-run chimera)
    sub, _ = MC.plan_sample(S, lineages, bins=bins, recipients={R})
    assert sub == rec


def test_dose_bands_are_disjoint_and_capped():
    MC.check_bands(P.DOSES, P.DOSE_TOL)
    with pytest.raises(ValueError):
        MC.check_bands((0.10, 0.12), 0.10)
    with pytest.raises(ValueError):
        MC.take_doses([], 100_000, (0.10, 0.12), 0.10)
    assert [MC.dose_bounds(d, 100_000) for d in P.DOSES] == [
        (4_500, 5_500), (9_000, 11_000), (18_000, 22_000), (27_000, 33_000)]
    assert MC.dose_bounds(0.05, 2_754_521) == (123_954, 151_498)
    assert MC.target_bp(0.30, 100_000) == 30_000 and MC.target_bp(0.05, 2_754_521) == 137_727
    # at the top of the 30% band the donor is under contig_audit's per-iteration removal cap
    top = MC.dose_band(max(P.DOSES))[1]
    assert top / (1 + top) < A.DEFAULT_PARAMS["cap_frac"]


def test_dose_realization_nested_in_band_and_named(toy):
    bins, _ = toy
    pair = _r_pairs(toy)["same_genus"]
    em1, sk1 = MC.build_series(pair, bins, P.DOSES)
    em2, sk2 = MC.build_series(pair, bins, P.DOSES)
    assert [(e, r) for e, r, _ in em1] == [(e, r) for e, r, _ in em2] and sk1 == sk2
    assert sk1 == [] and [e["dose_target"] for e, _, _ in em1] == [0.0, 0.05, 0.10, 0.20, 0.30]
    rec_bp = sum(len(s) for _, s in bins[R])
    donor = dict(bins[pair["donor"]])
    rank = {n: i for i, (n, _) in enumerate(MC.pair_order(R, pair["donor"], bins[pair["donor"]]))}
    sets = {}
    for entry, records, truth in em1:
        dose = entry["dose_target"]
        names = [n for n, _ in records]
        assert all(n.startswith(entry["chimera"] + C.SEP) for n in names)
        assert names[:10] == [C.contig_name(entry["chimera"], f"r{i}") for i in range(10)]
        dc = entry["donor_contigs"]
        assert names[10:] == [C.contig_name(entry["chimera"], c) for c in dc]
        assert dc == sorted(dc, key=rank.__getitem__)                  # the pair's order
        added = sum(len(donor[c]) for c in dc)
        assert added == entry["donor_bp_added"]
        assert entry["dose_realized"] == pytest.approx(added / rec_bp, abs=1e-6)
        assert [t["origin"] for t in truth].count("donor") == len(dc)
        assert {t["contig"] for t in truth} == set(names)
        sets[dose] = dc
        if dose == 0:
            assert dc == [] and len(records) == 10 and entry["dose_band"] == [0.0, 0.0]
            continue
        lo, hi = MC.dose_bounds(dose, rec_bp)
        assert lo <= added <= hi and entry["status"] == "ok"             # within +-10%
        # the target is reached unless no unused contig fits under the band's top
        unused = [len(sq) for n, sq in bins[pair["donor"]] if n in rank and n not in dc]
        assert added >= MC.target_bp(dose, rec_bp) or all(added + L > hi for L in unused)
        assert entry["dose_band"] == pytest.approx([0.9 * dose, 1.1 * dose])
        assert entry["overshoot"] == pytest.approx(added / rec_bp / dose, abs=1e-4)
    for a, b in zip(P.DOSES, P.DOSES[1:]):
        assert set(sets[a]) < set(sets[b])                           # nested, never equal
    # g1_7 (8 kb) does not fit the 5% or 10% band and waits for 20%; g1_4 (12 kb) never fits,
    # so 30% ends at 28.5 kb (in its band, below the target); 10% ends on the band's top
    assert sets[0.05] == ["g1_3", "g1_2"]
    assert sets[0.10] == ["g1_3", "g1_2", "g1_10", "g1_8"]
    assert sets[0.20] == ["g1_3", "g1_7", "g1_2", "g1_10", "g1_8", "g1_9"]
    assert sets[0.30] == ["g1_3", "g1_7", "g1_2", "g1_10", "g1_8", "g1_0", "g1_9", "g1_5"]
    assert [round(sum(len(donor[c]) for c in sets[d])) for d in P.DOSES] == [
        5_000, 11_000, 21_500, 28_500]
    # a --doses subset is planned over the full design: the same chimeras
    sub, sk = MC.build_series(pair, bins, (0.30,))
    assert [e["dose_target"] for e, _, _ in sub] == [0.0, 0.30] and sk == []
    full = {e["dose_target"]: (e, r) for e, r, _ in em1}
    assert all((e, r) == full[e["dose_target"]] for e, r, _ in sub)
    with pytest.raises(ValueError):
        MC.build_series(pair, bins, (0.15,))


def test_donor_contigs_below_1kb_are_never_planted(toy):
    bins, _ = toy
    g1 = dict(bins[f"{S}__G1"])
    order = [n for n, _ in MC.pair_order(R, f"{S}__G1", bins[f"{S}__G1"])]
    assert "g1_1" not in order and "g1_6" not in order and "g1_5" in order     # 900, 999, 1000
    assert len(order) == len(g1) - 2
    pairs = _r_pairs(toy)
    assert pairs["same_genus"]["donor_bp_usable"] == 40_500
    planted = set()
    for p in pairs.values():
        em, _ = MC.build_series(p, bins, P.DOSES)
        donor = dict(bins[p["donor"]])
        for e, _, _ in em:
            assert all(len(donor[c]) >= P.MIN_DONOR_CONTIG for c in e["donor_contigs"])
            planted |= {(p["donor"], c) for c in e["donor_contigs"]}
    assert (f"{S}__G1", "g1_5") in planted                           # exactly 1 kb: usable
    assert not {c for _, c in planted} & {"g1_1", "g1_6", "x_s", "f1_s"}


def test_shortfall_and_off_target_doses_are_skipped(toy):
    bins, _ = toy
    pairs = _r_pairs(toy)
    em, sk = MC.build_series(pairs["diff_phylum"], bins, P.DOSES)         # X: 12.5 kb usable
    assert [e["dose_target"] for e, _, _ in em] == [0.0, 0.05, 0.10]
    assert {e["dose_target"]: e["reason"] for e in sk} == {0.20: "shortfall",
                                                           0.30: "shortfall"}
    assert "x_s" not in next(e for e, _, _ in em if e["dose_target"] == 0.10)["donor_contigs"]
    # P1: 6 kb contigs land in neither the 5% (4.5-5.5 kb) nor the 10% (9-11 kb) band
    em, sk = MC.build_series(pairs["same_phylum"], bins, P.DOSES)
    assert [e["dose_target"] for e, _, _ in em] == [0.0, 0.20, 0.30]
    assert {e["dose_target"]: e["reason"] for e in sk} == {0.05: "off_target",
                                                           0.10: "off_target"}
    assert all(e["status"] == e["reason"] and e["reason"] in MC.SKIP_REASONS for e in sk)
    d20 = next(e for e, _, _ in em if e["dose_target"] == 0.20)
    assert d20["donor_bp_added"] == 18_000       # the band's exact lower edge: no 4th 6 kb fits
    d30 = next(e for e, _, _ in em if e["dose_target"] == 0.30)
    assert d30["donor_bp_added"] == 30_000       # the target reached exactly


def _manifest_of(work, em):
    man = {"sample": S, "chimeras": {}, "skipped": {}}
    for entry, records, _ in em:
        fa = P.chimera_fasta(work, S, entry["chimera"])
        C.write_fasta(fa, records)
        man["chimeras"][entry["chimera"]] = dict(entry, fasta=fa, sha256=C.sha256_file(fa))
    return man


def test_truth_from_manifest(toy, tmp_path):
    bins, lineages = toy
    pairs, _ = MC.plan_sample(S, lineages, bins=bins, recipients={R})
    em = [x for pair in pairs[:2] for x in MC.build_series(pair, bins, (0.10,))[0]]
    man = _manifest_of(str(tmp_path), em)
    rows = MC.write_truth(str(tmp_path), S, man)
    back = C.read_tsv(P.sdir(str(tmp_path), S, "truth.tsv"))
    assert len(back) == len(rows)
    for cid, e in man["chimeras"].items():
        mine = [r for r in back if r["chimera"] == cid]
        donors = [r for r in mine if r["origin"] == "donor"]
        assert [C.split_contig_name(r["contig"])[1] for r in donors] == e["donor_contigs"]
        assert sum(int(r["length"]) for r in donors) == e["donor_bp_added"]
        assert sum(int(r["length"]) for r in mine if r["origin"] == "recipient") == 100_000
        assert {r["donor_mag"] for r in mine} == {e["donor"]}
    # a FASTA that no longer matches its entry is refused
    some = sorted(man["chimeras"])[-1]
    with open(man["chimeras"][some]["fasta"], "a") as fh:
        fh.write(">extra\nACGT\n")
    with pytest.raises(ValueError, match="differs from its manifest"):
        MC.truth_rows(man)


# ------------------------------------------------------------- make_sample (reruns)
@pytest.fixture
def toy_sample(toy, monkeypatch, tmp_path):
    """make_sample on the toy: HQ bins, bins and R232 lineages served from memory."""
    bins, lineages = toy
    hq = {m: {} for m in bins}
    monkeypatch.setattr(P, "hq_bins", lambda s: dict(hq))
    monkeypatch.setattr(P, "read_bin", lambda s, m: list(bins[m]))
    monkeypatch.setattr(P, "gtdbtk_r232", lambda mags, check_identity=True: {
        m: {"lineage": lineages[m]["r232"], "identical": True} for m in mags})
    monkeypatch.setattr(C, "code_provenance", lambda *a, **k: {})
    writes = []
    real = C.write_fasta

    def counted(path, records, *a, **k):
        writes.append(os.path.basename(path))
        return real(path, records, *a, **k)
    monkeypatch.setattr(C, "write_fasta", counted)
    return str(tmp_path / "work"), hq, writes


def _consistent(work, man):
    """chimeras/ holds exactly the manifest's FASTAs, each with its sha256; truth and pairs
    cover exactly the manifest's chimeras and pairs."""
    cdir = P.sdir(work, S, "chimeras")
    assert sorted(os.listdir(cdir)) == sorted(f"{c}.fa" for c in man["chimeras"])
    for e in man["chimeras"].values():
        assert C.sha256_file(e["fasta"]) == e["sha256"]
        lo, hi = e["dose_band"]
        assert lo - 1e-9 <= e["dose_realized"] <= hi + 1e-9
    truth = C.read_tsv(P.sdir(work, S, "truth.tsv"))
    assert {r["chimera"] for r in truth} == set(man["chimeras"])
    pairs = C.read_tsv(P.sdir(work, S, "pairs.tsv"))
    assert {(r["recipient"], r["relation"]) for r in pairs} == {
        (e["recipient"], e["relation"]) for e in man["chimeras"].values()}
    assert not set(man["chimeras"]) & set(man["skipped"])


def test_make_sample_pilot_then_full_keeps_files(toy_sample):
    work, _, writes = toy_sample
    man = MC.make_sample(work, S, recipients=[R], doses=(0.10,))
    assert man["skipped"][P.chimera_id(R, "same_phylum", 0.10)]["reason"] == "off_target"
    pilot = {c: e["sha256"] for c, e in man["chimeras"].items()}
    assert set(pilot) == {P.chimera_id(R, c, d) for c in P.ALL_CLASSES for d in (0.0, 0.10)
                          if (c, d) != ("same_phylum", 0.10)}
    _consistent(work, man)
    writes.clear()
    man = MC.make_sample(work, S)
    assert {c: man["chimeras"][c]["sha256"] for c in pilot} == pilot
    assert not set(writes) & {f"{c}.fa" for c in pilot}            # kept, not rewritten
    assert len(writes) == len(man["chimeras"]) - len(pilot)
    assert man["dose_rule"] == P.DOSE_RULE and man["dose_tolerance"] == P.DOSE_TOL
    assert man["donor_pool_rule"] == "all" and man["doses_design"] == list(P.DOSES)
    _consistent(work, man)
    # a rerun rewrites nothing; a tampered FASTA is rewritten to its planned content
    cdir = P.sdir(work, S, "chimeras")
    before = _tree(cdir)
    writes.clear()
    MC.make_sample(work, S)
    assert writes == [] and _tree(cdir) == before
    cid = P.chimera_id(R, "same_genus", 0.20)
    with open(P.chimera_fasta(work, S, cid), "a") as fh:
        fh.write(">extra\nACGT\n")
    MC.make_sample(work, S)
    assert writes == [f"{cid}.fa"] and _tree(cdir) == before


def test_make_sample_refuses_other_settings_and_rebuilds(toy_sample):
    work, hq, writes = toy_sample
    MC.make_sample(work, S)
    snap = _tree(P.sdir(work, S))
    writes.clear()
    for kw in ({"donor_pool": "reachable"}, {"relation_source": "r226"}):
        with pytest.raises(ValueError, match="other settings"):
            MC.make_sample(work, S, **kw)
        assert writes == [] and _tree(P.sdir(work, S)) == snap     # nothing written
    # --rebuild: planned afresh under the new rule; FASTAs of replaced chimeras removed
    man = MC.make_sample(work, S, donor_pool="reachable", rebuild=True)
    assert man["donor_pool_rule"] == "reachable"
    fam = [e for e in man["chimeras"].values()
           if e["recipient"] == R and e["relation"] == "same_family"]
    assert {e["donor"] for e in fam} == {f"{S}__F2"}
    assert P.chimera_id(R, "same_family", 0.20) in man["chimeras"]    # F1 could not reach it
    _consistent(work, man)
    # a partial call (one recipient) leaves the other recipients' chimeras alone
    n = len(man["chimeras"])
    assert len(MC.make_sample(work, S, recipients=[R], donor_pool="reachable")["chimeras"]) == n
    # a bin that is no longer HQ: every pair with it is pruned, FASTAs included
    hq.pop(f"{S}__U")
    man = MC.make_sample(work, S, donor_pool="reachable")
    books = list(man["chimeras"].values()) + list(man["skipped"].values())
    assert books and not any(f"{S}__U" in (e["recipient"], e["donor"]) for e in books)
    _consistent(work, man)


# ------------------------------------------------------------- run_planted freshness
def _mini_manifest(work, n=5, dose=0.1):
    man = {"sample": S, "chimeras": {}, "skipped": {}}
    for i in range(n):
        rec = f"{S}__m{i}"
        cid = P.chimera_id(rec, "same_family", dose)
        fa = P.chimera_fasta(work, S, cid)
        C.write_fasta(fa, [(C.contig_name(cid, "c1"), "ACGT" * (i + 2))])
        man["chimeras"][cid] = {"chimera": cid, "sample": S, "recipient": rec,
                                "donor": f"{S}__d", "relation": "same_family",
                                "dose_target": dose, "fasta": fa, "sha256": C.sha256_file(fa)}
    C.write_json(P.sdir(work, S, "chimeras.json"), man)
    return man


HIT = {"genome_id": "GCA_1", "ani": 99.0, "af_query": 80.0, "af_ref": 70.0}


def test_search_chunks_resumes_and_refuses_full_index(tmp_path, monkeypatch):
    work = str(tmp_path)
    man = _mini_manifest(work, 5)
    calls, log = [], {"text": "skani search\n"}

    def fake_search(qdir, outdir, mags=None, *, topk=100, threads=16, **kw):
        names = sorted(f[:-3] for f in os.listdir(qdir))
        calls.append(names)
        os.makedirs(outdir)
        with open(os.path.join(outdir, "skani_search.log"), "w") as fh:
            fh.write(log["text"])
        raw = {m: {"top20": [HIT]} for m in names}
        return raw, C.write_json(os.path.join(outdir, "hits.json"), raw)
    monkeypatch.setattr(RP.S, "skani_search", fake_search)
    monkeypatch.setattr(RP.R, "translate_hits", lambda raw: (dict(raw), {"n": len(raw)}))
    monkeypatch.setattr(RP.S, "select", lambda mapped, knobs: {
        m: {"tier": "species", "selected": [HIT]} for m in mapped})
    RP.search_chimeras(work, [S], batch="t1", chunk=2)
    assert [len(c) for c in calls] == [2, 2, 1]
    assert sorted(sum(calls, [])) == sorted(man["chimeras"])
    for i in range(3):
        assert os.path.isdir(os.path.join(work, "search", "t1", f"c{i:03d}", "skani"))
    for cid, e in man["chimeras"].items():
        assert RP.load_chimera_step1(work, S, cid)["fasta_sha256"] == e["sha256"]
        assert RP.step1_fresh(work, S, e)
    # resume: only missing or stale records are searched again
    stale, gone = sorted(man["chimeras"])[:2]
    rec = RP.load_chimera_step1(work, S, stale)
    C.write_json(RP._step1_path(work, S, stale), dict(rec, fasta_sha256="0" * 64))
    os.remove(RP._step1_path(work, S, gone))
    assert [c for _, c, _ in RP.pending_search(work, [S])] == [stale, gone]
    calls.clear()
    RP.search_chimeras(work, [S], batch="t2", chunk=2)
    assert calls == [[stale, gone]] and RP.pending_search(work, [S]) == []
    # skani's full-index mode (> 50 query files) is refused
    log["text"] = "Full index option detected; loading the full index\n"
    with pytest.raises(RuntimeError, match="full marker index"):
        RP.search_chimeras(work, [S], batch="t3", redo=True)
    assert [len(c) for c in RP.chunks(list(range(120)))] == [50, 50, 20]
    for bad in (0, RP.MAX_SEARCH_QUERIES + 1):
        with pytest.raises(ValueError):
            RP.chunks([1, 2], bad)
    # a FASTA that differs from its manifest entry stops the stage
    with open(man["chimeras"][stale]["fasta"], "a") as fh:
        fh.write("A\n")
    with pytest.raises(RuntimeError, match="differs from its manifest"):
        RP.pending_search(work, [S])


def test_dose0_records_must_equal_the_recipients(tmp_path):
    work = str(tmp_path)
    man = _mini_manifest(work, 1, dose=0.0)
    cid, e = next(iter(man["chimeras"].items()))
    raw = C.write_json(P.sdir(work, S, "s1", "raw.json"), {e["recipient"]: {"top20": [HIT]}})
    sel = C.write_json(P.sdir(work, S, "s1", "sel.json"), {})
    C.write_json(P.sdir(work, S, "sample_step1.json"),
                 {"selection": sel, "hits_mapped": sel, "raw_hits": raw})
    C.write_json(RP._step1_path(work, S, cid),
                 {"chimera": cid, "fasta_sha256": e["sha256"], "raw": {"top20": [HIT]}})
    assert RP.require_dose0(RP.check_dose0_records(work, [S]))["equal"] == 1
    C.write_json(RP._step1_path(work, S, cid), {"chimera": cid, "fasta_sha256": e["sha256"],
                                                "raw": {"top20": [dict(HIT, ani=98.0)]}})
    with pytest.raises(RuntimeError, match="dose-0"):
        RP.require_dose0(RP.check_dose0_records(work, [S]))


def test_dose0_check_ignores_hit_order_at_exact_ties_only(tmp_path):
    """skani lists exact-ANI ties in a run-dependent order; selection takes the tie union, so
    the dose-0 check compares hits in the canonical order (-ANI, -AF_query, -AF_ref, id). A
    hit only one record has (the 2026-12-03 index/no-index difference) still fails it."""
    work = str(tmp_path)
    man = _mini_manifest(work, 1, dose=0.0)
    cid, e = next(iter(man["chimeras"].items()))
    tie = dict(HIT, genome_id="GCA_2")
    low = dict(HIT, genome_id="GCA_3", ani=100.0, af_query=0.03, af_ref=0.01)
    raw = C.write_json(P.sdir(work, S, "s1", "raw.json"), {e["recipient"]: {"top20": [HIT, tie]}})
    sel = C.write_json(P.sdir(work, S, "s1", "sel.json"), {})
    C.write_json(P.sdir(work, S, "sample_step1.json"),
                 {"selection": sel, "hits_mapped": sel, "raw_hits": raw})
    C.write_json(RP._step1_path(work, S, cid),
                 {"chimera": cid, "fasta_sha256": e["sha256"], "raw": {"top20": [tie, HIT]}})
    assert RP.require_dose0(RP.check_dose0_records(work, [S]))["equal"] == 1
    assert RP._hit_sig({"top20": [low, tie, HIT]})[0][0] == "GCA_3"
    C.write_json(RP._step1_path(work, S, cid), {"chimera": cid, "fasta_sha256": e["sha256"],
                                                "raw": {"top20": [tie, HIT, low]}})
    with pytest.raises(RuntimeError, match="dose-0"):
        RP.require_dose0(RP.check_dose0_records(work, [S]))


def _gunc_out(work, cid, sha):
    d = RP.gunc_dir(work, S, cid)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, RP.GUNC_TABLE), "w") as fh:
        fh.write("genome\n")
    C.write_json(os.path.join(d, "rescore.json"), {"fasta_sha256": sha})
    return d


def test_gunc_outputs_are_redone_when_stale(tmp_path):
    work = str(tmp_path)
    man = _mini_manifest(work, 3)
    a, b, c = sorted(man["chimeras"])
    _gunc_out(work, a, man["chimeras"][a]["sha256"])
    _gunc_out(work, b, "0" * 64)
    assert [x for x, _ in RP.pending_gunc(work, S, man)] == [b, c]
    assert [x for x, _ in RP.pending_gunc(work, S, man, redo=True)] == [a, b, c]
    with open(man["chimeras"][a]["fasta"], "a") as fh:
        fh.write("A\n")
    with pytest.raises(RuntimeError, match="differs from its manifest"):
        RP.pending_gunc(work, S, man)


def test_evidence_refuses_stale_step1_and_gunc(tmp_path, monkeypatch):
    work = str(tmp_path)
    man = _mini_manifest(work, 1)
    cid, e = next(iter(man["chimeras"].items()))
    s1 = {"selection": {}, "hits_mapped": {},
          "source": {"raw_hit_order": RP.S.CANONICAL_HIT_ORDER}}
    with pytest.raises(FileNotFoundError, match="step-1"):
        RP.plan_chimeras(work, S, man, s1, dict(A.DEFAULT_PARAMS))
    C.write_json(RP._step1_path(work, S, cid), {"chimera": cid, "fasta_sha256": "0" * 64})
    with pytest.raises(FileNotFoundError, match="step-1"):
        RP.plan_chimeras(work, S, man, s1, dict(A.DEFAULT_PARAMS))
    with pytest.raises(ValueError):
        RP.plan_chimeras(work, S, man, s1, dict(A.DEFAULT_PARAMS), scope="iteration")
    # GUNC made from other content (or missing): evidence stops before any alignment
    monkeypatch.setattr(P, "load_sample_step1", lambda w, s: s1)
    monkeypatch.setattr(RP, "check_dose0_records", lambda w, ss: {"n": 0, "equal": 0,
                                                                  "differ": []})
    monkeypatch.setattr(RP.RU, "salterns_inputs", lambda s: {})
    monkeypatch.setattr(RP, "plan_chimeras", lambda *a, **k: {
        cid: {"entry": e, "panel": {}, "own": {}, "cs": {"selection": {}}}})
    monkeypatch.setattr(RP.R, "ensure_ref_contigs", lambda gids: {})
    monkeypatch.setattr(RP, "_align_group", lambda *a, **k: pytest.fail("aligned"))
    d = _gunc_out(work, cid, "0" * 64)
    with pytest.raises(RuntimeError, match="other content"):
        RP.evidence_sample(work, S)
    os.remove(os.path.join(d, RP.GUNC_TABLE))
    with pytest.raises(FileNotFoundError, match="no GUNC output"):
        RP.evidence_sample(work, S)
    # own-reference DNA missing: refused as audit_iteration refuses it (contig_audit.check_own_dna)
    monkeypatch.setattr(RP, "plan_chimeras", lambda *a, **k: {
        cid: {"entry": e, "panel": {"G1": {"roles": {cid: "own"}},
                                    "G2": {"roles": {cid: "hitlist"}}},
              "own": {cid: ["G1"]}, "cs": {"selection": {}}}})
    with pytest.raises(RuntimeError, match="own reference DNA missing"):
        RP.evidence_sample(work, S)
    monkeypatch.setattr(RP.R, "ensure_ref_contigs", lambda gids: {"G1": "G1.fna"})
    with pytest.raises(FileNotFoundError, match="no GUNC output"):   # a competitor is dropped
        RP.evidence_sample(work, S)


def test_evidence_key_holds_the_audit_code_and_stale_evidence_is_refused(tmp_path):
    work = str(tmp_path)
    man = _mini_manifest(work, 1)
    cid, e = next(iter(man["chimeras"].items()))
    pl = {"entry": e, "targets": ("G1", "G2"), "ogs": ("G1",),
          "cs": {"selection": {"tier": "species"}, "fasta_sha256": e["sha256"]}}
    table = os.path.join(_gunc_out(work, cid, e["sha256"]), RP.GUNC_TABLE)
    code, params = P.audit_code(), dict(A.DEFAULT_PARAMS)
    assert sorted(code) == sorted(P.AUDIT_CODE) and all(len(v) == 64 for v in code.values())
    key = RP.evidence_key(pl, "chimera", code, table, params)
    assert (key["schema"], key["scope"], key["audit_code"]) == (P.EVIDENCE_SCHEMA, "chimera", code)
    assert key["fasta_sha256"] == e["sha256"] and key["gunc"] == C.sha256_file(table)
    other = {f: "0" * 64 for f in code}
    assert RP.evidence_key(pl, "chimera", other, table, params) != key      # code changed: redo
    assert RP.evidence_key(pl, "sample", code, table, params) != key
    meta = {"schema": P.EVIDENCE_SCHEMA, "key": key}
    assert RP.require_current_evidence(cid, meta, e["sha256"]) is meta
    for bad in ({"schema": P.EVIDENCE_SCHEMA - 1, "key": key},
                {"schema": P.EVIDENCE_SCHEMA, "key": dict(key, fasta_sha256="0" * 64)},
                {"schema": P.EVIDENCE_SCHEMA, "key": dict(key, audit_code=other)},
                {"schema": P.EVIDENCE_SCHEMA,
                 "key": {k: v for k, v in key.items() if k != "audit_code"}},
                {"schema": P.EVIDENCE_SCHEMA,      # from step-1 records in their stored order
                 "key": {k: v for k, v in key.items() if k != "raw_hit_order"}}):
        with pytest.raises(RuntimeError, match="stale"):
            RP.require_current_evidence(cid, bad, e["sha256"])


def test_evidence_meta_uses_the_recipients_stratum():
    def step1(gid, af):
        return ({"tier": "species", "selected": [{"genome_id": gid}], "n_selected": 1},
                {"top20": [{"genome_id": gid, "af_query": af, "ani": 97.0,
                            "lineage_gtdb": "d__Bacteria"}]})
    cid = P.chimera_id(R, "same_family", 0.3)
    e = {"chimera": cid, "recipient": R, "donor": f"{S}__D", "relation": "same_family",
         "dose_target": 0.3, "dose_realized": 0.29}
    c_sel, c_map = step1("GCA_D", 45.0)
    pl = {"entry": e, "cs": {"selection": c_sel}, "scope": "chimera", "key": {"k": 1},
          "recipient_anchor": P.anchor_info(*step1("GCA_R", 75.0)),
          "chimera_anchor": P.anchor_info(c_sel, c_map),
          "panel": {"GCA_D": {"roles": {cid: "hitlist"}},
                    "GCA_D2": {"roles": {cid: "other_mag_ref", f"{S}__o": "own"}},
                    "GCA_R": {"roles": {cid: "own"}}},
          "targets": ("GCA_D", "GCA_D2", "GCA_R"), "missing_dna": [], "ogs": ("GCA_R",),
          "recipient_refs": ["GCA_R"], "donor_refs": ["GCA_D2", "GCA_X"]}
    m = RP._evidence_meta(pl, cid, {}, None, 0)
    assert m["schema"] == P.EVIDENCE_SCHEMA and m["scope"] == "chimera"
    assert (m["af_stratum"], m["recipient_anchor_gid"], m["recipient_af_query"]) == (
        ">=60", "GCA_R", 75.0)
    assert (m["chimera_af_stratum"], m["anchor_gid"], m["reanchored"]) == ("30-60", "GCA_D", True)
    assert m["donor_step1_refs"] == ["GCA_D2", "GCA_X"]
    assert m["donor_refs_in_panel"] == {"GCA_D2": "other_mag_ref"}
    assert m["n_donor_refs_other_mag_ref"] == 1
    assert m["role_counts"] == {"hitlist": 1, "other_mag_ref": 1, "own": 1}
    pl["chimera_anchor"] = pl["recipient_anchor"]
    assert RP._evidence_meta(pl, cid, {}, None, 0)["reanchored"] is False


def test_skani_full_index_log_check(tmp_path):
    (tmp_path / "a.log").write_text("ok\n")
    (tmp_path / "notes.txt").write_text(RP.FULL_INDEX_MARK)        # only *.log is read
    RP.assert_non_indexed(str(tmp_path))
    (tmp_path / "b.log").write_text(f"x\n{RP.FULL_INDEX_MARK}\n")
    with pytest.raises(RuntimeError):
        RP.assert_non_indexed(str(tmp_path))


def test_indexed_search_logs_reads_the_dir_and_its_call_dirs_only(tmp_path):
    sk = tmp_path / "skani"
    assert RP.indexed_search_logs(str(sk)) == []                     # no search dir
    (sk / "c000").mkdir(parents=True)
    (sk / "search.log").write_text("ok\n")
    (sk / "notes.txt").write_text(RP.FULL_INDEX_MARK)                # only *.log is read
    (sk / "c000" / "search.log").write_text("ok\n")
    (sk / "query").mkdir()
    (sk / "query" / "x.log").write_text(RP.FULL_INDEX_MARK)          # not a call dir
    assert RP.indexed_search_logs(str(sk)) == []
    (sk / "c001").mkdir()
    (sk / "c001" / "search.log").write_text(f"x\n{RP.FULL_INDEX_MARK}\n")
    assert RP.indexed_search_logs(str(sk)) == [str(sk / "c001" / "search.log")]
    (sk / "search.log").write_text(f"{RP.FULL_INDEX_MARK}\n")
    assert RP.indexed_search_logs(str(sk)) == [str(sk / "search.log"),
                                               str(sk / "c001" / "search.log")]


def test_sample_step1_refuses_a_stored_full_index_search(tmp_path, monkeypatch):
    """A stored sample step 1 searched in skani's full-index mode (> 50 bins in one call) is not
    reused: the stage stops before reading it and names the redo."""
    work = str(tmp_path / "work")
    bins = tmp_path / "bins"
    bins.mkdir()
    (bins / "b1.fa").write_text(">c1\nACGT\n")
    monkeypatch.setattr(RP.RU, "salterns_inputs", lambda s: {"bins_src": str(bins)})
    it = os.path.join(P.sdir(work, S, "sample_run"), "iter0")
    os.makedirs(os.path.join(it, "skani"))
    C.write_json(os.path.join(it, "step1.json"), {})
    with open(os.path.join(it, "skani", "search.log"), "w") as fh:
        fh.write(f"start\n{RP.FULL_INDEX_MARK}\n")
    with pytest.raises(RuntimeError, match="full-index mode.*sample-step1 --sample S"):
        RP.sample_step1(work, S)
    assert not os.path.exists(P.sdir(work, S, "sample_step1.json"))


# --------------------------------------------------------------------- write guards
def test_write_guards_refuse_runs_and_its_ancestors(tmp_path, monkeypatch):
    monkeypatch.setattr(P.shutil, "rmtree", lambda *a, **k: pytest.fail("rmtree reached"))
    runs = C.RUNS_ROOT
    for path in (os.path.join(runs, "R2A_B_H2O", "x.json"), runs, os.path.dirname(runs),
                 C.PKG, os.path.expanduser("~"), "/",
                 os.path.join(C.FORBIDDEN_WRITE_ROOTS[0], "x"),
                 os.path.dirname(C.FORBIDDEN_WRITE_ROOTS[0])):
        with pytest.raises(PermissionError):
            P.checked(path)
    with pytest.raises(PermissionError):
        P.guard_work(os.path.join(runs, "R2A_B_H2O"))
    with pytest.raises(PermissionError):
        P.rmtree(os.path.dirname(runs))
    with pytest.raises(PermissionError):
        P.remove(os.path.join(runs, "__planted_guard_probe__", "x"))
    with pytest.raises(PermissionError):
        P.makedirs(os.path.join(runs, "__planted_guard_probe__"))
    # judged where it lives: a link into runs/ does not open it
    os.symlink(runs, tmp_path / "into_runs")
    with pytest.raises(PermissionError):
        P.checked(str(tmp_path / "into_runs" / "x"))
    w = str(tmp_path / "w")
    assert P.guard_work(w) == w and P.checked(os.path.join(w, "a.json"))
    assert os.path.isdir(P.makedirs(os.path.join(w, "d")))


def test_launch_full_forwards_overrides():
    sh = os.path.join(P.HERE, "run", "launch_full.sh")
    env = {"PATH": os.environ["PATH"], "HOME": os.environ.get("HOME", "/tmp"),
           "PLANTED_DRY_RUN": "1", "PLANTED_SAMPLES": "R2A_B_H2O R2_A_H2O",
           "GATE_MAX_MAGS": "12"}
    out = subprocess.run(["bash", sh, "gate"], env=env, capture_output=True, text=True,
                         check=True).stdout
    assert "--setenv=PLANTED_SAMPLES=R2A_B_H2O\\ R2_A_H2O" in out
    assert "--setenv=GATE_MAX_MAGS=12" in out and "--setenv=PLANTED_THREADS=16" in out
    assert "SCOPE_SAMPLES" not in out and "FIDELITY_SAMPLE" not in out       # unset: not sent
    assert "LimitNOFILE=1048576" in out and "MemoryMax=40G" in out
    assert "/usr/bin/nice -n 10" in out and out.rstrip().endswith("panel_gate.sh gate")
    out = subprocess.run(["bash", sh, "search"], env=dict(env, SCOPE_SAMPLES="R2_A_H2O"),
                         capture_output=True, text=True, check=True).stdout
    assert "--setenv=SCOPE_SAMPLES=R2_A_H2O" in out and "full_run.sh search" in out
    assert subprocess.run(["bash", sh, "nope"], env=env, capture_output=True).returncode == 2


# ------------------------------------------------------------------- scoring (hand-made)
def _row(cid, orig, L, *, own=0.9, own_id=0.99, comp=None, comp_frac=0.0, comp_id=0.0,
         rank="", status="built"):
    di = (comp_id - own_id) if comp else None
    dm = ((comp_frac * comp_id - own * own_id)) if comp else None
    return {"iteration": 0, "mag": cid, "contig": C.contig_name(cid, orig), "length": L,
            "mag_status": status, "anchor_gid": "A1", "own_gid": "A1", "own_aln_frac": own,
            "own_identity": own_id if own else None, "own_matches": own * own_id * L,
            "comp_gid": comp or "", "comp_aln_frac": comp_frac if comp else None,
            "comp_identity": comp_id if comp else None, "comp_shared_rank": rank,
            "delta_identity": di, "delta_matches_frac": dm}


FAKE_SHA = "0" * 64


def _chimera(rec, donor, cls, dose, rows_spec, stratum=">=60"):
    cid = P.chimera_id(rec, cls, dose)
    rows, truth = [], {}
    for orig, origin, L, kw in rows_spec:
        rows.append(_row(cid, orig, L, **kw))
        truth[C.contig_name(cid, orig)] = (origin, L)
    entry = {"chimera": cid, "sample": S, "recipient": rec, "donor": donor, "relation": cls,
             "dose_target": dose, "dose_realized": dose, "sha256": FAKE_SHA,
             "dose_band": [round(x, 6) for x in MC.dose_band(dose)] if dose else [0.0, 0.0]}
    meta = {"af_stratum": stratum, "schema": P.EVIDENCE_SCHEMA,
            "key": {"fasta_sha256": FAKE_SHA, "audit_code": P.audit_code(),
                    "raw_hit_order": RP.S.CANONICAL_HIT_ORDER}}
    return {"chimera": cid, "sample": S, "entry": entry, "meta": meta, "rows": rows,
            "truth": truth}


FAR = {"own": 0.0, "comp": "Z9", "comp_frac": 0.9, "comp_id": 0.99, "rank": "phylum"}
WEAK = {"own": 0.05, "comp": "Z8", "comp_frac": 0.2, "comp_id": 0.97, "rank": "class"}
FP = {"own": 0.05, "comp": "Z8", "comp_frac": 0.6, "comp_id": 0.97, "rank": "class"}
NOEV = {"own": 0.0}


def _pair(rec="S__R", donor="S__D", cls="same_family", d3=None):
    """dose 0: r_base flagged (baseline); dose 0.1: + r_fp flagged, two donor contigs caught,
    one donor contig without evidence (or with `d3` evidence)."""
    base = [(f"r{i}", "recipient", 60_000, {}) for i in range(8)] + [
        ("r_base", "recipient", 20_000, FAR), ("r_fp", "recipient", 10_000, WEAK)]
    d0 = _chimera(rec, donor, cls, 0.0, base)
    spec = [(f"r{i}", "recipient", 60_000, {}) for i in range(8)] + [
        ("r_base", "recipient", 20_000, FAR), ("r_fp", "recipient", 10_000, FP),
        ("d1", "donor", 25_000, FAR), ("d2", "donor", 25_000, FAR),
        ("d3", "donor", 5_000, d3 or NOEV)]
    d1 = _chimera(rec, donor, cls, 0.1, spec)
    return [d0, d1]


def _write_manifest(w, chims, fastas=False):
    """chimeras.json + truth.tsv of hand-made chimeras; with fastas, short stand-in FASTAs
    (one record per truth contig) whose sha256 goes into the entry and the evidence key."""
    man = {"sample": S, "chimeras": {}, "skipped": {}}
    truth = []
    rng = random.Random(1)
    for ch in chims:
        e = ch["entry"]
        if fastas:
            fa = P.chimera_fasta(w, S, ch["chimera"])
            C.write_fasta(fa, [(c, _seq(rng, 60)) for c in ch["truth"]])
            e.update(fasta=fa, sha256=C.sha256_file(fa))
            ch["meta"]["key"] = dict(ch["meta"]["key"], fasta_sha256=e["sha256"])
        man["chimeras"][ch["chimera"]] = e
        truth += [{"chimera": ch["chimera"], "contig": c, "length": L, "origin": o,
                   "donor_mag": e["donor"], "relation": e["relation"],
                   "dose_target": e["dose_target"], "dose_realized": e["dose_realized"]}
                  for c, (o, L) in ch["truth"].items()]
    C.write_json(P.sdir(w, S, "chimeras.json"), man)
    C.write_tsv(P.sdir(w, S, "truth.tsv"), truth, MC.TRUTH_COLUMNS)
    return man


def _write_evidence(w, chims, scope="chimera"):
    for ch in chims:
        rows = [dict(r) for r in ch["rows"]]
        A.decide(rows, "competitive")
        edir = P.evidence_dir(w, S, scope)
        C.write_tsv(os.path.join(edir, f"{ch['chimera']}.tsv"), rows, A.EVIDENCE_COLUMNS)
        C.write_json(os.path.join(edir, f"{ch['chimera']}.json"), ch["meta"])


def _default(rule):
    return [g for g in SP.GRID if g["rule"] == rule and g["is_default"]]


def test_grid_defaults_and_baked_params():
    for rule in ("literal", "competitive", "combined"):
        assert len(_default(rule)) == 1
        assert SP.GRID[[g["grid_id"] for g in SP.GRID].index(_default(rule)[0]["grid_id"])] \
            == _default(rule)[0]
    for g in SP.GRID:
        assert not set(g["params"]) & set(SP.BAKED_PARAMS)
        assert set(g["params"]) <= set(A.DEFAULT_PARAMS)
    assert len({g["grid_id"] for g in SP.GRID}) == len(SP.GRID)


def test_metrics_and_baseline_exclusion():
    chims = _pair()
    chims[1]["meta"]["reanchored"] = True
    cells, pooled, base = SP.score(chims, _default("competitive"))
    cell = next(c for c in cells if c["relation"] == "same_family" and c["dose"] == 0.1
                and c["stratum"] == ">=60")
    assert (cell["tp"], cell["fn"], cell["fp"]) == (2, 1, 1)
    assert (cell["tp_bp"], cell["fn_bp"], cell["fp_bp"]) == (50_000, 5_000, 10_000)
    assert cell["bp_precision"] == pytest.approx(50 / 60)
    assert cell["bp_recall"] == pytest.approx(50 / 55)
    assert cell["precision"] == pytest.approx(2 / 3)
    assert cell["recall"] == pytest.approx(2 / 3)
    assert cell["genuine_bp_lost"] == 10_000 and cell["contaminant_bp_left"] == 5_000
    assert (cell["baseline_contigs"], cell["baseline_bp"], cell["baseline_removed_bp"]) == \
        (1, 20_000, 20_000)
    assert cell["guard_MINORITY_ANCHOR"] == cell["guard_IDENTITY_CONFLICT"] == 0
    assert cell["n_reanchored"] == 1 and cell["n_chimeras"] == 1
    assert len(base) == 1 and base[0]["n_flagged"] == 1 and base[0]["bp_flagged"] == 20_000
    # without the dose-0 chimera's flags r_base would be a false positive
    no_base = [dict(c) for c in chims]
    no_base[0] = dict(chims[0], rows=[dict(r, comp_gid="", comp_aln_frac=None,
                                           comp_identity=None, delta_identity=None,
                                           delta_matches_frac=None, own_aln_frac=0.9,
                                           own_identity=0.99) for r in chims[0]["rows"]])
    cells2, _, _ = SP.score(no_base, _default("competitive"))
    c2 = next(c for c in cells2 if c["relation"] == "same_family" and c["dose"] == 0.1
              and c["stratum"] == ">=60")
    assert (c2["fp"], c2["fp_bp"], c2["baseline_contigs"]) == (2, 30_000, 0)
    p = pooled[0]
    assert p["tp_bp"] == 50_000 and p["fp_bp"] == 10_000 and p["fn_bp"] == 5_000
    assert p["bp_precision"] == pytest.approx(50 / 60) and not p["qualifies"]


def test_caps_guards_and_precap_flags():
    base = [(f"r{i}", "recipient", 50_000, {}) for i in range(4)]
    d0 = _chimera("S__R", "S__D", "diff_phylum", 0.0, base)

    def cell(chims):
        cells, pooled, _ = SP.score(chims, _default("competitive"))
        return next(c for c in cells if c["relation"] == "diff_phylum" and c["dose"] == 0.3
                    and c["stratum"] == "all"), pooled[0]
    # donor 60% of the chimera, unaligned to the anchor: MINORITY_ANCHOR keeps everything
    heavy = base + [(f"d{i}", "donor", 50_000, FAR) for i in range(6)]
    c, p = cell([d0, _chimera("S__R", "S__D", "diff_phylum", 0.3, heavy)])
    assert (c["tp"], c["fn"], c["pre_tp"], c["pre_fp"]) == (0, 6, 6, 0)
    assert c["guard_MINORITY_ANCHOR"] == 1 and c["guard_IDENTITY_CONFLICT"] == 0
    assert c["bp_precision"] is None and c["pre_bp_precision"] == 1.0
    assert p["removes_any"] is False and not p["qualifies"]
    # donor contigs partly aligned to the anchor (own explains all bp) but flagged >= 50%:
    # IDENTITY_CONFLICT
    part = {"own": 0.3, "own_id": 0.85, "comp": "Z9", "comp_frac": 0.9, "comp_id": 0.99,
            "rank": "phylum"}
    conflict = base + [(f"d{i}", "donor", 50_000, part) for i in range(6)]
    c, _ = cell([d0, _chimera("S__R", "S__D", "diff_phylum", 0.3, conflict)])
    assert c["guard_IDENTITY_CONFLICT"] == 1 and c["guard_MINORITY_ANCHOR"] == 0
    assert (c["tp"], c["pre_tp"]) == (0, 6)
    # 80 kb of donor in 280 kb: the 25% cap (70 kb) removes three 20 kb contigs, one is
    # KEEP_CAPPED (a pre-cap flag, not a removal)
    mid = base + [(f"d{i}", "donor", 20_000, FAR) for i in range(4)]
    c, _ = cell([d0, _chimera("S__R", "S__D", "diff_phylum", 0.3, mid)])
    assert (c["tp"], c["fn"], c["pre_tp"]) == (3, 1, 4)
    assert c["guard_FLOOR"] == c["guard_IDENTITY_CONFLICT"] == c["guard_MINORITY_ANCHOR"] == 0


def _prow(rule, gid, bp_p, bp_r, cls=None, removes=True, n=100):
    pool = SP.collections.Counter()
    if removes:
        tp = int(round(bp_r * 1000))
        fp = int(round(tp * (1 - bp_p) / bp_p)) if bp_p else 0
        pool.update({"tp_bp": tp, "fp_bp": fp, "fn_bp": 1000 - tp, "tp": 1, "fp": 0, "fn": 0,
                     "n_planted": n})
    else:
        pool.update({"fn_bp": 1000, "fn": 1, "n_planted": n})
    per_class = {}
    for rel, (prec, npl) in (cls or {}).items():
        per_class[rel] = SP.collections.Counter(
            {"tp_bp": int(prec * 1000), "fp_bp": 1000 - int(prec * 1000), "n_planted": npl})
    return SP.criterion_row({"rule": rule, "grid_id": gid, "params": {}, "is_default": False},
                            pool, per_class)


def test_criterion_selection():
    rows = [
        _prow("literal", "literal:000", 0.99, 0.95),                     # never eligible
        _prow("competitive", "competitive:003", 0.96, 0.60),
        _prow("competitive", "competitive:004", 0.97, 0.70),
        _prow("combined", "combined:010", 0.94, 0.90),                   # pooled precision fails
        _prow("combined", "combined:011", 0.98, 0.85,
              cls={"same_genus": (0.85, 25)}),                           # class with >= 20 fails
        _prow("combined", "combined:012", 0.98, 0.80,
              cls={"same_genus": (0.85, 19)}),                           # < 20 planted: ignored
        _prow("competitive", "competitive:005", None, None, removes=False),
    ]
    d = SP.choose(rows)
    assert d["mode"] == "criterion" and d["chosen"]["grid_id"] == "combined:012"
    assert d["n_qualifying"] == 3
    assert not rows[0]["qualifies"] and "not eligible" in rows[0]["fail_reason"]
    assert not rows[3]["pooled_ok"] and not rows[4]["classes_ok"]
    assert rows[5]["classes_checked"] == [] and rows[5]["qualifies"]
    assert not rows[6]["removes_any"] and not rows[6]["qualifies"]
    # no rule meets it: the most precise eligible rule (literal excluded) + shortfall
    none = [rows[0], rows[3], rows[4], rows[6]]
    d = SP.choose(none)
    assert d["mode"] == "most_precise" and d["chosen"]["grid_id"] == "combined:011"
    assert "same_genus" in d["shortfall"]
    assert SP.choose([rows[0], rows[6]])["mode"] == "none"
    # ties on recall: higher precision, then competitive before combined
    t = [_prow("combined", "combined:001", 0.97, 0.7), _prow("competitive", "competitive:009",
                                                             0.97, 0.7)]
    assert SP.choose(t)["chosen"]["grid_id"] == "competitive:009"


def test_load_sample_roundtrip_replays_strings(tmp_path):
    """Evidence written as TSV and read back (strings) gives the same scores."""
    chims = _pair()
    w = str(tmp_path)
    _write_manifest(w, chims)
    _write_evidence(w, chims)
    back = SP.load_sample(w, S)
    assert [b["chimera"] for b in back] == sorted(c["chimera"] for c in chims)
    grid = [g for g in SP.GRID if g["is_default"]]
    a = SP.score(chims, grid)
    b = SP.score(back, grid)
    key = ("rule", "relation", "dose", "stratum", "tp", "fp", "fn", "tp_bp", "fp_bp", "fn_bp",
           "baseline_bp")
    assert [{k: c[k] for k in key} for c in a[0]] == [{k: c[k] for k in key} for c in b[0]]


def test_load_sample_refuses_stale_evidence_and_off_band_entries(tmp_path):
    w = str(tmp_path)
    chims = _pair()
    _write_manifest(w, chims)
    _write_evidence(w, chims)
    meta = os.path.join(P.evidence_dir(w, S), f"{chims[1]['chimera']}.json")
    C.write_json(meta, dict(chims[1]["meta"], schema=1))
    with pytest.raises(ValueError, match="schema"):
        SP.load_sample(w, S)
    C.write_json(meta, dict(chims[1]["meta"], key=dict(chims[1]["meta"]["key"],
                                                         fasta_sha256="1" * 64)))
    with pytest.raises(ValueError, match="other chimera content"):
        SP.load_sample(w, S)
    code = dict(P.audit_code(), **{"contig_audit.py": "0" * 64})
    C.write_json(meta, dict(chims[1]["meta"], key=dict(chims[1]["meta"]["key"], audit_code=code)))
    with pytest.raises(ValueError, match="another version"):
        SP.load_sample(w, S)
    C.write_json(meta, chims[1]["meta"])
    assert len(SP.load_sample(w, S)) == 2
    man = C.read_json(P.sdir(w, S, "chimeras.json"))
    man["chimeras"][chims[1]["chimera"]]["dose_realized"] = 0.129      # an older dose rule
    C.write_json(P.sdir(w, S, "chimeras.json"), man)
    with pytest.raises(ValueError, match="outside its band"):
        SP.load_sample(w, S)
    with pytest.raises(ValueError, match="no dose band"):
        SP.check_entry_dose({"chimera": "c", "dose_realized": 0.1})
    with pytest.raises(ValueError, match="outside its band"):
        SP.check_entry_dose({"chimera": "c", "dose_realized": 0.129, "dose_band": [0.09, 0.11]})
    SP.check_entry_dose({"chimera": "c", "dose_realized": 0.11, "dose_band": [0.09, 0.11]})


def test_score_refuses_partial_evidence(tmp_path):
    """A manifest chimera without evidence (e.g. an evidence unit stopped early) blocks the
    criterion unless --allow-partial; coverage is recorded either way."""
    chims = _pair()
    w = str(tmp_path)
    man = _write_manifest(w, chims)
    _write_evidence(w, chims)
    extra = P.chimera_id("S__R", "same_family", 0.3)
    man["chimeras"][extra] = dict(chims[1]["entry"], chimera=extra, dose_target=0.3,
                                  dose_realized=0.3, dose_band=[0.27, 0.33])
    man["skipped"][P.chimera_id("S__R", "same_family", 0.2)] = {"reason": "off_target"}
    C.write_json(P.sdir(w, S, "chimeras.json"), man)
    with pytest.raises(SystemExit):
        SP.run(w, [S], out=str(tmp_path / "score"))
    SP.run(w, [S], out=str(tmp_path / "score"), allow_partial=True)
    crit = C.read_json(str(tmp_path / "score" / "criterion.json"))
    assert crit["partial"] is True and crit["coverage"][S]["missing"] == [extra]
    assert crit["coverage"][S]["skipped"] == {"off_target": 1} and crit["scope"] == "chimera"
    rows = C.read_tsv(str(tmp_path / "score" / "chimeras.tsv"))
    assert [r["chimera"] for r in rows] == sorted(c["chimera"] for c in chims)
    assert {r["af_stratum"] for r in rows} == {">=60"}


def test_compare_scopes_reports_decision_deltas(tmp_path):
    w = str(tmp_path)
    chims = _pair()
    _write_manifest(w, chims)
    _write_evidence(w, chims, "chimera")
    # sample scope: the evidence-less donor contig d3 meets a competitor and is caught
    alt = _pair(d3=FAR)
    _write_evidence(w, alt, "sample")
    with pytest.raises(SystemExit):                     # no chimera under both scopes
        SP.compare_scopes(str(tmp_path / "empty"), [S], out=str(tmp_path / "cmp0"))
    summ = SP.compare_scopes(w, [S], out=str(tmp_path / "cmp"))
    assert summ["n_chimeras"] == 2
    assert summ["contigs_changed"]["competitive"] == 1
    assert summ["recipient_removals_changed"]["competitive"] == 0
    rows = C.read_tsv(str(tmp_path / "cmp" / "deltas.tsv"))
    comp = [r for r in rows if r["rule"] == "competitive"]
    assert len(comp) == 1 and comp[0]["origin"] == "donor" and comp[0]["bp"] == "5000"
    assert comp[0]["sample_scope"].startswith("REMOVE")
    assert not comp[0]["chimera_scope"].startswith("REMOVE")
    sc = summ["scopes"]
    assert sc["chimera"]["defaults"]["competitive"]["bp_recall"] == pytest.approx(50 / 55)
    assert sc["sample"]["defaults"]["competitive"]["bp_recall"] == pytest.approx(1.0)
    assert os.path.exists(tmp_path / "cmp" / "pooled_sample.tsv")


# ------------------------------------------------------------------- CheckM2 subset
def test_checkm2_subset_stage_run_and_report(tmp_path, monkeypatch):
    from mag_pipeline import qc as Q
    from mag_pipeline.validation.planted import checkm2_subset as CS
    w = str(tmp_path / "work")
    chims = _pair()
    _write_manifest(w, chims, fastas=True)
    _write_evidence(w, chims)
    d0, d1 = chims[0]["chimera"], chims[1]["chimera"]
    gid = next(g["grid_id"] for g in SP.GRID if not g["is_default"])
    crit = C.write_json(str(tmp_path / "criterion.json"), {"decision": {"chosen": {"grid_id": gid}}})
    names = [s[0] for s in CS.settings_from(crit)]
    assert names == [f"{g['rule']}:default" for g in SP.GRID if g["is_default"]] + [
        f"chosen:{gid}"]
    out = str(tmp_path / "c2")
    picked = CS.stage(w, [S], out, per_cell=3)
    assert list(picked) == [d1] and picked[d1]["recipient_genome"] == d0
    comp = picked[d1]["settings"]["competitive:default"]
    # competitive at its defaults removes r_base, r_fp, d1 and d2 (d3 has no evidence)
    assert comp["n_removed"] == 4 and comp["removed_planted_bp"] == 50_000
    staged = {g: [n for n, _, _ in C.read_fasta(os.path.join(out, "input", f"{g}.fa"))]
              for g in C.read_json(os.path.join(out, "subset.json"))["genomes"]}
    assert staged[comp["after_genome"]] == [f"r{i}" for i in range(8)] + ["d3"]
    assert staged[d1][-3:] == ["d1", "d2", "d3"] and staged[d0][-1] == "r_fp"
    head = ("Name\tCompleteness_General\tContamination\tCompleteness_Specific\t"
            "Completeness_Model_Used\n")

    def qrow(g):                     # before 95 / 12, recipient 95 / 1, every after 94.5 / 1.5
        comp, cont = {d1: (95.0, 12.0), d0: (95.0, 1.0)}.get(g, (94.5, 1.5))
        return f"{g}\t{comp}\t{cont}\t{comp}\tNeural Network (Specific Model)\n"
    runs = []

    def fake_checkm2(inp, odir, threads=16):
        runs.append(sorted(os.listdir(inp)))
        os.makedirs(os.path.join(odir, "out"), exist_ok=True)
        rep = os.path.join(odir, "out", "quality_report.tsv")
        with open(rep, "w") as fh:
            fh.write(head + "".join(qrow(f[:-3]) for f in sorted(os.listdir(inp))))
        return rep
    monkeypatch.setattr(Q, "run_checkm2", fake_checkm2)
    monkeypatch.setattr(Q, "available_gb", lambda: 100.0)
    with pytest.raises(ValueError, match="not made for the staged genomes"):
        CS.report(out)
    rep = CS.checkm2(out)
    CS.checkm2(out)                                          # current: not run again
    assert len(runs) == 1 and runs[0] == sorted(f"{g}.fa" for g in staged)
    C.write_json(CS._key_path(out), {"genomes": {}, "settings": []})     # made for others
    CS.checkm2(out)
    assert len(runs) == 2 and C.read_json(CS._key_path(out)) == C.read_json(
        os.path.join(out, "subset.json"))["key"]
    rows, summ = CS.report(out)
    r = next(x for x in rows if x["setting"] == "competitive:default")
    assert r["d_contamination"] == pytest.approx(-10.5) and r["d_completeness"] == \
        pytest.approx(-0.5)
    assert r["residual_contamination"] == pytest.approx(0.5) and r["gate_accepted"] is True
    assert summ["n_chimeras"] == 1 and all(c["n"] == 1 for c in summ["cells"])
    with open(rep) as fh:
        lines = fh.readlines()
    with open(rep, "w") as fh:
        fh.writelines(lines[:-1])
    with pytest.raises(ValueError, match="lacks"):
        CS.report(out)
    # same inputs: staging keeps everything; other settings: restaged, old report dropped
    CS.stage(w, [S], out, per_cell=3)
    assert os.path.exists(rep)
    CS.stage(w, [S], out, per_cell=3, criterion=crit)
    assert not os.path.exists(os.path.join(out, "checkm2"))
    with pytest.raises(ValueError, match="not made for the staged genomes"):
        CS.report(out)
    monkeypatch.setattr(Q, "available_gb", lambda: 10.0)
    monkeypatch.delenv("NEED_FREE_WAIT_MIN", raising=False)    # stop at once, no polling
    with pytest.raises(SystemExit):
        CS.checkm2(out)
    # a restage that fails midway leaves no key: checkm2 cannot run on a partial input
    real_write, calls = C.write_fasta, []

    def flaky(path, recs):
        calls.append(path)
        if len(calls) == 2:
            raise OSError("disk full")
        return real_write(path, recs)
    monkeypatch.setattr(C, "write_fasta", flaky)
    with pytest.raises(OSError):
        CS.stage(w, [S], out, per_cell=3)                # settings differ from the last stage
    monkeypatch.setattr(C, "write_fasta", real_write)
    assert not os.path.exists(os.path.join(out, "subset.json"))
    with pytest.raises(FileNotFoundError):
        CS.checkm2(out)
    CS.stage(w, [S], out, per_cell=3, criterion=crit)
    # a source FASTA that differs from its manifest entry is refused before anything is removed
    staged_before = sorted(os.listdir(os.path.join(out, "input")))
    key_before = C.read_json(os.path.join(out, "subset.json"))["key"]
    with open(chims[1]["entry"]["fasta"], "a") as fh:
        fh.write(">x\nACGT\n")
    with pytest.raises(ValueError, match="differs from its manifest"):
        CS.stage(w, [S], str(tmp_path / "c3"), per_cell=3)
    with pytest.raises(ValueError, match="differs from its manifest"):
        CS.stage(w, [S], out, per_cell=3)                # other settings: a restage is due
    assert C.read_json(os.path.join(out, "subset.json"))["key"] == key_before
    assert sorted(os.listdir(os.path.join(out, "input"))) == staged_before


# ----------------------------------------------------------------- GUNC DIAMOND re-use
def test_gunc_source_assembles_in_chimera_order(tmp_path):
    g = tmp_path / "gunc"
    (g / "gene_calls").mkdir(parents=True)
    (g / "diamond_output").mkdir()
    genes = {"S__A": {"k141_1": 3, "k141_22": 1, "k141_5": 0},
             "S__B": {"c_9": 2, "c_10": 1}}
    for m, cg in genes.items():
        faa, dmd = [], []
        for c, n in cg.items():
            for i in range(1, n + 1):
                faa.append(f">{c}_{i} # x\nMK\n")
                if i != 2:                                    # gene 2 has no DIAMOND hit
                    dmd.append(f"{c}_{i}\tref{i}\t99.0\n")
        (g / "gene_calls" / f"{m}.genecalls.faa").write_text("".join(faa))
        (g / "diamond_output" / f"{m}.diamond.{RP.GUNC_DB_TAG}.out").write_text("".join(dmd))
    src = RP.GuncSource(str(g), ["S__A", "S__B"])
    n, lines, missing = src.assemble(["c_10", "k141_1", "k141_5", "k141_22"])
    assert n == 1 + 3 + 0 + 1
    assert [ln.split("\t")[0] for ln in lines] == ["c_10_1", "k141_1_1", "k141_1_3",
                                                   "k141_22_1"]
    assert missing == ["k141_5"]


# ----------------------------------------------------------------------- panel arm
def _synth_mags():
    """mag_validation/synth_mags.py imported read-only by path (the copy's reference)."""
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "synth_mags_ref", C.PRFBA + "/mag_validation/synth_mags.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_panel_copy_matches_synth_mags():
    from mag_pipeline.validation.planted import panel_arm as PA
    SM = _synth_mags()
    assert (PA.MEAN_FRAG, PA.MIN_FRAG, PA.SEED) == (SM.MEAN_FRAG, SM.MIN_FRAG, SM.SEED)
    rng = random.Random(11)
    contigs = [_seq(rng, L) for L in (180_000, 2_000, 75_000, 400_000, 9_000)]
    assert PA.fragment_seqs(contigs, random.Random(5)) == SM.fragment(contigs, random.Random(5))
    frags = SM.fragment(contigs, random.Random(5))
    for frac in (0.03, 0.1, 0.5, 0.9):
        for empty in (False, True):
            assert PA.take_to_fraction(frags, frac, random.Random(9), empty) == \
                SM.take_to_fraction(frags, frac, random.Random(9), empty)


def test_panel_arm_dose_accounting():
    from mag_pipeline.validation.planted import panel_arm as PA
    rng = random.Random(3)
    genome = [(f"s{i}", _seq(rng, 200_000)) for i in range(10)]              # 2 Mbp source
    donor = [(f"x{i}", _seq(rng, 150_000)) for i in range(6)]                # 900 kb donor
    dfr = PA.donor_fragments(donor, random.Random(4))
    assert all(len(f) >= PA.MIN_FRAG for f in dfr)
    for comp in (1.0, 0.7, 0.5, 0.3, 0.1):
        src, sm = PA.degrade(genome, comp, random.Random(1), random.Random(2))
        kept = sum(len(s) for _, s in src)
        assert kept == sm["src_bp"] and kept <= comp * sm["total_src_bp"] + 1
        prev = None
        for dose in (0.05, 0.10, 0.20, 0.30):
            graft, meta = PA.plant(src, dfr, dose, random.Random(8))
            added = sum(len(s) for _, s in graft)
            assert meta["donor_bp"] == added and meta["dose_target"] == dose
            assert meta["dose_realized"] == pytest.approx(added / kept, abs=1e-6)
            # the CORRECTIONS.md bug: realized dose tracked the target only at high
            # completeness; fixed, it is within one MIN_FRAG of the target everywhere
            assert meta["status"] == "ok"
            assert 0 <= dose * kept - added < PA.MIN_FRAG
            assert meta["contamination_share"] == pytest.approx(added / (kept + added), abs=1e-6)
            assert all(len(s) >= PA.MIN_FRAG for _, s in graft)
            if prev is not None:                       # nested: same order, longer prefix
                assert [s for _, s in graft][:len(prev) - 1] == prev[:-1]
            prev = [s for _, s in graft]
    # a target below every fragment: truncated, not a whole fragment (the old floor)
    src, _ = PA.degrade(genome, 0.1, random.Random(1), random.Random(2))
    small = PA.plant(src, [_seq(rng, 100_000)], 0.05, random.Random(8))[1]
    assert small["status"] == "ok" and small["donor_bp"] == int(0.05 * small["src_bp"])
    # the donor cannot supply the dose: whole donor, recorded as a shortfall
    big = PA.plant(src, dfr[:1], 0.30, random.Random(2))[1]
    assert big["status"] == "shortfall" and big["dose_realized"] < 0.30
    assert big["shortfall_bp"] == int(round(0.30 * big["src_bp"] - big["donor_bp"]))
    # a donor with no fragment >= MIN_FRAG: zero graft, recorded (never silent)
    tiny = PA.donor_fragments([("t", _seq(rng, PA.MIN_FRAG - 1))], random.Random(2))
    assert tiny == []
    z = PA.plant(src, tiny, 0.05, random.Random(2))[1]
    assert z["status"] == "shortfall" and z["donor_bp"] == 0


def test_panel_mag_files_and_ids(tmp_path):
    from mag_pipeline.validation.planted import panel_arm as PA
    rng = random.Random(5)
    src = [("s0", _seq(rng, 3000)), ("s1", _seq(rng, 4000))]
    graft = [("x0", _seq(rng, 2600))]
    m = PA.panel_mag_id("1004.13", 0.6, "same_family", 0.1)
    assert m == "panel__1004.13_c60_same_family_d10"
    PA.write_panel_mag(str(tmp_path / f"{m}.fa"), m, src, graft)
    names = [n for n, _, _ in C.read_fasta(str(tmp_path / f"{m}.fa"))]
    assert names == [f"{m}|s0", f"{m}|s1", f"{m}|x0"]
    rows = PA.truth_rows(m, src, graft, {"source": "1004.13"})
    assert [r["origin"] for r in rows] == ["source", "source", "donor"]


def test_exclude_regime_removes_source_and_relatives():
    from mag_pipeline.validation.planted import panel_arm as PA

    def hit(acc, ani, afq):
        return {"genome_id": acc, "ani": ani, "af_query": afq, "af_ref": afq,
                "identity": round(ani / 100, 4), "align_score": ani}
    src_rec = {"top20": [hit("GCA_SRC", 99.99, 99.0), hit("GCA_SIB", 97.1, 80.0),
                         hit("GCA_GEN", 88.0, 40.0)]}
    excl = PA.exclusion_set(["GCA_SRC"], src_rec)
    assert excl == {"GCA_SRC", "GCA_SIB"}
    chim = {"best_identity": 0.9999, "n_hits": 4, "top20": [
        hit("GCA_SRC", 99.99, 75.0), hit("GCA_SIB", 97.0, 70.0), hit("GCA_GEN", 88.0, 12.0),
        hit("GCA_FAM", 84.0, 30.0)]}
    out = PA.exclude_hits(chim, excl)
    assert [h["genome_id"] for h in out["top20"]] == ["GCA_GEN", "GCA_FAM"]
    assert [h["rank"] for h in out["top20"]] == [1, 2]
    assert out["excluded_hits"] == ["GCA_SRC", "GCA_SIB"] and out["n_hits"] == 2
    # GCA_GEN has the higher ANI but AF_query 12 < 15: the AF-aware best hit is GCA_FAM
    assert out["best_ref"] == "GCA_FAM" and out["best_identity"] == 0.84
    assert out["af_pass"] is True and out["ani_class"] == "<85"
    # nothing excluded: the best-hit fields equal mag_skani_hits' own computation
    same = PA.exclude_hits(chim, [])
    assert same["best_ref"] == "GCA_SRC" and same["best_identity"] == 0.9999
    assert same["top20"] == [dict(h, rank=i) for i, h in enumerate(chim["top20"], 1)]
    assert chim["top20"][0].get("rank") is None                # input not mutated


# ------------------------------------------------------------------- QC-gate check
CM2_HEAD = ("Name\tCompleteness_General\tContamination\tCompleteness_Specific\t"
            "Completeness_Model_Used\n")


def _gate_panel(tmp_path):
    """A dose-0 MAG and three planted MAGs (two at completeness 0.6, one at 0.9)."""
    from mag_pipeline.validation.planted import panel_arm as PA
    rng = random.Random(9)
    panel = tmp_path / "panel"
    src = [("s0", _seq(rng, 3000)), ("s1", _seq(rng, 2800))]
    graft = [("x0", _seq(rng, 2600))]
    m0 = PA.panel_mag_id("1004.13", 0.6, "none", 0.0)
    mags = {m0: {"completeness_target": 0.6, "dose_target": 0.0, "status": "ok",
                 "source": "1004.13", "relation": None, "dose_realized": 0.0}}
    PA.write_panel_mag(str(panel / "bins" / f"{m0}.fa"), m0, src, [])
    for cls, comp in (("same_family", 0.6), ("diff_phylum", 0.6), ("same_genus", 0.9)):
        m = PA.panel_mag_id("1004.13", comp, cls, 0.1)
        PA.write_panel_mag(str(panel / "bins" / f"{m}.fa"), m, src, graft)
        mags[m] = {"completeness_target": comp, "dose_target": 0.1, "status": "ok",
                   "source": "1004.13", "relation": cls, "dose_realized": 0.1,
                   "baseline_mag": m0}
    C.write_json(str(panel / "panel.json"), {"mags": mags})
    return panel, mags, m0


def _fake_checkm2(runs, rows_for):
    def fake(inp, odir, threads=16):
        runs.append(os.path.basename(os.path.dirname(os.path.abspath(inp))))
        os.makedirs(os.path.join(odir, "out"), exist_ok=True)
        rep = os.path.join(odir, "out", "quality_report.tsv")
        with open(rep, "w") as fh:
            fh.write(CM2_HEAD + "".join(rows_for(f[:-3]) for f in sorted(os.listdir(inp))))
        return rep
    return fake


def test_gate_check_pairs_and_gate(tmp_path, monkeypatch):
    from mag_pipeline import qc as Q
    from mag_pipeline.validation.planted import gate_check as GC
    panel, mags, m0 = _gate_panel(tmp_path)
    out = tmp_path / "gate"
    pairs = GC.stage(str(panel), str(out))
    assert set(pairs) == {m for m in mags if "_c60_" in m and m != m0}       # 0.9 is excluded
    assert set(pairs.values()) == {m0}
    staged = [n for n, _, _ in C.read_fasta(str(out / "before" / "input" / f"{sorted(pairs)[0]}.fa"))]
    assert staged == ["s0", "s1", "x0"]                                       # original ids

    def rows_for(g):
        if g == m0:
            return f"{m0}\t62.0\t1.5\t60.5\tGradient Boost (General Model)\n"
        return f"{g}\t62.0\t9.0\t61.0\tNeural Network (Specific Model)\n"
    runs = []
    monkeypatch.setattr(Q, "run_checkm2", _fake_checkm2(runs, rows_for))
    monkeypatch.setattr(Q, "available_gb", lambda: 100.0)
    GC.checkm2(str(out))
    assert runs == ["before", "after"]
    rows, summ = GC.gate(str(out))
    assert summ["n"] == 2 and summ["accepted"] == 2
    assert summ["gunc_clause"].startswith("inactive")
    r = rows[0]
    assert r["model"] == "specific" and r["d_completeness"] == pytest.approx(-0.5)
    assert r["d_contamination"] == pytest.approx(-7.5)
    # a removal that loses completeness without lowering contamination is rejected
    (out / "after" / "checkm2" / "out" / "quality_report.tsv").write_text(
        CM2_HEAD + f"{m0}\t55.0\t9.0\t55.0\tGradient Boost (General Model)\n")
    rows, summ = GC.gate(str(out))
    assert summ["accepted"] == 0 and "completeness" in rows[0]["reason"]


def test_gate_check_freshness_key_and_gunc_clause(tmp_path, monkeypatch):
    """pairs.json carries a key (panel.json sha256, selection, max_mags, FASTA sha256): an
    unchanged panel keeps staging and CheckM2; another max_mags or panel restages (CheckM2
    redone, never reused); gate refuses stale staging and CheckM2 made for other inputs."""
    from mag_pipeline import qc as Q
    from mag_pipeline.validation.planted import gate_check as GC
    panel, mags, m0 = _gate_panel(tmp_path)
    out = tmp_path / "gate"
    runs = []
    monkeypatch.setattr(Q, "run_checkm2", _fake_checkm2(
        runs, lambda g: f"{g}\t62.0\t{1.5 if g == m0 else 9.0}\t61.0\t"
                        f"Neural Network (Specific Model)\n"))
    monkeypatch.setattr(Q, "available_gb", lambda: 100.0)
    GC.stage(str(panel), str(out))
    key = C.read_json(str(out / "pairs.json"))["key"]
    assert key == GC.stage_key(str(panel))[0]
    with pytest.raises(ValueError, match="not made for the staged inputs"):
        GC.gate(str(out))
    GC.checkm2(str(out))
    t0 = os.stat(out / "pairs.json").st_mtime_ns
    GC.stage(str(panel), str(out))                       # current: nothing restaged
    GC.checkm2(str(out))
    assert os.stat(out / "pairs.json").st_mtime_ns == t0 and runs == ["before", "after"]
    # another max_mags: restaged, the old CheckM2 reports removed and redone
    GC.stage(str(panel), str(out), max_mags=1)
    meta = C.read_json(str(out / "pairs.json"))
    assert meta["key"] != key and len(meta["pairs"]) == 1 and meta["max_mags"] == 1
    assert not (out / "before" / "checkm2").exists()
    with pytest.raises(ValueError, match="not made for the staged inputs"):
        GC.gate(str(out))
    GC.checkm2(str(out))
    assert runs == ["before", "after", "before", "after"]
    assert GC.gate(str(out))[1]["n"] == 1
    # the panel changes (panel.json rewritten): gate refuses until `stage` restages
    man = C.read_json(str(panel / "panel.json"))
    C.write_json(str(panel / "panel.json"), dict(man, note="rebuilt"))
    with pytest.raises(ValueError, match="stale"):
        GC.gate(str(out))
    GC.stage(str(panel), str(out), max_mags=1)
    assert C.read_json(str(out / "pairs.json"))["key"] != meta["key"]
    # a FASTA that differs from its recorded sha256 is refused before anything is removed
    m1 = sorted(meta["pairs"])[0]
    man["mags"][m1]["sha256"] = "0" * 64
    C.write_json(str(panel / "panel.json"), man)
    before = _tree(out)
    with pytest.raises(ValueError, match="differs from its panel.json entry"):
        GC.stage(str(panel), str(out), max_mags=1)
    assert _tree(out) == before
    man["mags"][m1]["sha256"] = C.sha256_file(str(panel / "bins" / f"{m1}.fa"))
    C.write_json(str(panel / "panel.json"), man)
    GC.stage(str(panel), str(out), max_mags=1)
    GC.checkm2(str(out))
    # GUNC clause: current panel_run GUNC outputs of both MAGs of a pair activate it
    gdir = panel / "run" / "gunc" / "mags"
    for m, ok in ((m1, "True"), (m0, "False")):
        d = gdir / m
        d.mkdir(parents=True)
        C.write_tsv(str(d / GC.GUNC_TABLE), [{"genome": m, "pass.GUNC": ok,
                                               "clade_separation_score": "0.1",
                                               "taxonomic_level": "genus"}],
                    ["genome", "pass.GUNC", "clade_separation_score", "taxonomic_level"])
        C.write_json(str(d / "gunc.json"),
                     {"fasta_sha256": C.sha256_file(str(panel / "bins" / f"{m}.fa"))})
    rows, summ = GC.gate(str(out))
    assert summ["gunc_clause"].startswith("active for 1 of 1")
    assert rows[0]["before_gunc_pass"] is True and rows[0]["after_gunc_pass"] is False
    assert not rows[0]["accepted"] and "GUNC pass True -> False" in rows[0]["reason"]
    assert summ["gunc_pass_true_to_false"] == 1
    # a GUNC output made from other content does not count
    C.write_json(str(gdir / m0 / "gunc.json"), {"fasta_sha256": "1" * 64})
    rows, summ = GC.gate(str(out))
    assert summ["gunc_clause"].startswith("inactive") and rows[0]["accepted"]
    assert not (out / "before" / "gunc").exists()


# --------------------------------------------------------------- panel-arm driver
def _full_lin(p, f, g, s):
    return {"domain": "Bacteria", "phylum": p, "class": "C", "order": "O", "family": f,
            "genus": g, "species": s}


def _gtdb(lin):
    return ";".join(f"{k[0]}__{lin[k]}" for k in ("domain", "phylum", "class", "order",
                                                    "family", "genus", "species"))


def _toy_panel(tmp_path, doses=(0.1, 0.3)):
    """Source 1.1 (120 kb) with a donor of each panel class (2.1 same genus, 3.1 same family,
    4.1 different phylum), made by panel_arm.make at completeness 0.6."""
    from mag_pipeline.validation.planted import panel_arm as PA
    rng = random.Random(21)
    cdir = tmp_path / "contigs"
    cdir.mkdir(exist_ok=True)
    lin = {}
    for gid, n, lineage, acc in (
            ("1.1", 4, _full_lin("Pa", "Fa", "Ga", "Ga sp1"), "GCA_SRC"),
            ("2.1", 3, _full_lin("Pa", "Fa", "Ga", "Ga sp2"), "GCA_GEN"),
            ("3.1", 3, _full_lin("Pa", "Fa", "Gb", "Gb sp1"), "GCA_FAM"),
            ("4.1", 3, _full_lin("Pz", "Fz", "Gz", "Gz sp1"), "GCA_PHY")):
        path = str(cdir / f"{gid}.fna")
        if not os.path.exists(path):
            C.write_fasta(path, [(f"{gid}|c{i}", _seq(rng, 30_000).lower()) for i in range(n)])
        lin[gid] = {"accessions": [acc], "lineage": lineage, "length": n * 30_000}
    out = tmp_path / "panel"
    PA.make(str(out), ["1.1"], completeness=(0.6,), doses=doses, contigs_dir=str(cdir),
            lineages=lin)
    return out, lin, cdir


def _hit(acc, ani, afq, lineage=None):
    return {"genome_id": acc, "ani": ani, "af_query": afq, "af_ref": afq,
            "identity": round(ani / 100, 4), "align_score": ani,
            "lineage_gtdb": _gtdb(lineage) if lineage else None}


def _raw_for(q):
    """Toy raw skani records: the source's own accession, a >= 95% ANI relative (GCA_SIB) and
    the genus donor."""
    top = [_hit("GCA_SRC", 99.99, 90.0), _hit("GCA_SIB", 97.0, 60.0),
           _hit("GCA_GEN", 88.0, 20.0)]
    if q.endswith("genome_2.1"):
        top = [_hit("GCA_GEN", 99.99, 95.0), _hit("GCA_SRC", 88.0, 20.0)]
    return {"top20": top, "best_ref": top[0]["genome_id"], "best_ani": top[0]["ani"]}


def _fake_search(calls, mark=""):
    def fake(bins, outdir, mags=None, *, topk=100, threads=16, **kw):
        os.makedirs(outdir)
        qs = sorted(C.fasta_stem(f) for f in C.list_fastas(bins))
        calls.append(qs)
        with open(os.path.join(outdir, "search.log"), "w") as fh:
            fh.write(mark)
        hits = os.path.join(outdir, "hits.json")
        raw = {q: _raw_for(q) for q in qs}
        C.write_json(hits, raw)
        return raw, hits
    return fake


def test_panel_make_keeps_a_current_panel_and_plan_matches(tmp_path):
    from mag_pipeline.validation.planted import panel_arm as PA
    out, lin, cdir = _toy_panel(tmp_path)
    man = C.read_json(str(out / "panel.json"))
    assert len(man["mags"]) == 7 and man["settings"]["doses"] == [0.1, 0.3]
    for m, e in man["mags"].items():
        assert e["sha256"] == C.sha256_file(e["fasta"]) and e["status"] == "ok"
    t0, tree = os.stat(out / "panel.json").st_mtime_ns, _tree(out)
    _toy_panel(tmp_path)                                    # same settings: nothing rewritten
    assert os.stat(out / "panel.json").st_mtime_ns == t0 and _tree(out) == tree
    plan = PA.plan_counts(["1.1"], completeness=(0.6,), doses=(0.1, 0.3),
                          contigs_dir=str(cdir), lineages=lin)
    truth = C.read_tsv(str(out / "truth.tsv"))
    for cls, v in plan["by_class"].items():
        rows = [r for r in truth if r["relation"] == cls and r["origin"] == "donor"]
        assert v["contigs"] == len(rows) and v["bp"] == sum(int(r["length"]) for r in rows)
        assert v["mags"] == 2 and v["shortfall"] == 0
    # other settings: rebuilt, MAGs of the old settings removed
    _toy_panel(tmp_path, doses=(0.1,))
    man2 = C.read_json(str(out / "panel.json"))
    assert len(man2["mags"]) == 4
    assert sorted(os.listdir(out / "bins")) == sorted(f"{m}.fa" for m in man2["mags"])
    # a FASTA that lost its recorded sha256 makes the panel stale (rebuilt identically)
    f = man2["mags"][sorted(man2["mags"])[0]]["fasta"]
    with open(f, "a") as fh:
        fh.write(">extra\nACGT\n")
    assert PA.panel_current(str(out), man2["settings"]) is None
    _toy_panel(tmp_path, doses=(0.1,))
    assert C.sha256_file(f) == man2["mags"][sorted(man2["mags"])[0]]["sha256"]


def test_panel_search_chunks_keys_and_resumes(tmp_path, monkeypatch):
    from mag_pipeline.validation.planted import panel_run as PR
    out, _, _ = _toy_panel(tmp_path)
    calls = []
    monkeypatch.setattr(PR.S, "skani_search", _fake_search(calls))
    monkeypatch.setattr(PR.Q, "available_gb", lambda: 100.0)
    checks = PR.search(str(out), threads=1, chunk=3)
    queries = sorted(q for c in calls for q in c)
    genomes = [PR.genome_query(g) for g in ("1.1", "2.1", "3.1", "4.1")]
    pn = PR.Panel(str(out))
    assert queries == sorted(pn.scored() + genomes)          # 7 MAGs (dose 0 included) + 4
    assert [len(c) for c in calls] == [3, 3, 3, 2]
    rd = PR.run_dir(str(out))
    for m in pn.scored():
        assert C.read_json(PR.step1_path(rd, m))["fasta_sha256"] == pn.mags[m]["sha256"]
    staged = os.path.join(rd, "genomes", f"{genomes[0]}.fa")
    assert all(s.isupper() for _, _, s in C.read_fasta(staged))   # upper-cased copy
    assert checks["genomes"]["self_best"] == 2 and checks["dose0_mags"]["self_best"] == 1
    PR.search(str(out), threads=1, chunk=3)                  # every record current
    assert len(calls) == 4
    # a MAG rebuilt with other content (its panel.json sha256 updated): only it is searched
    m = sorted(pn.scored())[0]
    man = C.read_json(str(out / "panel.json"))
    with open(man["mags"][m]["fasta"], "a") as fh:
        fh.write(f">{m}|s99\n" + "ACGT" * 700 + "\n")
    man["mags"][m]["sha256"] = C.sha256_file(man["mags"][m]["fasta"])
    C.write_json(str(out / "panel.json"), man)
    PR.search(str(out), threads=1, chunk=3)
    assert calls[-1] == [m] and len(calls) == 5
    # the per-call cap is run_planted's MAX_SEARCH_QUERIES (50: skani 0.3.2 builds its ~36 GB
    # full index from 51 query files): one more is refused before anything runs, even when
    # every record is current, and the cap itself is accepted
    assert RP.MAX_SEARCH_QUERIES == 50
    with pytest.raises(ValueError, match="chunk size"):
        PR.search(str(out), chunk=RP.MAX_SEARCH_QUERIES + 1)
    assert len(calls) == 5
    PR.search(str(out), threads=1, chunk=RP.MAX_SEARCH_QUERIES, redo=True)
    assert len(calls) == 6 and len(calls[-1]) == 11          # all 11 queries in one call
    monkeypatch.setattr(PR.S, "skani_search", _fake_search(calls, RP.FULL_INDEX_MARK))
    with pytest.raises(RuntimeError, match="full marker index"):
        PR.search(str(out), threads=1, redo=True)
    monkeypatch.setattr(PR.Q, "available_gb", lambda: 10.0)
    with pytest.raises(SystemExit):
        PR.search(str(out), threads=1, redo=True)


def test_panel_step1_regimes_exclude_before_translation(tmp_path, monkeypatch):
    from mag_pipeline.validation.planted import panel_run as PR
    out, _, _ = _toy_panel(tmp_path)
    monkeypatch.setattr(PR.S, "skani_search", _fake_search([]))
    monkeypatch.setattr(PR.Q, "available_gb", lambda: 100.0)
    PR.search(str(out), threads=1)
    seen = []

    def translate(hits):
        seen.append({q: [h["genome_id"] for h in r["top20"]] for q, r in hits.items()})
        return {q: dict(r) for q, r in hits.items()}, {}
    monkeypatch.setattr(PR.R, "translate_hits", translate)
    monkeypatch.setattr(PR.S, "select", lambda mapped, knobs: {
        q: {"selected": [{"genome_id": r["top20"][0]["genome_id"]}] if r["top20"] else [],
            "tier": "species"} for q, r in mapped.items()})
    pn, rd = PR.Panel(str(out)), PR.run_dir(str(out))
    st = PR.Step1(pn, rd)
    m = next(x for x in pn.scored() if "same_genus_d10" in x)
    inc, exc = st.regime(m, "include", "1.1"), st.regime(m, "exclude", "1.1")
    assert seen[0][m] == ["GCA_SRC", "GCA_SIB", "GCA_GEN"]
    assert seen[1][m] == ["GCA_GEN"]                         # source + >= 95% ANI relative out
    assert inc["excluded"] == [] and exc["excluded"] == ["GCA_SIB", "GCA_SRC"]
    assert sorted(exc["excluded_hits"]) == ["GCA_SIB", "GCA_SRC"]
    assert S_own(exc) == ["GCA_GEN"] and S_own(inc) == ["GCA_SRC"]
    # the donor genome's records get the source's exclusion set too
    d = st.regime(PR.genome_query("2.1"), "exclude", "1.1")
    assert d["excluded_hits"] == ["GCA_SRC"]
    assert st.regime(m, "exclude", "1.1") is exc             # memoised
    with pytest.raises(ValueError):
        st.regime(m, "nope", "1.1")
    # donor_absent: the donor's species (its accession and every hit >= 95% ANI to the intact
    # donor genome) is removed from the MAG's hits before translation, as `exclude` removes the
    # source's; under `exclude` both sets are removed
    inc_d = st.regime(m, "include", "1.1", donor="2.1")
    assert seen[-1][m] == ["GCA_SRC", "GCA_SIB"]
    assert inc_d["excluded"] == inc_d["excluded_donor"] == ["GCA_GEN"]
    assert inc_d["excluded_source"] == [] and inc_d["donor_overlap"] == []
    assert inc_d["excluded_hits"] == ["GCA_GEN"] and S_own(inc_d) == ["GCA_SRC"]
    exc_d = st.regime(m, "exclude", "1.1", donor="2.1")
    assert seen[-1][m] == [] and S_own(exc_d) == []
    assert exc_d["excluded"] == ["GCA_GEN", "GCA_SIB", "GCA_SRC"]
    assert exc_d["excluded_source"] == ["GCA_SIB", "GCA_SRC"]
    assert st.regime(m, "include", "1.1", donor="2.1") is inc_d
    assert st.regime(m, "include", "1.1") is inc            # no donor: as before
    # the donor's set never removes the source's own accession (recorded as donor_overlap)
    st2 = PR.Step1(pn, rd)
    st2._raw[PR.genome_query("2.1")] = {"top20": [_hit("GCA_GEN", 99.99, 95.0),
                                                  _hit("GCA_SRC", 96.0, 30.0)]}
    g = st2.regime(m, "include", "1.1", donor="2.1")
    assert g["excluded"] == ["GCA_GEN"] and g["donor_overlap"] == ["GCA_SRC"]
    assert S_own(g) == ["GCA_SRC"]
    # a step-1 record made from other content is refused
    rec = C.read_json(PR.step1_path(rd, m))
    C.write_json(PR.step1_path(rd, m), dict(rec, fasta_sha256="0" * 64))
    with pytest.raises(RuntimeError, match="other content"):
        PR.Step1(pn, rd).raw(m)


def S_own(rec):
    return [s["genome_id"] for s in rec["selection"]["selected"]]


class _StubStep1:
    """regime() records for plan_unit: the MAG's hits (source, a same-family genome 9.1 and,
    with donor_hit, the donor 3.1) and the donor genome selecting itself; `donor` removes the
    donor's hits (the donor_absent database; not with leak). version[query] changes a record's
    raw key; af0 sets the dose-0 MAG's anchor AF_query."""

    def __init__(self, donor_hit=False, af0=None, leak=False):
        self.donor_hit = donor_hit
        self.af0 = af0              # AF_query of the dose-0 MAG's anchor hit (default 80)
        self.leak = leak            # a bug: the donor's hits are kept under donor_absent
        self.version = {}
        self.calls = []

    def regime(self, query, src_regime, source, donor=None):
        self.calls.append((query, src_regime, donor))
        L = {"1.1": _full_lin("Pa", "Fa", "Ga", "Ga sp1"),
             "9.1": _full_lin("Pa", "Fa", "Gc", "Gc sp1"),
             "3.1": _full_lin("Pa", "Fa", "Gb", "Gb sp1")}
        if "genome_" in query:
            g = query.rsplit("_", 1)[1]
            top = [dict(_hit(g, 99.9, 95.0, L.get(g, L["3.1"])), genome_id=g)]
        else:
            af = self.af0 if self.af0 is not None and "_none_" in query else 80.0
            top = [dict(_hit("x", 99.9, af, L["1.1"]), genome_id="1.1"),
                   dict(_hit("y", 88.0, 6.0, L["9.1"]), genome_id="9.1")]
            if self.donor_hit:
                top.append(dict(_hit("z", 87.0, 9.0, L["3.1"]), genome_id="3.1"))
        gone = [] if self.leak else [h["genome_id"] for h in top if h["genome_id"] == donor]
        top = [h for h in top if h["genome_id"] not in gone]
        sel = {"selected": [{"genome_id": top[0]["genome_id"]}] if top else [],
               "tier": "species" if top else "below"}
        return {"raw_key": f"{query}#{self.version.get(query, 0)}",
                "excluded": [donor] if donor else [], "excluded_source": [],
                "excluded_donor": [donor] if donor else [], "donor_overlap": [],
                "excluded_hits": gone, "mapped": {"top20": top}, "selection": sel}


def test_panel_units_and_donor_regimes(tmp_path):
    """donor_present: the donor genome's own step-1 reference is an other_mag_ref competitor
    (and the donor stays in the database, so the MAG's hit list can bring it in too);
    donor_absent: the donor's species is removed from the database before the MAG's step 1,
    so its references are in no panel, in any role. Dose 0 is audited once per class in
    both donor regimes, in that class's database; the re-anchoring baseline is the dose-0 MAG
    in the unit's database."""
    from mag_pipeline.validation.planted import panel_run as PR
    out, _, _ = _toy_panel(tmp_path)
    pn = PR.Panel(str(out))
    us = PR.units(pn)
    by = collections_counter((u["regime"], u["dose"] > 0) for u in us)
    for reg in PR.REGIMES:
        assert by[(reg, True)] == 6 and by[(reg, False)] == 3
    m0 = next(m for m in pn.scored() if "_none_" in m)
    for reg in PR.REGIMES:
        z = [u for u in us if u["regime"] == reg and u["dose"] == 0]
        assert sorted(u["unit"] for u in z) == sorted(
            f"{m0}{PR.DOSE0_TAG}{c}" for c in ("diff_phylum", "same_family", "same_genus"))
        assert {u["relation"]: u["donor"] for u in z} == {
            "same_genus": "2.1", "same_family": "3.1", "diff_phylum": "4.1"}
    p = dict(A.DEFAULT_PARAMS)
    m = next(x for x in pn.scored() if "same_family_d10" in x)
    for donor_hit, role in ((False, "other_mag_ref"), (True, "hitlist")):
        st = _StubStep1(donor_hit)
        plans = {u["regime"]: PR.plan_unit(u, st, pn, p) for u in us if u["mag"] == m}
        pres, absent = plans["include.donor_present"], plans["include.donor_absent"]
        assert pres["donor_refs"] == absent["donor_refs"] == ["3.1"]
        assert pres["panel"]["3.1"]["roles"][m] == role
        assert pres["panel"]["1.1"]["roles"][m] == "own" and pres["own"][m] == ["1.1"]
        assert pres["panel"]["9.1"]["roles"][m] == "hitlist"
        assert "3.1" not in absent["panel"]                  # in no role, hit list included
        assert absent["step1"]["excluded_donor"] == ["3.1"]
        assert pres["step1"]["excluded_donor"] == []
        assert absent["step1"]["excluded_hits"] == (["3.1"] if donor_hit else [])
        assert PR.genome_query("3.1") in pres["selection"]
        assert PR.genome_query("3.1") not in absent["selection"]
        # the re-anchoring baseline: the dose-0 MAG in the unit's own database
        assert (m0, "include", "3.1") in st.calls and (m0, "include", None) in st.calls
        assert absent["baseline"]["excluded_donor"] == ["3.1"]
        assert pres["baseline"]["excluded_donor"] == []
    # a dose-0 unit carries its class's donor: as other_mag_ref under donor_present, removed
    # from the database under donor_absent
    for reg, hit, want in (("include.donor_present", False, "other_mag_ref"),
                           ("include.donor_present", True, "hitlist"),
                           ("include.donor_absent", True, None)):
        u0 = next(u for u in us if u["unit"] == f"{m0}{PR.DOSE0_TAG}same_family"
                  and u["regime"] == reg)
        pl = PR.plan_unit(u0, _StubStep1(hit), pn, p)
        assert ((pl["panel"].get("3.1") or {}).get("roles") or {}).get(m0) == want
        assert pl["baseline"] == pl["step1"]                 # dose 0: its own record


def collections_counter(it):
    import collections
    return collections.Counter(it)


def _panel_unit(mag, regime, rel, dose, spec, *, unit=None, stratum=">=60"):
    rows, truth = [], {}
    for orig, origin, L, kw in spec:
        rows.append(_row(mag, orig, L, **kw))
        truth[C.contig_name(mag, orig)] = (origin, L)
    s, d = regime.split(".")
    u = {"unit": unit or mag, "regime": regime, "src_regime": s, "donor_regime": d,
         "mag": mag, "relation": rel, "donor": "2.1", "dose": dose,
         "completeness": 0.6, "source": "1.1", "dose_realized": dose}
    return {"u": u, "meta": {"reanchored": False, "af_stratum": stratum}, "rows": rows,
            "truth": truth}


def _panel_loaded(regime="include.donor_absent", stratum=">=60"):
    src = [(f"s{i}", "source", 60_000, {}) for i in range(8)] + [("s8", "source", 10_000, FP)]
    planted = src + [("x0", "donor", 25_000, FAR), ("x1", "donor", 25_000, FAR),
                     ("x2", "donor", 5_000, NOEV)]
    m0 = "panel__1.1_c60_none_d00"
    return [_panel_unit(m0, regime, "same_genus", 0.0, src, unit=f"{m0}__as_same_genus",
                        stratum=stratum),
            _panel_unit("panel__1.1_c60_same_genus_d10", regime, "same_genus", 0.1, planted,
                        stratum=stratum)]


def test_panel_truth_scoring_clean_truth():
    """Clean truth: every source contig is genuine (no baseline exclusion); dose-0 false
    removals are counted beside the pooled rows."""
    from mag_pipeline.validation.planted import panel_run as PR
    loaded = _panel_loaded() + _panel_loaded("exclude.donor_absent", stratum="abstained")
    grid = _default("competitive")
    cells, pooled = PR.score_units(loaded, grid, regimes=("include.donor_absent",
                                                          "exclude.donor_absent"))
    c = next(x for x in cells if x["regime"] == "include.donor_absent"
             and x["relation"] == "same_genus" and x["dose"] == 0.1 and x["completeness"] == 0.6
             and x["stratum"] == "all")
    # DESIGN 6 cells: rule x class x dose x anchor AF_query stratum (the dose-0 MAG's anchor
    # in the unit's database, constant over a pair's doses), here also x completeness
    by_stratum = {x["stratum"]: x for x in cells if x["regime"] == "include.donor_absent"
                  and x["relation"] == "same_genus" and x["dose"] == 0.1
                  and x["completeness"] == 0.6}
    assert set(by_stratum) == {">=60", "all"}
    assert by_stratum[">=60"]["tp_bp"] == by_stratum["all"]["tp_bp"] == 50_000
    strata = {(x["regime"], x["stratum"]) for x in cells if x["relation"] == "all"
              and x["dose"] == "all" and x["completeness"] == "all"}
    assert strata == {("include.donor_absent", ">=60"), ("include.donor_absent", "all"),
                      ("exclude.donor_absent", "abstained"), ("exclude.donor_absent", "all"),
                      ("all", ">=60"), ("all", "abstained"), ("all", "all")}
    ps = {r["regime"]: json.loads(r["strata"]) for r in pooled}
    assert set(ps["all"]) == {">=60", "abstained"}
    assert ps["include.donor_absent"][">=60"]["bp_precision"] == pytest.approx(50 / 60)
    assert ps["include.donor_absent"][">=60"]["n_units"] == 1
    assert (c["tp"], c["fp"], c["fn"]) == (2, 1, 1)
    assert (c["tp_bp"], c["fp_bp"], c["fn_bp"]) == (50_000, 10_000, 5_000)
    assert c["bp_precision"] == pytest.approx(50 / 60) and c["bp_recall"] == pytest.approx(50 / 55)
    assert c["genuine_bp_lost"] == 10_000 and c["contaminant_bp_left"] == 5_000
    assert c["baseline_contigs"] == 0                        # nothing excluded
    p = {r["regime"]: r for r in pooled}
    assert p["include.donor_absent"]["dose0_fp"] == 1
    assert p["include.donor_absent"]["dose0_fp_bp"] == 10_000
    assert p["include.donor_absent"]["n_units"] == 1           # dose > 0 units only
    assert p["all"]["tp_bp"] == 100_000 and p["all"]["dose0_fp"] == 2
    assert p["all"]["bp_precision"] == pytest.approx(50 / 60)
    assert p["include.donor_absent"]["classes_checked"] == []  # < 20 planted contigs
    # truth.tsv must agree with the headers
    from mag_pipeline.validation.planted import panel_arm as PA

    class _Pn:
        dir = None
    pn = _Pn()
    with pytest.raises(ValueError, match="contradicts"):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            pn.dir = d
            C.write_tsv(os.path.join(d, "truth.tsv"), [
                {"mag": "panel__1.1_c60_none_d00", "contig": "panel__1.1_c60_none_d00|x0",
                 "length": 10, "origin": "source"}], PA.TRUTH_COLUMNS)
            PR.load_truth(pn)


def test_panel_summary_format_read_by_score_planted(tmp_path):
    from mag_pipeline.validation.planted import panel_run as PR
    regimes = ("include.donor_absent", "exclude.donor_absent")
    loaded = _panel_loaded() + _panel_loaded("exclude.donor_absent")
    cells, pooled = PR.score_units(loaded, regimes=regimes)
    summ = PR.summary_json(pooled, regimes, len(loaded), [], {})
    assert summ["format"] == SP.PANEL_SUMMARY_FORMAT and summ["grid_key"] == SP.grid_key()
    comp = _default("competitive")[0]["grid_id"]
    assert summ["defaults"]["competitive"] == comp
    r = summ["by_grid"][comp]["regimes"]["include.donor_absent"]
    assert r["bp_precision"] == pytest.approx(50 / 60) and r["dose0_fp"] == 1
    chosen = next(g["grid_id"] for g in SP.GRID if g["rule"] == "combined"
                  and not g["is_default"])
    lines = SP.panel_lines(summ, {"chosen": {"grid_id": chosen}})
    text = "\n".join(lines)
    assert "Panel arm (clean truth) beside the criterion" in text
    assert f"| chosen | {chosen} | include.donor_absent |" in text
    for rule in ("competitive", "combined", "literal"):
        gid = _default(rule)[0]["grid_id"]
        assert f"| {rule} default | {gid} | all |" in text
    assert f"| competitive default | {comp} | include.donor_absent | 1 | 3 | 0.833 |" in text
    assert "comp_cov" in text and "baseline" in text and "dose0" in text
    row = next(ln for ln in lines if ln.startswith(f"| competitive default | {comp} | "
                                                    f"include.donor_absent |"))
    assert row.endswith("| 1 (10000) / 1 |")                # false removals (bp) / audits
    # any other JSON is printed as given (the format before panel_run)
    assert SP.panel_lines({"precision": 0.97}, None) == [
        "Panel arm (clean truth) precision beside it: {'precision': 0.97}"]
    assert "another parameter grid" in "\n".join(SP.panel_lines(
        dict(summ, grid_key="0" * 64), None))
    # end to end: score_planted --panel-summary on a real-chimera work dir
    w = str(tmp_path / "work")
    chims = _pair()
    _write_manifest(w, chims)
    _write_evidence(w, chims)
    path = C.write_json(str(tmp_path / "panel_summary.json"), summ) or \
        str(tmp_path / "panel_summary.json")
    SP.run(w, [S], out=str(tmp_path / "score"), panel_summary=path)
    rep = (tmp_path / "score" / "REPORT.md").read_text()
    assert "Panel arm (clean truth) beside the criterion" in rep
    crit = C.read_json(str(tmp_path / "score" / "criterion.json"))
    assert crit["panel_arm"]["format"] == SP.PANEL_SUMMARY_FORMAT
    ch = crit["decision"]["chosen"]["grid_id"]
    assert f"| chosen | {ch} |" in rep


def test_panel_evidence_keys_and_staleness(tmp_path, monkeypatch):
    """Evidence units are keyed (FASTA, GUNC output, step 1, targets + DNA, code, params):
    current units are kept, a changed GUNC output or code redoes them, stale GUNC output is
    refused, a unit whose own-reference DNA is missing is refused, and `score` refuses
    evidence of another FASTA, schema or code."""
    from mag_pipeline.validation.planted import panel_run as PR
    out, _, cdir = _toy_panel(tmp_path)
    pn = PR.Panel(str(out))
    rd = PR.run_dir(str(out))
    m = next(x for x in pn.scored() if "same_genus_d10" in x)
    real_units = PR.units
    dna = {"1.1": str(cdir / "1.1.fna"), "9.1": str(cdir / "3.1.fna")}
    aligned = []
    stub = _StubStep1(af0=25.0)

    def fake_align(rd_, kind, targets, names, seqs, dna_, dna_sha, p, threads):
        aligned.append((kind, targets))
        return {}
    monkeypatch.setattr(PR, "Step1", lambda pn_, rd_: stub)
    monkeypatch.setattr(PR, "units", lambda pn_, regimes=PR.REGIMES: [
        u for u in real_units(pn_, ("include.donor_absent",)) if u["mag"] == m])
    monkeypatch.setattr(PR, "ref_dna", lambda gids, pn_, rd_, fetch=True: (
        {g: dna.get(g) for g in gids}, {g: "panel_contigs" for g in gids}, {}))
    monkeypatch.setattr(PR, "align_group", fake_align)
    with pytest.raises(FileNotFoundError, match="no GUNC output"):
        PR.evidence(str(out))
    view = out / "run" / "gunc" / "mags" / m
    view.mkdir(parents=True)
    C.write_tsv(str(view / RP.GUNC_TABLE), [{"genome": m, "pass.GUNC": "True"}],
                ["genome", "pass.GUNC"])
    C.write_json(str(view / "gunc.json"), {"fasta_sha256": "0" * 64})
    with pytest.raises(RuntimeError, match="other content"):
        PR.evidence(str(out))
    C.write_json(str(view / "gunc.json"), {"fasta_sha256": pn.mags[m]["sha256"],
                                           "mode": "pooled"})
    res = PR.evidence(str(out))
    assert res["written"] == 1 and ("comp", ("1.1", "9.1")) in aligned
    assert ("own", ("1.1",)) in aligned
    js = os.path.join(PR.evidence_dir(rd, "include.donor_absent"), f"{m}.json")
    meta = C.read_json(js)
    assert meta["key"]["fasta_sha256"] == pn.mags[m]["sha256"]
    assert meta["key"]["audit_code"] == P.audit_code() and meta["own_targets"] == ["1.1"]
    assert meta["gunc_mode"] == "pooled"
    # the anchor AF_query stratum is the dose-0 MAG's (AF_query 25 in the unit's database),
    # not the planted MAG's own anchor's (80)
    assert (meta["af_stratum"], meta["anchor_af_query"], meta["dose0_anchor_af_query"]) == (
        "<30", 80.0, 25.0)
    rows = C.read_tsv(js[:-5] + ".tsv")
    assert {r["contig"] for r in rows} == {n for n, _, _ in C.read_fasta(pn.mags[m]["fasta"])}
    assert all(r["cov_z"] == "" and r["cov_profile_z"] == "" for r in rows)  # no depths
    assert {r["gunc_mag_pass"] for r in rows} == {"1"}         # the MAG's GUNC verdict
    n = len(aligned)
    assert PR.evidence(str(out)) == {} and len(aligned) == n              # current: kept
    C.write_tsv(str(view / RP.GUNC_TABLE), [{"genome": m, "pass.GUNC": "False"}],
                ["genome", "pass.GUNC"])
    assert PR.evidence(str(out))["written"] == 1                         # GUNC changed
    assert C.read_json(js)["gunc"]["pass"] is False
    assert {r["gunc_mag_pass"] for r in C.read_tsv(js[:-5] + ".tsv")} == {"0"}
    real_code = P.audit_code
    code = dict(real_code(), **{"qc.py": "0" * 64})
    monkeypatch.setattr(PR.P, "audit_code", lambda: code)
    assert PR.evidence(str(out))["written"] == 1                         # other code
    monkeypatch.setattr(PR.P, "audit_code", real_code)
    # score refuses evidence of another code version, schema or FASTA
    with pytest.raises(ValueError, match="another version"):
        PR.load_units(pn, rd, ("include.donor_absent",))
    good = dict(C.read_json(js), key=dict(C.read_json(js)["key"], audit_code=real_code()))
    C.write_json(js, dict(good, schema=0))
    with pytest.raises(ValueError, match="schema"):
        PR.load_units(pn, rd, ("include.donor_absent",))
    C.write_json(js, dict(good, key=dict(good["key"], fasta_sha256="1" * 64)))
    with pytest.raises(ValueError, match="other MAG content"):
        PR.load_units(pn, rd, ("include.donor_absent",))
    C.write_json(js, good)
    loaded, missing = PR.load_units(pn, rd, ("include.donor_absent",))
    assert len(loaded) == 1 and missing == []
    assert PR.gunc_mode_counts(loaded) == {"pooled": 1}        # per distinct MAG
    # score recomputes every unit's key as `evidence` does: a GUNC output or step-1 record
    # that changed after the evidence was written is refused (rerun `panel_run evidence`)
    C.write_tsv(str(view / RP.GUNC_TABLE), [{"genome": m, "pass.GUNC": "True"}],
                ["genome", "pass.GUNC"])
    with pytest.raises(ValueError, match="stale"):
        PR.load_units(pn, rd, ("include.donor_absent",))
    C.write_tsv(str(view / RP.GUNC_TABLE), [{"genome": m, "pass.GUNC": "False"}],
                ["genome", "pass.GUNC"])
    assert len(PR.load_units(pn, rd, ("include.donor_absent",))[0]) == 1
    C.write_json(str(view / "gunc.json"), {"fasta_sha256": pn.mags[m]["sha256"],
                                           "mode": "direct"})
    with pytest.raises(ValueError, match="stale"):                   # GUNC mode in the key
        PR.load_units(pn, rd, ("include.donor_absent",))
    C.write_json(str(view / "gunc.json"), {"fasta_sha256": pn.mags[m]["sha256"],
                                           "mode": "pooled"})
    stub.version[m] = 1                                                # the MAG's step 1
    with pytest.raises(ValueError, match="stale"):
        PR.load_units(pn, rd, ("include.donor_absent",))
    stub.version[m] = 0
    m0 = pn.mags[m]["baseline_mag"]
    stub.version[m0] = 1                                    # its dose-0 MAG's (re-anchoring)
    with pytest.raises(ValueError, match="stale"):
        PR.load_units(pn, rd, ("include.donor_absent",))
    stub.version[m0] = 0
    assert len(PR.load_units(pn, rd, ("include.donor_absent",))[0]) == 1
    # the own reference without DNA: the unit is refused (as audit_iteration refuses a MAG)
    dna.pop("1.1")
    PR.evidence(str(out), redo=True)
    ref = C.read_json(os.path.join(rd, "evidence", "refused.json"))["refused"]
    assert list(ref) == [f"include.donor_absent/{m}"]
    assert "own reference DNA" in ref[f"include.donor_absent/{m}"]
    assert PR.load_units(pn, rd, ("include.donor_absent",)) == ([], [
        f"include.donor_absent/{m}"])                     # its old evidence was removed


def test_panel_evidence_redoes_exactly_the_units_whose_inputs_changed(tmp_path, monkeypatch):
    """A changed DNA of one target genome redoes exactly the units whose panel holds it; a
    changed step-1 record of the donor genome redoes its donor_present units (its own
    references are their other_mag_ref competitors); `score` refuses the old evidence; the
    MAG's GUNC verdict reaches every evidence row."""
    from mag_pipeline.validation.planted import panel_run as PR
    out, _, _ = _toy_panel(tmp_path)
    pn = PR.Panel(str(out))
    rd = PR.run_dir(str(out))
    mags = [next(x for x in pn.scored() if t in x) for t in ("same_family_d10",
                                                              "diff_phylum_d10")]
    real_units = PR.units
    stub = _StubStep1()
    (tmp_path / "dna").mkdir()
    dna = {}
    for g in ("1.1", "9.1", "3.1", "4.1"):
        dna[g] = str(tmp_path / "dna" / f"{g}.fna")
        C.write_fasta(dna[g], [(f"{g}|c0", "ACGT" * 50)])
    monkeypatch.setattr(PR, "Step1", lambda pn_, rd_: stub)
    monkeypatch.setattr(PR, "units", lambda pn_, regimes=PR.REGIMES: [
        u for u in real_units(pn_, ("include.donor_present",)) if u["mag"] in mags])
    monkeypatch.setattr(PR, "ref_dna", lambda gids, pn_, rd_, fetch=True: (
        {g: dna.get(g) for g in gids}, {g: "panel_contigs" for g in gids}, {}))
    monkeypatch.setattr(PR, "align_group", lambda *a, **k: {})
    done, real_write = [], PR.write_unit
    monkeypatch.setattr(PR, "write_unit",
                        lambda k, *a, **kw: done.append(k[1]) or real_write(k, *a, **kw))
    for mm in mags:
        view = out / "run" / "gunc" / "mags" / mm
        view.mkdir(parents=True)
        C.write_tsv(str(view / RP.GUNC_TABLE), [{"genome": mm, "pass.GUNC": "False"}],
                    ["genome", "pass.GUNC"])
        C.write_json(str(view / "gunc.json"), {"fasta_sha256": pn.mags[mm]["sha256"],
                                               "mode": "pooled"})
    assert PR.evidence(str(out))["written"] == 2 and sorted(done) == sorted(mags)
    edir = PR.evidence_dir(rd, "include.donor_present")
    for mm, donor in zip(mags, ("3.1", "4.1")):
        meta = C.read_json(os.path.join(edir, f"{mm}.json"))
        assert meta["key"]["targets"] == sorted(["1.1", "9.1", donor])
        assert meta["donor_refs_in_panel"] == {donor: "other_mag_ref"}
        rows = C.read_tsv(os.path.join(edir, f"{mm}.tsv"))
        assert {r["gunc_mag_pass"] for r in rows} == {"0"}      # GUNC fails the MAG
    # one target genome's DNA changes (4.1, the diff_phylum donor's reference): score refuses
    # that unit, and evidence redoes it alone
    C.write_fasta(dna["4.1"], [("4.1|c0", "TTGCA" * 41)])
    with pytest.raises(ValueError, match="stale"):
        PR.load_units(pn, rd, ("include.donor_present",))
    done.clear()
    assert PR.evidence(str(out))["written"] == 1 and done == [mags[1]]
    # the donor genome 3.1's step-1 record changes (same selection, so the same panel): its
    # donor_present unit alone is redone
    stub.version[PR.genome_query("3.1")] = 1
    with pytest.raises(ValueError, match="stale"):
        PR.load_units(pn, rd, ("include.donor_present",))
    done.clear()
    assert PR.evidence(str(out))["written"] == 1 and done == [mags[0]]
    loaded, missing = PR.load_units(pn, rd, ("include.donor_present",))
    assert len(loaded) == 2 and missing == []
    assert PR.gunc_mode_counts(loaded) == {"pooled": 2}


def test_panel_pooled_gunc_assembly(tmp_path):
    """Pools hold every distinct contig sequence of a source's MAGs once; a MAG's GUNC input is
    its own contigs' genes and DIAMOND lines, renamed to its contig ids in its contig order."""
    from mag_pipeline.validation.planted import panel_run as PR
    out, _, _ = _toy_panel(tmp_path)
    pn = PR.Panel(str(out))
    mags = pn.scored()
    pools, mag_map = PR.build_pools(pn, mags)
    assert list(pools) == ["panel__pool_1.1"]
    seqs = {}
    for mm in mags:
        for n, _, s in C.read_fasta(pn.mags[mm]["fasta"]):
            seqs.setdefault(s, n)
    assert len(pools["panel__pool_1.1"]) == len(seqs)          # each sequence once
    g = tmp_path / "gunc"
    (g / "gene_calls").mkdir(parents=True)
    (g / "diamond_output").mkdir()
    faa, dmd = [], []
    for i, (pc, _) in enumerate(pools["panel__pool_1.1"]):
        for k in range(1, (i % 3) + 1):                         # 0, 1 or 2 genes
            faa.append(f">{pc}_{k} # x\nMK\n")
            if k == 1:
                dmd.append(f"{pc}_{k}\tref{i}\t99.0\n")
    (g / "gene_calls" / "panel__pool_1.1.genecalls.faa").write_text("".join(faa))
    (g / "diamond_output" / f"panel__pool_1.1.diamond.{RP.GUNC_DB_TAG}.out").write_text(
        "".join(dmd))
    src = RP.GuncSource(str(g), ["panel__pool_1.1"])
    m = next(x for x in mags if "diff_phylum_d30" in x)
    n_genes, lines = PR.assemble_pooled(src, mag_map[m])
    origs = [C.split_contig_name(n)[1] for n, _, _ in C.read_fasta(pn.mags[m]["fasta"])]
    assert [o for o, _ in mag_map[m]] == origs
    assert n_genes == sum(len(src.genes.get(pc, [])) for _, pc in mag_map[m])
    want = [f"{o}_1" for o, pc in mag_map[m] if src.genes.get(pc)]
    assert [ln.split("\t")[0] for ln in lines] == want
    assert all(ln.endswith("\n") for ln in lines)
    # check picks: the dose-0 MAG first
    assert PR.check_pick(pn, mags, 2)[0].endswith("_none_d00") or \
        any(x.endswith("_none_d00") for x in PR.check_pick(pn, mags, 2))
    recs = [("a", "ACGT" * 50), ("b", "GG")]
    C.write_fasta(str(tmp_path / "x.fa"), recs)
    assert PR._staged(recs)["sha256"] == C.sha256_file(str(tmp_path / "x.fa"))


def test_panel_anchor_table_and_donor_note():
    """Per regime x class (dose > 0 units): anchor = source / donor, re-anchoring, and how the
    donor genome's references entered the panel (each unit once per role); the note reports
    every regime (under donor_absent the donor's species is not in the database: none)."""
    from mag_pipeline.validation.planted import panel_run as PR
    loaded = (_panel_loaded("include.donor_present") + _panel_loaded("exclude.donor_present")
              + _panel_loaded("exclude.donor_absent"))
    metas = {"include.donor_present": {"anchor_is_source": True, "anchor_is_donor": False,
                                       "reanchored": False,
                                       "donor_refs_in_panel": {"2.1": "hitlist"}},
             "exclude.donor_present": {"anchor_is_source": False, "anchor_is_donor": True,
                                       "reanchored": True,
                                       "donor_refs_in_panel": {"2.1": "own", "2.2": "own"}},
             "exclude.donor_absent": {"anchor_is_source": False, "anchor_is_donor": False,
                                      "reanchored": False, "donor_refs_in_panel": {}}}
    for x in loaded:
        if x["u"]["dose"] > 0:
            x["meta"] = metas[x["u"]["regime"]]
    t = {(r["regime"], r["relation"]): r for r in PR.anchor_table(loaded)}
    assert set(t) == {(r, c) for r in metas for c in ("all", "same_genus")}  # dose 0 left out
    inc, exc = t[("include.donor_present", "same_genus")], t[("exclude.donor_present", "all")]
    assert (inc["n_units"], inc["anchor_is_source"], inc["donor_as_hitlist"]) == (1, 1, 1)
    assert (exc["anchor_is_donor"], exc["reanchored"], exc["donor_as_own"]) == (1, 1, 1)
    assert exc["donor_in_panel"] == 1 and exc["donor_as_other_mag_ref"] == 0
    assert t[("exclude.donor_absent", "all")]["donor_in_panel"] == 0
    note = PR.donor_note(PR.anchor_table(loaded))
    assert "exclude.donor_present: donor references in 1 of 1 panels (hit list 0, own " \
           "reference 1, other_mag_ref 0), anchor = donor 1" in note
    assert "exclude.donor_absent: donor references in 0 of 1 panels (hit list 0, own " \
           "reference 0, other_mag_ref 0), anchor = donor 0" in note
    assert "removed from the database" in note


def test_panel_donor_regime_decision_diff():
    """Units whose decisions differ between the donor regimes (same source regime and unit),
    at every rule's production default: here the planted contigs lose their competitor
    under donor_absent."""
    from mag_pipeline.validation.planted import panel_run as PR
    pres = _panel_loaded("include.donor_present")
    absent = _panel_loaded("include.donor_absent")
    src = [(f"s{i}", "source", 60_000, {}) for i in range(8)] + [("s8", "source", 10_000, FP)]
    absent[1] = _panel_unit("panel__1.1_c60_same_genus_d10", "include.donor_absent",
                            "same_genus", 0.1, src + [("x0", "donor", 25_000, NOEV),
                                                      ("x1", "donor", 25_000, NOEV),
                                                      ("x2", "donor", 5_000, NOEV)])
    d = PR.donor_regime_diff(pres + absent + _panel_loaded("exclude.donor_absent"))
    assert set(d) == {"include"}                          # exclude has one donor regime only
    assert d["include"]["competitive"] == {"units": 1, "differ": 1, "dose0_units": 1,
                                           "dose0_differ": 0}
    assert d["include"]["literal"]["differ"] == 0          # literal ignores competitors


def test_panel_donor_absent_leak_is_refused_before_alignment(tmp_path, monkeypatch):
    """donor_absent: a genome of the donor's species in a unit's panel (here a step 1 that
    keeps the donor's hits) stops `evidence` before anything is aligned."""
    from mag_pipeline.validation.planted import panel_run as PR
    out, _, cdir = _toy_panel(tmp_path)
    pn = PR.Panel(str(out))
    m = next(x for x in pn.scored() if "same_family_d10" in x)
    real_units = PR.units
    aligned = []
    monkeypatch.setattr(PR, "Step1", lambda pn_, rd_: _StubStep1(donor_hit=True, leak=True))
    monkeypatch.setattr(PR, "units", lambda pn_, regimes=PR.REGIMES: [
        u for u in real_units(pn_, regimes) if u["mag"] == m])
    monkeypatch.setattr(PR, "ref_dna", lambda gids, pn_, rd_, fetch=True: (
        {g: str(cdir / "1.1.fna") for g in gids}, {g: "panel_contigs" for g in gids}, {}))
    monkeypatch.setattr(PR, "align_group", lambda *a, **k: aligned.append(a) or {})
    with pytest.raises(RuntimeError, match="entered its panel"):
        PR.evidence(str(out), regimes=("include.donor_absent",), allow_missing_gunc=True)
    assert aligned == []
    # the same step 1 under donor_present is no leak (the donor is in that database)
    rd = PR.run_dir(str(out))
    pu = PR.plan_units(pn, rd, ("include.donor_present",), fetch=False, for_score=True)
    assert all(pl["panel"]["3.1"]["roles"][m] == "hitlist" for pl in pu["plans"].values())
    # without the bug the donor_absent unit plans with no genome of the donor's species
    monkeypatch.setattr(PR, "Step1", lambda pn_, rd_: _StubStep1(donor_hit=True))
    pu = PR.plan_units(pn, rd, ("include.donor_absent",), fetch=False, for_score=True)
    assert len(pu["plans"]) == 1
    assert all("3.1" not in pl["panel"] for pl in pu["plans"].values())


def test_panel_gunc_modes_per_mag_and_check_batch(tmp_path):
    """GUNC modes are counted per distinct MAG from the evidence meta (a MAG is audited by
    several units), and run/gunc/check.json is reported only when it compared the GUNC batch
    the scored pooled outputs come from."""
    from mag_pipeline.validation.planted import panel_run as PR
    loaded = _panel_loaded("include.donor_present") + _panel_loaded("include.donor_absent")
    for x in loaded:
        x["meta"].update(gunc_mode="pooled", gunc_batch="B1")
    assert len(loaded) == 4 and PR.gunc_mode_counts(loaded) == {"pooled": 2}
    rd = str(tmp_path / "run")
    assert PR.gunc_check_summary(rd, loaded) is None
    os.makedirs(os.path.join(rd, "gunc"))
    C.write_json(os.path.join(rd, "gunc", "check.json"),
                 {"batch": "B1", "summary": {"n": 12, "maxcss_row_equal": 12},
                  "all_equal": True})
    assert PR.gunc_check_summary(rd, loaded) == {"n": 12, "maxcss_row_equal": 12,
                                                 "all_equal": True, "batch_mags": 2,
                                                 "pooled_mags": 2}
    for x in loaded:
        x["meta"]["gunc_batch"] = "B2"
    assert "not_reported" in PR.gunc_check_summary(rd, loaded)
    loaded[0]["meta"]["gunc_mode"] = loaded[2]["meta"]["gunc_mode"] = None
    assert PR.gunc_mode_counts(loaded) == {"none": 1, "pooled": 1}


def test_panel_gunc_freshness_mode_and_numeric_check(tmp_path):
    """A GUNC output is current for the MAG's FASTA as it is now and, when a mode is asked
    for, only if made in that mode; the pooled-vs-direct check compares maxCSS values as
    numbers (a multi-genome GUNC call writes CSS 0 as 0.0)."""
    from mag_pipeline.validation.planted import panel_run as PR
    rd = str(tmp_path / "run")
    view = tmp_path / "run" / "gunc" / "mags" / "m1"
    view.mkdir(parents=True)
    C.write_tsv(str(view / RP.GUNC_TABLE), [{"genome": "m1", "pass.GUNC": "True"}],
                ["genome", "pass.GUNC"])
    C.write_json(str(view / "gunc.json"), {"fasta_sha256": "a" * 64, "mode": "pooled"})
    assert PR.gunc_fresh(rd, "m1", "a" * 64) and PR.gunc_fresh(rd, "m1", "a" * 64, "pooled")
    assert not PR.gunc_fresh(rd, "m1", "a" * 64, "direct")
    assert not PR.gunc_fresh(rd, "m1", "b" * 64)
    assert not PR.gunc_fresh(rd, "m2", "a" * 64)
    d = {"genome": "m1", "clade_separation_score": "0.0", "pass.GUNC": "True"}
    m = dict(d, clade_separation_score="0")
    assert d != m and PR._num_row(d) == PR._num_row(m)
    assert PR._num_row(dict(d, clade_separation_score="0.5")) != PR._num_row(m)
    assert PR._num_row(None) is None


def test_panel_align_group_cache_keeps_only_the_paf(tmp_path, monkeypatch):
    """align_group realigns only when targets, target DNA, query content or minimap2 settings
    change; the query FASTA and the concatenated targets are removed after every call."""
    import gzip
    from mag_pipeline.validation.planted import panel_run as PR
    rd = str(tmp_path / "run")
    os.makedirs(os.path.join(rd, "aln"))
    t1 = str(tmp_path / "t1.fna")
    C.write_fasta(t1, [("t1|a", "ACGT" * 100)])
    runs = []

    def fake_mm2(target, query, paf, p, threads, key=None):
        runs.append((list(C.read_fasta(query)), threads))
        with gzip.open(paf, "wt") as fh:
            fh.write("")
        C.write_json(f"{paf}.key.json", key)
        return paf
    monkeypatch.setattr(PR.A, "_minimap2", fake_mm2)
    p = {"preset": "asm20", "mm_args": ["-N", "50"]}
    seqs = {"m|s0": "ACGT" * 30, "m|s1": "GGCC" * 30}
    args = (rd, "comp", ("1.1",), ["m|s1", "m|s0"], seqs, {"1.1": t1}, {"1.1": "a" * 64}, p, 4)
    PR.align_group(*args)
    assert len(runs) == 1 and [n for n, _, _ in runs[0][0]] == ["m|s0", "m|s1"]
    assert sorted(os.listdir(os.path.join(rd, "aln"))) == sorted(
        f for f in os.listdir(os.path.join(rd, "aln")) if f.endswith((".paf.gz", ".key.json")))
    PR.align_group(*args)
    assert len(runs) == 1                                   # same inputs: the PAF is reused
    PR.align_group(rd, "comp", ("1.1",), ["m|s0", "m|s1"], dict(seqs, **{"m|s1": "TTAA" * 30}),
                   {"1.1": t1}, {"1.1": "a" * 64}, p, 4)
    assert len(runs) == 2                                   # other query content
    PR.align_group(*args[:6], {"1.1": "b" * 64}, p, 4)
    assert len(runs) == 3                                   # other target DNA
    PR.align_group(*args[:7], dict(p, mm_args=["-N", "10"]), 4)
    assert len(runs) == 4                                   # other minimap2 arguments
    PR.align_group(rd, "own", ("1.1",), ["m|s0"], seqs, {"1.1": t1}, {"1.1": "a" * 64}, p, 16)
    assert runs[-1][1] == 8                                 # own references: <= 8 threads
    assert not [f for f in os.listdir(os.path.join(rd, "aln"))
                if f.endswith((".query.fa", ".targets.fna"))]


def test_panel_write_guards_refuse_the_cache(tmp_path, monkeypatch):
    from mag_pipeline.validation.planted import panel_run as PR
    monkeypatch.setattr(P.shutil, "rmtree", lambda *a, **k: pytest.fail("rmtree reached"))
    for path in (os.path.join(C.CACHE_ROOT, "ref_contigs", "1.1.fna"), C.CACHE_ROOT,
                 os.path.dirname(C.CACHE_ROOT), os.path.join(C.RUNS_ROOT, "x")):
        with pytest.raises(PermissionError):
            PR.checked(path)
    with pytest.raises(PermissionError):
        PR.rmtree(C.CACHE_ROOT)
    with pytest.raises(PermissionError):
        PR.guard(os.path.join(C.CACHE_ROOT, "ref_contigs"))
    assert PR.guard(str(tmp_path / "w")) == str(tmp_path / "w")
    # reference DNA: panel contigs, the arm's store or the cache are read; a missing genome is
    # fetched into the arm's store (never the cache)
    out, _, cdir = _toy_panel(tmp_path)
    pn, rd = PR.Panel(str(out)), PR.run_dir(str(out))
    fetched = []

    def fake_fetch(gid, store):
        fetched.append((gid, store))
        p = os.path.join(store, f"{gid}.fna")
        C.write_fasta(PR.checked(p), [(f"{gid}|A", "ACGT")])
        return p
    monkeypatch.setattr(PR, "_fetch_ref", fake_fetch)
    monkeypatch.setattr(PR.R, "ref_contigs_path", lambda g: str(tmp_path / "nocache" / f"{g}.fna"))
    dna, where, errors = PR.ref_dna(["1.1", "777.1"], pn, rd)
    assert where == {"1.1": "panel_contigs", "777.1": "fetched"} and errors == {}
    assert fetched == [("777.1", os.path.join(rd, "ref_contigs"))]
    dna, where, _ = PR.ref_dna(["777.1"], pn, rd)
    assert where == {"777.1": "work_store"} and len(fetched) == 1
    dna, where, _ = PR.ref_dna(["888.1"], pn, rd, fetch=False)
    assert dna == {"888.1": None} and where == {"888.1": "not_fetched"}


def test_launch_full_panel_stages():
    sh = os.path.join(P.HERE, "run", "launch_full.sh")
    env = {"PATH": os.environ["PATH"], "HOME": os.environ.get("HOME", "/tmp"),
           "PLANTED_DRY_RUN": "1", "PANEL_JOBS": "2", "PANEL_SOURCES": "24",
           "PANEL_GUNC_MODE": "direct", "PANEL_GUNC_BATCH": "100"}
    for stage, mem in (("panel-search", "30G"), ("panel-gunc", "32G"),
                       ("panel-evidence", "32G"), ("panel-score", "16G"), ("beside", "8G")):
        out = subprocess.run(["bash", sh, stage], env=env, capture_output=True, text=True,
                             check=True).stdout
        assert f"MemoryMax={mem}" in out and out.rstrip().endswith(f"panel_gate.sh {stage}")
        assert "--setenv=PANEL_JOBS=2" in out and "--setenv=PANEL_SOURCES=24" in out
        assert "--setenv=PANEL_GUNC_MODE=direct" in out
        assert "--setenv=PANEL_GUNC_BATCH=100" in out
    gate_sh = os.path.join(P.HERE, "run", "panel_gate.sh")
    assert subprocess.run(["bash", gate_sh, "nope"], env=env,
                          capture_output=True).returncode == 2


# ------------------------------------------- canonical hit order on read (D1, 2026-12-04)
def _ghit(acc, ani, afq, afr=10.0, genus="Gx", sp=None):
    """A raw skani hit with its GTDB lineage (species '<genus> <acc>' unless given)."""
    return {"genome_id": acc, "ani": ani, "af_query": afq, "af_ref": afr,
            "identity": round(ani / 100, 4), "align_score": ani, "af_pass": True,
            "lineage_gtdb": _gtdb(_full_lin("Pa", "Fa", genus, sp or f"{genus} {acc}"))}


def _rawrec(hits):
    """A mag_skani_hits record with the hits in the given (stored) order and its best hit
    taken from that order."""
    b = hits[0]
    return {"top20": [dict(h, rank=i) for i, h in enumerate(hits, 1)],
            "best_ref": b["genome_id"], "best_ani": b["ani"], "best_align_score": b["ani"],
            "best_af_query": b["af_query"], "best_af_ref": b["af_ref"], "af_pass": True,
            "best_identity": round(b["ani"] / 100, 4)}


def _id_translate(raw, *a, **k):
    """refs.translate_hits stand-in: the records as they are, hits in their order."""
    return ({m: dict(r, top20=[dict(h) for h in r.get("top20") or []]) for m, r in raw.items()},
            {"n": len(raw)})


def _first_hit_select(mapped, knobs):
    """synth.select stand-in: the first hit of the record's order is the anchor."""
    return {m: {"tier": "species" if r.get("top20") else "below",
                "n_selected": 1 if r.get("top20") else 0,
                "selected": [{"genome_id": r["top20"][0]["genome_id"]}] if r.get("top20")
                else []} for m, r in mapped.items()}


def _canon_fakes(monkeypatch):
    monkeypatch.setattr(RP.R, "translate_hits", _id_translate)
    monkeypatch.setattr(RP.S, "select", _first_hit_select)


def _tree_state(root):
    return {os.path.relpath(os.path.join(d, f), root): C.sha256_file(os.path.join(d, f))
            for d, _, fs in os.walk(root) for f in fs}


def _stored_step1_run(tmp_path, raw, *, run=None, query_lines=None, log="skani search\n"):
    """A run dir as production step 1 leaves it (iter0: bins, step1.json, hits_mapped and
    selection derived from the stored hit order, skani/ with the raw hits, the query list and
    the log) for the bins of `raw`, and their DAS Tool source dir. -> (bins_src, run)."""
    src = tmp_path / "bins_src"
    src.mkdir(exist_ok=True)
    run = str(run or tmp_path / "run")
    it = os.path.join(run, "iter0")
    os.makedirs(os.path.join(it, "bins"))
    os.makedirs(os.path.join(it, "skani"))
    for m in sorted(raw):
        (src / f"{m.split(C.MAG_SEP, 1)[1]}.fa").write_text(">c1\nACGT\n")
        with open(os.path.join(it, "bins", f"{m}.fa"), "w") as fh:
            fh.write(">c1\nACGT\n")
    mapped, _ = _id_translate(raw)
    C.write_json(os.path.join(it, "hits_mapped.json"), mapped)
    C.write_json(os.path.join(it, "selection.json"), _first_hit_select(mapped, None))
    C.write_json(os.path.join(it, "step1.json"), {"iteration": 0})
    sk = os.path.join(it, "skani")
    C.write_json(os.path.join(sk, RP.RAW_HITS_NAME), raw)
    names = query_lines if query_lines is not None else [
        os.path.join(it, "bins", f"{m}.fa") for m in sorted(raw)]
    with open(os.path.join(sk, f"query_mags.{C.GTDB_DB_NAME}.txt"), "w") as fh:
        fh.write("".join(f"{n}\n" for n in names))
    with open(os.path.join(sk, f"skani_search.{C.GTDB_DB_NAME}.log"), "w") as fh:
        fh.write(log)
    return str(src), run


def test_sample_step1_reads_the_stored_raw_records_in_canonical_order(tmp_path, monkeypatch):
    """The per-sample step 1 re-applies translate + select to the stored raw skani records in
    synth.canonical_record's order (what production's skani_search returns for the same skani
    output), whatever order the stored file holds; the stored files keep their order; a
    pointer derived from the stored order is refused by every stage that reads it."""
    _canon_fakes(monkeypatch)
    b1, b2 = f"{S}__b1", f"{S}__b2"
    raw = {b1: _rawrec([_ghit("GCA_B", 99.0, 50.0, genus="Ga"),
                        _ghit("GCA_A", 99.0, 60.0, genus="Ga")]),       # an exact-ANI tie
           b2: _rawrec([_ghit("GCA_C", 98.0, 70.0, genus="Gc")])}
    src, run = _stored_step1_run(tmp_path, raw)
    monkeypatch.setattr(RP.RU, "salterns_inputs", lambda s: {"bins_src": src})
    before = _tree_state(run)
    work = str(tmp_path / "work")
    ptr = RP.sample_step1(work, S, from_run=run)
    assert ptr["raw_hit_order"] == RP.RAW_HIT_ORDER == "(-ani, -af_query, -af_ref, genome_id)"
    assert ptr["raw_not_canonical_as_stored"] == [b1]
    hm, sel = C.read_json(ptr["hits_mapped"]), C.read_json(ptr["selection"])
    assert [h["genome_id"] for h in hm[b1]["top20"]] == ["GCA_A", "GCA_B"]
    assert [h["rank"] for h in hm[b1]["top20"]] == [1, 2] and hm[b1]["best_ref"] == "GCA_A"
    assert sel[b1]["selected"] == [{"genome_id": "GCA_A"}]
    assert sel[b2]["selected"] == [{"genome_id": "GCA_C"}]
    assert ptr["recomputed_differs"] == {"selection": [b1], "hits_mapped": [b1]}
    # the stored records keep their order: the snapshot copy holds them as stored and the
    # run dir is unchanged; every read applies the canonical order (idempotent)
    assert C.read_json(ptr["raw_hits"]) == raw and _tree_state(run) == before
    assert RP.sample_raw_hits(ptr)[b1]["top20"][0]["genome_id"] == "GCA_A"
    canon = RP.canonical_records(raw)
    assert RP.canonical_records(canon) == canon and canon != raw
    assert RP.load_sample_step1(work, S)["selection"] == sel
    # a pointer written before the canonical order (no raw_hit_order) is refused
    pj = P.sdir(work, S, "sample_step1.json")
    C.write_json(pj, {k: v for k, v in C.read_json(pj).items() if k != "raw_hit_order"})
    C.write_json(P.sdir(work, S, "chimeras.json"), {"sample": S, "chimeras": {}, "skipped": {}})
    for call in (lambda: RP.load_sample_step1(work, S), lambda: RP.evidence_sample(work, S),
                 lambda: RP.fidelity(work, S, []), lambda: RP.needed_refs(work, [S])):
        with pytest.raises(RuntimeError, match="stored hit order.*sample-step1 --sample S"):
            call()


def test_chimera_step1_is_rederived_from_the_canonical_raw_record(tmp_path, monkeypatch):
    """A chimera's step-1 record is read as production step 1 makes it from the same skani
    output: its raw record in the canonical order, the mapped hits and the selection
    re-derived from it (the stored ones are never used), so the anchor and build_panel's
    pick among equal-identity hit-list competitors of one genus follow the canonical order.
    The stored record is not changed."""
    _canon_fakes(monkeypatch)
    work = str(tmp_path)
    man = _mini_manifest(work, 1, dose=0.1)
    cid, e = next(iter(man["chimeras"].items()))
    raw = _rawrec([_ghit("GCA_B", 99.0, 50.0, genus="Ga"), _ghit("GCA_A", 99.0, 60.0, genus="Ga"),
                   _ghit("GCA_C2", 90.0, 30.0, genus="Gc"), _ghit("GCA_C1", 90.0, 40.0, genus="Gc")])
    mapped, _ = _id_translate({cid: raw})
    stored_sel = _first_hit_select(mapped, None)[cid]
    assert stored_sel["selected"] == [{"genome_id": "GCA_B"}]        # the stored order's anchor
    path = C.write_json(RP._step1_path(work, S, cid),
                        {"chimera": cid, "fasta_sha256": e["sha256"], "raw": raw,
                         "mapped": mapped[cid], "selection": stored_sel,
                         "search": {"chunk": 0}})
    sha = C.sha256_file(path)
    cs = RP.load_chimera_step1(work, S, cid)
    assert cs["selection"]["selected"] == [{"genome_id": "GCA_A"}]
    assert [h["genome_id"] for h in cs["mapped"]["top20"]] == ["GCA_A", "GCA_B", "GCA_C1",
                                                                "GCA_C2"]
    assert cs["raw"]["best_ref"] == "GCA_A" and cs["raw_hit_order"] == RP.RAW_HIT_ORDER
    assert (cs["fasta_sha256"], cs["search"]) == (e["sha256"], {"chunk": 0})
    assert RP.chimera_raw(work, S, cid) == cs["raw"]
    s1 = {"selection": {f"{S}__m0": {"selected": [{"genome_id": "GCA_M"}]},
                        f"{S}__d": {"selected": [{"genome_id": "GCA_D"}]},
                        f"{S}__o": {"selected": [{"genome_id": "GCA_O"}]}},
          "hits_mapped": {f"{S}__m0": _rawrec([_ghit("GCA_M", 99.0, 80.0, genus="Gm")]),
                          f"{S}__d": _rawrec([_ghit("GCA_D", 99.0, 80.0, genus="Gd")]),
                          f"{S}__o": _rawrec([_ghit("GCA_O", 99.0, 80.0, genus="Go")])}}
    p = dict(A.DEFAULT_PARAMS)
    pl = RP.plan_chimeras(work, S, man, s1, p, scope="chimera")[cid]
    assert pl["own"][cid] == ["GCA_A"] and pl["chimera_anchor"]["anchor_gid"] == "GCA_A"
    assert sorted(pl["panel"]) == ["GCA_A", "GCA_B", "GCA_C1", "GCA_O"]   # stored: C2, not C1
    assert {g: v["roles"].get(cid) for g, v in pl["panel"].items()} == {
        "GCA_A": "own", "GCA_B": "hitlist", "GCA_C1": "hitlist", "GCA_O": "other_mag_ref"}
    pl["targets"], pl["ogs"] = tuple(sorted(pl["panel"])), ("GCA_A",)
    key = RP.evidence_key(pl, "chimera", P.audit_code(), str(tmp_path / "none.tsv"), p)
    assert key["raw_hit_order"] == RP.RAW_HIT_ORDER
    assert key["step1"] == P.json_key(cs["selection"])
    assert C.sha256_file(path) == sha


def test_panel_step1_and_self_checks_read_canonical_records(tmp_path, monkeypatch):
    """The panel arm's Step1.raw and self_hit_checks read the stored raw skani records in the
    canonical hit order (the stored files keep theirs): the best hit and the selection of an
    exact-ANI tie are production's."""
    from mag_pipeline.validation.planted import panel_run as PR
    out, _, _ = _toy_panel(tmp_path)
    monkeypatch.setattr(PR.S, "skani_search", _fake_search([]))
    monkeypatch.setattr(PR.Q, "available_gb", lambda: 100.0)
    PR.search(str(out), threads=1)
    pn, rd = PR.Panel(str(out)), PR.run_dir(str(out))
    base = PR.self_hit_checks(pn, rd)
    m0 = next(x for x in pn.scored() if not pn.mags[x].get("dose_target"))
    ties = {m0: [_hit("GCA_SIB", 99.99, 60.0), _hit("GCA_SRC", 99.99, 90.0)],
            PR.genome_query("1.1"): [_hit("GCA_X", 99.99, 80.0), _hit("GCA_SRC", 99.99, 95.0)]}
    shas = {}
    for q, top in ties.items():
        p = PR.step1_path(rd, q)
        C.write_json(p, dict(C.read_json(p), raw={"top20": top, "best_ref": top[0]["genome_id"],
                                                  "best_ani": top[0]["ani"]}))
        shas[q] = C.sha256_file(p)
    _canon_fakes(monkeypatch)
    st = PR.Step1(pn, rd)
    r = st.raw(m0)
    assert [h["genome_id"] for h in r["top20"]] == ["GCA_SRC", "GCA_SIB"]
    assert [h["rank"] for h in r["top20"]] == [1, 2] and r["best_ref"] == "GCA_SRC"
    inc = st.regime(m0, "include", "1.1")
    assert S_own(inc) == ["GCA_SRC"] and inc["raw_key"] == P.json_key(r)
    chk = PR.self_hit_checks(pn, rd)          # stored order: both would miss their own hit
    assert (chk["genomes"], chk["dose0_mags"]) == (base["genomes"], base["dose0_mags"])
    assert {q: C.sha256_file(PR.step1_path(rd, q)) for q in ties} == shas


def test_served_skani_serves_records_in_canonical_order(tmp_path):
    """fidelity's mini runs get the stored records as production's skani_search returns them
    (canonical order), the hits JSON written as the real search writes it."""
    b1 = f"{S}__b1"
    records = {b1: _rawrec([_ghit("GCA_B", 99.0, 50.0), _ghit("GCA_A", 99.0, 60.0)])}
    stored = json.loads(json.dumps(records))
    real = RP.S.skani_search
    with RP.served_skani(records):
        assert RP.S.skani_search is not real
        recs, hj = RP.S.skani_search(str(tmp_path / "bins"), str(tmp_path / "sk"), mags=[b1])
    assert RP.S.skani_search is real
    for got in (recs, C.read_json(hj)):
        assert [h["genome_id"] for h in got[b1]["top20"]] == ["GCA_A", "GCA_B"]
        assert got[b1]["best_ref"] == "GCA_A"
    served = C.read_json(str(tmp_path / "sk" / "served_records.json"))
    assert served["hit_order"] == RP.RAW_HIT_ORDER and served["mags"] == [b1]
    assert records == stored                              # the stored records are not changed


# ------------------------------------------------------ stored step-1 search guards (A3)
def test_from_run_refusal_names_the_computed_rerun(tmp_path, monkeypatch):
    """--from-run reads another run dir (the pilot's, under runs/): its refusal says to rerun
    without --from-run (step 1 of the sample's own run dir work/<S>/sample_run) and never to
    move that dir."""
    raw = {f"{S}__b1": _rawrec([_ghit("GCA_A", 99.0, 60.0)])}
    src, run = _stored_step1_run(tmp_path, raw, log=f"x\n{RP.FULL_INDEX_MARK}\n")
    monkeypatch.setattr(RP.RU, "salterns_inputs", lambda s: {"bins_src": src})
    work = str(tmp_path / "work")
    with pytest.raises(RuntimeError) as exc:
        RP.sample_step1(work, S, from_run=run)
    msg = str(exc.value)
    assert "full-index mode" in msg and "without --from-run" in msg
    assert P.sdir(work, S, "sample_run") in msg and "sample-step1 --sample S" in msg
    assert "Move" not in msg and "aside" not in msg
    assert not os.path.exists(P.sdir(work, S))


def test_oversized_search_calls_are_refused(tmp_path, monkeypatch):
    """A stored step-1 search with a call of more than 50 queries is refused even when no log
    holds skani's full-index mark: counted per call from skani_calls.json (its top-level
    n_queries is the total), each call dir's query list or run_stats, else the hits JSON of a
    dir that was one call."""
    db, lim = C.GTDB_DB_NAME, RP.MAX_SEARCH_QUERIES
    sk = tmp_path / "skani"
    assert RP.oversized_search_calls(str(sk)) == []                   # no search dir
    sk.mkdir()
    calls = sk / "skani_calls.json"
    C.write_json(str(calls), {"n_queries": lim + 1, "calls": [
        {"dir": "c000", "n_queries": lim}, {"dir": "c001", "n_queries": 1}]})
    assert RP.oversized_search_calls(str(sk)) == []
    C.write_json(str(calls), {"n_queries": lim + 1, "calls": [
        {"dir": "c000", "mags": [f"m{i}" for i in range(lim + 1)]}]})
    assert RP.oversized_search_calls(str(sk)) == [(f"{calls}: call c000", lim + 1)]
    os.remove(calls)
    (sk / "c000").mkdir()
    q = sk / "c000" / f"query_mags.{db}.txt"
    q.write_text("".join(f"/b/m{i}.fa\n" for i in range(lim)) + "\n\n")
    assert RP.oversized_search_calls(str(sk)) == []
    q.write_text("".join(f"/b/m{i}.fa\n" for i in range(lim + 1)))
    assert RP.oversized_search_calls(str(sk)) == [(str(q), lim + 1)]
    os.remove(q)
    stats = sk / "c000" / f"run_stats.{db}.json"
    C.write_json(str(stats), {"n_mags": lim + 2})
    assert RP.oversized_search_calls(str(sk)) == [(str(stats), lim + 2)]
    os.remove(stats)
    hits = sk / RP.RAW_HITS_NAME
    C.write_json(str(hits), {f"m{i}": {} for i in range(lim + 1)})
    assert RP.oversized_search_calls(str(sk)) == []          # call dirs: not one call
    os.rmdir(sk / "c000")
    assert RP.oversized_search_calls(str(sk)) == [(str(hits), lim + 1)]
    assert RP.stored_search_problems(str(sk)) == [
        f"searched {lim + 1} queries in one call ({hits})"]
    # sample_step1 refuses such a stored search (a clean log) before writing anything
    work = str(tmp_path / "work")
    raw = {f"{S}__b1": _rawrec([_ghit("GCA_A", 99.0, 60.0)])}
    src, _ = _stored_step1_run(tmp_path, raw, run=P.sdir(work, S, "sample_run"),
                               query_lines=[f"/b/m{i}.fa" for i in range(lim + 1)])
    monkeypatch.setattr(RP.RU, "salterns_inputs", lambda s: {"bins_src": src})
    with pytest.raises(RuntimeError, match=f"searched {lim + 1} queries in one call.*"
                                           f"Move .*sample_run aside"):
        RP.sample_step1(work, S)
    assert not os.path.exists(P.sdir(work, S, "sample_step1.json"))
    assert not os.path.exists(P.sdir(work, S, "sample_step1"))


# ----------------------------------------------------------------- prefetch-refs (D4)
def _prefetch_layout(work):
    """Sample S: chimera cid (recipient S__m0, donor S__d) with a current step-1 record whose
    hits are its anchor GCA_R and a competitor GCA_K, a second chimera without a step-1 record,
    and the other bin S__o selecting GCA_O with the competitor GCA_OC in its hits.
    -> (cid, the second chimera)."""
    man = _mini_manifest(work, 2, dose=0.1)
    cid = next(c for c, e in man["chimeras"].items() if e["recipient"] == f"{S}__m0")
    cid2 = next(c for c in man["chimeras"] if c != cid)
    sel = {f"{S}__m0": {"selected": [{"genome_id": "GCA_R"}]},
           f"{S}__d": {"selected": [{"genome_id": "GCA_D"}]},
           f"{S}__o": {"selected": [{"genome_id": "GCA_O"}]}}
    hm = {f"{S}__m0": _rawrec([_ghit("GCA_R", 99.0, 80.0, genus="Gr")]),
          f"{S}__d": _rawrec([_ghit("GCA_D", 99.0, 80.0, genus="Gd")]),
          f"{S}__o": _rawrec([_ghit("GCA_O", 99.0, 80.0, genus="Go"),
                              _ghit("GCA_OC", 90.0, 40.0, genus="Gq")])}
    d = P.sdir(work, S, "s1")
    C.write_json(P.sdir(work, S, "sample_step1.json"),
                 {"selection": C.write_json(os.path.join(d, "selection.json"), sel),
                  "hits_mapped": C.write_json(os.path.join(d, "hits_mapped.json"), hm),
                  "raw_hits": C.write_json(os.path.join(d, "raw.json"), hm),
                  "raw_hit_order": RP.RAW_HIT_ORDER})
    e = man["chimeras"][cid]
    C.write_json(RP._step1_path(work, S, cid),
                 {"chimera": cid, "fasta_sha256": e["sha256"],
                  "raw": _rawrec([_ghit("GCA_R", 99.0, 80.0, genus="Gr"),
                                  _ghit("GCA_K", 90.0, 30.0, genus="Gk")])})
    return cid, cid2


def test_prefetch_refs_fetches_what_the_later_stages_read(tmp_path, monkeypatch):
    """prefetch-refs computes the reference genomes the later stages read from the current
    step-1 records (every bin's own references and hit-list competitors, each chimera's panel
    in both scopes), fetches the ones without DNA in the store with retries and a backoff,
    reports them, and exits 2 while any is still missing. An empty .fna is no DNA, also when
    the fetch returns its path (refs.ensure_ref_contig's cache hit)."""
    _canon_fakes(monkeypatch)
    work = str(tmp_path / "work")
    cid, cid2 = _prefetch_layout(work)
    store = tmp_path / "store"
    store.mkdir()
    for g in ("GCA_R", "GCA_D"):
        (store / f"{g}.fna").write_text(f">{g}|c1\nACGT\n")
    (store / "GCA_K.fna").write_text("")                     # an empty file is no DNA
    monkeypatch.setattr(RP.R, "ref_contigs_path", lambda g: str(store / f"{g}.fna"))
    ok_after, tries, calls, sleeps = {"GCA_O": 1, "GCA_K": 2}, {}, [], []

    def fake_ensure(gids, *, workers=4):
        calls.append((sorted(gids), workers))
        got = {}
        for g in gids:
            tries[g] = tries.get(g, 0) + 1
            ok = tries[g] >= ok_after.get(g, 99)
            if ok:
                (store / f"{g}.fna").write_text(f">{g}|c1\nACGT\n")
            got[g] = str(store / f"{g}.fna") if ok else None
        return got
    monkeypatch.setattr(RP.R, "ensure_ref_contigs", fake_ensure)
    monkeypatch.setattr(RP.time, "sleep", sleeps.append)
    need, info = RP.needed_refs(work, [S, "T"])
    assert need == {"GCA_D": ["bin_own"], "GCA_K": ["competitor_chimera", "competitor_sample"],
                    "GCA_O": ["bin_own", "competitor_chimera", "competitor_sample"],
                    "GCA_OC": ["competitor_bins", "competitor_sample"],
                    "GCA_R": ["bin_own", "own"]}
    assert info == {S: {"manifest": True, "chimeras": 2, "chimeras_without_step1": [cid2],
                        "panel_genomes_bins": 4, "panel_genomes_chimera": 3,
                        "panel_genomes_sample": 4},
                    "T": {"manifest": False}}
    # before the chimeras are searched: the bins' own references and competitors only
    rec = RP._step1_path(work, S, cid)
    os.rename(rec, rec + ".off")
    need0, info0 = RP.needed_refs(work, [S])
    assert need0 == {"GCA_D": ["bin_own"], "GCA_O": ["bin_own"],
                     "GCA_OC": ["competitor_bins"], "GCA_R": ["bin_own"]}
    assert info0[S]["chimeras_without_step1"] == sorted([cid, cid2])
    os.rename(rec + ".off", rec)
    # retries 0: a report only
    rep = RP.prefetch_refs(work, [S], retries=0, out=str(tmp_path / "r0.json"))
    assert calls == [] and rep == C.read_json(str(tmp_path / "r0.json"))
    assert rep["counts"] == {"needed": 5, "present": 2, "fetched": 0, "failed": 3,
                             "chimeras_without_step1": 1, "samples_without_manifest": 0}
    assert rep["failed"] == ["GCA_K", "GCA_O", "GCA_OC"] and rep["failed_own"] == ["GCA_O"]
    # retried: GCA_O comes on the first attempt, GCA_K on the second, GCA_OC never
    rep = RP.prefetch_refs(work, [S], out=str(tmp_path / "r3.json"))
    assert (rep["present"], rep["fetched"], rep["failed"]) == (
        ["GCA_D", "GCA_R"], ["GCA_K", "GCA_O"], ["GCA_OC"])
    assert rep["failed_own"] == [] and rep["roles"]["GCA_OC"] == ["competitor_bins",
                                                                  "competitor_sample"]
    assert [(a["attempt"], a["tried"], a["fetched"]) for a in rep["attempts"]] == [
        (1, 3, 1), (2, 2, 1), (3, 1, 0)]
    assert [c for c, _ in calls] == [["GCA_K", "GCA_O", "GCA_OC"], ["GCA_K", "GCA_OC"],
                                     ["GCA_OC"]]
    assert sleeps == [RP.PREFETCH_BACKOFF_S, 2 * RP.PREFETCH_BACKOFF_S] == [20, 40]
    # the CLI: exit 2 after writing the report while a genome is missing, 0 once it is there
    out = str(tmp_path / "rep.json")
    calls.clear()
    with pytest.raises(SystemExit) as exc:
        RP.main(["--work", work, "prefetch-refs", "--samples", S, "--out", out,
                 "--retries", "2", "--workers", "2"])
    assert exc.value.code == 2 and calls == [(["GCA_OC"], 2)] * 2
    assert C.read_json(out)["failed"] == ["GCA_OC"]
    ok_after["GCA_OC"] = 1
    RP.main(["--work", work, "prefetch-refs", "--samples", S])
    rep = C.read_json(os.path.join(work, RP.PREFETCH_REPORT))
    assert rep["failed"] == [] and rep["fetched"] == ["GCA_OC"]
    assert rep["counts"] == {"needed": 5, "present": 4, "fetched": 1, "failed": 0,
                             "chimeras_without_step1": 1, "samples_without_manifest": 0}
    # an empty <gid>.fna in the store (however it got there) is a cache hit for refs:
    # ensure_ref_contig returns an existing file's path whatever its size, so only the DNA
    # check after each attempt keeps it out of `fetched`: it stays failed (here an own
    # reference) through every attempt, and the CLI exits 2 after writing the report
    (store / "GCA_O.fna").write_text("")
    calls.clear()
    sleeps.clear()

    def cache_hit(gids, *, workers=4):          # refs.ensure_ref_contig on an existing file
        calls.append((sorted(gids), workers))
        return {g: str(store / f"{g}.fna") if (store / f"{g}.fna").exists() else None
                for g in gids}
    monkeypatch.setattr(RP.R, "ensure_ref_contigs", cache_hit)
    out = str(tmp_path / "empty_fna.json")
    with pytest.raises(SystemExit) as exc:
        RP.main(["--work", work, "prefetch-refs", "--samples", S, "--out", out])
    rep = C.read_json(out)
    assert exc.value.code == 2 and calls == [(["GCA_O"], 4)] * 3 and sleeps == [20, 40]
    assert (rep["present"], rep["fetched"], rep["failed"], rep["failed_own"]) == (
        ["GCA_D", "GCA_K", "GCA_OC", "GCA_R"], [], ["GCA_O"], ["GCA_O"])
    assert [(a["attempt"], a["tried"], a["fetched"]) for a in rep["attempts"]] == [
        (1, 1, 0), (2, 1, 0), (3, 1, 0)]
    assert (rep["counts"]["present"], rep["counts"]["fetched"], rep["counts"]["failed"]) == (
        4, 0, 1)


def test_stored_search_guard_passes_production_chunked_layout(tmp_path, monkeypatch):
    """synth.skani_search's own layout (mag_skani_hits stubbed: it writes the query list,
    run_stats, its log and the hits into each call dir, as cmd_search does) passes the stored-
    search guard when > 50 MAGs run in calls of <= 50 (c<NNN>/ dirs; skani_calls.json holds the
    total at its top), while one call of 51 (the layout before 2026-12-04) is refused."""
    def fake_run(cmd, *, log_path=None, **kw):
        arg = lambda k: cmd[cmd.index(k) + 1]                      # noqa: E731
        out, tag, qdir = arg("--outdir"), arg("--db-name"), arg("--mags")
        mags = sorted(os.path.join(qdir, f) for f in os.listdir(qdir))
        with open(os.path.join(out, f"query_mags.{tag}.txt"), "w") as fh:
            fh.write("\n".join(mags) + "\n")
        with open(os.path.join(out, f"skani_search.{tag}.log"), "w") as fh:
            fh.write("skani search\n")
        C.write_json(os.path.join(out, f"run_stats.{tag}.json"), {"n_mags": len(mags)})
        C.write_json(os.path.join(out, f"mag_top{arg('--topk')}_skani_hits.{tag}.json"),
                     {C.fasta_stem(m): {"top20": []} for m in mags})
        with open(log_path, "a") as fh:
            fh.write("ok\n")
    monkeypatch.setattr(RP.S.C, "run", fake_run)
    lim = RP.MAX_SEARCH_QUERIES
    bins = tmp_path / "bins"
    bins.mkdir()
    for i in range(lim + 1):
        (bins / f"{S}__m{i:02d}.fa").write_text(">c1\nACGT\n")
    sk = tmp_path / "chunked"
    raw, _ = RP.S.skani_search(str(bins), str(sk), threads=1)
    assert len(raw) == lim + 1
    assert sorted(os.listdir(sk)) == ["c000", "c001", RP.RAW_HITS_NAME, "skani_calls.json"]
    assert C.read_json(str(sk / "skani_calls.json"))["n_queries"] == lim + 1
    assert RP.stored_search_problems(str(sk)) == []
    one = tmp_path / "one"
    RP.S._skani_call(sorted(C.list_fastas(str(bins))), str(one), topk=RP.TOPK, threads=1,
                     db="db", db_name=C.GTDB_DB_NAME)
    assert RP.stored_search_problems(str(one)) == [
        f"searched {lim + 1} queries in one call ({one / f'query_mags.{C.GTDB_DB_NAME}.txt'})"]


# ------------------------------------------------ panel arm: score refuses lost DNA (A5)
def test_panel_score_refuses_evidence_gathered_without_panel_dna(tmp_path, monkeypatch):
    """A competitor whose DNA is missing is dropped from the unit's panel (panel_missing_dna);
    `score` (load_units) refuses such evidence, naming the units and genomes, so a failed
    fetch never changes a score silently; once the DNA is there `evidence` redoes the unit (its
    key holds the targets) and it loads."""
    from mag_pipeline.validation.planted import panel_run as PR
    out, _, cdir = _toy_panel(tmp_path)
    pn, rd = PR.Panel(str(out)), PR.run_dir(str(out))
    m = next(x for x in pn.scored() if "same_genus_d10" in x)
    real_units = PR.units
    dna = {"1.1": str(cdir / "1.1.fna")}
    stub = _StubStep1()
    monkeypatch.setattr(PR, "Step1", lambda pn_, rd_: stub)
    monkeypatch.setattr(PR, "units", lambda pn_, regimes=PR.REGIMES: [
        u for u in real_units(pn_, ("include.donor_absent",)) if u["mag"] == m])
    monkeypatch.setattr(PR, "ref_dna", lambda gids, pn_, rd_, fetch=True: (
        {g: dna.get(g) for g in gids},
        {g: "panel_contigs" if g in dna else "failed" for g in gids}, {}))
    monkeypatch.setattr(PR, "align_group", lambda *a, **k: {})
    view = out / "run" / "gunc" / "mags" / m
    view.mkdir(parents=True)
    C.write_tsv(str(view / RP.GUNC_TABLE), [{"genome": m, "pass.GUNC": "True"}],
                ["genome", "pass.GUNC"])
    C.write_json(str(view / "gunc.json"), {"fasta_sha256": pn.mags[m]["sha256"],
                                           "mode": "pooled"})
    assert PR.evidence(str(out))["written"] == 1
    js = os.path.join(PR.evidence_dir(rd, "include.donor_absent"), f"{m}.json")
    assert C.read_json(js)["panel_missing_dna"] == ["9.1"]
    with pytest.raises(ValueError, match=r"1 panel-arm evidence units .*no reference DNA.*"
                                         r"Genomes: 9\.1\. Units: include\.donor_absent/"):
        PR.load_units(pn, rd, ("include.donor_absent",))
    dna["9.1"] = str(cdir / "3.1.fna")
    assert PR.evidence(str(out))["written"] == 1
    assert C.read_json(js)["panel_missing_dna"] == []
    loaded, missing = PR.load_units(pn, rd, ("include.donor_absent",))
    assert len(loaded) == 1 and missing == []
