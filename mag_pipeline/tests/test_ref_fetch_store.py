"""The second reference DNA store (common.REF_CONTIGS_FETCH, refs.ref_contigs_path / ensure_ref_contig): read after
the shared cache/ref_contigs, written instead of it, never a REFDB source (refine-first merge, Andrew 2026-12-28)."""
import json
import os

import pytest

from mag_pipeline import common as C
from mag_pipeline import refdb as RD
from mag_pipeline import refs as R

import prefetch_gene_families as PF


@pytest.fixture
def stores(monkeypatch, tmp_path):
    shared, fetch = tmp_path / "ref_contigs", tmp_path / "ref_contigs_fetch"
    shared.mkdir()
    monkeypatch.setattr(C, "REF_CONTIGS", str(shared))
    monkeypatch.setattr(C, "REF_CONTIGS_FETCH", str(fetch))
    calls = []

    def rows(gid):
        calls.append(gid)
        return [{"accession": "ACC1", "sequence_id": "s1", "sequence": "acgtacgt"},
                {"accession": "ACC2", "sequence_id": "s2", "sequence": "ggcc"}]
    monkeypatch.setattr(PF, "fetch_genome_sequence_rows", rows)
    return shared, fetch, calls


def _put(d, gid, seq="ACGT"):
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, f"{gid}.fna"), "w") as fh:
        fh.write(f">{gid}|A\n{seq}\n")
    with open(os.path.join(d, f"{gid}.json"), "w") as fh:
        json.dump({"genome_id": gid, "n_contigs": 1, "bp": len(seq)}, fh)


def test_shared_copy_wins(stores):
    shared, fetch, calls = stores
    _put(shared, "1.1")
    _put(fetch, "1.1", "AAAAAA")
    assert R.ensure_ref_contig("1.1") == str(shared / "1.1.fna")
    assert R.ref_contigs_side("1.1") == str(shared / "1.1.json")
    assert calls == []


def test_fetch_store_copy_is_read(stores):
    shared, fetch, calls = stores
    _put(fetch, "2.2")
    assert R.ref_contigs_path("2.2") == str(fetch / "2.2.fna")
    assert R.ensure_ref_contig("2.2") == str(fetch / "2.2.fna")
    assert C.read_json(R.ref_contigs_side("2.2"))["bp"] == 4
    assert calls == []


def test_missing_genome_is_fetched_into_the_fetch_store_only(stores):
    shared, fetch, calls = stores
    p = R.ensure_ref_contig("3.3")
    assert p == str(fetch / "3.3.fna") and calls == ["3.3"]
    assert sorted(os.listdir(shared)) == []
    side = C.read_json(str(fetch / "3.3.json"))
    assert side["n_contigs"] == 2 and side["bp"] == 12 and side["genome_id"] == "3.3"
    assert C.fasta_lengths(p) == {f"3.3{C.SEP}ACC1": 8, f"3.3{C.SEP}ACC2": 4}
    assert R.ensure_ref_contigs(["3.3"]) == {"3.3": p} and calls == ["3.3"]     # second call reads it


def test_without_a_fetch_store_the_shared_cache_is_written(stores, monkeypatch):
    shared, fetch, calls = stores
    monkeypatch.setattr(C, "REF_CONTIGS_FETCH", "")
    assert R.fetch_dir() == str(shared)
    p = R.ensure_ref_contig("4.4")
    assert p == str(shared / "4.4.fna") and os.path.isfile(shared / "4.4.json")
    assert not os.path.exists(fetch)


def test_fetch_store_is_no_refdb_source(stores):
    shared, fetch, calls = stores
    dirs = {os.path.realpath(d) for _, d in RD.SOURCES}
    assert os.path.realpath(str(fetch)) not in dirs
    assert os.path.realpath(C.REF_CONTIGS) != os.path.realpath(C.REF_CONTIGS_FETCH)
