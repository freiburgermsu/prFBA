"""gene_seqs: attach() fills features from a store by PATRIC id; patch() wraps build_genome."""
import gzip
import json
import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
from mag_pipeline import gene_seqs as G  # noqa: E402


def _store(tmp_path, gid="1.1"):
    st = tmp_path / "store"
    st.mkdir()
    with gzip.open(st / f"{gid}.json.gz", "wt") as fh:
        json.dump({"gid": gid, "seqs": {"fig|1.1.peg.1": ["ATGAAA", "MK"], "fig|1.1.peg.2": ["ATGCCC", ""]}}, fh)
    G._CACHE.clear()
    return str(st)


def _genome():
    return {"id": "1.1", "features": [
        {"id": "a", "aliases": [["PATRIC_id", "fig|1.1.peg.1"]], "dna_sequence": "", "protein_translation": ""},
        {"id": "b", "aliases": [["PATRIC_id", "fig|1.1.peg.2"]], "dna_sequence": "", "protein_translation": ""},
        {"id": "c", "aliases": [["PATRIC_id", "fig|1.1.peg.9"]], "dna_sequence": "", "protein_translation": ""}]}


def test_attach_fills_by_patric_id(tmp_path):
    g = _genome()
    n = G.attach(g, _store(tmp_path))
    assert n == {"features": 3, "dna": 2, "protein": 1, "in_store": True}
    f = {x["id"]: x for x in g["features"]}
    assert f["a"]["dna_sequence"] == "ATGAAA" and f["a"]["dna_sequence_length"] == 6
    assert f["a"]["protein_translation"] == "MK" and f["a"]["protein_translation_length"] == 2
    assert f["b"]["protein_translation"] == ""           # no stored protein: left empty
    assert f["c"]["dna_sequence"] == ""                   # not in the store: left empty


def test_attach_missing_genome_changes_nothing(tmp_path):
    g = _genome()
    n = G.attach(g, _store(tmp_path), gid="2.2")
    assert n["in_store"] is False and n["dna"] == 0
    assert all(f["dna_sequence"] == "" for f in g["features"])


def test_patch_wraps_and_restores(tmp_path, monkeypatch):
    import types
    fake = types.ModuleType("build_synthetic_genomes")
    fake.build_genome = lambda gid, cache_dir, builder: _genome()
    monkeypatch.setitem(sys.modules, "build_synthetic_genomes", fake)
    orig = fake.build_genome
    rec = {}
    with G.patch(_store(tmp_path), rec):
        g = fake.build_genome("1.1", None, "fast")
    assert fake.build_genome is orig
    assert rec["1.1"]["dna"] == 2 and g["features"][0]["dna_sequence"] == "ATGAAA"
