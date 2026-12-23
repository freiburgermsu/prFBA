"""Contract tests for the I/O core of mag_pipeline.

  common.py  naming, FASTA/TSV/JSON I/O, atomic writes, the forbidden-root guard
  runs.py    bin staging, membership tables, carry-forward, pruning, run initialisation
  refs.py    GTDB -> BV-BRC hit translation, shared GTDB rank, the accession-map loader and the
             reference DNA store

Expectations come from DESIGN.md (sections 2, 3, 10 and 11) and the module docstrings, not from
what the code happens to do. A test marked xfail(strict=True, raises=AssertionError) is a
suspected bug: the code disagrees with the contract, as its reason says. Each has a passing
sibling test that pins what the contract does get right.

Isolation: no network (socket connects raise, the BV-BRC fetch is a fake module), no external
tool runs (one `echo`), nothing written outside tmp_path. The live pilot run
(mag_pipeline/runs/R2A_B_H2O) and the rollout are only read, to copy small fixtures into
tmp_path; those tests skip when the pilot is absent. Refusal tests write against a fake
forbidden root that is added to common.FORBIDDEN_WRITE_ROOTS (the real roots stay in force); the
real roots are probed only with check_writable(), which writes nothing.

Run from prFBA/:
    ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_core_io.py
"""
import contextlib
import copy
import gzip
import hashlib
import json
import os
import re
import shutil
import socket
import sys
import types

import numpy as np
import pytest

from mag_pipeline import common as C
from mag_pipeline import refs as R
from mag_pipeline import runs as RU

import mag_skani_hits as MSH  # noqa: E402  (prFBA root is on sys.path via mag_pipeline.common)

SAMPLE = "S1"
PILOT = os.path.join(C.PKG, "runs", "R2A_B_H2O")
PILOT_RAW = os.path.join(PILOT, "iter0", "skani", "mag_top100_skani_hits.gtdb_r226.json")
PILOT_MAPPED = os.path.join(PILOT, "iter0", "hits_mapped.json")
PILOT_BIN = os.path.join(PILOT, "iter0", "bins", "R2A_B_H2O__maxbin2.Bin.005.fa")
PILOT_MEMBERSHIP = os.path.join(PILOT, "iter0", "membership.tsv")
SOURCE_BIN = os.path.join(C.ROLLOUT, "R2A_B_H2O", "dastool", "out", "R2A_B_H2O_DASTool_bins",
                          "maxbin2.Bin.005.fa")


# =============================================================================== fixtures
@pytest.fixture(autouse=True)
def _no_network(monkeypatch):
    def refuse(*_a, **_k):
        raise RuntimeError("network access attempted in a unit test")
    monkeypatch.setattr(socket.socket, "connect", refuse)
    monkeypatch.setattr(socket, "create_connection", refuse)


@pytest.fixture
def forbidden(tmp_path, monkeypatch):
    """A fake forbidden root (with a subdirectory and one precious file), added to the real
    roots so that a refusal test can never reach a real one."""
    root = tmp_path / "forbidden"
    (root / "sub").mkdir(parents=True)
    (root / "precious.txt").write_text("precious\n")
    monkeypatch.setattr(C, "FORBIDDEN_WRITE_ROOTS",
                        C.FORBIDDEN_WRITE_ROOTS + (os.path.realpath(str(root)),))
    return root


@pytest.fixture
def stub_provenance(monkeypatch):
    """init_run records code provenance (git calls); not what these tests are about."""
    monkeypatch.setattr(C, "code_provenance", lambda extra=(): {"git_head": None, "stub": True})


def _tree(path):
    """Every entry under `path` (relative paths), for 'nothing was created' checks."""
    out = set()
    for d, dirs, files in os.walk(path):
        for n in dirs + files:
            out.add(os.path.relpath(os.path.join(d, n), path))
    return out


def _snapshot(path):
    """{relative file path: bytes} of every regular file under `path`."""
    snap = {}
    for d, _, files in os.walk(path):
        for n in files:
            p = os.path.join(d, n)
            with open(p, "rb") as fh:
                snap[os.path.relpath(p, path)] = fh.read()
    return snap


def _write(path, text, gz=False):
    """Write a fixture file without going through the module under test."""
    path = str(path)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with (gzip.open(path, "wt") if gz else open(path, "w")) as fh:
        fh.write(text)
    return path


def _sha256(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def _pilot_copy(tmp_path, *paths):
    """Copy read-only pilot/rollout files into tmp_path (never link into the live run)."""
    missing = [p for p in paths if not os.path.isfile(p)]
    if missing:
        pytest.skip(f"pilot fixture absent: {missing[0]}")
    dst_dir = tmp_path / "pilot_copy"
    dst_dir.mkdir(exist_ok=True)
    out = []
    for p in paths:
        dst = dst_dir / os.path.basename(p)
        shutil.copy(p, dst)
        out.append(str(dst))
    return out


# ============================================================================ common: naming
def test_mag_id_is_sample_double_underscore_bin():
    assert C.mag_id("R2A_B_H2O", "maxbin2.Bin.033") == "R2A_B_H2O__maxbin2.Bin.033"


def test_contig_name_is_mag_pipe_original_id():
    assert (C.contig_name("R2A_B_H2O__maxbin2.Bin.033", "NODE_1_length_5_cov_2.0")
            == "R2A_B_H2O__maxbin2.Bin.033|NODE_1_length_5_cov_2.0")


def test_contig_name_rejects_separator_in_mag_id():
    with pytest.raises(ValueError):
        C.contig_name("S1__bin|1", "c1")


@pytest.mark.parametrize("original", ["NODE_1", "k141_7|extra", "a|b|c", "x|"])
def test_split_contig_name_round_trips_original_ids_with_separators(original):
    mag = "S1__maxbin2.Bin.033"
    assert C.split_contig_name(C.contig_name(mag, original)) == (mag, original)


@pytest.mark.parametrize("bad", ["NODE_1", "|NODE_1", "S1__bin.1|", "", "|"])
def test_split_contig_name_rejects_non_pipeline_names(bad):
    with pytest.raises(ValueError):
        C.split_contig_name(bad)


def test_unbinned_contig_name():
    name = C.contig_name(C.mag_id("R2A_B_H2O", C.UNBINNED), "NODE_9")
    assert name == "R2A_B_H2O__unbinned|NODE_9"
    assert C.split_contig_name(name) == ("R2A_B_H2O__unbinned", "NODE_9")


@pytest.mark.parametrize("fname,stem", [
    ("b.fa", "b"), ("maxbin2.Bin.033.fna", "maxbin2.Bin.033"), ("x.fasta", "x"),
    ("y.fa.gz", "y"), ("concoct.bin.031_sub.fna.gz", "concoct.bin.031_sub")])
def test_fasta_stem(fname, stem):
    assert C.fasta_stem(os.path.join("/some/dir", fname)) == stem


def test_list_fastas_sorted_skips_hidden_temp_and_other_files(tmp_path):
    for n in ("b.fa", "a.fna", "c.fasta.gz", ".hidden.fa", "notes.txt", "d.fa.tmp.123"):
        (tmp_path / n).write_text(">x\nA\n")
    assert C.list_fastas(str(tmp_path)) == [str(tmp_path / n)
                                            for n in ("a.fna", "b.fa", "c.fasta.gz")]


# ========================================================================== common: FASTA I/O
def test_read_fasta_name_description_and_sequence(tmp_path):
    p = _write(tmp_path / "x.fa", ">c1 len=12 cov=3.5\nacgtac\nGTACGT\n>c2\nNNNN\n")
    assert list(C.read_fasta(p)) == [("c1", "len=12 cov=3.5", "ACGTACGTACGT"),
                                     ("c2", "", "NNNN")]


def test_read_fasta_crlf_and_blank_lines(tmp_path):
    p = _write(tmp_path / "x.fa", ">c1 d\r\nACGT\r\n\r\nacgt\r\n")
    assert list(C.read_fasta(p)) == [("c1", "d", "ACGTACGT")]


def test_read_fasta_gz(tmp_path):
    p = _write(tmp_path / "x.fa.gz", ">c1\nACGT\n>c2 d\nGG\n", gz=True)
    assert [(n, s) for n, _, s in C.read_fasta(p)] == [("c1", "ACGT"), ("c2", "GG")]


def test_fasta_lengths_incl_empty_record(tmp_path):
    p = _write(tmp_path / "x.fa", ">c1\n>c2 desc\nAC\nGT\n>c3\nA\n")
    assert C.fasta_lengths(p) == {"c1": 0, "c2": 4, "c3": 1}


def test_read_fasta_first_word_ends_at_any_whitespace(tmp_path):
    p = _write(tmp_path / "x.fa", ">NODE_1\tlen=5\nACGTA\n")
    assert next(C.read_fasta(p))[0] == "NODE_1"


def test_tab_delimited_source_header_keeps_membership_tsv_columns(tmp_path):
    _write(tmp_path / "src" / "b1.fa", ">NODE_1\tlen=5\nACGTA\n")
    RU.stage_bins(str(tmp_path / "src"), SAMPLE, str(tmp_path / "bins"))
    RU.write_membership(str(tmp_path / "bins"), str(tmp_path / "membership.tsv"))
    assert C.read_tsv(str(tmp_path / "membership.tsv")) == [
        {"mag": "S1__b1", "contig": "S1__b1|NODE_1", "original_contig": "NODE_1",
         "length": "5"}]


def test_read_fasta_removes_whitespace_inside_sequence_lines(tmp_path):
    p = _write(tmp_path / "x.fa", ">c1\nACGT ACGT\tAC\n")
    assert next(C.read_fasta(p))[2] == "ACGTACGTAC"


def test_write_fasta_wraps_writes_descriptions_and_round_trips(tmp_path):
    p = str(tmp_path / "o.fa")
    seq = "ACGT" * 50 + "A"                                   # 201 bp
    recs = [("c1", seq), ("c2", "desc here", "GG"), ("c3", "", "TT"), ("c4", None, "CC")]
    assert C.write_fasta(p, recs, width=60) == 4
    lines = open(p).read().split("\n")
    assert lines[0] == ">c1"
    assert [len(x) for x in lines[1:5]] == [60, 60, 60, 21]
    assert lines[5:12] == [">c2 desc here", "GG", ">c3", "TT", ">c4", "CC", ""]
    assert list(C.read_fasta(p)) == [("c1", "", seq), ("c2", "desc here", "GG"),
                                     ("c3", "", "TT"), ("c4", "", "CC")]


def test_write_fasta_default_width_80(tmp_path):
    p = str(tmp_path / "o.fa")
    C.write_fasta(p, [("c1", "A" * 170)])
    assert [len(x) for x in open(p).read().splitlines()[1:]] == [80, 80, 10]


def test_write_fasta_gz_is_compressed_and_round_trips(tmp_path):
    p = str(tmp_path / "o.fa.gz")
    C.write_fasta(p, [("c1", "ACGT"), ("c2", "d", "GG")])
    with open(p, "rb") as fh:
        assert fh.read(2) == b"\x1f\x8b"
    assert list(C.read_fasta(p)) == [("c1", "", "ACGT"), ("c2", "d", "GG")]


def test_write_fasta_failure_midway_leaves_target_untouched(tmp_path):
    p = tmp_path / "o.fa"
    p.write_text(">old\nAC\n")

    def recs():
        yield ("c1", "ACGT")
        raise RuntimeError("upstream failure")
    with pytest.raises(RuntimeError):
        C.write_fasta(str(p), recs())
    assert p.read_text() == ">old\nAC\n"
    assert os.listdir(tmp_path) == ["o.fa"]


# ======================================================================== common: atomic_open
def test_atomic_open_writes_creates_parents_and_leaves_no_temp(tmp_path):
    p = tmp_path / "a" / "b" / "out.txt"
    with C.atomic_open(str(p)) as fh:
        fh.write("hello\n")
    assert p.read_text() == "hello\n"
    assert os.listdir(p.parent) == ["out.txt"]


def test_atomic_open_target_unchanged_until_the_block_succeeds(tmp_path):
    p = tmp_path / "out.txt"
    p.write_text("old\n")
    with C.atomic_open(str(p)) as fh:
        fh.write("new\n")
        fh.flush()
        assert p.read_text() == "old\n"
    assert p.read_text() == "new\n"


class _Boom(Exception):
    pass


class _Interrupt(BaseException):
    pass


@pytest.mark.parametrize("exc", [_Boom, _Interrupt])
def test_atomic_open_error_keeps_target_and_removes_temp(tmp_path, exc):
    p = tmp_path / "out.txt"
    p.write_text("old\n")
    with pytest.raises(exc):
        with C.atomic_open(str(p)) as fh:
            fh.write("partial")
            raise exc()
    assert p.read_text() == "old\n"
    assert os.listdir(tmp_path) == ["out.txt"]


def test_atomic_open_error_on_new_path_leaves_nothing(tmp_path):
    p = tmp_path / "new.txt"
    with pytest.raises(_Boom):
        with C.atomic_open(str(p)) as fh:
            fh.write("partial")
            raise _Boom()
    assert os.listdir(tmp_path) == []


def test_atomic_open_binary_mode(tmp_path):
    p = tmp_path / "b.bin"
    with C.atomic_open(str(p), "wb") as fh:
        fh.write(b"\x00\x01\xff")
    assert p.read_bytes() == b"\x00\x01\xff"


def test_atomic_open_gz_text_is_gzip(tmp_path):
    p = tmp_path / "t.txt.gz"
    with C.atomic_open(str(p)) as fh:
        fh.write("line\n")
    with gzip.open(p, "rt") as fh:
        assert fh.read() == "line\n"


def test_atomic_open_refuses_forbidden_root_and_creates_nothing(forbidden):
    before = _tree(forbidden)
    with pytest.raises(PermissionError):
        with C.atomic_open(str(forbidden / "new" / "deeper" / "x.txt")) as fh:
            fh.write("x")
    assert _tree(forbidden) == before


# ===================================================================== common: TSV cells, TSV
@pytest.mark.parametrize("value,cell", [
    (None, ""),
    (True, "1"), (False, "0"), (np.bool_(True), "1"), (np.bool_(False), "0"),
    (0.1234567, "0.123457"), (np.float64(0.1234567), "0.123457"), (np.float64(0.25), "0.25"),
    (np.float32(0.5), "0.5"), (12345.6789012, "12345.678901"),
    (float("nan"), ""), (np.float64("nan"), ""), (np.nan, ""),
    (3, "3"), (0, "0"), (np.int64(7), "7"), (np.int32(-2), "-2"),
    ([1, 2, 3], "1;2;3"), (("a", "b"), "a;b"), (["only"], "only"), ([], ""),
    ("text", "text"), ("", ""),
], ids=lambda v: repr(v))
def test_cell_formatting(value, cell):
    assert C._cell(value) == cell


def test_cell_float_rounding_parses_back_to_6_decimals():
    for v in (2 / 3, 1e-9, 0.9999996, 123.0000004, -0.1234565):
        assert float(C._cell(v)) == round(v, 6)
        assert float(C._cell(np.float64(v))) == round(v, 6)


def test_cell_numpy_scalars_never_leak_their_repr():
    for v in (np.float64(0.5), np.int64(3), np.bool_(True), np.float32(1.5)):
        assert "np." not in C._cell(v) and "numpy" not in C._cell(v)


def test_cell_set_joins_every_member_with_semicolons():
    # sets have no order; only the membership is part of the contract
    assert sorted(C._cell({"b", "a", "c"}).split(";")) == ["a", "b", "c"]


COLS = ("mag", "contig", "length", "frac", "flag", "note")


def test_write_tsv_header_frozen_order_missing_keys_and_count(tmp_path):
    p = str(tmp_path / "t.tsv")
    rows = [{"note": "x", "flag": np.bool_(True), "frac": np.float64(0.1234567),
             "length": np.int64(5), "contig": "M|c1", "mag": "M"},
            {"mag": "M", "contig": "M|c2"}]
    assert C.write_tsv(p, rows, COLS) == 2
    assert open(p).read().split("\n") == ["\t".join(COLS), "M\tM|c1\t5\t0.123457\t1\tx",
                                          "M\tM|c2\t\t\t\t", ""]


def test_write_tsv_no_rows_writes_header_only(tmp_path):
    p = str(tmp_path / "t.tsv")
    assert C.write_tsv(p, [], COLS) == 0
    assert open(p).read() == "\t".join(COLS) + "\n"
    assert C.read_tsv(p) == []


def test_write_tsv_extra_column_is_an_error_and_writes_nothing(tmp_path):
    p = tmp_path / "t.tsv"
    p.write_text("old\n")
    with pytest.raises(KeyError):
        C.write_tsv(str(p), [{"mag": "M"}, {"mag": "M", "bogus": 1}], COLS)
    assert p.read_text() == "old\n"
    assert os.listdir(tmp_path) == ["t.tsv"]


def test_write_tsv_failure_midway_leaves_target_untouched(tmp_path):
    p = tmp_path / "t.tsv"
    p.write_text("old\n")

    def rows():
        yield {"mag": "M"}
        raise RuntimeError("upstream failure")
    with pytest.raises(RuntimeError):
        C.write_tsv(str(p), rows(), COLS)
    assert p.read_text() == "old\n"
    assert os.listdir(tmp_path) == ["t.tsv"]


@pytest.mark.parametrize("name", ["t.tsv", "t.tsv.gz"])
def test_read_tsv_round_trip(tmp_path, name):
    p = str(tmp_path / name)
    rows = [{"mag": "M", "contig": "M|a|b", "length": 10, "frac": 0.5, "flag": False,
             "note": None},
            {"mag": "M", "contig": "M|c", "length": 3, "frac": 1 / 3, "flag": True,
             "note": 'say "hi" twice'}]
    C.write_tsv(p, rows, COLS)
    assert C.read_tsv(p) == [
        {"mag": "M", "contig": "M|a|b", "length": "10", "frac": "0.5", "flag": "0", "note": ""},
        {"mag": "M", "contig": "M|c", "length": "3", "frac": "0.333333", "flag": "1",
         "note": 'say "hi" twice'}]


def test_read_tsv_round_trips_cell_starting_with_quote(tmp_path):
    p = str(tmp_path / "t.tsv")
    C.write_tsv(p, [{"mag": "M", "note": '"Candidatus X" sp.'}], ("mag", "note"))
    assert C.read_tsv(p) == [{"mag": "M", "note": '"Candidatus X" sp.'}]


def test_read_tsv_unbalanced_leading_quote_keeps_row_count(tmp_path):
    p = str(tmp_path / "t.tsv")
    rows = [{"mag": "M", "note": '"open'}, {"mag": "M", "note": "next"},
            {"mag": "M", "note": "last"}]
    C.write_tsv(p, rows, ("mag", "note"))
    assert len(C.read_tsv(p)) == 3


# =========================================================================== common: JSON I/O
@pytest.mark.parametrize("name", ["x.json", "x.json.gz"])
def test_write_json_numpy_scalars_and_sets_round_trip(tmp_path, name):
    p = str(tmp_path / name)
    obj = {"f": np.float64(0.5), "i": np.int64(3), "b": np.bool_(True), "f32": np.float32(0.25),
           "s": {"b", "a", "c"}, "fs": frozenset({3, 1, 2}),
           "nested": [{"x": np.int64(1), "t": (1, 2)}], "none": None}
    assert C.write_json(p, obj) == p
    back = C.read_json(p)
    assert back == {"f": 0.5, "i": 3, "b": True, "f32": 0.25, "s": ["a", "b", "c"],
                    "fs": [1, 2, 3], "nested": [{"x": 1, "t": [1, 2]}], "none": None}
    assert type(back["i"]) is int and back["b"] is True


def test_write_json_ends_with_newline_and_is_plain_json(tmp_path):
    p = str(tmp_path / "x.json")
    C.write_json(p, {"a": [1, 2]})
    text = open(p).read()
    assert text.endswith("\n") and json.loads(text) == {"a": [1, 2]}


def test_write_json_unserialisable_keeps_target(tmp_path):
    p = tmp_path / "x.json"
    p.write_text('{"old": 1}\n')
    with pytest.raises(TypeError):
        C.write_json(str(p), {"a": 1, "obj": object()})
    assert json.loads(p.read_text()) == {"old": 1}
    assert os.listdir(tmp_path) == ["x.json"]


# ========================================================================= common: provenance
CONVERTER = "bvbrc_to_kbase_genome"


@pytest.fixture
def no_git(monkeypatch):
    monkeypatch.setattr(C, "_git", lambda *a: None)          # no git subprocess in unit tests
    monkeypatch.delitem(sys.modules, CONVERTER, raising=False)


def test_code_provenance_hashes_pfunc_estimator_and_the_kbase_converter(tmp_path, monkeypatch,
                                                                        no_git):
    """DESIGN 2: sha256 of every package module and the prFBA modules it imports.
    build_synthetic_genomes imports pfunc_estimator (build_for_asv) and, from outside prFBA,
    the converter that builds every synthetic genome; the record gains a key, loses none."""
    assert "pfunc_estimator.py" in C.PRFBA_MODULES
    conv = tmp_path / f"{CONVERTER}.py"
    conv.write_text("# converter\n")
    monkeypatch.setitem(C.EXTERNAL_MODULES, CONVERTER, str(conv))
    prov = C.code_provenance()
    assert {"git_head", "dirty", "files", "recorded", "external_modules"} <= set(prov)
    pf = os.path.join(C.PRFBA, "pfunc_estimator.py")
    assert prov["files"]["pfunc_estimator.py"]["sha256"] == _sha256(pf)
    assert prov["external_modules"][CONVERTER] == {"path": str(conv), "sha256": _sha256(conv)}
    conv.unlink()
    assert C.code_provenance()["external_modules"][CONVERTER] == {"path": str(conv),
                                                                 "sha256": "missing"}


def test_code_provenance_hashes_the_converter_this_process_imported(tmp_path, monkeypatch,
                                                                    no_git):
    imported = tmp_path / "elsewhere" / f"{CONVERTER}.py"
    _write(imported, "# the copy that was imported\n")
    fake = types.ModuleType(CONVERTER)
    fake.__file__ = str(imported)
    monkeypatch.setitem(sys.modules, CONVERTER, fake)
    assert C.code_provenance()["external_modules"][CONVERTER] == {
        "path": str(imported), "sha256": _sha256(imported)}


def test_converter_default_path_is_the_one_build_synthetic_genomes_imports():
    if os.environ.get("MAGP_KB_CONVERTER"):
        pytest.skip("converter path overridden by MAGP_KB_CONVERTER")
    src = open(os.path.join(C.PRFBA, "build_synthetic_genomes.py")).read()
    assert re.search(rf"^import {CONVERTER} as \w+", src, re.M)
    merge_dir = re.search(r'^_MERGE_DIR = "([^"]+)"', src, re.M).group(1)
    assert C.EXTERNAL_MODULES[CONVERTER] == os.path.join(merge_dir, f"{CONVERTER}.py")


# ===================================================================== common: check_writable
REAL_FORBIDDEN = [                      # DESIGN.md sections 2 and 11 (pure checks, no writes)
    os.path.join(C.ROLLOUT, "x.json"),
    os.path.join(C.ROLLOUT, "R2A_B_H2O", "dastool", "x.tsv"),
    os.path.join(C.ROLLOUT, "qc", "new", "R2A_B_H2O", "x.tsv"),
    os.path.join(C.ROLLOUT, "mags_kept", "x.fa"),
    os.path.join(C.PRFBA, "bvbrc_cache", "x.json"),
    os.path.join(C.PRFBA, "bvbrc_cache", "kbase_genome_cache", "1.1.json"),
    os.path.join(C.DOCS, "salterns", "reassembly_2026", "rollout_final", "x.fa"),
    os.path.join(C.DOCS, "unassembled_nt_lca", "salterns", "runs", "x.tsv"),
]


@pytest.mark.parametrize("path", REAL_FORBIDDEN)
def test_check_writable_refuses_every_design_root(path):
    with pytest.raises(PermissionError):
        C.check_writable(path)


@pytest.mark.parametrize("path", [
    os.path.join(C.PKG, "cache", "genomes", "1.1.json"),
    os.path.join(C.PKG, "cache", "ref_contigs", "1.1.fna"),
    os.path.join(C.PKG, "runs", "some_run", "iter0", "x.json"),
    os.path.join(C.DOCS, "unassembled_nt_lca_old", "x.tsv"),        # prefix siblings
    os.path.join(C.PRFBA, "bvbrc_cache_copy", "x.json"),
    os.path.join(C.DOCS, "salterns", "reassembly_2026b", "x"),
    os.path.join(C.ROLLOUT_LOCAL, "rollout2", "x"),
])
def test_check_writable_allows_other_paths(path):
    C.check_writable(path)              # pure check: nothing is written


def test_check_writable_fake_root_and_prefix_sibling(tmp_path, forbidden):
    with pytest.raises(PermissionError):
        C.check_writable(str(forbidden / "x.json"))
    with pytest.raises(PermissionError):
        C.check_writable(str(forbidden / "sub" / "deeper" / "x.json"))
    sibling = tmp_path / "forbidden_backup"
    C.check_writable(str(sibling / "x.json"))


def test_check_writable_relative_path_inside_root(forbidden, monkeypatch):
    monkeypatch.chdir(forbidden / "sub")
    with pytest.raises(PermissionError):
        C.check_writable("x.json")


def test_check_writable_root_reached_through_a_symlinked_alias(tmp_path, forbidden):
    alias = tmp_path / "alias"
    os.symlink(forbidden, alias)
    with pytest.raises(PermissionError):
        C.check_writable(str(alias / "x.json"))


def test_parent_symlink_into_root_is_refused_and_nothing_is_written(tmp_path, forbidden):
    ok = tmp_path / "ok"
    ok.mkdir()
    os.symlink(forbidden / "sub", ok / "link")
    before = _tree(forbidden)
    with pytest.raises(PermissionError):
        C.check_writable(str(ok / "link" / "x.json"))
    with pytest.raises(PermissionError):
        C.write_json(str(ok / "link" / "x.json"), {"a": 1})
    with pytest.raises(PermissionError):                 # non-existent tail below the link
        C.write_json(str(ok / "link" / "new" / "deeper" / "x.json"), {"a": 1})
    with pytest.raises(PermissionError):
        C.write_fasta(str(ok / "link" / "m.fa"), [("c", "ACGT")])
    assert _tree(forbidden) == before


def test_symlink_into_root_is_replaced_not_written_through(tmp_path, forbidden):
    ok = tmp_path / "ok"
    ok.mkdir()
    link = ok / "genome.json"
    os.symlink(forbidden / "precious.txt", link)
    C.check_writable(str(link))          # judged by where the link lives, not by its target
    C.write_json(str(link), {"new": True})
    assert not os.path.islink(link)
    assert C.read_json(str(link)) == {"new": True}
    assert (forbidden / "precious.txt").read_text() == "precious\n"


def test_check_writable_dotdot_after_symlink_is_judged_physically(tmp_path, forbidden):
    ok = tmp_path / "ok"
    ok.mkdir()
    os.symlink(forbidden / "sub", ok / "link")
    sneaky = os.path.join(str(ok), "link", "..", "x.json")     # physically <forbidden>/x.json
    with contextlib.suppress(PermissionError):
        C.write_json(sneaky, {"a": 1})
    assert not os.path.exists(forbidden / "x.json")


def test_run_log_path_inside_root_is_refused(forbidden):
    with pytest.raises(PermissionError):
        C.run(["echo", "x"], log_path=str(forbidden / "x.log"))
    assert not (forbidden / "x.log").exists()


def test_run_log_regular_file(tmp_path):
    log = tmp_path / "step.log"
    assert C.run(["echo", "hello"], log_path=str(log)) == 0
    assert log.read_text() == "hello\n"


MAGP_LINE = re.compile(r"\[magp \d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2} \S+(?: (\S+))?\] ")


def _log_stages(err):
    """Stage of every '[magp <time> <stage>]' line on stderr (None when it has none)."""
    return [m.group(1) for m in map(MAGP_LINE.match, err.splitlines()) if m]


def test_run_log_line_carries_a_stage(tmp_path, capsys):
    """DESIGN 2: every log line is '[magp <CST time> <stage>]'; common.run's own line too
    (default stage 'run', a caller may pass its own)."""
    C.run(["echo", "x"], log_path=str(tmp_path / "a.log"))
    C.run(["echo", "x"], log_path=str(tmp_path / "b.log"), stage="synth")
    assert _log_stages(capsys.readouterr().err) == ["run", "synth"]


@pytest.fixture
def clear_refs_caches():
    R.acc_map.cache_clear()
    R._gtdb_tax.cache_clear()
    yield
    R.acc_map.cache_clear()
    R._gtdb_tax.cache_clear()


def test_refs_loader_log_lines_carry_the_refs_stage(tmp_path, monkeypatch, capsys,
                                                    clear_refs_caches):
    monkeypatch.setattr(MSH, "load_acc_map", lambda path: {})
    monkeypatch.setattr(MSH, "load_taxonomy_tsv", lambda paths: {})
    R.acc_map(str(tmp_path / "map.tsv.gz"))
    R._gtdb_tax()
    assert _log_stages(capsys.readouterr().err) == ["refs", "refs"]


def test_atomic_open_refuses_a_symlink_at_its_temp_name(tmp_path, forbidden):
    """The temp file is written in place: a symlink sitting at '<path>.tmp.<pid>' must not be
    followed into its target (os.replace would then move the link onto the path)."""
    p = tmp_path / "ok" / "x.json"
    p.parent.mkdir()
    os.symlink(forbidden / "precious.txt", f"{p}.tmp.{os.getpid()}")
    with contextlib.suppress(PermissionError):
        C.write_json(str(p), {"a": 1})
    assert (forbidden / "precious.txt").read_text() == "precious\n"
    assert not p.exists()


def test_run_log_does_not_write_through_symlink_into_root(tmp_path, forbidden):
    ok = tmp_path / "ok"
    ok.mkdir()
    log = ok / "step.log"
    os.symlink(forbidden / "precious.txt", log)
    with contextlib.suppress(PermissionError):
        C.run(["echo", "hello"], log_path=str(log))
    assert (forbidden / "precious.txt").read_text() == "precious\n"


# ================================================================================ runs: staging
def _src_bins(d):
    _write(d / "maxbin2.Bin.033.fa", ">NODE_1_length_8 cov=2\nacgtACGT\n>NODE_2|odd\nGGG\nCC\n")
    _write(d / "concoct.bin.090.fna", ">k141_7\nTTTT\n")
    _write(d / "metabat2.bin.004.fa.gz", ">c9 x\nAAAAA\n", gz=True)
    _write(d / ".hidden.fa", ">h\nA\n")
    _write(d / "README.txt", "not a bin\n")
    return str(d)


def test_stage_bins_names_counts_and_renames(tmp_path):
    src = _src_bins(tmp_path / "src")
    out = tmp_path / "bins"
    staged = RU.stage_bins(src, SAMPLE, str(out))
    assert staged == {"S1__maxbin2.Bin.033": (2, 13), "S1__concoct.bin.090": (1, 4),
                      "S1__metabat2.bin.004": (1, 5)}
    assert sorted(os.listdir(out)) == ["S1__concoct.bin.090.fa", "S1__maxbin2.Bin.033.fa",
                                       "S1__metabat2.bin.004.fa"]
    assert list(C.read_fasta(str(out / "S1__maxbin2.Bin.033.fa"))) == [
        ("S1__maxbin2.Bin.033|NODE_1_length_8", "", "ACGTACGT"),
        ("S1__maxbin2.Bin.033|NODE_2|odd", "", "GGGCC")]
    assert list(C.read_fasta(str(out / "S1__metabat2.bin.004.fa"))) == [
        ("S1__metabat2.bin.004|c9", "", "AAAAA")]


def test_stage_bins_writes_plain_fasta_from_gz_sources(tmp_path):
    src = _src_bins(tmp_path / "src")
    RU.stage_bins(src, SAMPLE, str(tmp_path / "bins"))
    with open(tmp_path / "bins" / "S1__metabat2.bin.004.fa", "rb") as fh:
        assert fh.read(1) == b">"


def test_stage_bins_rejects_duplicate_contig_ids(tmp_path):
    _write(tmp_path / "src" / "b1.fa", ">c1 first\nAC\n>c2\nTT\n>c1 second\nGT\n")
    with pytest.raises(ValueError):
        RU.stage_bins(str(tmp_path / "src"), SAMPLE, str(tmp_path / "bins"))


def test_stage_bins_without_fastas_raises(tmp_path):
    _write(tmp_path / "src" / "notes.txt", "x\n")
    with pytest.raises(FileNotFoundError):
        RU.stage_bins(str(tmp_path / "src"), SAMPLE, str(tmp_path / "bins"))


def test_stage_bins_detects_mag_id_collisions(tmp_path):
    _write(tmp_path / "src" / "b1.fa", ">c1\nAC\n")
    _write(tmp_path / "src" / "b1.fna", ">c2\nGT\n")
    raised = False
    try:
        RU.stage_bins(str(tmp_path / "src"), SAMPLE, str(tmp_path / "bins"))
    except Exception:  # noqa: BLE001 - any loud failure satisfies the contract
        raised = True
    assert raised


def test_stage_bins_refuses_forbidden_target(tmp_path, forbidden):
    src = _src_bins(tmp_path / "src")
    with pytest.raises(PermissionError):
        RU.stage_bins(src, SAMPLE, str(forbidden / "bins"))
    assert not [p for p in _tree(forbidden) if p.endswith(".fa")]


def test_stage_bins_refused_target_creates_nothing(tmp_path, forbidden):
    src = _src_bins(tmp_path / "src")
    before = _tree(forbidden)
    with contextlib.suppress(PermissionError):
        RU.stage_bins(src, SAMPLE, str(forbidden / "run" / "iter0" / "bins"))
    assert _tree(forbidden) == before


# ============================================================================= runs: membership
def test_write_membership_rows_and_frozen_columns(tmp_path):
    src = _src_bins(tmp_path / "src")
    bins = tmp_path / "bins"
    RU.stage_bins(src, SAMPLE, str(bins))
    p = str(tmp_path / "membership.tsv")
    rows = RU.write_membership(str(bins), p)
    expect = [
        {"mag": "S1__concoct.bin.090", "contig": "S1__concoct.bin.090|k141_7",
         "original_contig": "k141_7", "length": 4},
        {"mag": "S1__maxbin2.Bin.033", "contig": "S1__maxbin2.Bin.033|NODE_1_length_8",
         "original_contig": "NODE_1_length_8", "length": 8},
        {"mag": "S1__maxbin2.Bin.033", "contig": "S1__maxbin2.Bin.033|NODE_2|odd",
         "original_contig": "NODE_2|odd", "length": 5},
        {"mag": "S1__metabat2.bin.004", "contig": "S1__metabat2.bin.004|c9",
         "original_contig": "c9", "length": 5},
    ]
    key = lambda r: r["contig"]  # noqa: E731
    assert sorted(rows, key=key) == sorted(expect, key=key)
    assert RU.MEMBERSHIP_COLUMNS == ("mag", "contig", "original_contig", "length")
    assert open(p).readline() == "mag\tcontig\toriginal_contig\tlength\n"
    assert sorted(C.read_tsv(p), key=key) == sorted(
        ({k: str(v) for k, v in r.items()} for r in expect), key=key)


@pytest.mark.parametrize("header", ["NODE_1", "S1__other|NODE_1"])
def test_write_membership_rejects_contig_without_its_mag_prefix(tmp_path, header):
    bins = tmp_path / "bins"
    _write(bins / "S1__b1.fa", f">S1__b1|ok\nAC\n>{header}\nGT\n")
    p = tmp_path / "membership.tsv"
    p.write_text("old\n")
    with pytest.raises(ValueError):
        RU.write_membership(str(bins), str(p))
    assert p.read_text() == "old\n"


def test_list_mags_and_bins_dir(tmp_path):
    bins = tmp_path / "run" / "iter2" / "bins"
    _write(bins / "S1__b.fa", ">S1__b|c\nA\n")
    _write(bins / "S1__a.fa", ">S1__a|c\nA\n")
    assert RU.bins_dir(str(tmp_path / "run"), 2) == str(bins)
    assert RU.list_mags(str(bins)) == ["S1__a", "S1__b"]


# ========================================================================== runs: carry_forward
@pytest.fixture
def two_iters(tmp_path):
    prev, new = tmp_path / "iter0" / "bins", tmp_path / "iter1" / "bins"
    _write(prev / "S1__a.fa", ">S1__a|c1\nACGT\n>S1__a|c2\nGG\n")
    _write(prev / "S1__b.fa", ">S1__b|c1\nTTTT\n")
    return prev, new


def test_carry_forward_hard_links_unchanged_mags(two_iters):
    prev, new = two_iters
    RU.carry_forward(str(prev), str(new), ["S1__a", "S1__b"])
    for m in ("S1__a", "S1__b"):
        assert os.path.samefile(prev / f"{m}.fa", new / f"{m}.fa")
    assert os.stat(prev / "S1__a.fa").st_nlink == 2


def test_carry_forward_only_the_named_mags(two_iters):
    prev, new = two_iters
    RU.carry_forward(str(prev), str(new), ["S1__b"])
    assert os.listdir(new) == ["S1__b.fa"]


def test_carry_forward_replaces_existing_destination(two_iters, tmp_path):
    prev, new = two_iters
    _write(new / "S1__a.fa", ">S1__a|c1\nACGT\n")       # e.g. a pruned proposal being reverted
    kept = tmp_path / "rejected_S1__a.fa"
    os.link(new / "S1__a.fa", kept)                      # the proposal kept elsewhere
    RU.carry_forward(str(prev), str(new), ["S1__a"])
    assert os.path.samefile(prev / "S1__a.fa", new / "S1__a.fa")
    assert kept.read_text() == ">S1__a|c1\nACGT\n"
    assert (prev / "S1__a.fa").read_text() == ">S1__a|c1\nACGT\n>S1__a|c2\nGG\n"


def test_carry_forward_is_idempotent(two_iters):
    prev, new = two_iters
    RU.carry_forward(str(prev), str(new), ["S1__a"])
    RU.carry_forward(str(prev), str(new), ["S1__a"])
    assert os.path.samefile(prev / "S1__a.fa", new / "S1__a.fa")
    assert (new / "S1__a.fa").read_text() == ">S1__a|c1\nACGT\n>S1__a|c2\nGG\n"
    assert os.listdir(new) == ["S1__a.fa"]      # no temp file left by the second carry


def test_carry_forward_missing_source_raises(two_iters):
    prev, new = two_iters
    with pytest.raises(OSError):
        RU.carry_forward(str(prev), str(new), ["S1__nope"])


def test_carry_forward_failure_keeps_existing_destination(two_iters):
    prev, new = two_iters
    _write(new / "S1__zz.fa", ">S1__zz|c1\nAC\n")
    with contextlib.suppress(OSError):
        RU.carry_forward(str(prev), str(new), ["S1__zz"])
    assert (new / "S1__zz.fa").exists()


def test_carry_forward_does_not_write_through_dangling_symlink(two_iters, forbidden):
    prev, new = two_iters
    new.mkdir(parents=True)
    os.symlink(forbidden / "sub" / "S1__a.fa", new / "S1__a.fa")      # dangling
    with contextlib.suppress(OSError):
        RU.carry_forward(str(prev), str(new), ["S1__a"])
    assert not (forbidden / "sub" / "S1__a.fa").exists()


def test_carry_forward_refuses_forbidden_target(two_iters, forbidden):
    prev, _ = two_iters
    with pytest.raises(PermissionError):
        RU.carry_forward(str(prev), str(forbidden / "bins"), ["S1__a"])
    assert not (forbidden / "bins" / "S1__a.fa").exists()


@pytest.mark.parametrize("mags", [["S1__a"], []], ids=["one_mag", "no_mags"])
def test_carry_forward_refused_target_creates_nothing(two_iters, forbidden, mags):
    prev, _ = two_iters
    before = _tree(forbidden)
    with contextlib.suppress(PermissionError):
        RU.carry_forward(str(prev), str(forbidden / "bins"), mags)
    assert _tree(forbidden) == before


# =========================================================================== runs: write_pruned
@pytest.fixture
def prunable(two_iters):
    prev, new = two_iters
    _write(prev / "S1__p.fa", ">S1__p|c1\nAAAA\n>S1__p|c2\nCC\n>S1__p|c3 d\nGGG\n>S1__p|c4\nT\n")
    return prev, new


def test_write_pruned_counts_order_and_content(prunable):
    prev, new = prunable
    before = (prev / "S1__p.fa").read_text()
    out = RU.write_pruned(str(prev), str(new), "S1__p", ["S1__p|c2", "S1__p|c4", "S1__p|c2"])
    assert out == (2, 7, 2, 3)
    assert [(n, s) for n, _, s in C.read_fasta(str(new / "S1__p.fa"))] == [
        ("S1__p|c1", "AAAA"), ("S1__p|c3", "GGG")]
    assert (prev / "S1__p.fa").read_text() == before


def test_write_pruned_nothing_to_remove(prunable):
    prev, new = prunable
    assert RU.write_pruned(str(prev), str(new), "S1__p", []) == (4, 10, 0, 0)


def test_write_pruned_missing_contig_is_key_error_and_writes_nothing(prunable):
    prev, new = prunable
    with pytest.raises(KeyError):
        RU.write_pruned(str(prev), str(new), "S1__p", ["S1__p|c1", "S1__p|nope"])
    assert not (new / "S1__p.fa").exists()


def test_write_pruned_takes_pipeline_names_not_original_ids(prunable):
    prev, new = prunable
    with pytest.raises(KeyError):
        RU.write_pruned(str(prev), str(new), "S1__p", ["c1"])
    assert not (new / "S1__p.fa").exists()


def test_write_pruned_refuses_to_empty_a_mag(two_iters):
    prev, new = two_iters
    with pytest.raises(ValueError):
        RU.write_pruned(str(prev), str(new), "S1__a", ["S1__a|c1", "S1__a|c2"])
    assert not (new / "S1__a.fa").exists()


def test_write_pruned_over_a_carried_hard_link_keeps_previous_version(two_iters):
    prev, new = two_iters
    RU.carry_forward(str(prev), str(new), ["S1__a"])     # new/S1__a.fa shares prev's inode
    before = (prev / "S1__a.fa").read_text()
    assert RU.write_pruned(str(prev), str(new), "S1__a", ["S1__a|c2"]) == (1, 4, 1, 2)
    assert (prev / "S1__a.fa").read_text() == before
    assert not os.path.samefile(prev / "S1__a.fa", new / "S1__a.fa")


# =============================================================================== runs: init_run
def test_init_run_layout_and_run_json(tmp_path, stub_provenance):
    src = _src_bins(tmp_path / "src")
    rd = tmp_path / "runs" / "myrun"
    inputs = {"sample": SAMPLE, "bins_src": src, "assembly": str(tmp_path / "missing.fa")}
    run = RU.init_run(str(rd), inputs, settings={"rule": "competitive"})
    assert C.read_json(str(rd / "run.json")) == run
    assert run["run_id"] == "myrun" and run["sample"] == SAMPLE and run["n_mags"] == 3
    assert run["mags"] == {"S1__concoct.bin.090": {"n_contigs": 1, "bp": 4},
                           "S1__maxbin2.Bin.033": {"n_contigs": 2, "bp": 13},
                           "S1__metabat2.bin.004": {"n_contigs": 1, "bp": 5}}
    assert run["settings"] == {"rule": "competitive"} and run["inputs"] == inputs
    assert run["code"] == {"git_head": None, "stub": True}
    assert run["input_stamps"].get("assembly") is None     # a missing input has no stamp
    assert run["input_stamps"]["bins_src"]["n_files"] == 3
    assert RU.list_mags(RU.bins_dir(str(rd), 0)) == sorted(run["mags"])
    assert len(C.read_tsv(str(rd / "iter0" / "membership.tsv"))) == 4


def test_init_cli_keeps_name_inputs_as_given(tmp_path, monkeypatch):
    """--input own_library=S1 stays S1: made absolute it named no depth library and the audit's coverage evidence
    (cov_own, cov_z) came out empty for every contig. Paths are still made absolute."""
    from mag_pipeline import synth as SY
    got = {}
    monkeypatch.setattr(RU, "init_run", lambda rd, inputs, **kw: got.update(inputs))
    monkeypatch.chdir(tmp_path)
    SY._cli_init(types.SimpleNamespace(
        salterns_sample=None, sample=SAMPLE, bins_src="bins", run_dir=str(tmp_path / "r"), force=False, reset=False,
        input=["own_library=S1", "read_platform=illumina_pe151", "sample=S1", "assembly=rel/asm.fa"]))
    assert got["own_library"] == "S1" and got["read_platform"] == "illumina_pe151" and got["sample"] == "S1"
    assert got["assembly"] == str(tmp_path / "rel" / "asm.fa") and got["bins_src"] == str(tmp_path / "bins")
    assert RU.NON_PATH_INPUTS == {"sample", "own_library", "read_platform"}


@pytest.mark.parametrize("own, tables, ok", [
    (None, ["S1", "S2"], True),            # the sample itself is the own library
    ("S2", ["S1", "S2"], True),            # another library, named
    ("/abs/path/S1", ["S1", "S2"], False),  # a path, as the old CLI made it
    ("S9", ["S1"], False),                  # a name with no table
    (None, [], True),                       # no depth tables: no coverage evidence is expected
])
def test_init_run_refuses_an_own_library_without_a_depth_table(tmp_path, stub_provenance, own, tables, ok):
    dd = tmp_path / "depth"
    dd.mkdir()
    for lib in tables:
        _write(dd / f"{lib}.d1000.txt", "contigName\tcontigLen\n")
    inputs = {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src"), "depth_dir": str(dd)}
    if own:
        inputs["own_library"] = own
    rd = tmp_path / "run"
    if ok:
        RU.init_run(str(rd), inputs)
        assert (rd / "run.json").exists()
    else:
        with pytest.raises(ValueError, match="own_library .* has no .d1000.txt table"):
            RU.init_run(str(rd), inputs)
        assert not (rd / "run.json").exists() and not (rd / "iter0").exists()


def test_init_run_refuses_to_overwrite_and_changes_nothing(tmp_path, stub_provenance):
    rd = tmp_path / "run"
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    before = _snapshot(rd)
    _write(tmp_path / "src2" / "other.fa", ">z\nA\n")
    with pytest.raises(FileExistsError):
        RU.init_run(str(rd), {"sample": "S2", "bins_src": str(tmp_path / "src2")})
    assert _snapshot(rd) == before


def test_init_run_force_restages_iteration_0(tmp_path, stub_provenance):
    rd = tmp_path / "run"
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    _write(tmp_path / "src2" / "other.fa", ">z\nACG\n")
    run = RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": str(tmp_path / "src2")},
                      force=True)
    assert RU.list_mags(RU.bins_dir(str(rd), 0)) == ["S1__other"]
    assert run["n_mags"] == 1 and C.read_json(str(rd / "run.json"))["n_mags"] == 1
    assert C.read_tsv(str(rd / "iter0" / "membership.tsv")) == [
        {"mag": "S1__other", "contig": "S1__other|z", "original_contig": "z", "length": "3"}]


LOOP_STATE = {                          # what a refine loop of the first initialisation leaves
    "iter1": lambda rd: _write(rd / "iter1" / "bins" / "S1__concoct.bin.090.fa",
                               ">S1__concoct.bin.090|k141_7\nTT\n"),
    "iter12": lambda rd: _write(rd / "iter12" / "refine.json", "{}\n"),
    "refine_state.json": lambda rd: _write(rd / "refine_state.json", '{"k": 1, "phase": "audit"}\n'),
    "final": lambda rd: _write(rd / "final" / "refine_summary.tsv", "mag\tstatus\n"),
}


@pytest.mark.parametrize("left", [["iter1"], ["iter12"], ["refine_state.json"], ["final"],
                                  ["iter1", "refine_state.json", "final"]], ids="+".join)
def test_init_run_force_refuses_a_run_with_loop_state_and_changes_nothing(tmp_path, left,
                                                                          stub_provenance):
    """DESIGN 2/5.1 (decision for items 7/53): re-staging iter0 under a previous loop's state
    would mix two runs and refine would resume the stale refine_state.json, so force alone
    refuses, names the leftovers and points to a new run dir, clone-run or reset."""
    rd = tmp_path / "run"
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    for name in left:
        LOOP_STATE[name](rd)
    before, tree = _snapshot(rd), _tree(rd)
    _write(tmp_path / "src2" / "other.fa", ">z\nACG\n")
    with pytest.raises(FileExistsError) as ei:
        RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": str(tmp_path / "src2")}, force=True)
    for name in left:
        assert name in str(ei.value)
    assert "clone-run" in str(ei.value) and "reset" in str(ei.value)
    assert _snapshot(rd) == before and _tree(rd) == tree


def test_init_run_force_reset_leaves_no_state_of_the_previous_run(tmp_path, stub_provenance):
    rd = tmp_path / "run"
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    for make in LOOP_STATE.values():
        make(rd)
    _write(rd / "logs" / "refine.log", "kept\n")            # not loop state: reset keeps it
    _write(tmp_path / "src2" / "other.fa", ">z\nACG\n")
    run = RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": str(tmp_path / "src2")},
                      force=True, reset=True)
    assert [p for p in LOOP_STATE if os.path.lexists(rd / p)] == []
    assert sorted(os.listdir(rd)) == ["iter0", "logs", "run.json"]
    assert (rd / "logs" / "refine.log").read_text() == "kept\n"
    assert RU.list_mags(RU.bins_dir(str(rd), 0)) == ["S1__other"] and run["n_mags"] == 1


def test_init_run_reset_unlinks_a_symlinked_leftover_without_touching_its_target(
        tmp_path, forbidden, stub_provenance):
    rd = tmp_path / "run"
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    os.symlink(forbidden / "sub", rd / "final")
    _write(forbidden / "sub" / "refine_summary.tsv", "precious\n")
    before = _snapshot(forbidden)
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")},
                force=True, reset=True)
    assert not os.path.lexists(rd / "final")
    assert _snapshot(forbidden) == before


BAD_SOURCES = {                         # a bins_src that init_run cannot stage, and its error
    "missing": (lambda d: None, FileNotFoundError),
    "no_fastas": (lambda d: _write(d / "README.txt", "no bins\n"), FileNotFoundError),
    "one_mag_id_twice": (lambda d: (_write(d / "b1.fa", ">z\nACG\n"),
                                    _write(d / "b1.fna", ">y\nACG\n")), ValueError),
    # found only while a FASTA is read, after the source checks (repair finding R0-F1)
    "duplicate_contig": (lambda d: (_write(d / "a1.fa", ">z\nACG\n"),
                                    _write(d / "a2.fa", ">y\nA\n>y\nC\n")), ValueError),
}


@pytest.mark.parametrize("bad", sorted(BAD_SOURCES))
def test_init_run_reset_with_a_source_it_cannot_stage_deletes_nothing(tmp_path, bad,
                                                                       stub_provenance):
    """A reset whose new source cannot be staged (a mistyped bins_src, no FASTAs, two FASTAs of
    one MAG id, a duplicate contig found only while reading) leaves the run dir as it was: the
    loop's state, iter0 and run.json, and no temporary staging directory."""
    rd = tmp_path / "run"
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    for make in LOOP_STATE.values():
        make(rd)
    make_src, exc = BAD_SOURCES[bad]
    make_src(tmp_path / "src2")
    before, tree = _snapshot(rd), _tree(rd)
    with pytest.raises(exc):
        RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": str(tmp_path / "src2")},
                    force=True, reset=True)
    assert _snapshot(rd) == before and _tree(rd) == tree


def test_init_run_interrupted_while_staging_changes_nothing(tmp_path, monkeypatch,
                                                            stub_provenance):
    """Repair R0-F1: iter0 is staged into a temporary sibling before anything is deleted, so an
    interrupt (or an I/O error) while staging leaves the previous run as it was."""
    rd = tmp_path / "run"
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    for make in LOOP_STATE.values():
        make(rd)
    _write(tmp_path / "src2" / "a1.fa", ">z\nACG\n")
    _write(tmp_path / "src2" / "a2.fa", ">y\nAC\n")
    before, tree = _snapshot(rd), _tree(rd)
    write_fasta, calls = C.write_fasta, []

    def interrupted(path, records, **kw):
        calls.append(path)
        if len(calls) == 2:
            raise _Interrupt("killed while staging")
        return write_fasta(path, records, **kw)
    monkeypatch.setattr(C, "write_fasta", interrupted)
    with pytest.raises(_Interrupt):
        RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": str(tmp_path / "src2")},
                    force=True, reset=True)
    assert len(calls) == 2
    assert _snapshot(rd) == before and _tree(rd) == tree


@pytest.mark.parametrize("fail_at", ["delete_final", "write_run_json"])
def test_init_run_reset_failing_after_staging_keeps_a_consistent_run(tmp_path, monkeypatch,
                                                                     fail_at, stub_provenance):
    """A failure after staging, while the leftovers are deleted or run.json is written, keeps
    the previous iter0 and run.json, refine_state.json while any leftover remains (it is deleted
    last: the old loop resumes or fails loudly), and no temporary directory."""
    rd = tmp_path / "run"
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    for make in LOOP_STATE.values():
        make(rd)
    _write(tmp_path / "src2" / "other.fa", ">z\nACG\n")
    kept = {p: b for p, b in _snapshot(rd).items() if p == "run.json" or p.startswith("iter0/")}
    remove, write_json = RU._remove, C.write_json

    def failing_remove(path):
        if fail_at == "delete_final" and os.path.basename(path) == "final":
            raise PermissionError(f"cannot delete {path}")
        return remove(path)

    def failing_write_json(path, obj, **kw):
        if fail_at == "write_run_json" and os.path.basename(path) == "run.json":
            raise OSError(28, "No space left on device")
        return write_json(path, obj, **kw)
    monkeypatch.setattr(RU, "_remove", failing_remove)
    monkeypatch.setattr(C, "write_json", failing_write_json)
    with pytest.raises(OSError):
        RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": str(tmp_path / "src2")},
                    force=True, reset=True)
    assert {p: b for p, b in _snapshot(rd).items() if p in kept} == kept
    mags = sorted(C.read_json(str(rd / "run.json"))["mags"])
    assert RU.list_mags(RU.bins_dir(str(rd), 0)) == mags
    assert (rd / "refine_state.json").exists() == (fail_at == "delete_final")
    assert [n for n in os.listdir(rd) if n.startswith(".")] == []


def test_init_run_ignores_a_staging_directory_left_by_a_crashed_init(tmp_path, stub_provenance):
    """A temporary staging directory of a crashed init whose pid this process reuses is removed
    first, so none of its files can reach the new iter0."""
    rd = tmp_path / "run"
    _write(rd / f".iter0.new.{os.getpid()}" / "bins" / "S1__junk.fa", ">S1__junk|c\nAC\n")
    run = RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    assert RU.list_mags(RU.bins_dir(str(rd), 0)) == sorted(run["mags"])
    assert "S1__junk" not in run["mags"] and sorted(os.listdir(rd)) == ["iter0", "run.json"]


NEW_BINS = {                            # a second source: the first one's bin names, or others
    "same_names": {"maxbin2.Bin.033.fa": ">n1\nGGGGGG\n", "concoct.bin.090.fna": ">n2\nCC\n",
                   "metabat2.bin.004.fa": ">n3\nTTT\n"},
    "other_names": {"a1.fa": ">n1\nGGGGGG\n"},
}


@pytest.mark.parametrize("names", sorted(NEW_BINS))
def test_init_run_reset_without_force_replaces_the_previous_iteration_0(tmp_path, names,
                                                                        stub_provenance):
    """Repair R0-F0: with run.json gone (removed by hand) a reset still replaces iter0, so the
    previous loop's iteration-0 outputs (step1.json, synth/, qc/), which refine's step-1 phase
    and QC would reuse for same-named bins, and its old bins are not kept under the new ones."""
    rd = tmp_path / "run"
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    it0 = rd / "iter0"
    _write(it0 / "step1.json", "{}\n")
    _write(it0 / "synth" / "manifest.json",
           json.dumps({"_meta": {"searched": RU.list_mags(str(it0 / "bins"))}}))
    _write(it0 / "qc" / "checkm2" / "out" / "quality_report.tsv", "Name\nold\n")
    for make in LOOP_STATE.values():
        make(rd)
    os.remove(rd / "run.json")
    for fname, text in NEW_BINS[names].items():
        _write(tmp_path / "src2" / fname, text)
    run = RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": str(tmp_path / "src2")},
                      reset=True)
    want = sorted(C.mag_id(SAMPLE, C.fasta_stem(f)) for f in NEW_BINS[names])
    assert sorted(os.listdir(rd)) == ["iter0", "run.json"]
    assert sorted(os.listdir(it0)) == ["bins", "membership.tsv"]
    assert RU.list_mags(str(it0 / "bins")) == want == sorted(run["mags"])
    assert sorted({r["mag"] for r in C.read_tsv(str(it0 / "membership.tsv"))}) == want
    first = C.mag_id(SAMPLE, C.fasta_stem(next(iter(NEW_BINS[names]))))
    assert list(C.read_fasta(str(it0 / "bins" / f"{first}.fa"))) == [
        (f"{first}|n1", "", "GGGGGG")]


def test_init_run_reset_replaces_a_symlinked_iter0_without_touching_its_target(
        tmp_path, forbidden, stub_provenance):
    """Repair R0-F0 (replaces the fix round's reset-into-a-forbidden-iter0 test, which expected
    PermissionError): a reset replaces iter0 also without force, so a symlinked iter0 is
    unlinked like a symlinked leftover, its target under a forbidden root is left alone, and the
    new iter0 is a real directory of the run dir."""
    rd = tmp_path / "run"
    LOOP_STATE["refine_state.json"](rd)
    os.symlink(forbidden / "sub", rd / "iter0")
    fbefore = (_snapshot(forbidden), _tree(forbidden))
    run = RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")},
                      reset=True)
    assert not os.path.islink(rd / "iter0") and (rd / "iter0").is_dir()
    assert RU.list_mags(RU.bins_dir(str(rd), 0)) == sorted(run["mags"])
    assert RU.loop_state(str(rd)) == [] and sorted(os.listdir(rd)) == ["iter0", "run.json"]
    assert (_snapshot(forbidden), _tree(forbidden)) == fbefore


def test_init_run_into_an_existing_iter0_under_a_forbidden_root_writes_nothing(
        tmp_path, forbidden, stub_provenance):
    """Without force or reset an existing iter0 is staged where it is (no run.json, no loop
    state: unchanged behaviour); when it resolves under a forbidden root, init is refused
    before anything is written."""
    rd = tmp_path / "run"
    rd.mkdir()
    os.symlink(forbidden / "sub", rd / "iter0")
    before, fbefore = _tree(rd), (_snapshot(forbidden), _tree(forbidden))
    with pytest.raises(PermissionError):
        RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    assert _tree(rd) == before and (_snapshot(forbidden), _tree(forbidden)) == fbefore


SOURCE_INSIDE = {                       # bins_src inside what init deletes: (path, force, reset)
    "final/bins": ("final/bins", True, True),
    "iter1/bins": ("iter1/bins", True, True),
    "iter0/bins": ("iter0/bins", True, False),      # force alone replaces iter0 (as before)
    "alias_of_final/bins": (None, True, True),      # a symlink outside the run to final/bins
}


@pytest.mark.parametrize("case", sorted(SOURCE_INSIDE))
def test_init_run_refuses_a_source_inside_what_it_deletes(tmp_path, case, stub_provenance):
    """Repair R1-F1: a bins_src that lies in a leftover the reset deletes, or in the iter0 that
    force replaces, is refused before anything changes (before the repair the source was deleted
    first and nothing was staged; staging it first would leave run.json naming a deleted
    source)."""
    rd = tmp_path / "run"
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    where, force, reset = SOURCE_INSIDE[case]
    if reset:
        for make in LOOP_STATE.values():
            make(rd)
        _write(rd / "final" / "bins" / "S1__concoct.bin.090.fa",
               ">S1__concoct.bin.090|k141_7\nTT\n")
    if where:
        src = str(rd / where)
    else:
        src = str(tmp_path / "alias")
        os.symlink(rd / "final" / "bins", src)
    before, tree = _snapshot(rd), _tree(rd)
    with pytest.raises(ValueError) as ei:
        RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": src}, force=force, reset=reset)
    assert "bins_src" in str(ei.value)
    assert _snapshot(rd) == before and _tree(rd) == tree


def test_init_run_reset_judges_a_source_through_a_symlinked_leftover_by_the_link(
        tmp_path, stub_provenance):
    """A symlinked leftover is only unlinked: a bins_src reached through the link is refused
    (the path run.json would name is gone after the reset); the link's target, given directly,
    is staged and survives."""
    rd = tmp_path / "run"
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    elsewhere = tmp_path / "elsewhere"
    _write(elsewhere / "bins" / "b9.fa", ">c9\nACGT\n")
    os.symlink(elsewhere, rd / "final")
    LOOP_STATE["refine_state.json"](rd)
    before, tree = _snapshot(rd), _tree(rd)
    with pytest.raises(ValueError):
        RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": str(rd / "final" / "bins")},
                    force=True, reset=True)
    assert _snapshot(rd) == before and _tree(rd) == tree
    run = RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": str(elsewhere / "bins")},
                      force=True, reset=True)
    assert sorted(run["mags"]) == ["S1__b9"] and not os.path.lexists(rd / "final")
    assert (elsewhere / "bins" / "b9.fa").read_text() == ">c9\nACGT\n"


def _later(rd, name):
    """What a stage after the refine loop leaves: its directory, or the driver's pipeline.json
    recording every stage done."""
    if name == "pipeline.json":
        from mag_pipeline import pipeline as PL
        st = {"run_dir": str(rd), "attempts": [], "runs": [],
              "stages": {s: {"status": "done", "exit": 0} for s in ("init",) + PL.STAGES}}
        _write(rd / "pipeline.json", json.dumps(st))
    else:
        _write(rd / name / "summary.json", '{"old_run": true}\n')


LATER = ["recruit", "fragments", "clusters", "pipeline.json"]


@pytest.mark.parametrize("later", [[n] for n in LATER] + [LATER], ids="+".join)
def test_init_run_refuses_a_run_with_later_stages_outputs_and_changes_nothing(
        tmp_path, later, stub_provenance):
    """Repair R1-F0: a reset deletes only the loop's state (decision for items 7/53), so a run
    dir that went through the stages after the loop (recruit/, fragments/, clusters/, or a
    pipeline.json recording them done: the driver would skip them after the reset) is refused,
    reset or not, and left as it was."""
    rd = tmp_path / "run"
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    for make in LOOP_STATE.values():
        make(rd)
    for name in later:
        _later(rd, name)
    _write(tmp_path / "src2" / "other.fa", ">z\nACG\n")
    before, tree = _snapshot(rd), _tree(rd)
    with pytest.raises(FileExistsError) as ei:
        RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": str(tmp_path / "src2")},
                    force=True, reset=True)
    for name in later:
        assert name in str(ei.value)
    assert "clone-run" in str(ei.value)
    assert _snapshot(rd) == before and _tree(rd) == tree


def test_init_run_by_the_driver_proceeds_under_its_own_pipeline_json(tmp_path,
                                                                    stub_provenance):
    """The driver saves pipeline.json (its init record 'running') and opens logs/init.log
    before it spawns init: no later stage's output, so init proceeds and leaves both alone."""
    rd = tmp_path / "run"
    st = {"run_dir": str(rd), "attempts": [],
          "runs": [{"argv": ["pipeline", "run"], "plan": [["init", "run"], ["refine", "run"]]}],
          "stages": {"init": {"argv": ["init", "--run-dir", str(rd)], "status": "running",
                              "exit": None}}}
    _write(rd / "pipeline.json", json.dumps(st))
    _write(rd / "logs" / "init.log", "[pipeline] $ python -m mag_pipeline init\n")
    before = _snapshot(rd)
    run = RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    assert run["n_mags"] == 3
    assert {p: b for p, b in _snapshot(rd).items() if p in before} == before


def test_init_run_reset_proceeds_when_pipeline_json_records_no_later_stage_done(
        tmp_path, stub_provenance):
    """Only a stage pipeline.json records as done is skipped by the driver: a refine attempt
    that failed (its loop state is what the reset deletes) does not block a reset."""
    rd = tmp_path / "run"
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")})
    for make in LOOP_STATE.values():
        make(rd)
    _write(rd / "pipeline.json", json.dumps(
        {"run_dir": str(rd), "attempts": [], "stages": {"init": {"status": "done"},
                                                        "refine": {"status": "failed"}}}))
    before = (rd / "pipeline.json").read_text()
    _write(tmp_path / "src2" / "other.fa", ">z\nACG\n")
    RU.init_run(str(rd), {"sample": SAMPLE, "bins_src": str(tmp_path / "src2")},
                force=True, reset=True)
    assert (rd / "pipeline.json").read_text() == before
    assert RU.loop_state(str(rd)) == [] and RU.list_mags(RU.bins_dir(str(rd), 0)) == ["S1__other"]


def test_later_stage_names_are_the_drivers():
    """runs names the driver's files without importing it (pipeline sits on top of the
    package): its pipeline.json, and one directory per top-level output of the stages after the
    loop that is not under final/ (the loop's own state)."""
    from mag_pipeline import pipeline as PL
    assert RU.PIPELINE_JSON == PL.PIPELINE_JSON
    tops = {o.split("/")[0] for s in PL.STAGES for o in PL.OUTPUTS[s]}
    assert tops == {"final"} | set(RU.LATER_STAGE_DIRS)


def test_init_run_refusals_name_only_options_the_init_cli_has(tmp_path, stub_provenance):
    """Repair R0-F2/R1-F2: a refusal's remedy must work as written, so every --option it names
    is one of the `init` subcommand's (synth.add_cli)."""
    import argparse
    from mag_pipeline import synth as SY
    sub = argparse.ArgumentParser().add_subparsers()
    SY.add_cli(sub)
    opts = {o for a in sub.choices["init"]._actions for o in a.option_strings}
    rd = tmp_path / "run"
    inputs = {"sample": SAMPLE, "bins_src": _src_bins(tmp_path / "src")}
    RU.init_run(str(rd), inputs)
    for make in LOOP_STATE.values():
        make(rd)
    def lacking(msg):
        return sorted(set(re.findall(r"(?<![\w-])--[a-z][a-z-]*", msg)) - opts)
    with pytest.raises(FileExistsError) as ei:           # the loop's state, force alone
        RU.init_run(str(rd), inputs, force=True)
    assert lacking(str(ei.value)) == [], str(ei.value)
    _later(rd, "recruit")
    with pytest.raises(FileExistsError) as ei:           # a later stage's output, with reset
        RU.init_run(str(rd), inputs, force=True, reset=True)
    assert lacking(str(ei.value)) == [], str(ei.value)


def _init_cli(*argv):
    """`python -m mag_pipeline init ARGV`: synth.add_cli's init subcommand, parsed and run (only
    synth's parsers: the package CLI would import every stage module)."""
    import argparse
    from mag_pipeline import synth as SY
    ap = argparse.ArgumentParser()
    SY.add_cli(ap.add_subparsers(dest="cmd", required=True))
    a = ap.parse_args(["init", *argv])
    return a.fn(a)


def test_init_cli_reset_runs_the_remedy_its_refusals_name(tmp_path, stub_provenance):
    """`init --reset` passes reset=True to runs.init_run; without --force it still refuses an
    existing run.json. The loop-state refusal names the CLI remedy that fits the run dir,
    `init --force --reset` with a run.json and `init --reset` without one, and that command,
    run as written, deletes the loop's state and replaces iter0."""
    rd = tmp_path / "run"
    first = ["--run-dir", str(rd), "--sample", SAMPLE, "--bins-src", _src_bins(tmp_path / "src")]
    _init_cli(*first)
    for make in LOOP_STATE.values():
        make(rd)
    _write(tmp_path / "src2" / "other.fa", ">z\nACG\n")
    second = ["--run-dir", str(rd), "--sample", SAMPLE, "--bins-src", str(tmp_path / "src2")]
    before, tree = _snapshot(rd), _tree(rd)
    with pytest.raises(FileExistsError) as ei:          # --reset does not lift the run.json check
        _init_cli(*second, "--reset")
    assert "run.json exists" in str(ei.value)
    with pytest.raises(FileExistsError) as ei:          # --force alone: the loop's state
        _init_cli(*second, "--force")
    assert "`init --force --reset`" in str(ei.value)
    assert _snapshot(rd) == before and _tree(rd) == tree
    _init_cli(*second, "--force", "--reset")
    assert RU.loop_state(str(rd)) == [] and sorted(os.listdir(rd)) == ["iter0", "run.json"]
    assert RU.list_mags(RU.bins_dir(str(rd), 0)) == ["S1__other"]
    # without run.json (removed by hand) the remedy is `init --reset`; --force is not named
    for make in LOOP_STATE.values():
        make(rd)
    os.remove(rd / "run.json")
    before, tree = _snapshot(rd), _tree(rd)
    with pytest.raises(FileExistsError) as ei:
        _init_cli(*first)
    assert "`init --reset`" in str(ei.value) and "--force" not in str(ei.value)
    assert _snapshot(rd) == before and _tree(rd) == tree
    _init_cli(*first, "--reset")
    assert RU.loop_state(str(rd)) == [] and sorted(os.listdir(rd)) == ["iter0", "run.json"]
    assert sorted(RU.load_run(str(rd))["mags"]) == RU.list_mags(RU.bins_dir(str(rd), 0)) == [
        "S1__concoct.bin.090", "S1__maxbin2.Bin.033", "S1__metabat2.bin.004"]


def test_init_cli_run_json_refusal_names_the_remedy_that_fits_the_run_dir(tmp_path,
                                                                           stub_provenance):
    """Repair R1/R2 (nit): `init` without --force on a run dir with run.json is refused with
    the init command that re-initialises the run dir as it is, followed by its runs.init_run
    form: `init --force`, or `init --force --reset` when a refine loop's state is there, and
    that command, run as written, works. With outputs of the stages after the loop no init
    command is named (init refuses them with --force --reset too), only a new run dir or
    `clone-run`. Each refusal names only options of the init CLI and leaves the run dir as it
    was."""
    import argparse
    from mag_pipeline import synth as SY
    sub = argparse.ArgumentParser().add_subparsers()
    SY.add_cli(sub)
    opts = {o for a in sub.choices["init"]._actions for o in a.option_strings}
    rd = tmp_path / "run"

    def refused(*argv):
        before, tree = _snapshot(rd), _tree(rd)
        with pytest.raises(FileExistsError) as ei:
            _init_cli(*argv)
        msg = str(ei.value)
        assert "run.json exists" in msg, msg
        assert set(re.findall(r"(?<![\w-])--[a-z][a-z-]*", msg)) <= opts, msg
        assert _snapshot(rd) == before and _tree(rd) == tree
        return msg
    first = ["--run-dir", str(rd), "--sample", SAMPLE, "--bins-src", _src_bins(tmp_path / "src")]
    _write(tmp_path / "src2" / "other.fa", ">z\nACG\n")
    second = ["--run-dir", str(rd), "--sample", SAMPLE, "--bins-src", str(tmp_path / "src2")]
    _init_cli(*first)
    msg = refused(*second)                                  # run.json and iter0 only
    assert "use `init --force` (runs.init_run(..., force=True))" in msg and "--reset" not in msg
    _init_cli(*second, "--force")
    assert RU.list_mags(RU.bins_dir(str(rd), 0)) == ["S1__other"]
    for make in LOOP_STATE.values():                        # and a refine loop's state
        make(rd)
    for argv in (second, [*second, "--reset"]):
        msg = refused(*argv)
        assert "use `init --force --reset` (runs.init_run(..., force=True, reset=True))" in msg
    _init_cli(*first, "--force", "--reset")
    assert RU.loop_state(str(rd)) == [] and sorted(os.listdir(rd)) == ["iter0", "run.json"]
    assert len(RU.list_mags(RU.bins_dir(str(rd), 0))) == 3
    for make in LOOP_STATE.values():                        # and a later stage's outputs
        make(rd)
    _later(rd, "recruit")
    for argv in (second, [*second, "--reset"]):
        msg = refused(*argv)
        assert "recruit/" in msg and "`clone-run`" in msg, msg
        assert "`init" not in msg and "--force" not in msg, msg
    with pytest.raises(FileExistsError, match="clone-run"):    # no init command would work
        _init_cli(*second, "--force", "--reset")


def test_run_state_is_the_file_refine_resumes():
    """loop_state() looks for refine's state file under runs' own name for it (refine imports
    runs, not the reverse), so the two names are pinned equal here."""
    from mag_pipeline import refine as RF
    assert RU.RUN_STATE == RF.STATE


@pytest.mark.parametrize("inputs", [{"bins_src": "x"}, {"sample": SAMPLE},
                                    {"sample": "", "bins_src": "x"}])
def test_init_run_requires_sample_and_bins_src(tmp_path, inputs):
    with pytest.raises(ValueError):
        RU.init_run(str(tmp_path / "run"), inputs)
    assert not (tmp_path / "run").exists()


def test_init_run_refuses_forbidden_run_dir(tmp_path, forbidden, stub_provenance):
    src = _src_bins(tmp_path / "src")
    with pytest.raises(PermissionError):
        RU.init_run(str(forbidden / "newrun"), {"sample": SAMPLE, "bins_src": src})
    assert not (forbidden / "newrun" / "run.json").exists()
    assert not [p for p in _tree(forbidden) if p.endswith((".fa", ".tsv", ".json"))]


def test_init_run_refused_creates_nothing(tmp_path, forbidden, stub_provenance):
    src = _src_bins(tmp_path / "src")
    before = _tree(forbidden)
    with contextlib.suppress(PermissionError):
        RU.init_run(str(forbidden / "newrun"), {"sample": SAMPLE, "bins_src": src})
    assert _tree(forbidden) == before


def _dir_input(d):
    """A directory input shaped like the pilot's depth_dir / baseline_qc_dir."""
    _write(d / "b1.fa", ">c\nACGT\n")                                     # a bin FASTA
    _write(d / "R2A_B_H2O.d1000.txt", "contigName\tR2A_B_H2O.bam\nNODE_1\t3.0\n")
    _write(d / "checkm1" / "qa.tsv", "Bin Id\tCompleteness\nb1\t90.0\n")    # 1 level down
    _write(d / "checkm1" / "out" / "lineage.ms", "x\n")                   # 2 levels down
    _write(d / "checkm1" / "out" / "storage" / "deep.txt", "x\n")         # 3 levels: out
    return d


def test_stamp_of_a_directory_input_covers_its_other_files(tmp_path):
    """Item 54: a directory input's non-FASTA files (depth tables, checkm1/qa.tsv) are stamped,
    by relative path, at most 2 levels down; its FASTA stamp is unchanged."""
    d = _dir_input(tmp_path / "in")
    st = RU._stamp(str(d))
    assert st["path"] == str(d) and st["n_files"] == 1 and set(st["files"]) == {"b1.fa"}
    assert st["files"]["b1.fa"] == _sha256(d / "b1.fa")
    assert set(st["other_files"]) == {"R2A_B_H2O.d1000.txt", "checkm1/qa.tsv",
                                      "checkm1/out/lineage.ms"}
    assert st["n_other_files"] == 3 and st["truncated"] is False
    qa = d / "checkm1" / "qa.tsv"
    assert st["other_files"]["checkm1/qa.tsv"] == {
        "size": os.path.getsize(qa), "mtime_ns": os.stat(qa).st_mtime_ns, "sha256": _sha256(qa)}


def test_stamp_of_a_directory_input_big_files_and_truncation(tmp_path, monkeypatch):
    d = _dir_input(tmp_path / "in")
    monkeypatch.setattr(RU, "DIR_HASH_MAX", 10)               # above it: size + mtime only
    st = RU._stamp(str(d))
    assert st["other_files"]["checkm1/qa.tsv"]["sha256"] is None
    assert st["other_files"]["checkm1/out/lineage.ms"]["sha256"] == _sha256(
        d / "checkm1" / "out" / "lineage.ms")
    monkeypatch.setattr(RU, "DIR_STAMP_MAX_FILES", 2)
    st = RU._stamp(str(d))
    assert st["truncated"] is True and st["n_other_files"] == 2
    assert list(st["other_files"]) == ["R2A_B_H2O.d1000.txt", "checkm1/qa.tsv"]   # sorted walk


def test_init_run_stamps_the_files_of_directory_inputs(tmp_path, stub_provenance):
    d = _dir_input(tmp_path / "depth")
    run = RU.init_run(str(tmp_path / "run"), {"sample": SAMPLE,
                                              "bins_src": _src_bins(tmp_path / "src"),
                                              "depth_dir": str(d), "own_library": "R2A_B_H2O"})
    st = run["input_stamps"]["depth_dir"]
    assert st["other_files"]["R2A_B_H2O.d1000.txt"]["sha256"] == _sha256(
        d / "R2A_B_H2O.d1000.txt")
    assert run["input_stamps"]["bins_src"]["n_files"] == 3      # FASTAs only, as before
    assert set(run["input_stamps"]["bins_src"]["other_files"]) == {".hidden.fa", "README.txt"}


def test_iter_dir_is_absolute(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    d = RU.iter_dir(os.path.join("runs", "r1"), 3)
    assert os.path.isabs(d)
    assert d == os.path.join(os.getcwd(), "runs", "r1", "iter3")
    assert RU.iter_dir(str(tmp_path) + os.sep, 0) == os.path.join(str(tmp_path), "iter0")
    assert RU.bins_dir(os.path.join("runs", "r1"), 3) == os.path.join(d, "bins")


# ====================================================================== runs: pilot fixtures
def test_stage_bins_and_membership_reproduce_pilot_iteration_0(tmp_path):
    src_copy, pilot_bin, pilot_mem = _pilot_copy(tmp_path, SOURCE_BIN, PILOT_BIN,
                                                 PILOT_MEMBERSHIP)
    src = tmp_path / "src"
    src.mkdir()
    shutil.move(src_copy, src / "maxbin2.Bin.005.fa")
    mag = "R2A_B_H2O__maxbin2.Bin.005"
    staged = RU.stage_bins(str(src), "R2A_B_H2O", str(tmp_path / "bins"))
    assert list(C.read_fasta(str(tmp_path / "bins" / f"{mag}.fa"))) == list(
        C.read_fasta(pilot_bin))
    RU.write_membership(str(tmp_path / "bins"), str(tmp_path / "membership.tsv"))
    pilot_rows = [r for r in C.read_tsv(pilot_mem) if r["mag"] == mag]
    assert C.read_tsv(str(tmp_path / "membership.tsv")) == pilot_rows
    assert staged[mag] == (len(pilot_rows), sum(int(r["length"]) for r in pilot_rows))


# ======================================================================== refs: fixture records
LINEAGES = {
    "anchor": "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Flavobacteriales;"
              "f__Schleiferiaceae;g__UBA10364;s__UBA10364 sp038143125",
    "same_genus": "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Flavobacteriales;"
                  "f__Schleiferiaceae;g__UBA10364;s__UBA10364 sp000000001",
    "same_family": "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Flavobacteriales;"
                   "f__Schleiferiaceae;g__UBA9999;s__UBA9999 sp000000002",
    "same_order": "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Flavobacteriales;"
                  "f__Flavobacteriaceae;g__Flavobacterium;s__Flavobacterium aquatile",
    "same_class": "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;"
                  "f__Bacteroidaceae;g__Bacteroides;s__Bacteroides fragilis",
    "same_phylum": "d__Bacteria;p__Bacteroidota;c__Rhodothermia;o__Rhodothermales;"
                   "f__Salinibacteraceae;g__Salinibacter;s__Salinibacter ruber",
    "same_domain": "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;"
                   "f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli",
    "other_domain": "d__Archaea;p__Halobacteriota;c__Halobacteria;o__Halobacteriales;"
                    "f__Haloferacaceae;g__Haloquadratum;s__Haloquadratum walsbyi",
}
MAG_BP = 1_000_000


def skani_hit(acc, ani, af_query, *, lineage=LINEAGES["anchor"], af_ref=20.0,
              ref_name="JAYQLJ010000001.1 MAG: bacterium contig_1, whole genome shotgun",
              mlen=MAG_BP, min_af_select=15.0):
    """One hit exactly as mag_skani_hits.cmd_search writes it into a record's top20."""
    ranks = MSH.split_lineage(lineage)
    return dict(
        rank=0, identity=round(ani / 100.0, 4), align_score=ani,
        aligned_len=int(round(af_query / 100.0 * mlen)),
        edlib_identity=None, edlib_distance=None, n_matches=None, md5=None, feature_id=None,
        taxon_id=None, genome_id=acc,
        organism=ranks["species"] or ranks["genus"] or ref_name.split(",")[0],
        lineage=MSH.compat_lineage(ranks),
        ani=ani, af_ref=af_ref, af_query=af_query, af_pass=af_query >= min_af_select,
        ref_file=f"/db/gtdb_genomes_reps_r226/database/{acc}_genomic.fna.gz",
        ref_name=ref_name, lineage_gtdb=lineage)


def skani_record(hits, *, mlen=MAG_BP, n_contigs=40, min_af_select=15.0):
    """A mag_skani_hits search record (cmd_search's shape and best-hit rule) over `hits`."""
    hits = sorted(hits, key=lambda h: -h["ani"])
    for i, h in enumerate(hits, 1):
        h["rank"] = i
    pool = [dict(ani=h["ani"], af_query=h["af_query"], af_ref=h["af_ref"],
                 ref_id=h["genome_id"], _dbword="GTDB") for h in hits]
    b = MSH.best_hit(pool, min_af_select) if pool else None
    ani_class, interp = MSH.classify(b or {}, len(hits), min_af_select)
    return dict(
        asv_len=mlen, mag_len=mlen, n_contigs=n_contigs,
        best_identity=round(b["ani"] / 100.0, 4) if (b and b["af_pass"]) else None,
        best_align_score=b["ani"] if b else None, best_ani=b["ani"] if b else None,
        best_af_query=b["af_query"] if b else None, best_af_ref=b["af_ref"] if b else None,
        best_ref=b["ref_id"] if b else None, af_pass=b["af_pass"] if b else False,
        ani_class=ani_class, novelty_interpretation=interp, midas_taxonomy=None,
        gtdbtk_taxonomy=None, gtdbtk_closest=None, db="gtdb_r226", n_hits=len(hits), top20=hits)


# reference_maps/gtdb_r226_acc_to_bvbrc.tsv.gz header (build_gtdb_bvbrc_map.py)
MAP_COLUMNS = (
    "gtdb_accession", "gtdb_genbank_accession", "acc_core", "gtdb_ncbi_taxid",
    "ncbi_genome_category", "bvbrc_genome_id", "bvbrc_assembly_accession", "match_type",
    "n_candidates", "candidates", "genome_status", "genome_quality", "bvbrc_taxon_id",
    "taxid_consistent", "cds", "in_pgfam_cache", "queried_at", "gtdb_genome_size",
    "bvbrc_genome_length", "length_ratio", "bvbrc_label_taxid_consistent",
    "rejected_candidates")


def map_row(acc, gid, taxid, match_type, bvbrc_taxid=""):
    row = dict.fromkeys(MAP_COLUMNS, "")
    row.update(gtdb_accession=acc, gtdb_genbank_accession=re.sub(r"^GCF_", "GCA_", acc),
               acc_core=acc[4:13], gtdb_ncbi_taxid=taxid, bvbrc_genome_id=gid,
               bvbrc_assembly_accession=acc if gid else "", match_type=match_type,
               n_candidates="1" if gid else "0", bvbrc_taxon_id=bvbrc_taxid)
    return row


A_OK, A_SWAP, A_LENREJ, A_DEPREC = ("GCA_000000001.1", "GCF_000000002.1", "GCA_000000003.1",
                                    "GCA_000000004.1")
A_BIOREJ, A_NOTAX, A_BIOS, A_NONNUM, A_ABSENT = ("GCA_000000005.1", "GCA_000000006.1",
                                                 "GCA_000000007.1", "GCA_000000008.1",
                                                 "GCA_000000009.1")
AMAP = {r["gtdb_accession"]: r for r in (
    map_row(A_OK, "1000.5", "1000", "exact", bvbrc_taxid="999"),   # BV-BRC taxid differs
    map_row(A_SWAP, "2000.7", "2000", "prefix_swap", bvbrc_taxid="2000"),
    map_row(A_LENREJ, "", "3000", "length_rejected"),
    map_row(A_DEPREC, "", "4000", "deprecated_only"),
    map_row(A_BIOREJ, "", "5000", "biosample_rejected"),
    map_row(A_NOTAX, "6000.1", "", "metadata_gca", bvbrc_taxid="6000"),
    map_row(A_BIOS, "7000.2", "7000", "biosample", bvbrc_taxid="7000"),
    map_row(A_NONNUM, "8000", "8000", "wildcard_core", bvbrc_taxid="8000"),  # not '\d+\.\d+'
)}                                                       # A_ABSENT is not in the map


def test_fixture_records_have_the_pilot_skani_record_shape(tmp_path):
    (raw_p,) = _pilot_copy(tmp_path, PILOT_RAW)
    raw = C.read_json(raw_p)
    pilot = next(r for r in raw.values() if r["top20"])
    mine = skani_record([skani_hit(A_OK, 98.0, 60.0)])
    assert set(mine) == set(pilot)
    assert set(mine["top20"][0]) == set(pilot["top20"][0])


# ============================================================================ refs: translation
def test_translate_record_maps_accessions_to_bvbrc_ids(tmp_path):
    rec = skani_record([skani_hit(A_OK, 98.0, 60.0), skani_hit(A_SWAP, 96.0, 40.0),
                        skani_hit(A_NOTAX, 90.0, 30.0)])
    t = R.translate_record(rec, AMAP)
    assert [h["genome_id"] for h in t["top20"]] == ["1000.5", "2000.7", "6000.1"]
    assert [h["gtdb_accession"] for h in t["top20"]] == [A_OK, A_SWAP, A_NOTAX]
    assert [h["bvbrc_match_type"] for h in t["top20"]] == ["exact", "prefix_swap",
                                                           "metadata_gca"]
    assert t["unmapped_hits"] == []


def test_translate_record_taxon_id_is_gtdb_ncbi_taxid_as_int():
    t = R.translate_record(skani_record([skani_hit(A_OK, 98.0, 60.0),
                                         skani_hit(A_NOTAX, 90.0, 30.0)]), AMAP)
    assert t["top20"][0]["taxon_id"] == 1000 and type(t["top20"][0]["taxon_id"]) is int
    assert t["top20"][1]["taxon_id"] is None                       # blank gtdb_ncbi_taxid


def test_translate_record_keeps_the_hit_fields():
    rec = skani_record([skani_hit(A_OK, 98.0, 60.0, lineage=LINEAGES["same_genus"])])
    orig = copy.deepcopy(rec["top20"][0])
    h = R.translate_record(rec, AMAP)["top20"][0]
    for k, v in orig.items():
        if k not in ("genome_id", "taxon_id", "rank"):
            assert h[k] == v, k
    assert set(h) == set(orig) | {"gtdb_accession", "bvbrc_match_type"}


def test_translate_record_drops_unusable_ids_with_their_match_type():
    rec = skani_record([skani_hit(A_OK, 97.0, 60.0), skani_hit(A_LENREJ, 96.5, 50.0),
                        skani_hit(A_DEPREC, 96.0, 50.0), skani_hit(A_BIOREJ, 95.5, 50.0),
                        skani_hit(A_ABSENT, 95.0, 50.0), skani_hit(A_NONNUM, 94.0, 50.0)])
    t = R.translate_record(rec, AMAP)
    assert [h["gtdb_accession"] for h in t["top20"]] == [A_OK]
    un = {u["gtdb_accession"]: u for u in t["unmapped_hits"]}
    assert list(un) == [A_LENREJ, A_DEPREC, A_BIOREJ, A_ABSENT, A_NONNUM]
    for acc, why in ((A_LENREJ, "length_rejected"), (A_DEPREC, "deprecated_only"),
                     (A_BIOREJ, "biosample_rejected"), (A_ABSENT, "not_in_map"),
                     (A_NONNUM, "wildcard_core")):
        assert why in un[acc].values(), acc


def test_translate_record_unmapped_hits_carry_their_match_type():
    """DESIGN 3.2: ids not matching ^\\d+\\.\\d+$ are dropped to unmapped_hits (with
    match_type); an accession absent from the map has match_type 'not_in_map'."""
    rec = skani_record([skani_hit(A_OK, 97.0, 60.0), skani_hit(A_LENREJ, 96.5, 50.0),
                        skani_hit(A_ABSENT, 95.0, 50.0), skani_hit(A_NONNUM, 94.0, 50.0)])
    un = {u["gtdb_accession"]: u for u in R.translate_record(rec, AMAP)["unmapped_hits"]}
    assert {acc: u["match_type"] for acc, u in un.items()} == {
        A_LENREJ: "length_rejected", A_ABSENT: "not_in_map", A_NONNUM: "wildcard_core"}
    for u in un.values():
        assert {"gtdb_accession", "identity", "af_query", "organism", "match_type"} <= set(u)


def test_translate_record_renumbers_ranks_over_kept_hits():
    rec = skani_record([skani_hit(A_LENREJ, 99.0, 50.0), skani_hit(A_OK, 98.0, 50.0),
                        skani_hit(A_DEPREC, 97.0, 50.0), skani_hit(A_SWAP, 96.0, 50.0),
                        skani_hit(A_BIOS, 95.0, 50.0)])
    t = R.translate_record(rec, AMAP)
    assert [(h["rank"], h["gtdb_accession"]) for h in t["top20"]] == [
        (1, A_OK), (2, A_SWAP), (3, A_BIOS)]


def test_translate_record_does_not_mutate_its_input():
    rec = skani_record([skani_hit(A_LENREJ, 99.0, 50.0), skani_hit(A_OK, 98.0, 50.0)])
    before = copy.deepcopy(rec)
    R.translate_record(rec, AMAP)
    assert rec == before


def test_translate_record_keeps_record_fields_and_adds_translation_fields():
    rec = skani_record([skani_hit(A_OK, 98.0, 60.0)])
    t = R.translate_record(rec, AMAP)
    for k in ("asv_len", "mag_len", "n_contigs", "ani_class", "db", "best_ani", "af_pass"):
        assert t[k] == rec[k]
    assert {"unmapped_hits", "best_identity_search", "translation_flags"} <= set(t)


def test_best_identity_recomputed_over_kept_hits_and_flagged():
    rec = skani_record([skani_hit(A_LENREJ, 99.0, 60.0), skani_hit(A_OK, 97.0, 50.0)])
    assert rec["best_identity"] == 0.99
    t = R.translate_record(rec, AMAP)
    assert t["best_identity"] == 0.97
    assert t["best_identity_search"] == 0.99
    assert t["translation_flags"] == ["best_hit_unmapped"]


def test_best_identity_is_af_aware():
    rec = skani_record([skani_hit(A_OK, 98.5, 10.0), skani_hit(A_SWAP, 96.0, 40.0)])
    t = R.translate_record(rec, AMAP)
    assert t["best_identity"] == 0.96                 # the 98.5% hit covers only 10% of the MAG
    assert t["best_identity"] == rec["best_identity"] and t["translation_flags"] == []


def test_best_identity_af_query_exactly_15_passes():
    t = R.translate_record(skani_record([skani_hit(A_OK, 98.0, 15.0),
                                         skani_hit(A_SWAP, 96.0, 40.0)]), AMAP)
    assert t["best_identity"] == 0.98


def test_best_identity_none_when_no_kept_hit_passes_af_flags_a_mapped_loss():
    rec = skani_record([skani_hit(A_LENREJ, 97.0, 50.0), skani_hit(A_OK, 96.0, 10.0)])
    t = R.translate_record(rec, AMAP)
    assert t["best_identity"] is None and t["best_identity_search"] == 0.97
    assert t["translation_flags"] == ["best_hit_unmapped"]


def test_low_af_unresolved_record_is_not_flagged():
    rec = skani_record([skani_hit(A_LENREJ, 97.0, 8.0), skani_hit(A_OK, 96.0, 10.0)])
    assert rec["ani_class"] == "low_AF_unresolved" and rec["best_identity"] is None
    t = R.translate_record(rec, AMAP)
    assert t["best_identity"] is None and t["best_identity_search"] is None
    assert t["translation_flags"] == []


def test_record_without_hits():
    rec = skani_record([])
    t = R.translate_record(rec, AMAP)
    assert t["top20"] == [] and t["unmapped_hits"] == [] and t["best_identity"] is None
    assert t["translation_flags"] == []


@pytest.mark.parametrize("search_ani,flagged", [(95.84, True), (95.82, False), (95.33, False)])
def test_best_hit_unmapped_band(search_ani, flagged):
    rec = skani_record([skani_hit(A_LENREJ, search_ani, 50.0), skani_hit(A_OK, 95.33, 50.0)])
    t = R.translate_record(rec, AMAP)
    assert ("best_hit_unmapped" in t["translation_flags"]) is flagged


def test_best_hit_unmapped_not_flagged_at_exactly_the_band():
    rec = skani_record([skani_hit(A_LENREJ, 95.83, 50.0), skani_hit(A_OK, 95.33, 50.0)])
    t = R.translate_record(rec, AMAP)
    assert t["translation_flags"] == []


def test_translate_hits_records_and_stats():
    hits = {
        "S1__a": skani_record([skani_hit(A_OK, 98.0, 60.0), skani_hit(A_LENREJ, 97.0, 50.0)]),
        "S1__b": skani_record([skani_hit(A_DEPREC, 99.0, 70.0), skani_hit(A_SWAP, 95.0, 40.0)]),
        "S1__c": skani_record([]),
    }
    before = copy.deepcopy(hits)
    out, stats = R.translate_hits(hits, AMAP)
    assert hits == before
    assert set(out) == set(hits)
    for m in hits:
        assert out[m] == R.translate_record(hits[m], AMAP)
    assert stats["hits_kept"] == 2 and stats["hits_unmapped"] == 2
    assert stats["mags_best_hit_unmapped"] == ["S1__b"]


def test_translate_hits_explicit_map_never_loads_the_default(monkeypatch):
    def boom(*_a, **_k):
        raise AssertionError("acc_map() called although a map was given")
    monkeypatch.setattr(R, "acc_map", boom)
    out, stats = R.translate_hits({"S1__a": skani_record([skani_hit(A_OK, 97.0, 50.0)])}, {})
    assert out["S1__a"]["top20"] == []
    assert [u["gtdb_accession"] for u in out["S1__a"]["unmapped_hits"]] == [A_OK]
    assert "not_in_map" in out["S1__a"]["unmapped_hits"][0].values()
    assert stats["hits_kept"] == 0 and stats["hits_unmapped"] == 1


def test_translate_hits_default_map_comes_from_acc_map(monkeypatch):
    calls = []
    monkeypatch.setattr(R, "acc_map", lambda *a, **k: calls.append(a) or AMAP)
    out, stats = R.translate_hits({"S1__a": skani_record([skani_hit(A_OK, 97.0, 50.0)])})
    assert calls == [()]
    assert out["S1__a"]["top20"][0]["genome_id"] == "1000.5"


def test_translate_record_reproduces_pilot_hits_mapped(tmp_path):
    raw_p, mapped_p = _pilot_copy(tmp_path, PILOT_RAW, PILOT_MAPPED)
    raw, mapped = C.read_json(raw_p), C.read_json(mapped_p)
    amap = {}
    for rec in mapped.values():
        for h in rec["top20"]:
            amap[h["gtdb_accession"]] = {
                "bvbrc_genome_id": h["genome_id"], "match_type": h["bvbrc_match_type"],
                "gtdb_ncbi_taxid": "" if h["taxon_id"] is None else str(h["taxon_id"])}
    checked = 0
    for mag, rec in raw.items():
        if mag in mapped and not mapped[mag].get("unmapped_hits"):
            assert R.translate_record(rec, amap) == mapped[mag], mag
            checked += 1
    assert checked > 0


# ============================================================================ refs: acc_map
@pytest.fixture
def acc_map_cache():
    R.acc_map.cache_clear()
    yield
    R.acc_map.cache_clear()


def _write_map(path, rows):
    with gzip.open(path, "wt") as fh:
        fh.write("\t".join(MAP_COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(r[c] for c in MAP_COLUMNS) + "\n")
    return str(path)


def test_acc_map_loads_a_tiny_map_and_caches_it(tmp_path, monkeypatch, acc_map_cache):
    p = _write_map(tmp_path / "map.tsv.gz", AMAP.values())
    calls = []
    real = MSH.load_acc_map
    monkeypatch.setattr(MSH, "load_acc_map", lambda path: calls.append(path) or real(path))
    m = R.acc_map(p)
    assert set(m) == set(AMAP)
    assert m[A_OK]["bvbrc_genome_id"] == "1000.5" and m[A_LENREJ]["bvbrc_genome_id"] == ""
    assert R.acc_map(p) is m and calls == [p]
    # the loaded (all-string) map drives a translation end to end
    out, stats = R.translate_hits({"S1__a": skani_record([skani_hit(A_OK, 98.0, 60.0),
                                                          skani_hit(A_LENREJ, 97.0, 50.0)])}, m)
    assert out["S1__a"]["top20"][0]["genome_id"] == "1000.5"
    assert out["S1__a"]["top20"][0]["taxon_id"] == 1000
    assert stats["hits_kept"] == 1 and stats["hits_unmapped"] == 1


# ============================================================================ refs: shared_rank
@pytest.mark.parametrize("other,expected", [
    ("anchor", "species"), ("same_genus", "genus"), ("same_family", "family"),
    ("same_order", "order"), ("same_class", "class"), ("same_phylum", "phylum"),
    ("same_domain", "domain"), ("other_domain", None)])
def test_shared_rank_is_the_deepest_common_rank(other, expected):
    a, b = MSH.split_lineage(LINEAGES["anchor"]), MSH.split_lineage(LINEAGES[other])
    assert R.shared_rank(a, b) == expected
    assert R.shared_rank(b, a) == expected


@pytest.mark.parametrize("unknown", [None, {}])
def test_shared_rank_unknown_lineage_is_none(unknown):
    assert R.shared_rank(MSH.split_lineage(LINEAGES["anchor"]), unknown) is None
    assert R.shared_rank(unknown, unknown) is None


def test_shared_rank_blank_rank_is_not_agreement():
    a = MSH.split_lineage("d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Flavobacteriales;"
                          "f__Schleiferiaceae;g__UBA10364;s__")
    assert R.shared_rank(a, a) == "genus"


def test_shared_rank_on_translated_hit_lineages():
    t = R.translate_record(skani_record([
        skani_hit(A_OK, 98.0, 60.0), skani_hit(A_SWAP, 90.0, 30.0,
                                                lineage=LINEAGES["same_family"])]), AMAP)
    h1, h2 = t["top20"]
    assert R.shared_rank(MSH.split_lineage(h1["lineage_gtdb"]),
                         MSH.split_lineage(h2["lineage_gtdb"])) == "family"


def test_gtdb_lineage_with_a_fake_taxonomy(monkeypatch):
    monkeypatch.setattr(R, "_gtdb_tax", lambda: {"GCA_038143125.1": LINEAGES["anchor"]})
    lin = R.gtdb_lineage("GCA_038143125.1")
    assert lin["domain"] == "Bacteria" and lin["genus"] == "UBA10364"
    assert lin["species"] == "UBA10364 sp038143125"
    assert R.gtdb_lineage("GCA_000000000.1") == {}


# ===================================================================== refs: reference DNA store
@pytest.fixture
def ref_store(tmp_path, monkeypatch):
    """C.REF_CONTIGS in tmp_path and a fake prefetch_gene_families (no BV-BRC call)."""
    store = tmp_path / "ref_contigs"
    monkeypatch.setattr(C, "REF_CONTIGS", str(store))
    rows = {
        "1000.5": [
            {"sequence_id": "1000.5.con.0001", "accession": "NZ_CP000001.1",
             "sequence": "acgtacgtnn"},
            {"sequence_id": "1000.5.con.0002", "accession": "NZ_CP000002.1", "sequence": "GGGCCC"},
            {"sequence_id": "1000.5.con.0003", "accession": None, "sequence": "ttaa"}],
        "2000.7": [],
    }
    calls = []

    def fetch(gid, fields=("accession", "sequence"), **_kw):
        calls.append(gid)
        if gid == "3000.1":
            raise RuntimeError("BV-BRC unreachable")
        return copy.deepcopy(rows.get(gid, []))
    fake = types.ModuleType("prefetch_gene_families")
    fake.fetch_genome_sequence_rows = fetch
    monkeypatch.setitem(sys.modules, "prefetch_gene_families", fake)
    return store, calls


def test_ensure_genome_refused_cache_creates_nothing(tmp_path, forbidden, monkeypatch):
    """Same order as stage_bins/carry_forward (item 0): the write is checked before the
    genome cache directory is created."""
    shared = tmp_path / "shared"
    _write(shared / "1000.5.json", "{}\n")
    monkeypatch.setattr(C, "SHARED_GENOME_CACHE", str(shared))
    monkeypatch.setattr(C, "GENOME_CACHE", str(forbidden / "cache" / "genomes"))
    before = _tree(forbidden)
    with contextlib.suppress(PermissionError):
        R.ensure_genome("1000.5")
    assert _tree(forbidden) == before


def test_ensure_ref_contig_fetches_names_contigs_and_writes_sidecar(ref_store):
    store, calls = ref_store
    p = R.ensure_ref_contig("1000.5")
    assert p == str(store / "1000.5.fna") == R.ref_contigs_path("1000.5")
    recs = list(C.read_fasta(p))
    assert [n for n, _, _ in recs] == ["1000.5|NZ_CP000001.1", "1000.5|NZ_CP000002.1",
                                       "1000.5|1000.5.con.0003"]     # sequence_id fallback
    assert [s for _, _, s in recs] == ["ACGTACGTNN", "GGGCCC", "TTAA"]
    side = C.read_json(str(store / "1000.5.json"))
    assert side["genome_id"] == "1000.5" and side["n_contigs"] == 3 and side["bp"] == 20
    assert side["sha256"] == _sha256(p)
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2} \S+", side["fetched"])
    assert calls == ["1000.5"]


def test_ensure_ref_contig_reuses_the_store(ref_store):
    store, calls = ref_store
    assert R.ensure_ref_contig("1000.5") == R.ensure_ref_contig("1000.5")
    assert calls == ["1000.5"]


def test_ensure_ref_contig_backfills_a_missing_sidecar_without_fetching(ref_store):
    store, calls = ref_store
    fna = _write(store / "4000.2.fna", ">4000.2|NZ_X.1\nACGT\n>4000.2|NZ_Y.1\nGG\n")
    assert R.ensure_ref_contig("4000.2") == fna
    side = C.read_json(str(store / "4000.2.json"))
    assert calls == []
    assert side["genome_id"] == "4000.2" and side["n_contigs"] == 2 and side["bp"] == 6
    assert side["sha256"] == _sha256(fna) and side["fetched"] is None


@pytest.mark.parametrize("gid", ["GCA_000000001.1", "1000", "abc.1", "1000.5.1", "", " 1000.5"])
def test_ensure_ref_contig_rejects_non_bvbrc_ids(ref_store, gid):
    store, calls = ref_store
    with pytest.raises(ValueError):
        R.ensure_ref_contig(gid)
    assert calls == [] and not store.exists()


@pytest.mark.parametrize("gid,exc", [("2000.7", RuntimeError), ("3000.1", RuntimeError)])
def test_ensure_ref_contig_failed_fetch_writes_nothing(ref_store, gid, exc):
    store, calls = ref_store
    with pytest.raises(exc):
        R.ensure_ref_contig(gid)
    assert calls == [gid]
    assert not os.path.exists(store / f"{gid}.fna") and not os.path.exists(store / f"{gid}.json")


def test_ensure_ref_contigs_maps_failures_to_none(ref_store):
    store, calls = ref_store
    out = R.ensure_ref_contigs(["1000.5", "3000.1", "2000.7", "1000.5", "bad"], workers=1)
    assert out == {"1000.5": str(store / "1000.5.fna"), "3000.1": None, "2000.7": None,
                   "bad": None}
    assert sorted(calls) == ["1000.5", "2000.7", "3000.1"]
