"""Contract tests for qc.py, synth.py (step 1) and three refine.py helpers, written from
DESIGN.md (sections 3 and 5) and the module docstrings, not from what the code happens to do.

  qc.py     parse_checkm2 (copy of the pilot's --allmodels report), parse_gunc and
            gunc_contig_taxonomy (copies of pilot GUNC files plus synthetic ones), parse_checkm1,
            baseline_checkm1 (contig-set guard, fake run dirs), qc_rows KEEP/HQ (DESIGN 5.3),
            gate() clause by clause (DESIGN 5.2: contamination rise, GUNC True -> False,
            completeness drop or Q, like-with-like model)
  synth.py  majority_filter (DESIGN 3.3, incl. the two pilot cases it names), knobs_with,
            parse_knob, skani_search's fresh directory, its calls of <= 50 MAGs and canonical
            hit order (a fake mag_skani_hits), run_step1 carry-forward with skani,
            translation, selection, build and the DNA fetch replaced by fakes
  refine.py _terminal_status (DESIGN 5.1), _revert idempotence, finalize's split of removals
            into removed_contigs.tsv / unapplied_removals.tsv (DESIGN 5.5), beyond
            tests/test_refine.py (a MAG accepted at iter1 and rejected at iter2, several
            max_iter removals, capped contigs)

Tests marked xfail(strict=True, raises=AssertionError) encode the contract where the code is
suspected to disagree with it; every reason starts with "suspected bug".

Nothing here runs skani, CheckM2, GUNC or CheckM1, or calls BV-BRC: an autouse fixture makes
common.run and the reference fetchers raise unless a test replaces them, and points the
pipeline caches at a tmp dir. Pilot files (runs/R2A_B_H2O/iter0) are only read, and copied into
tmp dirs where a parser needs a directory; tests that need them skip if the pilot is absent.

Run (from prFBA/): ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_qc_synth.py
"""
import collections
import copy
import csv
import json
import os
import shutil

import pytest

from mag_pipeline import common as C
from mag_pipeline import contig_audit as A
from mag_pipeline import qc as Q
from mag_pipeline import refine as RF
from mag_pipeline import refs as R
from mag_pipeline import runs as RU
from mag_pipeline import synth as SY

REAL_SELECT = SY.select                     # the real selection (majority filter + selector)
PILOT_SAMPLE = "R2A_B_H2O"
PILOT_ITER0 = os.path.join(C.PKG, "runs", PILOT_SAMPLE, "iter0")

# ---- contracts copied from DESIGN.md (deliberately not imported from the code under test)
DESIGN_QC_COLUMNS = tuple("""
    iteration mag n_contigs bp n50
    checkm2_model checkm2_completeness checkm2_contamination
    checkm2_general_completeness checkm2_specific_completeness
    gunc_pass gunc_css gunc_contamination_portion gunc_rrs gunc_level
    checkm1_completeness checkm1_contamination
    keep hq""".split())                                                      # 5.3
DESIGN_REMOVED_COLUMNS = ("mag", "contig", "length", "iteration", "decision", "rule",
                          "reason")                                          # 5.5
DESIGN_UNAPPLIED_COLUMNS = DESIGN_REMOVED_COLUMNS + ("why",)                 # 5.5
DESIGN_FINAL_STATUSES = {"CONVERGED", "FROZEN_QC", "IDENTITY_CONFLICT", "MINORITY_ANCHOR",
                         "FLOOR", "MAX_ITER", "ABSTAINED_NO_CHANGE"}         # 5.1
DESIGN_GATE = {"max_completeness_drop": 2.0, "max_contamination_rise": 1.0,
               "q_weight": 5.0}                                              # 5.2
CHECKM2_MODEL_USED = {"specific": "Neural Network (Specific Model)",
                      "general": "Gradient Boost (General Model)"}           # CheckM2 1.1.0


# =============================================================================== fixtures
@pytest.fixture(autouse=True)
def hermetic(monkeypatch, tmp_path):
    """No external tool, no BV-BRC call, no write into the shared caches."""
    def forbidden(name):
        def f(*a, **k):
            raise AssertionError(f"{name} called from a unit test (would run a tool or "
                                 f"fetch from BV-BRC)")
        return f
    monkeypatch.setattr(C, "run", forbidden("common.run"))
    for name in ("ensure_genome", "ensure_genomes", "ensure_ref_contig", "ensure_ref_contigs"):
        monkeypatch.setattr(R, name, forbidden(f"refs.{name}"))
    monkeypatch.setattr(C, "GENOME_CACHE", str(tmp_path / "_cache" / "genomes"))
    monkeypatch.setattr(C, "REF_CONTIGS", str(tmp_path / "_cache" / "ref_contigs"))
    monkeypatch.setattr(C, "REF_CONTIGS_FETCH", "")


def _pilot(*parts):
    p = os.path.join(PILOT_ITER0, *parts)
    if not os.path.exists(p):
        pytest.skip(f"pilot fixture {p} is not available")
    return p


def _copy_pilot(tmp_path, rel, dest_rel=None):
    """Copy one pilot file (read only) into tmp_path; returns the copy's path."""
    src = _pilot(*rel.split("/"))
    dst = os.path.join(str(tmp_path), *(dest_rel or rel).split("/"))
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    shutil.copyfile(src, dst)
    return dst


_PILOT_JSON = {}


def _pilot_hits(bin_name):
    """Deep copy of one MAG's record in the pilot's iter0/hits_mapped.json."""
    path = _pilot("hits_mapped.json")
    if path not in _PILOT_JSON:
        _PILOT_JSON[path] = C.read_json(path)
    return copy.deepcopy(_PILOT_JSON[path][f"{PILOT_SAMPLE}__{bin_name}"])


def _raw_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _seq(n):
    return ("ACGTTGCA" * (n // 8 + 1))[:n]


def _write_bins(bins, mags):
    """mags: {mag: [(original contig, length)]} -> bins/<mag>.fa with pipeline contig names."""
    os.makedirs(bins, exist_ok=True)
    for m, contigs in mags.items():
        C.write_fasta(os.path.join(str(bins), f"{m}.fa"),
                      [(C.contig_name(m, c), _seq(L)) for c, L in contigs])


def _contig_ids(path):
    return [C.split_contig_name(n)[1] for n, _, _ in C.read_fasta(path)]


# --------------------------------------------------------------------- QC file writers
CHECKM2_ALLMODELS_HEADER = (
    "Name", "Completeness_General", "Contamination", "Completeness_Specific",
    "Completeness_Model_Used", "Translation_Table_Used", "Coding_Density", "Contig_N50",
    "Average_Gene_Length", "Genome_Size", "GC_Content", "Total_Coding_Sequences",
    "Total_Contigs", "Max_Contig_Length", "Additional_Notes")             # the pilot's header


def _write_checkm2(path, rows):
    """rows: (name, general, specific, contamination, model) -> --allmodels quality_report.tsv."""
    os.makedirs(os.path.dirname(str(path)), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(CHECKM2_ALLMODELS_HEADER) + "\n")
        for name, gen, spe, cont, model in rows:
            v = {"Name": name, "Completeness_General": gen, "Contamination": cont,
                 "Completeness_Specific": spe, "Completeness_Model_Used": CHECKM2_MODEL_USED[model],
                 "Translation_Table_Used": 11, "Additional_Notes": "None"}
            fh.write("\t".join(str(v.get(c, 0)) for c in CHECKM2_ALLMODELS_HEADER) + "\n")


GUNC_MAXCSS_HEADER = (
    "genome", "n_genes_called", "n_genes_mapped", "n_contigs", "taxonomic_level",
    "proportion_genes_retained_in_major_clades", "genes_retained_index",
    "clade_separation_score", "contamination_portion", "n_effective_surplus_clades",
    "mean_hit_identity", "reference_representation_score", "pass.GUNC")  # GUNC 1.1.1


def _write_gunc_table(gunc_dir, rows):
    """rows: (genome, level, css, contamination_portion, rrs, pass) -> maxCSS table."""
    os.makedirs(gunc_dir, exist_ok=True)
    with open(os.path.join(gunc_dir, "GUNC.progenomes_2.1.maxCSS_level.tsv"), "w") as fh:
        fh.write("\t".join(GUNC_MAXCSS_HEADER) + "\n")
        for genome, level, css, cp, rrs, ok in rows:
            v = {"genome": genome, "taxonomic_level": level, "clade_separation_score": css,
                 "contamination_portion": cp, "reference_representation_score": rrs,
                 "pass.GUNC": ok}
            fh.write("\t".join(str(v.get(c, 0)) for c in GUNC_MAXCSS_HEADER) + "\n")


def _write_contig_assignments(gunc_dir, genome, rows):
    """rows: (contig, tax_level, assignment, count) -> gunc_output/<genome>.contig_assignments.tsv
    (GUNC 1.1.1 --contig_taxonomy_output layout, DESIGN 4.3)."""
    d = os.path.join(gunc_dir, "gunc_output")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, f"{genome}.contig_assignments.tsv"), "w") as fh:
        fh.write("contig\ttax_level\tassignment\tcount_of_genes_assigned\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


CHECKM1_HEADER = ("Bin Id\tMarker lineage\t# genomes\t# markers\t# marker sets\t0\t1\t2\t3\t4\t"
                  "5+\tCompleteness\tContamination\tStrain heterogeneity")  # rollout qa.tsv


def _write_qa(path, rows):
    """rows: (bin id, completeness, contamination) -> CheckM1 --tab_table qa.tsv."""
    os.makedirs(os.path.dirname(str(path)), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(CHECKM1_HEADER + "\n")
        for b, comp, cont in rows:
            fh.write(f"{b}\tk__Bacteria (UID2569)\t434\t278\t186\t157\t118\t3\t0\t0\t0\t"
                     f"{comp}\t{cont}\t0.00\n")


# =========================================================================== qc: CheckM2
def test_qc_columns_are_the_frozen_schema():
    assert tuple(Q.QC_COLUMNS) == DESIGN_QC_COLUMNS


def test_parse_checkm2_pilot_allmodels_report(tmp_path):
    rep = _copy_pilot(tmp_path, "qc/checkm2/out/quality_report.tsv")
    got = Q.parse_checkm2(rep)
    raw = _raw_tsv(rep)
    assert len(raw) == 28 and set(got) == {r["Name"] for r in raw}
    seen = set()
    for r in raw:
        used = r["Completeness_Model_Used"]
        model = ("specific" if "(Specific Model)" in used
                 else "general" if "(General Model)" in used else None)
        assert model is not None, used
        seen.add(model)
        g = got[r["Name"]]
        assert g["model"] == model, r["Name"]
        chosen = r["Completeness_Specific"] if model == "specific" else r["Completeness_General"]
        assert g["completeness"] == pytest.approx(float(chosen)), r["Name"]
        assert g["contamination"] == pytest.approx(float(r["Contamination"]))
        assert g["general_completeness"] == pytest.approx(float(r["Completeness_General"]))
        assert g["specific_completeness"] == pytest.approx(float(r["Completeness_Specific"]))
    assert seen == {"general", "specific"}            # both model mappings are exercised
    p = PILOT_SAMPLE + "__"
    assert got[p + "concoct.bin.031_sub"] == {
        "model": "specific", "completeness": 28.97, "contamination": 0.57,
        "general_completeness": 36.46, "specific_completeness": 28.97}
    assert (got[p + "concoct.bin.090"]["model"], got[p + "concoct.bin.090"]["completeness"]) \
        == ("general", 98.16)                         # not its specific 99.85
    assert got[p + "maxbin2.Bin.025"]["completeness"] == 45.95   # specific; general is 53.28


def test_parse_checkm2_synthetic_report(tmp_path):
    rep = str(tmp_path / "quality_report.tsv")
    _write_checkm2(rep, [("S__a", 92.5, 80.25, 3.5, "general"),
                         ("S__b", 60.0, 71.5, 12.0, "specific")])
    assert Q.parse_checkm2(rep) == {
        "S__a": {"model": "general", "completeness": 92.5, "contamination": 3.5,
                 "general_completeness": 92.5, "specific_completeness": 80.25},
        "S__b": {"model": "specific", "completeness": 71.5, "contamination": 12.0,
                 "general_completeness": 60.0, "specific_completeness": 71.5}}


# ------------------------------------------------------------- the CheckM2 recipe (2026-12-30)
# qc.run_checkm2 runs CheckM2 through tools/checkm2_sorted.py with the TensorFlow switches and
# tools/l3shim.c preloaded into the whole process, sorts the report's rows by Name and records
# checkm2_recipe.json (Andrew 2026-12-29 and 2026-12-30; analysis/ff_parity/diamond_ff_2026-12-29)
def test_sort_checkm2_report_sorts_rows_by_name_and_keeps_the_header(tmp_path):
    rep = str(tmp_path / "quality_report.tsv")
    _write_checkm2(rep, [("S__c", 50.0, 40.0, 1.0, "general"), ("S__a", 92.5, 80.25, 3.5, "general"),
                         ("S__b", 60.0, 71.5, 12.0, "specific")])
    before = Q.parse_checkm2(rep)
    assert Q.sort_checkm2_report(rep) == 3
    lines = open(rep).read().splitlines()
    assert lines[0] == "\t".join(CHECKM2_ALLMODELS_HEADER)
    assert [r.split("\t")[0] for r in lines[1:]] == ["S__a", "S__b", "S__c"]
    assert Q.parse_checkm2(rep) == before                      # only the order changed
    assert Q.sort_checkm2_report(rep) == 3 and open(rep).read().splitlines() == lines


def test_run_checkm2_runs_the_recipe_on_the_whole_process(tmp_path, monkeypatch):
    calls = []

    def fake_run(cmd, *, log_path=None, env=None, **kw):
        calls.append((list(map(str, cmd)), dict(env)))
        out = cmd[cmd.index("--output-directory") + 1]
        _write_checkm2(os.path.join(out, "quality_report.tsv"),
                       [("m2", 50.0, 40.0, 1.0, "general"), ("m1", 92.5, 80.25, 3.5, "general")])
        return 0
    monkeypatch.setattr(C, "run", fake_run)
    monkeypatch.setattr(Q, "l3shim_library", lambda cache_dir=None: "/x/l3shim.so")
    monkeypatch.setattr(Q, "_getconf_l3", lambda env=None: 33554432)
    monkeypatch.setenv("LD_PRELOAD", "/y/other.so")
    out = str(tmp_path / "checkm2")
    rep = Q.run_checkm2(str(tmp_path / "input"), out, threads=8)
    assert rep == os.path.join(out, "out", "quality_report.tsv")
    (cmd, env), = calls
    assert cmd[:3] == [os.path.join(C.CHECKM2_ENV, "bin", "python"), Q.CHECKM2_WRAPPER, "predict"]
    assert os.path.basename(Q.CHECKM2_WRAPPER) == "checkm2_sorted.py" and os.path.isfile(Q.CHECKM2_WRAPPER)
    assert {"--allmodels", "--force"} <= set(cmd) and cmd[cmd.index("--threads") + 1] == "8"
    assert (env["TF_ENABLE_ONEDNN_OPTS"], env["ONEDNN_MAX_CPU_ISA"], env["L3SHIM_BYTES"]) == \
        ("0", "AVX2", "16777216")
    assert env["LD_PRELOAD"] == "/x/l3shim.so:/y/other.so"     # the shim first; nothing dropped
    assert (env["OMP_NUM_THREADS"], env["CUDA_VISIBLE_DEVICES"]) == ("8", "-1")
    assert [r.split("\t")[0] for r in open(rep).read().splitlines()[1:]] == ["m1", "m2"]
    rec = json.load(open(os.path.join(out, Q.CHECKM2_RECIPE_FILE)))
    assert rec["recipe"] == Q.CHECKM2_RECIPE and rec["rows_sorted"] is True and rec["rows"] == 2
    assert rec["l3shim"]["library"] == "/x/l3shim.so" and rec["l3shim"]["pinned_bytes"] == 16777216
    assert rec["l3shim"]["sha256"] == C.sha256_file(Q.L3SHIM_SOURCE)
    assert rec["wrapper"]["sha256"] == C.sha256_file(Q.CHECKM2_WRAPPER)
    assert rec["machine"]["l3_bytes"] == 33554432 and rec["env"]["LD_PRELOAD"] == env["LD_PRELOAD"]


def test_checkm2_recipe_state_reads_only_the_recipe_number(tmp_path):
    d = str(tmp_path / "checkm2")
    os.makedirs(d)
    ok, why = Q.checkm2_recipe_state(d)
    assert not ok and "made before the CheckM2 recipe" in why
    p = os.path.join(d, Q.CHECKM2_RECIPE_FILE)
    open(p, "w").write("{not json")
    ok, why = Q.checkm2_recipe_state(d)
    assert not ok and "unreadable" in why
    C.write_json(p, {"recipe": Q.CHECKM2_RECIPE + 1})
    assert not Q.checkm2_recipe_state(d)[0]
    C.write_json(p, ["recipe", Q.CHECKM2_RECIPE])
    assert not Q.checkm2_recipe_state(d)[0]
    # a rescore record: other paths (a code snapshot), FF's own L3 size: the same recipe
    C.write_json(p, {"recipe": Q.CHECKM2_RECIPE, "wrapper": {"path": "/snap/tools/checkm2_sorted.py"},
                     "machine": {"l3_bytes": 33554432}, "l3shim": {"library": "/elsewhere/l3shim.so"}})
    assert Q.checkm2_recipe_state(d) == (True, f"made under CheckM2 recipe {Q.CHECKM2_RECIPE}")


def test_run_gunc_runs_the_sorted_wrapper_and_records_it(tmp_path, monkeypatch):
    calls = []

    def fake_run(cmd, *, log_path=None, env=None, **kw):
        calls.append((list(map(str, cmd)), dict(env)))
        out = cmd[cmd.index("--out_dir") + 1]
        assert os.path.isdir(cmd[cmd.index("--temp_dir") + 1])
        open(os.path.join(out, "GUNC.progenomes_2.1.maxCSS_level.tsv"), "w").close()
        return 0
    monkeypatch.setattr(C, "run", fake_run)
    out = str(tmp_path / "gunc")
    assert Q.run_gunc(str(tmp_path / "input"), out, threads=8) == out
    (cmd, env), = calls
    assert cmd[:3] == [os.path.join(C.GUNC_ENV, "bin", "python"), Q.GUNC_WRAPPER, "run"]
    assert os.path.basename(Q.GUNC_WRAPPER) == "gunc_sorted.py" and os.path.isfile(Q.GUNC_WRAPPER)
    assert {"--contig_taxonomy_output", "--detailed_output"} <= set(cmd)
    assert cmd[cmd.index("--threads") + 1] == "8" and cmd[cmd.index("--file_suffix") + 1] == ".fa"
    assert env["PATH"].startswith(f"{C.GUNC_ENV}/bin:")
    assert not os.path.exists(os.path.join(out, "tmp"))
    rec = json.load(open(os.path.join(out, Q.GUNC_RECIPE_FILE)))
    assert rec["recipe"] == Q.GUNC_RECIPE and rec["listing_sorted"] is True and rec["threads"] == 8
    assert rec["wrapper"]["sha256"] == C.sha256_file(Q.GUNC_WRAPPER)
    assert Q._gunc_table(out).endswith(".maxCSS_level.tsv")     # the record is no result table


def test_gunc_wrapper_sorts_glob_and_runs_gunc_main(tmp_path, monkeypatch):
    """tools/gunc_sorted.py patches glob.glob to sort, then runs gunc.gunc.main (a stand-in here:
    GUNC is not installed in this venv) as the `gunc` launcher would."""
    import glob
    import runpy
    import sys
    import types
    d = tmp_path / "in"
    d.mkdir()
    for n in ("c.fa", "a.fa", "b.fa", "x.txt"):
        (d / n).write_text(">s\nA\n")
    seen = {}

    def main():
        seen["argv0"] = sys.argv[0]
        seen["files"] = glob.glob(os.path.join(str(d), "*.fa"))
        return 0
    pkg, mod = types.ModuleType("gunc"), types.ModuleType("gunc.gunc")
    mod.main = main
    pkg.gunc = mod
    monkeypatch.setitem(sys.modules, "gunc", pkg)
    monkeypatch.setitem(sys.modules, "gunc.gunc", mod)
    monkeypatch.setattr(glob, "glob", glob.glob)             # undone after the test
    monkeypatch.setattr(sys, "argv", [Q.GUNC_WRAPPER, "run"])
    with pytest.raises(SystemExit) as ex:
        runpy.run_path(Q.GUNC_WRAPPER, run_name="__main__")
    assert ex.value.code == 0 and seen["argv0"] == "gunc"
    assert seen["files"] == sorted(os.path.join(str(d), n) for n in ("a.fa", "b.fa", "c.fa"))


def test_run_checkm2_does_not_run_without_the_shim(tmp_path, monkeypatch):
    def no_shim(cache_dir=None):
        raise RuntimeError("no C compiler")
    monkeypatch.setattr(Q, "l3shim_library", no_shim)          # C.run stays forbidden (hermetic)
    with pytest.raises(RuntimeError, match="no C compiler"):
        Q.run_checkm2(str(tmp_path / "input"), str(tmp_path / "checkm2"))


@pytest.mark.skipif(not (shutil.which("gcc") or shutil.which("cc")) or not shutil.which("getconf"),
                    reason="needs a C compiler and getconf")
def test_l3shim_library_builds_once_and_pins_the_l3_size(tmp_path, monkeypatch):
    monkeypatch.setattr(Q, "_L3SHIM", {})
    so = Q.l3shim_library(cache_dir=str(tmp_path))
    assert os.path.dirname(so) == str(tmp_path) and os.path.isfile(so)
    assert C.sha256_file(Q.L3SHIM_SOURCE)[:16] in os.path.basename(so)
    assert Q._getconf_l3(dict(os.environ, LD_PRELOAD=so, L3SHIM_BYTES="777")) == 777
    real = Q._getconf_l3()
    assert Q._getconf_l3(dict(os.environ, LD_PRELOAD=so)) == real   # unset: libc's own answer
    st = os.stat(so).st_mtime_ns
    monkeypatch.setattr(Q, "_L3SHIM", {})
    assert Q.l3shim_library(cache_dir=str(tmp_path)) == so and os.stat(so).st_mtime_ns == st
    assert not [f for f in os.listdir(tmp_path) if ".tmp." in f]


def test_l3shim_library_refuses_a_shim_that_does_not_take_effect(tmp_path, monkeypatch):
    monkeypatch.setattr(Q, "_L3SHIM", {})
    so = tmp_path / f"l3shim-{C.sha256_file(Q.L3SHIM_SOURCE)[:16]}-{os.uname().machine}.so"
    so.write_bytes(b"")                                         # a cached file that is no shim
    monkeypatch.setattr(Q, "_getconf_l3", lambda env=None: 16777216)
    with pytest.raises(RuntimeError, match="does not take effect"):
        Q.l3shim_library(cache_dir=str(tmp_path))


def test_checkm2_wrapper_sorts_every_listing_and_names_itself_checkm2(tmp_path):
    """tools/checkm2_sorted.py against a stand-in checkm2 package (the real one lives in the
    CheckM2 env): its main() sees os.listdir sorted and argv[0] 'checkm2'."""
    import subprocess
    import sys
    pkg = tmp_path / "fake" / "checkm2"
    pkg.mkdir(parents=True)
    (pkg / "__init__.py").write_text("")
    (pkg / "main.py").write_text(
        "import json, os, sys\n"
        "def main():\n"
        "    print(json.dumps([sys.argv, os.listdir(sys.argv[2])]))\n"
        "    return 0\n")
    d = tmp_path / "bins"
    d.mkdir()
    names = [f"b{i:03d}.fa" for i in (7, 1, 42, 3, 19, 100, 0, 55)]
    for n in names:
        (d / n).write_text(">c\nA\n")
    r = subprocess.run([sys.executable, Q.CHECKM2_WRAPPER, "predict", str(d)], capture_output=True,
                       text=True, env=dict(os.environ, PYTHONPATH=str(tmp_path / "fake")), check=True)
    argv, listing = json.loads(r.stdout)
    assert argv[0] == "checkm2" and argv[1:] == ["predict", str(d)]
    assert listing == sorted(names)


# fixed 2026-12-03 (review item 20): the fallback for a report without --allmodels read
# 'Completeness' only when the model was unknown, but CheckM2's default report also has
# Completeness_Model_Used (e.g. the rollout's own qc/new/<S>/checkm2 report), so completeness
# came back None for every bin
def test_parse_checkm2_report_without_allmodels(tmp_path):
    rep = tmp_path / "quality_report.tsv"
    rep.write_text("Name\tCompleteness\tContamination\tCompleteness_Model_Used\t"
                   "Translation_Table_Used\n"
                   "binA\t28.97\t0.57\tNeural Network (Specific Model)\t11\n"
                   "binB\t98.16\t0.02\tGradient Boost (General Model)\t11\n")
    got = Q.parse_checkm2(str(rep))
    assert got["binA"]["completeness"] == pytest.approx(28.97)
    assert got["binB"]["completeness"] == pytest.approx(98.16)
    assert (got["binA"]["model"], got["binB"]["model"]) == ("specific", "general")
    assert got["binA"]["general_completeness"] is None             # no per-model columns
    # the gate reads such a row under the row's own model only (like with like, item 19)
    row = {"checkm2_model": "specific", "checkm2_completeness": got["binA"]["completeness"],
           "checkm2_general_completeness": None, "checkm2_specific_completeness": None}
    assert Q._model_completeness(row, "specific") == pytest.approx(28.97)
    assert Q._model_completeness(row, "general") is None


# ============================================================================== qc: GUNC
GUNC_TABLE = "GUNC.progenomes_2.1.maxCSS_level.tsv"


def test_parse_gunc_pilot_maxcss_table(tmp_path):
    table = _copy_pilot(tmp_path, f"qc/gunc/{GUNC_TABLE}", f"gunc/{GUNC_TABLE}")
    got = Q.parse_gunc(str(tmp_path / "gunc"))
    raw = _raw_tsv(table)
    assert len(got) == 28 and set(got) == {r["genome"] for r in raw}
    for r in raw:
        g = got[r["genome"]]
        assert g["pass"] is {"True": True, "False": False}[r["pass.GUNC"]]
        assert g["css"] == pytest.approx(float(r["clade_separation_score"]))
        assert g["contamination_portion"] == pytest.approx(float(r["contamination_portion"]))
        assert g["rrs"] == pytest.approx(float(r["reference_representation_score"]))
        assert g["level"] == r["taxonomic_level"]
    assert got[f"{PILOT_SAMPLE}__maxbin2.Bin.005"] == {
        "pass": False, "css": 0.63, "contamination_portion": 0.34, "rrs": 0.45,
        "level": "phylum"}


@pytest.mark.parametrize("coding", [("True", "False", "nan"), ("1.0", "0.0", "nan"), ("1", "0", ""),
                                    ("true", "false", "NaN")])
def test_parse_gunc_reads_bool_and_float_coded_pass(tmp_path, coding):
    """GUNC 1.1.1 writes pass.GUNC as True/False/nan or, when pd.concat upcasts the column, as 1.0/0.0/nan (a
    greedy pool, 2026-12-13); both read the same, and qc_rows keeps a passing bin under either."""
    yes, no, na = coding
    gd = str(tmp_path / "qc" / "gunc")
    _write_gunc_table(gd, [("S__pass", "genus", 0.1, 0.0, 0.9, yes), ("S__fail", "phylum", 0.7, 0.4, 0.9, no),
                           ("S__na", "kingdom", "nan", "nan", "nan", na)])
    got = Q.parse_gunc(gd)
    assert (got["S__pass"]["pass"], got["S__fail"]["pass"], got["S__na"]["pass"]) == (True, False, None)
    _write_checkm2(str(tmp_path / "qc" / "checkm2" / "out" / "quality_report.tsv"),
                   [(m, 95.0, 95.0, 1.0, "general") for m in ("S__pass", "S__fail", "S__na")])
    _write_bins(tmp_path / "bins", {m: [("c1", 1000)] for m in ("S__pass", "S__fail", "S__na")})
    rows = {r["mag"]: r for r in Q.qc_rows(0, str(tmp_path / "bins"), str(tmp_path / "qc"),
                                           ["S__pass", "S__fail", "S__na"])}
    assert [(rows[m]["gunc_pass"], rows[m]["keep"]) for m in ("S__pass", "S__fail", "S__na")] == [
        (True, True), (False, False), (None, False)]


def test_parse_gunc_without_a_table(tmp_path):
    assert Q.parse_gunc(str(tmp_path / "no_such_dir")) == {}
    (tmp_path / "empty").mkdir()
    assert Q.parse_gunc(str(tmp_path / "empty")) == {}


PILOT_GUNC_BINS = ("maxbin2.Bin.005", "maxbin2.Bin.054_sub", "metabat2.bin.016")


def test_gunc_contig_taxonomy_pilot_files(tmp_path):
    """Three pilot MAGs whose maxCSS levels are phylum, class and kingdom: every contig's genes
    are counted at its MAG's maxCSS level only (expectation from an independent parse)."""
    table = _copy_pilot(tmp_path, f"qc/gunc/{GUNC_TABLE}", f"gunc/{GUNC_TABLE}")
    files = []
    for b in PILOT_GUNC_BINS:
        rel = f"gunc_output/{PILOT_SAMPLE}__{b}.contig_assignments.tsv"
        files.append(_copy_pilot(tmp_path, f"qc/gunc/{rel}", f"gunc/{rel}"))
    # GUNC's --detailed_output file sits beside them and is not a per-contig file
    rel = f"gunc_output/{PILOT_SAMPLE}__{PILOT_GUNC_BINS[0]}.progenomes_2.1.all_levels.tsv"
    _copy_pilot(tmp_path, f"qc/gunc/{rel}", f"gunc/{rel}")

    got = Q.gunc_contig_taxonomy(str(tmp_path / "gunc"))

    level = {r["genome"]: r["taxonomic_level"] for r in _raw_tsv(table)}
    assert sorted(level[f"{PILOT_SAMPLE}__{b}"] for b in PILOT_GUNC_BINS) == \
        ["class", "kingdom", "phylum"]
    expected, filter_matters = {}, 0
    for f in files:
        genome = os.path.basename(f)[:-len(".contig_assignments.tsv")]
        at_level = collections.defaultdict(collections.Counter)
        every_level = collections.Counter()
        for r in _raw_tsv(f):
            every_level[r["contig"]] += float(r["count_of_genes_assigned"])
            if r["tax_level"] == level[genome]:
                at_level[r["contig"]][r["assignment"]] += float(r["count_of_genes_assigned"])
        for contig, cnt in at_level.items():
            expected[contig] = (level[genome], cnt)
            filter_matters += every_level[contig] != sum(cnt.values())
    assert expected and filter_matters == len(expected)
    assert set(got) == set(expected)
    for contig, (lvl, cnt) in expected.items():
        g = got[contig]
        assert g["level"] == lvl, contig
        assert g["n_genes"] == pytest.approx(sum(cnt.values())), contig
        assert g["clade_counts"] == pytest.approx(dict(cnt)), contig
        assert cnt[g["clade"]] == max(cnt.values()), contig        # a plurality clade


def test_gunc_contig_taxonomy_synthetic_level_filter(tmp_path):
    gdir = str(tmp_path / "gunc")
    _write_gunc_table(gdir, [("S__m1", "genus", 0.5, 0.2, 0.8, "False"),
                             ("S__m2", "phylum", 0.1, 0.0, 0.9, "True")])
    _write_contig_assignments(gdir, "S__m1", [
        ("c1", "phylum", "1224 Proteobacteria", 9), ("c1", "genus", "g1 Alpha", 5),
        ("c1", "genus", "g2 Beta", 2), ("c1", "species", "s1 Alpha one", 7),
        ("c2", "genus", "g2 Beta", 4), ("c2", "phylum", "1224 Proteobacteria", 4),
        ("c3", "phylum", "1224 Proteobacteria", 3),       # no gene at m1's maxCSS level
    ])
    _write_contig_assignments(gdir, "S__m2", [
        ("d1", "phylum", "1239 Firmicutes", 6), ("d1", "phylum", "1224 Proteobacteria", 1),
        ("d1", "genus", "g9 Bacillus", 7),
    ])
    got = Q.gunc_contig_taxonomy(gdir)
    assert set(got) == {"c1", "c2", "d1"}
    want = {"c1": ("genus", 7, "g1 Alpha", {"g1 Alpha": 5, "g2 Beta": 2}),
            "c2": ("genus", 4, "g2 Beta", {"g2 Beta": 4}),
            "d1": ("phylum", 7, "1239 Firmicutes", {"1239 Firmicutes": 6,
                                                    "1224 Proteobacteria": 1})}
    for contig, (lvl, n, clade, counts) in want.items():
        g = got[contig]
        assert (g["level"], g["n_genes"], g["clade"]) == (lvl, n, clade), contig
        assert g["clade_counts"] == counts, contig


def test_gunc_contig_taxonomy_without_contig_files(tmp_path):
    assert Q.gunc_contig_taxonomy(str(tmp_path / "no_such_dir")) == {}
    gdir = str(tmp_path / "gunc")
    _write_gunc_table(gdir, [("S__m1", "genus", 0.5, 0.2, 0.8, "True")])
    assert Q.gunc_contig_taxonomy(gdir) == {}


# fixed 2026-12-03 (review item 22): when the maxCSS table was missing or had no row for the
# genome, gunc_contig_taxonomy summed the contig's genes over every taxonomic level (n_genes 9
# for a 3-gene contig, clade taken from the kingdom rows); such a genome is now skipped
def test_gunc_contig_taxonomy_never_mixes_levels(tmp_path):
    gdir = str(tmp_path / "gunc")                     # contig files present, no maxCSS table
    _write_contig_assignments(gdir, "S__m1", [
        ("c1", "kingdom", "2 Bacteria", 3), ("c1", "phylum", "1224 Proteobacteria", 3),
        ("c1", "class", "1236 Gammaproteobacteria", 2), ("c1", "class", "28211 Alpha", 1)])
    info = Q.gunc_contig_taxonomy(gdir).get("c1")
    # c1 carries 3 genes: counts at any single level cannot exceed that
    assert info is None or info["n_genes"] <= 3, info


def test_gunc_contig_taxonomy_skips_a_genome_without_a_maxcss_row(tmp_path):
    """A table that has no row for one genome: that genome's contigs get no evidence, the other
    genome's contigs are counted at its own maxCSS level as before."""
    gdir = str(tmp_path / "gunc")
    _write_gunc_table(gdir, [("S__m2", "phylum", 0.1, 0.0, 0.9, "True")])
    _write_contig_assignments(gdir, "S__m1", [
        ("c1", "kingdom", "2 Bacteria", 3), ("c1", "phylum", "1224 Proteobacteria", 3)])
    _write_contig_assignments(gdir, "S__m2", [
        ("d1", "phylum", "1239 Firmicutes", 6), ("d1", "genus", "g9 Bacillus", 7)])
    got = Q.gunc_contig_taxonomy(gdir)
    assert set(got) == {"d1"}
    assert (got["d1"]["level"], got["d1"]["n_genes"], got["d1"]["clade"]) == \
        ("phylum", 6, "1239 Firmicutes")


# ============================================================================ qc: CheckM1
def test_parse_checkm1(tmp_path):
    qa = str(tmp_path / "qa.tsv")
    _write_qa(qa, [("concoct.bin.031_sub", "35.17", "1.34"), ("concoct.bin.090", "98.89", "0.56"),
                   ("maxbin2.Bin.005", "16.30", "0.00")])
    assert Q.parse_checkm1(qa) == {
        "concoct.bin.031_sub": {"completeness": 35.17, "contamination": 1.34},
        "concoct.bin.090": {"completeness": 98.89, "contamination": 0.56},
        "maxbin2.Bin.005": {"completeness": 16.3, "contamination": 0.0}}
    assert Q.parse_checkm1(str(tmp_path / "missing.tsv")) == {}
    assert Q.parse_checkm1(None) == {}
    other = tmp_path / "other.tsv"
    other.write_text("Name\tCompleteness\nx\t1\n")
    assert Q.parse_checkm1(str(other)) == {}


def _baseline_fixture(tmp_path):
    """A rollout-like baseline (bins_src + baseline_qc_dir/checkm1/qa.tsv) and iter0 bins."""
    src = tmp_path / "bins_src"
    src.mkdir()
    C.write_fasta(str(src / "b_same.fa"), [("c1", "len=8 cov=3.1", "ACGTACGT"), ("c2", "ACGT"),
                                           ("c3", "ACGT")])
    C.write_fasta(str(src / "b_lost.fa"), [("l1", "ACGT"), ("l2", "ACGT"), ("l3", "ACGT")])
    C.write_fasta(str(src / "b_extra.fa"), [("e1", "ACGT")])
    C.write_fasta(str(src / "b_order.fa"), [("o1", "ACGT"), ("o2", "ACGT")])
    C.write_fasta(str(src / "b_noqa.fa"), [("n1", "ACGT")])
    qc_dir = tmp_path / "baseline_qc"
    _write_qa(str(qc_dir / "checkm1" / "qa.tsv"),
              [("b_same", "91.50", "1.25"), ("b_lost", "80.00", "2.00"),
               ("b_extra", "70.00", "3.00"), ("b_order", "60.00", "4.00")])
    bins = tmp_path / "iter0_bins"
    _write_bins(bins, {"S__b_same": [("c1", 8), ("c2", 4), ("c3", 4)],
                       "S__b_lost": [("l1", 4), ("l2", 4)],            # l3 gone
                       "S__b_extra": [("e1", 4), ("e2", 4)],           # e2 added
                       "S__b_order": [("o2", 4), ("o1", 4)],           # same set, other order
                       "S__b_noqa": [("n1", 4)]})
    run = {"inputs": {"sample": "S", "bins_src": str(src), "baseline_qc_dir": str(qc_dir)}}
    return run, str(bins)


BASELINE_MAGS = ["S__b_same", "S__b_lost", "S__b_extra", "S__b_order", "S__b_noqa"]


def test_baseline_checkm1_only_for_identical_contig_sets(tmp_path):
    run, bins = _baseline_fixture(tmp_path)
    got = Q.baseline_checkm1(run, bins, BASELINE_MAGS)
    assert set(got) == {"S__b_same", "S__b_order"}
    assert (got["S__b_same"]["completeness"], got["S__b_same"]["contamination"]) == (91.5, 1.25)
    assert (got["S__b_order"]["completeness"], got["S__b_order"]["contamination"]) == (60.0, 4.0)
    assert set(Q.baseline_checkm1(run, bins, ["S__b_lost", "S__b_order"])) == {"S__b_order"}


def test_baseline_checkm1_without_baseline_files(tmp_path, monkeypatch):
    run, bins = _baseline_fixture(tmp_path)
    (tmp_path / "empty_cwd").mkdir()
    monkeypatch.chdir(tmp_path / "empty_cwd")
    no_qa = {"inputs": dict(run["inputs"], baseline_qc_dir=str(tmp_path / "nowhere"))}
    no_src = {"inputs": dict(run["inputs"], bins_src=str(tmp_path / "nowhere"))}
    assert Q.baseline_checkm1(no_qa, bins, BASELINE_MAGS) == {}
    assert Q.baseline_checkm1(no_src, bins, BASELINE_MAGS) == {}
    assert Q.baseline_checkm1({}, bins, BASELINE_MAGS) == {}


# fixed 2026-12-03 (review item 21): with no baseline_qc_dir in run.json, baseline_checkm1
# built the path os.path.join('', 'checkm1', 'qa.tsv') and read a qa.tsv relative to the cwd
@pytest.mark.parametrize("missing", ["absent", "", None])
def test_baseline_checkm1_ignores_the_working_directory(tmp_path, monkeypatch, missing):
    run, bins = _baseline_fixture(tmp_path)
    _write_qa(str(tmp_path / "cwd" / "checkm1" / "qa.tsv"), [("b_same", "91.50", "1.25")])
    monkeypatch.chdir(tmp_path / "cwd")
    inputs = {k: v for k, v in run["inputs"].items() if k != "baseline_qc_dir"}
    if missing != "absent":
        inputs["baseline_qc_dir"] = missing
    assert Q.baseline_checkm1({"inputs": inputs}, bins, ["S__b_same"]) == {}


# =========================================================================== qc: qc_rows
QC_CASES = {
    # mag: (general, specific, contamination, model chosen, pass.GUNC or None, keep, hq)
    "S__keep50": (50.0, 40.0, 9.99, "general", "True", True, False),
    "S__below50": (49.99, 70.0, 0.5, "general", "True", False, False),
    "S__cont10": (95.0, 95.0, 10.0, "general", "True", False, False),
    "S__guncfail": (95.0, 95.0, 1.0, "general", "False", False, False),
    "S__nogunc": (95.0, 95.0, 1.0, "general", None, False, False),
    "S__hq": (90.0, 10.0, 4.99, "general", "True", True, True),
    "S__hq_comp": (89.99, 99.0, 1.0, "general", "True", True, False),
    "S__hq_cont": (95.0, 95.0, 5.0, "general", "True", True, False),
    "S__model_keep": (53.28, 45.95, 0.27, "specific", "True", False, False),
    "S__model_hq": (85.0, 91.0, 1.0, "specific", "True", True, True),
}


@pytest.mark.parametrize("keep, hq, c1, want", [
    (True, True, 30.0, (True, True)),         # at the floor: kept
    (True, True, "30", (True, True)),         # TSV strings are read as numbers
    (True, False, 29.99, (False, False)),     # below it: not kept
    (True, True, 16.3, (False, False)),       # R2A_B_H2O maxbin2.Bin.005 (production, 2026-12-24)
    (True, True, None, (None, None)),         # no CheckM1 yet: undecided
    (True, False, "", (None, False)),         # undecided keep, a known non-HQ stays False
    (True, True, float("nan"), (None, None)),
    (False, False, 90.0, (False, False)),     # CheckM2 + GUNC fail: as is
    (False, False, 5.0, (False, False)),
    (None, None, 5.0, (None, None)),          # no QC row: as is
])
def test_checkm1_floor(keep, hq, c1, want):
    """Andrew 2026-12-24: a kept MAG must also be >= 30% complete by CheckM1 (qc.KEEP_MIN_CHECKM1_COMPLETENESS)."""
    assert Q.KEEP_MIN_CHECKM1_COMPLETENESS == 30.0
    assert Q.checkm1_floor(keep, hq, c1) == want
    assert Q.checkm1_floor(keep, hq, c1, floor=None) == (keep, hq)       # the floor off: the CheckM2 + GUNC flags


def test_qc_rows_keep_and_hq_rules(tmp_path):
    """DESIGN 5.3: keep = completeness >= 50 and contamination < 10 and GUNC pass; hq = keep and
    completeness >= 90 and contamination < 5, with the completeness of the model CheckM2 chose."""
    qc_dir, bins = tmp_path / "qc", tmp_path / "bins"
    _write_checkm2(str(qc_dir / "checkm2" / "out" / "quality_report.tsv"),
                   [(m, g, s, k, model) for m, (g, s, k, model, *_) in QC_CASES.items()])
    _write_gunc_table(str(qc_dir / "gunc"),
                      [(m, "genus", 0.1, 0.0, 0.9, p) for m, (_, _, _, _, p, _, _)
                       in QC_CASES.items() if p is not None])
    lens = {m: [("c1", 1000)] for m in QC_CASES}
    lens["S__keep50"] = [("c1", 100), ("c2", 200), ("c3", 300), ("c4", 400)]
    lens["S__hq"] = [("c1", 500), ("c2", 500)]
    lens["S__nocheckm2"] = [("c1", 700)]
    _write_bins(bins, lens)
    mags = sorted(lens)
    rows = Q.qc_rows(3, str(bins), str(qc_dir), mags)
    assert [r["mag"] for r in rows] == mags
    by = {r["mag"]: r for r in rows}
    for m, (g, s, k, model, p, keep, hq) in QC_CASES.items():
        r = by[m]
        assert r["iteration"] == 3
        assert r["checkm2_model"] == model
        assert r["checkm2_completeness"] == (s if model == "specific" else g)
        assert (r["checkm2_general_completeness"], r["checkm2_specific_completeness"]) == (g, s)
        assert r["checkm2_contamination"] == k
        assert r["gunc_pass"] is {"True": True, "False": False, None: None}[p]
        assert (r["keep"], r["hq"]) == (keep, hq), m
    nc = by["S__nocheckm2"]
    assert (nc["keep"], nc["hq"], nc["checkm2_completeness"]) == (False, False, None)
    assert (by["S__keep50"]["n_contigs"], by["S__keep50"]["bp"], by["S__keep50"]["n50"]) == \
        (4, 1000, 300)
    assert (by["S__hq"]["n_contigs"], by["S__hq"]["bp"], by["S__hq"]["n50"]) == (2, 1000, 500)
    # the rows fit the frozen qc.tsv schema exactly
    assert all(set(r) == set(DESIGN_QC_COLUMNS) for r in rows)
    out = str(tmp_path / "qc.tsv")
    C.write_tsv(out, rows, Q.QC_COLUMNS)
    with open(out) as fh:
        assert tuple(fh.readline().rstrip("\n").split("\t")) == DESIGN_QC_COLUMNS
    back = {r["mag"]: r for r in C.read_tsv(out)}
    assert (back["S__hq"]["keep"], back["S__hq"]["hq"]) == ("1", "1")
    assert back["S__nogunc"]["gunc_pass"] == ""


def test_qc_rows_on_the_pilot_checkm2_and_gunc_tables(tmp_path):
    qc_dir = tmp_path / "qc"
    rep = _copy_pilot(tmp_path, "qc/checkm2/out/quality_report.tsv",
                      "qc/checkm2/out/quality_report.tsv")
    tab = _copy_pilot(tmp_path, f"qc/gunc/{GUNC_TABLE}", f"qc/gunc/{GUNC_TABLE}")
    c2 = {r["Name"]: r for r in _raw_tsv(rep)}
    gu = {r["genome"]: r for r in _raw_tsv(tab)}
    mags = sorted(c2)
    _write_bins(tmp_path / "bins", {m: [("c1", 1000)] for m in mags})
    rows = {r["mag"]: r for r in Q.qc_rows(0, str(tmp_path / "bins"), str(qc_dir), mags)}
    for m in mags:
        r = c2[m]
        comp = float(r["Completeness_Specific"] if "Specific" in r["Completeness_Model_Used"]
                     else r["Completeness_General"])
        cont = float(r["Contamination"])
        keep = comp >= 50 and cont < 10 and gu[m]["pass.GUNC"] == "True"
        assert (rows[m]["keep"], rows[m]["hq"]) == (keep, keep and comp >= 90 and cont < 5), m
        assert rows[m]["gunc_level"] == gu[m]["taxonomic_level"]
    p = PILOT_SAMPLE + "__"
    assert rows[p + "concoct.bin.090"]["hq"] is True
    assert rows[p + "maxbin2.Bin.025"]["keep"] is False     # specific 45.95 chosen
    assert rows[p + "maxbin2.Bin.020"]["keep"] is False     # 93.02 / 3.79 but GUNC fails
    assert (rows[p + "maxbin2.Bin.017"]["keep"], rows[p + "maxbin2.Bin.017"]["hq"]) == \
        (True, False)                                       # contamination 6.08


def test_qc_rows_checkm1_from_the_qc_dir_wins_over_the_baseline(tmp_path):
    qc_dir = tmp_path / "qc"
    _write_checkm2(str(qc_dir / "checkm2" / "out" / "quality_report.tsv"),
                   [(m, 90.0, 90.0, 1.0, "general") for m in ("S__m1", "S__m2", "S__m3")])
    _write_qa(str(qc_dir / "checkm1" / "qa.tsv"), [("S__m2", "88.00", "2.50")])
    _write_bins(tmp_path / "bins", {m: [("c1", 100)] for m in ("S__m1", "S__m2", "S__m3")})
    extra = {"S__m1": {"completeness": 70.0, "contamination": 1.0, "source": "baseline"},
             "S__m2": {"completeness": 1.0, "contamination": 99.0, "source": "baseline"}}
    rows = {r["mag"]: r for r in Q.qc_rows(0, str(tmp_path / "bins"), str(qc_dir),
                                           ["S__m1", "S__m2", "S__m3"], checkm1_extra=extra)}
    got = {m: (r["checkm1_completeness"], r["checkm1_contamination"]) for m, r in rows.items()}
    assert got == {"S__m1": (70.0, 1.0), "S__m2": (88.0, 2.5), "S__m3": (None, None)}


# ============================================================================== qc: gate
GEN, SPE = "general", "specific"


def qrow(model, general, specific, contamination, gunc=True):
    return {"checkm2_model": model,
            "checkm2_completeness": specific if model == SPE else general,
            "checkm2_contamination": contamination,
            "checkm2_general_completeness": general, "checkm2_specific_completeness": specific,
            "gunc_pass": gunc}


def as_tsv(row):
    """The row as qc.tsv stores it (DESIGN 2: None -> '', booleans -> 1/0) and gate() reads it."""
    return {k: "" if v is None else "1" if v is True else "0" if v is False else str(v)
            for k, v in row.items()}


GATE_CASES = [   # binary-exact numbers, so the clause boundaries are tested without float noise
    pytest.param(qrow(GEN, 70.0, 60.0, 2.5), qrow(GEN, 70.0, 60.0, 2.5), True, id="unchanged"),
    pytest.param(qrow(GEN, 70.0, 60.0, 2.5), qrow(GEN, 70.0, 60.0, 3.5), True,
                 id="contamination +1.0 (limit)"),
    pytest.param(qrow(GEN, 70.0, 60.0, 2.5), qrow(GEN, 70.0, 60.0, 3.75), False,
                 id="contamination +1.25"),
    pytest.param(qrow(GEN, 70.0, 60.0, 2.0), qrow(GEN, 80.0, 60.0, 3.5), False,
                 id="contamination +1.5 although Q rises"),
    pytest.param(qrow(GEN, 70.0, 60.0, 2.0), qrow(GEN, 75.0, 60.0, 3.0), True,
                 id="completeness up, contamination +1.0"),
    pytest.param(qrow(GEN, 70.0, 60.0, 2.5), qrow(GEN, 68.0, 60.0, 2.5), True,
                 id="completeness -2.0 (limit)"),
    pytest.param(qrow(GEN, 70.0, 60.0, 2.5), qrow(GEN, 67.75, 60.0, 2.5), False,
                 id="completeness -2.25, Q falls"),
    pytest.param(qrow(GEN, 70.0, 60.0, 8.0), qrow(GEN, 67.5, 60.0, 7.5), True,
                 id="completeness -2.5, contamination -0.5: Q unchanged"),
    pytest.param(qrow(GEN, 70.0, 60.0, 8.0), qrow(GEN, 67.5, 60.0, 7.75), False,
                 id="completeness -2.5, contamination -0.25: Q falls"),
    pytest.param(qrow(GEN, 70.0, 60.0, 8.0), qrow(GEN, 60.0, 60.0, 6.0), True,
                 id="completeness -10, contamination -2: Q unchanged"),
    pytest.param(qrow(GEN, 70.0, 60.0, 8.0), qrow(GEN, 60.0, 60.0, 6.25), False,
                 id="completeness -10, contamination -1.75: Q falls"),
    pytest.param(qrow(GEN, 60.0, 60.0, 9.0), qrow(GEN, 55.0, 60.0, 7.0), True,
                 id="completeness -5, contamination -2: Q rises"),
]


@pytest.mark.parametrize("from_tsv", [False, True], ids=["numbers", "tsv strings"])
@pytest.mark.parametrize("prev,new,accepted", GATE_CASES)
def test_gate_clauses(prev, new, accepted, from_tsv):
    if from_tsv:
        prev, new = as_tsv(prev), as_tsv(new)
    ok, detail = Q.gate(prev, new)
    assert ok is accepted, detail
    assert (detail["reason"] == "accepted") is accepted


@pytest.mark.parametrize("p0,p1,accepted", [
    (True, False, False), ("1", "0", False), ("True", "False", False),
    (False, True, True), (True, True, True), (False, False, True),
    (None, False, True), (None, None, True), ("", "0", True),
])
def test_gate_gunc_pass_true_to_false_rejects(p0, p1, accepted):
    prev = qrow(GEN, 70.0, 60.0, 4.0, gunc=p0)
    new = qrow(GEN, 72.0, 60.0, 2.0, gunc=p1)           # CheckM2 improves on both counts
    ok, detail = Q.gate(prev, new)
    assert ok is accepted, detail


def test_gate_like_with_like_when_the_model_switches_to_specific():
    prev = qrow(GEN, 80.0, 95.0, 2.0)                    # CheckM2 chose general for v
    new = qrow(SPE, 77.0, 96.0, 2.0)                     # and specific for v+1
    ok, detail = Q.gate(prev, new)
    # general on both sides: -3 points with no contamination change (Q falls) -> rejected
    assert ok is False
    assert detail["model"] == GEN and detail["d_completeness"] == pytest.approx(-3.0)


def test_gate_like_with_like_when_the_model_switches_to_general():
    prev = qrow(SPE, 90.0, 80.0, 2.0)                    # CheckM2 chose specific for v
    new = qrow(GEN, 70.0, 81.0, 2.0)                     # and general for v+1
    ok, detail = Q.gate(prev, new)
    # specific on both sides: +1 point -> accepted (general vs specific would be -10)
    assert ok is True
    assert detail["model"] == SPE and detail["d_completeness"] == pytest.approx(1.0)
    ok_tsv, _ = Q.gate(as_tsv(prev), as_tsv(new))
    assert ok_tsv is True


@pytest.mark.parametrize("field", ["checkm2_contamination", "checkm2_completeness"])
def test_gate_rejects_missing_checkm2_values(field):
    prev = as_tsv(qrow(GEN, 70.0, 60.0, 2.0))
    new = dict(as_tsv(qrow(GEN, 75.0, 60.0, 1.0)), **{field: ""})
    if field == "checkm2_completeness":
        new["checkm2_general_completeness"] = ""
    assert Q.gate(prev, new)[0] is False
    assert Q.gate(new, prev)[0] is False


def test_gate_defaults_and_overrides():
    assert Q.GATE == DESIGN_GATE
    prev, new = qrow(GEN, 70.0, 60.0, 2.5), qrow(GEN, 66.0, 60.0, 2.5)      # -4, Q falls
    assert Q.gate(prev, new)[0] is False
    assert Q.gate(prev, new, {"max_completeness_drop": 5.0})[0] is True
    assert Q.gate(qrow(GEN, 70.0, 60.0, 2.5), qrow(GEN, 70.0, 60.0, 3.25),
                  {"max_contamination_rise": 0.5})[0] is False
    # -2.5 completeness with -0.5 contamination is Q-neutral at weight 5, a fall at weight 4
    assert Q.gate(qrow(GEN, 70.0, 60.0, 8.0), qrow(GEN, 67.5, 60.0, 7.5),
                  {"q_weight": 4.0})[0] is False


def srow(comp, cont):
    """A general-model qc.tsv row as gate() reads it: CheckM2's 2-decimal values as strings."""
    return {"checkm2_model": GEN, "checkm2_completeness": comp, "checkm2_contamination": cont,
            "checkm2_general_completeness": comp, "checkm2_specific_completeness": comp,
            "gunc_pass": "1"}


# fixed 2026-12-03 (review items 18/33/47): gate() rounds its deltas to 6 digits before the
# DESIGN 5.2 limits; a raw difference of CheckM2's 2-decimal values exactly at a limit landed
# ~1e-15 past it and was rejected ('contamination +1.00 > 1.0', 'Q -0.00 < 0')
@pytest.mark.parametrize("prev,new", [
    pytest.param(srow("90.00", "1.14"), srow("90.00", "2.14"), id="contamination +1.00"),
    pytest.param(srow("64.01", "1.00"), srow("62.01", "1.00"), id="completeness -2.00"),
    pytest.param(srow("60.50", "5.30"), srow("56.50", "4.50"),
                 id="Q unchanged: completeness -4.00, contamination -0.80"),
])
def test_gate_accepts_deltas_exactly_at_the_limits_with_checkm2_values(prev, new):
    ok, detail = Q.gate(prev, new)
    assert ok, detail["reason"]


def test_gate_still_rejects_the_smallest_checkm2_step_past_each_limit():
    """The rounding must not widen a limit: 0.01 past it (CheckM2's resolution) is rejected."""
    assert Q.gate(srow("90.00", "1.14"), srow("90.00", "2.15"))[0] is False
    assert Q.gate(srow("64.01", "1.00"), srow("61.99", "1.00"))[0] is False
    ok, detail = Q.gate(srow("60.50", "5.30"), srow("56.49", "4.50"))
    assert ok is False and detail["d_q"] == pytest.approx(-0.01)


def test_gate_accepts_every_two_decimal_delta_exactly_at_a_limit():
    """Brute force over CheckM2's 2-decimal values (the review counted 96 of 3,000 exact +1.00
    rises and 48 of 5,000 exact -2.00 drops rejected by the raw-float gate)."""
    bad = []
    for i in range(0, 1000, 7):                     # contamination 0.00-9.99, exact +1.00
        c0 = f"{i / 100:.2f}"
        if not Q.gate(srow("80.00", c0), srow("80.00", f"{i / 100 + 1:.2f}"))[0]:
            bad.append(("rise", c0))
    for i in range(5000, 10000, 11):                # completeness 50.00-99.99, exact -2.00
        c0 = f"{i / 100:.2f}"
        if not Q.gate(srow(c0, "1.00"), srow(f"{i / 100 - 2:.2f}", "1.00"))[0]:
            bad.append(("drop", c0))
    assert bad == []


# fixed 2026-12-03 (review item 19): _model_completeness falls back to checkm2_completeness
# only when the row's own model is the requested one; before, a proposal with no value for the
# accepted version's model was compared under its own model (specific 80 vs general 91)
def test_gate_never_compares_unlike_models_when_a_model_value_is_missing():
    prev = qrow(SPE, 90.0, 80.0, 2.0)
    new = qrow(GEN, 91.0, None, 2.0)                     # no specific value for v+1
    ok, detail = Q.gate(prev, new)
    assert ok is False, detail
    assert detail["reason"] == "missing CheckM2 values"
    ok_tsv, detail_tsv = Q.gate(as_tsv(prev), as_tsv(new))
    assert ok_tsv is False and detail_tsv["reason"] == "missing CheckM2 values"


def test_model_completeness_falls_back_only_under_the_rows_own_model():
    """A row without per-model columns (CheckM2 run without --allmodels) still answers for the
    model CheckM2 chose for it, never for the other one; '' and None mean the same."""
    row = {"checkm2_model": SPE, "checkm2_completeness": "71.5",
           "checkm2_general_completeness": "", "checkm2_specific_completeness": ""}
    assert Q._model_completeness(row, SPE) == 71.5
    assert Q._model_completeness(row, GEN) is None
    both = as_tsv(qrow(GEN, 92.5, 80.25, 3.5))
    assert (Q._model_completeness(both, GEN), Q._model_completeness(both, SPE)) == (92.5, 80.25)
    unknown = {"checkm2_model": "", "checkm2_completeness": "60.0"}
    assert Q._model_completeness(unknown, None) == 60.0
    assert Q._model_completeness(unknown, "") == 60.0
    assert Q._model_completeness(unknown, GEN) is None


# ======================================================================= synth: knobs
def test_knobs_with_defaults_are_the_genome_scale_knobs():
    k = SY.knobs_with()
    # DESIGN 3.3 / 3.4: cov_min 0.15, tiers 0.95/0.85/0.83, floor 0.83, anchor_af_rel 0.5
    assert (k["cov_min"], k["t_species"], k["t_genus"], k["t_family"], k["family_floor"],
            k["anchor_af_rel"]) == (0.15, 0.95, 0.85, 0.83, 0.83, 0.5)
    sixteen_s = SY.S.DEFAULT_KNOBS                       # never the 16S thresholds (DESIGN 11)
    for key in ("cov_min", "t_species", "t_genus", "t_family", "family_floor"):
        assert k[key] != sixteen_s[key], key
    assert SY.knobs_with(None) == k and SY.knobs_with({}) == k


def test_knobs_with_overrides_and_unknown_names():
    before = SY.knobs_with()
    k = SY.knobs_with({"select_all_window": 0.01, "anchor_af_rel": 0.6, "t_species": 0.96})
    assert (k["select_all_window"], k["anchor_af_rel"], k["t_species"]) == (0.01, 0.6, 0.96)
    with pytest.raises(KeyError):
        SY.knobs_with({"no_such_knob": 1})
    assert SY.knobs_with() == before                    # overrides never leak into defaults


@pytest.mark.parametrize("text,expected", [
    ("select_all_window=0.01", ("select_all_window", 0.01)),
    ("hard_cap=3", ("hard_cap", 3)),
    ("select_all_species_dedup=false", ("select_all_species_dedup", False)),
    ("select_all_species_dedup=True", ("select_all_species_dedup", True)),
    ("consensus_rank=Genus", ("consensus_rank", "Genus")),
    (" anchor_af_rel = 0.4 ", ("anchor_af_rel", 0.4)),
    ("t_species=1e-1", ("t_species", 0.1)),
    ("name=a=b", ("name", "a=b")),
])
def test_parse_knob(text, expected):
    key, val = SY.parse_knob(text)
    assert (key, val) == expected
    assert type(val) is type(expected[1])


def test_parse_knob_requires_name_equals_value():
    with pytest.raises(ValueError):
        SY.parse_knob("select_all_window")


# ============================================================== synth: majority filter
FLOOR = 0.83


def _hit(rank, gid, identity, af):
    return {"rank": rank, "genome_id": gid, "identity": identity, "af_query": af,
            "organism": f"organism {gid}"}


def _rec(*hits):
    good = [h["identity"] for h in hits if h["af_query"] >= 15]
    return {"asv_len": 1_000_000, "best_identity": max(good) if good else None,
            "top20": list(hits)}


def _gids(rec):
    return [h["genome_id"] for h in rec["top20"]]


def test_majority_filter_threshold_uses_hits_at_or_above_the_floor_only():
    rec = _rec(_hit(1, "1.1", 0.98, 18.0), _hit(2, "2.1", 0.97, 40.0), _hit(3, "3.1", 0.80, 95.0))
    out, info = SY.majority_filter(rec, 0.5, FLOOR)
    # the largest AF among hits >= 83% ANI is 40 (the 80% hit's 95 does not count): max(15, 20)
    assert info["anchor_af_threshold"] == pytest.approx(20.0)
    assert _gids(out) == ["2.1", "3.1"]
    assert info["n_minority_hits"] == 1
    mb = info["minority_best"]
    assert (mb["genome_id"], mb["identity"], mb["af_query"]) == ("1.1", 0.98, 18.0)
    assert info["minority_anchor_avoided"] is True
    assert out["best_identity"] == pytest.approx(0.97)


def test_majority_filter_threshold_never_below_15_percent():
    rec = _rec(_hit(1, "1.1", 0.97, 20.0), _hit(2, "2.1", 0.96, 16.0), _hit(3, "3.1", 0.95, 14.9))
    out, info = SY.majority_filter(rec, 0.5, FLOOR)
    assert info["anchor_af_threshold"] == pytest.approx(15.0)          # 0.5 x 20 = 10 < 15
    assert _gids(out) == ["1.1", "2.1"]


def test_majority_filter_keeps_a_hit_exactly_at_the_threshold():
    rec = _rec(_hit(1, "1.1", 0.98, 30.0), _hit(2, "2.1", 0.97, 60.0))
    out, info = SY.majority_filter(rec, 0.5, FLOOR)
    assert info["anchor_af_threshold"] == pytest.approx(30.0)
    assert _gids(out) == ["1.1", "2.1"]                                 # "below" is strict
    assert (info["n_minority_hits"], info["minority_best"], info["minority_anchor_avoided"]) \
        == (0, None, False)


def test_majority_filter_renumbers_ranks_and_recomputes_best_identity():
    rec = _rec(_hit(1, "1.1", 0.991, 10.0), _hit(2, "2.1", 0.985, 20.0),
               _hit(3, "3.1", 0.97444, 70.0), _hit(4, "4.1", 0.96, 50.0), _hit(5, "5.1", 0.90, 36.0))
    out, info = SY.majority_filter(rec, 0.5, FLOOR)                    # threshold 35
    assert [(h["rank"], h["genome_id"]) for h in out["top20"]] == \
        [(1, "3.1"), (2, "4.1"), (3, "5.1")]
    assert out["best_identity"] == pytest.approx(0.9744, abs=1e-4)    # over the kept hits
    assert info["minority_best"]["genome_id"] == "2.1"


def test_majority_filter_does_not_modify_the_hit_record():
    rec = _rec(_hit(1, "1.1", 0.991, 10.0), _hit(2, "2.1", 0.985, 20.0),
               _hit(3, "3.1", 0.97, 70.0), _hit(4, "4.1", 0.90, 36.0))
    before = copy.deepcopy(rec)
    out, _ = SY.majority_filter(rec, 0.5, FLOOR)
    assert rec == before                     # hits_mapped.json keeps every hit, original ranks
    assert out is not rec and out["top20"] is not rec["top20"]


def test_majority_filter_when_the_majority_hit_already_has_the_highest_ani():
    rec = _rec(_hit(1, "1.1", 0.98, 70.0), _hit(2, "2.1", 0.97, 20.0))
    out, info = SY.majority_filter(rec, 0.5, FLOOR)
    assert _gids(out) == ["1.1"]
    assert info["minority_best"]["genome_id"] == "2.1"
    assert info["minority_anchor_avoided"] is False     # the anchor would have been 1.1 anyway


@pytest.mark.parametrize("rel", [0, None])
def test_majority_filter_disabled(rel):
    rec = _rec(_hit(1, "1.1", 0.98, 18.0), _hit(2, "2.1", 0.97, 60.0))
    out, info = SY.majority_filter(rec, rel, FLOOR)
    assert out == rec
    assert info == {"anchor_af_threshold": None, "n_minority_hits": 0, "minority_best": None,
                    "minority_anchor_avoided": False}


def test_majority_filter_without_a_hit_at_the_floor():
    rec = _rec(_hit(1, "1.1", 0.82, 60.0), _hit(2, "2.1", 0.80, 10.0))
    out, info = SY.majority_filter(rec, 0.5, FLOOR)
    assert out == rec
    assert (info["anchor_af_threshold"], info["n_minority_hits"]) == (None, 0)


PILOT_MINORITY_CASES = [
    # DESIGN 3.3: bin, minority (ANI %, AF %) the highest-ANI rule picked, majority (ANI %, AF %)
    ("maxbin2.Bin.054_sub", (98.0, 23), (97.4, 68)),
    ("maxbin2.Bin.072_sub", (96.0, 20), (95.9, 74)),
]


def _find(top, ani, af):
    hits = [h for h in top if round(h["identity"] * 100, 1) == ani and round(h["af_query"]) == af]
    assert len(hits) == 1, (ani, af)
    return hits[0]


@pytest.mark.parametrize("bin_name,minority,majority", PILOT_MINORITY_CASES)
def test_select_avoids_the_pilot_minority_anchors(bin_name, minority, majority):
    rec = _pilot_hits(bin_name)
    before = copy.deepcopy(rec)
    mino, maj = _find(rec["top20"], *minority), _find(rec["top20"], *majority)
    kn = SY.knobs_with()
    # without the filter the selector anchors on the minority organism (the pilot failure)
    raw = SY.S.select_representatives(copy.deepcopy(rec), knobs=kn)
    assert raw["selected"][0]["genome_id"] == mino["genome_id"]
    out = REAL_SELECT({"m": rec}, kn)["m"]
    assert out["selected"][0]["genome_id"] == maj["genome_id"]
    assert mino["genome_id"] not in {s["genome_id"] for s in out["selected"]}
    amax = max(h["af_query"] for h in rec["top20"] if h["identity"] >= 0.83)
    assert out["anchor_af_threshold"] == pytest.approx(max(15.0, 0.5 * amax), abs=1e-3)
    assert out["minority_best"]["genome_id"] == mino["genome_id"]
    assert out["minority_anchor_avoided"] is True and out["n_minority_hits"] >= 1
    assert out["translation_flags"] == rec.get("translation_flags", [])
    assert out["n_unmapped_hits"] == len(rec.get("unmapped_hits", []))
    assert rec == before                                    # the hit record is untouched


# ================================================================ synth: skani_search
def test_skani_search_refuses_a_used_directory(tmp_path):
    _write_bins(tmp_path / "bins", {"S__A": [("c1", 100)]})
    out = tmp_path / "iter0" / "skani"
    out.mkdir(parents=True)
    (out / "stale_raw.tsv").write_text("old")
    with pytest.raises(FileExistsError):
        SY.skani_search(str(tmp_path / "bins"), str(out), ["S__A"], threads=2)


def test_skani_search_command_and_query_set(tmp_path, monkeypatch):
    _write_bins(tmp_path / "bins", {"S__A": [("c1", 100)], "S__B": [("c1", 100)]})
    seen = {}

    def fake_run(cmd, *, log_path=None, env=None, cwd=None, check=True):
        cmd = [str(c) for c in cmd]
        seen["cmd"] = cmd
        outdir, topk = cmd[cmd.index("--outdir") + 1], cmd[cmd.index("--topk") + 1]
        with open(os.path.join(outdir, f"mag_top{topk}_skani_hits.gtdb_r226.json"), "w") as fh:
            json.dump({"S__A": {"top20": []}}, fh)
        return 0
    monkeypatch.setattr(C, "run", fake_run)
    hits, _ = SY.skani_search(str(tmp_path / "bins"), str(tmp_path / "iter0" / "skani"),
                              ["S__A"], threads=2)
    cmd = seen["cmd"]
    assert "search" in cmd and "--resume" not in cmd
    assert cmd[cmd.index("--topk") + 1] == "100"                 # DESIGN 3.1
    assert cmd[cmd.index("--min-af-search") + 1] == "0"
    assert cmd[cmd.index("--db-name") + 1] == "gtdb_r226"
    assert sorted(os.listdir(cmd[cmd.index("--mags") + 1])) == ["S__A.fa"]
    assert hits == {"S__A": {"top20": []}}
    with pytest.raises(FileNotFoundError):
        SY.skani_search(str(tmp_path / "bins"), str(tmp_path / "iter1" / "skani"), ["S__nope"],
                        threads=2)
    assert not (tmp_path / "iter1").exists()                # refused before anything is made


# ===================================================== synth: chunked skani + canonical order
def _fake_skani_run(calls, full_index=False):
    """C.run stand-in for mag_skani_hits search: one record per query FASTA, hits listed with
    an exact-ANI tie in reversed id order (skani's run-dependent tie order), and a skani log
    that says whether skani built its full marker index."""
    def fake_run(cmd, *, log_path=None, env=None, cwd=None, check=True, **kw):
        cmd = [str(c) for c in cmd]
        qdir, outdir = cmd[cmd.index("--mags") + 1], cmd[cmd.index("--outdir") + 1]
        topk, db = cmd[cmd.index("--topk") + 1], cmd[cmd.index("--db-name") + 1]
        mags = sorted(f[:-3] for f in os.listdir(qdir))
        calls.append({"outdir": outdir, "mags": mags})
        with open(os.path.join(outdir, f"skani_search.{db}.log"), "w") as fh:
            fh.write("Full index option detected\n" if full_index else "searching\n")
        recs = {}
        for m in mags:
            top = [{"rank": 1, "genome_id": "GCA_B", "ani": 97.5, "af_query": 60.0,
                    "af_ref": 50.0, "af_pass": True},
                   {"rank": 2, "genome_id": "GCA_A", "ani": 97.5, "af_query": 60.0,
                    "af_ref": 50.0, "af_pass": True},
                   {"rank": 3, "genome_id": "GCA_C", "ani": 97.5, "af_query": 70.0,
                    "af_ref": 40.0, "af_pass": True},
                   {"rank": 4, "genome_id": "GCA_D", "ani": 99.0, "af_query": 0.03,
                    "af_ref": 0.01, "af_pass": False}]
            recs[m] = {"best_ref": "GCA_B", "best_ani": 97.5, "best_align_score": 97.5,
                       "best_af_query": 60.0, "best_af_ref": 50.0, "af_pass": True,
                       "best_identity": 0.975, "n_hits": 4, "top20": top}
        with open(os.path.join(outdir, f"mag_top{topk}_skani_hits.{db}.json"), "w") as fh:
            json.dump(recs, fh)
        return 0
    return fake_run


def test_skani_search_chunks_and_canonical_order(tmp_path, monkeypatch):
    """More MAGs than `chunk` run as several calls (outdir/c<NNN>/), none above
    SKANI_MAX_QUERIES; the merged hits JSON holds every MAG once, hits in the canonical order
    (-ANI, -AF_query, -AF_ref, genome id) with ranks renumbered and the best hit re-derived."""
    _write_bins(tmp_path / "bins", {f"S__{c}": [("c1", 100)] for c in "ABCDE"})
    calls = []
    monkeypatch.setattr(C, "run", _fake_skani_run(calls))
    out = tmp_path / "iter0" / "skani"
    hits, path = SY.skani_search(str(tmp_path / "bins"), str(out), None, threads=2, chunk=2)
    assert [c["mags"] for c in calls] == [["S__A", "S__B"], ["S__C", "S__D"], ["S__E"]]
    assert [c["outdir"] for c in calls] == [str(out / f"c{i:03d}") for i in range(3)]
    assert sorted(os.listdir(out / "c001" / "query")) == ["S__C.fa", "S__D.fa"]
    assert sorted(hits) == [f"S__{c}" for c in "ABCDE"]
    assert path == str(out / "mag_top100_skani_hits.gtdb_r226.json")
    assert C.read_json(path) == hits                        # the file is what was returned
    rec = hits["S__C"]
    assert [h["genome_id"] for h in rec["top20"]] == ["GCA_D", "GCA_C", "GCA_A", "GCA_B"]
    assert [h["rank"] for h in rec["top20"]] == [1, 2, 3, 4]
    # best hit: highest ANI with af_pass, first in canonical order (GCA_D fails AF)
    assert (rec["best_ref"], rec["best_af_query"], rec["best_identity"]) == ("GCA_C", 70.0, 0.975)
    meta = C.read_json(str(out / "skani_calls.json"))
    assert meta["n_queries"] == 5 and meta["chunk"] == 2
    assert [c["mags"] for c in meta["calls"]] == [c["mags"] for c in calls]
    with pytest.raises(ValueError):
        SY.skani_search(str(tmp_path / "bins"), str(tmp_path / "x"), None,
                        chunk=SY.SKANI_MAX_QUERIES + 1)
    assert not (tmp_path / "x").exists()


def test_skani_search_single_call_keeps_the_layout(tmp_path, monkeypatch):
    """Up to `chunk` MAGs: one call in outdir itself (query/, search.log, the hits JSON), as
    before; the JSON is rewritten in the canonical order; the default chunk is 50."""
    _write_bins(tmp_path / "bins", {"S__A": [("c1", 100)], "S__B": [("c1", 100)]})
    calls = []
    monkeypatch.setattr(C, "run", _fake_skani_run(calls))
    out = tmp_path / "iter0" / "skani"
    hits, path = SY.skani_search(str(tmp_path / "bins"), str(out), ["S__A", "S__B"], threads=2)
    assert len(calls) == 1 and calls[0]["outdir"] == str(out)
    assert sorted(os.listdir(out / "query")) == ["S__A.fa", "S__B.fa"]
    assert not [n for n in os.listdir(out) if n.startswith("c0")]
    assert SY.SKANI_MAX_QUERIES == 50
    assert [h["genome_id"] for h in C.read_json(path)["S__A"]["top20"]][:2] == ["GCA_D", "GCA_C"]


def test_skani_search_refuses_a_full_index_run(tmp_path, monkeypatch):
    """A single call whose skani log says it built the full marker index fails (its hits
    differ)."""
    _write_bins(tmp_path / "bins", {"S__A": [("c1", 100)]})
    monkeypatch.setattr(C, "run", _fake_skani_run([], full_index=True))
    with pytest.raises(RuntimeError, match="full marker index"):
        SY.skani_search(str(tmp_path / "bins"), str(tmp_path / "iter0" / "skani"), ["S__A"],
                        threads=2)


def test_skani_search_refuses_a_full_index_run_in_a_later_call(tmp_path, monkeypatch):
    """Chunked: each call's own skani logs are checked, so the full-index line in the log of
    call c001 alone fails the search there; the next call does not run and neither the merged
    hits JSON nor skani_calls.json is written."""
    _write_bins(tmp_path / "bins", {f"S__{c}": [("c1", 100)] for c in "ABCDE"})
    calls, ok, bad = [], _fake_skani_run([]), _fake_skani_run([], full_index=True)

    def run(cmd, **kw):
        calls.append(cmd)
        return (bad if len(calls) == 2 else ok)(cmd, **kw)
    monkeypatch.setattr(C, "run", run)
    out = tmp_path / "iter0" / "skani"
    with pytest.raises(RuntimeError) as ei:
        SY.skani_search(str(tmp_path / "bins"), str(out), threads=2, chunk=2)
    assert str(ei.value).startswith(str(out / "c001") + os.sep), str(ei.value)
    assert "full marker index" in str(ei.value)
    assert len(calls) == 2                                  # c002 (S__E) never ran
    assert sorted(os.listdir(out)) == ["c000", "c001"]      # no merged JSON, no skani_calls.json


def test_canonical_record_is_order_free_and_leaves_input_alone():
    a = {"genome_id": "GCA_A", "ani": 97.0, "af_query": 50.0, "af_ref": 40.0, "af_pass": True}
    b = {"genome_id": "GCA_B", "ani": 97.0, "af_query": 50.0, "af_ref": 40.0, "af_pass": True}
    r1 = {"top20": [dict(b, rank=1), dict(a, rank=2)]}
    r2 = {"top20": [dict(a, rank=1), dict(b, rank=2)]}
    assert SY.canonical_record(r1) == SY.canonical_record(r2)
    assert r1["top20"][0]["genome_id"] == "GCA_B"           # input not mutated
    assert SY.canonical_record({"top20": []}) == {"top20": []}
    assert "best_ref" not in SY.canonical_record(r1)        # no best fields invented


def test_canonical_record_moves_only_exact_ani_ties_in_the_pilot_records():
    """mag_skani_hits lists hits by ANI alone, so on the pilot's raw records canonical_record
    returns a record without an exact-ANI tie as it is, and a tied record keeps its hits (as a
    multiset), their ANI order, and its best ANI, AF pass and best identity."""
    raw = C.read_json(_pilot("skani", "mag_top100_skani_hits.gtdb_r226.json"))

    def hit_set(rec):
        return sorted(json.dumps({k: v for k, v in h.items() if k != "rank"}, sort_keys=True)
                      for h in rec["top20"])
    tied = 0
    for m, rec in raw.items():
        can = SY.canonical_record(rec)
        anis = [h["ani"] for h in rec.get("top20") or []]
        if len(anis) == len(set(anis)):
            assert can == rec, m
            continue
        tied += 1
        assert hit_set(can) == hit_set(rec) and [h["ani"] for h in can["top20"]] == anis, m
        assert [h["rank"] for h in can["top20"]] == list(range(1, len(anis) + 1)), m
        for f in ("best_ani", "af_pass", "best_identity", "best_align_score", "n_hits"):
            assert can[f] == rec[f], (m, f)
    assert 0 < tied < len(raw)                              # both kinds occur in the pilot


def _many_mags_run(tmp_path, n):
    """A run whose iter0 holds n one-contig MAGs S__b00, S__b01, ... (tiny FASTAs)."""
    src = tmp_path / "many_src"
    src.mkdir()
    for i in range(n):
        C.write_fasta(str(src / f"b{i:02d}.fa"), [("c1", _seq(120 + i))])
    rd = str(tmp_path / "many_run")
    RU.init_run(rd, {"sample": "S", "bins_src": str(src)})
    return rd


def _abstaining_step1(monkeypatch):
    """run_step1's translation, selection, build and DNA fetch replaced: every MAG abstains."""
    monkeypatch.setattr(R, "translate_hits", lambda hits, amap=None: (
        {m: dict(r) for m, r in hits.items()}, {"hits_kept": 0}))
    monkeypatch.setattr(SY, "select", lambda mapped, knobs: {
        m: {"selected": [], "n_selected": 0, "tier": "below", "flags": []} for m in mapped})
    monkeypatch.setattr(SY, "build", lambda sel, synth_dir, mags: (
        {m: {"status": "abstained", "tier": "below", "flags": []} for m in mags}, {}, set()))
    monkeypatch.setattr(R, "ensure_ref_contigs", lambda gids, **kw: {})


def test_run_step1_searches_more_than_50_mags_in_calls_of_at_most_50(tmp_path, monkeypatch):
    """Production step 1 with the default chunk: 51 MAGs (> SKANI_MAX_QUERIES) run as two
    mag_skani_hits calls, iter0/skani/c000 (50 MAGs) and c001 (1), so skani never builds its
    full marker index; step1.json stamps the merged hits JSON at the usual path, which holds
    every MAG's record in the canonical hit order."""
    rd = _many_mags_run(tmp_path, SY.SKANI_MAX_QUERIES + 1)
    calls = []
    monkeypatch.setattr(C, "run", _fake_skani_run(calls))
    _abstaining_step1(monkeypatch)
    s = SY.run_step1(rd, 0, threads=2)
    sk = os.path.join(RU.iter_dir(rd, 0), "skani")
    mags = RU.list_mags(RU.bins_dir(rd, 0))
    assert [len(c["mags"]) for c in calls] == [50, 1]
    assert [c["outdir"] for c in calls] == [os.path.join(sk, "c000"), os.path.join(sk, "c001")]
    assert sum((c["mags"] for c in calls), []) == mags
    hj = os.path.join(sk, "mag_top100_skani_hits.gtdb_r226.json")
    assert (s["hits_stamp"]["path"], s["hits_stamp"]["sha256"]) == (hj, C.sha256_file(hj))
    raw = C.read_json(hj)
    assert sorted(raw) == mags and s["searched"] == len(mags) == 51
    assert {tuple(h["genome_id"] for h in r["top20"]) for r in raw.values()} == {
        ("GCA_D", "GCA_C", "GCA_A", "GCA_B")}
    assert sorted(_ij(rd, 0, "hits_mapped.json")) == mags


def test_refine_restarts_a_chunked_search_that_died_between_its_calls(tmp_path, monkeypatch):
    """A search killed in its second call leaves iter0/skani with c000 complete and c001
    partial. Step 1 never resumes it (the outdir is not empty), and refine's step-1 phase
    removes the partial iter0/skani, c<NNN> subdirectories included, without following their
    query links into iter0/bins, then searches again."""
    rd = _many_mags_run(tmp_path, SY.SKANI_MAX_QUERIES + 1)
    calls = []
    fake = _fake_skani_run(calls)

    def killed_in_the_second_call(cmd, **kw):
        if len(calls) == 1:
            raise RuntimeError("command failed (-9): mag_skani_hits search")
        return fake(cmd, **kw)
    monkeypatch.setattr(C, "run", killed_in_the_second_call)
    _abstaining_step1(monkeypatch)
    bins, it = RU.bins_dir(rd, 0), RU.iter_dir(rd, 0)
    sk = os.path.join(it, "skani")
    before = {f: C.sha256_file(f) for f in C.list_fastas(bins)}
    with pytest.raises(RuntimeError, match="-9"):
        SY.run_step1(rd, 0, threads=2)
    assert sorted(os.listdir(sk)) == ["c000", "c001"]
    assert os.listdir(os.path.join(sk, "c001", "query")) == ["S__b50.fa"]
    assert not os.path.exists(os.path.join(it, "step1.json"))
    monkeypatch.setattr(C, "run", fake)
    with pytest.raises(FileExistsError):
        SY.run_step1(rd, 0, threads=2)
    mags = RU.list_mags(bins)
    RF._phase_step1(rd, {"k": 0, "proposed": mags}, {"topk": 100, "threads": 2, "knobs": None})
    assert {f: C.sha256_file(f) for f in C.list_fastas(bins)} == before
    assert [len(c["mags"]) for c in calls] == [50, 50, 1]
    assert C.read_json(os.path.join(sk, "skani_calls.json"))["n_queries"] == 51
    assert _ij(rd, 0, "step1.json")["searched"] == 51


# =================================================================== synth: run_step1
STEP1_BINS = {"A": ["a1", "a2", "a3"], "B": ["b1", "b2"], "Z": ["z1", "z2"], "E": ["e1"]}
STEP1_BASE = {"A": 11, "B": 22, "Z": 33, "E": 44}


def _sm(b):
    return C.mag_id("S", b)


def _iter_of(path):
    return int(os.path.basename(os.path.dirname(path))[len("iter"):])


class Step1Fakes:
    """skani, the GTDB -> BV-BRC translation, the selector, the builder and the DNA fetch,
    recording what run_step1 asks of them."""

    def __init__(self, abstain=("E",)):
        self.abstain = {_sm(b) for b in abstain}
        self.drop_record = None
        self.skani, self.select_calls, self.build_calls, self.dna_calls = [], [], [], []

    @staticmethod
    def gid(mag, k):
        return f"{STEP1_BASE[mag.split(C.MAG_SEP, 1)[1]]}.{k + 1}"

    def skani_search(self, bins, outdir, mags=None, *, topk=100, threads=16, **kw):
        assert not (os.path.isdir(outdir) and os.listdir(outdir)), "step 1 needs a fresh dir"
        os.makedirs(outdir, exist_ok=True)
        k = _iter_of(outdir)
        self.skani.append({"outdir": outdir, "mags": sorted(mags), "topk": topk, "k": k})
        raw = {m: {"searched_in": k, "best_identity": 0.97,
                   "top20": [{"rank": 1, "genome_id": f"GCA_00000{k}.1", "identity": 0.97,
                              "af_query": 80.0}]}
               for m in sorted(mags) if m != self.drop_record}
        path = os.path.join(outdir, f"mag_top{topk}_skani_hits.gtdb_r226.json")
        with open(path, "w") as fh:
            json.dump(raw, fh)
        return raw, path

    def translate_hits(self, hits, amap=None):
        return ({m: dict(r, translated=True) for m, r in hits.items()},
                {"hits_kept": len(hits), "hits_unmapped": 0, "mags_best_hit_unmapped": []})

    def select(self, mapped, knobs):
        self.select_calls.append((sorted(mapped), dict(knobs)))
        out = {}
        for m, r in mapped.items():
            k = r["searched_in"]
            if m in self.abstain:
                out[m] = {"selected": [], "n_selected": 0, "tier": "below", "flags": ["abstain"],
                          "selected_in": k}
            else:
                out[m] = {"selected": [{"genome_id": self.gid(m, k), "role": "anchor"}],
                          "n_selected": 1, "tier": "species", "flags": [], "selected_in": k}
        return out

    def build(self, selection, synth_dir, mags):
        k = _iter_of(synth_dir)
        self.build_calls.append((k, sorted(mags)))
        entries = {}
        for m in mags:
            rec = selection[m]
            if not rec["n_selected"]:
                entries[m] = {"status": "abstained", "tier": rec["tier"], "flags": rec["flags"]}
            else:
                entries[m] = {"status": "built", "tier": rec["tier"], "built_in": k,
                              "genome_file": f"{m}.json"}
        return entries, {}, set()

    def ensure_ref_contigs(self, gids, *, workers=4):
        gids = sorted(set(map(str, gids)))
        self.dna_calls.append(gids)
        return {g: f"/fake/ref_contigs/{g}.fna" for g in gids}

    def install(self, monkeypatch):
        monkeypatch.setattr(SY, "skani_search", self.skani_search)
        monkeypatch.setattr(R, "translate_hits", self.translate_hits)
        monkeypatch.setattr(SY, "select", self.select)
        monkeypatch.setattr(SY, "build", self.build)
        monkeypatch.setattr(R, "ensure_ref_contigs", self.ensure_ref_contigs)
        return self


@pytest.fixture
def step1_run(tmp_path, monkeypatch):
    src = tmp_path / "bins_src"
    src.mkdir()
    for b, contigs in STEP1_BINS.items():
        C.write_fasta(str(src / f"{b}.fa"), [(c, _seq(400 + 10 * i)) for i, c in enumerate(contigs)])
    rd = str(tmp_path / "run")
    RU.init_run(rd, {"sample": "S", "bins_src": str(src)})
    return rd, Step1Fakes().install(monkeypatch)


def _next_bins(run_dir, k, prune=None):
    """iter<k>/bins = iter<k-1>/bins with prune {mag: [original contigs]} removed, rest linked."""
    prev, nb = RU.bins_dir(run_dir, k - 1), RU.bins_dir(run_dir, k)
    os.makedirs(nb)
    for m in RU.list_mags(prev):
        if prune and m in prune:
            RU.write_pruned(prev, nb, m, [C.contig_name(m, c) for c in prune[m]])
        else:
            RU.carry_forward(prev, nb, [m])


def _three_iterations(rd):
    """iter0: all searched; iter1: only A (pruned) searched; iter2: only B searched."""
    SY.run_step1(rd, 0, threads=2)
    _next_bins(rd, 1, {_sm("A"): ["a3"]})
    SY.run_step1(rd, 1, mags=[_sm("A")], threads=2)
    _next_bins(rd, 2, {_sm("B"): ["b2"]})
    SY.run_step1(rd, 2, mags=[_sm("B")], threads=2)


def _ij(rd, k, rel):
    return C.read_json(os.path.join(RU.iter_dir(rd, k), rel))


def test_run_step1_carry_forward_keeps_the_origin_over_two_carries(step1_run):
    rd, fk = step1_run
    _three_iterations(rd)
    a, b, z, e = (_sm(x) for x in "ABZE")
    sel = [_ij(rd, k, "selection.json") for k in range(3)]
    man = [_ij(rd, k, "synth/manifest.json") for k in range(3)]
    hits = [_ij(rd, k, "hits_mapped.json") for k in range(3)]
    # each iteration searches exactly what it was asked, into its own fresh skani dir
    assert [(c["k"], c["mags"]) for c in fk.skani] == \
        [(0, sorted([a, b, z, e])), (1, [a]), (2, [b])]
    assert [c["outdir"] for c in fk.skani] == \
        [os.path.join(RU.iter_dir(rd, k), "skani") for k in range(3)]
    assert fk.build_calls == [(0, sorted([a, b, z, e])), (1, [a]), (2, [b])]
    # iteration 1: everything but A carried from iter0
    for m in (b, z, e):
        assert sel[1][m]["carried_from"] == "iter0" and man[1][m]["carried_from"] == "iter0"
    assert "carried_from" not in sel[1][a] and "carried_from" not in man[1][a]
    # iteration 2: Z and E, carried twice, still name iter0; A carried once names iter1
    for m in (z, e):
        assert sel[2][m]["carried_from"] == "iter0", m
        assert man[2][m]["carried_from"] == "iter0", m
    assert sel[2][a]["carried_from"] == "iter1" and man[2][a]["carried_from"] == "iter1"
    assert "carried_from" not in sel[2][b] and "carried_from" not in man[2][b]
    # carried records are copies of the records of the iteration that built them

    def strip(d):
        return {k: v for k, v in d.items() if k not in ("carried_from", "own_refs", "ref_contigs")}
    assert strip(sel[2][z]) == strip(sel[0][z]) and strip(sel[2][a]) == strip(sel[1][a])
    assert strip(man[2][z]) == strip(man[0][z]) and strip(man[2][a]) == strip(man[1][a])
    assert hits[2][z] == hits[0][z] and hits[2][a] == hits[1][a]
    assert hits[2][b]["searched_in"] == 2 and hits[2][b]["translated"] is True
    assert sel[2][z]["selected"][0]["genome_id"] == fk.gid(z, 0)
    assert sel[2][a]["selected"][0]["genome_id"] == fk.gid(a, 1)
    assert sel[2][b]["selected"][0]["genome_id"] == fk.gid(b, 2)


def test_run_step1_manifest_own_refs_and_ref_contigs(step1_run):
    rd, fk = step1_run
    _three_iterations(rd)
    a, b, z, e = (_sm(x) for x in "ABZE")
    man = _ij(rd, 2, "synth/manifest.json")
    refs = {a: [fk.gid(a, 1)], b: [fk.gid(b, 2)], z: [fk.gid(z, 0)]}
    for m, own in refs.items():
        assert man[m]["status"] == "built"
        assert man[m]["own_refs"] == own, m
        assert man[m]["ref_contigs"] == {g: f"/fake/ref_contigs/{g}.fna" for g in own}, m
    assert man[e]["status"] == "abstained"
    assert "own_refs" not in man[e] and "ref_contigs" not in man[e]
    # the DNA of every built MAG's references is ensured, carried MAGs included
    assert fk.dna_calls[-1] == sorted(g for own in refs.values() for g in own)
    meta = man["_meta"]
    assert meta["iteration"] == 2 and meta["searched"] == [b]
    assert meta["carried"] == sorted([a, e, z]) and meta["knob_overrides"] == {}
    s = _ij(rd, 2, "step1.json")
    assert (s["n_mags"], s["searched"], s["carried"]) == (4, 1, 3)
    assert (s["built"], s["abstained"], s["failed"]) == (sorted([a, b, z]), [e], [])


def test_run_step1_summary_carries_code_provenance_and_searched_bin_stamps(step1_run,
                                                                          monkeypatch, tmp_path):
    """DESIGN 2 (review item 36a): step1.json carries common.code_provenance() and stamps of
    the input files the iteration read: the bin FASTAs it searched (carried MAGs were not
    read), and (repair round) the GTDB -> BV-BRC accession map refs.translate_hits reads and the
    GTDB taxonomy files the skani search reads, which decide the genome ids and the selection.
    An iteration that searched nothing read neither. The GB-scale skani database is not hashed
    (the manifest records its name and path)."""
    rd, fk = step1_run
    amap = tmp_path / "gtdb_acc_to_bvbrc.tsv.gz"
    amap.write_bytes(b"accession map v1\n")
    taxa = [tmp_path / "bac120_taxonomy.tsv.gz", tmp_path / "ar53_taxonomy.tsv.gz"]
    for i, t in enumerate(taxa):
        t.write_bytes(f"taxonomy {i}\n".encode())
    monkeypatch.setattr(C, "ACC_MAP", str(amap))
    monkeypatch.setattr(C, "GTDB_TAXONOMY", [str(t) for t in taxa])
    _three_iterations(rd)
    a, b, z, e = (_sm(x) for x in "ABZE")
    for k, searched in ((0, [a, b, z, e]), (1, [a]), (2, [b])):
        s = _ij(rd, k, "step1.json")
        assert {"git_head", "dirty", "files"} <= set(s["code"]), k
        assert s["code"]["files"]["mag_pipeline/synth.py"]["sha256"] == \
            C.sha256_file(SY.__file__)
        stamps = s["input_stamps"]["bins"]
        assert sorted(stamps) == sorted(searched), k
        for m in searched:
            path = os.path.join(RU.bins_dir(rd, k), f"{m}.fa")
            assert stamps[m]["sha256"] == C.sha256_file(path), (k, m)
            assert stamps[m]["size"] == os.path.getsize(path)
        assert "acc_map" in s["input_stamps"], k
        assert s["input_stamps"]["acc_map"]["sha256"] == C.sha256_file(str(amap)), k
        assert s["input_stamps"]["acc_map"]["path"] == str(amap)
        assert [x["sha256"] for x in s["input_stamps"]["gtdb_taxonomy"]] == \
            [C.sha256_file(str(t)) for t in taxa], k
        assert s["searched"] == len(searched)                 # the existing keys stay as they were
    man = _ij(rd, 2, "synth/manifest.json")
    assert man["_meta"]["code"]["files"] == _ij(rd, 2, "step1.json")["code"]["files"]
    _next_bins(rd, 3)                                         # iteration 3 searches nothing
    SY.run_step1(rd, 3, mags=[], threads=2)
    assert _ij(rd, 3, "step1.json")["input_stamps"] == {"bins": {}, "acc_map": None,
                                                        "gtdb_taxonomy": None}


def test_run_step1_unknown_mag_is_an_error(step1_run):
    rd, fk = step1_run
    SY.run_step1(rd, 0, threads=2)
    _next_bins(rd, 1)
    with pytest.raises(KeyError):
        SY.run_step1(rd, 1, mags=[_sm("A"), "S__not_a_mag"], threads=2)
    assert len(fk.skani) == 1                       # nothing searched for the bad request


def test_run_step1_cannot_carry_at_iteration_0(step1_run):
    rd, fk = step1_run
    with pytest.raises(FileNotFoundError):
        SY.run_step1(rd, 0, mags=[_sm("A")], threads=2)
    assert fk.skani == []


def test_run_step1_cannot_carry_without_the_previous_selection(step1_run):
    rd, fk = step1_run
    _next_bins(rd, 1)                               # iter0 has bins but no step-1 records
    with pytest.raises(FileNotFoundError):
        SY.run_step1(rd, 1, mags=[_sm("A")], threads=2)
    assert fk.skani == []


def test_run_step1_missing_skani_record_is_an_error(step1_run):
    rd, fk = step1_run
    fk.drop_record = _sm("Z")
    with pytest.raises(RuntimeError):
        SY.run_step1(rd, 0, threads=2)


def test_run_step1_records_knob_overrides(step1_run):
    rd, fk = step1_run
    SY.run_step1(rd, 0, threads=2, knobs={"select_all_window": 0.01})
    meta = _ij(rd, 0, "synth/manifest.json")["_meta"]
    assert meta["knob_overrides"] == {"select_all_window": 0.01}
    assert (meta["knobs"]["select_all_window"], meta["knobs"]["anchor_af_rel"],
            meta["knobs"]["cov_min"]) == (0.01, 0.5, 0.15)
    assert fk.select_calls[-1][1]["select_all_window"] == 0.01


def test_run_step1_real_selection_leaves_set_aside_hits_in_hits_mapped(step1_run, monkeypatch):
    rd, fk = step1_run
    pilot = _pilot_hits("maxbin2.Bin.054_sub")      # an already translated pilot record

    def skani(bins, outdir, mags=None, **kw):
        os.makedirs(outdir, exist_ok=True)
        return {m: copy.deepcopy(pilot) for m in mags}, os.path.join(outdir, "hits.json")
    monkeypatch.setattr(SY, "skani_search", skani)
    monkeypatch.setattr(R, "translate_hits", lambda hits, amap=None: (hits, {}))
    monkeypatch.setattr(SY, "select", REAL_SELECT)
    SY.run_step1(rd, 0, threads=2)
    a = _sm("A")
    hits, sel = _ij(rd, 0, "hits_mapped.json")[a], _ij(rd, 0, "selection.json")[a]
    assert hits["top20"] == pilot["top20"]          # competitor candidates, original ranks
    mino, maj = _find(pilot["top20"], 98.0, 23), _find(pilot["top20"], 97.4, 68)
    assert sel["selected"][0]["genome_id"] == maj["genome_id"]
    assert sel["minority_best"]["genome_id"] == mino["genome_id"]
    assert sel["minority_anchor_avoided"] is True


# ================================================= qc: run_qc output stamps (review item 48)
QC_BINS = {"X": ["x1", "x2", "x3"], "Y": ["y1", "y2"]}
QC_MAGS = ["S__X", "S__Y"]


class FakeQCTools:
    """run_checkm2 / run_gunc / run_checkm1 stand-ins. Each asserts that its output directory
    holds no earlier output, records the MAGs it was given and writes a result table whose
    values depend on the staged content (CheckM2 general completeness 50 + number of
    contigs). A tool in `fail` leaves a partial file and raises."""

    def __init__(self, fail=()):
        self.calls, self.fail = [], set(fail)

    def _start(self, tool, input_dir, out_dir):
        assert not (os.path.isdir(out_dir) and os.listdir(out_dir)), \
            f"{tool} run into a directory with earlier output: {os.listdir(out_dir)}"
        mags = sorted(C.fasta_stem(f) for f in C.list_fastas(input_dir))
        self.calls.append((tool, mags))
        os.makedirs(out_dir, exist_ok=True)
        if tool in self.fail:
            open(os.path.join(out_dir, "partial.out"), "w").close()
            raise RuntimeError(f"{tool} crashed")
        return {m: len(C.fasta_lengths(os.path.join(input_dir, f"{m}.fa"))) for m in mags}

    def checkm2(self, input_dir, out_dir, threads=16):
        n = self._start("checkm2", input_dir, out_dir)
        p = os.path.join(out_dir, "out", "quality_report.tsv")
        cols = ["Name", "Completeness_General", "Completeness_Specific",
                "Completeness_Model_Used", "Contamination"]
        C.write_tsv(p, [{"Name": m, "Completeness_General": 50.0 + c,
                         "Completeness_Specific": 60.0 + c,
                         "Completeness_Model_Used": CHECKM2_MODEL_USED["general"],
                         "Contamination": c / 10} for m, c in n.items()], cols)
        C.write_json(os.path.join(out_dir, Q.CHECKM2_RECIPE_FILE), {"recipe": Q.CHECKM2_RECIPE})
        return p

    def gunc(self, input_dir, out_dir, threads=16):
        n = self._start("gunc", input_dir, out_dir)
        cols = ["genome", "taxonomic_level", "clade_separation_score", "contamination_portion",
                "reference_representation_score", "pass.GUNC"]
        C.write_tsv(os.path.join(out_dir, "GUNC.progenomes_2.1.maxCSS_level.tsv"),
                    [{"genome": m, "taxonomic_level": "kingdom", "clade_separation_score": 0.1,
                      "contamination_portion": 0.0, "reference_representation_score": 0.9,
                      "pass.GUNC": "True" if c < 3 else "False"} for m, c in n.items()], cols)
        return out_dir

    def checkm1(self, input_dir, out_dir, threads=16, force=False, pplacer_threads=1):
        n = self._start("checkm1", input_dir, out_dir)
        p = os.path.join(out_dir, "qa.tsv")
        C.write_tsv(p, [{"Bin Id": m, "Completeness": 40.0 + c, "Contamination": c / 5}
                        for m, c in n.items()], ["Bin Id", "Completeness", "Contamination"])
        return p

    def install(self, monkeypatch):
        monkeypatch.setattr(Q, "run_checkm2", self.checkm2)
        monkeypatch.setattr(Q, "run_gunc", self.gunc)
        monkeypatch.setattr(Q, "run_checkm1", self.checkm1)
        return self


@pytest.fixture
def qc_run(tmp_path):
    src = tmp_path / "bins_src"
    src.mkdir()
    for b, contigs in QC_BINS.items():
        C.write_fasta(str(src / f"{b}.fa"), [(c, "ACGT" * 300) for c in contigs])
    rd = str(tmp_path / "run")
    RU.init_run(rd, {"sample": "S", "bins_src": str(src)})
    return rd, os.path.join(RU.iter_dir(rd, 0), "qc")


def _drop_last_contig(rd, mag, k=0):
    p = os.path.join(RU.bins_dir(rd, k), f"{mag}.fa")
    C.write_fasta(p, [(n, s) for n, _, s in C.read_fasta(p)][:-1])


def _hand_run(tools, qd, rd, mags, names=("checkm2", "gunc")):
    """QC outputs as the pilot's hand-run iteration-0 QC (or the old run_qc) left them: staged
    by stage_input, no input stamp."""
    inp = os.path.join(qd, "input")
    Q.stage_input(RU.bins_dir(rd, 0), inp, mags)
    for t in names:
        getattr(tools, t)(inp, os.path.join(qd, t))
    tools.calls.clear()


def test_run_qc_reruns_the_tools_whose_output_was_made_for_another_mag_set(qc_run, monkeypatch,
                                                                         capsys):
    """The finding's reproduction: CheckM2 and GUNC outputs made for S__X alone, then QC of S__X
    and S__Y. Reusing them left S__Y without values (every later gate: 'missing CheckM2
    values', FROZEN_QC)."""
    rd, qd = qc_run
    tools = FakeQCTools().install(monkeypatch)
    _hand_run(tools, qd, rd, ["S__X"])
    rows = {r["mag"]: r for r in Q.run_qc(rd, 0)}
    assert tools.calls == [("checkm2", QC_MAGS), ("gunc", QC_MAGS)]
    assert rows["S__Y"]["checkm2_completeness"] == 52.0 and rows["S__Y"]["gunc_pass"] is True
    for t in ("checkm2", "gunc"):
        stamp = C.read_json(os.path.join(qd, t, Q.QC_STAMP))
        assert stamp["mags"] == QC_MAGS
        assert stamp["files"] == {f"{m}.fa": C.sha256_file(os.path.join(qd, "input", f"{m}.fa"))
                                  for m in QC_MAGS}
    err = capsys.readouterr().err
    assert "checkm2: rerun (no input stamp, and its MAG set differs" in err
    assert "gunc: rerun (no input stamp, and its MAG set differs" in err


def test_run_qc_reuses_a_stamped_output_only_for_the_same_staged_content(qc_run, monkeypatch,
                                                                       capsys):
    rd, qd = qc_run
    tools = FakeQCTools().install(monkeypatch)
    first = Q.run_qc(rd, 0)
    assert [t for t, _ in tools.calls] == ["checkm2", "gunc"]
    x_fa = os.path.join(qd, "input", "S__X.fa")
    ino = os.stat(x_fa).st_ino
    capsys.readouterr()
    assert Q.run_qc(rd, 0) == first and len(tools.calls) == 2          # nothing rerun
    assert os.stat(x_fa).st_ino == ino            # an unchanged staging is left as it is
    err = capsys.readouterr().err
    assert "checkm2: reused (its input stamp matches the staged inputs)" in err
    assert "gunc: reused (its input stamp matches the staged inputs)" in err
    _drop_last_contig(rd, "S__X")                  # same MAG names, other content
    rows = {r["mag"]: r for r in Q.run_qc(rd, 0)}
    assert tools.calls[2:] == [("checkm2", QC_MAGS), ("gunc", QC_MAGS)]
    assert rows["S__X"]["checkm2_completeness"] == 52.0 and rows["S__X"]["n_contigs"] == 2
    assert "its input stamp differs from the staged inputs (content changed: S__X.fa)" in \
        capsys.readouterr().err


def _tree(root):
    """{relative path: sha256, or 'link:<target>' for a symlink} of every file under root."""
    out = {}
    for dp, dns, fns in os.walk(root):
        for n in dns + fns:
            p = os.path.join(dp, n)
            rel = os.path.relpath(p, root)
            if os.path.islink(p):
                out[rel] = f"link:{os.readlink(p)}"
            elif os.path.isfile(p):
                out[rel] = C.sha256_file(p)
    return out


def test_run_qc_reruns_checkm2_made_before_the_recipe(qc_run, monkeypatch, capsys):
    """A CheckM2 output of the same staging but without checkm2_recipe.json (every output made
    before 1c4c896) is rerun when no record used qc/; GUNC, recipe or not, is reused."""
    rd, qd = qc_run
    tools = FakeQCTools().install(monkeypatch)
    first = Q.run_qc(rd, 0)
    os.remove(os.path.join(qd, "checkm2", Q.CHECKM2_RECIPE_FILE))
    capsys.readouterr()
    assert Q.run_qc(rd, 0) == first
    assert [t for t, _ in tools.calls] == ["checkm2", "gunc", "checkm2"]
    assert Q.checkm2_recipe_state(os.path.join(qd, "checkm2"))[0]
    err = capsys.readouterr().err
    assert "checkm2: rerun (its input stamp matches the staged inputs, but no checkm2_recipe.json" in err
    assert "gunc: reused (its input stamp matches the staged inputs)" in err
    C.write_json(os.path.join(qd, "checkm2", Q.CHECKM2_RECIPE_FILE), {"recipe": 0})   # another recipe
    Q.run_qc(rd, 0)
    assert [t for t, _ in tools.calls][3:] == ["checkm2"]


@pytest.mark.parametrize("record", [r for r, _ in Q.QC_USED_BY])
def test_run_qc_refuses_checkm2_of_another_recipe_once_a_record_used_it(qc_run, monkeypatch, record):
    """Once the gate, the audit or the pruning ran on qc/, a pre-recipe CheckM2 output is neither
    reused nor removed: run_qc raises before anything is touched (GUNC stale or not)."""
    rd, qd = qc_run
    tools = FakeQCTools().install(monkeypatch)
    Q.run_qc(rd, 0)
    it = RU.iter_dir(rd, 0)
    os.makedirs(os.path.dirname(os.path.join(it, record)), exist_ok=True)
    C.write_json(os.path.join(it, record), {})
    os.remove(os.path.join(qd, "checkm2", Q.CHECKM2_RECIPE_FILE))
    os.remove(os.path.join(qd, "gunc", Q.QC_STAMP))          # a stale GUNC output must survive too
    before = _tree(rd)
    with pytest.raises(Q.CheckM2RecipeError, match="neither reused nor removed"):
        Q.run_qc(rd, 0)
    assert _tree(rd) == before and len(tools.calls) == 2


def test_run_qc_reuses_a_stampless_output_only_for_the_staged_set_and_content(qc_run,
                                                                            monkeypatch, capsys):
    """Outputs from before stamps (the pilot's hand-run iteration-0 QC, every QC of the old
    run_qc) are reused, as before, when their MAG set is the staged set and the staging is
    unchanged; they are never stamped (nothing checked their bytes)."""
    rd, qd = qc_run
    tools = FakeQCTools().install(monkeypatch)
    _hand_run(tools, qd, rd, QC_MAGS)
    x_fa = os.path.join(qd, "input", "S__X.fa")
    ino = os.stat(x_fa).st_ino
    rows = {r["mag"]: r for r in Q.run_qc(rd, 0)}
    assert tools.calls == [] and rows["S__X"]["checkm2_completeness"] == 53.0
    assert os.stat(x_fa).st_ino == ino
    assert not any(os.path.exists(os.path.join(qd, t, Q.QC_STAMP)) for t in ("checkm2", "gunc"))
    assert "checkm2: reused (no input stamp (made before stamps); its MAG set is the staged " \
           "set and the staging is unchanged)" in capsys.readouterr().err
    _drop_last_contig(rd, "S__X")                  # the staging changes: made from other bytes
    rows = {r["mag"]: r for r in Q.run_qc(rd, 0)}
    assert tools.calls == [("checkm2", QC_MAGS), ("gunc", QC_MAGS)]
    assert rows["S__X"]["checkm2_completeness"] == 52.0
    assert "checkm2: rerun (no input stamp, and the inputs were restaged just now" in \
        capsys.readouterr().err


def test_run_qc_does_not_read_a_stale_output_of_a_tool_not_asked_for(qc_run, monkeypatch,
                                                                    capsys):
    """A tool not asked for: its output is read while its stamp matches the staging; a stale
    one is not read and is removed, not only skipped (the audit reads qc/gunc and refine reads
    iter0/qc/checkm1 directly, not through qc.tsv)."""
    rd, qd = qc_run
    tools = FakeQCTools().install(monkeypatch)
    Q.run_qc(rd, 0, checkm1=True)
    assert [t for t, _ in tools.calls] == ["checkm2", "gunc", "checkm1"]
    rows = {r["mag"]: r for r in Q.run_qc(rd, 0, gunc=False)}             # still current: read
    assert rows["S__X"]["gunc_pass"] is False and rows["S__X"]["checkm1_completeness"] == 43.0
    _drop_last_contig(rd, "S__X")
    tools.calls.clear()
    capsys.readouterr()
    rows = {r["mag"]: r for r in Q.run_qc(rd, 0, gunc=False)}
    assert tools.calls == [("checkm2", QC_MAGS)]
    for m in QC_MAGS:
        assert rows[m]["gunc_pass"] is None and rows[m]["gunc_level"] is None
        assert rows[m]["checkm1_completeness"] is None
    err = capsys.readouterr().err
    assert "gunc: not read (its input stamp differs" in err and "gunc not asked for" in err
    assert "checkm1: not read (its input stamp differs" in err
    assert not os.path.lexists(os.path.join(qd, "gunc"))
    assert not os.path.lexists(os.path.join(qd, "checkm1"))


def test_run_qc_stamps_only_a_finished_tool_and_clears_a_failed_ones_output(qc_run,
                                                                           monkeypatch):
    rd, qd = qc_run
    tools = FakeQCTools(fail={"gunc"}).install(monkeypatch)
    with pytest.raises(RuntimeError, match="gunc crashed"):
        Q.run_qc(rd, 0)
    assert os.path.isfile(os.path.join(qd, "checkm2", Q.QC_STAMP))
    assert not os.path.exists(os.path.join(qd, "gunc", Q.QC_STAMP))
    tools.fail.clear()
    tools.calls.clear()
    rows = {r["mag"]: r for r in Q.run_qc(rd, 0)}       # the stub asserts gunc/ was cleared
    assert tools.calls == [("gunc", QC_MAGS)]           # CheckM2 kept: its stamp matches
    assert rows["S__Y"]["gunc_pass"] is True
    assert not os.path.exists(os.path.join(qd, "gunc", "partial.out"))


def test_run_qc_removes_a_stampless_output_when_the_staging_changes_asked_for_or_not(
        qc_run, monkeypatch, capsys):
    """A stamp-less output is stale once the staging changes, and only the call that restages
    can tell: that call removes it, also for a tool not asked for, so a later call (staging
    unchanged, MAG set equal) cannot take it for current."""
    rd, qd = qc_run
    tools = FakeQCTools().install(monkeypatch)
    _hand_run(tools, qd, rd, QC_MAGS)
    _drop_last_contig(rd, "S__X")
    rows = {r["mag"]: r for r in Q.run_qc(rd, 0, gunc=False)}
    assert tools.calls == [("checkm2", QC_MAGS)] and rows["S__X"]["gunc_pass"] is None
    assert not os.path.lexists(os.path.join(qd, "gunc"))
    assert "gunc: not read (no input stamp, and the inputs were restaged just now" in \
        capsys.readouterr().err
    rows = {r["mag"]: r for r in Q.run_qc(rd, 0)}
    assert tools.calls == [("checkm2", QC_MAGS), ("gunc", QC_MAGS)]
    assert rows["S__X"]["gunc_pass"] is True       # 2 contigs now; the stale table said False
    assert "gunc: run (no output yet)" in capsys.readouterr().err


@pytest.mark.parametrize("crash", ["after staging", "in checkm2"])
def test_run_qc_after_a_crash_never_reuses_a_stampless_output_of_the_old_staging(
        qc_run, monkeypatch, crash):
    """The stamp-less outputs are removed before the staging changes: a crash right after the
    restaging, or in the tool run that follows it, cannot leave them beside the new inputs,
    where the next call would find the staging unchanged and the MAG set equal."""
    rd, qd = qc_run
    tools = FakeQCTools().install(monkeypatch)
    _hand_run(tools, qd, rd, QC_MAGS)
    _drop_last_contig(rd, "S__X")
    real_stage = Q.stage_input
    if crash == "after staging":
        def stage_then_crash(*a, **kw):
            real_stage(*a, **kw)
            raise RuntimeError("killed after staging")
        monkeypatch.setattr(Q, "stage_input", stage_then_crash)
    else:
        tools.fail.add("checkm2")
    with pytest.raises(RuntimeError, match="killed after staging|checkm2 crashed"):
        Q.run_qc(rd, 0)
    assert not os.path.lexists(os.path.join(qd, "gunc"))
    monkeypatch.setattr(Q, "stage_input", real_stage)
    tools.fail.clear()
    tools.calls.clear()
    rows = {r["mag"]: r for r in Q.run_qc(rd, 0)}
    assert tools.calls == [("checkm2", QC_MAGS), ("gunc", QC_MAGS)]
    assert rows["S__X"]["checkm2_completeness"] == 52.0 and rows["S__X"]["gunc_pass"] is True


def test_run_qc_refuses_a_mag_without_a_fasta_before_running_any_tool(qc_run, monkeypatch):
    rd, qd = qc_run
    tools = FakeQCTools().install(monkeypatch)
    with pytest.raises(FileNotFoundError, match="S__Q"):
        Q.run_qc(rd, 0, mags=["S__X", "S__Q"])
    assert tools.calls == []


def test_run_qc_refuses_to_restage_an_iteration_the_gate_decided_on(qc_run, monkeypatch):
    """After the gate (iter<k>/gate.json, k >= 1) a rejected proposal's bins FASTA is reverted
    while qc/ stays the record of the proposals the gate decided on (DESIGN 5.1; on the pilot 9
    reverted MAGs in 8 of 16 gated iterations): a manual run_qc there must not restage and
    rerun over that record. Unchanged bins are still reused."""
    rd, _ = qc_run
    tools = FakeQCTools().install(monkeypatch)
    b1 = RU.bins_dir(rd, 1)
    os.makedirs(b1)
    for m in QC_MAGS:
        shutil.copy(os.path.join(RU.bins_dir(rd, 0), f"{m}.fa"), b1)
    first = Q.run_qc(rd, 1)
    qd = os.path.join(RU.iter_dir(rd, 1), "qc")
    C.write_json(os.path.join(RU.iter_dir(rd, 1), "gate.json"), {"iteration": 1, "gate": {}})
    tools.calls.clear()
    assert Q.run_qc(rd, 1) == first and tools.calls == []          # nothing changed: reused
    _drop_last_contig(rd, "S__X", k=1)                             # the gate's revert
    tsv = open(os.path.join(qd, "qc.tsv")).read()
    with pytest.raises(RuntimeError, match="the QC gate has run"):
        Q.run_qc(rd, 1)
    with pytest.raises(RuntimeError, match="the QC gate has run"):
        Q.run_qc(rd, 1, mags=["S__Y"])                             # another MAG set: a restage
    assert tools.calls == [] and open(os.path.join(qd, "qc.tsv")).read() == tsv
    assert all(os.path.isfile(os.path.join(qd, t, Q.QC_STAMP)) for t in ("checkm2", "gunc"))


@pytest.mark.parametrize("marker,used_by", [("audit/audit.json", "the contig audit has run"),
                                            ("refine.json", "the pruning has run")])
def test_run_qc_refuses_to_restage_iteration_0_once_the_loop_used_its_qc(qc_run, monkeypatch,
                                                                        marker, used_by):
    """Repair round: iteration 0's qc/ is a record later steps read. The iteration-0 audit read
    qc/gunc (audit/audit.json), the pruning wrote refine.json, and every later gate compares
    with iter0/qc/qc.tsv. Once those exist, a manual run_qc of another MAG set must not remove
    the hand-run (stamp-less) outputs and rerun the tools on that set (restoring them took
    ~14 minutes of CheckM2 and GUNC on the pilot), nor rerun over changed bins. The full set is
    still a pure reuse (a resume of the pilot runs)."""
    rd, qd = qc_run
    tools = FakeQCTools().install(monkeypatch)
    _hand_run(tools, qd, rd, QC_MAGS)
    logs = [os.path.join(qd, t, "hand_run.log") for t in ("checkm2", "gunc")]
    for p in logs:
        with open(p, "w") as fh:
            fh.write("hand-run log\n")
    first = Q.run_qc(rd, 0)
    assert tools.calls == []
    used = os.path.join(RU.iter_dir(rd, 0), *marker.split("/"))
    os.makedirs(os.path.dirname(used), exist_ok=True)
    C.write_json(used, {"iteration": 0})
    inp = os.path.join(qd, "input")

    def snapshot():
        return ({f: C.sha256_file(os.path.join(inp, f)) for f in sorted(os.listdir(inp))},
                open(os.path.join(qd, "qc.tsv"), "rb").read(),
                {t: sorted(os.listdir(os.path.join(qd, t))) for t in ("checkm2", "gunc")})
    before = snapshot()
    with pytest.raises(RuntimeError, match=used_by) as exc:
        Q.run_qc(rd, 0, mags=["S__X"])                             # another MAG set
    assert "S__Y" in str(exc.value)                                # names the MAG that differs
    assert tools.calls == [] and snapshot() == before and all(map(os.path.isfile, logs))
    assert Q.run_qc(rd, 0) == first and tools.calls == []          # the full set: a pure reuse
    assert snapshot() == before
    _drop_last_contig(rd, "S__X")                                  # iteration 0's bins changed
    with pytest.raises(RuntimeError, match=used_by) as exc:
        Q.run_qc(rd, 0)
    assert "S__X" in str(exc.value) and "differs" in str(exc.value)
    assert tools.calls == [] and snapshot() == before and all(map(os.path.isfile, logs))
    assert not any(os.path.exists(os.path.join(qd, t, Q.QC_STAMP)) for t in ("checkm2", "gunc"))


def test_run_qc_after_the_gate_refuses_a_plain_call_over_every_bin(qc_run, monkeypatch):
    """At k >= 1 the bins hold every MAG and qc/input only the proposed ones, so a plain
    `qc --iter k` (no --mags) after the gate asks for MAGs QC never staged there: refused,
    naming them (repair round: the message names the differing MAG set), nothing touched."""
    rd, _ = qc_run
    tools = FakeQCTools().install(monkeypatch)
    b1 = RU.bins_dir(rd, 1)
    os.makedirs(b1)
    for m in QC_MAGS:
        shutil.copy(os.path.join(RU.bins_dir(rd, 0), f"{m}.fa"), b1)
    Q.run_qc(rd, 1, mags=["S__X"])                                 # the proposed MAG only
    qd = os.path.join(RU.iter_dir(rd, 1), "qc")
    C.write_json(os.path.join(RU.iter_dir(rd, 1), "gate.json"), {"iteration": 1, "gate": {}})
    tools.calls.clear()
    tsv = open(os.path.join(qd, "qc.tsv"), "rb").read()
    with pytest.raises(RuntimeError, match="the QC gate has run") as exc:
        Q.run_qc(rd, 1)
    assert "S__Y asked for but not staged there" in str(exc.value)
    assert "differs" not in str(exc.value)
    assert tools.calls == [] and open(os.path.join(qd, "qc.tsv"), "rb").read() == tsv
    assert sorted(os.listdir(os.path.join(qd, "input"))) == ["S__X.fa"]


def test_run_qc_at_iteration_0_is_not_refused_for_an_audit_dir_without_its_record(qc_run,
                                                                                monkeypatch):
    """clone_run hard-links iteration 0, its audit's PAFs included, into a new run dir before
    that run's own QC and audit. Only the records that used iter0/qc (audit/audit.json,
    refine.json) stop a restage, so such a dir keeps item 48's rerun on another MAG set."""
    rd, qd = qc_run
    tools = FakeQCTools().install(monkeypatch)
    _hand_run(tools, qd, rd, QC_MAGS)
    paf = os.path.join(RU.iter_dir(rd, 0), "audit", "contigs_vs_panel.paf.gz")
    os.makedirs(os.path.dirname(paf))
    open(paf, "wb").close()
    Q.run_qc(rd, 0, mags=["S__X"])
    assert tools.calls == [("checkm2", ["S__X"]), ("gunc", ["S__X"])]


# ======================================================== synth: build (review item 39)
class BuildStubs:
    """refs.ensure_genomes and build_for_asv stand-ins. ensure_genomes writes the genome cache
    file of every gid it succeeds for (a gid in fail_first fails on its first request only,
    one in fail_always every time); build_for_asv records its calls and fails the test when a
    selected genome is not in the cache it was given (the real one would fetch it from BV-BRC
    and write the cache with a plain open())."""

    def __init__(self, fail_first=(), fail_always=()):
        self.fail_first, self.fail_always = set(fail_first), set(fail_always)
        self.ensure_calls, self.build_calls, self.requested = [], [], set()

    def ensure_genomes(self, gids, *, builder="fast", workers=4):
        gids = sorted(set(map(str, gids)))
        self.ensure_calls.append(gids)
        out = {}
        for g in gids:
            first = g not in self.requested
            self.requested.add(g)
            if g in self.fail_always or (first and g in self.fail_first):
                out[g] = {"error": f"RuntimeError: BV-BRC unreachable for {g}"}
                continue
            path = os.path.join(C.GENOME_CACHE, f"{g}.json")
            os.makedirs(C.GENOME_CACHE, exist_ok=True)
            with open(path, "w") as fh:
                json.dump({"id": g, "features": []}, fh)
            out[g] = {"path": path, "source": "fetched"}
        return out

    def build_for_asv(self, asv, rec, *, genome_cache_dir, builder, pfunc=None, digests=None):
        gids = [str(s["genome_id"]) for s in rec["selected"]]
        for g in gids:
            assert os.path.isfile(os.path.join(genome_cache_dir, f"{g}.json")), \
                f"build_for_asv given {g}, which is not in the genome cache: it would fetch it"
        self.build_calls.append((asv, gids, genome_cache_dir, builder, pfunc))
        if digests is not None:
            digests.update({g: f"digest-{g}" for g in gids})
        return {"status": "built", "tier": rec["tier"], "flags": rec["flags"],
                "n_genomes": len(gids), "genomes": gids, "failed": [],
                "genome_file": f"{asv}.json", "provenance_file": f"provenance/{asv}.json"}

    def install(self, monkeypatch):
        import build_synthetic_genomes as BSG
        monkeypatch.setattr(R, "ensure_genomes", self.ensure_genomes)
        monkeypatch.setattr(BSG, "build_for_asv", self.build_for_asv)
        monkeypatch.setattr(BSG, "_patch_taxonomy_viz", lambda: None)

        def no_fetch(*a, **k):
            raise AssertionError("BSG.build_genome / fetch_source_genome called by synth.build")
        monkeypatch.setattr(BSG, "build_genome", no_fetch)
        monkeypatch.setattr(BSG, "fetch_source_genome", no_fetch)
        return self


def _bsel(*gids, tier="species"):
    return {"selected": [{"genome_id": g, "role": "anchor" if i == 0 else "tie"}
                         for i, g in enumerate(gids)],
            "n_selected": len(gids), "tier": tier if gids else "below",
            "flags": [] if gids else ["abstain_below_family"]}


def test_build_uses_only_genomes_ensure_genome_placed_in_the_cache(tmp_path, monkeypatch):
    """DESIGN 2 (caches written atomically, by refs.ensure_genome only): synth.build retries a
    failed ensure once, hands build_for_asv only references whose cache file exists, and treats
    a reference that still fails like build_for_asv treats a fetch failure ('failed' list; no
    reference left: status failed). selection records are not modified."""
    st = BuildStubs(fail_first={"2.1"}, fail_always={"4.1"}).install(monkeypatch)
    sel = {"S__M1": _bsel("1.1", "2.1"),        # 2.1 fails once, the retry gets it
           "S__M2": _bsel("3.1", "4.1"),        # 4.1 never arrives: built from 3.1 alone
           "S__M3": _bsel("4.1"),               # nothing left: failed, builder never called
           "S__M4": _bsel()}                     # abstained
    before = copy.deepcopy(sel)
    synth_dir = str(tmp_path / "iter0" / "synth")
    entries, digests, conflicts = SY.build(sel, synth_dir, sorted(sel))
    assert st.ensure_calls == [["1.1", "2.1", "3.1", "4.1"], ["2.1", "4.1"]]   # one retry
    assert [(m, g) for m, g, *_ in st.build_calls] == [("S__M1", ["1.1", "2.1"]),
                                                      ("S__M2", ["3.1"])]
    assert all(d == C.GENOME_CACHE and b == "fast" and p is None
               for _, _, d, b, p in st.build_calls)
    assert sel == before                                     # selection.json is written from it
    e1, e2, e3, e4 = (entries[m] for m in ("S__M1", "S__M2", "S__M3", "S__M4"))
    assert e1["status"] == "built" and e1["fetch_errors"] == {} and e1["failed"] == []
    assert e2["status"] == "built" and e2["genomes"] == ["3.1"]
    assert list(e2["fetch_errors"]) == ["4.1"] and "unreachable" in e2["fetch_errors"]["4.1"]
    assert [f["genome_id"] for f in e2["failed"]] == ["4.1"]
    assert e3["status"] == "failed" and e3["selected"] == ["4.1"]
    assert e3["reason"] == "no source genome could be built"
    assert [f["genome_id"] for f in e3["failed"]] == ["4.1"] and list(e3["fetch_errors"]) == ["4.1"]
    assert e4["status"] == "abstained"
    assert digests == {"1.1": "digest-1.1", "2.1": "digest-2.1", "3.1": "digest-3.1"}
    assert conflicts == set()


def test_build_attaches_gene_dna_from_the_store(tmp_path, monkeypatch):
    """Gene DNA (2026-12-10): synth.build fetches the sources missing from the store first
    (gene_seqs.ensure; one retry), builds under gene_seqs.patch, and records gene_dna in the
    entry. A source never fetched is built without DNA and listed in missing_sources."""
    import gzip
    import build_synthetic_genomes as BSG
    from mag_pipeline import gene_seqs as G
    st = BuildStubs().install(monkeypatch)
    store = str(tmp_path / "gene_seqs")
    os.makedirs(store)
    with gzip.open(os.path.join(store, "1.1.json.gz"), "wt") as fh:      # already in the store
        json.dump({"gid": "1.1", "seqs": {"fig|1.1.peg.1": ["ATGAAA", "MK"]}}, fh)
    fetched = []

    def fetch_one(gid, s):
        fetched.append(gid)
        if gid == "3.1":
            return dict(gid=gid, status="error", error="RuntimeError: BV-BRC unreachable")
        with gzip.open(G.store_path(s, gid), "wt") as fh:
            json.dump({"gid": gid, "seqs": {f"fig|{gid}.peg.1": ["ATGCCC", "MP"]}}, fh)
        return dict(gid=gid, status="fetched")
    monkeypatch.setattr(G, "fetch_one", fetch_one)
    G._CACHE.clear()

    def build_genome(gid, cache_dir, builder):
        return {"id": gid, "features": [{"id": f"f{gid}", "aliases": [["PATRIC_id", f"fig|{gid}.peg.1"]],
                                         "dna_sequence": "", "protein_translation": ""}]}
    monkeypatch.setattr(BSG, "build_genome", build_genome)

    def build_for_asv(asv, rec, *, genome_cache_dir, builder, pfunc=None, digests=None):
        feats = [f for s in rec["selected"] for f in BSG.build_genome(str(s["genome_id"]), None, "fast")["features"]]
        os.makedirs("genome_objects", exist_ok=True)
        with open(os.path.join("genome_objects", f"{asv}.json"), "w") as fh:
            json.dump({"features": feats}, fh)
        return st.build_for_asv(asv, rec, genome_cache_dir=genome_cache_dir, builder=builder,
                                pfunc=pfunc, digests=digests)
    monkeypatch.setattr(BSG, "build_for_asv", build_for_asv)
    sel = {"S__M1": _bsel("1.1", "2.1"), "S__M2": _bsel("3.1")}
    entries, _, _ = SY.build(sel, str(tmp_path / "synth"), sorted(sel), gene_seqs_store=store)
    assert fetched == ["2.1", "3.1", "3.1"]                   # only the missing ones; 3.1 retried once
    g1, g2 = entries["S__M1"]["gene_dna"], entries["S__M2"]["gene_dna"]
    assert g1["store"] == store and g1["missing_sources"] == [] and g1["fetch_errors"] == {}
    assert g1["coverage"] == {"features": 2, "dna": 2, "protein": 2}
    assert g1["sources"]["2.1"] == {"features": 1, "dna": 1, "protein": 1, "in_store": True}
    assert g2["missing_sources"] == ["3.1"] and "unreachable" in g2["fetch_errors"]["3.1"]
    assert g2["coverage"] == {"features": 1, "dna": 0, "protein": 0}
    # off: no store, no fetch, no gene_dna field
    fetched.clear()
    entries, _, _ = SY.build(sel, str(tmp_path / "synth_off"), sorted(sel), gene_seqs_store=None)
    assert fetched == [] and "gene_dna" not in entries["S__M1"]


def test_resolve_rebuilt_only_accepted_and_same_original(tmp_path):
    from mag_pipeline import gene_seqs as G
    G._REBUILT.clear()
    root = tmp_path / "dna"
    (root / "S").mkdir(parents=True)
    gp, op = root / "S" / "S__M1.json", root / "S" / "obj.json"
    gp.write_text("{}")
    op.write_text("{}")
    orig = str(tmp_path / "final" / "obj.json")
    man = {"S__M1": {"status": "accepted", "original": {"genome_object_path": orig},
                     "genome_path": str(gp), "genome_object_path": str(op)},
           "S__M2": {"status": "rejected", "original": {"genome_object_path": orig},
                     "genome_path": str(gp), "genome_object_path": str(op)}}
    (root / "S" / "manifest.json").write_text(json.dumps(man))
    assert G.resolve_rebuilt("S", "S__M1", orig, root=str(root)) == (str(gp), str(op))
    assert G.resolve_rebuilt("S", "S__M1", str(tmp_path / "other.json"), root=str(root)) is None
    assert G.resolve_rebuilt("S", "S__M2", orig, root=str(root)) is None
    assert G.resolve_rebuilt("S", "S__M3", orig, root=str(root)) is None
    assert G.resolve_rebuilt("T", "S__M1", orig, root=str(root)) is None


def test_build_without_fetch_failures_calls_ensure_once(tmp_path, monkeypatch):
    st = BuildStubs().install(monkeypatch)
    entries, _, _ = SY.build({"S__M1": _bsel("1.1")}, str(tmp_path / "synth"), ["S__M1"])
    assert st.ensure_calls == [["1.1"]]
    assert entries["S__M1"]["status"] == "built" and entries["S__M1"]["fetch_errors"] == {}


# ============================================================ refine: _terminal_status
@pytest.mark.parametrize("summary,rounds,expected", [
    ({"guard": "IDENTITY_CONFLICT", "mag_status": "built", "status": "IDENTITY_CONFLICT"}, 0,
     "IDENTITY_CONFLICT"),
    ({"guard": "IDENTITY_CONFLICT", "mag_status": "built", "status": "IDENTITY_CONFLICT"}, 2,
     "IDENTITY_CONFLICT"),
    ({"guard": "MINORITY_ANCHOR", "mag_status": "built", "status": "MINORITY_ANCHOR"}, 0,
     "MINORITY_ANCHOR"),
    ({"guard": "FLOOR", "mag_status": "built", "status": "AUDITED"}, 1, "FLOOR"),
    ({"guard": "", "mag_status": "abstained", "status": "AUDITED"}, 0, "ABSTAINED_NO_CHANGE"),
    ({"guard": "", "mag_status": "abstained", "status": "AUDITED"}, 1, "CONVERGED"),
    ({"guard": "", "mag_status": "built", "status": "AUDITED"}, 0, "CONVERGED"),
    ({"guard": "", "mag_status": "built", "status": "AUDITED"}, 4, "CONVERGED"),
    ({"guard": None, "mag_status": "built"}, 0, "CONVERGED"),
])
def test_terminal_status(summary, rounds, expected):
    got = RF._terminal_status(summary, rounds)
    assert got == expected and got in DESIGN_FINAL_STATUSES


PILOT_TERMINAL = {
    "concoct.bin.031_sub": "IDENTITY_CONFLICT",    # majority guard fired at iter0
    "metabat2.bin.023_sub": "MINORITY_ANCHOR",     # the pilot case DESIGN 4.3 names
    "concoct.bin.090": "ABSTAINED_NO_CHANGE",      # abstained, nothing flagged, never pruned
    "metabat2.bin.028": "CONVERGED",               # built, nothing flagged
}


def test_terminal_status_on_pilot_mag_summary_rows():
    rows = {r["mag"]: r for r in C.read_tsv(_pilot("audit", "mag_summary.tsv"))}
    for b, expected in PILOT_TERMINAL.items():
        r = rows[f"{PILOT_SAMPLE}__{b}"]
        assert r["n_removed"] == "0", b
        assert RF._terminal_status(r, 0) == expected, b


# ===================================================================== refine: _revert
def _revert_fixture(base):
    """iter0 holds the accepted versions of R__X and R__Y; iter1 holds X's proposal (x3
    pruned, re-selected) and Y carried from iter0."""
    src = base / "src"
    src.mkdir(parents=True)
    C.write_fasta(str(src / "X.fa"), [("x1", _seq(500)), ("x2", _seq(400)), ("x3", _seq(300))])
    C.write_fasta(str(src / "Y.fa"), [("y1", _seq(500)), ("y2", _seq(450))])
    rd = str(base / "run")
    RU.init_run(rd, {"sample": "R", "bins_src": str(src)})
    x, y = "R__X", "R__Y"
    acc = {
        "selection.json": {x: {"selected": [{"genome_id": "1.1"}], "tier": "species"},
                           y: {"selected": [{"genome_id": "2.1"}], "tier": "genus"}},
        "hits_mapped.json": {x: {"top20": [{"rank": 1, "genome_id": "1.1"}],
                                 "best_identity": 0.97},
                             y: {"top20": [], "best_identity": None}},
        "synth/manifest.json": {"_meta": {"iteration": 0},
                                x: {"status": "built", "genome_file": "X0.json",
                                    "own_refs": ["1.1"]},
                                y: {"status": "built", "genome_file": "Y0.json",
                                    "own_refs": ["2.1"]}},
    }
    prop = {
        "selection.json": {x: {"selected": [{"genome_id": "1.9"}], "tier": "genus"},
                           y: dict(acc["selection.json"][y], carried_from="iter0")},
        "hits_mapped.json": {x: {"top20": [{"rank": 1, "genome_id": "1.9"}],
                                 "best_identity": 0.9},
                             y: acc["hits_mapped.json"][y]},
        "synth/manifest.json": {"_meta": {"iteration": 1, "searched": [x]},
                                x: {"status": "built", "genome_file": "X1.json",
                                    "own_refs": ["1.9"]},
                                y: dict(acc["synth/manifest.json"][y], carried_from="iter0")},
    }
    for k, recs in ((0, acc), (1, prop)):
        for rel, obj in recs.items():
            C.write_json(os.path.join(RU.iter_dir(rd, k), *rel.split("/")), obj)
    os.makedirs(RU.bins_dir(rd, 1))
    RU.write_pruned(RU.bins_dir(rd, 0), RU.bins_dir(rd, 1), x, [C.contig_name(x, "x3")])
    RU.carry_forward(RU.bins_dir(rd, 0), RU.bins_dir(rd, 1), [y])
    return rd, x, y, acc, prop


def _tree(root):
    out = {}
    for d, _, files in os.walk(root):
        for f in files:
            p = os.path.join(d, f)
            with open(p, "rb") as fh:
                out[os.path.relpath(p, root)] = fh.read()
    return out


def _check_reverted(rd, x, y, acc, prop):
    it1 = RU.iter_dir(rd, 1)
    b0, b1 = RU.bins_dir(rd, 0), RU.bins_dir(rd, 1)
    assert os.path.samefile(os.path.join(b1, f"{x}.fa"), os.path.join(b0, f"{x}.fa"))
    assert os.path.samefile(os.path.join(b1, f"{y}.fa"), os.path.join(b0, f"{y}.fa"))
    assert _contig_ids(os.path.join(it1, "rejected", "bins", f"{x}.fa")) == ["x1", "x2"]
    for rel in ("selection.json", "hits_mapped.json", "synth/manifest.json"):
        now = C.read_json(os.path.join(it1, *rel.split("/")))
        rej = C.read_json(os.path.join(it1, "rejected", os.path.basename(rel)))
        assert rej == {x: prop[rel][x]}, rel                # the proposal's record, kept aside
        rec = now[x]
        assert rec["reverted_from"] == "iter1", rel
        assert {k: v for k, v in rec.items() if k not in ("carried_from", "reverted_from")} \
            == acc[rel][x], rel
        if rel != "hits_mapped.json":                       # built at iter0: later carries
            assert rec["carried_from"] == "iter0", rel      # must keep that origin
        assert now[y] == prop[rel][y], rel                  # other MAGs untouched
        if "_meta" in prop[rel]:
            assert now["_meta"] == prop[rel]["_meta"]


def test_revert_restores_the_accepted_version_and_is_idempotent(tmp_path):
    rd, x, y, acc, prop = _revert_fixture(tmp_path / "a")
    it1 = RU.iter_dir(rd, 1)
    RF._revert(rd, 1, x, 0)
    first = _tree(it1)
    _check_reverted(rd, x, y, acc, prop)
    RF._revert(rd, 1, x, 0)
    assert _tree(it1) == first
    _check_reverted(rd, x, y, acc, prop)


def test_revert_completes_after_an_interrupted_attempt(tmp_path):
    rd, x, y, acc, prop = _revert_fixture(tmp_path / "clean")
    RF._revert(rd, 1, x, 0)
    clean = _tree(RU.iter_dir(rd, 1))
    rd2, *_ = _revert_fixture(tmp_path / "crashed")
    it1 = RU.iter_dir(rd2, 1)
    # a first attempt that died right after moving the proposal's FASTA aside
    os.makedirs(os.path.join(it1, "rejected", "bins"))
    os.replace(os.path.join(RU.bins_dir(rd2, 1), f"{x}.fa"),
               os.path.join(it1, "rejected", "bins", f"{x}.fa"))
    RF._revert(rd2, 1, x, 0)
    assert _tree(it1) == clean
    _check_reverted(rd2, x, y, acc, prop)


# ======================================================= refine: finalize removal split
FIN_SAMPLE = "T"
FIN_BINS = {
    "G": [("g1", 3000), ("g2", 2500), ("g3", 2000), ("g_x1", 1200), ("g_x2", 1100)],
    "H": [("h1", 3000), ("h2", 2800), ("h_x1", 1300), ("h_x2", 1250), ("h_x3", 1150),
          ("h_x4", 1050), ("h_cap", 1500)],
    "K": [("k1", 3000), ("k2", 2000), ("k_x", 1400), ("k_cap", 2500)],
    "D": [("d1", 3000), ("d2", 2000)],
    "E": [("e1", 3000)],
}
FIN_LEN = {c: L for contigs in FIN_BINS.values() for c, L in contigs}
FIN_AUDIT = {     # (bin, iteration): {contig: decision}; every other contig is kept
    ("G", 0): {"g_x1": "REMOVE_COMPETITOR"},
    ("G", 1): {"g_x2": "REMOVE_TAXONOMY"},
    ("H", 0): {"h_x1": "REMOVE_COMPETITOR"},
    ("H", 1): {"h_x2": "REMOVE_COMPETITOR"},
    ("H", 2): {"h_x3": "REMOVE_COMPETITOR", "h_x4": "REMOVE_COMP_COV", "h_cap": "KEEP_CAPPED"},
    ("K", 0): {"k_x": "REMOVE_COMPETITOR", "k_cap": "KEEP_CAPPED"},   # k_cap clean at iter1
}
FIN_QC = {        # (bin, iteration): (model, general, specific, contamination)
    ("G", 0): (SPE, 90.0, 85.0, 8.0),
    ("G", 1): (GEN, 91.0, 86.0, 6.0),       # specific 85 -> 86 like with like: accepted
    ("G", 2): (GEN, 75.0, 70.0, 5.5),       # general 91 -> 75, Q falls: rejected
    ("H", 0): (GEN, 95.0, 94.0, 9.0),
    ("H", 1): (GEN, 95.0, 94.0, 7.0),
    ("H", 2): (GEN, 95.0, 94.0, 5.0),
}


def _fb(mag):
    return mag.split(C.MAG_SEP, 1)[1]


def _fm(b):
    return C.mag_id(FIN_SAMPLE, b)


def fin_step1(run_dir, k, *, mags=None, topk=100, threads=16, knobs=None, fetch_dna=True):
    it = RU.iter_dir(run_dir, k)
    allm = RU.list_mags(RU.bins_dir(run_dir, k))
    search = sorted(allm if mags is None else mags)
    prev = RU.iter_dir(run_dir, k - 1) if k else None
    sel, hits, man = {}, {}, {}
    for m in allm:
        if m in search:
            ab = _fb(m) == "E"
            sel[m] = {"selected": [] if ab else [{"genome_id": f"{ord(_fb(m))}.{k + 1}"}],
                      "tier": "below" if ab else "species", "built_iter": k}
            hits[m] = {"top20": [], "searched_in": k}
            man[m] = {"status": "abstained" if ab else "built", "built_iter": k}
        else:
            ps = C.read_json(os.path.join(prev, "selection.json"))[m]
            sel[m] = dict(ps, carried_from=ps.get("carried_from", f"iter{k - 1}"))
            hits[m] = C.read_json(os.path.join(prev, "hits_mapped.json"))[m]
            pm = C.read_json(os.path.join(prev, "synth", "manifest.json"))[m]
            man[m] = dict(pm, carried_from=pm.get("carried_from", f"iter{k - 1}"))
    C.write_json(os.path.join(it, "selection.json"), sel)
    C.write_json(os.path.join(it, "hits_mapped.json"), hits)
    C.write_json(os.path.join(it, "synth", "manifest.json"), {"_meta": {"searched": search}, **man})
    C.write_json(os.path.join(it, "step1.json"), {"iteration": k, "searched": len(search)})


def fin_qc(run_dir, k, *, mags=None, threads=16, gunc=True, checkm1=False):
    rows = []
    for m in sorted(mags):
        lens = list(C.fasta_lengths(os.path.join(RU.bins_dir(run_dir, k), f"{m}.fa")).values())
        model, gen, spe, cont = FIN_QC.get((_fb(m), k), (GEN, 95.0, 94.0, 1.0))
        comp = spe if model == SPE else gen
        keep = comp >= 50 and cont < 10
        rows.append({"iteration": k, "mag": m, "n_contigs": len(lens), "bp": sum(lens),
                     "checkm2_model": model, "checkm2_completeness": comp,
                     "checkm2_contamination": cont, "checkm2_general_completeness": gen,
                     "checkm2_specific_completeness": spe, "gunc_pass": True,
                     "keep": keep, "hq": keep and comp >= 90 and cont < 5})
    C.write_tsv(os.path.join(RU.iter_dir(run_dir, k), "qc", "qc.tsv"), rows, Q.QC_COLUMNS)
    return rows


def fin_audit(run_dir, k, *, mags=None, rule=A.DEFAULT_RULE, params=None, threads=16):
    it = RU.iter_dir(run_dir, k)
    sel = C.read_json(os.path.join(it, "selection.json"))
    ev, summ = [], []
    for m in sorted(mags):
        status = "built" if sel[m]["selected"] else "abstained"
        plan = FIN_AUDIT.get((_fb(m), k), {})
        lens = C.fasta_lengths(os.path.join(RU.bins_dir(run_dir, k), f"{m}.fa"))
        present = {C.split_contig_name(n)[1] for n in lens}
        assert set(plan) <= present, (m, k, set(plan) - present)   # the scenario is consistent
        n_rm = n_fl = 0
        for name, L in lens.items():
            dec = plan.get(C.split_contig_name(name)[1],
                           "KEEP_OWN" if status == "built" else "KEEP_NO_EVIDENCE")
            n_rm += dec.startswith("REMOVE")
            n_fl += dec.startswith("REMOVE") or dec == "KEEP_CAPPED"
            ev.append({"iteration": k, "mag": m, "contig": name, "length": L,
                       "mag_status": status, "decision": dec, "rule": rule,
                       "reason": f"fake {dec} at iter{k}"})
        summ.append({"iteration": k, "mag": m, "mag_status": status, "n_contigs": len(lens),
                     "bp": sum(lens.values()), "n_flagged": n_fl, "n_removed": n_rm,
                     "guard": "", "status": "PRUNED" if n_rm else "AUDITED"})
    out = os.path.join(it, "audit")
    C.write_tsv(os.path.join(out, "contig_evidence.tsv"), ev, A.EVIDENCE_COLUMNS)
    C.write_tsv(os.path.join(out, "mag_summary.tsv"), summ, A.MAG_SUMMARY_COLUMNS)
    C.write_json(os.path.join(out, "audit.json"),
                 {"iteration": k, "audited": sorted(mags), "rule": rule,
                  "params": {**A.DEFAULT_PARAMS, **(params or {})}})


@pytest.fixture
def finalized(tmp_path, monkeypatch):
    """G: accepted at iter1, its iter2 proposal rejected by the gate; H: pruned twice, two
    contigs (plus a capped one) still flagged at max_iter 2; K: one removal and a capped contig
    at iter0, accepted and re-audited clean at iter1; D clean; E abstained and clean."""
    src = tmp_path / "bins_src"
    src.mkdir()
    for b, contigs in FIN_BINS.items():
        C.write_fasta(str(src / f"{b}.fa"), [(c, _seq(L)) for c, L in contigs])
    rd = str(tmp_path / "run")
    RU.init_run(rd, {"sample": FIN_SAMPLE, "bins_src": str(src)})
    monkeypatch.setattr(SY, "run_step1", fin_step1)
    monkeypatch.setattr(Q, "run_qc", fin_qc)
    monkeypatch.setattr(A, "audit_iteration", fin_audit)
    return rd, RF.refine(rd, max_iter=2, threads=2)


def _final_tsv(rd, name):
    path = os.path.join(rd, "final", name)
    with open(path) as fh:
        header = tuple(fh.readline().rstrip("\n").split("\t"))
    return header, C.read_tsv(path)


def _final_names(rd, mag):
    return {n for n, _, _ in C.read_fasta(os.path.join(rd, "final", "bins", f"{mag}.fa"))}


def test_finalize_scenario_plays_out(finalized):
    rd, st = finalized
    assert st["phase"] == "done" and st["k"] == 2 and st["stop_reason"] == "max_iter"
    assert st["accepted"] == {_fm("G"): 1, _fm("H"): 2, _fm("K"): 1, _fm("D"): 0, _fm("E"): 0}
    assert {b: st["status"][_fm(b)] for b in ("G", "H", "K", "D", "E")} == {
        "G": "FROZEN_QC", "H": "MAX_ITER", "K": "CONVERGED", "D": "CONVERGED",
        "E": "ABSTAINED_NO_CHANGE"}


def test_finalize_splits_applied_and_unapplied_removals(finalized):
    rd, _ = finalized
    h_rm, removed = _final_tsv(rd, "removed_contigs.tsv")
    h_un, unapplied = _final_tsv(rd, "unapplied_removals.tsv")
    assert h_rm == DESIGN_REMOVED_COLUMNS and h_un == DESIGN_UNAPPLIED_COLUMNS
    got_rm = sorted((_fb(r["mag"]), C.split_contig_name(r["contig"])[1], r["iteration"],
                     r["decision"]) for r in removed)
    assert got_rm == [("G", "g_x1", "0", "REMOVE_COMPETITOR"),
                      ("H", "h_x1", "0", "REMOVE_COMPETITOR"),
                      ("H", "h_x2", "1", "REMOVE_COMPETITOR"),
                      ("K", "k_x", "0", "REMOVE_COMPETITOR")]
    got_un = sorted((_fb(r["mag"]), C.split_contig_name(r["contig"])[1], r["iteration"],
                     r["decision"], r["why"]) for r in unapplied)
    assert got_un == [("G", "g_x2", "1", "REMOVE_TAXONOMY", "gate_rejected"),
                      ("H", "h_cap", "2", "KEEP_CAPPED", "capped"),   # pending in H's last audit
                      ("H", "h_x3", "2", "REMOVE_COMPETITOR", "max_iter"),
                      ("H", "h_x4", "2", "REMOVE_COMP_COV", "max_iter")]
    for r in removed + unapplied:                     # the audit's evidence row, carried over
        assert r["mag"] == C.split_contig_name(r["contig"])[0]
        assert int(r["length"]) == FIN_LEN[C.split_contig_name(r["contig"])[1]]
        assert r["rule"] == A.DEFAULT_RULE
        assert r["reason"] == f"fake {r['decision']} at iter{r['iteration']}"


def test_finalize_final_bins_are_iter0_minus_applied_removals(finalized):
    rd, _ = finalized
    _, removed = _final_tsv(rd, "removed_contigs.tsv")
    _, unapplied = _final_tsv(rd, "unapplied_removals.tsv")
    applied = collections.defaultdict(set)
    for r in removed:
        applied[r["mag"]].add(r["contig"])
    for b in FIN_BINS:
        m = _fm(b)
        start = {n for n, _, _ in C.read_fasta(os.path.join(RU.bins_dir(rd, 0), f"{m}.fa"))}
        assert _final_names(rd, m) == start - applied[m], b
    for r in unapplied:                               # an unapplied removal is still in the MAG
        assert r["contig"] in _final_names(rd, r["mag"])
    listed = {r["contig"] for r in removed + unapplied}
    assert C.contig_name(_fm("H"), "h_cap") in listed         # capped in H's last audit: pending
    assert C.contig_name(_fm("K"), "k_cap") not in listed     # re-audited (clean) at iter1


def test_finalize_summary_counts_only_applied_removals(finalized):
    rd, _ = finalized
    summ = {r["mag"]: r for r in C.read_tsv(os.path.join(rd, "final", "refine_summary.tsv"))}
    got = {b: (int(summ[_fm(b)]["n_removed"]), int(summ[_fm(b)]["bp_removed"])) for b in FIN_BINS}
    assert got == {"G": (1, FIN_LEN["g_x1"]), "H": (2, FIN_LEN["h_x1"] + FIN_LEN["h_x2"]),
                   "K": (1, FIN_LEN["k_x"]), "D": (0, 0), "E": (0, 0)}
    for b in FIN_BINS:
        r = summ[_fm(b)]
        assert int(r["bp_final"]) == int(r["bp_0"]) - int(r["bp_removed"]), b
    assert (summ[_fm("G")]["status"], summ[_fm("H")]["status"]) == ("FROZEN_QC", "MAX_ITER")


def test_finalize_summary_reads_final_completeness_under_the_iter0_model(finalized):
    rd, _ = finalized
    g = {r["mag"]: r for r in C.read_tsv(os.path.join(rd, "final", "refine_summary.tsv"))}[_fm("G")]
    assert g["checkm2_model_0"] == SPE
    assert float(g["checkm2_completeness_0"]) == 85.0
    assert float(g["checkm2_completeness_final"]) == 86.0    # iter1's specific, not general 91
    assert float(g["checkm2_contamination_final"]) == 6.0


def test_finalize_manifest_and_selection_point_to_the_accepted_versions(finalized):
    rd, _ = finalized
    man = C.read_json(os.path.join(rd, "final", "manifest.json"))
    sel = C.read_json(os.path.join(rd, "final", "selection.json"))
    for b, j in {"G": 1, "H": 2, "K": 1, "D": 0, "E": 0}.items():
        assert man[_fm(b)]["accepted_iteration"] == j and sel[_fm(b)]["accepted_iteration"] == j
    # G's genome is the one built at iter1, not the rejected iter2 proposal
    assert man[_fm("G")]["built_iter"] == 1 and sel[_fm("G")]["built_iter"] == 1
    assert _final_names(rd, _fm("G")) == {C.contig_name(_fm("G"), c)
                                          for c in ("g1", "g2", "g3", "g_x2")}


def test_finalize_trajectory_has_every_qcd_version(finalized):
    rd, _ = finalized
    traj = C.read_tsv(os.path.join(rd, "final", "trajectory.tsv"))
    got = sorted((_fb(r["mag"]), r["iteration"], r["accepted"]) for r in traj)
    assert got == sorted([(b, "0", "1") for b in FIN_BINS] +
                         [("G", "1", "1"), ("G", "2", "0"), ("H", "1", "1"), ("H", "2", "1"),
                          ("K", "1", "1")])
