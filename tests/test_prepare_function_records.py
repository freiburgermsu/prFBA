"""Offline tests for prepare_function_records.py and its builder options: where the function-string
store is looked for (function_strings.default_paths), which records a build needs, the dry run, the
opt-in fetch (through a fake BV-BRC), and the install / status commands. Synthetic fixtures only;
the real stores are not read. Run:
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_prepare_function_records.py
"""
import json
import os
import subprocess
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_synthetic_genomes as BSG  # noqa: E402
import build_synthetic_genomes_parallel as BSGP  # noqa: E402
import function_strings as F  # noqa: E402
import ncbi_taxdump as NT  # noqa: E402
import pfunc_strings as PS  # noqa: E402
import prepare_function_records as R  # noqa: E402
import select_references as S  # noqa: E402
import test_consensus_vote_strings as TV  # noqa: E402  (the shared world fixtures)
import test_function_strings as TF  # noqa: E402  (the fake BV-BRC)
import test_integration_strings as TI  # noqa: E402

FEATS = {**TV.FEATS, "2.2": [("Beta", 3)], "7.1": [("Theta", 7)]}    # 2.2: a poorer strain of Sp two
MINI = os.path.join(ROOT, "tests", "fixtures", "taxdump_mini")       # a tiny real NCBI dump
PRE_FIX = {"nodes": "/x/nodes.dmp", "names": "/x/names.dmp", "merged": None}   # every old build


# --------------------------------------------------------------------------- fixtures
def hit(rank, gid, ident, species, score=None):
    return {"rank": rank, "genome_id": gid, "taxon_id": int(gid.split(".")[0]), "organism": f"Org {gid}",
            "identity": ident, "align_score": ident * 500 if score is None else score,
            "aligned_len": 400, "edlib_identity": None,
            "lineage": {"Family": "Fam", "Genus": "Gen", "Species": species}}


HITS = {
    "asv_tie": {"asv_len": 400, "best_identity": 0.99, "midas_taxonomy": None, "rel_ab": 0.01,
                "top20": [hit(1, "1.1", 0.99, "Sp one"), hit(2, "2.2", 0.99, "Sp two"),
                          hit(3, "2.1", 0.99, "Sp two"), hit(4, "6.1", 0.97, "Sp six"),
                          hit(5, "3.1", 0.96, "Sp three")]},
    "asv_far": {"asv_len": 400, "best_identity": 0.70, "midas_taxonomy": None, "rel_ab": 0.01,
                "top20": [hit(1, "7.1", 0.70, "Sp seven")]},          # abstains: needs nothing
}
CATALOGUE = {g: [int(g.split(".")[0]), "Gen", "Fam", "Ord"]     # every anchor is in it: no taxdump
             for g in ("1.1", "2.1", "2.2", "3.1", "6.1", "7.1")}


@pytest.fixture
def world(tmp_path):
    w = TV.make_world(tmp_path, feats=FEATS)
    w["hits"] = str(w["tmp"] / "hits.json")
    with open(w["hits"], "w") as fh:
        json.dump(HITS, fh)
    w["fn_catalogue"] = TI.fn_catalogue(w, CATALOGUE)
    return w


@pytest.fixture
def bvbrc(monkeypatch):
    """BV-BRC serving the world's genomes (and counting the requests)."""
    api = TF.FakeAPI(genomes={g: TF.rows_of(g, f) for g, f in FEATS.items()})
    monkeypatch.setattr(F, "_get", api)
    return api


def drop(w, *gids):
    for g in gids:
        os.remove(F.record_path(w["records"], g))


def build(w, out, monkeypatch, *extra, parallel=False, hits=True, selection_key="role", key="role",
          pricing="e3"):
    """One builder run: (exit code, manifest or None). A refusal (SystemExit with a text) is raised."""
    argv = ["build.py", *(["--hits", w["hits"], "--selection-out", str(out) + ".audit.json"] if hits
                          else ["--selection", w["selection"]]),
            "--out-dir", str(out), "--genome-cache-dir", w["cache"], "--pfunc", "kn",
            "--pfunc-pgfam-cache", w["pgfam"], "--gene-cache", w["pgfam"], "--pfunc-no-fetch",
            "--content-key", key, "--selection-key", selection_key,
            "--content-function-dir", w["records"], "--content-function-index", w["index"], *extra]
    if key != "pgfam":
        argv += ["--content-pricing", pricing, "--content-catalogue", w["fn_catalogue"]]
    argv += ["--procs", "2", "--io-workers", "2"] if parallel else []
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.chdir(w["tmp"])
    try:
        rc = (BSGP.main if parallel else BSG.main)() or 0
    except SystemExit as e:
        if not isinstance(e.code, int):
            raise
        rc = e.code
    man = os.path.join(out, "synthetic_genome_manifest.json")
    return rc, json.load(open(man)) if os.path.exists(man) else None


def files_of(out):
    """{relative path: bytes} of a build's per-ASV files."""
    return {os.path.relpath(os.path.join(d, f), out): open(os.path.join(d, f), "rb").read()
            for d, _s, fs in os.walk(out) for f in fs if "asv_" in f}


# =========================================================================== where the store is
def touch_store(paths):
    os.makedirs(paths["records"])
    return paths


def test_the_defaults_follow_the_records(tmp_path):
    home = str(tmp_path / "repo" / "function_strings")
    permanent = F.store_paths(home)
    scratch = F.store_paths(str(tmp_path / "scratch"))
    assert [os.path.relpath(p, home) for p in permanent.values()] == \
        ["records", "fv_index.sqlite", "e3_clade_catalogue_fv.json"]

    def got(env=None):
        paths, origin = F.default_paths(env or {}, home, scratch)
        return paths["records"], paths["index"], paths["catalogue"], set(origin.values())
    # neither place has records: the permanent one is named (and will be missed there)
    assert got() == ((permanent["records"],), permanent["index"], permanent["catalogue"], {"repository"})
    touch_store(scratch)
    assert got() == ((scratch["records"],), scratch["index"], scratch["catalogue"], {"scratch"})
    touch_store(permanent)              # its index and catalogue are not there yet: still its own
    assert got() == ((permanent["records"],), permanent["index"], permanent["catalogue"], {"repository"})
    env = {"PRGR_FUNCTION_DIRS": os.pathsep.join(["/a", "/b"]), "PRGR_FUNCTION_INDEX": "/i",
           "PRGR_FUNCTION_CATALOGUE": "/c"}
    assert got(env) == (("/a", "/b"), "/i", "/c", {"environment"})
    paths, origin = F.default_paths({"PRGR_FUNCTION_INDEX": "/i"}, home, scratch)
    assert paths["records"] == (permanent["records"],) and paths["index"] == "/i"
    assert origin == {"records": "repository", "index": "environment", "catalogue": "repository"}


CODE = """import function_strings as F, pfunc_strings as PS
assert PS.DEFAULT_CATALOGUE == F.DEFAULT_CATALOGUE
F.or_default(['/x'], 'records'); print('explicit')
F.FunctionStore(log=None); F.FunctionStore(log=None); PS.catalogue_meta()
print(F.DEFAULT_DIRS[0], F.DEFAULT_ORIGIN['records'])"""


def run_code(tmp_path, code=CODE, **env):
    """Python over a checkout made of links, so that its STORE_HOME and home are temporary."""
    repo = tmp_path / "checkout"
    if not repo.exists():
        repo.mkdir()
        for f in os.listdir(ROOT):
            if f.endswith(".py"):
                os.symlink(os.path.join(ROOT, f), repo / f)
    keep = {k: v for k, v in os.environ.items() if not k.startswith("PRGR_")}
    return subprocess.run([sys.executable, "-c", code], cwd=repo, capture_output=True, text=True,
                          env={**keep, "HOME": str(tmp_path / "home"), **env})


def test_the_scratch_store_is_used_with_one_printed_notice(tmp_path):
    scratch = tmp_path / "home" / "prfba_funcvote" / "function_cache" / "fv1" / "records"
    scratch.mkdir(parents=True)
    r = run_code(tmp_path)
    assert r.returncode == 0, r.stderr
    assert r.stdout.split() == ["explicit", str(scratch), "scratch"]
    assert r.stderr.count("NOTICE") == 1 and "prepare_function_records.py install" in r.stderr
    assert str(tmp_path / "checkout" / "bvbrc_cache" / "function_strings" / "records") in r.stderr
    # no notice when the environment names every part, or the permanent store is there
    r = run_code(tmp_path, PRGR_FUNCTION_DIRS=str(scratch), PRGR_FUNCTION_INDEX=str(tmp_path / "i"),
                 PRGR_FUNCTION_CATALOGUE=str(tmp_path / "c"))
    assert r.returncode == 0 and "NOTICE" not in r.stderr and "environment" in r.stdout
    home = tmp_path / "checkout" / "bvbrc_cache" / "function_strings" / "records"
    home.mkdir(parents=True)
    r = run_code(tmp_path)
    assert r.returncode == 0 and "NOTICE" not in r.stderr
    assert r.stdout.split()[1:] == [str(home), "repository"]


def test_no_store_at_all_is_an_error_that_names_the_permanent_place(tmp_path):
    r = run_code(tmp_path)
    assert r.returncode == 1 and "FileNotFoundError" in r.stderr
    assert "checkout/bvbrc_cache/function_strings/records does not exist" in r.stderr


# =========================================================================== what a build needs
def test_tied_genomes_are_the_ones_the_selection_counts(world):
    prov = BSG.selection_provider("role", **TI.records_of(world))
    audit, _ = S.build_audit(HITS, gene_provider=prov, gene_count_fn=S.gene_count_from_provider(prov))
    ties = R.tied_genomes(HITS)
    assert ties == {"asv_tie": ["1.1", "2.2", "2.1"], "asv_far": []}
    assert set(prov.cache) == set(ties["asv_tie"])
    assert [s["genome_id"] for s in audit["asv_tie"]["selected"]] == ["1.1", "2.1"]     # 2.1: richer


def test_needed_genomes_is_what_the_builder_looks_up_and_the_references(world):
    audit = world["audit"]
    cat = PS.load_clade_catalogue(world["fn_catalogue"])
    for c in (None, cat):
        got = R.needed_genomes(audit, "role", c)
        reps = {str(s["genome_id"]) for r in audit.values() for s in r["selected"]}
        assert got["selected"] == reps and bool(got["clade"]) == (c is not None)
        assert set().union(*got.values()) == BSG.content_required_genomes(audit, key="role", catalogue=c) | reps
    # an ASV whose tie is open: each tied genome may become the reference and anchor the prior
    cat = PS.CladeCatalogue({**cat.genomes, "2.2": (22, "Gen2", "Fam2", "Ord2"),
                             **{f"{t}.1": (t, "Gen2", "Fam2", "Ord2") for t in (23, 24, 25)}})
    assert R.needed_genomes(audit, "role", cat) == got
    more = R.needed_genomes(audit, "role", cat, {"asv_n2": ["1.1", "2.1", "2.2"]})
    assert more["selected"] == got["selected"]
    assert more["clade"] - got["clade"] == {"2.2", "23.1", "24.1", "25.1"}


# =========================================================================== the builder options
@pytest.mark.parametrize("parallel", [False, True])
def test_nothing_is_fetched_without_the_option(world, bvbrc, monkeypatch, tmp_path, parallel):
    drop(world, "3.1")
    _rc, man = build(world, tmp_path / "out", monkeypatch, parallel=parallel)
    assert bvbrc.urls == [] and "function_records" not in man["_meta"]
    fs = man["_meta"]["content_meta"]["function_store"]
    assert fs["genomes_absent"] == 1 and fs["absent_examples"] == ["3.1"]
    assert "No record is fetched for this run (function_store" in man["_meta"]["content_meta"]["keep_filter"]


@pytest.mark.parametrize("parallel", [False, True])
def test_the_dry_run_lists_and_does_nothing(world, bvbrc, monkeypatch, tmp_path, capsys, parallel):
    out, ids = tmp_path / "out", tmp_path / "missing.txt"
    args = (world, out, monkeypatch, "--content-function-dry-run")
    assert build(*args, parallel=parallel) == (0, None)
    assert "every record this build needs is in the store" in capsys.readouterr().out
    drop(world, "2.1", "3.1")
    # with both options the dry run wins
    assert build(*args, str(ids), "--content-function-fetch", parallel=parallel) == (1, None)
    text = capsys.readouterr().out
    assert ids.read_text().split() == ["2.1", "3.1"] and "2 records are missing" in text
    assert "1 ASVs have a tied genome of unknown gene count" in text
    assert bvbrc.urls == [] and not out.exists() and not os.path.exists(str(out) + ".audit.json")
    assert not os.path.exists(F.record_path(world["records"], "2.1"))


def test_the_dry_run_follows_the_selection_options(world, monkeypatch, tmp_path, capsys):
    args = (world, tmp_path / "out", monkeypatch, "--content-function-dry-run")
    assert build(*args, "--no-gene-tiebreak", parallel=True) == (0, None)    # no gene count is read
    assert "tied            0 needed" in capsys.readouterr().out
    F.write_record(TV.fv1("2.2", []), world["records"], overwrite=True)      # nothing to fetch here
    assert build(*args) == (0, None)
    assert "WARNING: a build stops: 1 tied genomes have no usable record" in capsys.readouterr().out
    drop(world, "2.2")
    # the shipped selection key counts PGFams (here all are cached), and a prebuilt audit has
    # settled its ties: only the vote's genomes are needed
    assert build(*args, selection_key="pgfam") == (1, None)
    assert "ASVs have a tied genome" not in capsys.readouterr().out
    assert build(*args, selection_key="pgfam", hits=False) == (1, None)
    assert "voting          6 needed       1 without a record" in capsys.readouterr().out   # 5.1


@pytest.mark.parametrize("parallel", [False, True])
def test_a_build_that_fetches_is_the_build_of_the_full_store(world, bvbrc, monkeypatch, tmp_path,
                                                             capsys, parallel):
    _rc, want = build(world, tmp_path / "full", monkeypatch, parallel=parallel)
    drop(world, "2.1", "3.1", "7.1")
    os.remove(world["index"])
    _rc, man = build(world, tmp_path / "got", monkeypatch, "--content-function-fetch", parallel=parallel)
    assert files_of(tmp_path / "got") == files_of(tmp_path / "full") and man["asv_tie"] == want["asv_tie"]
    rep = man["_meta"]["function_records"]
    assert rep["fetch"] and rep["n_fetched"] == 3 and rep["fetch_dir"] == world["records"]
    assert rep["missing_before"] == {"tied": 1, "selected": 1, "voting": 2, "clade": 3, "all": 3}
    assert set(rep["missing"].values()) == {0} and bvbrc.peak <= 2 and len(bvbrc.urls) == 3
    assert "were fetched before the build" in man["_meta"]["content_meta"]["keep_filter"]
    assert "function_records" not in want["_meta"]
    # 4.1 is in the store and not in the catalogue; the three fetched ones are in both
    assert rep["n_records_not_in_catalogue"] == 1
    out = capsys.readouterr().out
    assert "NOT current: 1 genomes of the store are not in it (0 of them fetched now)" in out
    assert f"build-catalogue --dir {world['records']} --index {world['index']}" in out


def test_the_fetch_goes_where_it_is_told_and_the_build_reads_it(world, bvbrc, monkeypatch, tmp_path):
    drop(world, "3.1")
    new = tmp_path / "fetched_here"
    _rc, man = build(world, tmp_path / "out", monkeypatch, "--content-function-fetch",
                     "--content-function-fetch-dir", str(new), hits=False, selection_key="pgfam")
    assert os.listdir(new) == ["3.1.json.gz"] and not os.path.exists(F.record_path(world["records"], "3.1"))
    fs = man["_meta"]["content_meta"]["function_store"]
    assert fs["dirs"] == [world["records"], str(new)] and fs["absent_examples"] == ["5.1"]
    rep = man["_meta"]["function_records"]             # 5.1: BV-BRC has nothing for it, counted
    assert rep["missing"]["all"] == rep["missing"]["voting"] == 1 and rep["n_fetched"] == 1
    assert list(rep["no_record_reasons"]) == ["5.1"] and "NoUsableRows" in rep["no_record_reasons"]["5.1"]


def test_the_dry_run_counts_what_an_interrupted_fetch_left_in_its_own_directory(
        world, bvbrc, monkeypatch, tmp_path, capsys):
    """A fetch into --content-function-fetch-dir that failed part way: the dry run reads that
    directory too (and writes nothing to it), so it lists only what is still missing."""
    drop(world, "2.1", "3.1")
    new = tmp_path / "fetched_here"
    bvbrc.fail = {"3.1"}
    with pytest.raises(SystemExit, match="1 of 1 records could not be fetched"):
        build(world, tmp_path / "out", monkeypatch, "--content-function-fetch",
              "--content-function-fetch-dir", str(new))
    assert os.listdir(new) == ["2.1.json.gz"]            # the first pass is kept
    capsys.readouterr()
    ids = tmp_path / "missing.txt"
    assert build(world, tmp_path / "out", monkeypatch, "--content-function-dry-run", str(ids),
                 "--content-function-fetch", "--content-function-fetch-dir", str(new)) == (1, None)
    assert ids.read_text().split() == ["3.1"]           # not 2.1, which is in the fetch directory
    assert "reading " + str(new) in capsys.readouterr().out
    assert os.listdir(new) == ["2.1.json.gz"]


def test_a_failed_fetch_stops_the_run_before_the_build(world, bvbrc, monkeypatch, tmp_path):
    drop(world, "2.1", "3.1")
    bvbrc.fail = {"3.1"}
    with pytest.raises(SystemExit) as e:
        build(world, tmp_path / "out", monkeypatch, "--content-function-fetch")
    assert "1 of 1 records could not be fetched" in str(e.value) and "connection reset" in str(e.value)
    assert not (tmp_path / "out").exists() or os.listdir(tmp_path / "out") == []
    assert os.path.exists(F.record_path(world["records"], "2.1"))      # the first pass is kept
    bvbrc.fail, n = set(), len(bvbrc.urls)
    _rc, man = build(world, tmp_path / "out", monkeypatch, "--content-function-fetch")
    assert man["_meta"]["built"] == 1 and len(bvbrc.urls) == n + 1     # only the one still missing


def test_a_tied_genome_without_a_record_stops_a_strict_selection(world, bvbrc, monkeypatch, tmp_path):
    drop(world, "2.2")
    del bvbrc.g["2.2"]                                  # withdrawn from BV-BRC
    with pytest.raises(SystemExit) as e:
        build(world, tmp_path / "out", monkeypatch, "--content-function-fetch")
    assert "1 tied genomes have no usable record" in str(e.value) and "2.2" in str(e.value)
    _rc, man = build(world, tmp_path / "out", monkeypatch, "--content-function-fetch",
                     "--selection-no-strict")
    assert man["_meta"]["function_records"]["missing"]["tied"] == 1


def test_a_selection_on_functions_alone_needs_the_tied_genomes_only(world, bvbrc, monkeypatch, tmp_path):
    drop(world, "2.1", "3.1")
    _rc, man = build(world, tmp_path / "out", monkeypatch, "--content-function-fetch", "--content", "union",
                     key="pgfam")
    rep = man["_meta"]["function_records"]
    assert rep["needed"] == {"tied": 3, "selected": 0, "voting": 0, "clade": 0, "all": 3}
    assert rep["n_fetched"] == 1 and "content" not in man["_meta"]


@pytest.mark.parametrize("extra, kw, why", [
    (["--content-function-fetch"], dict(key="pgfam", selection_key="pgfam"), "reads no function record"),
    (["--content-function-dry-run"], dict(key="pgfam", selection_key="pgfam"), "reads no function record"),
    (["--content-function-fetch-dir", "x"], {}, "does nothing without"),
    (["--content-function-fetch", "--content-function-fetch-workers", "9"], {}, "must be 1 to 8"),
    (["--content-function-fetch", "--content-function-dir", "y"], {}, "2 record directories"),
])
def test_options_that_would_be_ignored_or_ambiguous_are_refused(world, bvbrc, monkeypatch, tmp_path,
                                                                extra, kw, why):
    with pytest.raises(SystemExit) as e:
        build(world, tmp_path / "out", monkeypatch, *extra, **kw)
    assert why in str(e.value) and bvbrc.urls == [] and not (tmp_path / "out").exists()


def test_a_mistyped_store_is_not_created(world, bvbrc, monkeypatch, tmp_path):
    world["records"] = str(tmp_path / "recrods")
    with pytest.raises(SystemExit) as e:
        build(world, tmp_path / "out", monkeypatch, "--content-function-fetch")
    assert "directory not found" in str(e.value) and not os.path.exists(world["records"])


# =========================================================================== install and status
@pytest.fixture
def old_store(world, monkeypatch):
    """The world's store with a filled index and a current catalogue: {records, index, catalogue}.
    The catalogue is stamped with taxdump_mini (the taxdb passed in is a stand-in)."""
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    st = F.FunctionStore([world["records"]], world["index"], log=None)
    st.ensure(FEATS)
    PS.build_clade_catalogue(st, out_path=world["fn_catalogue"], log=None,
                             taxdb=object())             # no taxon resolves: ranks are None
    return {"records": world["records"], "index": world["index"], "catalogue": world["fn_catalogue"]}


@pytest.mark.parametrize("mode", R.MODES)
def test_install_keeps_the_index_and_the_catalogue_valid(old_store, tmp_path, mode, monkeypatch, capsys):
    home = tmp_path / "repo" / "bvbrc_cache" / "function_strings"
    before = PS.store_digest([old_store["records"]])
    rep = R.install(str(home), mode, **old_store, log=lambda *a: None)
    new = F.store_paths(str(home))
    assert sorted(os.listdir(home)) == ["e3_clade_catalogue_fv.json", "fv_index.sqlite", "records"]
    monkeypatch.setattr(F, "_parse_record", None)        # nothing may be parsed again
    st = F.FunctionStore([new["records"]], new["index"], log=None)
    assert st.ensure(FEATS)["reused"] == len(FEATS) and st.keys("1.1", "role")
    s = R.status([new["records"]], new["index"], new["catalogue"])
    assert s["catalogue"]["current"] and s["index"]["n_records_to_index"] == 0
    assert s["origin"] == {"records": "option", "index": "option", "catalogue": "option"}
    assert R.main(["status", "--dir", new["records"], "--index", new["index"],
                   "--catalogue", new["catalogue"]]) == 0
    assert "the clade catalogue is current" in capsys.readouterr().err
    ino = [os.stat(F.record_path(d, "1.1")).st_ino for d in (old_store["records"], new["records"])]
    assert (ino[0] == ino[1]) == (mode != "copy")
    if mode != "symlink":
        meta = PS.catalogue_meta(new["catalogue"])
        assert meta["store"]["dirs"] == [new["records"]] and meta["index"] == new["index"]
        assert meta["installed"]["store_dirs_then"] == [old_store["records"]]
        assert rep["n_index_rows"] == rep["n_records"] == len(FEATS)
    assert PS.store_digest([old_store["records"]]) == before        # the old store is as it was
    with pytest.raises(SystemExit, match="installed once"):
        R.install(str(home), mode, **old_store)


def test_status_says_what_changed_and_how_to_rebuild(old_store, capsys):
    args = ["status", "--dir", old_store["records"], "--index", old_store["index"],
            "--catalogue", old_store["catalogue"]]
    F.write_record(TV.fv1("8.1", [("New", None)]), old_store["records"])
    os.remove(F.record_path(old_store["records"], "7.1"))
    assert R.main(args) == 1
    got = capsys.readouterr()
    c = json.loads(got.out)["catalogue"]
    assert (c["n_added"], c["added"], c["n_removed"], c["removed"]) == (1, ["8.1"], 1, ["7.1"])
    assert "NOT current: 1 records were added and 1 removed" in got.err
    assert f"--dir {old_store['records']} --index {old_store['index']} --out {old_store['catalogue']}" \
        in c["rebuild"]
    args[-1] += ".absent"
    assert R.main(args) == 1 and "does not exist" in capsys.readouterr().err


def test_an_interrupted_install_goes_on_and_a_changed_store_is_noticed(old_store, tmp_path, monkeypatch):
    home, real = str(tmp_path / "new"), R._put

    def stops(src, dst, mode):
        if src.endswith("3.1.json.gz"):
            raise OSError("disk went away")
        return real(src, dst, mode)
    monkeypatch.setattr(R, "_put", stops)
    with pytest.raises(OSError):
        R.install(home, "copy", **old_store, workers=1, log=lambda *a: None)
    assert os.listdir(home) == ["records.partial"]       # so the defaults still name the old store
    monkeypatch.setattr(R, "_put", real)
    stray = F.record_path(os.path.join(home, "records.partial"), "9.9")
    open(stray, "w").close()
    with pytest.raises(SystemExit, match="do not match"):
        R.install(home, "copy", **old_store, log=lambda *a: None)
    os.remove(stray)
    rep = R.install(home, "copy", **old_store, log=lambda *a: None)
    assert rep["n_records_put_now"] == 0 and rep["n_records"] == len(FEATS)


def test_install_refuses_what_cannot_work(old_store, tmp_path, monkeypatch):
    home = str(tmp_path / "new")
    with pytest.raises(SystemExit, match="nothing to install from"):
        R.install(home, "copy", **{**old_store, "records": str(tmp_path / "absent")})
    with monkeypatch.context() as m:
        m.setattr(R.shutil, "disk_usage", lambda p: type("U", (), {"free": 10})())
        with pytest.raises(SystemExit, match="not enough space"):
            R.install(home, "copy", **old_store)
    shm = "/dev/shm"
    if os.path.isdir(shm) and os.stat(shm).st_dev != os.stat(tmp_path).st_dev:
        with pytest.raises(SystemExit, match="different file systems"):
            R.install(os.path.join(shm, "prgr_test_never_made"), "hardlink", **old_store)
        assert not os.path.exists(os.path.join(shm, "prgr_test_never_made"))
    assert not os.path.exists(home)
    rep = R.install(home, "copy", old_store["records"], "none", "none", log=lambda *a: None)
    assert os.listdir(home) == ["records"] and "n_index_rows" not in rep


# =========================================================================== merged.dmp fix
def test_the_modules_are_this_worktree_s():
    """Several scripts put the live tree on sys.path: these tests must exercise this tree."""
    here = os.path.realpath(ROOT) + os.sep
    for m in (R, PS, NT, F, BSG):
        assert os.path.realpath(m.__file__).startswith(here), m.__file__


def restamp(path, taxdump, out=None):
    """A copy of a catalogue (or the file itself) with its _meta.taxdump replaced or removed."""
    cat = json.load(open(path))
    if taxdump is None:
        cat["_meta"].pop("taxdump", None)
    else:
        cat["_meta"]["taxdump"] = taxdump
    out = out or path
    with open(out, "w") as fh:
        json.dump(cat, fh)
    return out


def test_status_calls_a_catalogue_built_before_the_fix_not_usable(old_store, capsys):
    args = ["status", "--dir", old_store["records"], "--index", old_store["index"],
            "--catalogue", old_store["catalogue"]]
    s = R.status([old_store["records"]], old_store["index"], old_store["catalogue"])
    c = s["catalogue"]
    assert c["current"] and c["taxonomy_ok"] and c["usable"] and "rebuild" not in c
    assert NT.stamp_is_current_rule(c["taxdump"])
    assert R.main(args) == 0 and "the clade catalogue is current" in capsys.readouterr().err
    restamp(old_store["catalogue"], PRE_FIX)
    c = R.status([old_store["records"]], old_store["index"], old_store["catalogue"])["catalogue"]
    assert c["current"] and c["taxonomy_ok"] is False and not c["usable"]     # drift is not it
    assert c["taxdump"] == PRE_FIX and c["rebuild"].endswith("--no-resume")
    assert f"--out {PS.P.rebuilt_catalogue_path(old_store['catalogue'])} --no-resume" in c["rebuild"]
    assert R.main(args) == 1
    err = capsys.readouterr().err
    assert "NOT usable: it was built before the NCBI merged.dmp fix" in err and "is current)" in err
    restamp(old_store["catalogue"], None)                # hand-built: no 'taxdump' key
    c = R.status([old_store["records"]], old_store["index"], old_store["catalogue"])["catalogue"]
    assert c["taxonomy_ok"] and c["usable"] and c["taxdump"] is None


def test_status_rebuilds_a_linked_catalogue_beside_the_link_and_names_a_rebuilt_one(old_store,
                                                                                    tmp_path):
    """A catalogue given as a symlink (install --mode symlink makes one) is rebuilt beside the
    path as given, as the build steps' refusals say, not beside the link's target; once that file
    exists and passes, status says so."""
    restamp(old_store["catalogue"], PRE_FIX)
    home = tmp_path / "home"
    home.mkdir()
    link = home / "e3_clade_catalogue_fv.json"
    os.symlink(old_store["catalogue"], link)
    c = R.status([old_store["records"]], old_store["index"], str(link))["catalogue"]
    new = PS.P.rebuilt_catalogue_path(str(link))
    assert os.path.dirname(new) == str(home) and c["rebuilt_path"] == new
    assert f"--out {new} --no-resume" in c["rebuild"] and c["rebuilt_exists_ok"] is False
    restamp(old_store["catalogue"], None, out=new)       # a copy that passes (hand-built)
    c = R.status([old_store["records"]], old_store["index"], str(link))["catalogue"]
    assert c["rebuilt_exists_ok"] is True


def test_status_reads_the_taxonomy_even_when_a_record_directory_is_missing(old_store, tmp_path,
                                                                           capsys):
    """Currency needs every record directory; the taxonomy needs only the catalogue's _meta."""
    here = os.path.realpath(ROOT) + os.sep
    for m in (R, PS, NT):
        assert os.path.realpath(m.__file__).startswith(here), m.__file__
    gone = str(tmp_path / "no_such_records")
    args = ["status", "--dir", old_store["records"], "--dir", gone, "--index", old_store["index"],
            "--catalogue", old_store["catalogue"]]
    c = R.status([old_store["records"], gone], old_store["index"], old_store["catalogue"])["catalogue"]
    assert c["exists"] and not c["current"] and not c["usable"] and "n_added" not in c
    assert c["taxonomy_ok"] is True and NT.stamp_is_current_rule(c["taxdump"])
    assert not c["rebuild"].endswith("--no-resume")                     # resumable: same dump
    assert R.main(args) == 1
    err = capsys.readouterr().err
    assert "NOT current: it, or a record directory, does not exist" in err and "NOT usable" not in err
    restamp(old_store["catalogue"], PRE_FIX)
    c = R.status([old_store["records"], gone], old_store["index"], old_store["catalogue"])["catalogue"]
    assert c["taxonomy_ok"] is False and c["taxdump"] == PRE_FIX and not c["usable"]
    assert c["rebuild"].endswith("--no-resume") and f"--dir {gone}" in c["rebuild"]
    assert R.main(args) == 1
    err = capsys.readouterr().err
    assert "NOT usable: it was built before the NCBI merged.dmp fix" in err
    assert "it, or a record directory, does not exist)" in err
    restamp(old_store["catalogue"], None)                # hand-built: no 'taxdump' key
    c = R.status([old_store["records"], gone], old_store["index"], old_store["catalogue"])["catalogue"]
    assert c["taxonomy_ok"] is True and c["taxdump"] is None and not c["usable"]


@pytest.mark.parametrize("content", [b"", b"garbage{", b"\xff\xfe"], ids=["empty", "not_json", "bytes"])
def test_status_reports_a_catalogue_that_cannot_be_read(old_store, tmp_path, capsys, content):
    """A catalogue file that cannot be parsed is reported, not raised: catalogue_unreadable, no
    taxonomy, not usable, exit 1 and a rebuild command that does not resume from it."""
    here = os.path.realpath(ROOT) + os.sep
    for m in (R, PS):
        assert os.path.realpath(m.__file__).startswith(here), m.__file__
    bad = str(tmp_path / "bad_catalogue.json")
    with open(bad, "wb") as fh:
        fh.write(content)
    gone = str(tmp_path / "no_such_records")
    for dirs in ([old_store["records"], gone], [old_store["records"]]):    # a --dir missing, or not
        c = R.status(dirs, old_store["index"], bad)["catalogue"]
        assert c["exists"] and c["catalogue_unreadable"] and "\n" not in c["catalogue_unreadable"]
        assert c["taxonomy_ok"] is None and not c["usable"] and not c["current"]
        assert "taxdump" not in c and "n_genomes" not in c
        assert c["rebuild"].endswith("--no-resume") and f"--out {bad}" in c["rebuild"]
        args = ["status", *(x for d in dirs for x in ("--dir", d)), "--index", old_store["index"],
                "--catalogue", bad]
        assert R.main(args) == 1
        got = capsys.readouterr()
        assert json.loads(got.out)["catalogue"]["catalogue_unreadable"] == c["catalogue_unreadable"]
        assert "NOT usable: it cannot be read (" in got.err and "Traceback" not in got.err


def test_status_reports_a_catalogue_path_that_cannot_be_opened(old_store, tmp_path, capsys):
    """A --catalogue path that exists but cannot be opened (here a directory: IsADirectoryError,
    an OSError like a file without read permission) is reported as catalogue_unreadable, exit 1,
    with no traceback, whether or not a --dir is missing."""
    bad = tmp_path / "a_directory"
    bad.mkdir()
    gone = str(tmp_path / "no_such_records")
    for dirs in ([old_store["records"], gone], [old_store["records"]]):
        c = R.status(dirs, old_store["index"], str(bad))["catalogue"]
        assert c["catalogue_unreadable"].startswith("IsADirectoryError: ")
        assert c["taxonomy_ok"] is None and not c["usable"]
        args = ["status", *(x for d in dirs for x in ("--dir", d)), "--index", old_store["index"],
                "--catalogue", str(bad)]
        assert R.main(args) == 1
        assert "Traceback" not in capsys.readouterr().err


def test_status_reports_a_catalogue_cut_off_after_its_meta(old_store, capsys):
    """_meta (written first) parses; the rows do not: with every record directory present the full
    read finds it, and it is reported like an unreadable one."""
    here = os.path.realpath(ROOT) + os.sep
    for m in (R, PS):
        assert os.path.realpath(m.__file__).startswith(here), m.__file__
    text = open(old_store["catalogue"]).read()
    assert text.startswith('{"_meta"')
    with open(old_store["catalogue"], "w") as fh:
        fh.write(text[:len(text) - 5])
    assert NT.stamp_is_current_rule(PS.catalogue_meta(old_store["catalogue"])["taxdump"])
    c = R.status([old_store["records"]], old_store["index"], old_store["catalogue"])["catalogue"]
    assert c["catalogue_unreadable"].startswith("JSONDecodeError: ")
    assert c["taxonomy_ok"] is None and not c["usable"] and c["rebuild"].endswith("--no-resume")
    assert R.main(["status", "--dir", old_store["records"], "--index", old_store["index"],
                   "--catalogue", old_store["catalogue"]]) == 1
    assert "it cannot be read (JSONDecodeError" in capsys.readouterr().err


def test_install_refuses_a_catalogue_built_before_the_fix(old_store, tmp_path):
    home = tmp_path / "home_a"
    restamp(old_store["catalogue"], PRE_FIX)
    for mode in R.MODES:
        with pytest.raises(SystemExit) as e:
            R.install(str(home), mode, **old_store, log=lambda *a: None)
        msg = str(e.value)
        assert "built before the NCBI merged.dmp fix" in msg and msg.endswith("Nothing was written.")
        assert "--catalogue none" in msg and "--no-resume" in msg and not home.exists()
    # without the catalogue the store installs; a marked or a hand-built catalogue installs too
    R.install(str(home), "copy", old_store["records"], old_store["index"], "none", log=lambda *a: None)
    assert sorted(os.listdir(home)) == ["fv_index.sqlite", "records"]
    for name, stamp in (("home_b", NT.taxdump_stamp(NT.taxdump_paths(MINI))), ("home_c", None)):
        restamp(old_store["catalogue"], stamp)
        R.install(str(tmp_path / name), "copy", **old_store, log=lambda *a: None)
        meta = PS.catalogue_meta(F.store_paths(str(tmp_path / name))["catalogue"])
        assert meta.get("taxdump") == stamp


def prep(old_store, **kw):
    return R.RecordPrep(dirs=[old_store["records"]], index=old_store["index"],
                        catalogue=old_store["catalogue"], key="role", selection_key="role",
                        pricing="e3", log=lambda *a: None, **kw)


def test_record_prep_refuses_a_catalogue_built_before_the_fix(old_store, tmp_path):
    assert prep(old_store).catalogue.taxonomy_ok                         # marked: accepted
    restamp(old_store["catalogue"], None)
    assert prep(old_store).catalogue.genomes                             # hand-built: accepted
    restamp(old_store["catalogue"], PRE_FIX)
    new = tmp_path / "fetch_here"
    with pytest.raises(SystemExit) as e:                                 # before anything is made
        prep(old_store, fetch=True, fetch_dir=str(new))
    msg = str(e.value)
    assert "merged.dmp fix" in msg and old_store["catalogue"] in msg and msg.endswith("Nothing was written.")
    assert "--no-resume" in msg and not new.exists()
    # a run that prices with q (or a pgfam vote) reads no catalogue and is not refused
    assert R.RecordPrep(dirs=[old_store["records"]], index=old_store["index"],
                        catalogue=old_store["catalogue"], key="role", selection_key="role",
                        pricing="q", log=None).catalogue is None
    # the loader refuses again when the file was replaced after the run was set up
    restamp(old_store["catalogue"], NT.taxdump_stamp(NT.taxdump_paths(MINI)))
    p = prep(old_store)
    restamp(old_store["catalogue"], PRE_FIX)
    with pytest.raises(SystemExit) as e:
        p.catalogue
    assert "merged.dmp fix" in str(e.value) and "Nothing was built" in str(e.value)
    assert "Nothing was written" not in str(e.value)
