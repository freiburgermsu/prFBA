"""deployment_d100/d100_pipeline.sh's taxdump_guard (the merged.dmp fix, 2026-12-28).

Every build stage reads nodes.dmp, names.dmp AND merged.dmp of ONE NCBI dump from the running
tree's root (ncbi_taxdump.taxdump_paths). taxdump_guard links the files a worktree root lacks from
the shared tree, links nothing when all three are there, and refuses (rc 2) to pair this tree's
own nodes.dmp/names.dmp with the shared tree's merged.dmp (whether merged.dmp is missing or
already linked: a trio in which one file links into the shared tree and another is not the shared
tree's file), or to link from a shared tree that lacks a file. Three files of the tree's own pass
unchecked, and so do three links to the shared tree's files. It runs for every PFUNC.

The guard runs here on its own: same_file(), taxdump_guard() and log() are cut out of the real
script into a harness whose PRFBA and SHARED_TREE are directories under tmp_path; the PFUNC=kn
case runs the whole pipeline (PY=echo, SHARED_TREE replaced by a tmp directory). The shared
tree's "dump" is a few bytes of text per file: the guard reads no content. Nothing here links
to, reads or touches the live tree's dump.
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_taxdump_guard.py
"""
import os
import re
import subprocess

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PIPE = os.path.join(ROOT, "deployment_d100", "d100_pipeline.sh")
TRIO = ("nodes.dmp", "names.dmp", "merged.dmp")
LIVE_SHARED = "SHARED_TREE=/home/freiburger/Documents/prFBA "


def _function(src, name):
    """The text of a top-level bash function `name() {` .. its closing '}' line (or the one-line
    form `name() { ...; }`)."""
    lines = src.splitlines()
    start = next(i for i, ln in enumerate(lines) if ln.startswith(f"{name}() {{"))
    if lines[start].rstrip().endswith("}"):
        return lines[start]
    end = next(i for i in range(start + 1, len(lines)) if lines[i] == "}")
    return "\n".join(lines[start:end + 1])


SRC = open(PIPE).read()
HARNESS_FUNCS = "\n\n".join(_function(SRC, n) for n in ("log", "same_file", "taxdump_guard"))


def _shared(tmp_path, files=TRIO):
    d = tmp_path / "shared"
    d.mkdir()
    for f in files:
        (d / f).write_text(f"shared {f}\n")
    return d


def _guard(tmp_path, tree, shared, pfunc="e3"):
    """Run taxdump_guard with PRFBA=tree and SHARED_TREE=shared (both under tmp_path)."""
    for p in (tree, shared):
        assert os.path.realpath(p).startswith(os.path.realpath(tmp_path) + os.sep)
    h = tmp_path / "guard_harness.sh"
    h.write_text("set -uo pipefail\n"
                 f"PRFBA='{tree}'\nSHARED_TREE='{shared}'\nNAME=t_guard\nPFUNC={pfunc}\n"
                 f"{HARNESS_FUNCS}\n\ntaxdump_guard\nrc=$?\necho \"GUARD_RC=$rc\"\nexit $rc\n")
    r = subprocess.run(["/bin/bash", str(h)], capture_output=True, text=True, timeout=60)
    assert f"GUARD_RC={r.returncode}" in r.stdout, r.stdout + r.stderr
    return r


def _state(d):
    """{name: ('link', target) | ('file', bytes)} of the dump files in d."""
    out = {}
    for f in TRIO:
        p = d / f
        if p.is_symlink():
            out[f] = ("link", os.readlink(p))
        elif p.exists():
            out[f] = ("file", p.read_bytes())
    return out


def _links_stay_in(tmp_path, *dirs):
    for d in dirs:
        for p in d.iterdir():
            if p.is_symlink():
                assert os.path.realpath(p).startswith(os.path.realpath(tmp_path) + os.sep), p


def test_the_harness_runs_the_pipeline_s_own_functions():
    assert "taxdump_guard() {" in HARNESS_FUNCS and "same_file() {" in HARNESS_FUNCS
    assert HARNESS_FUNCS.count("\n}") == 2 and HARNESS_FUNCS.startswith("log() {")
    for t in ("would pair two NCBI dumps", "is not there to link", "nothing to link from"):
        assert t in HARNESS_FUNCS
    assert "PFUNC" not in _function(SRC, "taxdump_guard")         # no PFUNC gate any more


@pytest.mark.parametrize("pfunc", ["e3", "kn"])
def test_an_empty_tree_gets_all_three_links(tmp_path, pfunc):
    shared, tree = _shared(tmp_path), tmp_path / "tree"
    tree.mkdir()
    before = _state(shared)
    r = _guard(tmp_path, tree, shared, pfunc)
    assert r.returncode == 0, r.stdout
    assert _state(tree) == {f: ("link", str(shared / f)) for f in TRIO}
    assert r.stdout.count("taxdump: linked") == 3 and "merged.dmp of ONE NCBI dump" in r.stdout
    assert _state(shared) == before
    _links_stay_in(tmp_path, tree)


def test_linked_nodes_and_names_get_only_merged_linked(tmp_path):
    shared, tree = _shared(tmp_path), tmp_path / "tree"
    tree.mkdir()
    for f in ("nodes.dmp", "names.dmp"):
        os.symlink(shared / f, tree / f)
    r = _guard(tmp_path, tree, shared)
    assert r.returncode == 0, r.stdout
    assert _state(tree) == {f: ("link", str(shared / f)) for f in TRIO}
    assert r.stdout.count("taxdump: linked") == 1 and "linked " + str(tree / "merged.dmp") in r.stdout


def test_a_dangling_merged_link_is_relinked(tmp_path):
    shared, tree = _shared(tmp_path), tmp_path / "tree"
    tree.mkdir()
    for f in ("nodes.dmp", "names.dmp"):
        os.symlink(shared / f, tree / f)
    os.symlink(tmp_path / "gone" / "merged.dmp", tree / "merged.dmp")
    r = _guard(tmp_path, tree, shared)
    assert r.returncode == 0, r.stdout
    assert _state(tree)["merged.dmp"] == ("link", str(shared / "merged.dmp"))


def test_own_nodes_and_names_are_never_paired_with_the_shared_merged(tmp_path):
    """This tree's own nodes.dmp/names.dmp (another size than the shared ones: same_file also
    counts equal size + mtime as one file) and no merged.dmp: rc 2, nothing linked."""
    shared, tree = _shared(tmp_path), tmp_path / "tree"
    tree.mkdir()
    for f in ("nodes.dmp", "names.dmp"):
        (tree / f).write_text(f"this tree's own {f}, another dump\n")
    before = _state(tree)
    r = _guard(tmp_path, tree, shared)
    assert r.returncode == 2
    assert "would pair two NCBI dumps" in r.stdout and "merged.dmp missing" in r.stdout
    assert _state(tree) == before and not (tree / "merged.dmp").exists()


def test_one_own_file_beside_a_link_is_refused_too(tmp_path):
    shared, tree = _shared(tmp_path), tmp_path / "tree"
    tree.mkdir()
    os.symlink(shared / "nodes.dmp", tree / "nodes.dmp")
    (tree / "names.dmp").write_text("this tree's own names.dmp\n")
    r = _guard(tmp_path, tree, shared)
    assert r.returncode == 2 and "would pair two NCBI dumps" in r.stdout
    assert not (tree / "merged.dmp").exists()


@pytest.mark.parametrize("linked", [False, True], ids=["empty_tree", "nodes_names_linked"])
def test_a_shared_tree_without_merged_is_refused_with_nothing_linked(tmp_path, linked):
    shared, tree = _shared(tmp_path, files=("nodes.dmp", "names.dmp")), tmp_path / "tree"
    tree.mkdir()
    if linked:
        for f in ("nodes.dmp", "names.dmp"):
            os.symlink(shared / f, tree / f)
    before = _state(tree)
    r = _guard(tmp_path, tree, shared)
    assert r.returncode == 2
    assert f"{shared}/merged.dmp is not there to link" in r.stdout
    assert _state(tree) == before and "taxdump: linked" not in r.stdout   # no partial link


def test_the_shared_tree_itself_lacking_a_file_is_refused(tmp_path):
    shared = _shared(tmp_path, files=("nodes.dmp", "names.dmp"))
    r = _guard(tmp_path, shared, shared)
    assert r.returncode == 2 and "nothing to link from" in r.stdout
    assert not (shared / "merged.dmp").exists()


@pytest.mark.parametrize("how", ["own_files", "links"])
def test_all_three_present_links_nothing(tmp_path, how):
    shared, tree = _shared(tmp_path), tmp_path / "tree"
    tree.mkdir()
    for f in TRIO:
        if how == "links":
            os.symlink(shared / f, tree / f)
        else:
            (tree / f).write_text(f"own {f}\n")
    before = _state(tree)
    r = _guard(tmp_path, tree, shared)
    assert r.returncode == 0 and "taxdump:" not in r.stdout
    assert _state(tree) == before


@pytest.mark.parametrize("linked", [("merged.dmp",), ("nodes.dmp", "names.dmp"), ("names.dmp",)],
                         ids=["merged_linked", "nodes_names_linked", "names_linked"])
def test_a_present_trio_mixing_own_files_with_shared_links_is_refused(tmp_path, linked):
    """All three present, some links into the shared tree and the others this tree's own files
    (another size than the shared ones, so same_file's size + mtime rule cannot match them):
    rc 2 'would pair two NCBI dumps', and nothing is linked, removed or rewritten."""
    shared, tree = _shared(tmp_path), tmp_path / "tree"
    tree.mkdir()
    for f in TRIO:
        if f in linked:
            os.symlink(shared / f, tree / f)
        else:
            (tree / f).write_text(f"this tree's own {f}, another dump\n")
    before, shared_before = _state(tree), _state(shared)
    r = _guard(tmp_path, tree, shared)
    assert r.returncode == 2, r.stdout
    own = next(f for f in TRIO if f not in linked)
    assert f"{tree}/{own} is not {shared}/{own}" in r.stdout
    assert "would pair two NCBI dumps" in r.stdout and " ".join(linked) in r.stdout
    assert "taxdump: linked" not in r.stdout
    assert _state(tree) == before and _state(shared) == shared_before


def test_a_link_resolving_into_the_shared_tree_counts_as_linked(tmp_path):
    """merged.dmp links (through a link elsewhere, by a relative path) to the shared tree's file:
    it resolves into the shared tree, so this tree's own nodes.dmp/names.dmp are refused."""
    shared, tree = _shared(tmp_path), tmp_path / "tree"
    tree.mkdir()
    hop = tmp_path / "hop"
    hop.mkdir()
    os.symlink(os.path.relpath(shared / "merged.dmp", hop), hop / "merged.dmp")
    os.symlink(os.path.relpath(hop / "merged.dmp", tree), tree / "merged.dmp")
    for f in ("nodes.dmp", "names.dmp"):
        (tree / f).write_text(f"this tree's own {f}, another dump\n")
    r = _guard(tmp_path, tree, shared)
    assert r.returncode == 2 and "would pair two NCBI dumps" in r.stdout


@pytest.mark.parametrize("mixed", [False, True], ids=["all_own", "merged_linked"])
def test_a_tree_inside_the_shared_tree(tmp_path, mixed):
    """A worktree nested in the shared tree (e.g. .claude/worktrees/x): its own files resolve
    under $SHARED_TREE but are no links, so an all-own trio passes (rc 0, nothing linked); with
    merged.dmp a link to the shared tree's file, its own nodes/names are refused."""
    shared = _shared(tmp_path)
    tree = shared / "worktrees" / "wt"
    tree.mkdir(parents=True)
    for f in TRIO:
        if mixed and f == "merged.dmp":
            os.symlink(shared / f, tree / f)
        else:
            (tree / f).write_text(f"this tree's own {f}, another dump\n")
    before = _state(tree)
    r = _guard(tmp_path, tree, shared)
    if mixed:
        assert r.returncode == 2 and "would pair two NCBI dumps" in r.stdout
    else:
        assert r.returncode == 0 and "taxdump:" not in r.stdout, r.stdout
    assert _state(tree) == before


def test_a_nested_tree_whose_link_stays_inside_it_keeps_its_own_dump(tmp_path):
    """A worktree nested in the shared tree whose merged.dmp is a link to a file INSIDE the same
    worktree: all three are the tree's own (rc 0, nothing linked), although the link's target
    resolves under $SHARED_TREE."""
    shared = _shared(tmp_path)
    tree = shared / "worktrees" / "wt"
    (tree / "dump").mkdir(parents=True)
    for f in ("nodes.dmp", "names.dmp"):
        (tree / f).write_text(f"this tree's own {f}, another dump\n")
    (tree / "dump" / "merged.dmp").write_text("this tree's own merged.dmp, another dump\n")
    os.symlink(tree / "dump" / "merged.dmp", tree / "merged.dmp")
    before = _state(tree)
    r = _guard(tmp_path, tree, shared)
    assert r.returncode == 0 and "taxdump:" not in r.stdout, r.stdout
    assert _state(tree) == before


def test_a_hard_link_of_the_shared_merged_beside_own_files_is_refused(tmp_path):
    """A hard link is the shared tree's file itself (same device and inode): own nodes/names
    beside a hard link of the shared merged.dmp pair two dumps and are refused (rc 2); three hard
    links of the shared trio are one dump (rc 0)."""
    shared = _shared(tmp_path)
    tree = tmp_path / "wt"
    tree.mkdir()
    for f in ("nodes.dmp", "names.dmp"):
        (tree / f).write_text(f"this tree's own {f}, another dump\n")
    os.link(shared / "merged.dmp", tree / "merged.dmp")
    r = _guard(tmp_path, tree, shared)
    assert r.returncode == 2 and "would pair two NCBI dumps" in r.stdout, r.stdout
    for f in ("nodes.dmp", "names.dmp"):
        (tree / f).unlink()
        os.link(shared / f, tree / f)
    r = _guard(tmp_path, tree, shared)
    assert r.returncode == 0, r.stdout


def test_own_copies_equal_to_the_shared_files_beside_a_link_pass(tmp_path):
    """Own nodes.dmp/names.dmp that same_file takes for the shared ones (equal size and mtime,
    e.g. cp -p copies) beside a link to the shared merged.dmp: one dump, rc 0, nothing linked."""
    shared, tree = _shared(tmp_path), tmp_path / "tree"
    tree.mkdir()
    for f in ("nodes.dmp", "names.dmp"):
        (tree / f).write_bytes((shared / f).read_bytes())
        st = os.stat(shared / f)
        os.utime(tree / f, ns=(st.st_atime_ns, st.st_mtime_ns))
    os.symlink(shared / "merged.dmp", tree / "merged.dmp")
    before = _state(tree)
    r = _guard(tmp_path, tree, shared)
    assert r.returncode == 0 and "taxdump:" not in r.stdout, r.stdout
    assert _state(tree) == before


# ------------------------------------------------------------------------------ the whole pipeline
def _stub_pipeline(tmp_path, shared):
    """The pipeline with PY=echo and SHARED_TREE=shared, at tmp_path/tree/deployment_d100, so
    its PRFBA (this script's tree) is tmp_path/tree, not pytest's basetemp root."""
    tree = tmp_path / "tree"
    d = tree / "deployment_d100"
    d.mkdir(parents=True)
    txt = SRC.replace("\nPY=/home/freiburger/Documents/py_venv/bin/python\n", "\nPY=echo\n")
    txt, n = re.subn(r"(?m)^SHARED_TREE=/home/freiburger/Documents/prFBA\s.*$",
                     f"SHARED_TREE='{shared}'", txt)
    assert n == 1 and "\nPY=echo\n" in txt and LIVE_SHARED not in txt
    stub = d / "pipe_stub.sh"
    stub.write_text(txt)
    return tree, stub


def _run_union_build(tmp_path, stub, pfunc):
    out, syn = tmp_path / "hits_d100", tmp_path / "syn_d100"
    out.mkdir()
    (out / "asv_top20_alignment_hits.json").write_text("{}")
    cache = tmp_path / "cache"
    cache.mkdir()
    env = {k: v for k, v in os.environ.items()
           if k not in ("PFUNC", "CONTENT", "CHECK_ONLY", "CACHE_ROOT", "MIN_AVAIL_GB")}
    env.update(NAME="t_guard", FASTA=str(tmp_path / "a.fasta"), TAXCSV=str(tmp_path / "t.csv"),
               OUT=str(out), SYN=str(syn), STAGE="build", CONTENT="union", PFUNC=pfunc,
               MIN_AVAIL_GB="0", CACHE_ROOT=str(cache), GENOME_CACHE_DIR=str(cache / "genomes"),
               PGFAM_CACHE=str(cache / "pg.json"), CATALOGUE=str(cache / "cat.json"))
    return subprocess.run(["/bin/bash", str(stub)], env=env, capture_output=True, text=True,
                          timeout=300)


def test_pfunc_kn_union_build_runs_the_guard_first(tmp_path):
    """PFUNC=kn (before the fix the guard returned at once for anything but e3): the union build
    stage links the trio into its tree before it runs anything."""
    shared = _shared(tmp_path)
    tree, stub = _stub_pipeline(tmp_path, shared)
    r = _run_union_build(tmp_path, stub, "kn")
    assert r.returncode == 0, r.stdout + r.stderr
    assert _state(tree) == {f: ("link", str(shared / f)) for f in TRIO}
    lines = r.stdout.splitlines()
    first_link = next(i for i, ln in enumerate(lines) if "taxdump: linked" in ln)
    first_step = next(i for i, ln in enumerate(lines) if "] + echo " in ln)
    assert first_link < first_step
    assert any("build_d100.py" in ln and "--pfunc kn" in ln for ln in lines)
    _links_stay_in(tmp_path, tree)


def test_pfunc_kn_union_build_refuses_a_foreign_pair(tmp_path):
    shared = _shared(tmp_path)
    tree, stub = _stub_pipeline(tmp_path, shared)
    for f in ("nodes.dmp", "names.dmp"):
        (tree / f).write_text(f"this tree's own {f}, another dump\n")
    r = _run_union_build(tmp_path, stub, "kn")
    assert r.returncode == 2, r.stdout + r.stderr
    assert "would pair two NCBI dumps" in r.stdout and "END stage=build rc=2" in r.stdout
    assert "] + echo " not in r.stdout                                  # nothing ran
    assert not (tree / "merged.dmp").exists() and not (tmp_path / "syn_d100").exists()
