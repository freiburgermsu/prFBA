"""tools/rf_ff.sh chain_hops (via `rf_ff.sh hops PATH`, no network): every link of a symlink chain is listed, so the
push sends the middle links too (the widening trial of 2026-12-28 dangled on FF because it sent only the two ends)."""
import os
import subprocess

TOOL = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "tools", "rf_ff.sh")


def hops(path):
    r = subprocess.run(["bash", TOOL, "hops", str(path)], capture_output=True, text=True, timeout=30)
    return r.returncode, [x for x in r.stdout.splitlines() if x], r.stderr


def test_two_link_chain_lists_the_middle_link_and_the_end(tmp_path):
    cold = tmp_path / "cold" / "S" / "fragments"
    cold.mkdir(parents=True)
    (cold / "pool.json").write_text("{}")
    (tmp_path / "hot" / "S").mkdir(parents=True)
    os.symlink(cold, tmp_path / "hot" / "S" / "fragments")                    # absolute
    (tmp_path / "run").mkdir()
    os.symlink("../hot/S/fragments", tmp_path / "run" / "fragments")          # relative
    rc, out, _ = hops(tmp_path / "run" / "fragments")
    assert rc == 0
    assert out == [str(tmp_path / "hot" / "S" / "fragments"), str(cold)]


def test_not_a_link_prints_nothing(tmp_path):
    (tmp_path / "d").mkdir()
    assert hops(tmp_path / "d") == (0, [], "")


def test_parent_folder_link_adds_the_resolved_end(tmp_path):
    (tmp_path / "real" / "x").mkdir(parents=True)
    os.symlink(tmp_path / "real", tmp_path / "alias")                         # a linked parent folder
    os.symlink(tmp_path / "alias" / "x", tmp_path / "l")
    rc, out, _ = hops(tmp_path / "l")
    assert rc == 0
    assert out == [str(tmp_path / "alias" / "x"), str(tmp_path / "real" / "x")]


def test_loop_fails(tmp_path):
    os.symlink(tmp_path / "b", tmp_path / "a")
    os.symlink(tmp_path / "a", tmp_path / "b")
    rc, _, err = hops(tmp_path / "a")
    assert rc == 1 and "symlink loop" in err
