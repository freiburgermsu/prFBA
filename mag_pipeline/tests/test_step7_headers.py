"""step7_headers: the in-place header pass (apply / restore / verify) on a small fake step-7 run; the rebuild check
itself is exercised on real runs (it needs the genome cache and the converter)."""
import gzip
import hashlib
import json
import os

import pytest

from mag_pipeline import common as C
from mag_pipeline import step7_headers as H

KEYS = ("S__frag.1.1", "S__frag.2.2")
OLD_H = {"taxonomy": "cellular organisms; Archaea; X", "scientific_name": "X", "domain": "Bacteria",
         "warnings": ["Synthetic genome created by merging multiple source genomes"]}
NEW_H = {"taxonomy": "Archaea; X; X y", "scientific_name": "X y", "domain": "Archaea",
         "warnings": ["Synthetic genome created by merging multiple source genomes"]}


def _sha(b):
    return hashlib.sha256(b).hexdigest()


def _genome(key, header, extra):
    g = {"id": key, "taxonomy": header["taxonomy"], "features": [{"id": f"{key}_1", "function": "f"}],
         "scientific_name": header["scientific_name"], "domain": header["domain"], "warnings": header["warnings"]}
    g.update(extra)
    return g


@pytest.fixture
def run(tmp_path):
    """A run dir with fragments/{pool.json, selection.json.gz, synth/{progress,manifest}.json} and two built keys."""
    rd = tmp_path / "S.combined_031"
    synth = rd / "fragments" / "synth"
    for d in ("genome_objects", "taxonomies", "provenance"):
        (synth / d).mkdir(parents=True)
    C.write_json(str(rd / "fragments" / "pool.json"), {"sample": "S"})
    with gzip.open(rd / "fragments" / "selection.json.gz", "wt") as fh:
        json.dump({"_meta": {}}, fh)
    entries, man = {}, {"_meta": {"stage": "step 7"}}
    checks = []
    for i, k in enumerate(KEYS):
        files = {}
        old_g = json.dumps(_genome(k, OLD_H, {"n": i})).encode()          # compact, as the builder writes
        old_o = json.dumps(_genome(k, OLD_H, {"obj": True}), indent=2).encode()
        for role, rel, b in (("genome", f"{k}.json", old_g), ("genome_object", f"genome_objects/{k}.json", old_o)):
            (synth / rel).write_bytes(b)
            os.utime(synth / rel, ns=(1_000_000_000_000_000_000, 1_000_000_000_000_000_000 + i))
            files[role] = {"path": rel, "size": len(b), "sha256": _sha(b)}
        (synth / f"provenance/{k}.json").write_text("{}")
        old_tax = json.dumps({"consensus": "old"}).encode()
        (synth / f"taxonomies/{k}.json").write_bytes(old_tax)
        e = {"status": "built", "genomes": ["1.1"], "genome_file": f"{k}.json", "files": files,
             "taxonomy": OLD_H["taxonomy"], "scientific_name": OLD_H["scientific_name"]}
        entries[k], man[k] = e, json.loads(json.dumps(e))
        new_g = json.dumps(_genome(k, NEW_H, {"n": i})).encode()
        new_o = json.dumps(_genome(k, NEW_H, {"obj": True}), indent=2).encode()
        new_tax = json.dumps({"consensus": "new", "domain": "Archaea"}).encode()
        checks.append({"key": k, "status": "equal", "diffs": [],
                       "files": {"genome": {"old_sha256": _sha(old_g), "old_size": len(old_g), "kw": {},
                                            "new_sha256": _sha(new_g), "new_size": len(new_g),
                                            "rebuild_sha256": _sha(new_g), "header_old": OLD_H, "header_new": NEW_H},
                                 "genome_object": {"old_sha256": _sha(old_o), "old_size": len(old_o),
                                                   "kw": {"indent": 2}, "new_sha256": _sha(new_o),
                                                   "new_size": len(new_o), "rebuild_sha256": _sha(new_o),
                                                   "header_old": OLD_H, "header_new": NEW_H},
                                 "taxonomy": {"old_sha256": _sha(old_tax), "old_size": len(old_tax),
                                              "new_sha256": _sha(new_tax), "new_size": len(new_tax),
                                              "new_b64": H._b64(new_tax)}},
                       "entry_old": {"taxonomy": OLD_H["taxonomy"], "scientific_name": OLD_H["scientific_name"]},
                       "entry_new": {"taxonomy": NEW_H["taxonomy"], "scientific_name": NEW_H["scientific_name"]}})
    C.write_json(str(synth / "progress.json"), {"key": "k", "entries": entries, "digests": {"1.1": "d"},
                                                "conflicts": [], "updated": "t"})
    C.write_json(str(synth / "manifest.json"), man)
    chk = tmp_path / "check" / "S.check.jsonl.gz"
    chk.parent.mkdir()
    with gzip.open(chk, "wt") as fh:
        for x in checks:
            fh.write(json.dumps(x) + "\n")
    return {"run": str(rd), "synth": synth, "check": str(chk), "journal": str(tmp_path / "j" / "S.journal.jsonl"),
            "checks": {x["key"]: x for x in checks}}


def _snapshot(synth):
    return {p: (open(os.path.join(synth, p), "rb").read(), os.stat(os.path.join(synth, p)).st_mtime_ns)
            for p in sorted(os.path.relpath(os.path.join(d, f), synth) for d, _, fs in os.walk(synth) for f in fs)
            if not p.endswith(("progress.json", "manifest.json", "header_fix.json"))}


def test_header_helpers_round_trip():
    g = _genome("k", OLD_H, {"z": 1})
    for kw in ({}, {"indent": 2}):
        b = json.dumps(g, **kw).encode()
        nb, got_kw = H.corrected_bytes(b, NEW_H)
        assert got_kw == kw and json.loads(nb) == _genome("k", NEW_H, {"z": 1})
        assert list(json.loads(nb)) == list(g)                           # field order kept
        back, _ = H.corrected_bytes(nb, H.header_of(g))
        assert back == b
    assert H.corrected_bytes(b'{"a":1}', NEW_H) == (None, None)          # json.dumps would write '{"a": 1}'
    h = dict(NEW_H, warnings=H.ABSENT)
    assert "warnings" not in json.loads(H.corrected_bytes(json.dumps(g).encode(), h)[0])


def test_apply_writes_the_checked_bytes_keeps_mtime_and_updates_stamps(run):
    s = run["synth"]
    before = _snapshot(s)
    rec = H.apply(run["run"], run["check"], run["journal"])
    assert rec["counts"] == {"keys": 2, "written": 2, "already": 0, "unchanged": 0, "refused": 0,
                             "linked_elsewhere": 0}
    prog, man = C.read_json(str(s / "progress.json")), C.read_json(str(s / "manifest.json"))
    for k, x in run["checks"].items():
        for role, rel in (("genome", f"{k}.json"), ("genome_object", f"genome_objects/{k}.json")):
            b = open(s / rel, "rb").read()
            assert _sha(b) == x["files"][role]["new_sha256"]
            assert os.stat(s / rel).st_mtime_ns == before[rel][1]          # the build time stays
            for ent in (prog["entries"][k], man[k]):
                assert ent["files"][role] == {"path": rel, "size": len(b), "sha256": _sha(b)}
        assert _sha(open(s / f"taxonomies/{k}.json", "rb").read()) == x["files"]["taxonomy"]["new_sha256"]
        for ent in (prog["entries"][k], man[k]):
            assert ent["taxonomy"] == NEW_H["taxonomy"] and ent["scientific_name"] == NEW_H["scientific_name"]
    assert man["_meta"]["header_fix"]["counts"]["written"] == 2 and os.path.isfile(s / "header_fix.json")
    assert H.verify(run["run"], run["check"])["ok"]
    assert not [f for f in os.listdir(s) if ".hdrtmp." in f]
    # a second pass finds everything done and changes nothing
    snap = _snapshot(s)
    rec2 = H.apply(run["run"], run["check"], run["journal"])
    assert rec2["counts"]["already"] == 2 and rec2["counts"]["written"] == 0 and _snapshot(s) == snap


def test_restore_gives_the_old_bytes_back(run):
    s = run["synth"]
    before = _snapshot(s)
    prog0 = C.read_json(str(s / "progress.json"))
    H.apply(run["run"], run["check"], run["journal"])
    rec = H.restore(run["run"], run["journal"])
    assert rec["counts"]["restored"] == 2 and rec["counts"]["refused"] == 0
    assert _snapshot(s) == before
    prog = C.read_json(str(s / "progress.json"))
    assert prog["entries"] == prog0["entries"]
    assert not H.verify(run["run"], run["check"])["ok"]
    # and the rewrite can be applied again from the restored files
    assert H.apply(run["run"], run["check"], run["journal"])["counts"]["written"] == 2
    assert H.verify(run["run"], run["check"])["ok"]


def test_a_file_changed_since_the_check_is_refused(run):
    s = run["synth"]
    k = KEYS[0]
    (s / f"genome_objects/{k}.json").write_bytes(b'{"changed": true}')
    rec = H.apply(run["run"], run["check"], run["journal"])
    assert rec["counts"]["refused"] == 1 and rec["counts"]["written"] == 1
    assert open(s / f"{k}.json", "rb").read() == json.dumps(_genome(k, OLD_H, {"n": 0})).encode()  # untouched
    assert C.read_json(str(s / "progress.json"))["entries"][k]["taxonomy"] == OLD_H["taxonomy"]
    assert not H.verify(run["run"], run["check"])["ok"]


def test_a_hard_link_keeps_the_old_bytes(run, tmp_path):
    s = run["synth"]
    k = KEYS[1]
    other = tmp_path / "other_run_genome.json"
    os.link(s / f"{k}.json", other)
    old = open(other, "rb").read()
    rec = H.apply(run["run"], run["check"], run["journal"])
    assert rec["counts"]["linked_elsewhere"] == 1
    assert open(other, "rb").read() == old and os.stat(other).st_nlink == 1
    assert _sha(open(s / f"{k}.json", "rb").read()) == run["checks"][k]["files"]["genome"]["new_sha256"]


def test_only_equal_keys_are_applied(run, tmp_path):
    lines = [dict(x, status="differs") if x["key"] == KEYS[0] else x for x in run["checks"].values()]
    chk = tmp_path / "check" / "S2.check.jsonl.gz"
    with gzip.open(chk, "wt") as fh:
        for x in lines:
            fh.write(json.dumps(x) + "\n")
    rec = H.apply(run["run"], str(chk), run["journal"])
    assert rec["counts"]["keys"] == 1 and rec["counts"]["written"] == 1
    prog = C.read_json(str(run["synth"] / "progress.json"))
    assert prog["entries"][KEYS[0]]["taxonomy"] == OLD_H["taxonomy"]
    assert prog["entries"][KEYS[1]]["taxonomy"] == NEW_H["taxonomy"]
