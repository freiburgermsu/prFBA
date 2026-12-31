"""tools/kbdl_novel_upload.py plan and supersede (no network).

The addendum of 2026-12-31 (Andrew's Q2, "upload an addendum") plans only the members that the earlier archives lack,
under a new name prefix, and leaves the earlier archives as they are; the default plan must stay what it was on 12-08.
"""
import csv
import hashlib
import importlib.util
import os

import pytest

TOOL = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "tools", "kbdl_novel_upload.py")


@pytest.fixture(scope="module")
def K():
    spec = importlib.util.spec_from_file_location("kbdl_novel_upload", TOOL)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


FIELDS = ["stage", "sample", "mag", "sha256", "keep", "hq", "checkm2_completeness", "checkm2_contamination", "class"]


def _db(tmp, genomes):
    """genomes: list of (mag, sequence, class, keep) -> an <out> folder with final/classes.tsv and query_fasta/."""
    q = tmp / "query_fasta"
    q.mkdir(parents=True)
    (tmp / "final").mkdir()
    rows = []
    for mag, seq, cls, keep in genomes:
        data = f">{mag}_c1 x\n{seq}\n".encode()
        sha = hashlib.sha256(data).hexdigest()
        (q / f"{sha}.fa").write_bytes(data)
        rows.append(dict(stage="final", sample="S1", mag=mag, sha256=sha, keep=keep, hq="0",
                         checkm2_completeness="80", checkm2_contamination="1", **{"class": cls}))
    with open(tmp / "final" / "classes.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return {r["mag"]: r["sha256"] for r in rows}


def _plan_rows(out):
    return list(csv.DictReader(open(os.path.join(out, "kbdl", "archive_plan.tsv")), delimiter="\t"))


def test_default_plan_names_are_the_12_08_names(K, tmp_path):
    _db(tmp_path, [("m1", "ACGT", "C", "1"), ("m2", "GGCC", "B-self", "0"), ("m3", "TTAA", "B", "1")])
    K.plan(str(tmp_path))
    names = sorted({r["archive_name"] for r in _plan_rows(tmp_path)})
    assert names == ["salterns_novel_Bself_low_01", "salterns_novel_C_keep_01"]   # class B is not a member


def test_addendum_plans_only_the_members_the_earlier_plan_lacks(K, tmp_path):
    old = tmp_path / "old"
    new = tmp_path / "new"
    old.mkdir()
    new.mkdir()
    _db(old, [("m1", "ACGT", "C", "1"), ("m2", "GGCC", "B-self", "1")])
    K.plan(str(old))
    shas = _db(new, [("m1", "ACGT", "C", "1"), ("m2", "GGCC", "B-self", "1"), ("m4", "CCCA", "C", "0"),
                     ("m5", "AAAC", "B-self", "1")])
    K.plan(str(new), exclude_plan=os.path.join(old, "kbdl", "archive_plan.tsv"), prefix="salterns_novel_add20261231")
    rows = _plan_rows(new)
    assert {r["sha256"] for r in rows} == {shas["m4"], shas["m5"]}
    assert {r["archive_name"] for r in rows} == {"salterns_novel_add20261231_C_low_01",
                                                 "salterns_novel_add20261231_Bself_keep_01"}


def test_addendum_with_nothing_new_stops(K, tmp_path):
    _db(tmp_path, [("m1", "ACGT", "C", "1")])
    K.plan(str(tmp_path))
    with pytest.raises(SystemExit):
        K.plan(str(tmp_path), exclude_plan=os.path.join(tmp_path, "kbdl", "archive_plan.tsv"), prefix="x")


def test_supersede_lists_members_that_left_or_changed_tier(K, tmp_path):
    old = tmp_path / "old"
    new = tmp_path / "new"
    old.mkdir()
    new.mkdir()
    _db(old, [("m1", "ACGT", "C", "1"), ("m2", "GGCC", "B-self", "1"), ("m3", "TTAA", "C", "1"),
              ("m6", "GACA", "C", "1")])
    K.plan(str(old))
    _db(new, [("m1", "ACGT", "C", "1"), ("m2", "GGCC", "B-self", "0"), ("m6", "GACA", "B", "1")])   # m3 left
    acts = tmp_path / "acts.tsv"
    plan = {r["mag"]: r for r in _plan_rows(old)}
    acts.write_text("genome_id\tmerge_action\n" f"{plan['m3']['genome_id']}\twithdraw\n")
    rows = {r["mag"]: r for r in K.supersede(str(new), os.path.join(old, "kbdl", "archive_plan.tsv"), str(acts))}
    assert set(rows) == {"m2", "m3", "m6"}                      # m1 unchanged is not listed
    assert rows["m2"]["change"] == "keep 1 -> 0"
    assert rows["m3"]["change"] == "not a member now" and rows["m3"]["merge_action"] == "withdraw"
    assert rows["m6"]["change"] == "not a member now" and rows["m6"]["now_class"] == "B"
    assert os.path.exists(os.path.join(new, "kbdl", "superseded.tsv"))
