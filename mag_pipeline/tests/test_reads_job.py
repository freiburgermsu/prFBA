"""Decision 2 (2026-12-05): step 6's read sub-step on the reads host. recruit.import_problems refuses a result that
does not match the run; tools/reads_job_remote.py extracts exactly what recruit.extract_pairs does and refuses a
job whose mask, code or DB does not match."""
import gzip
import hashlib
import json
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "tools")))
from mag_pipeline import recruit as R  # noqa: E402
import reads_job_remote as RJ  # noqa: E402

WANT = {"db_key": "d" * 64, "mask_sha256": "m" * 64, "unbinned_pairs": 3, "preset": "sr",
        "knobs": {"min_block": 50, "cov_min": 0.8, "t_species": 0.995}, "mag_read_lca_sha256": "s" * 64}


def _ok():
    job = {k: WANT[k] for k in ("db_key", "mask_sha256", "unbinned_pairs", "preset", "mag_read_lca_sha256")}
    man = dict(job, pairs_written=3, backend="gpu")
    cls = {"reads": 3, "backend": "gpu", "knobs": {**WANT["knobs"], "id_floor": 0.8}}
    return job, man, cls


def test_import_accepts_a_matching_result():
    assert R.import_problems(*_ok(), WANT) == []


@pytest.mark.parametrize("where,key,val,needle", [
    ("job", "db_key", "x" * 64, "job.json db_key"),
    ("man", "mask_sha256", "x" * 64, "manifest mask_sha256"),
    ("man", "mag_read_lca_sha256", "x", "manifest mag_read_lca_sha256"),
    ("man", "pairs_written", 2, "extracted 2 pairs"),
    ("cls", "reads", 4, "classify saw 4 pairs"),
    ("cls", "backend", "cuda", "backend 'cuda'"),
    ("man", "backend", "cpu", "backend 'gpu' (manifest 'cpu')"),
])
def test_import_refuses_each_mismatch(where, key, val, needle):
    job, man, cls = _ok()
    {"job": job, "man": man, "cls": cls}[where][key] = val
    probs = R.import_problems(job, man, cls, WANT)
    assert probs and any(needle in p for p in probs), probs


def test_import_refuses_a_knob_mismatch():
    job, man, cls = _ok()
    cls["knobs"]["t_species"] = 0.95
    assert any("t_species" in p for p in R.import_problems(job, man, cls, WANT))


def _fastq(path, names, seqs):
    with gzip.open(path, "wt") as fh:
        for n, s in zip(names, seqs):
            fh.write(f"@{n}\n{s}\n+\n{'I' * len(s)}\n")


@pytest.fixture
def raw(tmp_path):
    n = 7
    r1, r2 = str(tmp_path / "r_1.fq.gz"), str(tmp_path / "r_2.fq.gz")
    _fastq(r1, [f"p{i}/1" for i in range(n)], ["ACGT" * (i + 1) for i in range(n)])
    _fastq(r2, [f"p{i}/2" for i in range(n)], ["TTGCA" * (i + 1) for i in range(n)])
    mask = np.array([0, 1, 0, 1, 1, 0, 0], bool)
    return r1, r2, mask


def _text(p):
    return gzip.open(p, "rt").read()


def test_remote_extraction_is_recruit_extract_pairs(raw, tmp_path):
    r1, r2, mask = raw
    a = [str(tmp_path / f"a_{i}.fq.gz") for i in (1, 2)]
    b = [str(tmp_path / f"b_{i}.fq.gz") for i in (1, 2)]
    assert R.extract_pairs(r1, r2, mask, *a) == RJ.extract_pairs(r1, r2, mask, *b) == 3
    assert _text(a[0]) == _text(b[0]) and _text(a[1]) == _text(b[1])
    assert _text(b[0]).splitlines()[0::4] == ["@1", "@3", "@4"]


def test_remote_refuses_a_mask_code_or_db_mismatch(raw, tmp_path):
    r1, r2, mask = raw
    jd, db, code = tmp_path / "job", tmp_path / "db", tmp_path / "code"
    for d in (jd, db, code):
        d.mkdir()
    packed = np.packbits(mask)
    np.save(jd / "unbinned.mask.npy", packed)
    (code / "mag_read_lca.py").write_text("print(1)\n")
    json.dump({"hash": "k" * 64}, open(db / "build_key.json", "w"))
    job = {"mask_file": "unbinned.mask.npy", "pairs": 7, "unbinned_pairs": 3,
           "mask_sha256": hashlib.sha256(packed.tobytes()).hexdigest(),
           "mag_read_lca_sha256": RJ.sha256_file(str(code / "mag_read_lca.py")), "db_key": "k" * 64}
    got, probs = RJ.checks(job, str(jd), str(db), str(code))
    assert probs == [] and (got == mask).all()
    for k, v in (("mask_sha256", "x"), ("unbinned_pairs", 4), ("mag_read_lca_sha256", "x"), ("db_key", "x" * 64)):
        bad = dict(job, **{k: v})
        assert RJ.checks(bad, str(jd), str(db), str(code))[1], k


def test_remote_classify_args_swap_paths_and_backend():
    job = {"classify_args": R.classify_cmd("{DB}", "{R1}", "{OUT}", preset="sr", threads="{THREADS}",
                                           knobs=R.DEFAULT_PARAMS["read_knobs"], reads2="{R2}",
                                           mm_args=R.DEFAULT_PARAMS["mm_args"])[4:]}
    a = RJ.classify_argv(job, "/db", "/q1", "/q2", "/o/reads_all", "gpu", 2)
    assert a[:7] == ["classify", "--db", "/db", "--reads", "/q1", "--out", "/o/reads_all"]
    assert a[a.index("--backend") + 1] == "gpu" and a[a.index("--reads2") + 1] == "/q2"
    assert a[a.index("--threads") + 1] == "2" and a[a.index("--t-species") + 1] == "0.995"
