"""refdb (REFDB manifest, lineage table, map wrapper, poplar launcher) on toy data. Every test
points refdb's configuration (sources, exclusions, cache dir, lookup tables) at tmp_path and
replaces the GTDB acc map and the GTDB taxonomy with fakes: no real REFDB file, no network.
Most tests replace the NCBI resolver with a fake too; the real-resolver tests (the end of this
file) run the real one, in process and in its child interpreter, with taxopy on the tests'
mini taxdump (tests/fixtures/taxdump_mini, never the 2.7 GB dump), and load the resolver's
_common under an os.makedirs that refuses to create any directory outside tmp_path. The map
test runs the real minimap2 (common.MINIMAP2) on ~0.3 Mbp of toy genomes with 2 threads.

Run from prFBA/:
    ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_refdb.py
"""
import errno
import json
import os
import random
import shutil
import subprocess
import sys

import pytest

from mag_pipeline import common as C
from mag_pipeline import fragsearch as F
from mag_pipeline import refdb as RD
from mag_pipeline import refs as R

HAVE_MM2 = os.access(C.MINIMAP2, os.X_OK)

# NCBI lineages by taxon id (the fake resolver) and the panel truth
NCBI = {
    100: {"Kingdom": "Bacteria", "Family": "Fam1", "Genus": "Gen1", "Species": "Gen1 alpha"},
    200: {"Kingdom": "Bacteria", "Family": "Fam1", "Genus": "Gen2", "Species": "Gen2 beta"},
    300: {"Kingdom": "Bacteria", "Family": "Fam2", "Genus": "Gen3", "Species": "Gen3 gamma"},
    400: {"Kingdom": "Bacteria", "Family": "Fam1", "Genus": "Gen1", "Species": "Gen1 alpha"},
}
TRUTH = {"cell1": {"src_genome_id": "100.1", "truth_lineage": dict(NCBI[100])},
         "cell2": {"src_genome_id": "200.1", "truth_lineage": dict(NCBI[200])}}
ACC_MAP = {"GCA_000000100.1": {"bvbrc_genome_id": "100.1"},
           "GCF_000000300.1": {"bvbrc_genome_id": "300.1"}}
GTDB = {"GCA_000000100.1": {"family": "GFam1", "genus": "GGen1", "species": "GGen1 alpha"},
        "GCF_000000300.1": {"family": "GFam2", "genus": "GGen3", "species": "GGen3 gamma"}}


def _rand(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(seq, rate, rng):
    return "".join(rng.choice([x for x in "ACGT" if x != b]) if rng.random() < rate else b
                   for b in seq)


@pytest.fixture
def db(tmp_path, monkeypatch):
    """Three sources with overlaps, exclusions and a truncated copy; refdb pointed at them."""
    rng = random.Random(1203)
    d = {k: tmp_path / k for k in ("panel", "cache", "sludge")}
    for p in d.values():
        p.mkdir()
    base = _rand(rng, 30000)
    seqs = {"100.1": [("c1", base[:20000]), ("c2", base[20000:])],
            "200.1": [("c1", _rand(rng, 25000))],
            "300.1": [("c1", _mutate(base, 0.05, rng))],
            "400.1": [("c1", _mutate(base, 0.01, rng))],
            "500.1": [("c1", _rand(rng, 1000))],
            "800.1": [("a", "ACGT" * 50), ("b", "ACGT" * 50), ("c", "ACGT" * 50)]}

    def put(src, gid, recs, named=True):
        p = str(d[src] / f"{gid}.fna")
        C.write_fasta(p, [(f"{gid}|{n}" if named else n, s) for n, s in recs])
        return p

    put("panel", "100.1", seqs["100.1"])
    put("panel", "200.1", seqs["200.1"])
    put("panel", "800.1", seqs["800.1"])                     # 3 records = "truncated"
    put("cache", "200.1", seqs["200.1"])                     # duplicate of a panel genome
    put("cache", "300.1", seqs["300.1"])
    C.write_json(str(d["cache"] / "300.1.json"), {"n_contigs": 1, "bp": 30000})
    put("sludge", "100.1", seqs["100.1"], named=False)        # duplicate, bare headers
    put("sludge", "400.1", seqs["400.1"], named=False)
    put("sludge", "500.1", seqs["500.1"], named=False)        # excluded by name
    put("sludge", "800.1", [("x", "ACGT" * 100)], named=False)  # stands in for the panel copy
    (d["sludge"] / "600.1.fna").write_text("")                # empty
    (d["sludge"] / "notagid.fna").write_text(">x\nACGT\n")   # not a BV-BRC id: skipped
    counts = tmp_path / "contig_counts.tsv"
    counts.write_text("genome_id\tn_contigs\ttotal_bp\n100.1\t2\t30000\n")
    truth = tmp_path / "truth.json"
    truth.write_text(json.dumps(TRUTH))
    sludge_tax = tmp_path / "sludge_gtdb.json"
    sludge_tax.write_text(json.dumps({"400.1": {"Family": "OldFam1", "Genus": "OldGen1",
                                                "Species": "OldGen1 alpha"}}))
    monkeypatch.setattr(RD, "SOURCES", (("panel", str(d["panel"])), ("cache", str(d["cache"])),
                                        ("sludge", str(d["sludge"]))))
    monkeypatch.setattr(RD, "EXCLUDED", {("sludge", "500.1"): "toy exclusion"})
    monkeypatch.setattr(RD, "TRUNCATION_N_CONTIGS", 3)
    monkeypatch.setattr(RD, "REFDB_DIR", str(tmp_path / "refdb"))
    monkeypatch.setattr(RD, "PANEL_COUNTS", str(counts))
    monkeypatch.setattr(RD, "PANEL_TRUTH", str(truth))
    monkeypatch.setattr(RD, "SLUDGE_GTDB_TAXONOMY", str(sludge_tax))
    for f in ("nodes.dmp", "names.dmp", "merged.dmp"):   # the stamp's taxdump: three real
        (tmp_path / f).write_text(f"{f} (fixture)\n")     # files (a stamp needs merged.dmp)
    monkeypatch.setattr(RD, "TAXDUMP", tuple(str(tmp_path / f)
                                             for f in ("nodes.dmp", "names.dmp", "merged.dmp")))
    monkeypatch.setattr(RD, "_SERVED_CHECK", {"checked": set(), "logged": False})
    calls = []

    def resolver(taxa):
        calls.append(sorted(taxa))
        return {int(t): dict(NCBI[int(t)]) for t in taxa if int(t) in NCBI}
    monkeypatch.setattr(RD, "NCBI_RESOLVER", resolver)
    monkeypatch.setattr(R, "acc_map", lambda: ACC_MAP)
    monkeypatch.setattr(R, "gtdb_lineage", lambda acc: dict(GTDB.get(acc, {})))
    RD._lineage_table_cached.cache_clear()
    return {"dirs": d, "seqs": seqs, "resolver_calls": calls, "tmp": tmp_path}


def test_manifest_dedup_precedence_exclusions_and_bp_sources(db):
    rows = RD.manifest()
    by = {r["gid"]: r for r in rows}
    assert [r["gid"] for r in rows] == sorted(by)
    assert sorted(by) == ["100.1", "200.1", "300.1", "400.1", "800.1"]
    assert by["100.1"]["source"] == "panel" and by["100.1"]["also_in"] == ["sludge"]
    assert by["200.1"]["source"] == "panel" and by["200.1"]["also_in"] == ["cache"]
    assert by["300.1"]["source"] == "cache" and by["300.1"]["bp_source"] == "sidecar"
    assert by["100.1"]["bp_source"] == "contig_counts.tsv" and by["100.1"]["bp"] == 30000
    assert by["400.1"]["bp_source"] == "counted" and by["400.1"]["bp"] == 30000
    # the panel copy of 800.1 has exactly TRUNCATION_N_CONTIGS records: the sludge copy stands in
    assert by["800.1"]["source"] == "sludge" and by["800.1"]["bp"] == 400
    info = RD.manifest_info()
    why = {(e["source"], e["gid"]): e["reason"] for e in info["excluded"]}
    assert why[("sludge", "500.1")] == "toy exclusion"
    assert why[("sludge", "600.1")] == "empty FASTA"
    assert "suspected truncation" in why[("panel", "800.1")]
    assert info["n_duplicate_copies"] == 2
    assert any(p.endswith("notagid.fna") for p in info["skipped_non_numeric"]["sludge"])
    assert RD.describe()["precedence"] == ["panel", "cache", "sludge"]


def test_manifest_stamp_cache_and_incremental_rebuild(db, monkeypatch):
    RD.manifest()
    counted = []
    real = RD.count_fasta
    monkeypatch.setattr(RD, "count_fasta", lambda p: counted.append(p) or real(p))
    first = RD.manifest_info()["stamp_sha256"]
    RD.manifest()                                          # unchanged sources: cached TSV
    assert counted == [] and RD.manifest_info()["stamp_sha256"] == first
    rng = random.Random(7)
    C.write_fasta(str(db["dirs"]["cache"] / "900.1.fna"), [("900.1|c1", _rand(rng, 5000))])
    rows = {r["gid"]: r for r in RD.manifest()}            # stamp changed: incremental rebuild
    assert "900.1" in rows and rows["900.1"]["bp"] == 5000
    assert [os.path.basename(p) for p in counted] == ["900.1.fna"]   # nothing else recounted
    assert RD.manifest_info()["stamp_sha256"] != first


def test_targets_gids_exclude_and_strict(db):
    allp = RD.targets()
    assert [C.fasta_stem(p) for p in allp] == ["100.1", "200.1", "300.1", "400.1", "800.1"]
    assert [C.fasta_stem(p) for p in RD.targets(gids=["400.1", "100.1"])] == ["100.1", "400.1"]
    assert [C.fasta_stem(p) for p in RD.targets(exclude=["100.1", "300.1"])] == [
        "200.1", "400.1", "800.1"]
    with pytest.raises(KeyError):
        RD.targets(gids=["100.1", "999.9"])
    assert [C.fasta_stem(p) for p in RD.targets(gids=["100.1", "999.9"], strict=False)] == [
        "100.1"]
    assert RD.targets(gids=["800.1"])[0].startswith(str(db["dirs"]["sludge"]))


def test_lineage_sources_one_namespace_and_missing(db):
    RD.build_lineages()
    assert db["resolver_calls"] == [[100, 200, 300, 400, 800]]
    a = RD.lineage("100.1")
    assert (a["source"], a["Family"], a["Species"], a["system"]) == (
        "panel_truth", "Fam1", "Gen1 alpha", "ncbi")
    assert (a["gtdb_source"], a["gtdb_accession"], a["gtdb_Species"]) == (
        "gtdb_r226_acc_map", "GCA_000000100.1", "GGen1 alpha")
    s = RD.lineage("400.1")                    # sludge genome: NCBI from taxopy, old GTDB aside
    assert (s["source"], s["Species"]) == ("taxopy", "Gen1 alpha")
    assert (s["gtdb_source"], s["gtdb_Species"]) == ("sludge_gtdb_pre_r226", "OldGen1 alpha")
    assert RD.lineage("300.1")["gtdb_source"] == "gtdb_r226_acc_map"
    u = RD.lineage("800.1")
    assert u["source"] == "unresolved" and u["organism"] == "800.1"
    m = RD.lineage("999.1")
    assert m["source"] == "missing" and m["Family"] is None and m["taxon_id"] == 999
    # one namespace: the panel genome and the sludge genome of the same NCBI species tie and
    # are deduplicated to one representative (the old-GTDB names would have kept both)
    hits = {g: dict(aligned_len=5000, identity=0.99, score=4900, matches=4950, n_blocks=1)
            for g in ("100.1", "400.1")}
    rec = F.to_record("q", 5000, hits, RD.lineage)
    sel = F.select_fragment(rec, F.FRAGMENT_KNOBS)
    assert sel["n_selected"] == 1
    assert len(sel["selected"][0]["equivalent_genomes"]) == 1


def test_ensure_lineages_resolves_only_missing_and_rebuilds_on_input_change(db):
    RD.build_lineages(["100.1", "200.1"])
    assert RD.ensure_lineages(["100.1", "200.1"]) == 0
    assert RD.ensure_lineages(["100.1", "300.1"]) == 1
    assert db["resolver_calls"][-1] == [300]
    assert RD.lineage("300.1")["Family"] == "Fam2"
    # a changed lookup input rebuilds every row already in the table
    (db["tmp"] / "truth.json").write_text(json.dumps({}))
    RD.build_lineages(["400.1"])
    assert db["resolver_calls"][-1] == [100, 200, 300, 400]
    assert RD.lineage("100.1")["source"] == "taxopy"


def test_subset_takes_seeds_then_same_rank_within_budget(db):
    gids, bp = RD.subset(["300.1"], rank="Family", max_bp=10**9)
    assert gids == ["300.1"]                                # Fam2 has no other member
    gids, bp = RD.subset(["100.1"], rank="Family", max_bp=10**9)
    assert gids == ["100.1", "200.1", "400.1"] and bp == 85000
    gids, bp = RD.subset(["100.1"], rank="Family", max_bp=60000)
    assert gids == ["100.1", "200.1"] and bp == 55000


def test_part_rss_and_sizes():
    assert RD._size_bp("4G") == 4e9 and RD._size_bp("500M") == 5e8
    assert RD.part_rss_gb(41.5e9, "4G") == pytest.approx(0.4 + 7.2 * 4)
    assert RD.part_rss_gb(0.4e9, "4G") == pytest.approx(0.4 + 7.2 * 0.4)
    with pytest.raises(ValueError):
        RD._size_bp("4 GB")


@pytest.mark.skipif(not HAVE_MM2, reason=f"minimap2 not found at {C.MINIMAP2}")
def test_map_split_prefix_exclusion_and_renaming(db, tmp_path):
    w = F.sample_windows(str(db["dirs"]["panel"] / "100.1.fna"), 3000, 3, "t|100.1")
    q = str(tmp_path / "q.fa")
    C.write_fasta(q, [(f"w{x['window']}", x["seq"]) for x in w["windows"]])
    out = str(tmp_path / "out" / "hits.paf.gz")
    s = RD.map(q, out, preset="map-ont", threads=2, exclude=["100.1"])
    assert s["cmd"][s["cmd"].index("-I") + 1] == "4G" and "--split-prefix" in s["cmd"]
    assert all(x in s["cmd"] for x in F.PRODUCTION_MM_EXTRA)
    assert s["refdb"]["n_targets"] == 4 and s["refdb"]["n_excluded_gids"] == 1
    assert s["target_records_renamed"] == 2            # bare sludge headers (400.1, 800.1)
    hits = F.parse_paf(out)
    assert set(hits) == {"w0", "w1", "w2"}
    genomes = {g for h in hits.values() for g in h["hits"]}
    assert "100.1" not in genomes and "400.1" in genomes
    best = {f: max(h["hits"].items(), key=lambda kv: kv[1]["score"])[0] for f, h in hits.items()}
    assert set(best.values()) == {"400.1"}              # the 1% copy beats the 5% copy
    assert not [p for p in os.listdir(os.path.dirname(out)) if p.startswith(".mm2split")]


def test_poplar_script_content_and_syntax(db, tmp_path):
    q = tmp_path / "reads.fa.gz"
    q.write_bytes(b"")
    script = str(tmp_path / "launch" / "pop.sh")
    RD.poplar_script(str(q), "S1 reads", script, exclude=["300.1"])
    text = open(script).read()
    assert "ssh -O check poplar" in text and "SESSION=magp_S1_reads" in text
    assert "tmux new-session -d -s $SESSION" in text
    assert "nice -n 10" in text and "/scratch1/afreiburger/magp_refdb" in text
    assert "-x sr -c -N 1000 -p 0.2 --secondary=yes --frag=no -t 32 -I 4G --split-prefix" in text
    assert "rsync -aL" in text and "-ge 5" in text
    # the guards come before anything on poplar is overwritten
    assert text.index("grep -qx '$SESSION'") < text.index("rsync -aL")
    assert text.index("FREE_GB\" -lt \"$NEED_GB\"") < text.index("rsync -aL")
    assert text.index("FREE_GB\" -lt \"$NEED_GB\"") < text.index("cat > $JOB/run.sh")
    body = text.split("<<'REMOTE_JOB'\n", 1)[1]
    assert body.index("rm -rf done.json") < body.index('"$MM" --version')
    assert body.index("gzip -t hits.paf.gz.tmp") < body.index("> done.json.tmp")
    assert 'gzip -cdf "$path"' in body
    listing = C.read_tsv(script + ".targets.tsv")
    assert [r["gid"] for r in listing] == ["100.1", "200.1", "400.1", "800.1"]
    tj = C.read_json(script + ".targets.json")
    assert tj["n_targets"] == 4 and tj["cluster_targets_digest"]["n"] == 4
    assert tj["refdb_targets_digest"] == RD.targets_digest(RD.target_rows(exclude=["300.1"]))
    assert subprocess.run(["bash", "-n", script]).returncode == 0
    with pytest.raises(ValueError):
        RD.poplar_script(str(q), "x", str(tmp_path / "x.sh"), threads=64)
    RD.poplar_script(str(q), "ctg", str(tmp_path / "c.sh"), preset="map-ont")
    assert "-x map-ont -c -N 50 -p 0.5 -t 32" in open(tmp_path / "c.sh").read()


_FAKE_TOOLS = {
    # never reaches a host: '-O check' answers from FAKE_SSH_MASTER_RC, 'ssh poplar CMD' runs
    # CMD here (with these fakes first on PATH)
    "ssh": """#!/bin/bash
echo "ssh $*" >> "$FAKE_LOG"
if [ "$1" = "-O" ]; then exit "${FAKE_SSH_MASTER_RC:-0}"; fi
if [ "$1" != "poplar" ]; then echo "fake ssh: unexpected host $1" >&2; exit 99; fi
shift
exec bash -c "$*"
""",
    "rsync": """#!/bin/bash
echo "rsync $*" >> "$FAKE_LOG"
args=()
for a in "$@"; do args+=("${a/poplar:/}"); done
exec @RSYNC@ "${args[@]}"
""",
    "tmux": """#!/bin/bash
echo "tmux $*" >> "$FAKE_LOG"
case "$1" in
  ls) [ -s "$FAKE_TMUX_SESSIONS" ] || exit 1
      if [ "$2" = "-F" ]; then cut -d: -f1 "$FAKE_TMUX_SESSIONS"; else cat "$FAKE_TMUX_SESSIONS"; fi ;;
  new-session) echo "$*" >> "$FAKE_TMUX_STARTED" ;;
  *) exit 0 ;;
esac
""",
    "free": """#!/bin/bash
echo "               total        used        free      shared  buff/cache   available"
echo "Mem:            3000        1000         100           0        1900        ${FAKE_FREE_AVAIL:-2000}"
""",
    "df": """#!/bin/bash
if [ "$1" = "-P" ]; then
  echo "Filesystem 1073741824-blocks Used Available Capacity Mounted on"
  echo "/dev/fake 10000 1000 ${FAKE_DF_AVAIL_GB:-5000} 10% /scratch1"
else
  echo "/dev/fake 10T 1T ${FAKE_DF_AVAIL_GB:-5000}G 10% /scratch1"
fi
""",
}


def test_poplar_launcher_guards_refuse_before_touching_poplar(db, tmp_path):
    """The FM-side launcher run with fake ssh / rsync / tmux / free / df first on PATH (the real
    ssh is never reached): each guard refuses before any rsync or overwrite; a passing run
    removes the job's stale outputs, uploads the job and starts exactly one tmux session."""
    import gzip
    import shutil
    rsync = shutil.which("rsync")
    if rsync is None:
        pytest.skip("rsync not installed")
    fake = tmp_path / "fakebin"
    fake.mkdir()
    for name, text in _FAKE_TOOLS.items():
        (fake / name).write_text(text.replace("@RSYNC@", rsync))
        os.chmod(fake / name, 0o755)
    q = tmp_path / "reads.fa.gz"
    with gzip.open(q, "wt") as fh:
        fh.write(">r0/1\nACGTACGTAC\n>r0/2\nACGTACGTAC\n")
    remote = tmp_path / "remote"
    script = str(tmp_path / "launch" / "pop.sh")
    RD.poplar_script(str(q), "toy", script, threads=2, remote_root=str(remote))
    job = remote / "jobs" / "toy"
    sessions, started, log = tmp_path / "sessions", tmp_path / "started", tmp_path / "log"

    def launch(sessions_running=(), **env):
        for p in (sessions, started, log):
            if p.exists():
                p.unlink()
        if sessions_running:
            sessions.write_text("".join(f"{s}: 1 windows\n" for s in sessions_running))
        base = {k: v for k, v in os.environ.items()
                if not k.startswith("FAKE_") and k != "NEED_SCRATCH_GB"}
        e = {**base, "PATH": f"{fake}:{os.environ['PATH']}", "FAKE_LOG": str(log),
             "FAKE_TMUX_SESSIONS": str(sessions), "FAKE_TMUX_STARTED": str(started),
             **{k: str(v) for k, v in env.items()}}
        r = subprocess.run(["bash", script], capture_output=True, text=True, env=e, timeout=120)
        calls = log.read_text() if log.exists() else ""
        return r, calls

    os.replace(q, str(q) + ".away")                   # the query is not written yet
    r, calls = launch()
    assert r.returncode == 1 and "no query at" in r.stderr and calls == ""
    os.replace(str(q) + ".away", q)
    r, calls = launch(FAKE_SSH_MASTER_RC=255)
    assert r.returncode == 1 and "ssh -O check" in r.stderr and calls.strip() == (
        "ssh -O check poplar")
    r, calls = launch(FAKE_FREE_AVAIL=10)
    assert r.returncode == 1 and "10 GB available" in r.stderr and "rsync" not in calls
    r, calls = launch([f"magp_j{i}" for i in range(5)])
    assert r.returncode == 1 and "already 5" in r.stderr and "rsync" not in calls
    # this job's own session is running: its run.sh, query and outputs are left alone
    job.mkdir(parents=True)
    (job / "run.sh").write_text("OLD\n")
    (job / "done.json").write_text("{}\n")
    (job / "hits.paf.gz").write_bytes(b"old")
    r, calls = launch(["magp_toy", "other"])
    assert r.returncode == 1 and "magp_toy is running" in r.stderr
    assert "rsync" not in calls and "rm -rf" not in calls and "cat >" not in calls
    assert (job / "run.sh").read_text() == "OLD\n" and (job / "done.json").exists()
    assert not started.exists()
    # a session whose name merely starts with this job's name does not block it ...
    r, calls = launch(["magp_toy_old"], FAKE_DF_AVAIL_GB=1)
    assert "is running" not in r.stderr
    # ... but too little scratch space does (before any copy), unless overridden
    assert r.returncode == 1 and "GB free" in r.stderr and "rsync" not in calls
    assert (job / "done.json").exists()
    r, calls = launch(FAKE_DF_AVAIL_GB=1, NEED_SCRATCH_GB=0)
    assert r.returncode == 0, r.stderr
    assert not (job / "done.json").exists() and not (job / "hits.paf.gz").exists()
    assert (job / "run.sh").read_text().startswith("#!/bin/bash")
    assert (job / "query.gz").is_file() and (job / "targets.json").is_file()
    assert C.read_json(str(job / "targets.json")) == C.read_json(script + ".targets.json")
    tsv = (job / "targets.tsv").read_text().splitlines()
    assert len(tsv) == 5 and all(x.split("\t")[1].startswith(str(remote / "refdb")) for x in tsv)
    assert all(os.path.isfile(x.split("\t")[1]) for x in tsv)
    assert started.read_text().count("new-session") == 1 and "-s magp_toy " in started.read_text()
    # the default need (model) fits the fake 5000 GB
    r, _ = launch()
    assert r.returncode == 0 and "need ~" in r.stdout


@pytest.mark.skipif(not HAVE_MM2, reason=f"minimap2 not found at {C.MINIMAP2}")
def test_poplar_job_body_maps_like_map_fragments_and_imports_into_cluster(db, tmp_path):
    """The remote job of poplar_script, run here on the toy REFDB (2 threads), writes the same
    PAF as fragsearch.map_fragments with the same flags and target order, and its minimap2.log /
    minimap2.version pass cluster.paf_import_record for read pairs."""
    import gzip
    import shutil
    from mag_pipeline import cluster as CL
    # one source FASTA gzipped (REFDB's scan accepts .fna.gz): the job decompresses it
    src = db["dirs"]["sludge"] / "400.1.fna"
    with open(src, "rb") as fi, gzip.open(str(src) + ".gz", "wb") as fo:
        fo.write(fi.read())
    src.unlink()
    rng = random.Random(7)
    seqs = [s for _, _, s in C.read_fasta(str(db["dirs"]["panel"] / "100.1.fna"))]
    recs = []
    for j in range(40):                       # 2x151 bp pairs, names as cluster.extract_pairs
        s = seqs[j % len(seqs)]
        a = rng.randrange(0, len(s) - 500)
        m1 = s[a:a + 151]
        m2 = s[a + 300:a + 451][::-1].translate(str.maketrans("ACGT", "TGCA"))
        recs += [(f"r{j}/1", m1), (f"r{j}/2", m2)]
    q = str(tmp_path / "reads.fa")
    C.write_fasta(q, recs)
    remote = tmp_path / "remote"
    script = str(tmp_path / "launch" / "pop.sh")
    RD.poplar_script(q, "toy", script, threads=2, exclude=["300.1"], remote_root=str(remote))
    text = open(script).read()
    body = text.split("<<'REMOTE_JOB'\n", 1)[1].split("\nREMOTE_JOB\n", 1)[0]
    job = remote / "jobs" / "toy"
    (job / "tmp").mkdir(parents=True)
    (remote / "bin").mkdir()
    os.symlink(C.MINIMAP2, remote / "bin" / "minimap2")
    shutil.copy(q, job / "query")
    listing = C.read_tsv(script + ".targets.tsv")
    assert any(r["path"].endswith("400.1.fna.gz") for r in listing)
    with open(job / "targets.tsv", "w") as fh:                 # local paths stand in for /scratch1
        fh.writelines(f"{r['gid']}\t{r['path']}\n" for r in listing)
    (job / "run.sh").write_text(body + "\n")
    (job / "done.json").write_text('{"stale": true}\n')        # an earlier run's outputs
    (job / "hits.paf.gz").write_bytes(b"stale")
    r = subprocess.run(["bash", str(job / "run.sh")], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    for f in ("hits.paf.gz", "minimap2.log", "minimap2.version", "done.json"):
        assert (job / f).is_file(), f
    assert "stale" not in (job / "done.json").read_text()
    assert not (job / "tmp").exists() and not (job / "hits.paf.gz.tmp").exists()
    ref = str(tmp_path / "fm" / "hits.paf.gz")
    F.map_fragments(q, [r["path"] for r in listing], ref, preset="sr", threads=2,
                    split_index="4G", extra=RD.POPLAR_EXTRA["sr"])
    with gzip.open(job / "hits.paf.gz", "rt") as a, gzip.open(ref, "rt") as b:
        got, want = a.read(), b.read()
    assert got == want and got.count("\n") >= 40
    # 400.1 (the gzipped source, 1% from 100.1) is hit: its FASTA was decompressed
    assert {x.split("\t")[5].split("|", 1)[0] for x in got.splitlines()} == {"100.1", "400.1"}
    rec = CL.paf_import_record(str(job / "hits.paf.gz"), "read_pair")
    assert rec["preset"] == "sr" and rec["n_cap"] == 1000 and rec["split_index"] == "4G"
    # done.json carries the sha256 of the query the job mapped (cluster compares it with the
    # pool's query file)
    assert rec["job_query_sha256"] == C.sha256_file(q) == C.read_json(
        str(job / "done.json"))["query_sha256"]
    # the job's targets.json (uploaded beside the PAF and fetched back with it) binds the import
    # to its target set in cluster's own formula: this PAF (300.1 excluded) imports against the
    # same targets and is refused against all of REFDB
    tj = C.read_json(script + ".targets.json")
    assert tj["cluster_targets_digest"] == CL.targets_digest(RD.targets(exclude=["300.1"]))
    shutil.copy(script + ".targets.json", job / "targets.json")
    rec2 = CL.paf_import_record(str(job / "hits.paf.gz"), "read_pair",
                                targets=[r["path"] for r in listing])
    assert rec2["targets_binding"]["how"] == "targets.json"
    with pytest.raises(ValueError, match="mapped against other targets"):
        CL.paf_import_record(str(job / "hits.paf.gz"), "read_pair", targets=RD.targets())



def test_resolver_child_is_a_subprocess_with_checked_exit(monkeypatch):
    """The taxopy resolver runs as `C.PYTHON -c` (not a spawned multiprocessing pool, which
    re-imports __main__ and respawned dying workers forever from a stdin script): no taxa -> no
    child; a failing child raises instead of hanging."""
    assert RD._ncbi_lineages_subprocess(set()) == {}
    monkeypatch.setattr(C, "PYTHON", "false")
    with pytest.raises(RuntimeError, match="taxopy child failed"):
        RD._ncbi_lineages_subprocess({562})
    assert "from mag_pipeline import refdb as RD" in RD._RESOLVER_CHILD


def test_manifest_sees_a_changed_contig_counts_table_without_rebuild(db):
    """filestats rows taken from contig_counts.tsv are reused only while that table is the one
    the stored manifest used: a rewritten table reaches the manifest without --rebuild."""
    by = {r["gid"]: r for r in RD.manifest()}
    assert (by["100.1"]["bp"], by["100.1"]["bp_source"]) == (30000, "contig_counts.tsv")
    with open(RD.PANEL_COUNTS, "w") as fh:
        fh.write("genome_id\tn_contigs\ttotal_bp\n100.1\t2\t29999\n")
    st = os.stat(RD.PANEL_COUNTS)
    os.utime(RD.PANEL_COUNTS, ns=(st.st_atime_ns, st.st_mtime_ns + 10**9))
    by = {r["gid"]: r for r in RD.manifest()}
    assert (by["100.1"]["bp"], by["100.1"]["bp_source"]) == (29999, "contig_counts.tsv")
    assert by["400.1"]["bp_source"] == "counted"           # other rows are still reused
    assert C.read_json(os.path.join(RD.REFDB_DIR, "manifest.stamp.json"))["stats"][
        "counted"] == 0


def test_map_query_takes_targets_digest_and_listing_from_one_scan_before_mapping(
        db, tmp_path, monkeypatch):
    """A genome joining REFDB while minimap2 runs is neither in the returned digest / listing
    nor a KeyError: everything comes from the scan taken before mapping."""
    before = RD.target_rows()
    seen = {}

    def fake_map(q, tl, out, **kw):
        seen["targets"] = list(tl)
        seen["extra"] = kw["extra"]
        C.write_fasta(str(db["dirs"]["cache"] / "900.1.fna"), [("900.1|c1", "ACGT" * 300)])
        return {"cmd": ["minimap2"]}
    monkeypatch.setattr(F, "map_fragments", fake_map)
    q = str(tmp_path / "q.fa")
    C.write_fasta(q, [("w", "ACGT" * 100)])
    listing = str(tmp_path / "e1" / "targets.tsv")
    s = RD.map_query(q, str(tmp_path / "o.paf.gz"), preset="map-ont", threads=1,
                     targets_listing=listing)
    assert s["refdb"]["targets_digest"] == RD.targets_digest(before)
    assert s["refdb"]["n_targets"] == len(before) == len(seen["targets"])
    assert [r["gid"] for r in C.read_tsv(listing)] == [r["gid"] for r in before]
    assert "900.1" in {r["gid"] for r in RD.manifest()}                # REFDB did grow
    assert RD.targets_digest(RD.target_rows()) != s["refdb"]["targets_digest"]
    assert tuple(seen["extra"]) == tuple(F.PRODUCTION_MM_EXTRA)     # map-ont: frozen flags only
    RD.map_query(q, str(tmp_path / "o2.paf.gz"), preset="sr", threads=1)
    assert tuple(seen["extra"]) == ("-c", "-N", "1000", "-p", "0.2", "--secondary=yes", "--frag=no")


@pytest.mark.skipif(not HAVE_MM2, reason=f"minimap2 not found at {C.MINIMAP2}")
def test_map_sr_reads_carry_the_read_flags_that_cluster_import_requires(db, tmp_path):
    """`refdb map --preset sr` maps reads with step 8's read flags (cluster.READ_MM_EXTRA, -N 1000 since
    2026-12-10, -p 0.2 since 2026-12-11), so its PAF passes cluster.paf_import_record for read pairs; map-ont (step 7's E1) keeps the
    frozen PRODUCTION_MM_EXTRA."""
    from mag_pipeline import cluster as CL
    assert tuple(RD.PRESET_EXTRA["sr"]) == tuple(CL.READ_MM_EXTRA)
    seqs = [s for _, _, s in C.read_fasta(str(db["dirs"]["panel"] / "100.1.fna"))]
    q = str(tmp_path / "reads.fa")
    C.write_fasta(q, [(f"r{j}/1", seqs[0][j * 300:j * 300 + 151]) for j in range(10)])
    out = str(tmp_path / "sr" / "hits.paf.gz")
    s = RD.map(q, out, preset="sr", threads=2)
    assert s["cmd"][s["cmd"].index("-x") + 1] == "sr"
    assert "--secondary=yes" in s["cmd"] and "--frag=no" in s["cmd"]
    assert CL.paf_import_record(out, "read_pair")["preset"] == "sr"
    s2 = RD.map(q, str(tmp_path / "ont" / "hits.paf.gz"), preset="map-ont", threads=2)
    i = s2["cmd"].index("-x")
    assert s2["cmd"][i:i + 2 + len(F.PRODUCTION_MM_EXTRA)] == ["-x", "map-ont",
                                                              *F.PRODUCTION_MM_EXTRA]
    assert s2["cmd"][i + 2 + len(F.PRODUCTION_MM_EXTRA)] == "-t"


# ------------------------------------------------- REFDB's own files cut short by a crash
def _cut_file(path, how):
    """What a crash or power cut can leave of a file written without fsync."""
    data = open(path, "rb").read()
    lines = data.splitlines(keepends=True)
    if how == "empty":
        out = b""
    elif how == "at_a_line":                 # the header and the first row
        out = b"".join(lines[:2])
    else:                                    # the last row cut after its second column
        out = b"".join(lines[:-1]) + b"\t".join(lines[-1].split(b"\t")[:2])
    with open(path, "wb") as fh:
        fh.write(out)


@pytest.mark.parametrize("how", ["empty", "at_a_line", "mid_row"])
def test_a_manifest_cut_short_is_built_again_never_returned_short(db, how):
    full = RD.manifest()
    P = RD._paths()
    _cut_file(P["manifest"], how)
    assert RD.manifest() == full                         # not 0 rows, 1 row or a crash
    assert RD._read_manifest(P["manifest"]) == full      # and repaired on disk
    rec = C.read_json(P["stamp"])
    assert rec["n_genomes"] == len(full) and RD.manifest_info()["n_genomes"] == len(full)


def test_filestats_and_lineage_rows_cut_short_are_counted_or_resolved_again(db):
    full = RD.manifest()
    P = RD._paths()
    n_stats = len(C.read_tsv(P["filestats"]))
    _cut_file(P["filestats"], "mid_row")                 # that file is counted again
    os.remove(P["stamp"])                                # (the next call reads filestats)
    assert RD.manifest() == full
    st = C.read_json(P["stamp"])["stats"]       # only the cut row's file is counted again
    assert st["counted"] == 1 and sum(st.values()) == n_stats
    gids = ["100.1", "200.1", "300.1", "400.1"]
    RD.build_lineages(gids)
    before = RD.lineage("400.1")
    assert before["Family"] == "Fam1"
    n_calls = len(db["resolver_calls"])
    _cut_file(P["lineages"], "mid_row")                  # 400.1's row: gid and taxon only
    assert RD.lineage("400.1")["source"] == "missing"    # never a row with ranks None
    assert RD.ensure_lineages(gids) == 1                 # resolved again, alone
    assert db["resolver_calls"][n_calls:] == [[400]]
    assert RD.lineage("400.1") == before


# ---------------- the lineage table's stamp: merged.dmp, LINEAGE_VERSION, a stale table (2026-12-28)
_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TAXDUMP_FILES = ("nodes.dmp", "names.dmp", "merged.dmp")
assert os.path.abspath(RD.__file__).startswith(_REPO + os.sep), RD.__file__   # this tree's


def _toy_taxdump(db, monkeypatch):
    """Three real (tiny) dump files for TAXDUMP, so their stamps carry sizes (the fixture's
    nonexistent path stamps as None and would prove nothing)."""
    d = db["tmp"] / "taxdump"
    d.mkdir()
    for f in TAXDUMP_FILES:
        (d / f).write_text(f"{f}\n")
    monkeypatch.setattr(RD, "TAXDUMP", tuple(str(d / f) for f in TAXDUMP_FILES))
    return d


def _table_bytes():
    P = RD._paths()
    return tuple(open(P[k], "rb").read() for k in ("lineages", "lineages_stamp"))


@pytest.fixture
def guarded_resolver_load(monkeypatch, tmp_path):
    """The resolver's _common is loaded afresh in the test (the cached _RESOLVER_MODULE is
    dropped, and whatever was cached is put back after) under an os.makedirs that refuses
    (PermissionError) any directory outside tmp_path that does not exist yet: importing _common
    runs its ensure_dirs(), a makedirs of the live tree's region_validation/data, figures and
    data/hits, which a test may find (a no-op) but never creates. Yields the refused paths."""
    name = RD._RESOLVER_MODULE
    cached = sys.modules.pop(name, None)
    real, refused, root = os.makedirs, [], str(tmp_path)

    def guarded(path, *args, **kwargs):
        p = os.path.abspath(os.fspath(path))
        if p != root and not p.startswith(root + os.sep) and not os.path.exists(p):
            refused.append(p)
            raise PermissionError(errno.EACCES, "makedirs outside tmp_path refused by the test", p)
        return real(path, *args, **kwargs)
    monkeypatch.setattr(os, "makedirs", guarded)
    yield refused
    sys.modules.pop(name, None)
    if cached is not None:
        sys.modules[name] = cached


def test_taxdump_names_merged_dmp_and_lineage_version_marks_the_fix(guarded_resolver_load):
    """The module under test is this tree's; by default (TAXDUMP None) its lineage stamp names
    the three dump files the resolver opens, read from the resolver's own _common (this tree's
    region_validation/scripts/_common.py, loaded by path), and LINEAGE_VERSION is past the tables
    made without merged.dmp (version 1, e.g. the table of 2026-12-27)."""
    assert os.path.abspath(RD.__file__).startswith(_REPO + os.sep)
    assert RD.TAXDUMP is None
    com = RD._resolver_common()
    assert guarded_resolver_load == []                     # nothing outside tmp_path created
    assert os.path.realpath(com.__file__) == os.path.realpath(
        os.path.join(_REPO, "region_validation", "scripts", "_common.py"))
    assert RD._resolver_common() is com and "_common" not in {
        n for n, m in sys.modules.items() if m is com}
    files = RD._taxdump_files()
    assert files == (com.TAXDUMP_NODES, com.TAXDUMP_NAMES, com.TAXDUMP_MERGED)
    assert [os.path.basename(p) for p in files] == list(TAXDUMP_FILES)
    assert RD.LINEAGE_VERSION == 2


def test_lineage_stamp_names_merged_dmp_and_a_changed_merged_dmp_is_refused(db, monkeypatch):
    d = _toy_taxdump(db, monkeypatch)
    RD.build_lineages(["100.1", "200.1"])
    inputs = C.read_json(RD._paths()["lineages_stamp"])["inputs"]
    assert [os.path.basename(s["path"]) for s in inputs["taxdump"]] == list(TAXDUMP_FILES)
    assert inputs["taxdump"][2]["size"] == os.path.getsize(d / "merged.dmp")
    assert inputs["version"] == RD.LINEAGE_VERSION and inputs == RD._lineage_inputs()
    # a matching stamp works as before: nothing missing, or only the missing genome resolved
    assert RD.ensure_lineages(["100.1", "200.1"]) == 0
    assert RD.ensure_lineages(["100.1", "300.1"]) == 1
    assert db["resolver_calls"][-1] == [300]
    before, n_calls = _table_bytes(), len(db["resolver_calls"])
    (d / "merged.dmp").write_text("merged.dmp\n1\t|\t2\t|\n")        # another dump's merged.dmp
    for gids in (["100.1", "200.1", "300.1"], ["100.1", "400.1"]):   # nothing / one missing
        with pytest.raises(RD.LineageTableStale) as e:
            RD.ensure_lineages(gids)
        msg = str(e.value)
        assert "taxdump (size or mtime changed)" in msg
        assert f"`{RD.LINEAGE_REBUILD_COMMAND}`" in msg and "Nothing was written." in msg
    assert _table_bytes() == before and len(db["resolver_calls"]) == n_calls
    assert RD.lineage("400.1")["source"] == "missing"


def test_ensure_lineages_refuses_another_version_and_a_version_1_stamp_without_merged(
        db, monkeypatch):
    _toy_taxdump(db, monkeypatch)
    RD.build_lineages(["100.1", "200.1"])
    P = RD._paths()
    before, n_calls = _table_bytes(), len(db["resolver_calls"])
    v = RD.LINEAGE_VERSION
    monkeypatch.setattr(RD, "LINEAGE_VERSION", v + 1)
    with pytest.raises(RD.LineageTableStale, match=rf"version \(table {v}, now {v + 1}\)"):
        RD.ensure_lineages(["100.1", "200.1"])
    # the build ensure_lineages calls refuses on its own too (a stamp changed between the two)
    with pytest.raises(RD.LineageTableStale):
        RD.build_lineages(["300.1"], refuse_changed=True)
    assert _table_bytes() == before and len(db["resolver_calls"]) == n_calls
    monkeypatch.setattr(RD, "LINEAGE_VERSION", v)
    # the shape of the live table of 2026-12-27: version 1, taxdump nodes.dmp + names.dmp only
    rec = C.read_json(P["lineages_stamp"])
    rec["inputs"]["version"] = 1
    rec["inputs"]["taxdump"] = rec["inputs"]["taxdump"][:2]
    C.write_json(P["lineages_stamp"], rec)
    before = _table_bytes()
    with pytest.raises(RD.LineageTableStale) as e:
        RD.ensure_lineages(["100.1", "300.1"])
    msg = str(e.value)
    assert f"version (table 1, now {v})" in msg
    assert ("taxdump (table: nodes.dmp, names.dmp; now: nodes.dmp, names.dmp, merged.dmp)"
            in msg)
    assert _table_bytes() == before and len(db["resolver_calls"]) == n_calls


@pytest.mark.parametrize("how", ["missing", "cut_short", "no_inputs"])
def test_a_table_without_a_readable_stamp_is_refused(db, how):
    RD.build_lineages(["100.1", "200.1"])
    P = RD._paths()
    if how == "missing":
        os.remove(P["lineages_stamp"])
    elif how == "cut_short":
        _cut_file(P["lineages_stamp"], "at_a_line")
    else:
        C.write_json(P["lineages_stamp"], {"created": "2026-12-28 00:00:00 CST"})
    table, n_calls = open(P["lineages"], "rb").read(), len(db["resolver_calls"])
    for gids in (["100.1", "200.1"], ["100.1", "300.1"]):
        with pytest.raises(RD.LineageTableStale, match="no readable stamp"):
            RD.ensure_lineages(gids)
    assert open(P["lineages"], "rb").read() == table and len(db["resolver_calls"]) == n_calls


def test_ensure_lineages_builds_a_new_table_when_there_is_none(db):
    P = RD._paths()
    assert not os.path.exists(P["lineages"])
    assert RD.ensure_lineages(["100.1", "300.1"]) == 2
    assert C.read_json(P["lineages_stamp"])["inputs"] == RD._lineage_inputs()
    assert RD.lineage("300.1")["Family"] == "Fam2"


def test_the_rebuild_command_named_by_the_refusal_is_the_cli_and_clears_it(db, monkeypatch):
    """LINEAGE_REBUILD_COMMAND parses with the real CLI wiring (refdb registered through
    fragments.add_cli, as `python -m mag_pipeline` does) to build_lineages(rebuild=True), which
    re-resolves every REFDB genome and stamps the current inputs."""
    import argparse
    from mag_pipeline import fragments as FR
    ap = argparse.ArgumentParser()
    FR.add_cli(ap.add_subparsers(dest="cmd", required=True))
    argv = RD.LINEAGE_REBUILD_COMMAND.split()
    assert argv[:3] == ["python", "-m", "mag_pipeline"]
    a = ap.parse_args(argv[3:])
    assert (a.cmd, a.refdb_cmd, a.rebuild) == ("refdb", "lineages", True)
    _toy_taxdump(db, monkeypatch)
    RD.build_lineages(["100.1", "200.1"])
    monkeypatch.setattr(RD, "LINEAGE_VERSION", RD.LINEAGE_VERSION + 1)
    with pytest.raises(RD.LineageTableStale):
        RD.ensure_lineages(["100.1"])
    a.fn(a)                                          # what the owner runs
    assert db["resolver_calls"][-1] == [100, 200, 300, 400, 800]
    stamp = C.read_json(RD._paths()["lineages_stamp"])["inputs"]
    assert stamp == RD._lineage_inputs() and stamp["version"] == RD.LINEAGE_VERSION
    assert RD.ensure_lineages(["100.1", "200.1", "300.1", "400.1", "800.1"]) == 0


def test_a_snapshot_reaching_the_same_files_through_symlinks_shares_the_table(db, monkeypatch):
    """The stamp is compared by content (file names, sizes, mtimes), never by path: a code
    snapshot whose dumps and lookup files are symlinks to the live tree's uses the table made
    from the live tree, in ensure_lineages AND in build_lineages (one missing genome is resolved
    alone, no whole-table rebuild). A real change of a file behind the link is refused."""
    live = _toy_taxdump(db, monkeypatch)
    RD.build_lineages(["100.1", "200.1"])
    snap = db["tmp"] / "snapshot"
    snap.mkdir()
    for f in TAXDUMP_FILES:
        (snap / f).symlink_to(live / f)
    (snap / "truth.json").symlink_to(db["tmp"] / "truth.json")
    monkeypatch.setattr(RD, "TAXDUMP", tuple(str(snap / f) for f in TAXDUMP_FILES))
    monkeypatch.setattr(RD, "PANEL_TRUTH", str(snap / "truth.json"))
    P = RD._paths()
    stored = C.read_json(P["lineages_stamp"])["inputs"]
    assert stored != RD._lineage_inputs()                    # the paths differ ...
    assert RD._lineage_stamp_differences(stored, RD._lineage_inputs()) == []   # ... not content
    n_calls = len(db["resolver_calls"])
    assert RD.ensure_lineages(["100.1", "200.1"]) == 0
    assert RD.ensure_lineages(["100.1", "300.1"]) == 1
    assert db["resolver_calls"][n_calls:] == [[300]]          # not [100, 200, 300]
    assert RD.lineage("300.1")["Family"] == "Fam2"
    # the stamp now records where the files were read (the snapshot), and the live tree's own
    # paths still match it
    stamp = C.read_json(P["lineages_stamp"])["inputs"]
    assert [s["path"] for s in stamp["taxdump"]] == [str(snap / f) for f in TAXDUMP_FILES]
    monkeypatch.setattr(RD, "TAXDUMP", tuple(str(live / f) for f in TAXDUMP_FILES))
    assert RD.ensure_lineages(["100.1", "200.1", "300.1"]) == 0
    monkeypatch.setattr(RD, "TAXDUMP", tuple(str(snap / f) for f in TAXDUMP_FILES))
    before, n_calls = _table_bytes(), len(db["resolver_calls"])
    (live / "merged.dmp").write_text("merged.dmp of another dump\n1\t|\t2\t|\n")
    for gids in (["100.1", "200.1"], ["100.1", "400.1"]):
        with pytest.raises(RD.LineageTableStale, match=r"taxdump \(size or mtime changed\)"):
            RD.ensure_lineages(gids)
    assert _table_bytes() == before and len(db["resolver_calls"]) == n_calls


def test_a_stamp_differing_only_by_which_keys_it_holds_names_those_keys(db, monkeypatch):
    """A key present on one side only (even with the value None) is a reason, never an empty
    one: the refusal always says why."""
    RD.build_lineages(["100.1", "200.1"])
    P = RD._paths()
    rec = C.read_json(P["lineages_stamp"])
    rec["inputs"]["old_key"] = None
    C.write_json(P["lineages_stamp"], rec)
    with pytest.raises(RD.LineageTableStale) as e:
        RD.ensure_lineages(["100.1"])
    assert f"current ones of {C.PRFBA}: old_key (only in the table's stamp)" in str(e.value)
    assert ": ." not in str(e.value)
    del rec["inputs"]["old_key"]
    C.write_json(P["lineages_stamp"], rec)
    assert RD.ensure_lineages(["100.1"]) == 0
    real = RD._lineage_inputs
    monkeypatch.setattr(RD, "_lineage_inputs", lambda: {**real(), "new_key": None})
    with pytest.raises(RD.LineageTableStale, match=r"new_key \(not in the table's stamp\)"):
        RD.ensure_lineages(["100.1"])


@pytest.mark.parametrize("how", ["two_files", "merged_absent"])
def test_a_stamp_that_names_no_merged_dmp_is_never_current(db, monkeypatch, how):
    """A table stamped without merged.dmp (two dump files, or a merged.dmp that did not exist)
    is refused even when the current inputs name none either, and build_lineages treats it the
    same way (it rebuilds the whole table rather than adding rows to it)."""
    if how == "two_files":
        monkeypatch.setattr(RD, "TAXDUMP", RD.TAXDUMP[:2])
    else:
        monkeypatch.setattr(RD, "TAXDUMP", (*RD.TAXDUMP[:2], str(db["tmp"] / "no" / "merged.dmp")))
    RD.build_lineages(["100.1", "200.1"])                # the fake resolver builds it
    stamp = C.read_json(RD._paths()["lineages_stamp"])["inputs"]
    assert not RD._names_merged(stamp)
    before, n_calls = _table_bytes(), len(db["resolver_calls"])
    for gids in (["100.1", "200.1"], ["100.1", "300.1"]):
        with pytest.raises(RD.LineageTableStale, match="names no merged.dmp"):
            RD.ensure_lineages(gids)
    assert _table_bytes() == before and len(db["resolver_calls"]) == n_calls
    RD.build_lineages(["300.1"])                          # the CLI without --rebuild
    assert db["resolver_calls"][n_calls:] == [[100, 200, 300]]


def test_ensure_lineages_with_no_gids_returns_0_before_the_refusal(db, monkeypatch):
    RD.build_lineages(["100.1", "200.1"])
    monkeypatch.setattr(RD, "LINEAGE_VERSION", RD.LINEAGE_VERSION + 1)
    assert RD.ensure_lineages(set()) == 0 and RD.ensure_lineages([]) == 0
    with pytest.raises(RD.LineageTableStale):
        RD.ensure_lineages(["100.1"])


def test_subset_refuses_a_stale_table(db, monkeypatch):
    RD.build_lineages()
    monkeypatch.setattr(RD, "LINEAGE_VERSION", RD.LINEAGE_VERSION + 1)
    before, n_calls = _table_bytes(), len(db["resolver_calls"])
    with pytest.raises(RD.LineageTableStale, match="Nothing was written."):
        RD.subset(["100.1"], rank="Family", max_bp=10**9)
    assert _table_bytes() == before and len(db["resolver_calls"]) == n_calls


def _new_table_state(path):
    """Move a table's mtime on by 1 s: a new (path, mtime_ns, size), as a rewrite of the table
    by build_lineages (which writes the table and its stamp together) would give."""
    st = os.stat(path)
    os.utime(path, ns=(st.st_atime_ns, st.st_mtime_ns + 10**9))


def test_lineage_serves_a_stale_table_and_logs_it_once_per_process(db, capsys):
    """lineage() never refuses (cluster_merge and the analysis scripts read through it), but a
    table whose stamp is not current is said to be so once per process, on stderr."""
    RD.build_lineages(["100.1", "200.1"])
    capsys.readouterr()
    assert RD.lineage("100.1")["Family"] == "Fam1"
    assert "lineage: serving" not in capsys.readouterr().err        # current: no line
    P = RD._paths()
    rec = C.read_json(P["lineages_stamp"])
    rec["inputs"]["version"] = 1                                      # the live table's shape
    C.write_json(P["lineages_stamp"], rec)
    _new_table_state(P["lineages"])                     # table and stamp change together
    a = RD.lineage("100.1")
    b = RD.lineage("200.1")
    err = capsys.readouterr().err
    assert err.count("lineage: serving") == 1
    assert f"version (table 1, now {RD.LINEAGE_VERSION})" in err
    assert f"`{RD.LINEAGE_REBUILD_COMMAND}`" in err
    assert (a["Family"], b["Genus"]) == ("Fam1", "Gen2")             # served as stored
    os.remove(P["lineages_stamp"])                                    # another stale state
    RD.lineage("100.1")
    assert "lineage: serving" not in capsys.readouterr().err        # once per process


def test_lineage_checks_the_stamp_once_per_table_state_not_per_call(db, monkeypatch, capsys):
    """lineage() runs once per hit: while the table's (path, mtime_ns, size) is unchanged, its
    stamp check costs a set lookup and no stat of lineages.stamp.json. A stamp changed alone is
    not read again; a new table state (build_lineages writes table and stamp together) is."""
    RD.build_lineages(["100.1", "200.1"])
    P = RD._paths()
    stamp_stats, real_stat = [], os.stat

    def counting_stat(path, *args, **kwargs):
        if path == P["lineages_stamp"]:
            stamp_stats.append(path)
        return real_stat(path, *args, **kwargs)
    monkeypatch.setattr(os, "stat", counting_stat)
    capsys.readouterr()
    assert RD.lineage("100.1")["Family"] == "Fam1"            # the first call checks the stamp
    n = len(stamp_stats)
    assert n >= 1
    for _ in range(100):
        RD.lineage("100.1")
        RD.lineage("200.1")
    assert len(stamp_stats) == n                                # no stat while unchanged
    rec = C.read_json(P["lineages_stamp"])
    rec["inputs"]["version"] = 1
    C.write_json(P["lineages_stamp"], rec)
    n = len(stamp_stats)
    assert RD.lineage("100.1")["Family"] == "Fam1"
    assert len(stamp_stats) == n and "lineage: serving" not in capsys.readouterr().err
    _new_table_state(P["lineages"])
    assert RD.lineage("100.1")["Family"] == "Fam1"
    assert len(stamp_stats) > n
    assert capsys.readouterr().err.count("lineage: serving") == 1
    n = len(stamp_stats)
    RD.lineage("200.1")
    assert len(stamp_stats) == n                                # logged: no further checks


def _failing_common(tmp_path, how):
    """A GENECAP_SCRIPTS directory whose _common.py cannot be loaded: absent ('no_file'), or its
    import fails as on a host where its ensure_dirs() cannot create the live tree's
    region_validation/data ('import_fails')."""
    d = tmp_path / f"scripts_{how}"
    d.mkdir()
    if how == "import_fails":
        (d / "_common.py").write_text(
            "raise PermissionError(13, 'Permission denied', "
            "'/home/freiburger/Documents/prFBA/region_validation/data')\n")
    return str(d)


def test_lineage_logs_a_stamp_it_could_not_check_as_such(db, guarded_resolver_load, monkeypatch,
                                                          capsys):
    """When lineage()'s stamp check itself fails (here the resolver's _common cannot be
    imported), the log says it could not check the stamp and that the rows are served as they
    are; it never calls a current table stale or says ensure_lineages refuses it."""
    RD.build_lineages(["100.1", "200.1"])
    assert RD.ensure_lineages(["100.1", "200.1"]) == 0          # a current table
    monkeypatch.setattr(RD, "TAXDUMP", None)
    monkeypatch.setattr(RD, "GENECAP_SCRIPTS", _failing_common(db["tmp"], "import_fails"))
    capsys.readouterr()
    a = RD.lineage("100.1")
    b = RD.lineage("200.1")
    err = capsys.readouterr().err
    path = RD._paths()["lineages"]
    assert err.count("lineage: could not check the stamp of") == 1
    assert (f"lineage: could not check the stamp of {path} (LineageResolverUnavailable: "
            in err)
    assert "PermissionError" in err and "its rows are served as they are" in err
    assert "lineage: serving" not in err and "ensure_lineages refuses" not in err
    assert (a["Family"], b["Genus"]) == ("Fam1", "Gen2")
    assert RD._RESOLVER_MODULE not in sys.modules               # nothing half-loaded is kept


@pytest.mark.parametrize("how", ["import_fails", "no_file"])
def test_a_resolver_common_that_cannot_be_loaded_is_one_refdb_error(db, guarded_resolver_load,
                                                                     monkeypatch, how):
    """ensure_lineages (even with nothing missing) and build_lineages stop with
    LineageResolverUnavailable, a LineageResolverNotMergedAware, that names the cause and ends
    'Nothing was written.': never a bare OSError from _common's import."""
    RD.build_lineages(["100.1", "200.1"])
    before, n_calls = _table_bytes(), len(db["resolver_calls"])
    monkeypatch.setattr(RD, "TAXDUMP", None)
    monkeypatch.setattr(RD, "GENECAP_SCRIPTS", _failing_common(db["tmp"], how))
    cause = "PermissionError" if how == "import_fails" else "no NCBI lineage resolver"
    for call in (lambda: RD.ensure_lineages(["100.1", "200.1"]),
                 lambda: RD.ensure_lineages(["100.1", "300.1"]),
                 lambda: RD.build_lineages(["300.1"])):
        with pytest.raises(RD.LineageResolverUnavailable, match="Nothing was written.$") as e:
            call()
        assert isinstance(e.value, RD.LineageResolverNotMergedAware)
        assert cause in str(e.value) and RD.GENECAP_SCRIPTS in str(e.value)
        assert RD._RESOLVER_MODULE not in sys.modules
    assert _table_bytes() == before and len(db["resolver_calls"]) == n_calls


def test_a_resolver_reporting_other_taxdump_files_is_refused_and_agreeing_ones_are_stamped(
        db, monkeypatch):
    """A resolver whose result reports the taxdump files it opened (ResolvedLineages.taxdump,
    as the real resolvers' do) is checked against the files the stamp would name, by content:
    other files are refused before anything is written; the same files reached by another path
    are stamped as the resolver reports them."""
    live = _toy_taxdump(db, monkeypatch)
    other = db["tmp"] / "other_dump"
    links = db["tmp"] / "linked_dump"
    other.mkdir()
    links.mkdir()
    for f in TAXDUMP_FILES:
        (other / f).write_text(f"{f} of another dump\n")
        (links / f).symlink_to(live / f)
    reported = {}

    def reporting(taxa):
        out = RD.ResolvedLineages({int(t): dict(NCBI[int(t)]) for t in taxa if int(t) in NCBI})
        out.taxdump = [RD._file_sig(str(reported["dir"] / f)) for f in TAXDUMP_FILES]
        out.common = "fake resolver"
        return out
    P = RD._paths()
    reported["dir"] = other
    with pytest.raises(RD.LineageResolverNotMergedAware, match="Nothing was written.$") as e:
        RD.build_lineages(["100.1", "200.1"], resolver=reporting)
    assert f"opened {other / 'nodes.dmp'}" in str(e.value) and str(live / "merged.dmp") in str(
        e.value)
    assert not os.path.exists(P["lineages"]) and not os.path.exists(P["lineages_stamp"])
    reported["dir"] = links
    RD.build_lineages(["100.1", "200.1"], resolver=reporting)
    stamp = C.read_json(P["lineages_stamp"])["inputs"]
    assert [s["path"] for s in stamp["taxdump"]] == [str(links / f) for f in TAXDUMP_FILES]
    assert RD.ensure_lineages(["100.1", "200.1"]) == 0          # same content: current


# ---------------- the real resolver chain on the tests' mini taxdump (never the 2.7 GB dump)
MINI_TAXDUMP = os.path.join(_REPO, "tests", "fixtures", "taxdump_mini")
MINI_FILES = tuple(os.path.join(MINI_TAXDUMP, f) for f in TAXDUMP_FILES)


@pytest.fixture
def mini_resolver(guarded_resolver_load, monkeypatch):
    """The resolver's own _common (this tree's region_validation/scripts/_common.py, loaded by
    _resolver_common) loaded afresh with PRGR_TAXDUMP_DIR = tests/fixtures/taxdump_mini, so it
    opens the mini dump; a fresh module holds no TaxDb or lineage yet, and it is dropped after
    the test, so the mini TaxDb does not leak."""
    pytest.importorskip("taxopy")
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI_TAXDUMP)
    com = RD._resolver_common()
    assert os.path.realpath(com.__file__) == os.path.realpath(
        os.path.join(_REPO, "region_validation", "scripts", "_common.py"))
    assert RD._resolver_taxdump() == MINI_FILES and com._TAXDB is None
    assert guarded_resolver_load == []
    return com


def test_the_real_resolver_gives_a_retired_id_its_current_ids_lineage(mini_resolver):
    got = RD._ncbi_lineages_inproc([900001, 562, 900003, 900099, 1280])
    assert isinstance(got, RD.ResolvedLineages) and got.common == mini_resolver.__file__
    assert got.taxdump == [RD._file_sig(p) for p in MINI_FILES]   # the files it opened
    assert (got[562]["Species"], got[562]["Genus"]) == ("Escherichia coli", "Escherichia")
    assert got[900001] == got[562]                             # retired species id -> 562
    assert (got[900003]["Genus"], got[900003]["Species"]) == ("Escherichia", None)
    assert all(v is None for v in got[900099].values())        # deleted: neither file
    assert all(v is None for v in got[1280].values())          # not in the mini dump


def test_a_table_built_by_the_real_resolver_stamps_the_files_it_opens(db, mini_resolver,
                                                                       monkeypatch):
    monkeypatch.setattr(RD, "TAXDUMP", None)                   # production: read from _common
    RD.build_lineages(["900001.5", "562.7"], resolver=RD._ncbi_lineages_inproc)
    stamp = C.read_json(RD._paths()["lineages_stamp"])["inputs"]
    assert stamp["taxdump"] == [RD._file_sig(p) for p in MINI_FILES]
    assert stamp["version"] == RD.LINEAGE_VERSION and RD._names_merged(stamp)
    r = RD.lineage("900001.5")
    assert (r["source"], r["Species"], r["taxon_id"]) == ("taxopy", "Escherichia coli", 900001)
    assert RD.ensure_lineages(["900001.5", "562.7"]) == 0


@pytest.mark.parametrize("how", ["no_merged_attr", "no_current_taxid", "merged_absent",
                                 "stamp_names_other_files"])
def test_the_real_resolver_refuses_to_build_unless_it_reads_merged_dmp(db, mini_resolver,
                                                                         monkeypatch, how):
    """No version-2 table from a _common that does not read merged.dmp (from before the fix, or
    its merged.dmp absent), nor one whose stamp would name other dump files than it opens:
    refused before any id is resolved; nothing is written. The child's own entry point,
    _ncbi_lineages_inproc, refuses too."""
    com = mini_resolver
    monkeypatch.setattr(RD, "TAXDUMP", None)
    if how == "no_merged_attr":
        monkeypatch.delattr(com, "TAXDUMP_MERGED")
    elif how == "no_current_taxid":
        monkeypatch.delattr(com, "current_taxid")
    elif how == "merged_absent":
        monkeypatch.setattr(com, "TAXDUMP_MERGED", str(db["tmp"] / "no" / "merged.dmp"))
    else:
        monkeypatch.setattr(RD, "TAXDUMP", tuple(str(db["tmp"] / f) for f in TAXDUMP_FILES))
    P = RD._paths()
    with pytest.raises(RD.LineageResolverNotMergedAware, match="Nothing was written.$"):
        RD.build_lineages(["900001.5", "562.7"], resolver=RD._ncbi_lineages_inproc)
    assert not os.path.exists(P["lineages"]) and not os.path.exists(P["lineages_stamp"])
    assert getattr(com, "_TAXDB") is None                      # nothing was resolved
    if how != "stamp_names_other_files":
        with pytest.raises(RD.LineageResolverNotMergedAware):
            RD._ncbi_lineages_inproc([900001])


# ------------- the default resolver: its child interpreter, on the mini dump (never the 2.7 GB)
def _child_ready(com, refused):
    """The parent's guarded load of _common created nothing and found _common's output
    directories, so the child's own import of _common (its ensure_dirs(), which a test cannot
    guard in another process) creates nothing either."""
    assert refused == []
    assert all(os.path.isdir(d) for d in (com.DATA, com.FIGS, com.PATHS.hits_dir))


def test_the_default_resolver_child_resolves_on_the_mini_dump_and_stamps_it(
        db, guarded_resolver_load, monkeypatch):
    """The production path: NCBI_RESOLVER is _ncbi_lineages_subprocess and TAXDUMP None. Its
    child (C.PYTHON -c, run from C.PRFBA: this tree) loads this tree's _common, which reads the
    inherited PRGR_TAXDUMP_DIR: the retired 900001 resolves like 562, the deleted 900099 to
    nothing, and the stamp names the three mini files the child opened."""
    pytest.importorskip("taxopy")
    assert os.path.realpath(C.PRFBA) == os.path.realpath(_REPO)
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI_TAXDUMP)
    monkeypatch.setattr(RD, "TAXDUMP", None)
    monkeypatch.setattr(RD, "NCBI_RESOLVER", RD._ncbi_lineages_subprocess)
    com = RD._resolver_common()                    # the parent's _common: the stamp's files
    _child_ready(com, guarded_resolver_load)
    assert RD._taxdump_files() == MINI_FILES
    got = RD._ncbi_lineages_subprocess([900001, 562, 900099])
    assert os.path.realpath(got.common) == os.path.realpath(
        os.path.join(_REPO, "region_validation", "scripts", "_common.py"))
    assert got.taxdump == [RD._file_sig(p) for p in MINI_FILES]
    assert got[900001] == got[562] and got[562]["Species"] == "Escherichia coli"
    assert all(v is None for v in got[900099].values())
    P = RD._paths()
    assert P["lineages"].startswith(str(db["tmp"]) + os.sep)
    RD.build_lineages(["900001.5", "562.7", "900099.1"])          # the default resolver
    assert com._TAXDB is None                                      # resolved in the child
    stamp = C.read_json(P["lineages_stamp"])["inputs"]
    assert stamp["taxdump"] == [RD._file_sig(p) for p in MINI_FILES]
    assert stamp["version"] == RD.LINEAGE_VERSION and RD._names_merged(stamp)
    a, b, z = (RD.lineage(g) for g in ("900001.5", "562.7", "900099.1"))
    assert (a["source"], a["Species"], a["taxon_id"]) == ("taxopy", "Escherichia coli", 900001)
    assert {r: a[r] for r in RD.NCBI_RANKS} == {r: b[r] for r in RD.NCBI_RANKS}
    assert z["source"] == "unresolved" and all(z[r] is None for r in RD.NCBI_RANKS)
    assert z["organism"] == "900099.1"
    assert RD.ensure_lineages(["900001.5", "562.7", "900099.1"]) == 0


@pytest.mark.parametrize("parent", ["copied", "linked"])
def test_the_child_opening_another_dump_than_the_stamp_names_is_refused(
        db, guarded_resolver_load, monkeypatch, parent):
    """The child loads its own _common, which reads PRGR_TAXDUMP_DIR at its own import; here the
    variable changes between the parent's load (whose files the stamp would name) and the child.
    'copied': the parent's dump is a copy of the mini dump with other mtimes, so the child
    opened other files by content: refused, nothing written. 'linked': the parent's dump is
    symlinks to the mini files, the same content: built, and the stamp names the files the
    child opened."""
    pytest.importorskip("taxopy")
    d = db["tmp"] / f"parent_dump_{parent}"
    d.mkdir()
    for f, src in zip(TAXDUMP_FILES, MINI_FILES):
        if parent == "linked":
            (d / f).symlink_to(src)
        else:
            shutil.copyfile(src, d / f)
            st = os.stat(src)
            os.utime(d / f, ns=(st.st_atime_ns, st.st_mtime_ns + 10**9))
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(d))
    monkeypatch.setattr(RD, "TAXDUMP", None)
    monkeypatch.setattr(RD, "NCBI_RESOLVER", RD._ncbi_lineages_subprocess)
    com = RD._resolver_common()
    _child_ready(com, guarded_resolver_load)
    assert RD._taxdump_files() == tuple(str(d / f) for f in TAXDUMP_FILES)
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI_TAXDUMP)          # what the child reads
    P = RD._paths()
    if parent == "copied":
        with pytest.raises(RD.LineageResolverNotMergedAware, match="Nothing was written.$") as e:
            RD.build_lineages(["900001.5", "562.7"])
        msg = str(e.value)
        assert f"opened {MINI_FILES[0]} (" in msg and str(d / "merged.dmp") in msg
        assert not os.path.exists(P["lineages"]) and not os.path.exists(P["lineages_stamp"])
        return
    RD.build_lineages(["900001.5", "562.7"])
    stamp = C.read_json(P["lineages_stamp"])["inputs"]
    assert [s["path"] for s in stamp["taxdump"]] == list(MINI_FILES)    # the child's files
    assert RD.ensure_lineages(["900001.5", "562.7"]) == 0       # the parent's links: same files
    assert RD.lineage("900001.5")["Species"] == "Escherichia coli"


def test_a_refusal_raised_in_the_child_reaches_the_parent_as_the_same_class(
        db, guarded_resolver_load, monkeypatch):
    """The child's own refusal (here: PRGR_TAXDUMP_DIR changes between the parent's load and the
    child, to a dump without merged.dmp) is written back by name and raised in the parent as the
    refdb class, not as the RuntimeError kept for a child that crashed; nothing is written."""
    pytest.importorskip("taxopy")
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI_TAXDUMP)
    monkeypatch.setattr(RD, "TAXDUMP", None)
    monkeypatch.setattr(RD, "NCBI_RESOLVER", RD._ncbi_lineages_subprocess)
    com = RD._resolver_common()
    _child_ready(com, guarded_resolver_load)
    nomerged = db["tmp"] / "no_merged_dump"
    nomerged.mkdir()
    for f in ("nodes.dmp", "names.dmp"):
        shutil.copyfile(os.path.join(MINI_TAXDUMP, f), nomerged / f)
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(nomerged))           # what the child reads
    with pytest.raises(RD.LineageResolverNotMergedAware) as e:
        RD._ncbi_lineages_subprocess([562])
    assert type(e.value) in (RD.LineageResolverNotMergedAware, RD.LineageResolverUnavailable)
    assert "taxopy child failed" not in str(e.value)
    P = RD._paths()
    with pytest.raises(RD.LineageResolverNotMergedAware):
        RD.build_lineages(["562.7"])
    assert not os.path.exists(P["lineages"]) and not os.path.exists(P["lineages_stamp"])


def test_a_real_resolver_that_reports_no_taxdump_files_is_refused(db, monkeypatch):
    """A resolver counted as real (_REAL_RESOLVERS) whose result does not say which taxdump files
    it opened (a plain dict) is refused before anything is written: the stamp could not name the
    dump its rows come from."""
    _toy_taxdump(db, monkeypatch)

    def silent(taxa):
        return {int(t): dict(NCBI[int(t)]) for t in taxa if int(t) in NCBI}
    monkeypatch.setattr(RD, "_REAL_RESOLVERS", RD._REAL_RESOLVERS + (silent,))
    monkeypatch.setattr(RD, "_require_merged_resolver", lambda **k: None)
    P = RD._paths()
    with pytest.raises(RD.LineageResolverNotMergedAware,
                       match="reported no taxdump files.*Nothing was written.$"):
        RD.build_lineages(["100.1", "200.1"], resolver=silent)
    assert not os.path.exists(P["lineages"]) and not os.path.exists(P["lineages_stamp"])
