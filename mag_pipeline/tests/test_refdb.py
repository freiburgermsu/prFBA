"""refdb (REFDB manifest, lineage table, map wrapper, poplar launcher) on toy data. Every test
points refdb's configuration (sources, exclusions, cache dir, lookup tables) at tmp_path and
replaces the NCBI resolver, the GTDB acc map and the GTDB taxonomy with fakes: no real REFDB
file, no taxopy, no network. The map test runs the real minimap2 (common.MINIMAP2) on ~0.3 Mbp
of toy genomes with 2 threads.

Run from prFBA/:
    ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_refdb.py
"""
import json
import os
import random
import subprocess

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
    monkeypatch.setattr(RD, "TAXDUMP", (str(tmp_path / "nodes.dmp"),))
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
