"""Clearinghouse referencing for what step 8 leaves without a hit (Andrew, 2026-12-05: "ensure that the
clearinghouse is being referenced for the reads/contigs that don't hit anything else").

Step 8 maps every contig and read pair that step 6 did not credit against REFDB (the MAGs' references and
their kin). Those with no usable alignment (`no_hit` in clusters/fragment_clusters.parquet) hit nothing
else in the pipeline. This stage searches them against the clearinghouse's representatives (about 5.8 M
genomes, through their species representatives) and records the calls. It changes nothing upstream: REFDB,
the clusters and the step-9 genomes stay as they are (adding references there is a different decision,
which would need the step-6 and cluster validations rerun).

  python -m mag_pipeline clearinghouse export    --run-dir R      # step 8's no-hit contigs and pairs
  python -m mag_pipeline clearinghouse contigs   --run-dir R --db gtdb_r232=<skani db> --db novel_reps=<skani db>
  python -m mag_pipeline clearinghouse reads     --run-dir R --sylph-db <gtdb-r232-c200-dbv2.syl2db>
  python -m mag_pipeline clearinghouse summarize --run-dir R
  python -m mag_pipeline clearinghouse local     --run-dir R      # export + reads + summarize (FM; pipeline stage)

Representatives (analysis/clearinghouse_capture/README.md): GTDB r232 species representatives (199,923,
skani and sylph databases) and the clearinghouse's novel_all_representatives (78,132 genomes outside GTDB's
species; skani database only, so reads are profiled against GTDB r232 alone).

Contigs: skani search --qi --short-header --min-af 0, as step 7 searched GTDB r226, and step 7's call rule:
the query must be covered (AF_query >= 50); the tier is that of the best ANI among those hits (species
>= 95, genus >= 85, family >= 80); hits that never cover the query are `low_coverage`. The skani databases
are on poplar only (gtdb_r232 80 GB, novel_reps 26 GB): `contigs` runs where they are; export writes the
query FASTA and a ready script (contigs/run_skani.sh) for that host, and the hit tables are copied back.

Reads: step 8 classified only its random subsample of the pool (2 M pairs on the pilot), so the no-hit
pairs exported are that subsample's, and their share is the subsample's. sylph 1.0.0 sketch (paired) and
profile -u against GTDB r232 c200: the share of no-hit pairs from a detected species is the sum of
Sequence_abundance (sylph counts a species only at ANI >= 95 and above its detection limit).

Writes only under <run>/clearinghouse/, which is placed beside a symlinked clusters/ (runs.place_beside_clusters).
--clusters-subdir names the fragment table's directory (the driver passes greedy since the greedy stage, 2026-12-11).
"""
import collections
import gzip
import hashlib
import os
import shutil

import numpy as np

from . import common as C

STAGE = "clearinghouse"
TIERS = (("species", 95.0), ("genus", 85.0), ("family", 80.0))
AF_MIN = 50.0
LENGTH_STRATA = ((1000, 2000), (2000, 3000), (3000, 5000), (5000, 10000), (10000, 20000), (20000, None))
SKANI = os.environ.get("MAGP_SKANI", "skani")
SYLPH = os.environ.get("MAGP_SYLPH", os.path.expanduser("~/opt/sylph-1.0.0/bin/sylph"))
SYLPH_DB = os.environ.get("MAGP_CH_SYLPH_DB", "/mnt/warm/clearinghouse_db/gtdb-r232-c200-dbv2.syl2db")
POPLAR_DBS = {"gtdb_r232": "/scratch1/afreiburger/kbdl_refs/gtdb_r232_skani",
              "novel_reps": "/scratch1/chenry/kbdl/skani_dbs/ad1c32979e1b4cc897c5f32631e2cc9e"}
POPLAR_SKANI = "/scratch1/afreiburger/clearinghouse_capture/bin/skani"


def _out(run_dir, *p):
    return os.path.join(os.path.abspath(run_dir), "clearinghouse", *p)


# ------------------------------------------------------------------------------------- call rule
def best_hits(rows):
    """rows: (query, ani, af_query) -> {query: [best ANI with AF_query >= AF_MIN (0 if none), best ANI any]}."""
    best = {}
    for q, ani, afq in rows:
        b = best.setdefault(q, [0.0, 0.0])
        if afq >= AF_MIN and ani > b[0]:
            b[0] = ani
        if ani > b[1]:
            b[1] = ani
    return best


def call(b):
    if b is None:
        return "no_hit"
    if b[0] == 0.0:
        return "low_coverage"
    for tier, t in TIERS:
        if b[0] >= t:
            return tier
    return "low_identity"


def merge(*tables):
    out = {}
    for t in tables:
        for q, b in t.items():
            o = out.setdefault(q, [0.0, 0.0])
            o[0], o[1] = max(o[0], b[0]), max(o[1], b[1])
    return out


def read_skani(path):
    """(query, ANI, AF_query) rows of a skani search table (--qi --short-header; header line first)."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ia, iq, iname = head.index("ANI"), head.index("Align_fraction_query"), head.index("Query_name")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            yield p[iname].split()[0], float(p[ia]), float(p[iq])


def stratum(n):
    for lo, hi in LENGTH_STRATA:
        if n >= lo and (hi is None or n < hi):
            return f"{lo // 1000}-{hi // 1000} kb" if hi else f">= {lo // 1000} kb"
    return "< 1 kb"


# ------------------------------------------------------------------------------------------ export
def _no_hit(run_dir, clusters_subdir="clusters"):
    import pyarrow.parquet as pq
    t = pq.read_table(os.path.join(run_dir, clusters_subdir, "fragment_clusters.parquet"),
                      columns=["fragment", "kind", "length", "status"]).to_pydict()
    con, rd = {}, set()
    for fr, k, ln, st in zip(t["fragment"], t["kind"], t["length"], t["status"]):
        if st != "no_hit":
            continue
        if k == "contig":
            con[fr] = int(ln)
        else:
            rd.add(int(fr.rsplit("|", 1)[1]))
    return con, rd


def export(run_dir, clusters_subdir="clusters"):
    """Step 8's no-hit contigs and read pairs. The fragment table is <run>/<clusters_subdir>/fragment_clusters.parquet
    (the greedy stage's greedy/, or step 8's clusters/); pool.npz and the query FASTAs are always step 8's, in
    <run>/clusters/work. The no-hit set is step 8's no_hit status, the same in either table."""
    run_dir = os.path.abspath(run_dir)
    if os.path.isabs(clusters_subdir) or ".." in clusters_subdir.split(os.sep):
        raise ValueError(f"--clusters-subdir must be a directory inside the run: {clusters_subdir!r}")
    work = os.path.join(run_dir, "clusters", "work")
    con, rd = _no_hit(run_dir, clusters_subdir)
    z = np.load(os.path.join(work, "pool.npz"))
    names = z["contig_names"]
    ords = z["read_ordinal"] if "read_ordinal" in z.files else np.zeros(0, dtype=np.int64)
    reads_fa = os.path.join(work, "queries_reads.fa.gz")
    from .runs import place_beside_clusters          # after the inputs are read, before anything is written
    place_beside_clusters(run_dir, "clearinghouse")
    # contigs: queries_contigs.fa holds c<j> for pool.npz contig_names[j]
    od = _out(run_dir, "contigs")
    os.makedirs(od, exist_ok=True)
    recs = []
    for n, _, s in C.read_fasta(os.path.join(work, "queries_contigs.fa")):
        fr = str(names[int(n[1:])])
        if fr in con:
            if len(s) != con[fr]:
                raise ValueError(f"{fr}: {len(s)} bp in queries_contigs.fa, {con[fr]} in the fragment table")
            recs.append((fr, s))
    if len(recs) != len(con):
        raise ValueError(f"{len(con) - len(recs)} no-hit contigs missing from queries_contigs.fa")
    old_ex = C.read_json(_out(run_dir, "export.json")) if os.path.isfile(_out(run_dir, "export.json")) else {}
    c_sha = hashlib.sha256("".join(f">{n}\n{q}\n" for n, q in sorted(recs)).encode()).hexdigest()
    C.write_fasta(os.path.join(od, "queries.fa"), sorted(recs))
    # reads: queries_reads.fa.gz holds r<j>/1, r<j>/2 for pool.npz read_ordinal[j]
    rdir = _out(run_dir, "reads")
    os.makedirs(rdir, exist_ok=True)
    sample = C.read_json(os.path.join(run_dir, "run.json"))["sample"]
    n_pairs = 0
    rh = hashlib.sha256()
    with C.atomic_open(os.path.join(rdir, "nohit_1.fa.gz")) as f1, \
            C.atomic_open(os.path.join(rdir, "nohit_2.fa.gz")) as f2:
        for n, _, s in (C.read_fasta(reads_fa) if os.path.exists(reads_fa) else ()):
            j, mate = n[1:].split("/")
            o = int(ords[int(j)])
            if o in rd:
                rec = f">{sample}__reads|{o}/{mate}\n{s}\n"
                (f1 if mate == "1" else f2).write(rec)
                rh.update(rec.encode())
                n_pairs += mate == "1"
    if n_pairs != len(rd):
        raise ValueError(f"exported {n_pairs:,} no-hit pairs, the fragment table has {len(rd):,}")
    script = os.path.join(od, "run_skani.sh")
    with C.atomic_open(script) as fh:
        fh.write(skani_script(sample))
    os.chmod(script, 0o755)
    # results made from other queries must not be summarized with these
    if old_ex.get("contigs_sha256") != c_sha:
        for f in os.listdir(od):
            if f.startswith("hits_") or f.startswith("skani_"):
                os.remove(os.path.join(od, f))
        if os.path.isfile(_out(run_dir, "contig_calls.tsv")):
            os.remove(_out(run_dir, "contig_calls.tsv"))
    if old_ex.get("reads_sha256") != rh.hexdigest():
        for f in ("profile_gtdb_r232.tsv", "profile_gtdb_r232.json"):
            if os.path.isfile(os.path.join(rdir, f)):
                os.remove(os.path.join(rdir, f))
    table = f"{clusters_subdir}/fragment_clusters.parquet"
    info = dict(stage="clearinghouse export", created=C.now_ct(), sample=sample, clusters_subdir=clusters_subdir,
                contigs_sha256=c_sha, reads_sha256=rh.hexdigest(),
                contigs=dict(n=len(recs), bp=sum(len(s) for _, s in recs),
                             by_length=dict(collections.Counter(stratum(len(s)) for _, s in recs))),
                read_pairs=dict(n=n_pairs, of_subsample=int(len(ords)),
                                note="step 8's random subsample of the pool; no-hit status exists only for it"),
                inputs={p: C.file_stamp(os.path.join(run_dir, p)) for p in (table, "clusters/work/pool.npz")})
    C.write_json(_out(run_dir, "export.json"), info)
    C.log(f"exported {len(recs):,} no-hit contigs and {n_pairs:,} no-hit pairs -> {_out(run_dir)}", STAGE)
    return info


def skani_script(sample, dbs=None, skani=POPLAR_SKANI, threads=8):
    """A self-contained script for the host with the skani databases: run it from a directory holding
    queries.fa; it writes hits_<db>.tsv.gz and a log, nice 10, read-only on the databases."""
    dbs = dbs or POPLAR_DBS
    L = ["#!/bin/bash",
         f"# mag_pipeline clearinghouse, contigs of {sample}: step 8's no-hit contigs against the clearinghouse's",
         "# representatives, searched as step 7 searched GTDB r226 (skani search --qi --short-header --min-af 0).",
         "# Run from the directory holding queries.fa; copy hits_*.tsv.gz back to <run>/clearinghouse/contigs/.",
         "set -u", f"SK={skani}", "log() { echo \"[$(date '+%F %T %Z')] $*\" >> run.log; }"]
    for k, p in dbs.items():
        L += [f"log 'start {k}'",
              f"/usr/bin/time -v nice -n 10 $SK search -d {p} --qi --short-header -q queries.fa -o hits_{k}.tsv.part "
              f"-t {threads} --min-af 0 > skani_{k}.log 2>&1",
              f"rc=$?; [ $rc -eq 0 ] && gzip -c hits_{k}.tsv.part > hits_{k}.tsv.gz && rm hits_{k}.tsv.part",
              f"log \"done {k} rc=$rc\""]
    L += ["log 'all done'", ""]
    return "\n".join(L)


# ------------------------------------------------------------------------------------- run (local)
def contigs(run_dir, dbs, threads=8):
    od = _out(run_dir, "contigs")
    for k, p in dbs.items():
        part = os.path.join(od, f"hits_{k}.tsv.part")
        C.run([SKANI, "search", "-d", p, "--qi", "--short-header", "-q", os.path.join(od, "queries.fa"),
               "-o", part, "-t", threads, "--min-af", 0], log_path=os.path.join(od, f"skani_{k}.log"), stage=STAGE)
        with open(part, "rb") as src, gzip.open(os.path.join(od, f"hits_{k}.tsv.gz"), "wb") as dst:
            shutil.copyfileobj(src, dst)
        os.remove(part)


def reads(run_dir, sylph_db, threads=8):
    rdir = _out(run_dir, "reads")
    if not C.read_json(_out(run_dir, "export.json"))["read_pairs"]["n"]:
        C.log("no no-hit read pairs (cluster ran contigs only, or every pair hit): nothing to profile", STAGE)
        return None
    sk = os.path.join(rdir, "sketch")
    if os.path.isdir(sk):
        shutil.rmtree(sk)
    C.run([SYLPH, "sketch", "-1", os.path.join(rdir, "nohit_1.fa.gz"), "-2", os.path.join(rdir, "nohit_2.fa.gz"),
           "-d", sk, "-t", threads], log_path=os.path.join(rdir, "sylph_sketch.log"), stage=STAGE)
    sp = [os.path.join(sk, f) for f in sorted(os.listdir(sk)) if f.endswith(".sylsp")]
    if len(sp) != 1:
        raise RuntimeError(f"expected one sample sketch in {sk}, found {sp}")
    out = os.path.join(rdir, "profile_gtdb_r232.tsv")
    with C.atomic_open(out) as fh:
        import subprocess
        C.log(f"run: {SYLPH} profile {sylph_db} {sp[0]} -u -t {threads}", STAGE)
        r = subprocess.run([SYLPH, "profile", sylph_db, sp[0], "-u", "-t", str(threads)], stdout=fh,
                           stderr=open(os.path.join(rdir, "sylph_profile.log"), "a"))
        if r.returncode:
            raise RuntimeError(f"sylph profile failed ({r.returncode}); see sylph_profile.log")
    C.write_json(os.path.join(rdir, "profile_gtdb_r232.json"),
                 dict(db=C.file_stamp(sylph_db) if os.path.getsize(sylph_db) < 1 << 30 else
                      dict(path=sylph_db, size=os.path.getsize(sylph_db)),
                      sylph=C.tool_version(SYLPH, "--version"), created=C.now_ct()))


# ----------------------------------------------------------------------------------------- summary
def summarize_contigs(queries, tables):
    """queries {name: length}; tables {set name: best_hits}. Per set: calls, bp, by length stratum."""
    out = {}
    for k, t in tables.items():
        calls = {q: call(t.get(q)) for q in queries}
        c = collections.Counter(calls.values())
        bp = collections.Counter()
        strata = collections.defaultdict(collections.Counter)
        for q, o in calls.items():
            bp[o] += queries[q]
            strata[stratum(queries[q])][o] += 1
        out[k] = dict(calls=dict(c), bp=dict(bp), by_length={s: dict(v) for s, v in strata.items()})
    return out


def summarize_reads(profile_tsv, n_pairs):
    rows = C.read_tsv(profile_tsv)
    share = sum(float(r["Sequence_abundance"]) for r in rows)
    top = sorted(rows, key=lambda r: -float(r["Sequence_abundance"]))[:10]
    return dict(n_pairs=n_pairs, species_detected=len(rows), share_pct=round(share, 3),
                median_ani=float(np.median([float(r["Adjusted_ANI"]) for r in rows])) if rows else None,
                top=[dict(genome=os.path.basename(r["Genome_file"]).split("_genomic")[0],
                          name=r["Contig_name"].split(" ", 1)[1][:90] if " " in r["Contig_name"] else r["Contig_name"],
                          seq_abundance=float(r["Sequence_abundance"]), ani=float(r["Adjusted_ANI"]))
                     for r in top])


def summarize(run_dir):
    ex = C.read_json(_out(run_dir, "export.json"))
    od = _out(run_dir, "contigs")
    queries = {n: len(s) for n, _, s in C.read_fasta(os.path.join(od, "queries.fa"))}
    tables = {}
    for k in ("gtdb_r232", "novel_reps"):
        p = os.path.join(od, f"hits_{k}.tsv.gz")
        if os.path.isfile(p):
            tables[k] = best_hits(read_skani(p))
    if len(tables) == 2:
        tables["clearinghouse"] = merge(tables["gtdb_r232"], tables["novel_reps"])
    res = dict(stage="clearinghouse summary", created=C.now_ct(), sample=ex["sample"],
               rule=dict(af_query_min=AF_MIN, tiers=dict(TIERS)),
               contigs=dict(n=len(queries), bp=sum(queries.values()),
                            sets=summarize_contigs(queries, tables) if tables else None,
                            pending=None if tables else "no hit tables yet (run contigs/run_skani.sh where the "
                                                        "skani databases are)"))
    prof = _out(run_dir, "reads", "profile_gtdb_r232.tsv")
    if not ex["read_pairs"]["n"]:
        res["reads"] = dict(n_pairs=0)
    else:
        res["reads"] = (summarize_reads(prof, ex["read_pairs"]["n"]) if os.path.isfile(prof)
                        else dict(n_pairs=ex["read_pairs"]["n"], pending="no sylph profile yet"))
    res["reads"]["note"] = ex["read_pairs"]["note"]
    # per-contig calls
    if tables:
        cols = ["contig", "length"] + list(tables)
        C.write_tsv(_out(run_dir, "contig_calls.tsv"),
                    [dict(contig=q, length=n, **{k: call(t.get(q)) for k, t in tables.items()})
                     for q, n in sorted(queries.items())], cols)
    C.write_json(_out(run_dir, "summary.json"), res)
    C.log(f"summary -> {_out(run_dir, 'summary.json')}", STAGE)
    return res


def local(run_dir, sylph_db=SYLPH_DB, threads=8, clusters_subdir="clusters"):
    """What runs on FM (the driver's clearinghouse stage): export, the reads profile, and the summary. The
    contig search needs the skani databases on poplar: contigs/run_skani.sh there, then `summarize` again."""
    export(run_dir, clusters_subdir)
    reads(run_dir, sylph_db, threads)
    return summarize(run_dir)


SUBDIR_HELP = ("the run's subdirectory holding fragment_clusters.parquet (default clusters; the driver passes greedy, the "
               "greedy stage's); pool.npz and the query FASTAs are read from clusters/work either way")


def add_cli(sub):
    p = sub.add_parser(STAGE, help="search step 8's no-hit contigs and read pairs against the clearinghouse")
    sp = p.add_subparsers(dest="action", required=True)
    e = sp.add_parser("export")
    e.add_argument("--run-dir", required=True)
    e.add_argument("--clusters-subdir", default="clusters", help=SUBDIR_HELP)
    e.set_defaults(fn=lambda a: export(a.run_dir, a.clusters_subdir))
    c = sp.add_parser("contigs")
    c.add_argument("--run-dir", required=True)
    c.add_argument("--db", action="append", required=True, help="name=skani database (repeat)")
    c.add_argument("--threads", type=int, default=8)
    c.set_defaults(fn=lambda a: contigs(a.run_dir, dict(x.split("=", 1) for x in a.db), a.threads))
    r = sp.add_parser("reads")
    r.add_argument("--run-dir", required=True)
    r.add_argument("--sylph-db", required=True)
    r.add_argument("--threads", type=int, default=8)
    r.set_defaults(fn=lambda a: reads(a.run_dir, a.sylph_db, a.threads))
    lo = sp.add_parser("local", help="export + reads + summarize (what runs on FM; the driver's stage)")
    lo.add_argument("--run-dir", required=True)
    lo.add_argument("--sylph-db", default=SYLPH_DB)
    lo.add_argument("--threads", type=int, default=8)
    lo.add_argument("--clusters-subdir", default="clusters", help=SUBDIR_HELP)
    lo.set_defaults(fn=lambda a: local(a.run_dir, a.sylph_db, a.threads, a.clusters_subdir))
    s = sp.add_parser("summarize")
    s.add_argument("--run-dir", required=True)
    s.set_defaults(fn=lambda a: summarize(a.run_dir))
