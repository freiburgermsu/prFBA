"""Clearinghouse referencing for what step 8 leaves without a hit (Andrew, 2026-12-05: "ensure that the
clearinghouse is being referenced for the reads/contigs that don't hit anything else").

Step 8 maps every contig and read pair that step 6 did not credit against REFDB (the MAGs' references and
their kin). Those with no usable alignment (`no_hit` in clusters/fragment_clusters.parquet) hit nothing
else in the pipeline. This stage searches them against the clearinghouse's representatives (about 5.8 M
genomes, through their species representatives) and records the calls. It changes nothing upstream: REFDB,
the clusters and the step-9 genomes stay as they are (adding references there is a different decision,
which would need the step-6 and cluster validations rerun).

  python -m mag_pipeline clearinghouse export      --run-dir R      # step 8's no-hit contigs and pairs
  python -m mag_pipeline clearinghouse contigs     --run-dir R --db gtdb_r232=<skani db> --db novel_reps=<skani db>
  python -m mag_pipeline clearinghouse import-hits --run-dir R --from DIR   # reuse skani tables of the same queries
  python -m mag_pipeline clearinghouse reads       --run-dir R --sylph-db <gtdb-r232-c200-dbv2.syl2db> [--novel-db D]
  python -m mag_pipeline clearinghouse summarize   --run-dir R
  python -m mag_pipeline clearinghouse local       --run-dir R [--hits-from DIR]  # export (+ import) + reads + summarize

Representatives (analysis/clearinghouse_capture/README.md): GTDB r232 species representatives (199,923, skani and
sylph databases) and the clearinghouse's novel_all_representatives: 78,132 genomes outside GTDB r220 species (the
clearinghouse built the set on 2026-10-04 against r220; about 29% of them now fall inside a GTDB r232 species, see
r232 twins below). Both have a skani database (poplar) and, since 2026-12-16, a sylph database (FM).

Export version 2 (landing 2, 2026-12-16; EXPORT_VERSION). The greedy stage's format version 2 (cpg_pool, the no-hit
rules) adds a route column to the fragment table: a no-hit fragment A1 credited to its MAG (route a1_credited, in
cpg_pool.CLEARINGHOUSE_SKIP_ROUTES) is left out of the queries, contigs and read pairs alike, and counted
(a1_credited_skipped). A greedy/ table at format version 1, or without the column, is refused (`greedy --redo
format`, or `--redo build` when greedy/build/build.json is older too); a clusters/ table without the column (step 8's,
or taxfold's version-1 shadows) gives a version-1 export: export.json says export_version 1, every no-hit fragment is
a query, `reads` makes only the GTDB-only profile, and summarize adds none of version 2's blocks (reads.joint,
read_taxonomy.tsv, the contig taxonomy columns), so a shadow's clearinghouse stays version 1 under this code.
export.json records the queries' sha256 (contigs_sha256) and the version-1 rule's (contigs_sha256_all_nohit, every
step-8 no-hit contig), and the skani hit tables are kept whole when they were searched with either
(contigs/hits_searched.json, also written for tables an older export left in place): the credited contigs are a
subset of step 8's no-hit set, which no build changes, and summarize scores only the names in queries.fa.
contig_calls.tsv is kept when the tables are kept for the same queries and export version, else removed.
`import-hits` (and `local --hits-from`) brings such tables in from a shadow (<shadow>/clearinghouse/contigs) or a
saved copy (hits_saved/<S>), after five subset checks (import_hits), and records the import in
contigs/hits_searched.json and in export.json's hits block (kept, searched_sha256, source, imported). `local` checks
the reads' databases and reference tables before it exports anything (reads_inputs_missing).

Contigs: skani search --qi --short-header --min-af 0, as step 7 searched GTDB r226, and step 7's call rule:
the query must be covered (AF_query >= 50); the tier is that of the best ANI among those hits (species
>= 95, genus >= 85, family >= 80); hits that never cover the query are `low_coverage`. The skani databases
are on poplar only (gtdb_r232 80 GB, novel_reps 26 GB): `contigs` runs where they are; export writes the
query FASTA and a ready script (contigs/run_skani.sh) for that host, and the hit tables are copied back. Since
export version 2, contig_calls.tsv also names the reference that set each call (<db>_ref: the best covering hit
per database; across databases the higher ANI, an exact tie to gtdb_r232: best_db) and its taxonomy
(gtdb_taxonomy, the GTDB r232 lineage cut at the call's tier, and taxonomy_status, TAXONOMY_STATUSES).

Reads: step 8 classified only its random subsample of the pool (2 M pairs on the pilot), so the no-hit
pairs exported are that subsample's, and their share is the subsample's. sylph 1.0.0 sketch (paired, once, at
SKETCH_THREADS), then one `profile -u` per PROFILES entry on that sketch (for a version-1 export, gtdb_r232 only):
gtdb_r232 (GTDB r232 c200 alone, profile_gtdb_r232.*, the keys of summary.reads as before landing 2 and the
same-method control; when no pair is A1-credited it equals the chain's except column 1, Sample_file, the run's own
path) and joint (GTDB r232
and the novel reps in one call, each row flagged by database, source and self_derived; summary.reads.joint, Andrew
2026-12-16 12:34 PM CST). The share of no-hit pairs from a detected genome is its Sequence_abundance (sylph counts
a genome only at ANI >= 95 and above its detection limit). Each profile assigns every read on its own: shares are
never added across profiles.

Read-tie rule (2026-12-29, analysis/read_tie_2026-12-29/PLAN.md; Andrew 2026-12-28: make the methods consistent across
data types): sylph's profile picks arbitrarily, from run to run, between genomes it cannot tell apart (a GTDB r232
representative and its novel-rep twin). `reads` (or `reads-query` on a finished run) adds one `sylph query` of the same
sketch against both databases (reads/query_joint.tsv, every genome scored on its own); a profile row whose genome
equals another on every TIE_COLUMNS value is an exact tie and is credited to the gtdb_r232 member, then the smallest
genome id, as the contig calls break exact ties. profile_*.tsv stay sylph's output; read_taxonomy.tsv (column
sylph_pick), reads/ties.tsv and summary.reads.joint.tie_rule carry the rule. Without a query nothing is moved.

Reference tables (reference_maps/, read by ref_table, the one loader): clearinghouse_self_derived.tsv.gz (every
genome of both sylph databases: db, source, self_derived 1 / 0 / unchecked = binned from one of the 39 salterns
metagenomes) and clearinghouse_r232_twins.tsv.gz (per novel rep, its GTDB r232 twin: the best GTDB r232 genome at
skani ANI >= 95 in the clearinghouse skani_distances census, ANI-only, and that genome's r232 species). A novel rep
with a twin gives a contig call on it the twin species' lineage (novel_rep:r232_twin); one without,
novel_rep:lineage_unavailable (no GTDB lineage of its own). Read rows of novel reps stay null and
novel_rep:lineage_unavailable, twin or not (decision C); reads.joint's r232_split counts the twin status from the
table. Built by analysis/greedy_stage/build_self_derived.py and build_r232_twins.py.

Writes only under <run>/clearinghouse/, which is placed beside a symlinked clusters/ (runs.place_beside_clusters).
--clusters-subdir names the fragment table's directory (the driver passes greedy since the greedy stage, 2026-12-11).
"""
import collections
import gzip
import hashlib
import math
import os
import re
import shutil
import subprocess

import numpy as np

from . import common as C

STAGE = "clearinghouse"
#: 2 (landing 2, 2026-12-16): A1-credited fragments skipped (route column), the all-no-hit sha, hits kept as a subset
EXPORT_VERSION = 2
TIERS = (("species", 95.0), ("genus", 85.0), ("family", 80.0))
TIER_PREFIX = {"species": "s__", "genus": "g__", "family": "f__"}
AF_MIN = 50.0
LENGTH_STRATA = ((1000, 2000), (2000, 3000), (3000, 5000), (5000, 10000), (10000, 20000), (20000, None))
SKANI = os.environ.get("MAGP_SKANI", "skani")
SYLPH = os.environ.get("MAGP_SYLPH", os.path.expanduser("~/opt/sylph-1.0.0/bin/sylph"))
SYLPH_DB = os.environ.get("MAGP_CH_SYLPH_DB", "/mnt/warm/clearinghouse_db/gtdb-r232-c200-dbv2.syl2db")
#: the novel representatives' sylph database (plain .syldb, 9.05 GB, sylph 1.0.0 -c 200; built on poplar by taxfold's
#: analysis/novel_reps_sylph/build_novel_sylph.sh; sha256 in the .sha256 sidecar, never recomputed here)
SYLPH_NOVEL_DB = os.environ.get("MAGP_CH_SYLPH_NOVEL_DB",
                                "/mnt/warm/clearinghouse_db/novel_reps_sylph/novel_reps_c200.syldb")
#: read profiles, each one sylph call on the one sketch: name -> databases. C1's alternative (a separate novel-only
#: profile) is the one line "novel_reps": ("novel_reps",)
PROFILES = {"gtdb_r232": ("gtdb_r232",), "joint": ("gtdb_r232", "novel_reps")}
#: what sylph must report loading per database ("Loaded A two-stage database(s) (B genomes total) and C plain genome
#: sketch(es)"), summed over a profile's databases: (A, B, C)
EXPECTED_LOADED = {"gtdb_r232": (1, 199923, 0), "novel_reps": (0, 0, 78132)}
#: the sketch's thread count sets its k-mer content (-t 12 reproduces the chain's GTDB profile byte for byte except
#: column 1, Sample_file, the path of the run's own nohit_1.fa.gz: compare with `cut -f2-`; -t 8 moves 67 of 122 rows
#: in the 4th decimal: p5wf/c1/jitter); the profile output does not depend on its own -t
SKETCH_THREADS = 12
REF_TABLE = C._env("CH_REF_TABLE", os.path.join(C.PRFBA, "reference_maps", "clearinghouse_self_derived.tsv.gz"))
TWIN_TABLE = C._env("CH_TWIN_TABLE", os.path.join(C.PRFBA, "reference_maps", "clearinghouse_r232_twins.tsv.gz"))
#: the GTDB r232 species representatives' lineages (GTDB-Tk r232 package; 199,923 rows, RS_/GB_ prefixes)
GTDB_R232_TAXONOMY = C._env("CH_GTDB_R232_TAXONOMY",
                            os.path.join(C.DOCS, "gtdbtk_data/release232/taxonomy/gtdb_taxonomy.tsv"))
NOVEL_SOURCES = ("SPIRE", "MGnify", "ATB", "BV-BRC")
ST_GTDB, ST_TWIN, ST_NOVEL = "gtdb_r232", "novel_rep:r232_twin", "novel_rep:lineage_unavailable"
TAXONOMY_STATUSES = (ST_GTDB, ST_TWIN, ST_NOVEL, "no_hit", "low_coverage", "low_identity",
                     "gtdb_r232:not_in_taxonomy", "novel_rep:not_in_table")
TWIN_SPLIT = {"r232_twin": "novel_reps_with_r232_twin", "beyond_r232": "novel_reps_beyond_r232",
              "unresolved": "novel_reps_twin_unresolved"}
R232_SPLIT_NOTE = ("amendment 4's three buckets (gtdb_r232, novel_reps_with_r232_twin, novel_reps_beyond_r232) plus "
                   "novel_reps_twin_unresolved: novel reps whose census genome is not an r232 genome (61 of 78,132 in "
                   "the twin table; an r232 twin may exist but is unknown), never counted as beyond_r232. The four "
                   "buckets hold every row; r232_split_sum_pct is their sum before rounding and equals share_pct; "
                   "each bucket's share_pct is rounded on its own, so the printed parts may miss it by 0.001")
HIT_DBS = ("gtdb_r232", "novel_reps")
#: the read-tie rule (2026-12-29, analysis/read_tie_2026-12-29/PLAN.md; Andrew 2026-12-28 ~9:00 PM CST: make the methods
#: consistent across data types): one `sylph query` of the sketch against both databases (QUERY_DBS) scores every
#: genome on its own; a profile row whose genome equals another genome of the profile's databases on every TIE_COLUMNS
#: value is an exact tie, credited to the gtdb_r232 member, then the smallest genome id (the contig calls' rule)
QUERY_NAME = "query_joint"
QUERY_DBS = ("gtdb_r232", "novel_reps")
TIE_COLUMNS = ("Adjusted_ANI", "Eff_cov", "ANI_5-95_percentile", "Eff_lambda", "Lambda_5-95_percentile", "Median_cov",
               "Mean_cov_geq1", "Containment_ind", "Naive_ANI")
TIE_RULE = ("an exact tie (two genomes equal on every numeric column of one sylph query of the sketch) goes to "
            "gtdb_r232, then the smallest genome id, as in the contig calls")
POPLAR_DBS = {"gtdb_r232": "/scratch1/afreiburger/kbdl_refs/gtdb_r232_skani",
              "novel_reps": "/scratch1/chenry/kbdl/skani_dbs/ad1c32979e1b4cc897c5f32631e2cc9e"}
POPLAR_SKANI = "/scratch1/afreiburger/clearinghouse_capture/bin/skani"
#: a pilot run on another run dir: its tables are never imported (landing 2)
REFUSED_HIT_SOURCES = ("R2A_B_H2O.v2",)


class HitsImportRefused(ValueError):
    """import_hits: the source's tables were not searched with this run's queries (or cannot be shown to be)."""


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


def best_refs(rows):
    """rows: (query, ani, af_query, ref) -> {query: (ANI, ref)} of the best covering hit (AF_query >= AF_MIN): the
    reference that sets best_hits' tier. Ties on ANI go to the smallest ref id (deterministic)."""
    best = {}
    for q, ani, afq, ref in rows:
        if afq < AF_MIN:
            continue
        b = best.get(q)
        if b is None or ani > b[0] or (ani == b[0] and ref < b[1]):
            best[q] = (ani, ref)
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


def skani_ref_id(path):
    """The genome id of a skani Ref_file: GTDB '.../gtdb_genomes_reps_r232/database/GCA/964/477/385/
    GCA_964477385.1_genomic.fna.gz' -> GCA_964477385.1; novel reps '/scratch/kbdl/jobs/<job>/inputs/<gid>.fasta'
    -> <gid> (the database is the table's)."""
    return re.sub(r"(_genomic)?\.(fna|fa|fasta)(\.gz)?$", "", os.path.basename(path))


def read_skani(path, with_ref=False):
    """(query, ANI, AF_query) rows of a skani search table (--qi --short-header; header line first); with_ref: (query,
    ANI, AF_query, reference genome id) (skani_ref_id of Ref_file)."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ia, iq, iname = head.index("ANI"), head.index("Align_fraction_query"), head.index("Query_name")
        ir = head.index("Ref_file") if with_ref else None
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if with_ref:
                yield p[iname].split()[0], float(p[ia]), float(p[iq]), skani_ref_id(p[ir])
            else:
                yield p[iname].split()[0], float(p[ia]), float(p[iq])


def stratum(n):
    for lo, hi in LENGTH_STRATA:
        if n >= lo and (hi is None or n < hi):
            return f"{lo // 1000}-{hi // 1000} kb" if hi else f">= {lo // 1000} kb"
    return "< 1 kb"


# ------------------------------------------------------------------------------------------ export
def _no_hit(run_dir, clusters_subdir="clusters"):
    """Step 8's no-hit fragments of <run>/<clusters_subdir>/fragment_clusters.parquet: {queries: {contig: length},
    pairs: {ordinal} exported, contigs_all: {contig: length} (every no-hit contig, the version-1 query set), skipped:
    {contigs|read_pairs: {n, bp}} (routes in CLEARINGHOUSE_SKIP_ROUTES), rule}. A table with the route column (the
    greedy format version 2, or a shadow written with the no-hit rules) has its credited rows skipped; the greedy
    stage's table (clusters_subdir greedy) must be at the current format version and have the column."""
    import pyarrow.parquet as pq
    from . import cpg_pool as Q
    path = os.path.join(run_dir, clusters_subdir, "fragment_clusters.parquet")
    names = pq.read_schema(path).names
    has_route = Q.ROUTE_COLUMN in names
    fmt_version = None
    if os.path.normpath(clusters_subdir) == "greedy":
        from . import greedy as G
        sp = os.path.join(run_dir, clusters_subdir, "summary.json")
        fmt_version = (C.read_json(sp) if os.path.isfile(sp) else {}).get("version")
        if fmt_version != G.VERSIONS["format"] or not has_route:
            from .pipeline import greedy_redo_hint            # 'build' when build.json is older too (29 of 39 runs)
            sub = greedy_redo_hint(run_dir)
            raise ValueError(
                f"{path}: greedy format version {fmt_version}, {'with' if has_route else 'without'} the "
                f"{Q.ROUTE_COLUMN} column; the clearinghouse export reads greedy format version "
                f"{G.VERSIONS['format']} (the no-hit rules): run `greedy --run-dir {run_dir} --redo {sub}` first (or "
                f"the driver's --redo greedy --args 'greedy=--redo {sub}')")
    skip = set(Q.CLEARINGHOUSE_SKIP_ROUTES) if has_route else set()
    cols = ["fragment", "kind", "length", "status"] + ([Q.ROUTE_COLUMN] if has_route else [])
    t = pq.read_table(path, columns=cols).to_pydict()
    routes = t[Q.ROUTE_COLUMN] if has_route else [None] * len(t["fragment"])
    con, con_all, rd = {}, {}, set()
    skipped = {"contigs": [0, 0], "read_pairs": [0, 0]}
    for fr, k, ln, st, rt in zip(t["fragment"], t["kind"], t["length"], t["status"], routes):
        if st != "no_hit":
            continue
        if k == "contig":
            con_all[fr] = int(ln)
        if rt in skip:
            s = skipped["contigs" if k == "contig" else "read_pairs"]
            s[0], s[1] = s[0] + 1, s[1] + int(ln)
            continue
        if k == "contig":
            con[fr] = int(ln)
        else:
            rd.add(int(fr.rsplit("|", 1)[1]))
    return dict(queries=con, pairs=rd, contigs_all=con_all,
                skipped={k: dict(n=v[0], bp=v[1]) for k, v in skipped.items()},
                rule=dict(route_column=has_route, skip_routes=sorted(skip), clusters_format_version=fmt_version))


def contigs_sha256(recs):
    """The queries' identity (export version 1's formula): sha256 of '>name\\nseq\\n' over the records sorted."""
    return hashlib.sha256("".join(f">{n}\n{q}\n" for n, q in sorted(recs)).encode()).hexdigest()


def fasta_sha256(recs, width=80):
    """sha256 of the file common.write_fasta writes from recs (80-column lines), without writing it: what
    `sha256sum queries.fa` gives (hits_saved/<S>/queries.fa.sha256, mirror_hits.sh)."""
    h = hashlib.sha256()
    for n, s in recs:
        h.update(f">{n}\n".encode())
        for i in range(0, len(s), width):
            h.update((s[i:i + width] + "\n").encode())
    return h.hexdigest()


def _hit_files(od):
    """The files of one skani search in contigs/: hits_* tables, skani_* logs, poplar_run.log and hits_searched.json."""
    return sorted(f for f in os.listdir(od) if f.startswith(("hits_", "skani_")) or f == "poplar_run.log") \
        if os.path.isdir(od) else []


def _write_hits_searched(od, queries_sha256, n, source, imported=None):
    tables = sorted(f for f in os.listdir(od) if f.startswith("hits_") and f.endswith(".tsv.gz"))
    C.write_json(os.path.join(od, "hits_searched.json"),
                 dict(queries_sha256=queries_sha256, n=n, source=source, recorded=C.now_ct(), imported=imported,
                      files={f: C.sha256_file(os.path.join(od, f)) for f in tables}))


def _remove_profiles(rdir):
    """Every reads/profile_* and query_* file, read_taxonomy.tsv and ties.tsv: they belong to the no-hit pairs they
    were made from."""
    if not os.path.isdir(rdir):
        return
    for f in os.listdir(rdir):
        if ((f.startswith(("profile_", "query_")) and os.path.isfile(os.path.join(rdir, f)))
                or f in ("read_taxonomy.tsv", "ties.tsv", "sylph_query_joint.log")):
            os.remove(os.path.join(rdir, f))


def export_version_of(rule):
    """The export version a fragment table's rule gives (_no_hit's rule): EXPORT_VERSION with the route column (the
    greedy format version 2, or a shadow written with the no-hit rules), else 1 (a clusters/ table: step 8's, or a
    version-1 shadow), whose summary, contig calls and read profile stay those of version 1."""
    return EXPORT_VERSION if rule.get("route_column") else 1


def profiles_of(export_version):
    """The read profiles an export of that version gets: every PROFILES entry at version 2; before, only the GTDB-only
    profile (version 1's one profile)."""
    return dict(PROFILES) if export_version >= 2 else {"gtdb_r232": PROFILES["gtdb_r232"]}


def reads_inputs_missing(export_version, sylph_db=SYLPH_DB, novel_db=SYLPH_NOVEL_DB):
    """The files the reads profiles (profiles_of) and, at version 2, the summary's tagging need that do not exist:
    the sylph databases, and REF_TABLE and TWIN_TABLE."""
    paths = {"gtdb_r232": sylph_db, "novel_reps": novel_db}
    need = sorted({k for dbs in profiles_of(export_version).values() for k in dbs})
    missing = [paths[k] for k in need if not os.path.isfile(paths[k])]
    if export_version >= 2:
        missing += [p for p in (REF_TABLE, TWIN_TABLE) if not os.path.isfile(p)]
    return missing


def export(run_dir, clusters_subdir="clusters", preflight=None):
    """Step 8's no-hit contigs and read pairs. The fragment table is <run>/<clusters_subdir>/fragment_clusters.parquet
    (the greedy stage's greedy/, or step 8's clusters/); pool.npz and the query FASTAs are always step 8's, in
    <run>/clusters/work. The no-hit set is step 8's no_hit status, the same in either table; a route column skips
    the A1-credited fragments (_no_hit) and makes the export version 2 (export_version_of; without it, version 1).
    Skani hit tables in place are kept whole when they were searched with these queries or with every no-hit contig
    (the version-1 set), else deleted; contig_calls.tsv goes with them, or when the queries or the export version
    change (summarize writes it again); the reads profiles go when the pairs change. preflight(version, no_hit) is
    called once the table is read, before anything is written (local's input check)."""
    run_dir = os.path.abspath(run_dir)
    if os.path.isabs(clusters_subdir) or ".." in clusters_subdir.split(os.sep):
        raise ValueError(f"--clusters-subdir must be a directory inside the run: {clusters_subdir!r}")
    work = os.path.join(run_dir, "clusters", "work")
    nh = _no_hit(run_dir, clusters_subdir)
    version = export_version_of(nh["rule"])
    if preflight is not None:
        preflight(version, nh)
    con, con_all, rd = nh["queries"], nh["contigs_all"], nh["pairs"]
    z = np.load(os.path.join(work, "pool.npz"))
    names = z["contig_names"]
    ords = z["read_ordinal"] if "read_ordinal" in z.files else np.zeros(0, dtype=np.int64)
    reads_fa = os.path.join(work, "queries_reads.fa.gz")
    from .runs import place_beside_clusters          # after the inputs are read, before anything is written
    place_beside_clusters(run_dir, "clearinghouse")
    # contigs: queries_contigs.fa holds c<j> for pool.npz contig_names[j]
    od = _out(run_dir, "contigs")
    os.makedirs(od, exist_ok=True)
    recs_all = []
    for n, _, s in C.read_fasta(os.path.join(work, "queries_contigs.fa")):
        fr = str(names[int(n[1:])])
        if fr in con_all:
            if len(s) != con_all[fr]:
                raise ValueError(f"{fr}: {len(s)} bp in queries_contigs.fa, {con_all[fr]} in the fragment table")
            recs_all.append((fr, s))
    if len(recs_all) != len(con_all):
        raise ValueError(f"{len(con_all) - len(recs_all)} no-hit contigs missing from queries_contigs.fa")
    recs_all.sort()
    recs = [r for r in recs_all if r[0] in con]
    old_ex = C.read_json(_out(run_dir, "export.json")) if os.path.isfile(_out(run_dir, "export.json")) else {}
    c_sha, c_sha_all = contigs_sha256(recs), contigs_sha256(recs_all)
    f_sha_all = fasta_sha256(recs_all)
    C.write_fasta(os.path.join(od, "queries.fa"), recs)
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
    # hit tables belong to the queries they were searched with: kept whole when those were these queries or every
    # no-hit contig (a superset: rows of queries not in queries.fa are never scored), else deleted. hits_searched.json
    # is written before export.json, so an interruption between them never leaves kept tables without their record
    hs_p = os.path.join(od, "hits_searched.json")
    searched, source = None, None
    if os.path.isfile(hs_p):
        searched, source = C.read_json(hs_p).get("queries_sha256"), "hits_searched.json"
    elif any(f.startswith("hits_") for f in os.listdir(od)):
        searched, source = old_ex.get("contigs_sha256"), "legacy"
    tables = [f for f in os.listdir(od) if f.startswith("hits_") and f.endswith(".tsv.gz")]
    keep = bool(tables) and searched in (c_sha, c_sha_all)
    if keep and source == "legacy":
        _write_hits_searched(od, searched, (old_ex.get("contigs") or {}).get("n"),
                             f"in place (the earlier export.json contigs_sha256, {old_ex.get('created')})")
    elif not keep:
        for f in _hit_files(od):
            os.remove(os.path.join(od, f))
    # kept tables keep their provenance in export.json too (an import's source and time, as import_hits wrote them)
    hs = C.read_json(hs_p) if keep and os.path.isfile(hs_p) else {}
    h_source = (f"import-hits {hs['source']}" if hs.get("imported") else hs.get("source")) if keep else None
    same_calls = keep and old_ex.get("contigs_sha256") == c_sha and (old_ex.get("export_version") or 1) == version
    if not same_calls and os.path.isfile(_out(run_dir, "contig_calls.tsv")):
        os.remove(_out(run_dir, "contig_calls.tsv"))
    if old_ex.get("reads_sha256") != rh.hexdigest():
        _remove_profiles(rdir)
    table = f"{clusters_subdir}/fragment_clusters.parquet"
    sk = nh["skipped"]
    info = dict(stage="clearinghouse export", export_version=version, created=C.now_ct(), sample=sample,
                clusters_subdir=clusters_subdir, rule=nh["rule"],
                contigs_sha256=c_sha, contigs_sha256_all_nohit=c_sha_all, contigs_fasta_sha256_all_nohit=f_sha_all,
                reads_sha256=rh.hexdigest(),
                contigs=dict(n=len(recs), bp=sum(len(s) for _, s in recs),
                             by_length=dict(collections.Counter(stratum(len(s)) for _, s in recs)),
                             a1_credited_skipped=sk["contigs"],
                             all_nohit=dict(n=len(recs_all), bp=sum(len(s) for _, s in recs_all))),
                read_pairs=dict(n=n_pairs, of_subsample=int(len(ords)),
                                note="step 8's random subsample of the pool; no-hit status exists only for it",
                                a1_credited_skipped=sk["read_pairs"]),
                hits=dict(kept=keep, searched_sha256=searched if keep else None, source=h_source,
                          imported=hs.get("imported") if keep else None,
                          rule="tables kept whole when searched with contigs_sha256 or contigs_sha256_all_nohit"),
                inputs={p: C.file_stamp(os.path.join(run_dir, p)) for p in (table, "clusters/work/pool.npz")})
    C.write_json(_out(run_dir, "export.json"), info)
    C.log(f"exported {len(recs):,} no-hit contigs ({sk['contigs']['n']:,} A1-credited skipped) and {n_pairs:,} "
          f"no-hit pairs ({sk['read_pairs']['n']:,} skipped) -> {_out(run_dir)}; hit tables "
          f"{'kept' if keep else 'none' if not tables else 'deleted'}", STAGE)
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


# --------------------------------------------------------------------------------- import-hits
def hits_in_place(run_dir):
    """Whether the run's own skani tables qualify (contigs/hits_searched.json names this export's queries or its
    every-no-hit set, and both databases' tables are there): then `local --hits-from` imports nothing."""
    ex = C.read_json(_out(run_dir, "export.json"))
    od = _out(run_dir, "contigs")
    hs = os.path.join(od, "hits_searched.json")
    if not os.path.isfile(hs) or not all(os.path.isfile(os.path.join(od, f"hits_{k}.tsv.gz")) for k in HIT_DBS):
        return False
    return C.read_json(hs).get("queries_sha256") in (ex["contigs_sha256"], ex.get("contigs_sha256_all_nohit"))


def import_hits(run_dir, src):
    """Copy skani hit tables made from this run's queries (or from every step-8 no-hit contig, the version-1 queries)
    out of src: a shadow's <shadow>/clearinghouse/contigs (its export.json one level up, queries.fa beside the tables)
    or a saved copy hits_saved/<S> (export.json and queries.fa.sha256 beside them). Every check must pass, else
    HitsImportRefused and nothing is copied:
      (1) src's export.json names this sample and a contigs_sha256 equal to this export's contigs_sha256 or
          contigs_sha256_all_nohit;
      (2) src/queries.fa, when present, rehashed (contigs_sha256) equals it, and src/queries.fa.sha256, when present,
          equals the sha256 of that query set's FASTA as common.write_fasta writes it; at least one is present;
      (3) the counts agree: src contigs.n == this export's contigs.n (+ its a1_credited_skipped.n for the
          every-no-hit set);
      (4) both databases' tables are there, every Query_name in them is a query of that set, and src's poplar_run.log
          (or run.log) says 'done <db> rc=0' for both (a table cut short would pass the name test);
      (5) src is not a REFUSED_HIT_SOURCES path (a pilot on another run dir).
    Copies hits_*.tsv.gz, skani_*.log and the log (as poplar_run.log), then writes contigs/hits_searched.json."""
    run_dir, src = os.path.abspath(run_dir), os.path.abspath(src)
    od = _out(run_dir, "contigs")

    def refuse(msg):
        raise HitsImportRefused(f"import-hits from {src}: {msg}")
    for p in (src, os.path.realpath(src)):                                                    # (5)
        if any(part.startswith(REFUSED_HIT_SOURCES) for part in p.split(os.sep)):
            refuse(f"a {'/'.join(REFUSED_HIT_SOURCES)} path (a pilot on another run dir) is never imported")
    if not os.path.isdir(src):
        refuse("not a directory")
    if os.path.realpath(src) == os.path.realpath(od):
        refuse("that is this run's own contigs/ directory")
    ex = C.read_json(_out(run_dir, "export.json"))
    sets = {ex["contigs_sha256"]: "queries"}
    if ex.get("contigs_sha256_all_nohit"):
        sets.setdefault(ex["contigs_sha256_all_nohit"], "all_nohit")
    sx_p = next((p for p in (os.path.join(src, "export.json"), os.path.join(os.path.dirname(src), "export.json"))
                 if os.path.isfile(p)), None)                                                 # (1)
    if sx_p is None:
        refuse("no export.json in it or one level up")
    sx = C.read_json(sx_p)
    if sx.get("sample") != ex["sample"]:
        refuse(f"{sx_p} is sample {sx.get('sample')!r}, this run is {ex['sample']!r}")
    kind = sets.get(sx.get("contigs_sha256"))
    if kind is None:
        refuse(f"{sx_p} contigs_sha256 {sx.get('contigs_sha256')} is neither this export's queries "
               f"({ex['contigs_sha256']}) nor its every-no-hit set ({ex.get('contigs_sha256_all_nohit')})")
    nh = _no_hit(run_dir, ex.get("clusters_subdir", "clusters"))
    if len(nh["queries"]) != ex["contigs"]["n"]:
        refuse(f"the fragment table now gives {len(nh['queries']):,} queries, export.json {ex['contigs']['n']:,}: "
               "run export again")
    want = set(nh["queries"] if kind == "queries" else nh["contigs_all"])
    skipped = ((ex["contigs"].get("a1_credited_skipped") or {}).get("n") or 0) if kind == "all_nohit" else 0
    n_src = (sx.get("contigs") or {}).get("n")                                                # (3)
    if n_src is None or n_src - skipped != ex["contigs"]["n"] or n_src != len(want):
        refuse(f"{sx_p} has {n_src} contigs; this export {ex['contigs']['n']:,} queries + {skipped:,} credited "
               f"({len(want):,} in the {kind} set)")
    qfa, qsha = os.path.join(src, "queries.fa"), os.path.join(src, "queries.fa.sha256")      # (2)
    if not (os.path.isfile(qfa) or os.path.isfile(qsha)):
        refuse("neither queries.fa nor queries.fa.sha256: the tables' queries cannot be checked")
    if os.path.isfile(qfa):
        recs = [(n, s) for n, _, s in C.read_fasta(qfa)]
        if contigs_sha256(recs) != sx["contigs_sha256"] or {n for n, _ in recs} != want:
            refuse(f"{qfa} is not the query set its export.json names")
    if os.path.isfile(qsha):
        got = (open(qsha).read().split() or [""])[0]
        exp = (ex.get("contigs_fasta_sha256_all_nohit") if kind == "all_nohit"
               else C.sha256_file(os.path.join(od, "queries.fa")))
        if got != exp:
            refuse(f"{qsha} {got} is not the sha256 of the {kind} query FASTA ({exp})")
    log_p = next((p for p in (os.path.join(src, "poplar_run.log"), os.path.join(src, "run.log"))
                  if os.path.isfile(p)), None)                                                # (4)
    if log_p is None:
        refuse("no poplar_run.log or run.log: the search's exit status is unknown")
    log_text = open(log_p).read()
    for k in HIT_DBS:
        tp = os.path.join(src, f"hits_{k}.tsv.gz")
        if not os.path.isfile(tp):
            refuse(f"hits_{k}.tsv.gz is missing")
        if f"done {k} rc=0" not in log_text:
            refuse(f"{log_p} does not say 'done {k} rc=0'")
        try:
            foreign = {q for q, _, _ in read_skani(tp)} - want
        except (OSError, EOFError, ValueError, IndexError) as exc:
            refuse(f"hits_{k}.tsv.gz cannot be read ({type(exc).__name__}: {exc})")
        if foreign:
            refuse(f"hits_{k}.tsv.gz names {len(foreign):,} queries outside the {kind} set, e.g. {sorted(foreign)[0]}")
    files = sorted(f for f in os.listdir(src) if (f.startswith("hits_") and f.endswith(".tsv.gz"))
                   or (f.startswith("skani_") and f.endswith(".log")))
    hs = os.path.join(od, "hits_searched.json")
    if os.path.isfile(hs):
        os.remove(hs)
    for f in _hit_files(od):                   # nothing of another search is left beside the imported tables
        os.remove(os.path.join(od, f))
    for f, dest in [(f, f) for f in files] + [(os.path.basename(log_p), "poplar_run.log")]:
        tmp = os.path.join(od, f".{dest}.import.{os.getpid()}")
        shutil.copyfile(os.path.join(src, f), tmp)
        os.replace(tmp, os.path.join(od, dest))
    if os.path.isfile(_out(run_dir, "contig_calls.tsv")):
        os.remove(_out(run_dir, "contig_calls.tsv"))
    when = C.now_ct()
    _write_hits_searched(od, sx["contigs_sha256"], n_src, src, imported=when)
    # export.json's hits block follows (atomic rewrite; its mtime moves past summary.json's until summarize runs again,
    # which `local` does next): kept, searched with the imported set
    ex["hits"] = dict(ex.get("hits") or {}, kept=True, searched_sha256=sx["contigs_sha256"],
                      source=f"import-hits {src}", imported=when)
    C.write_json(_out(run_dir, "export.json"), ex)
    C.log(f"imported the skani tables of {n_src:,} queries ({kind}) from {src}", STAGE)
    return C.read_json(hs)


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


LOADED_RE = re.compile(r"Loaded (\d+) two-stage database\(s\) \((\d+) genomes total\) and (\d+) plain genome sketch")


def _db_stamp(path):
    """path, size, mtime_ns, kind and a sha256 for a sylph database: computed below 1 GiB, else the .sha256 sidecar's
    (never recomputed: 9-20 GB), else None."""
    st = os.stat(path)
    d = dict(path=os.path.abspath(path), size=st.st_size, mtime_ns=st.st_mtime_ns,
             kind="two-stage" if path.endswith(".syl2db") else "plain")
    if st.st_size < 1 << 30:
        d.update(sha256=C.sha256_file(path), sha256_source="computed")
    else:
        side = path + ".sha256"
        tok = (open(side).read().split() or [None])[0] if os.path.isfile(side) else None
        d.update(sha256=tok if tok and len(tok) == 64 else None,
                 sha256_source=f"sidecar {os.path.basename(side)} (not recomputed)" if tok else "none (> 1 GiB)")
    return d


def _profile(rdir, name, dbs, sp, sketch, threads, ex):
    """One sylph profile of the sketch sp against dbs ({db name: path}): reads/profile_<name>.tsv (sylph's stdout,
    atomic) and .json; its log reads/sylph_profile_<name>.log opened 'w'. Refused (nothing written) unless sylph
    loaded exactly EXPECTED_LOADED summed over dbs and named no genome twice."""
    out = os.path.join(rdir, f"profile_{name}.tsv")
    log_p = os.path.join(rdir, f"sylph_profile_{name}.log")
    argv = [SYLPH, "profile", sp, "-d", *dbs.values(), "-u", "-t", str(threads)]
    want = tuple(sum(EXPECTED_LOADED[k][i] for k in dbs) for i in range(3))
    C.log(f"run: {' '.join(argv)}", STAGE)
    with C.atomic_open(out) as fh:
        with open(log_p, "w") as lg:
            r = subprocess.run(argv, stdout=fh, stderr=lg)
        if r.returncode:
            raise RuntimeError(f"sylph profile {name} failed ({r.returncode}); see {log_p}")
        text = open(log_p).read()
        m = LOADED_RE.search(text)
        got = tuple(int(x) for x in m.groups()) if m else None
        if got != want:
            raise RuntimeError(f"sylph profile {name}: loaded (two-stage dbs, their genomes, plain sketches) = {got}, "
                               f"expected {want} for {list(dbs)}; see {log_p}")
        if "appear more than once" in text:
            raise RuntimeError(f"sylph profile {name}: a genome appears more than once in {list(dbs)}; see {log_p}")
    meta = dict(profile=name, databases=list(dbs), dbs={k: _db_stamp(p) for k, p in dbs.items()},
                argv=argv[1:], threads=threads, sketch_threads=SKETCH_THREADS, sketch=sketch,
                reads_sha256=ex.get("reads_sha256"), loaded=dict(zip(("two_stage_dbs", "two_stage_genomes", "plain"), got)),
                sylph=C.tool_version(SYLPH, "--version"), created=C.now_ct())
    if list(dbs) == ["gtdb_r232"]:             # profile_gtdb_r232.json's keys before landing 2 stay, same meaning
        p = dbs["gtdb_r232"]
        meta = dict(db=C.file_stamp(p) if os.path.getsize(p) < 1 << 30 else dict(path=p, size=os.path.getsize(p)),
                    sylph=meta.pop("sylph"), created=meta.pop("created"), **meta)
    C.write_json(os.path.join(rdir, f"profile_{name}.json"), meta)


def reads(run_dir, sylph_db=SYLPH_DB, threads=8, novel_db=SYLPH_NOVEL_DB):
    """Sketch the no-hit pairs once (SKETCH_THREADS), then one sylph profile per entry of profiles_of(the export's
    version) on that sketch: every PROFILES entry for a version-2 export, the GTDB-only profile for a version-1 one.
    Every database and reference table they need (reads_inputs_missing) must exist before anything is written; every
    old profile is removed first."""
    rdir = _out(run_dir, "reads")
    ex = C.read_json(_out(run_dir, "export.json"))
    if not ex["read_pairs"]["n"]:
        C.log("no no-hit read pairs (cluster ran contigs only, or every pair hit): nothing to profile", STAGE)
        return None
    version = ex.get("export_version") or 1
    profiles = profiles_of(version)
    paths = {"gtdb_r232": sylph_db, "novel_reps": novel_db}
    missing = reads_inputs_missing(version, sylph_db, novel_db)
    if missing:
        raise FileNotFoundError(f"the reads profiles of export version {version} need {missing} (every one of "
                                f"{list(profiles)} always runs)")
    _remove_profiles(rdir)
    sk = os.path.join(rdir, "sketch")
    if os.path.isdir(sk):
        shutil.rmtree(sk)
    if os.path.isfile(os.path.join(rdir, "sylph_sketch.log")):
        os.remove(os.path.join(rdir, "sylph_sketch.log"))
    C.run([SYLPH, "sketch", "-1", os.path.join(rdir, "nohit_1.fa.gz"), "-2", os.path.join(rdir, "nohit_2.fa.gz"),
           "-d", sk, "-t", SKETCH_THREADS], log_path=os.path.join(rdir, "sylph_sketch.log"), stage=STAGE)
    sp = [os.path.join(sk, f) for f in sorted(os.listdir(sk)) if f.endswith(".sylsp")]
    if len(sp) != 1:
        raise RuntimeError(f"expected one sample sketch in {sk}, found {sp}")
    sketch = C.file_stamp(sp[0])
    for name, dbs in profiles.items():
        _profile(rdir, name, {k: paths[k] for k in dbs}, sp[0], sketch, threads, ex)
    out = {name: os.path.join(rdir, f"profile_{name}.tsv") for name in profiles}
    if version >= 2:                           # the read-tie rule's evidence (2026-12-29), on the same sketch
        out[QUERY_NAME] = _query(rdir, {k: paths[k] for k in QUERY_DBS}, sp[0], sketch, threads)
    return out


def _sketch_of(rdir):
    """The one sample sketch in reads/sketch/ (path), or None."""
    sk = os.path.join(rdir, "sketch")
    sp = [os.path.join(sk, f) for f in sorted(os.listdir(sk)) if f.endswith(".sylsp")] if os.path.isdir(sk) else []
    return sp[0] if len(sp) == 1 else None


def _query(rdir, dbs, sp, sketch, threads):
    """reads/query_joint.tsv: `sylph query` of the sketch sp against dbs ({db name: path}) at -m 95, the profiles'
    detection floor (every genome scored on its own, no reassignment of k-mers), sylph's stdout written atomically;
    reads/query_joint.json records argv, databases, the sketch and sylph's version; its log reads/sylph_query_joint.log.
    Refused (nothing written) unless sylph loaded exactly EXPECTED_LOADED summed over dbs."""
    out = os.path.join(rdir, f"{QUERY_NAME}.tsv")
    log_p = os.path.join(rdir, f"sylph_{QUERY_NAME}.log")
    argv = [SYLPH, "query", sp, "-d", *dbs.values(), "-m", "95", "-t", str(threads)]
    want = tuple(sum(EXPECTED_LOADED[k][i] for k in dbs) for i in range(3))
    C.log(f"run: {' '.join(argv)}", STAGE)
    with C.atomic_open(out) as fh:
        with open(log_p, "w") as lg:
            r = subprocess.run(argv, stdout=fh, stderr=lg)
        if r.returncode:
            raise RuntimeError(f"sylph query failed ({r.returncode}); see {log_p}")
        m = LOADED_RE.search(open(log_p).read())
        got = tuple(int(x) for x in m.groups()) if m else None
        if got != want:
            raise RuntimeError(f"sylph query: loaded (two-stage dbs, their genomes, plain sketches) = {got}, expected "
                               f"{want} for {list(dbs)}; see {log_p}")
    C.write_json(os.path.join(rdir, f"{QUERY_NAME}.json"),
                 dict(query=QUERY_NAME, databases=list(dbs), dbs={k: _db_stamp(p) for k, p in dbs.items()},
                      argv=argv[1:], threads=threads, sketch=sketch, loaded=dict(zip(("two_stage_dbs",
                      "two_stage_genomes", "plain"), got)), purpose=TIE_RULE,
                      sylph=C.tool_version(SYLPH, "--version"), created=C.now_ct()))
    return out


def reads_query(run_dir, sylph_db=SYLPH_DB, threads=8, novel_db=SYLPH_NOVEL_DB):
    """Add the read-tie rule's query (_query) to a run whose profiles exist, without profiling again: refused unless
    the run has one sample sketch whose sha256 equals the one both profiles recorded. Then `summarize` applies it."""
    rdir = _out(run_dir, "reads")
    ex = C.read_json(_out(run_dir, "export.json"))
    if not ex["read_pairs"]["n"]:
        C.log("no no-hit read pairs: nothing to query", STAGE)
        return None
    if (ex.get("export_version") or 1) < 2:
        raise ValueError("a version-1 export has no joint profile: the read-tie rule does not apply")
    sp = _sketch_of(rdir)
    if sp is None:
        raise FileNotFoundError(f"no single sample sketch in {os.path.join(rdir, 'sketch')}: run reads")
    sketch = C.file_stamp(sp)
    for name in PROFILES:
        js = os.path.join(rdir, f"profile_{name}.json")
        rec = (C.read_json(js).get("sketch") or {}).get("sha256") if os.path.isfile(js) else None
        if rec != sketch.get("sha256"):
            raise ValueError(f"{os.path.basename(js)} records sketch sha256 {rec}, the sketch in place is "
                             f"{sketch.get('sha256')}: run reads again (nothing written)")
    paths = {"gtdb_r232": sylph_db, "novel_reps": novel_db}
    missing = [paths[k] for k in QUERY_DBS if not os.path.isfile(paths[k])]
    if missing:
        raise FileNotFoundError(f"reads-query needs {missing}")
    return _query(rdir, {k: paths[k] for k in QUERY_DBS}, sp, sketch, threads)


# ------------------------------------------------------------------------- reference tables, taxonomy
def ref_table(path=None, twins=None):
    """The one loader of the clearinghouse reference tables: {(db, genome_id): row} of REF_TABLE (db, source,
    self_derived, salterns_sample, how), novel rows joined with TWIN_TABLE's (r232_twin_status, r232_twin_genome,
    r232_twin_species, r232_twin_species_rep, twin_ani, criterion, ...). ValueError when the twin table does not
    cover exactly the novel rows."""
    out = {}
    for r in C.read_tsv(path or REF_TABLE):
        k = (r["db"], r["genome_id"])
        if k in out:
            raise ValueError(f"{k} twice in {path or REF_TABLE}")
        out[k] = r
    tw = {r["genome_id"]: r for r in C.read_tsv(twins or TWIN_TABLE)}
    novel = {g for d, g in out if d == "novel_reps"}
    if set(tw) != novel:
        raise ValueError(f"{twins or TWIN_TABLE} covers {len(tw):,} genomes, {len(set(tw) ^ novel):,} differ from the "
                         f"{len(novel):,} novel rows of {path or REF_TABLE}")
    for g, t in tw.items():
        out[("novel_reps", g)] = {**out[("novel_reps", g)], **{k: v for k, v in t.items() if k != "genome_id"}}
    return out


def gtdb_lineages(path=None):
    """{accession (RS_/GB_ stripped): lineage} of the GTDB r232 species representatives (GTDB_R232_TAXONOMY)."""
    out = {}
    with C.open_text(path or GTDB_R232_TAXONOMY) as fh:
        for line in fh:
            if line.strip():
                a, lin = line.rstrip("\n").split("\t")
                out[a[3:] if a[:3] in ("RS_", "GB_") else a] = lin
    return out


def cut_lineage(lineage, tier):
    """A GTDB lineage through the rank of tier (species s__, genus g__, family f__); None if it has no such rank."""
    ranks = lineage.split(";")
    for i, r in enumerate(ranks):
        if r.startswith(TIER_PREFIX[tier]):
            return ";".join(ranks[:i + 1])
    return None


def taxonomy_of(db, genome, ref, lineages, tier="species", twin_lineage=True):
    """(gtdb_taxonomy, taxonomy_status) of a reference genome, cut at tier: a GTDB r232 rep has its own lineage; a
    novel rep with an r232 twin gets the twin species' (status novel_rep:r232_twin) unless twin_lineage is False
    (the read rows, decision C), one without none (novel_rep:lineage_unavailable). Shared by the contig calls and
    the read rows."""
    if db == "gtdb_r232":
        lin = lineages.get(genome)
        return (cut_lineage(lin, tier), ST_GTDB) if lin else (None, "gtdb_r232:not_in_taxonomy")
    row = ref.get(("novel_reps", genome))
    if row is None:
        return None, "novel_rep:not_in_table"
    if twin_lineage and row.get("r232_twin_status") == "r232_twin":
        lin = lineages.get(row["r232_twin_species_rep"])
        if not lin or lin.split(";")[-1] != row["r232_twin_species"]:
            raise ValueError(f"{genome}: twin species {row['r232_twin_species']} has no matching representative "
                             f"lineage ({row['r232_twin_species_rep']})")
        return cut_lineage(lin, tier), ST_TWIN
    return None, ST_NOVEL


_GTDB_ROW = re.compile(r"^gtdb_genomes_reps_r232/database/GC[AF]/\d{3}/\d{3}/\d{3}/(GC[AF]_\d+\.\d+)_genomic\.fna\.gz$")
_NOVEL_ROW = re.compile(r"/fasta/(?:spire_novel_\w+|mgnify_novel_src_\w+|novel_all_atbbvbrc_src_\w+|rep_mgnify_extra)/"
                        r"([^/]+)\.fa\.gz$")


def sylph_genome(genome_file):
    """(db, genome id) of a sylph profile row's Genome_file: 'gtdb_genomes_reps_r232/database/GCA/964/565/585/
    GCA_964565585.1_genomic.fna.gz' -> gtdb_r232; '/scratch/afreiburger/novel_reps_sylph/run/fasta/<archive>/<gid>.fa.gz'
    with a novel archive -> novel_reps. ValueError on any other form."""
    m = _GTDB_ROW.match(genome_file)
    if m:
        return "gtdb_r232", m.group(1)
    m = _NOVEL_ROW.search(genome_file)
    if m:
        return "novel_reps", m.group(1)
    raise ValueError(f"not a genome of the clearinghouse's sylph databases: {genome_file!r}")


def _tri(v):
    return {"1": True, "0": False}.get(v)


def profile_rows(tsv, ref, lineages):
    """A profile's rows tagged: db, genome, source, self_derived (True / False / None = unchecked), gtdb_taxonomy and
    taxonomy_status (species tier: sylph detects at ANI >= 95; a novel rep stays null and lineage_unavailable,
    decision C), r232 twin status (for the split), seq_abundance, ani; ordered by
    abundance, then db and genome (sylph's row order is not stable at -t > 1). No Contig_name text. ValueError on an
    unknown path or an id missing from the reference table."""
    out = []
    for r in C.read_tsv(tsv):
        db, g = sylph_genome(r["Genome_file"])
        t = ref.get((db, g))
        if t is None:
            raise ValueError(f"{db} genome {g} of {os.path.basename(tsv)} is not in the reference table")
        tax, status = taxonomy_of(db, g, ref, lineages, twin_lineage=False)
        out.append(dict(db=db, genome=g, source=t["source"], self_derived=_tri(t["self_derived"]),
                        gtdb_taxonomy=tax, taxonomy_status=status, r232_twin_status=t.get("r232_twin_status"),
                        seq_abundance=float(r["Sequence_abundance"]), ani=float(r["Adjusted_ANI"])))
    out.sort(key=lambda x: (-x["seq_abundance"], x["db"], x["genome"]))
    return out


def query_table(rdir):
    """(table, reason): table = {(db, genome): tuple of TIE_COLUMNS values as sylph wrote them} of reads/query_joint.tsv
    when it exists and was made from the sketch both profiles recorded; else (None, why the rule is not applied)."""
    tsv, js = os.path.join(rdir, f"{QUERY_NAME}.tsv"), os.path.join(rdir, f"{QUERY_NAME}.json")
    if not (os.path.isfile(tsv) and os.path.isfile(js)):
        return None, "not applied (no query)"
    qsk = (C.read_json(js).get("sketch") or {}).get("sha256")
    for name in PROFILES:
        pj = os.path.join(rdir, f"profile_{name}.json")
        psk = (C.read_json(pj).get("sketch") or {}).get("sha256") if os.path.isfile(pj) else None
        if psk != qsk:
            return None, f"not applied (the query's sketch {qsk} is not profile_{name}'s {psk}: run reads-query)"
    table = {}
    for r in C.read_tsv(tsv):
        table[sylph_genome(r["Genome_file"])] = tuple(r[c] for c in TIE_COLUMNS)
    return table, None


def canonical_rows(rows, qt, dbs, ref, lineages):
    """The read-tie rule (TIE_RULE) on one profile's tagged rows (profile_rows): (rows, events). A row whose genome
    G ties exactly (query table qt: every TIE_COLUMNS value equal) with genomes of dbs is credited to the group's
    canonical genome (gtdb_r232 first, then the smallest id) unless that genome is G or already a row; db, genome,
    source, self_derived and lineage become the canonical genome's, seq_abundance and ani stay, sylph_pick = G.
    events: one dict per row: moved, kept_canonical (G is the group's canonical genome), canonical_present,
    no_query_row or no_tie. qt None: rows unchanged, no events."""
    if qt is None:
        return [dict(x, sylph_pick="") for x in rows], []
    groups = collections.defaultdict(list)
    for (db, g), key in qt.items():
        if db in dbs:
            groups[key].append((db, g))
    present = {(x["db"], x["genome"]) for x in rows}
    out, events = [], []
    for x in sorted(rows, key=lambda x: (-x["seq_abundance"], x["db"], x["genome"])):   # input order never matters
        me = (x["db"], x["genome"])
        key = qt.get(me)
        if key is None:
            events.append(dict(kind="no_query_row", db=me[0], genome=me[1], to_db="", to_genome="",
                               seq_abundance=x["seq_abundance"], group=""))
            out.append(dict(x, sylph_pick=""))
            continue
        group = sorted(groups[key], key=lambda d: (d[0] != "gtdb_r232", d[1]))
        if len(group) < 2:
            events.append(dict(kind="no_tie", db=me[0], genome=me[1], to_db="", to_genome="",
                               seq_abundance=x["seq_abundance"], group=""))
            out.append(dict(x, sylph_pick=""))
            continue
        canon = group[0]
        gtxt = ",".join(f"{d}:{g}" for d, g in group)
        ev = dict(db=me[0], genome=me[1], to_db=canon[0], to_genome=canon[1], seq_abundance=x["seq_abundance"],
                  group=gtxt)
        if canon == me:
            events.append(dict(ev, kind="kept_canonical"))
            out.append(dict(x, sylph_pick=""))
        elif canon in present:
            events.append(dict(ev, kind="canonical_present"))
            out.append(dict(x, sylph_pick=""))
        else:
            t = ref.get(canon)
            if t is None:
                raise ValueError(f"tie rule: {canon[0]} genome {canon[1]} is not in the reference table")
            tax, status = taxonomy_of(canon[0], canon[1], ref, lineages, twin_lineage=False)
            present.add(canon)
            events.append(dict(ev, kind="moved"))
            out.append(dict(x, db=canon[0], genome=canon[1], source=t["source"], self_derived=_tri(t["self_derived"]),
                            gtdb_taxonomy=tax, taxonomy_status=status, r232_twin_status=t.get("r232_twin_status"),
                            sylph_pick=me[1]))
    out.sort(key=lambda x: (-x["seq_abundance"], x["db"], x["genome"]))
    return out, events


def tie_block(events, n_rows, reason=None):
    """summary's record of the read-tie rule for one profile."""
    if reason:
        return dict(rule=TIE_RULE, applied=False, reason=reason)
    kinds = collections.Counter(e["kind"] for e in events)
    moved = [e for e in events if e["kind"] == "moved"]
    return dict(rule=TIE_RULE, applied=True, rows=n_rows, rows_moved=len(moved),
                share_moved_pct=round(math.fsum(e["seq_abundance"] for e in moved), 4),
                kept_canonical=kinds["kept_canonical"], canonical_present=kinds["canonical_present"],
                no_query_row=kinds["no_query_row"], no_tie=kinds["no_tie"],
                moved=[dict(sylph_pick=f"{e['db']}:{e['genome']}", credited=f"{e['to_db']}:{e['to_genome']}",
                            seq_abundance=e["seq_abundance"]) for e in moved])


def _part(rows):
    return dict(genomes=len(rows), share_pct=round(math.fsum(x["seq_abundance"] for x in rows), 3))


def _median_ani(rows):
    return float(np.median([x["ani"] for x in rows])) if rows else None


def joint_block(rows, n_pairs, databases):
    """summary.reads.joint from the joint profile's tagged rows (profile_rows)."""
    by_db = {}
    for db in databases:
        rs = [x for x in rows if x["db"] == db]
        by_db[db] = dict(_part(rs), median_ani=_median_ani(rs))
        if db == "novel_reps":
            by_db[db]["by_source"] = {s: _part([x for x in rs if x["source"] == s]) for s in NOVEL_SOURCES}
    groups = {"gtdb_r232": [x for x in rows if x["db"] == "gtdb_r232"]}
    for st, key in TWIN_SPLIT.items():
        groups[key] = [x for x in rows if x["db"] == "novel_reps" and x["r232_twin_status"] == st]
    split = {k: _part(v) for k, v in groups.items()}
    flag = {"true": True, "false": False, "unchecked": None}
    share = math.fsum(x["seq_abundance"] for x in rows)
    split_sum = math.fsum(x["seq_abundance"] for v in groups.values() for x in v)
    return dict(profile="joint", databases=list(databases), n_pairs=n_pairs, genomes=len(rows),
                share_pct=round(share, 3), median_ani=_median_ani(rows),
                unassigned_pct=round(100.0 - share, 3), by_db=by_db, r232_split=split,
                r232_split_sum_pct=round(split_sum, 3), r232_split_note=R232_SPLIT_NOTE,
                self_derived={db: {k: _part([x for x in rows if x["db"] == db and x["self_derived"] is v])
                                   for k, v in flag.items()} for db in databases},
                top=[{k: x[k] for k in ("db", "source", "genome", "self_derived", "gtdb_taxonomy", "taxonomy_status",
                                        "seq_abundance", "ani")} for x in rows[:10]])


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


def contig_taxonomy(queries, tables, refs, ref, lineages):
    """Per query (sorted): {<db>_ref, best_db, best_ani, gtdb_taxonomy, taxonomy_status}. best_db: the database whose
    best covering hit has the higher ANI (an exact tie goes to gtdb_r232); the call is that of every present table
    merged, and the taxonomy is the best reference's, cut at the call's tier (low_identity, low_coverage, no_hit:
    none)."""
    merged = merge(*tables.values())
    out = {}
    for q in sorted(queries):
        cl = call(merged.get(q))
        row = {f"{k}_ref": (refs[k].get(q) or (None, None))[1] for k in refs}
        cand = [(refs[k][q][0], k == "gtdb_r232", k) for k in refs if q in refs[k]]
        best = max(cand) if cand else None
        if best is not None and best[0] != merged[q][0]:
            raise AssertionError(f"{q}: best reference ANI {best[0]} != the call's {merged[q][0]}")
        if cl in TIER_PREFIX:
            tax, status = taxonomy_of(best[2], refs[best[2]][q][1], ref, lineages, cl)
        else:
            tax, status = None, cl
        row.update(best_db=best[2] if best else None, best_ani=best[0] if best else None, gtdb_taxonomy=tax,
                   taxonomy_status=status)
        out[q] = row
    return out


def summarize(run_dir):
    ex = C.read_json(_out(run_dir, "export.json"))
    v2 = (ex.get("export_version") or 1) >= 2
    od = _out(run_dir, "contigs")
    queries = {n: len(s) for n, _, s in C.read_fasta(os.path.join(od, "queries.fa"))}
    tables, refs = {}, {}
    for k in HIT_DBS:
        p = os.path.join(od, f"hits_{k}.tsv.gz")
        if os.path.isfile(p):
            rows = list(read_skani(p, with_ref=v2))
            tables[k] = best_hits(r[:3] for r in rows)
            if v2:
                refs[k] = best_refs(rows)
    per_db = list(tables)
    if len(tables) == 2:
        tables["clearinghouse"] = merge(tables["gtdb_r232"], tables["novel_reps"])
    res = dict(stage="clearinghouse summary", created=C.now_ct(), sample=ex["sample"],
               rule=dict(af_query_min=AF_MIN, tiers=dict(TIERS)),
               contigs=dict(n=len(queries), bp=sum(queries.values()),
                            sets=summarize_contigs(queries, tables) if tables else None,
                            pending=None if tables else "no hit tables yet (run contigs/run_skani.sh where the "
                                                        "skani databases are)"))
    prof = _out(run_dir, "reads", "profile_gtdb_r232.tsv")
    n_pairs = ex["read_pairs"]["n"]
    if not n_pairs:
        res["reads"] = dict(n_pairs=0)
    else:
        res["reads"] = (summarize_reads(prof, n_pairs) if os.path.isfile(prof)
                        else dict(n_pairs=n_pairs, pending="no sylph profile yet"))
    res["reads"]["note"] = ex["read_pairs"]["note"]
    ref = lineages = None
    if v2:                                     # landing 2: none of this is added to a version-1 export's summary
        ref_err = None
        try:
            ref, lineages = ref_table(), gtdb_lineages()
            stamps = dict(ref_table=C.file_stamp(REF_TABLE), twin_table=C.file_stamp(TWIN_TABLE),
                          gtdb_taxonomy=C.file_stamp(GTDB_R232_TAXONOMY))
        except (OSError, ValueError) as exc:
            ref_err = f"reference tables unavailable ({type(exc).__name__}: {exc})"
        res["reads"]["version"] = 2
        if n_pairs:
            res["reads"]["joint"] = (dict(n_pairs=n_pairs, pending=ref_err) if ref_err
                                     else _joint_summary(run_dir, ex, ref, lineages, stamps))
        _write_read_taxonomy(run_dir, ex, ref, lineages)
    # per-contig calls
    if tables:
        cols = ["contig", "length"] + list(tables)
        calls = {q: {k: call(t.get(q)) for k, t in tables.items()} for q in queries}
        tax = None
        if v2:
            cols += [f"{k}_ref" for k in per_db] + ["best_db", "best_ani", "gtdb_taxonomy", "taxonomy_status"]
            if ref is not None:
                try:
                    tax = contig_taxonomy(queries, {k: tables[k] for k in per_db}, refs, ref, lineages)
                except ValueError as exc:
                    tax, ref_err = None, f"mismatch: {exc}"
            if tax is not None:
                tally, bp = collections.Counter(), collections.Counter()
                for q, r in tax.items():
                    tally[r["taxonomy_status"]] += 1
                    bp[r["taxonomy_status"]] += queries[q]
                res["contigs"]["taxonomy"] = dict(databases=per_db, status=dict(tally), bp=dict(bp),
                                                  rule="the best covering reference across databases (exact ANI tie: "
                                                       "gtdb_r232), lineage cut at the call's tier")
            else:
                res["contigs"]["taxonomy"] = dict(pending=ref_err)
        C.write_tsv(_out(run_dir, "contig_calls.tsv"),
                    [dict(contig=q, length=n, **calls[q], **((tax or {}).get(q) or {})) for q, n in sorted(queries.items())],
                    cols)
    C.write_json(_out(run_dir, "summary.json"), res)
    C.log(f"summary -> {_out(run_dir, 'summary.json')}", STAGE)
    return res


def _joint_summary(run_dir, ex, ref, lineages, stamps):
    """summary.reads.joint, or {n_pairs, pending} when the joint profile is missing or not of this export's reads
    and the GTDB profile's sketch ('mismatch'), or when a row cannot be tagged ('mismatch'): never an exception that
    would block the contig summary."""
    n = ex["read_pairs"]["n"]
    rdir = _out(run_dir, "reads")
    tsv, js = os.path.join(rdir, "profile_joint.tsv"), os.path.join(rdir, "profile_joint.json")
    if not (os.path.isfile(tsv) and os.path.isfile(js)):
        return dict(n_pairs=n, pending="no joint sylph profile yet")
    meta = C.read_json(js)
    gmeta_p = os.path.join(rdir, "profile_gtdb_r232.json")
    gsk = (C.read_json(gmeta_p).get("sketch") or {}).get("sha256") if os.path.isfile(gmeta_p) else None
    if meta.get("reads_sha256") != ex.get("reads_sha256") or (meta.get("sketch") or {}).get("sha256") != gsk:
        return dict(n_pairs=n, pending="mismatch: the joint profile is not of this export's no-hit pairs and the GTDB "
                                       "profile's sketch: run reads again")
    dbs = meta.get("databases") or list(PROFILES["joint"])
    try:
        qt, why = query_table(rdir)
        rows, events = canonical_rows(profile_rows(tsv, ref, lineages), qt, dbs, ref, lineages)
    except ValueError as exc:
        return dict(n_pairs=n, pending=f"mismatch: {exc}")
    out = joint_block(rows, n, dbs)
    out["tie_rule"] = tie_block(events, len(rows), why)
    out["profile_json"] = dict(dbs=meta.get("dbs"), sketch=meta.get("sketch"), loaded=meta.get("loaded"),
                               created=meta.get("created"))
    out["tables"] = stamps
    out["note"] = ("one sylph profile of the sketch against GTDB r232 and the novel reps together (each read assigned "
                   "once across both); the keys above it are the GTDB-only profile of the same sketch: never add shares "
                   "across profiles")
    return out


READ_TAXONOMY_COLUMNS = ("profile", "db", "genome", "source", "self_derived", "gtdb_taxonomy", "taxonomy_status",
                         "seq_abundance", "ani", "sylph_pick")
TIES_COLUMNS = ("profile", "kind", "db", "genome", "to_db", "to_genome", "seq_abundance", "group")


def _write_read_taxonomy(run_dir, ex, ref, lineages):
    """reads/read_taxonomy.tsv: one row per detected genome per profile after the read-tie rule (canonical_rows;
    sylph_pick names sylph's genome when the rule credited the row to another), plus one 'unassigned' row per profile
    (taxonomy_status no_hit, the share no genome took); reads/ties.tsv: the rule's events (canonical_rows), written
    only when the query is in place. Both removed (not written) when a profile is missing or cannot be tagged, or the
    reference tables are unavailable."""
    rdir = _out(run_dir, "reads")
    path, tpath = os.path.join(rdir, "read_taxonomy.tsv"), os.path.join(rdir, "ties.tsv")
    rows, ties = [], []
    try:
        if ref is None or not ex["read_pairs"]["n"]:
            raise ValueError("nothing to tag")
        qt, _why = query_table(rdir)
        for name, dbs in PROFILES.items():
            tsv = os.path.join(rdir, f"profile_{name}.tsv")
            if not os.path.isfile(tsv):
                raise ValueError(f"no profile_{name}.tsv")
            pr, events = canonical_rows(profile_rows(tsv, ref, lineages), qt, dbs, ref, lineages)
            ties += [dict(e, profile=name) for e in events]
            for x in pr:
                row = {k: x[k] for k in READ_TAXONOMY_COLUMNS[1:]}
                row.update(profile=name, self_derived={True: "1", False: "0", None: "unchecked"}[x["self_derived"]])
                rows.append(row)
            rows.append(dict(profile=name, db="", genome="unassigned", source="", self_derived="", gtdb_taxonomy="",
                             taxonomy_status="no_hit",
                             seq_abundance=round(100.0 - math.fsum(x["seq_abundance"] for x in pr), 4), ani="",
                             sylph_pick=""))
    except ValueError:
        for p in (path, tpath):
            if os.path.isfile(p):
                os.remove(p)
        return None
    C.write_tsv(path, rows, READ_TAXONOMY_COLUMNS)
    if qt is not None:
        C.write_tsv(tpath, ties, TIES_COLUMNS)
    elif os.path.isfile(tpath):
        os.remove(tpath)
    return path


def local(run_dir, sylph_db=SYLPH_DB, threads=8, clusters_subdir="clusters", novel_db=SYLPH_NOVEL_DB, hits_from=None):
    """What runs on FM (the driver's clearinghouse stage): export, the skani tables from hits_from when given (a no-op
    when the run's own tables qualify; a refusal stops here, before the reads), the reads profiles, and the summary.
    The databases and reference tables the reads need (reads_inputs_missing, for the export's version, when it has
    no-hit pairs) are checked once the fragment table is read, before the export writes anything: a missing one
    leaves the run's clearinghouse/ as it was. The contig search needs the skani databases on poplar:
    contigs/run_skani.sh there, then `summarize` again."""
    def preflight(version, nh):
        missing = reads_inputs_missing(version, sylph_db, novel_db) if nh["pairs"] else []
        if missing:
            raise FileNotFoundError(f"clearinghouse local (export version {version}) needs {missing}; nothing "
                                    "exported or changed")
    export(run_dir, clusters_subdir, preflight=preflight)
    if hits_from:
        if hits_in_place(run_dir):
            C.log(f"--hits-from {hits_from}: the run's own hit tables already qualify; nothing imported", STAGE)
        else:
            import_hits(run_dir, hits_from)
    reads(run_dir, sylph_db, threads, novel_db)
    return summarize(run_dir)


NOVEL_HELP = "sylph database of the novel representatives (the joint profile's second database; always profiled)"
SUBDIR_HELP = ("the run's subdirectory holding fragment_clusters.parquet (default clusters; the driver passes greedy, the "
               "greedy stage's); pool.npz and the query FASTAs are read from clusters/work either way")
HITS_FROM_HELP = ("after the export, import skani tables of the same queries from DIR (a shadow's "
                  "<shadow>/clearinghouse/contigs or hits_saved/<S>; import_hits' checks); nothing when the run's own "
                  "tables qualify")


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
    ih = sp.add_parser("import-hits", help="copy skani tables made from this run's queries (import_hits' checks)")
    ih.add_argument("--run-dir", required=True)
    ih.add_argument("--from", dest="hits_from", required=True)
    ih.set_defaults(fn=lambda a: import_hits(a.run_dir, a.hits_from))
    r = sp.add_parser("reads")
    r.add_argument("--run-dir", required=True)
    r.add_argument("--sylph-db", required=True)
    r.add_argument("--novel-db", default=SYLPH_NOVEL_DB, help=NOVEL_HELP)
    r.add_argument("--threads", type=int, default=8)
    r.set_defaults(fn=lambda a: reads(a.run_dir, a.sylph_db, a.threads, a.novel_db))
    rq = sp.add_parser("reads-query", help="add the read-tie rule's sylph query to a run whose profiles exist (same "
                                           "sketch, checked); then run summarize")
    rq.add_argument("--run-dir", required=True)
    rq.add_argument("--sylph-db", default=SYLPH_DB)
    rq.add_argument("--novel-db", default=SYLPH_NOVEL_DB, help=NOVEL_HELP)
    rq.add_argument("--threads", type=int, default=8)
    rq.set_defaults(fn=lambda a: reads_query(a.run_dir, a.sylph_db, a.threads, a.novel_db))
    lo = sp.add_parser("local", help="export + reads + summarize (what runs on FM; the driver's stage)")
    lo.add_argument("--run-dir", required=True)
    lo.add_argument("--sylph-db", default=SYLPH_DB)
    lo.add_argument("--novel-db", default=SYLPH_NOVEL_DB, help=NOVEL_HELP)
    lo.add_argument("--threads", type=int, default=8)
    lo.add_argument("--clusters-subdir", default="clusters", help=SUBDIR_HELP)
    lo.add_argument("--hits-from", default=None, help=HITS_FROM_HELP)
    lo.set_defaults(fn=lambda a: local(a.run_dir, a.sylph_db, a.threads, a.clusters_subdir, a.novel_db, a.hits_from))
    s = sp.add_parser("summarize")
    s.add_argument("--run-dir", required=True)
    s.set_defaults(fn=lambda a: summarize(a.run_dir))
