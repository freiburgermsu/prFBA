"""MAGs with no reference even in the clearinghouse, and a database of their own annotations
(Andrew, 2026-12-06: "yes, if constructed MAGs have no reference genomes in even the expansive
clearinghouse database, use their own annotations to create a new database and then report how
many of these such MAGs exist"). The rule was declared before any hit: analysis/novel_mags/RULE.md.

  python -m mag_pipeline novel-db collect  --stage iter0|final [--root R] [--out O]
  python -m mag_pipeline novel-db search   --stage S --db gtdb_r232[=PATH] [--db novel_reps[=PATH]]
  python -m mag_pipeline novel-db provenance --stage S         # are the hit genomes our own reads?
  python -m mag_pipeline novel-db classify --stage S
  python -m mag_pipeline novel-db annotate --stage S          # C and B-self: Prodigal; proteins missing from
                                                              # rast_functions.tsv need --allow-public-server
  python -m mag_pipeline novel-db build    --stage S          # genomes, skani DB, species clusters

collect: step 1's abstained MAGs of each sample (iteration 0, or each <S>.<tag> run's final
iteration once its lane status reads DONE, which the lane writes only after gate-check 'applied').
search: step 1's skani command against the clearinghouse databases, cached by the query FASTA's
sha256. classify: classes A (a qualifying hit with a BV-BRC PATRIC genome), B (qualifying hits,
none with one) and C (no qualifying hit: ANI >= 83 with AF_query >= 15 in neither database).
Amendment 2 (RULE.md, 12:32 PM CST): genomes binned from the 39 salterns runs themselves are not
references; provenance looks each qualifying-hit genome up (provenance.tsv), and classify writes
both readings: class_declared (every hit counts: A/B/C) and class (self-derived hits set aside:
A/B/B-self/C). annotate: C and B-self; build: class C (the declared reading) until Andrew decides.
Writes only under --out (default runs/novel_mag_db).
"""
import collections
import concurrent.futures as cf
import hashlib
import json
import os
import re
import shutil
import sys

from . import common as C

STAGE = "novel-db"
PKG = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(PKG, "runs", "salterns_all")
OUT = os.path.join(PKG, "runs", "novel_mag_db")
TAG = "combined_031"
DBS = {"gtdb_r232": os.path.join(C.DOCS, "gtdbtk_data", "release232", "skani", "database"),
       "novel_reps": "/mnt/warm/clearinghouse_db/novel_reps_skani"}
DB_SIZES = {"novel_reps": {"markers.bin": 2241892749, "sketches.db": 25070462147, "index.db": 8286796}}
ANI_MIN, AF_MIN = 83.0, 15.0                       # step 1's abstention test (refs.AF_SELECT_MIN, t_family)
CH_ANI, CH_AF = 80.0, 50.0                         # clearinghouse.py's contig rule (reported only)
TIERS = (("species", 95.0), ("genus", 85.0), ("family", 83.0))
TOPK = 100
PRODIGAL = os.environ.get("MAGP_PRODIGAL", os.path.join(C.ROLLOUT_LOCAL, "envs", "checkm2", "bin", "prodigal"))
#: GTDB-Tk summaries of the database members themselves (user_genome = genome_id), run on
#: db/fna/*.fna. Never the reassembly_2026 summaries: that is a different binning run, and the same
#: bin name is a different bin there (R2A_B_D1 maxbin2.Bin.022: 3.83 vs 3.49 Mbp; the genome its
#: GTDB-Tk row names is hit by our maxbin2.Bin.027 instead; checked 2026-12-07).
GTDBTK_SUBDIR = "gtdbtk"
NUMERIC_GID = re.compile(r"^\d+\.\d+$")
SOURCE = "MAG self-annotation (RASTtk)"
#: which RASTtk step named each protein (protein_md5, stage, source), written with the local RASTtk names of
#: 2026-12-24 (Andrew, 12-24 2:55 PM CST: "yes, definitely use the new names for the MAGs"; the question was to replace
#: the old names with those of the weaker k-mer step marked). rast_service.json says how the table was made.
RAST_STAGE_TSV = "rast_functions_stage.tsv"
#: RASTtk's older k-mer set (annotate_proteins_kmer_v1, FIGfam k-mers): it only fills proteins the kmer_v2 step left
#: blank, the weakest step that names any of these proteins. Its names are used, and every feature named by it carries
#: WEAK_FUNCTION_WARNING, so an analysis can leave them out.
WEAK_STAGES = frozenset({"kmer_v1"})
WEAK_FUNCTION_WARNING = ("function_stage:kmer_v1: named only by RASTtk's older k-mer set (annotate_proteins_kmer_v1), "
                         "the weaker step; leave it out to use the stronger names only")
#: annotate sends every protein missing from rast_functions.tsv to SEED's public server: unpublished MAG proteins
#: (2026-12-22: 87,974 of them had gone there). It refuses unless asked; name new proteins with the local RASTtk.
PUBLIC_RAST_URL = "https://tutorial.theseed.org/services/genome_annotation"

Q_COLS = ("stage", "sample", "mag", "run_dir", "iteration", "fasta", "sha256", "bp", "n_contigs",
          "keep", "hq", "checkm2_completeness", "checkm2_contamination")
CLASS_COLS = Q_COLS + ("class", "class_declared", "n_qualifying", "n_qualifying_independent",
                       "best_db", "best_ref", "best_ani", "best_af_query",
                       "best_af_ref", "best_tier", "best_self_derived", "bvbrc_genome_id", "ch_rule_hit",
                       "best_any_db", "best_any_ref", "best_any_ani", "best_any_af_query")
PROV_COLS = ("ref", "self_derived", "how", "biosample", "organism", "matched", "cited")
#: the 39 salterns runs and BioSamples (Amendment 2): manifest of the reassembly
SALTERNS_MANIFEST = os.path.join(C.DOCS, "salterns", "reassembly_2026", "manifest.tsv")
SELF_ARCHIVES = ("kbasemag.Salterns.",)
UA = {"User-Agent": "prFBA-research-client/1.0"}
# SPIRE v1 genome metadata (genome_id -> derived_from_sample, a BioSample); a local copy from the
# wetland db_membership work (spire.embl.de download), read only.
SPIRE_META = os.path.join(C.DOCS, "MicrobiomeNotebooks", "wetland", "db_membership", "cache",
                          "spire_v1_genome_metadata.tsv.gz")


def _p(out, *a):
    return os.path.join(os.path.abspath(out), *a)


# ------------------------------------------------------------------------------- collect
def _samples(root):
    return sorted(s for s in os.listdir(root)
                  if "." not in s and os.path.exists(os.path.join(root, s, "iter0", "step1.json")))


def _last_iter(run_dir):
    ks = [int(d[4:]) for d in os.listdir(run_dir) if re.fullmatch(r"iter\d+", d)]
    return max(ks)


def collect(stage, root=ROOT, out=OUT, tag=TAG):
    """The abstained MAGs of one stage -> <out>/<stage>/queries.tsv. 'final' takes only samples
    whose <S>.<tag> lane status is DONE; the others are listed in pending.txt."""
    rows, pending = [], []
    for s in _samples(root):
        if stage == "iter0":
            rd, k = os.path.join(root, s), 0
            step1 = C.read_json(os.path.join(rd, "iter0", "step1.json"))
            ab = step1["abstained"]
            bins = os.path.join(rd, "iter0", "bins")
            qc = {r["mag"]: r for r in C.read_tsv(os.path.join(rd, "iter0", "qc", "qc.tsv"))}
            q = lambda m: (qc[m]["keep"], qc[m]["hq"], qc[m]["checkm2_completeness"],     # noqa: E731
                           qc[m]["checkm2_contamination"])
        elif stage == "final":
            rd = os.path.join(root, f"{s}.{tag}")
            st = os.path.join(root, "status", f"{s}.refine.{tag}")
            if not (os.path.exists(st) and open(st).read().startswith("DONE")):
                pending.append(s)
                continue
            k = _last_iter(rd)
            man = C.read_json(os.path.join(rd, "final", "manifest.json"))
            ab = sorted(m for m, e in man.items() if not m.startswith("_") and e.get("status") == "abstained")
            bins = os.path.join(rd, "final", "bins")
            rs = {r["mag"]: r for r in C.read_tsv(os.path.join(rd, "final", "refine_summary.tsv"))}
            q = lambda m: (rs[m]["keep_final"], rs[m]["hq_final"], rs[m]["checkm2_completeness_final"],  # noqa: E731
                           rs[m]["checkm2_contamination_final"])
        else:
            raise ValueError(f"stage {stage!r}: iter0 or final")
        for m in ab:
            fa = os.path.join(bins, f"{m}.fa")
            lens = C.fasta_lengths(fa)
            keep, hq, comp, cont = q(m)
            rows.append(dict(stage=stage, sample=s, mag=m, run_dir=rd, iteration=k, fasta=fa,
                             sha256=C.sha256_file(fa), bp=sum(lens.values()), n_contigs=len(lens),
                             keep=keep, hq=hq, checkm2_completeness=comp, checkm2_contamination=cont))
    d = _p(out, stage)
    os.makedirs(d, exist_ok=True)
    C.write_tsv(os.path.join(d, "queries.tsv"), rows, Q_COLS)
    with C.atomic_open(os.path.join(d, "pending.txt")) as fh:
        fh.write("".join(f"{s}\n" for s in pending))
    C.log(f"{stage}: {len(rows)} abstained MAGs in {len({r['sample'] for r in rows})} samples"
          + (f"; {len(pending)} samples pending" if pending else ""), STAGE)
    return rows


def collect_adopted(out, root=None, rows=None, check=True):
    """The abstained MAGs of the adopted runs (adopted.runs: the cut-over table, 38 salterns_rf/<S>.rf_merged and
    production's SF2_C_D1.combined_031), as stage 'final' -> <out>/final/queries.tsv (Q_COLS) and
    <out>/final/adopted.json. adopted.verify must pass first (check=False only in tests): the table's lane status
    files do not exist in salterns_rf, and the pinned fingerprints stand in for them. Per run: the 'abstained'
    entries of final/manifest.json, their FASTAs in final/bins, keep / hq / CheckM2 from final/refine_summary.tsv
    (columns _final), the last iteration. Nothing is written into the runs and no status file anywhere. The default
    out (runs/novel_mag_db, the 12-08 record) is refused: analysis/novel_db_adopted_2026-12-30/PLAN.md."""
    from . import adopted as AD
    out = os.path.abspath(out)
    if out == os.path.abspath(OUT):
        raise ValueError(f"collect_adopted writes a new database folder, never {OUT} (the 12-08 record): pass --out")
    root = AD.PKG if root is None else root
    checked = AD.verify(root, rows) if check else None
    runs = AD.runs(root, rows)
    out_rows = []
    for s in sorted(runs):
        rd = runs[s]
        k = _last_iter(rd)
        man = C.read_json(os.path.join(rd, "final", "manifest.json"))
        ab = sorted(m for m, e in man.items() if not m.startswith("_") and e.get("status") == "abstained")
        bins = os.path.join(rd, "final", "bins")
        rs = {r["mag"]: r for r in C.read_tsv(os.path.join(rd, "final", "refine_summary.tsv"))}
        for m in ab:
            if m not in rs:
                raise ValueError(f"{rd}: abstained MAG {m} has no final/refine_summary.tsv row")
            fa = os.path.join(bins, f"{m}.fa")
            lens = C.fasta_lengths(fa)
            r = rs[m]
            out_rows.append(dict(stage="final", sample=s, mag=m, run_dir=rd, iteration=k, fasta=fa,
                                 sha256=C.sha256_file(fa), bp=sum(lens.values()), n_contigs=len(lens),
                                 keep=r["keep_final"], hq=r["hq_final"],
                                 checkm2_completeness=r["checkm2_completeness_final"],
                                 checkm2_contamination=r["checkm2_contamination_final"]))
    d = _p(out, "final")
    os.makedirs(d, exist_ok=True)
    C.write_tsv(os.path.join(d, "queries.tsv"), out_rows, Q_COLS)
    with C.atomic_open(os.path.join(d, "pending.txt")) as fh:
        fh.write("")
    C.write_json(os.path.join(d, "adopted.json"), dict(
        source="adopted runs (mag_pipeline/adopted.py)", plan="analysis/novel_db_adopted_2026-12-30/PLAN.md",
        verify=checked, runs={s: runs[s] for s in sorted(runs)}, n_queries=len(out_rows), created=C.now_ct()))
    C.log(f"final (adopted runs): {len(out_rows)} abstained MAGs in {len({r['sample'] for r in out_rows})} samples",
          STAGE)
    return out_rows


# -------------------------------------------------------------------------------- search
def _check_db(name, path):
    for f, n in DB_SIZES.get(name, {}).items():
        got = os.path.getsize(os.path.join(path, f)) if os.path.exists(os.path.join(path, f)) else None
        if got != n:
            raise RuntimeError(f"{name}: {f} is {got} bytes, expected {n} (copy incomplete?)")
    if not os.path.exists(os.path.join(path, "sketches.db")):
        raise RuntimeError(f"{name}: no skani database at {path}")


def search(stage, dbs, out=OUT, threads=8):
    """skani search of the stage's queries not yet in each database's cache (search_cache/<db>/<sha>.tsv,
    the header plus that query's rows; header only = no hit)."""
    qs = C.read_tsv(_p(out, stage, "queries.tsv"))
    shas = {}
    for r in qs:
        shas.setdefault(r["sha256"], r["fasta"])
    qdir = _p(out, "query_fasta")
    os.makedirs(qdir, exist_ok=True)
    for sha, fa in shas.items():                   # stable query names: <sha>.fa (a copy: bins change)
        dst = os.path.join(qdir, f"{sha}.fa")
        if not os.path.exists(dst):
            shutil.copyfile(fa, dst + ".tmp")
            if C.sha256_file(dst + ".tmp") != sha:
                raise RuntimeError(f"{fa} changed while it was copied")
            os.replace(dst + ".tmp", dst)
    for name, path in dbs.items():
        _check_db(name, path)
        cache = _p(out, "search_cache", name)
        os.makedirs(cache, exist_ok=True)
        todo = sorted(s for s in shas if not os.path.exists(os.path.join(cache, f"{s}.tsv")))
        C.log(f"{name}: {len(shas) - len(todo)} cached, {len(todo)} to search", STAGE)
        if not todo:
            continue
        work = _p(out, "work", f"{stage}.{name}")
        os.makedirs(work, exist_ok=True)
        lst = os.path.join(work, "queries.txt")
        with C.atomic_open(lst) as fh:
            fh.write("".join(os.path.join(qdir, f"{s}.fa") + "\n" for s in todo))
        raw = os.path.join(work, "skani.tsv")
        # --no-marker-index: skani loads a lossy marker index for > 100 query files (its help:
        # "load index if > 100 query files"), which loses hits (MicrobiomeNotebooks wetland
        # kbdl_skani_sweep.py, measured 2026-11-17). Step 1 searches one sample's MAGs per call
        # (<= 90 here), i.e. brute force; this keeps every call brute force too.
        C.run([C.SKANI, "search", "-d", path, "--ql", lst, "-o", raw, "-t", str(threads),
               "-n", str(TOPK), "--min-af", "0", "--no-marker-index"],
              log_path=os.path.join(work, "skani.log"), stage=STAGE)
        with open(raw) as fh:
            header = fh.readline()
            by = collections.defaultdict(list)
            for line in fh:
                q = line.split("\t")[1]
                by[os.path.basename(q)[:-3]].append(line)
        for s in todo:
            with C.atomic_open(os.path.join(cache, f"{s}.tsv")) as fh:
                fh.write(header + "".join(by.get(s, [])))
        C.write_json(os.path.join(cache, f"{stage}.search.json"),
                     dict(db=name, path=path, n_queries=len(todo), n_with_hits=len(by), created=C.now_ct(),
                          command=f"skani search -d {path} --ql <list> -o <tsv> -t {threads} -n {TOPK} --min-af 0 --no-marker-index",
                          skani=C.tool_version(C.SKANI, "--version")))


# ------------------------------------------------------------------------------ classify
def _ref_id(ref_file):
    base = os.path.basename(ref_file)
    m = re.search(r"(GC[AF]_\d{9}\.\d+)", base)
    return m.group(1) if m else re.sub(r"(_genomic)?\.(fa|fna|fasta)(\.gz)?$", "", base)


def tier(ani):
    for t, x in TIERS:
        if ani >= x:
            return t
    return "below"


def qualifying(hits):
    return sorted((h for h in hits if h[2] >= ANI_MIN and h[3] >= AF_MIN), key=lambda h: (-h[2], -h[3]))


def classify_hits(hits, amap, self_refs=frozenset()):
    """hits: [(db, ref_id, ani, af_query, af_ref)] -> (class, qualifying hits sorted best first,
    BV-BRC genome id of the best resolvable qualifying hit or ''). Hits to refs in self_refs
    (self-derived, Amendment 2) are set aside: a MAG whose only qualifying hits are self-derived
    is 'B-self'. With the default empty set this is the rule as declared (A/B/C)."""
    allq = qualifying(hits)
    qual = [h for h in allq if h[1] not in self_refs]
    if not allq:
        return "C", allq, ""
    if not qual:
        return "B-self", allq, ""
    for db, ref, *_ in qual:
        if re.match(r"^GC[AF]_\d{9}\.\d+$", ref):        # any database (RULE amendment 1): step 1's map
            gid = (amap.get(ref) or {}).get("bvbrc_genome_id") or ""
        else:
            gid = ref if NUMERIC_GID.match(ref) else ""
        if gid:
            return "A", qual, gid
    return "B", qual, ""


#: KBDL genome ids that are accessions on their own; any other member keeps its archive as a prefix
GLOBAL_ID = re.compile(r"^(GC[AF]_\d{9}\.\d+|SAM[NED][A-Z]?\d+|MGYG\d+|spire_mag_\d+|\d+\.\d+)$")


def full_ref_id(query_file):
    """'<archive>/<member path>' of a full-search row -> a collision-free genome id: the accession
    (GCA/GCF, SAMN/SAMEA, MGYG, spire_mag_N, BV-BRC numeric) when the member name is one, else
    '<archive>/<member stem>' (wetland, GROW, kbasemag, Ga... bins share names across archives)."""
    archive, _, member = query_file.partition("/")
    rid = _ref_id(member)
    return rid if GLOBAL_ID.match(rid) else f"{archive}/{rid}"


def ingest_full(full_out, manifest, out=OUT, name="clearinghouse_all"):
    """The full search's rows (full_out/hits/*.tsv: MAG database as Ref_file, clearinghouse genome as
    Query_file) -> search_cache/<name>/<MAG sha>.tsv in the orientation of the other databases
    (Ref_file = genome id, Query_file = MAG, Align_fraction_query = the MAG's aligned fraction;
    skani is symmetric, RESULT.md), one row per (MAG, genome) with the highest ANI; refs_archive.tsv
    maps each genome id to its archive (provenance). Every MAG of the manifest gets a file, empty
    or not, so 'no hit' is explicit. Returns counts."""
    import glob
    sha_of = {r["ref_file"]: r["sha256"] for r in C.read_tsv(manifest)}
    best, arch, n_rows, files = {}, {}, 0, 0
    for f in sorted(glob.glob(os.path.join(full_out, "hits", "*.tsv"))):
        files += 1
        for r in C.read_tsv(f):
            n_rows += 1
            sha = sha_of[r["Ref_file"]]
            gid = full_ref_id(r["Query_file"])
            arch.setdefault(gid, r["Query_file"].split("/", 1)[0])
            row = {"Ref_file": gid, "Query_file": sha, "ANI": r["ANI"],
                   "Align_fraction_ref": r["Align_fraction_query"], "Align_fraction_query": r["Align_fraction_ref"],
                   "Ref_name": r["Query_name"], "Query_name": r["Ref_name"], "source_file": r["Query_file"]}
            k = (sha, gid)
            if k not in best or float(row["ANI"]) > float(best[k]["ANI"]):
                best[k] = row
    d = _p(out, "search_cache", name)
    os.makedirs(d, exist_ok=True)
    by = collections.defaultdict(list)
    for (sha, _), row in best.items():
        by[sha].append(row)
    cols = ("Ref_file", "Query_file", "ANI", "Align_fraction_ref", "Align_fraction_query", "Ref_name",
            "Query_name", "source_file")
    for sha in set(sha_of.values()):
        C.write_tsv(os.path.join(d, f"{sha}.tsv"), sorted(by.get(sha, []), key=lambda r: -float(r["ANI"])), cols)
    C.write_tsv(_p(out, "refs_archive.tsv"), ({"ref": k, "archive": v} for k, v in sorted(arch.items())),
                ("ref", "archive"))
    rec = dict(full_out=full_out, manifest=manifest, hit_files=files, rows=n_rows, pairs=len(best),
               mags_with_rows=len(by), genomes=len(arch), created=C.now_ct())
    C.write_json(_p(out, f"ingest_{name}.json"), rec)
    return rec


#: caches whose Ref_file is already a full_ref_id (ingest_full; search_keep)
CH_CACHES = ("clearinghouse_all", "clearinghouse_keep")
KEEP_CACHE = "clearinghouse_keep"
KEEP_COLS = ("Ref_file", "Query_file", "ANI", "Align_fraction_ref", "Align_fraction_query", "Ref_name",
             "Query_name", "source_file")


def keep_rows(raw_tsv, archive_names):
    """skani search rows (Ref_file = <keep>/<object id>/<member>[.gz], Query_file = <sha>.fa) -> {sha: [row]}
    with Ref_file = full_ref_id('<archive name>/<member>') (ingest_full's ids) and one row per (sha, id),
    the highest ANI. The MAG is the query here, so Align_fraction_query is already the MAG's."""
    best = {}
    for r in C.read_tsv(raw_tsv):
        oid = os.path.basename(os.path.dirname(r["Ref_file"]))
        member = os.path.basename(r["Ref_file"])
        member = member[:-3] if member.endswith(".gz") else member
        src = f"{archive_names[oid]}/{member}"
        gid, sha = full_ref_id(src), os.path.basename(r["Query_file"])[:-3]
        row = {"Ref_file": gid, "Query_file": sha, "ANI": r["ANI"], "Align_fraction_ref": r["Align_fraction_ref"],
               "Align_fraction_query": r["Align_fraction_query"], "Ref_name": r["Ref_name"],
               "Query_name": r["Query_name"], "source_file": src}
        k = (sha, gid)
        if k not in best or float(row["ANI"]) > float(best[k]["ANI"]):
            best[k] = row
    by = collections.defaultdict(list)
    for (sha, _), row in best.items():
        by[sha].append(row)
    return {k: sorted(v, key=lambda r: -float(r["ANI"])) for k, v in by.items()}


def search_keep(stage, keep_db, archives, out=OUT, threads=8):
    """RULE.md amendment 2, item 3: every query of the stage (an identical iteration-0 bin is the control)
    against a skani database of the full search's kept genomes (out/keep/<object id>/<member>.gz: each
    clearinghouse genome that gave any row against the 1,394 iteration-0 MAGs). No top-n cap (-n above the
    database size), so an independent hit cannot fall behind self-derived ones; brute force
    (--no-marker-index). Writes search_cache/clearinghouse_keep/<sha>.tsv for every query (empty = no hit)
    and checks that every hit id is in refs_archive.tsv (ingest_full's ids)."""
    if not os.path.exists(os.path.join(keep_db, "sketches.db")):
        raise RuntimeError(f"no skani database at {keep_db}")
    names = {r["object_id"]: r["name"] for r in C.read_tsv(archives)}
    shas = sorted({r["sha256"] for r in C.read_tsv(_p(out, stage, "queries.tsv"))})
    qdir = _p(out, "query_fasta")
    miss = [s for s in shas if not os.path.exists(os.path.join(qdir, f"{s}.fa"))]
    if miss:
        raise RuntimeError(f"{len(miss)} queries have no query_fasta copy: run `novel-db search` for the stage first")
    work = _p(out, "work", f"{stage}.{KEEP_CACHE}")
    os.makedirs(work, exist_ok=True)
    lst = os.path.join(work, "queries.txt")
    with C.atomic_open(lst) as fh:
        fh.write("".join(os.path.join(qdir, f"{s}.fa") + "\n" for s in shas))
    raw = os.path.join(work, "skani.tsv")
    cmd = [C.SKANI, "search", "-d", keep_db, "--ql", lst, "-o", raw, "-t", str(threads), "-n", "10000000",
           "--min-af", "0", "--no-marker-index"]
    C.run(cmd, log_path=os.path.join(work, "skani.log"), stage=STAGE)
    by = keep_rows(raw, names)
    known = {r["ref"] for r in C.read_tsv(_p(out, "refs_archive.tsv"))}
    unknown = sorted({r["Ref_file"] for v in by.values() for r in v} - known)
    if unknown:
        raise RuntimeError(f"{len(unknown)} kept-genome ids are not in refs_archive.tsv (e.g. {unknown[:3]})")
    cache = _p(out, "search_cache", KEEP_CACHE)
    os.makedirs(cache, exist_ok=True)
    for s in shas:
        C.write_tsv(os.path.join(cache, f"{s}.tsv"), by.get(s, []), KEEP_COLS)
    rec = dict(stage=stage, db=keep_db, archives=archives, n_queries=len(shas), n_with_hits=len(by),
               ids=len({r["Ref_file"] for v in by.values() for r in v}), created=C.now_ct(),
               command=" ".join(cmd[1:]).replace(lst, "<list>").replace(raw, "<tsv>"),
               skani=C.tool_version(C.SKANI, "--version"))
    C.write_json(os.path.join(cache, f"{stage}.search.json"), rec)
    return rec


BARE_MAX_BP = 15_000_000   # RULE.md amendment 2, item 2: a bare FASTA above this is a metagenome assembly


def _fasta_bp(path):
    """Sequence length of a FASTA file, gzip or not, also gzip of gzip (a kept bare .fna.gz)."""
    import gzip
    import io
    with open(path, "rb") as fh:
        data = fh.read()
    while data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    return sum(len(line.strip()) for line in io.BytesIO(data) if not line.startswith(b">"))


def screen_bare_fasta(full_out, out=OUT, max_bp=BARE_MAX_BP, bp_tsv=None):
    """Every bare-FASTA object of the full search that gave rows: its genome id, archive and exact
    length from the kept copy (out/keep/<object id>/), or from bp_tsv (object_id, file, bp: the same
    count made where the kept copy lives); above max_bp it is a metagenome assembly and its hits do
    not count (RULE amendment 2, item 2). Writes refs_excluded.tsv; returns counts."""
    import glob
    rows, given = [], ({r["object_id"]: int(r["bp"]) for r in C.read_tsv(bp_tsv)} if bp_tsv else {})
    for f in sorted(glob.glob(os.path.join(full_out, "done", "*.json"))):
        d = json.load(open(f))
        if d.get("kind") != "bare_fasta" or not d.get("hit_rows"):
            continue
        if d["object_id"] in given:
            bp = given[d["object_id"]]
        else:
            kept = sorted(glob.glob(os.path.join(full_out, "keep", d["object_id"], "*")))
            if len(kept) != 1:
                raise RuntimeError(f"{d['name']}: {len(kept)} kept files for a bare FASTA with rows")
            bp = _fasta_bp(kept[0])
        hp = os.path.join(full_out, "hits", f"{d['object_id']}.tsv")
        qf = {r["Query_file"] for r in C.read_tsv(hp)}
        if len(qf) != 1:
            raise RuntimeError(f"{d['name']}: {len(qf)} query files in its hit rows")
        rows.append(dict(ref=full_ref_id(qf.pop()), archive=d["name"], kind="bare_fasta", bp=bp,
                         excluded=int(bp > max_bp), reason=(f"metagenome assembly (> {max_bp / 1e6:g} Mbp)"
                                                            if bp > max_bp else "")))
    C.write_tsv(_p(out, "refs_excluded.tsv"), rows, ("ref", "archive", "kind", "bp", "excluded", "reason"))
    return dict(bare_fasta_with_rows=len(rows), excluded=sum(r["excluded"] for r in rows),
                max_bp=max(([r["bp"] for r in rows]) or [0]))


def excluded_refs(out=OUT):
    p = _p(out, "refs_excluded.tsv")
    return frozenset(r["ref"] for r in C.read_tsv(p) if r["excluded"] == "1") if os.path.exists(p) else frozenset()


def read_extra(spec):
    """'NAME=FILE' -> (NAME, frozenset of the sha256 values listed in FILE, one per line or a 'sha256' column); None
    -> None. The extra database is read only for those queries (Q1 rebuild: the full clearinghouse search of 2026-12-31
    searched exactly these FASTAs, so its rows are direct hits for them and for no other query)."""
    if not spec:
        return None
    name, _, path = spec.partition("=")
    if not name or not path:
        raise ValueError(f"--extra-db wants NAME=FILE, got {spec!r}")
    with open(path) as fh:
        lines = [x.strip() for x in fh if x.strip()]
    if lines and ("\t" in lines[0] or lines[0] == "sha256"):
        lines = [r["sha256"] for r in C.read_tsv(path)]
    shas = frozenset(lines)
    if not shas or any(not re.fullmatch(r"[0-9a-f]{64}", x) for x in shas):
        raise ValueError(f"{path}: not a list of sha256 values")
    return name, shas


def _hits(out, sha, dbs, extra=None):
    """Hits of one query against each database's cache; extra = (name, shas) adds that cache for the listed
    queries only (its file must exist for each of them)."""
    hits = []
    if extra is not None and sha in extra[1]:
        dbs = list(dbs) + [extra[0]]
    for name in dbs:
        p = _p(out, "search_cache", name, f"{sha}.tsv")
        if not os.path.exists(p):
            raise RuntimeError(f"{sha}: not searched against {name}")
        for r in C.read_tsv(p):
            rid = r["Ref_file"] if name in CH_CACHES else _ref_id(r["Ref_file"])   # full_ref_id ids already
            hits.append((name, rid, float(r["ANI"]), float(r["Align_fraction_query"]),
                         float(r["Align_fraction_ref"])))
    return hits


def salterns_ids(path=SALTERNS_MANIFEST):
    """{SRR run or SAMN BioSample: sample} of the 39 salterns metagenomes."""
    out = {}
    for r in C.read_tsv(path):
        out[r["srr"]] = r["sample"]
        out[r["biosample"]] = r["sample"]
    return out


def read_provenance(out=OUT):
    p = _p(out, "provenance.tsv")
    return {r["ref"]: r for r in C.read_tsv(p)} if os.path.exists(p) else {}


def self_refs(prov):
    return frozenset(k for k, v in prov.items() if v["self_derived"] == "1")


def _get(url, tries=4):
    import time
    import urllib.request
    err = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
                return r.read().decode()
        except Exception as exc:  # noqa: BLE001
            err = exc
            if getattr(exc, "code", None) == 404:
                break
            time.sleep(2 + 3 * k)
    raise err


def biosample_record(bs):
    """Text of a BioSample record: ENA's XML, else NCBI's."""
    try:
        return _get(f"https://www.ebi.ac.uk/ena/browser/api/xml/{bs}"), "ena"
    except Exception:  # noqa: BLE001
        return _get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id={bs}"), "ncbi"


def assembly_biosample(acc):
    """(BioSample accession, organism) of an INSDC assembly accession (NCBI assembly esummary)."""
    import time
    ids = json.loads(_get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=assembly&term="
                          f"{acc}&retmode=json"))["esearchresult"]["idlist"]
    time.sleep(0.4)
    if not ids:
        return "", ""
    d = json.loads(_get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=assembly&id="
                        f"{ids[0]}&retmode=json"))["result"]
    r = d[d["uids"][0]]
    time.sleep(0.4)
    return r.get("biosampleaccn", ""), r.get("organism", "")


_SPIRE = {}


def spire_sample(gid, path=None):
    """BioSample a SPIRE MAG was binned from (SPIRE metadata column derived_from_sample)."""
    import gzip
    if not _SPIRE:
        with gzip.open(path or SPIRE_META, "rt") as fh:
            cols = fh.readline().rstrip("\n").split("\t")
            gi, si = cols.index("genome_id"), cols.index("derived_from_sample")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                _SPIRE[f[gi]] = f[si]
    return _SPIRE.get(gid, "")


def mgnify_sample(gid):
    """(ENA sample accession, PATRIC genome id) of an MGnify genome (MGnify API)."""
    a = json.loads(_get(f"https://www.ebi.ac.uk/metagenomics/api/v1/genomes/{gid}"))["data"]["attributes"]
    return a.get("ena-sample-accession") or a.get("ncbi-sample-accession") or "", \
        a.get("patric-genome-accession") or ""


def cited_ids(text, own=""):
    return set(re.findall(r"\b(?:SRR|ERR|DRR)\d+\b|\bSAM[NED][A-Z]?\d+\b", text)) - {own}


def provenance_of(ref, ours, archive=""):
    """One provenance row (PROV_COLS) for a hit genome id: self-derived if its KBDL archive is an
    earlier salterns binning, or if its BioSample record cites one of the 39 runs or BioSamples.
    'unknown' when no record can be found (counted as independent, and reported)."""
    row = dict(ref=ref, self_derived="0", how="", biosample="", organism="", matched="", cited="")
    if archive.startswith(SELF_ARCHIVES):
        return dict(row, self_derived="1", how=f"archive {archive}")
    bs = ""
    if re.match(r"^GC[AF]_\d{9}\.\d+$", ref):
        bs, row["organism"] = assembly_biosample(ref)
        row["how"] = "assembly"
    elif re.match(r"^SAM[NED][A-Z]?\d+$", ref):
        bs, row["how"] = ref, "biosample"
    elif ref.startswith("spire_mag_"):
        bs, row["how"] = spire_sample(ref), "spire metadata"
    elif re.match(r"^MGYG\d+$", ref):
        bs, patric = mgnify_sample(ref)
        row["how"] = "mgnify api" + (f" (patric {patric})" if patric else "")
    if not bs and "/" in ref:
        # a catalogue member without an INSDC id (wetland, GROW, other KBDL MAG sets): its name may give the
        # source run (e.g. 'bin.002.fasta__SRR14626311'), catalogue metadata under RULE amendment 2 (c)
        runs = sorted(set(re.findall(r"\b[SED]RR\d+\b|(?<=_)[SED]RR\d+", ref)))
        if runs:
            hit = sorted({ours[t] for t in runs if t in ours})
            return dict(row, how="member name gives the source run", matched=",".join(hit),
                        cited=",".join(runs), self_derived="1" if hit else "0")
    if not bs:
        return dict(row, self_derived="unknown", how=row["how"] or "no INSDC record looked up")
    text, src = biosample_record(bs)
    ids = cited_ids(text, bs)
    hit = sorted({ours[t] for t in ids if t in ours} | ({ours[bs]} if bs in ours else set()))
    return dict(row, biosample=bs, how=f"{row['how']} -> {src} biosample", matched=",".join(hit),
                cited=",".join(sorted(ids))[:400], self_derived="1" if hit else "0")


def provenance(stage, out=OUT, dbs=tuple(DBS), redo_unknown=False, extra=None):
    """Look up every genome with a qualifying hit to a query of this stage (cached in provenance.tsv);
    redo_unknown looks up again the cached rows that are still 'unknown'."""
    prov = read_provenance(out)
    if redo_unknown:
        prov = {k: v for k, v in prov.items() if v["self_derived"] != "unknown"}
    ours = salterns_ids()
    refs_, excl = {}, excluded_refs(out)
    for r in C.read_tsv(_p(out, stage, "queries.tsv")):
        for h in qualifying(_hits(out, r["sha256"], dbs, extra)):
            if h[1] not in excl:
                refs_.setdefault(h[1], h[0])
    todo = sorted(set(refs_) - set(prov))
    C.log(f"{len(refs_)} qualifying-hit genomes; {len(todo)} to look up ({len(prov)} cached)", STAGE)
    for i, ref in enumerate(todo, 1):
        try:
            prov[ref] = provenance_of(ref, ours, archive=_archive_of(out, ref))
        except Exception as exc:  # noqa: BLE001
            prov[ref] = dict(ref=ref, self_derived="unknown", how=f"lookup failed: {type(exc).__name__}",
                             biosample="", organism="", matched="", cited="")
        if i % 25 == 0 or i == len(todo):
            C.write_tsv(_p(out, "provenance.tsv"), (prov[k] for k in sorted(prov)), PROV_COLS)
            C.log(f"provenance: {i}/{len(todo)}", STAGE)
    c = collections.Counter(prov[k]["self_derived"] for k in refs_)
    return dict(n=len(refs_), self_derived=c.get("1", 0), independent=c.get("0", 0), unknown=c.get("unknown", 0))


def _archive_of(out, ref):
    """KBDL archive name of a full-search hit genome (refs_archive.tsv, written by ingest-full)."""
    p = _p(out, "refs_archive.tsv")
    if not hasattr(_archive_of, "m") or _archive_of.p != p:
        _archive_of.p = p
        _archive_of.m = ({r["ref"]: r["archive"] for r in C.read_tsv(p)} if os.path.exists(p) else {})
    return _archive_of.m.get(ref, "")


def classify(stage, out=OUT, dbs=tuple(DBS), extra=None):
    from . import refs
    amap = refs.acc_map()
    prov = read_provenance(out)
    selfs = self_refs(prov)
    rows, missing, excl, n_excl = [], set(), excluded_refs(out), 0
    for r in C.read_tsv(_p(out, stage, "queries.tsv")):
        allhits = _hits(out, r["sha256"], dbs, extra)
        hits = [h for h in allhits if h[1] not in excl]      # RULE amendment 2, item 2: reported, not counted
        n_excl += any(h[1] in excl for h in qualifying(allhits))
        missing |= {h[1] for h in qualifying(hits) if h[1] not in prov}
        decl, _, _ = classify_hits(hits, amap)
        cls, qual, gid = classify_hits(hits, amap, selfs)
        indep = [h for h in qual if h[1] not in selfs]
        best = (indep or qual or [None])[0]
        anyb = max(allhits, key=lambda h: (h[2], h[3])) if allhits else None
        rows.append(dict(r, **{"class": cls, "class_declared": decl, "n_qualifying": len(qual),
                               "n_qualifying_independent": len(indep),
                               "best_self_derived": best is not None and best[1] in selfs,
                               "best_db": best and best[0], "best_ref": best and best[1],
                               "best_ani": best and best[2], "best_af_query": best and best[3],
                               "best_af_ref": best and best[4], "best_tier": best and tier(best[2]),
                               "bvbrc_genome_id": gid,
                               "ch_rule_hit": any(h[2] >= CH_ANI and h[3] >= CH_AF for h in hits),
                               "best_any_db": anyb and anyb[0], "best_any_ref": anyb and anyb[1],
                               "best_any_ani": anyb and anyb[2], "best_any_af_query": anyb and anyb[3]}))
    if missing:
        raise RuntimeError(f"{len(missing)} qualifying-hit genomes have no provenance row: run "
                           f"`novel-db provenance --stage {stage}` first (e.g. {sorted(missing)[:3]})")
    C.write_tsv(_p(out, stage, "classes.tsv"), rows, CLASS_COLS)
    summ = summarize(rows)
    summ["declared"] = summarize(rows, key="class_declared")
    summ["excluded_refs"] = dict(n=len(excl), mags_with_qualifying_hit_to_one=n_excl)
    summ["provenance"] = dict(collections.Counter(prov[h]["self_derived"] for h in
                                                  {r["best_ref"] for r in rows if r["best_ref"]}))
    if extra is not None:
        summ["extra_db"] = dict(name=extra[0], queries=len(extra[1]))
    summ.update(stage=stage, dbs=list(dbs), created=C.now_ct(),
                rule=dict(ani_min=ANI_MIN, af_query_min=AF_MIN, tiers=dict(TIERS), ch_rule=[CH_ANI, CH_AF]))
    C.write_json(_p(out, stage, "summary.json"), summ)
    return summ


def summarize(rows, key="class"):
    def cnt(sel):
        c = collections.Counter(r[key] for r in rows if sel(r))
        return {k: c.get(k, 0) for k in ("A", "B", "B-self", "C")} | {"total": sum(c.values())}
    flag = lambda r, k: str(r[k]) == "1"      # noqa: E731
    out = {"all": cnt(lambda r: True), "keep": cnt(lambda r: flag(r, "keep")), "hq": cnt(lambda r: flag(r, "hq")),
           "samples": len({r["sample"] for r in rows})}
    per = collections.defaultdict(collections.Counter)
    for r in rows:
        per[r["sample"]][r[key]] += 1
    out["per_sample"] = {s: dict(c) for s, c in sorted(per.items())}
    b = [r for r in rows if r[key] == "B"]
    out["B_by_db"] = dict(collections.Counter(r["best_db"] for r in b))
    out["A_B_tier"] = dict(collections.Counter(f"{r[key]}:{r['best_tier']}" for r in rows if r[key] != "C"))
    return out


# ------------------------------------------------------------------------------ annotate
def _prodigal(fa, d):
    faa, gff = os.path.join(d, "genes.faa"), os.path.join(d, "genes.gff")
    if os.path.exists(faa) and os.path.exists(gff):
        return
    os.makedirs(d, exist_ok=True)
    C.run([PRODIGAL, "-p", "meta", "-g", "11", "-q", "-i", fa, "-a", faa + ".tmp", "-f", "gff",
           "-o", gff + ".tmp"], log_path=os.path.join(d, "prodigal.log"), stage=STAGE)
    os.replace(gff + ".tmp", gff)
    os.replace(faa + ".tmp", faa)


def proteins(faa):
    """(protein id, sequence without the stop '*') in file order."""
    return [(n, s.rstrip("*")) for n, _, s in C.read_fasta(faa)]


def md5(seq):
    return hashlib.md5(seq.encode()).hexdigest()


def read_rast_cache(path):
    if not os.path.exists(path):
        return {}
    return {r["protein_md5"]: r["function"] for r in C.read_tsv(path)}


def read_rast_stages(path):
    """{protein_md5: stage} of RAST_STAGE_TSV ('' = no stage recorded); {} when the file is missing."""
    if not os.path.exists(path):
        return {}
    return {r["protein_md5"]: r.get("stage") or "" for r in C.read_tsv(path)}


def annotate(stage, out=OUT, threads=8, chunk=5000, client=None, allow_public_server=False):
    """Prodigal on each class-C and class-B-self query (annot/<sha>/), then RAST functions for every
    protein md5 not in rast_functions.tsv (the service sees md5 ids and sequences only). B-self is
    annotated too (Amendment 2), so either reading can be built.

    Proteins missing from the table would go to SEED's public server (PUBLIC_RAST_URL): refused (RuntimeError, before
    anything is sent) unless allow_public_server; name them with the local RASTtk instead. rast_service.json is
    rewritten only when something was annotated here, so a run with nothing to send keeps the table's record."""
    rows = [r for r in C.read_tsv(_p(out, stage, "classes.tsv")) if r["class"] in ("C", "B-self")]
    shas = sorted({r["sha256"] for r in rows})
    qdir = _p(out, "query_fasta")
    with cf.ThreadPoolExecutor(threads) as ex:
        list(ex.map(lambda s: _prodigal(os.path.join(qdir, f"{s}.fa"), _p(out, "annot", s)), shas))
    cache_p = _p(out, "rast_functions.tsv")
    cache = read_rast_cache(cache_p)
    need = {}
    for s in shas:
        for _, seq in proteins(_p(out, "annot", s, "genes.faa")):
            h = md5(seq)
            if h not in cache:
                need[h] = seq
    C.log(f"{len(shas)} class-C/B-self genomes; {len(need)} protein md5s to annotate ({len(cache)} cached)", STAGE)
    if need and client is None and not allow_public_server:
        raise RuntimeError(
            f"annotate: {len(need)} proteins are missing from {cache_p}; they would go to SEED's public server "
            f"({PUBLIC_RAST_URL}), which is refused: name them with the local RASTtk and add them to the table, or "
            "pass --allow-public-server")
    if not need:
        return 0              # nothing sent: rast_service.json keeps the table's record
    if client is None:
        from modelseedpy.core.rast_client import RastClient
        client = RastClient()
    items = sorted(need.items())
    for i in range(0, len(items), chunk):
        part = dict(items[i:i + chunk])
        for k in range(4):
            try:
                res = client.annotate_protein_batch(part)
                break
            except Exception as exc:  # noqa: BLE001
                C.log(f"RAST chunk {i // chunk}: retry {k}: {type(exc).__name__}: {str(exc)[:160]}", STAGE)
                import time
                time.sleep(20 * (k + 1))
        else:
            raise RuntimeError("RAST service failed 4 times")
        cache.update({h: res.get(h, "") for h in part})
        C.write_tsv(cache_p, ({"protein_md5": h, "function": f} for h, f in sorted(cache.items())),
                    ("protein_md5", "function"))
        C.log(f"RAST: {min(i + chunk, len(items))}/{len(items)}", STAGE)
    C.write_json(_p(out, "rast_service.json"),
                 dict(url=PUBLIC_RAST_URL, method="GenomeAnnotation.run_pipeline",
                      stages=getattr(client, "stages", None) if client is not None else _client_stages(),
                      client="modelseedpy.core.rast_client.RastClient", ids="protein md5", updated=C.now_ct(),
                      n_proteins=len(cache)))
    return len(need)


def _client_stages():
    try:
        from modelseedpy.core.rast_client import RastClient
        return RastClient().stages
    except Exception:  # noqa: BLE001
        return None


# --------------------------------------------------------------------------------- build
def _gff_genes(gff):
    """prodigal GFF -> {protein id: (contig, start, end, strand)}; prodigal's protein ids are
    <contig>_<n> with n the gene's ordinal on that contig."""
    genes, n = {}, collections.Counter()
    for line in open(gff):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS":
            continue
        n[f[0]] += 1
        genes[f"{f[0]}_{n[f[0]]}"] = (f[0], int(f[3]), int(f[4]), f[6])
    return genes


def _gtdbtk_taxonomy(out=OUT):
    """genome_id -> GTDB-Tk classification, from a GTDB-Tk run on the members' own FASTAs
    (<out>/gtdbtk/gtdbtk.{bac120,ar53}.summary.tsv); empty when that run has not been made."""
    tax = {}
    for d in ("bac120", "ar53"):
        p = _p(out, GTDBTK_SUBDIR, f"gtdbtk.{d}.summary.tsv")
        if os.path.exists(p):
            tax.update({r["user_genome"]: r["classification"] for r in C.read_tsv(p)})
    return tax


def genome_id(sha):
    return f"nmag_{sha[:16]}"


def build_genome(row, out, rast, taxonomy="", stages=None):
    """One class-C MAG -> its genome in the step-1 genome schema (one feature per called gene). stages
    {protein_md5: stage} (read_rast_stages): a named feature whose stage is in WEAK_STAGES carries
    WEAK_FUNCTION_WARNING in its warnings (feature and CDS) and counts in n_function_kmer_v1."""
    stages = stages or {}
    sha, gid = row["sha256"], genome_id(row["sha256"])
    contigs = {n: s for n, _, s in C.read_fasta(_p(out, "query_fasta", f"{sha}.fa"))}
    genes = _gff_genes(_p(out, "annot", sha, "genes.gff"))
    feats, cdss, n_fun, n_weak = [], [], 0, 0
    for i, (pid, seq) in enumerate(proteins(_p(out, "annot", sha, "genes.faa")), 1):
        ctg, a, b, strand = genes[pid]
        fn = rast.get(md5(seq), "")
        n_fun += bool(fn)
        weak = bool(fn) and stages.get(md5(seq)) in WEAK_STAGES
        n_weak += weak
        fid = f"{gid}_{i}"
        loc = [[ctg, a if strand == "+" else b, strand, b - a + 1]]
        common = dict(type="CDS", aliases=[["prodigal_id", pid]], functions=[fn] if fn else [],
                      dna_sequence="", dna_sequence_length=b - a + 1, location=loc, md5="",
                      ontology_terms={"RAST": [fn]} if fn else {}, protein_md5=md5(seq),
                      protein_translation=seq, protein_translation_length=len(seq), probability=1.0)
        warn = [WEAK_FUNCTION_WARNING] if weak else []
        feats.append(dict(id=fid, cdss=[f"{fid}.CDS"], **common, warnings=list(warn),
                          selection_provenance="self_annotation", source_genome_count=0))
        cdss.append(dict(id=f"{fid}.CDS", parent_gene=fid, **common, warnings=list(warn)))
    gc = sum(s.count("G") + s.count("C") for s in contigs.values())
    bp = sum(len(s) for s in contigs.values())
    unc = re.match(r"^Unclassified(?: (Bacteria|Archaea))?$", taxonomy.strip())
    if unc:   # GTDB-Tk could not place it (too few aligned amino acids): only the domain of its marker set is known
        taxonomy = f"d__{unc.group(1)}" if unc.group(1) else ""
    lin = [t.split("__", 1)[-1] for t in taxonomy.split(";") if t.split("__", 1)[-1]]
    domain = lin[0] if lin else "Unknown"
    g = dict(id=gid, scientific_name=lin[-1] if lin else "unclassified MAG", taxonomy="; ".join(lin),
             domain=domain, genetic_code=11, dna_size=bp, num_contigs=len(contigs),
             contig_ids=list(contigs), contig_lengths=[len(s) for s in contigs.values()],
             gc_content=round(100.0 * gc / bp, 5) if bp else 0.0, md5="", molecule_type="DNA",
             source=SOURCE, source_id=row["mag"], assembly_ref="", features=feats, non_coding_features=[],
             cdss=cdss, mrnas=[], feature_counts={"CDS": len(feats), "gene": len(feats),
                                                  "protein_encoding_gene": len(feats), "non_coding_features": 0},
             publications=[], genome_tiers=["User"], taxon_ref="",
             warnings=["MAG self-annotation: the bins' observed gene content (Prodigal 2.6.3 -p meta -g 11, "
                       "RASTtk functions; how they were made: rast_service.json), not a completed genome; every "
                       "feature has probability 1.0 and no reference genome stands behind it (n_references 0)"]
             + ([f"{n_weak} of the {n_fun} named features are named only by RASTtk's older k-mer set (kmer_v1); "
                 f"each carries the feature warning '{WEAK_FUNCTION_WARNING.split(':')[0]}:...'"] if n_weak else []))
    return g, dict(genome_id=gid, n_features=len(feats), n_with_function=n_fun, n_function_kmer_v1=n_weak)


def _species_clusters(members, out, threads):
    """Greedy species clusters of the class-C genomes: by CheckM2 completeness - 5 x contamination,
    a genome joins the first representative with ANI >= 95 and AF >= 50 both ways."""
    lst = _p(out, "db", "fna.txt")
    with C.atomic_open(lst) as fh:
        fh.write("".join(_p(out, "db", "fna", f"{m['genome_id']}.fna") + "\n" for m in members))
    edges_p = _p(out, "db", "triangle.tsv")
    C.run([C.SKANI, "triangle", "-l", lst, "-E", "-o", edges_p, "-t", str(threads)],
          log_path=_p(out, "db", "skani.log"), stage=STAGE)
    close = collections.defaultdict(set)
    for r in C.read_tsv(edges_p):
        a, b = (os.path.basename(r[k])[:-4] for k in ("Ref_file", "Query_file"))
        if float(r["ANI"]) >= 95.0 and min(float(r["Align_fraction_ref"]), float(r["Align_fraction_query"])) >= 50.0:
            close[a].add(b)
            close[b].add(a)
    score = lambda m: float(m["checkm2_completeness"] or 0) - 5 * float(m["checkm2_contamination"] or 0)  # noqa: E731
    reps, of = [], {}
    for m in sorted(members, key=lambda m: (-score(m), m["genome_id"])):
        g = m["genome_id"]
        rep = next((r for r in reps if r in close[g]), None)
        if rep is None:
            reps.append(g)
            rep = g
        of[g] = rep
    return of


def build(stage, out=OUT, threads=8, include_b_self=False):
    keep = ("C", "B-self") if include_b_self else ("C",)
    rows = [r for r in C.read_tsv(_p(out, stage, "classes.tsv")) if r["class"] in keep]
    rast = read_rast_cache(_p(out, "rast_functions.tsv"))
    stages = read_rast_stages(_p(out, RAST_STAGE_TSV))
    tax = _gtdbtk_taxonomy(out)
    by_sha = {}
    for r in rows:
        by_sha.setdefault(r["sha256"], r)
    members = []
    for sha, r in sorted(by_sha.items()):
        gid = genome_id(sha)
        gp = _p(out, "db", "genomes", f"{gid}.json")
        fna = _p(out, "db", "fna", f"{gid}.fna")
        g, info = build_genome(r, out, rast, tax.get(gid, ""), stages)
        if info["n_features"]:                  # rewritten each build: taxonomy may arrive later
            C.write_json(gp, g, indent=None)
        if not os.path.exists(fna):
            os.makedirs(os.path.dirname(fna), exist_ok=True)
            shutil.copyfile(_p(out, "query_fasta", f"{sha}.fa"), fna)
        members.append(dict(info, sha256=sha, mag=r["mag"], sample=r["sample"], keep=r["keep"], hq=r["hq"],
                            checkm2_completeness=r["checkm2_completeness"],
                            checkm2_contamination=r["checkm2_contamination"], bp=r["bp"],
                            gtdbtk_r232=tax.get(gid, ""), genome_path=gp, fna=fna))
    of = _species_clusters(members, out, threads) if len(members) > 1 else {m["genome_id"]: m["genome_id"] for m in members}
    for m in members:
        m["species_cluster"] = of[m["genome_id"]]
        m["is_representative"] = of[m["genome_id"]] == m["genome_id"]
    cols = ("genome_id", "mag", "sample", "sha256", "keep", "hq", "checkm2_completeness", "checkm2_contamination",
            "bp", "n_features", "n_with_function", "n_function_kmer_v1", "gtdbtk_r232", "species_cluster",
            "is_representative", "genome_path", "fna")
    C.write_tsv(_p(out, "db", "manifest.tsv"), members, cols)
    sk = _p(out, "db", "skani")
    if os.path.exists(sk):
        shutil.rmtree(sk)
    C.run([C.SKANI, "sketch", "-l", _p(out, "db", "fna.txt"), "-o", sk, "-t", str(threads)],
          log_path=_p(out, "db", "skani.log"), stage=STAGE)
    keep_cl = {m["species_cluster"] for m in members if str(m["keep"]) == "1"}
    s = dict(stage=stage, created=C.now_ct(), classes=list(keep), genomes=len(members), species_clusters=len(set(of.values())),
             species_clusters_with_keep=len(keep_cl), keep=sum(str(m["keep"]) == "1" for m in members),
             hq=sum(str(m["hq"]) == "1" for m in members),
             features_median=sorted(m["n_features"] for m in members)[len(members) // 2] if members else 0,
             with_function_frac_median=sorted(m["n_with_function"] / max(1, m["n_features"]) for m in members)[len(members) // 2] if members else 0,
             n_with_function=sum(m["n_with_function"] for m in members),
             n_function_kmer_v1=sum(m["n_function_kmer_v1"] for m in members),
             function_stages=bool(stages),
             gtdbtk_matched=sum(bool(m["gtdbtk_r232"]) for m in members))
    C.write_json(_p(out, "db", f"build.{stage}.json"), s)
    C.log(f"database: {s}", STAGE)
    return s


# ----------------------------------------------------------------------------------- CLI
def _dbs(items):
    out = {}
    for x in items or list(DBS):
        name, _, path = x.partition("=")
        out[name] = path or DBS.get(name, "")      # clearinghouse_all: rows ingested, no database
    return out


def add_cli(sub):
    p = sub.add_parser(STAGE, help="abstained MAGs vs the clearinghouse; self-annotated database of the rest")
    sp = p.add_subparsers(dest="action", required=True)

    def common(q):
        q.add_argument("--stage", required=True, choices=("iter0", "final"))
        q.add_argument("--out", default=OUT)
        return q
    c = common(sp.add_parser("collect"))
    c.add_argument("--root", default=ROOT)
    c.add_argument("--tag", default=TAG)
    c.add_argument("--adopted", action="store_true",
                   help="the adopted runs (adopted.py) instead of --root/--tag; --stage final and a new --out only")
    c.set_defaults(fn=lambda a: (collect_adopted(a.out) if a.stage == "final" else
                                 sys.exit("collect --adopted: --stage final only")) if a.adopted
                   else collect(a.stage, a.root, a.out, a.tag))
    s = common(sp.add_parser("search"))
    s.add_argument("--db", action="append", help="name[=path] (default: both)")
    s.add_argument("--threads", type=int, default=8)
    s.set_defaults(fn=lambda a: search(a.stage, _dbs(a.db), a.out, a.threads))
    x = sp.add_parser("screen-bare", help="bare-FASTA objects with rows: length; > 15 Mbp -> refs_excluded.tsv")
    x.add_argument("--full-out", required=True)
    x.add_argument("--out", default=OUT)
    x.add_argument("--bp-tsv", help="object_id, file, bp counted where the kept copy lives")
    x.set_defaults(fn=lambda a: print(json.dumps(screen_bare_fasta(a.full_out, a.out, bp_tsv=a.bp_tsv), indent=1)))
    g = sp.add_parser("ingest-full", help="the poplar full search's rows -> search_cache/clearinghouse_all")
    g.add_argument("--full-out", required=True, help="a copy of the driver's --out (hits/ is read)")
    g.add_argument("--manifest", required=True, help="magdb manifest (ref_file, sha256)")
    g.add_argument("--out", default=OUT)
    g.set_defaults(fn=lambda a: print(json.dumps(ingest_full(a.full_out, a.manifest, a.out), indent=1)))
    w = common(sp.add_parser("search-keep", help="amendment 2 item 3: the stage's queries vs the kept genomes"))
    w.add_argument("--keep-db", required=True, help="skani database of out/keep (skani sketch)")
    w.add_argument("--archives", required=True, help="the full search's archives.tsv (object_id, name)")
    w.add_argument("--threads", type=int, default=8)
    w.set_defaults(fn=lambda a: print(json.dumps(search_keep(a.stage, a.keep_db, a.archives, a.out, a.threads),
                                                 indent=1)))
    v = common(sp.add_parser("provenance"))
    v.add_argument("--db", action="append")
    v.add_argument("--redo-unknown", action="store_true")
    v.add_argument("--extra-db", help="NAME=FILE: also read cache NAME, for the queries whose sha256 FILE lists only")
    v.set_defaults(fn=lambda a: print(json.dumps(provenance(a.stage, a.out, tuple(_dbs(a.db)), a.redo_unknown,
                                                            read_extra(a.extra_db)), indent=1)))
    k = common(sp.add_parser("classify"))
    k.add_argument("--db", action="append")
    k.add_argument("--extra-db", help="NAME=FILE: also read cache NAME, for the queries whose sha256 FILE lists only")
    k.set_defaults(fn=lambda a: print(json.dumps(classify(a.stage, a.out, tuple(_dbs(a.db)), read_extra(a.extra_db)),
                                                 indent=1)))
    n = common(sp.add_parser("annotate"))
    n.add_argument("--threads", type=int, default=8)
    n.add_argument("--allow-public-server", action="store_true",
                   help="send proteins missing from rast_functions.tsv to SEED's public server (unpublished MAG "
                        "proteins leave our machines); refused without it")
    n.set_defaults(fn=lambda a: annotate(a.stage, a.out, a.threads, allow_public_server=a.allow_public_server))
    b = common(sp.add_parser("build"))
    b.add_argument("--threads", type=int, default=8)
    b.add_argument("--include-b-self", action="store_true",
                   help="also MAGs whose only references are genomes binned from our own runs (Amendment 2; "
                        "Andrew's call)")
    b.set_defaults(fn=lambda a: build(a.stage, a.out, a.threads, a.include_b_self))


if __name__ == "__main__":
    sys.exit("run as: python -m mag_pipeline novel-db ...")
