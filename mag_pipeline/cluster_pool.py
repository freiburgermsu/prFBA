"""Decision 8 (2026-12-05): QC step 9's cluster genomes like MAGs, flag those built on a MAG's own
references, and write the sample's pool of MAGs with the passing cluster genomes in it.

  python -m mag_pipeline cluster-pool --run-dir runs/<run> [--threads 8] [--dry-run]

A cluster genome (clusters/synth/) is a reference-derived function set with no assembly of its
own (since 2026-12-10 its features carry their source genes' DNA and proteins, but it has no
contigs), so the MAG filters cannot be applied to it. They are applied to
its evidence: the cluster's member contigs (clusters/fragment_clusters.parquet, kind = contig,
sequences from fragments/pool.fa or the run's assembly), written as one bin per cluster and run
through the pipeline's own CheckM2 and GUNC (qc.run_checkm2, qc.run_gunc) and thresholds
(qc.qc_rows: KEEP = completeness >= 50, contamination < 10, GUNC pass; HQ = KEEP and >= 90 / < 5).
Member read pairs carry no assembled sequence and are not scored.

Each built cluster gets one outcome:
* POOLED_HQ / POOLED_MQ: its member-contig bin passes HQ / KEEP; it joins pool/manifest.json.
* FAILED_QC: it has member contigs and they do not pass.
* NOT_ASSESSABLE: no member contigs (reads only); nothing to score.

Flags (recorded on every row, pooled or not):
* on_mag_reference:<mag>: a reference in the cluster's top hits credits that MAG in step 6
  (recruit/plan.json groups): reads or contigs of the MAG's species, or kin, that step 6 did not
  credit. Andrew's decision 8: flag these; include them in the pool if they pass.
* same_references_as:<mag>: the cluster genome was built from exactly the MAG's reference set, so
  the two genome objects carry the same functions (a duplicate model of the same species).

A cluster genome is the same kind of probabilistic genome as a MAG's: both are built by synth.build
(build_synthetic_genomes.build_for_asv, BV-BRC PATRIC annotation, feature probability = k/n over the
references), in the same format. A MAG's references are its selection (one by default, so every probability
is 1.0); a cluster's are its consensus references (1 to 5). Pool entries of both kinds carry genome_path (the
probabilistic genome with its selection provenance), genome_object_path (the KBase genome object), the
references and their number.

Gene DNA (Andrew, 2026-12-10: "use the sequence-containing versions from now"): a MAG whose final/
genome was built before gene DNA resolves to its verified DNA version (gene_seqs.resolve_rebuilt:
common.GENE_DNA_REBUILDS/<sample>, built by analysis/gene_dna, 'accepted' and rebuilt from this very
final/ object), so its pool entry's genome_path / genome_object_path point there; final/ is not
changed. Every pool entry records gene_dna: 'built' (built with DNA), 'rebuilt' (resolved as above)
or 'none', and final_genome_object_path when it was resolved.

The greedy layout (--clusters-subdir greedy, the driver's; landing 2, 2026-12-16). The greedy table must be at the
greedy stage's current format version (greedy/summary.json 'version' == greedy.VERSIONS['format']) and carry the
no-hit route column (cpg_pool.ROUTE_COLUMN), else the run is refused before anything is read or written (`greedy
--redo format`): format version 2 applies B1 (no no_hit fragment stays a genome member), so a version-1 table would be
QC'd on other bins. manifest.json's _meta records greedy_key (greedy/summary.json's key), and after the pool
greedy_fold.labels (decision B) writes pool/greedy_fold.tsv and greedy_fold.json: fold candidates, effective_fold
(candidate AND outcome in greedy_fold.FOLD_FAIL_OUTCOMES), the folded flag, fold_status and targets_in_pool, after a
join guard between greedy/greedy_map.tsv and cluster_qc.tsv. Labels only: nothing is removed or re-credited, and
cluster_qc.tsv and the manifest's members are unchanged. `cluster-pool --labels-only` rewrites only the labels, from
the existing cluster_qc.tsv and manifest.json (no QC), when the manifest's greedy_key is the greedy table's.

Writes only under <run>/pool/: cluster_bins/ (inputs), qc/ (CheckM2, GUNC), cluster_qc.tsv,
manifest.json (the pool: KEEP MAGs from final/ plus pooled cluster genomes), REPORT.md and, for the greedy
layout, greedy_fold.tsv and greedy_fold.json. Never writes into final/, clusters/, greedy/ or the rollout.
"""
import collections
import hashlib
import json
import os
import shutil

from . import common as C
from . import gene_seqs as G
from . import greedy_fold as GF
from . import qc as Q

STAGE = "cluster-pool"
OUTCOMES = ("POOLED_HQ", "POOLED_MQ", "FAILED_QC", "NOT_ASSESSABLE")
TSV_COLUMNS = ("cluster", "genome_key", "tier", "n_members", "n_contigs", "contig_bp", "n_read_pairs",
               "outcome", "flags", "on_mag_reference", "same_references_as", "built_refs",
               "checkm2_model", "checkm2_completeness", "checkm2_contamination", "gunc_pass",
               "gunc_css", "keep", "hq", "n50")


# --------------------------------------------------------------------------------- pure parts
def mag_reference_hits(top_gids, groups):
    """Sorted MAGs credited (recruit/plan.json groups {gid: mag}) by any gid in top_gids."""
    return sorted({groups[g] for g in top_gids if g in groups})


def same_reference_mags(built_refs, mag_refs):
    """Sorted MAGs whose genome object was built from exactly the cluster's reference set."""
    b = frozenset(built_refs or ())
    return sorted(m for m, refs in mag_refs.items() if b and frozenset(refs) == b)


def outcome(n_contigs, qc_row):
    if not n_contigs:
        return "NOT_ASSESSABLE"
    if qc_row is None:
        raise ValueError("a cluster with member contigs has no QC row")
    if qc_row["hq"]:
        return "POOLED_HQ"
    if qc_row["keep"]:
        return "POOLED_MQ"
    return "FAILED_QC"


def flags_for(on_ref, same_refs, tier):
    f = ["cluster_genome", f"tier:{tier}"]
    f += [f"on_mag_reference:{m}" for m in on_ref]
    f += [f"same_references_as:{m}" for m in same_refs]
    return f


def member_contigs(fragments):
    """{cluster: [(fragment, length)]} for built clusters' contig members; fragments: iterable of
    (fragment, kind, length, cluster) with cluster None for unclustered."""
    out = collections.defaultdict(list)
    for fr, kind, ln, cl in fragments:
        if kind == "contig" and cl is not None:
            out[int(cl)].append((fr, int(ln)))
    return out


def read_pair_counts(fragments):
    out = collections.Counter()
    for _, kind, _, cl in fragments:
        if kind != "contig" and cl is not None:
            out[int(cl)] += 1
    return out


def pool_entries(mags, cluster_rows):
    """The pool: final KEEP MAGs ({mag: entry}) plus pooled cluster rows, keyed by genome key."""
    pool = {}
    for m, e in sorted(mags.items()):
        if e["keep"]:
            pool[m] = dict(e, source="mag", n_references=len(e["genomes"]))
    for r in cluster_rows:
        if r["outcome"] in ("POOLED_HQ", "POOLED_MQ"):
            k = r["genome_key"]
            if k in pool:
                raise ValueError(f"pool key collision: {k}")
            pool[k] = dict(source="cluster_genome", cluster=r["cluster"], tier=r["tier"],
                           keep=True, hq=r["outcome"] == "POOLED_HQ", flags=r["flags"],
                           on_mag_reference=r["on_mag_reference"], same_references_as=r["same_references_as"],
                           checkm2_completeness=r["checkm2_completeness"],
                           checkm2_contamination=r["checkm2_contamination"], checkm2_model=r["checkm2_model"],
                           gunc_pass=r["gunc_pass"], n_contigs=r["n_contigs"], contig_bp=r["contig_bp"],
                           genomes=r["built_refs"], n_references=len(r["built_refs"]),
                           genome_path=r["genome_path"], genome_object_path=r["genome_object_path"],
                           gene_dna=r.get("gene_dna", "none"), evidence_fasta=r["evidence_fasta"])
    return pool


# ------------------------------------------------------------------------------------ inputs
def _final_mags(run_dir):
    """{mag: {keep, hq, checkm2..., genomes, genome_path}} from final/refine_summary.tsv + manifest."""
    fin = os.path.join(run_dir, "final")
    man = C.read_json(os.path.join(fin, "manifest.json"))
    rj = os.path.join(run_dir, "run.json")
    sample = C.read_json(rj).get("sample") if os.path.isfile(rj) else None
    out = {}
    for r in C.read_tsv(os.path.join(fin, "refine_summary.tsv")):
        m = r["mag"]
        e = man.get(m) or {}
        gp, op, dna = e.get("genome_path"), e.get("genome_object_path"), "none"
        if (e.get("gene_dna") or {}).get("coverage"):
            dna = "built"
        else:
            got = G.resolve_rebuilt(sample, m, op)
            if got:
                gp, op, dna = got[0], got[1], "rebuilt"
        out[m] = dict(keep=r["keep_final"] in ("1", "True"), hq=r["hq_final"] in ("1", "True"),
                      checkm2_completeness=Q._num(r["checkm2_completeness_final"]),
                      checkm2_contamination=Q._num(r["checkm2_contamination_final"]),
                      gunc_pass=r["gunc_pass_final"] in ("1", "True"), status=r["status"],
                      genomes=e.get("genomes") or [], genome_path=gp, genome_object_path=op,
                      gene_dna=dna, **({"final_genome_object_path": e.get("genome_object_path")}
                                       if dna == "rebuilt" else {}),
                      evidence_fasta=os.path.join(fin, "bins", f"{m}.fa"),
                      flags=list(e.get("flags") or []) + ([f"audit_status:{e['audit_status']}"]
                                                         if e.get("audit_status") else []))
    return out


def _cluster_table(run_dir, sub="clusters"):
    return C.read_tsv(os.path.join(run_dir, sub, "clusters.tsv"))


def _fragments(run_dir, sub="clusters"):
    import pyarrow.parquet as pq
    t = pq.read_table(os.path.join(run_dir, sub, "fragment_clusters.parquet"),
                      columns=["fragment", "kind", "length", "cluster"]).to_pydict()
    return list(zip(t["fragment"], t["kind"], t["length"],
                    [None if c is None or c != c else int(c) for c in t["cluster"]]))


def _contig_sources(run_dir):
    run = C.read_json(os.path.join(run_dir, "run.json"))
    inp = run.get("inputs") or {}
    srcs = [os.path.join(run_dir, "fragments", "pool.fa")]
    srcs += [p for p in (inp.get("assembly"), inp.get("assembly_sub1kb")) if p]
    return [p for p in srcs if os.path.isfile(p)], run.get("sample")


def members_digest(members):
    """sha256 of the cluster bins' make-up ({genome_key: [(fragment, length)]}): the QC outputs are reused
    only for the same bins."""
    canon = sorted((k, sorted((str(f), int(n)) for f, n in v)) for k, v in members.items())
    return hashlib.sha256(json.dumps(canon).encode()).hexdigest()


def write_bins(members, sources, sample, out_dir):
    """One FASTA per cluster (<out_dir>/<genome_key>.fa); members {genome_key: [(fragment, length)]}.
    Sequences by fragment name from fragments/pool.fa, else by the bare contig name (the part after
    '<sample>__unbinned|') from the assembly. Lengths are checked against the fragment table."""
    want = {fr: ln for ms in members.values() for fr, ln in ms}
    seqs = {}
    bare = {}
    for fr in want:
        b = fr.split("|", 1)[1] if "|" in fr else fr
        bare.setdefault(b, []).append(fr)
    for src in sources:
        missing = set(want) - set(seqs)
        if not missing:
            break
        for name, _, seq in C.read_fasta(src):
            if name in missing:
                seqs[name] = seq
            for fr in bare.get(name, ()):
                if fr in missing and fr not in seqs:
                    seqs[fr] = seq
    lost = sorted(set(want) - set(seqs))
    if lost:
        raise FileNotFoundError(f"{len(lost)} member contigs not found in {sources} (e.g. {lost[:3]})")
    bad = [fr for fr, ln in want.items() if len(seqs[fr]) != ln]
    if bad:
        raise ValueError(f"{len(bad)} member contigs differ in length from the fragment table (e.g. {bad[:3]})")
    os.makedirs(out_dir, exist_ok=True)
    for key, ms in sorted(members.items()):
        C.write_fasta(os.path.join(out_dir, f"{key}.fa"), [(fr, seqs[fr]) for fr, _ in sorted(ms)])
    return len(members)


# ------------------------------------------------------------------------- the greedy layout's checks and labels
def is_greedy(clusters_subdir):
    return os.path.normpath(clusters_subdir) == "greedy"


def greedy_summary(run_dir, clusters_subdir="greedy"):
    """greedy/summary.json (the format record), or ValueError naming the remedy when the greedy table is not at the
    current format version (greedy.VERSIONS['format']), has no key, or lacks the no-hit route column."""
    import pyarrow.parquet as pq
    from . import cpg_pool as P
    from . import greedy as GR
    d = os.path.join(run_dir, clusters_subdir)
    sp, table = os.path.join(d, "summary.json"), os.path.join(d, "fragment_clusters.parquet")
    try:
        summ = C.read_json(sp) if os.path.isfile(sp) else None
    except ValueError:
        summ = None
    summ = summ if isinstance(summ, dict) else {}
    has_route = os.path.isfile(table) and P.ROUTE_COLUMN in pq.read_schema(table).names
    if summ.get("version") != GR.VERSIONS["format"] or not summ.get("key") or not has_route:
        from .pipeline import greedy_redo_hint                # 'build' when build.json is older too (29 of 39 runs)
        sub = greedy_redo_hint(run_dir)
        raise ValueError(
            f"{d}: greedy format version {summ.get('version')}, key {summ.get('key')}, "
            f"{'with' if has_route else 'without'} the {P.ROUTE_COLUMN} column; cluster-pool reads greedy format "
            f"version {GR.VERSIONS['format']} (the no-hit rules): run `greedy --run-dir {run_dir} --redo {sub}` "
            f"(or the driver's --redo greedy --args 'greedy=--redo {sub}') first")
    return summ


def _remove_labels(out):
    for n in (GF.LABELS_JSON, GF.LABELS_TSV):            # the record first
        p = os.path.join(out, n)
        if os.path.lexists(p):
            os.remove(p)


def write_labels(run_dir, out, clusters_subdir, gsum):
    """Decision B's labels (greedy_fold) of the greedy genomes from <clusters_subdir>/greedy_map.tsv, the pool's
    cluster_qc.tsv and manifest.json, into out/greedy_fold.tsv and .json; returns the json's counts."""
    rows, inputs = GF.label_files(os.path.join(run_dir, clusters_subdir, "greedy_map.tsv"),
                                  os.path.join(out, "cluster_qc.tsv"), os.path.join(out, "manifest.json"))
    rec = GF.write(out, rows, inputs, greedy_key=gsum["key"],
                   extra=dict(clusters_subdir=clusters_subdir, greedy_format_version=gsum.get("version")))
    C.log(f"fold labels: {json.dumps(rec['counts']['fold_status'])} -> {os.path.join(out, GF.LABELS_TSV)}", STAGE)
    return rec["counts"]


def relabel(run_dir, *, clusters_subdir="greedy", dry_run=False):
    """`cluster-pool --labels-only`: the labels again from the existing pool (cluster_qc.tsv, manifest.json; no QC,
    neither touched), refused unless the pool was made from this greedy table (manifest _meta.greedy_key). dry_run:
    computed and logged, nothing written."""
    run_dir = os.path.abspath(run_dir)
    if not is_greedy(clusters_subdir):
        raise ValueError(f"--labels-only labels the greedy layout (--clusters-subdir greedy), not {clusters_subdir!r}")
    gsum = greedy_summary(run_dir, clusters_subdir)
    out = os.path.join(run_dir, "pool")
    man_p = os.path.join(out, "manifest.json")
    meta = (C.read_json(man_p).get("_meta") or {}) if os.path.isfile(man_p) else {}
    if meta.get("clusters_subdir") != clusters_subdir or meta.get("greedy_key") != gsum["key"]:
        raise ValueError(f"{man_p}: pooled from {meta.get('clusters_subdir')!r} with greedy_key "
                         f"{meta.get('greedy_key')!r}, the greedy table's key is {gsum['key']!r}: run cluster-pool "
                         "(the pool, then the labels), not --labels-only")
    if dry_run:
        rows, _ = GF.label_files(os.path.join(run_dir, clusters_subdir, "greedy_map.tsv"),
                                 os.path.join(out, "cluster_qc.tsv"), man_p)
        c = GF.counts(rows)
        C.log(f"fold labels (dry run, nothing written): {json.dumps(c['fold_status'])}", STAGE)
        return c
    return write_labels(run_dir, out, clusters_subdir, gsum)


# ----------------------------------------------------------------------------------- the stage
def run(run_dir, *, threads=8, dry_run=False, force=False, clusters_subdir="clusters"):
    """clusters_subdir: the step-8 output to pool: 'greedy' (the greedy stage; the driver's choice since
    2026-12-11), 'clusters' (cluster stage) or 'clusters_v3' (cluster-merge, V3, retired with k-means).
    pool/ is placed beside a symlinked clusters/ (runs.place_beside_clusters) before anything is written."""
    run_dir = os.path.abspath(run_dir)
    out = os.path.join(run_dir, "pool")
    gsum = greedy_summary(run_dir, clusters_subdir) if is_greedy(clusters_subdir) else None   # before anything is read
    plan = C.read_json(os.path.join(run_dir, "recruit", "plan.json"))
    groups = plan["groups"]
    mags = _final_mags(run_dir)
    synth_man = C.read_json(os.path.join(run_dir, clusters_subdir, "synth", "manifest.json"))
    table = [r for r in _cluster_table(run_dir, clusters_subdir) if r["status"] == "built"]
    frags = _fragments(run_dir, clusters_subdir)
    mem = member_contigs(frags)
    rp = read_pair_counts(frags)
    mag_refs = {m: e["genomes"] for m, e in mags.items() if e["genomes"]}
    by_key, members = {}, {}
    for r in table:
        cl, key = int(r["cluster"]), r["genome_key"]
        e = synth_man.get(key)
        if not e or e.get("status") != "built":
            raise ValueError(f"{key}: built in {clusters_subdir}/clusters.tsv but not in {clusters_subdir}/synth/manifest.json")
        built = e.get("built_refs") or e.get("genomes") or []
        on_ref = mag_reference_hits(r["top_gids"].split(";"), groups)
        same = same_reference_mags(built, mag_refs)
        by_key[key] = dict(cluster=cl, genome_key=key, tier=r["tier"], n_members=int(r["n_members"]),
                           n_contigs=len(mem.get(cl, ())), contig_bp=sum(ln for _, ln in mem.get(cl, ())),
                           n_read_pairs=rp.get(cl, 0), on_mag_reference=on_ref, same_references_as=same,
                           built_refs=built, flags=flags_for(on_ref, same, r["tier"]),
                           genome_path=e.get("genome_path"), genome_object_path=e.get("genome_object_path"),
                           gene_dna="built" if (e.get("gene_dna") or {}).get("coverage") else "none")
        if mem.get(cl):
            members[key] = mem[cl]
    C.log(f"{len(by_key):,} built cluster genomes; {len(members):,} have member contigs "
          f"({sum(1 for v in by_key.values() if v['on_mag_reference']):,} on a MAG's reference)", STAGE)
    if dry_run:
        return by_key
    bins = os.path.join(out, "cluster_bins")
    qd = os.path.join(out, "qc")
    done = os.path.join(qd, "DONE.json")
    digest = members_digest(members)
    stale = os.path.isfile(done) and C.read_json(done).get("members_sha256") != digest
    # CheckM2 of these bins made under another recipe (or before it): rerun, unless the pool already used it
    # (manifest.json / cluster_qc.tsv): then refused before anything is touched; force reruns it on purpose
    old_recipe = None
    if not force and not stale and os.path.isfile(done) and os.path.isdir(bins):
        ok, rwhy = Q.checkm2_recipe_state(os.path.join(qd, "checkm2"))
        if not ok:
            old_recipe = rwhy
            used = [n for n in ("manifest.json", "cluster_qc.tsv") if os.path.exists(os.path.join(out, n))]
            if used:
                raise Q.CheckM2RecipeError(
                    f"{os.path.join(qd, 'checkm2')} is of these cluster bins but {rwhy}, and the pool used it "
                    f"({', '.join(f'pool/{n}' for n in used)}): neither reused nor removed. Rerun with force to "
                    f"rescore it (rewrites the pool), or put a rescored output in its place "
                    f"(analysis/checkm2_rescore_2026-12-30)")
    from .runs import place_beside_clusters
    place_beside_clusters(run_dir, "pool")
    _remove_labels(out)                          # labels of an earlier pool never outlive it
    if old_recipe:                               # only CheckM2 again: GUNC of these bins stays
        C.log(f"{os.path.join(qd, 'checkm2')}: {old_recipe}: CheckM2 rerun under the recipe", STAGE)
        shutil.rmtree(os.path.join(qd, "checkm2"), ignore_errors=True)
        Q.run_checkm2(bins, os.path.join(qd, "checkm2"), threads=threads)
        C.write_json(done, dict(C.read_json(done), checkm2_rerun=dict(at=C.now_ct(), why=old_recipe)))
    elif force or stale or not os.path.isfile(done):
        if stale:
            C.log(f"{done}: made for other cluster bins (the clusters changed): QC rerun", STAGE)
        for d in (bins, qd):                     # stale bins or QC of another cluster set must not survive
            if os.path.isdir(d):
                shutil.rmtree(d)
        sources, sample = _contig_sources(run_dir)
        write_bins(members, sources, sample, bins)
        Q.run_checkm2(bins, os.path.join(qd, "checkm2"), threads=threads)
        Q.run_gunc(bins, os.path.join(qd, "gunc"), threads=threads)
        C.write_json(done, dict(created=C.now_ct(), n_bins=len(members), threads=threads,
                                members_sha256=digest))
    rows = {r["mag"]: r for r in Q.qc_rows("clusters", bins, qd, mags=sorted(members))}
    for key, v in by_key.items():
        q = rows.get(key)
        v["outcome"] = outcome(v["n_contigs"], q)
        v["evidence_fasta"] = os.path.join(bins, f"{key}.fa") if key in members else None
        for f in ("checkm2_model", "checkm2_completeness", "checkm2_contamination", "gunc_pass", "gunc_css",
                  "keep", "hq", "n50"):
            v[f] = q.get(f) if q else None
    crow = [by_key[k] for k in sorted(by_key, key=lambda k: by_key[k]["cluster"])]
    if gsum is not None and greedy_summary(run_dir, clusters_subdir).get("key") != gsum["key"]:
        raise RuntimeError(f"{os.path.join(run_dir, clusters_subdir)} changed while the pool ran (greedy key "
                           f"{gsum['key']}): rerun cluster-pool")
    C.write_tsv(os.path.join(out, "cluster_qc.tsv"),
                [{c: (";".join(map(str, r[c])) if isinstance(r[c], list) else r[c]) for c in TSV_COLUMNS}
                 for r in crow], TSV_COLUMNS)
    pool = pool_entries(mags, crow)
    summ = summarize(mags, crow)
    C.write_json(os.path.join(out, "manifest.json"), dict(
        _meta=dict(stage="mag_pipeline cluster-pool (decision 8)", created=C.now_ct(), run_dir=run_dir,
                   rule="MAGs: final KEEP (CheckM2 >= 50 / < 10, GUNC pass). Cluster genomes: the same filters "
                        "on the cluster's member-contig bin; flagged, and pooled only if they pass.",
                   clusters_subdir=clusters_subdir, **({"greedy_key": gsum["key"]} if gsum is not None else {}),
                   summary=summ, code=C.code_provenance(),
                   gene_dna=dict(collections.Counter(v.get("gene_dna", "none") for v in pool.values()),
                                 rebuilds_root=C.GENE_DNA_REBUILDS or None)),
        **pool))
    write_report(os.path.join(out, "REPORT.md"), run_dir, summ, crow)
    if gsum is not None:                         # decision B's labels, after the pool (greedy_fold)
        summ = dict(summ, fold_labels=write_labels(run_dir, out, clusters_subdir, gsum))
    C.log(f"pool: {summ['pool_mags']} MAGs + {summ['pool_clusters']} cluster genomes "
          f"({summ['pool_clusters_on_mag_reference']} on a MAG's reference)", STAGE)
    return summ


def summarize(mags, crow):
    oc = collections.Counter(r["outcome"] for r in crow)
    onref = [r for r in crow if r["on_mag_reference"]]
    ocr = collections.Counter(r["outcome"] for r in onref)
    pooled = [r for r in crow if r["outcome"].startswith("POOLED")]
    return dict(
        mags=len(mags), pool_mags=sum(1 for e in mags.values() if e["keep"]),
        pool_mags_hq=sum(1 for e in mags.values() if e["hq"]),
        clusters=len(crow), outcomes={k: oc.get(k, 0) for k in OUTCOMES},
        on_mag_reference=len(onref), on_mag_reference_outcomes={k: ocr.get(k, 0) for k in OUTCOMES},
        pool_clusters=len(pooled), pool_clusters_hq=sum(1 for r in pooled if r["outcome"] == "POOLED_HQ"),
        pool_clusters_on_mag_reference=sum(1 for r in pooled if r["on_mag_reference"]),
        pool_clusters_same_references=sum(1 for r in pooled if r["same_references_as"]),
        contig_bp_assessed=sum(r["contig_bp"] for r in crow if r["n_contigs"]))


def write_report(path, run_dir, s, crow):
    pooled = sorted((r for r in crow if r["outcome"].startswith("POOLED")), key=lambda r: -r["contig_bp"])
    big_fail = sorted((r for r in crow if r["outcome"] == "FAILED_QC"), key=lambda r: -r["contig_bp"])[:10]
    L = [f"# Cluster genomes QC'd as MAGs: {os.path.basename(run_dir)}", "",
         f"Created {C.now_ct()} by `python -m mag_pipeline cluster-pool` (decision 8, 2026-12-05).", "",
         "A cluster genome has no sequence of its own, so the MAG filters (CheckM2 completeness >= 50 and "
         "contamination < 10 with GUNC pass; HQ >= 90 / < 5) are applied to its member contigs, one bin per "
         "cluster. Read-only clusters cannot be scored.", "",
         f"* Built cluster genomes: {s['clusters']:,}; outcomes: "
         + ", ".join(f"{k} {v:,}" for k, v in s["outcomes"].items()) + ".",
         f"* On a MAG's reference (flagged): {s['on_mag_reference']:,}; outcomes: "
         + ", ".join(f"{k} {v:,}" for k, v in s["on_mag_reference_outcomes"].items()) + ".",
         f"* Pool: {s['pool_mags']} KEEP MAGs ({s['pool_mags_hq']} HQ) of {s['mags']}, plus {s['pool_clusters']} "
         f"cluster genomes ({s['pool_clusters_hq']} HQ; {s['pool_clusters_on_mag_reference']} flagged on a MAG's "
         f"reference; {s['pool_clusters_same_references']} built from exactly a MAG's reference set).", "",
         "## Pooled cluster genomes", "",
         "| cluster | tier | member contigs | contig Mbp | read pairs | CheckM2 compl. | contam. | model | GUNC | outcome | flags |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in pooled:
        L.append(f"| {r['genome_key']} | {r['tier']} | {r['n_contigs']:,} | {r['contig_bp'] / 1e6:.2f} | "
                 f"{r['n_read_pairs']:,} | {r['checkm2_completeness']:.1f} | {r['checkm2_contamination']:.2f} | "
                 f"{r['checkm2_model']} | {r['gunc_pass']} | {r['outcome']} | "
                 f"{'; '.join(f for f in r['flags'] if not f.startswith(('cluster_genome', 'tier:'))) or '–'} |")
    if not pooled:
        L.append("| (none) |  |  |  |  |  |  |  |  |  |  |")
    L += ["", "## Largest cluster bins that failed", "",
          "| cluster | tier | member contigs | contig Mbp | CheckM2 compl. | contam. | GUNC | on a MAG's reference |",
          "|---|---|---|---|---|---|---|---|"]
    for r in big_fail:
        L.append(f"| {r['genome_key']} | {r['tier']} | {r['n_contigs']:,} | {r['contig_bp'] / 1e6:.2f} | "
                 f"{r['checkm2_completeness']} | {r['checkm2_contamination']} | {r['gunc_pass']} | "
                 f"{', '.join(r['on_mag_reference']) or '–'} |")
    L += ["", "Caveats: a cluster bin holds the unbinned contigs whose top hits clustered together; it is not a "
          "binned genome, and its reads are not in it. A pooled cluster on a MAG's reference is the MAG's species "
          "or kin; with `same_references_as` its genome object carries the same functions as that MAG's.", ""]
    with C.atomic_open(path) as fh:
        fh.write("\n".join(L))


def add_cli(sub):
    p = sub.add_parser(STAGE, help="decision 8: QC cluster genomes on their member contigs; flag those on a "
                                   "MAG's reference; write pool/manifest.json")
    p.add_argument("--run-dir", required=True)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--dry-run", action="store_true", help="count and flag only; run no QC")
    p.add_argument("--force", action="store_true", help="rewrite the bins and rerun CheckM2 and GUNC")
    p.add_argument("--clusters-subdir", default="clusters",
                   help="step-8 output to pool: greedy (the greedy stage; the driver's), clusters (default) or "
                        "clusters_v3 (cluster-merge, retired)")
    p.add_argument("--labels-only", action="store_true",
                   help="greedy layout: rewrite only pool/greedy_fold.tsv and .json (decision B's fold labels) from the "
                        "existing cluster_qc.tsv and manifest.json; no QC, the pool untouched")
    p.set_defaults(fn=lambda a: (relabel(a.run_dir, clusters_subdir=a.clusters_subdir, dry_run=a.dry_run)
                                 if a.labels_only else
                                 run(a.run_dir, threads=a.threads, dry_run=a.dry_run, force=a.force,
                                     clusters_subdir=a.clusters_subdir)))
