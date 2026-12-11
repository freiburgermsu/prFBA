"""Probabilistic genomes for the step-8 clusters that neither pool nor fold (`_c` genomes;
analysis/cluster_pgenome/RULE.md, declared 2026-12-08).

For each cluster that taxfold left unfolded, every member (read pairs and contigs) is scored
against every REFDB genome it hit in step 8's PAFs; a genome's score is the share of the
cluster's sequence it matches (sum of matched bases / sum of member lengths: the
length-weighted alignment score). The genomes within 0.5 x the top score (at most 5) are the
cluster's references; clusters selecting the same set share one probabilistic genome, built
with build_for_asv (fast builder, k/n) and named <sample>__cpg.<NNNN>, iterativeID
'{root}.{N}_c'.

Read only on the run dir and the shared caches (source genomes are read through a private
directory of symlinks; a reference missing from cache/genomes is dropped, never fetched).
Never touches clusters/synth, cluster.py, fragsearch.py or pipeline.py.

Run (from prFBA/, CACHE pointing at the shared mag_pipeline cache):
  CACHE=~/Documents/prFBA/mag_pipeline/cache ~/Documents/py_venv/bin/python -m \
      mag_pipeline.cluster_pgenome --run-dir <run> --clusters-subdir clusters \
      --taxfold-dir <taxfold out> --out-dir <dir> [--exclude-credited-from <parquet>]
"""
import argparse
import collections
import os
import re
import sys
import time

import numpy as np

from . import common as C
from . import taxfold as T

STAGE = "cluster_pgenome"
SUPPORT_REL = 0.5            # step 9's window (cluster.SUPPORT_REL), applied to the new score
MAX_REFS = 5                 # cluster.MAX_CONSENSUS
UNFOLDED = ("no_gtdb_lineage", "no_match", "nonpool_only", "tier_below", "above_genus")
ID_TOL = 1e-5
MIN_SCORE = 0.01             # amendment 1: abstain when no genome matches 1% of the cluster's bases
LOW_SCORE = 0.1              # amendment 1: flag (not gate) when S(top) < 0.1
ROOT_COLS = (("gtdb_Genus", "gtdb"), ("gtdb_Family", "gtdb"), ("Order", "ncbi"),
             ("Class", "ncbi"), ("Phylum", "ncbi"), ("Kingdom", "ncbi"))
DIGIT = re.compile(r"\d")


# ============================================================================ scoring
def accumulate(acc, cl, hits):
    """acc[cl][gid] += (matches, aligned_columns, 1) for one member's {gid: (score, m, cols)}."""
    d = acc[cl]
    for g, (_, m, b) in hits.items():
        v = d.get(g)
        if v is None:
            d[g] = [m, b, 1]
        else:
            v[0] += m
            v[1] += b
            v[2] += 1


def score_cluster(per_genome, bp):
    """[(gid, S, identity, coverage, n_members_hit)] sorted by S desc, identity desc, gid.
    S = matches / bp; identity = matches / aligned columns; coverage = aligned columns / bp."""
    out = []
    for g, (m, b, n) in per_genome.items():
        out.append((g, m / bp if bp else 0.0, (m / b) if b else 0.0,
                    (b / bp) if bp else 0.0, int(n)))
    out.sort(key=lambda t: (-t[1], -t[2], str(t[0])))
    return out


def select(scored, support_rel=SUPPORT_REL, max_refs=MAX_REFS, min_score=0.0):
    """The genomes with S >= support_rel x S(top), at most max_refs (scored is sorted); none
    when S(top) <= 0 or S(top) < min_score."""
    if not scored or scored[0][1] <= 0 or scored[0][1] < min_score:
        return []
    thr = support_rel * scored[0][1] - 1e-12
    return [s for s in scored if s[1] >= thr][:max_refs]


def iterative_root(lin_row):
    """The top reference's deepest label without a digit: GTDB genus, GTDB family, then NCBI
    order, class, phylum, kingdom; 'Unclassified' when none qualifies. Spaces -> '_'."""
    for col, _ in ROOT_COLS:
        v = T.clean_name((lin_row or {}).get(col))
        if v and not DIGIT.search(v):
            return v.replace(" ", "_")
    return "Unclassified"


def assign_iterative_ids(genomes):
    """genomes: [(key, root)] in key order -> {key: '{root}.{N}_c'}, N per root from 1."""
    n = collections.Counter()
    out = {}
    for key, root in genomes:
        n[root] += 1
        out[key] = f"{root}.{n[root]}_c"
    return out


# ============================================================================ inputs
def lineage_rows(path):
    return {r["gid"]: r for r in C.read_tsv(path)}


def credited_ordinals(path):
    import pyarrow.parquet as pq
    t = pq.read_table(path, columns=["read_ordinal", "status"]).to_pandas()
    return np.unique(t.read_ordinal[t.status.isin(T.CREDITED)].to_numpy(np.int64))


def scope_members(run_dir, clusters_subdir, taxfold_dir, exclude):
    """(scope clusters {cluster: taxfold row}, members DataFrame) for the unfolded clusters;
    sampled pairs whose ordinal is in `exclude` (sorted) are dropped."""
    import pyarrow.parquet as pq
    tf = {int(r["cluster"]): r for r in C.read_tsv(os.path.join(taxfold_dir, "clusters.tsv"))
          if r.get("reason") in UNFOLDED}
    fc = pq.read_table(os.path.join(run_dir, clusters_subdir, "fragment_clusters.parquet"),
                       columns=["fragment", "kind", "length", "cluster", "best_gid",
                                "best_identity", "status"]).to_pandas()
    fc = fc[(fc.status == "clustered") & fc.cluster.notna()].copy()
    fc["cluster"] = fc.cluster.astype(np.int64)
    fc = fc[fc.cluster.isin(list(tf))]
    is_rp = (fc.kind == "read_pair").to_numpy()
    ords = np.full(len(fc), -1, np.int64)
    ords[is_rp] = fc.fragment[is_rp].map(T.read_ordinal_of).to_numpy(np.int64)
    drop = np.zeros(len(fc), bool)
    if exclude is not None and len(exclude):
        pos = np.searchsorted(exclude, ords)
        drop = is_rp & (pos < len(exclude)) & (exclude[np.minimum(pos, len(exclude) - 1)] == ords)
    fc["read_ordinal"] = ords
    fc["dropped_credited"] = drop
    return tf, fc


# ============================================================================ PAF pass
def score_members(work, members):
    """Per-cluster per-genome accumulators from step 8's PAFs, plus the join check against
    fragment_clusters (best_gid, best_identity). members: scope_members()'s frame (kept rows)."""
    from . import cluster as K
    pool = np.load(os.path.join(work, "pool.npz"), allow_pickle=False)
    cidx = {n: i for i, n in enumerate(pool["contig_names"].tolist())}
    pidx = {int(o): j for j, o in enumerate(pool["read_ordinal"].tolist())}
    want_c, want_p = {}, {}
    for r in members.itertuples(index=False):
        if r.kind == "contig":
            want_c[cidx[r.fragment]] = r
        else:
            want_p[pidx[int(r.read_ordinal)]] = r
    acc = collections.defaultdict(dict)
    check = dict(n=0, gid_mismatch=0, identity_mismatch=0, examples=[])

    def verify(r, hits):
        st, _, bg, bi, _ = K.decide_tophits(hits)
        check["n"] += 1
        if str(bg) != str(r.best_gid):
            check["gid_mismatch"] += 1
            if len(check["examples"]) < 5:
                check["examples"].append([r.fragment, str(bg), str(r.best_gid)])
        elif bi is None or abs(float(bi) - float(r.best_identity)) > ID_TOL:
            check["identity_mismatch"] += 1
            if len(check["examples"]) < 5:
                check["examples"].append([r.fragment, bi, float(r.best_identity)])

    seen_c = set()
    for q, _, blocks in K.iter_paf_runs(os.path.join(work, "contigs.paf.gz")):
        i = int(q[1:])
        r = want_c.get(i)
        if r is None:
            continue
        h = K.genome_hits(blocks)
        verify(r, h)
        accumulate(acc, r.cluster, h)
        seen_c.add(i)
    cur, mates = None, []

    def close():
        r = want_p.get(cur)
        if r is not None:
            h = K.merge_mates(*mates)
            verify(r, h)
            accumulate(acc, r.cluster, h)
            seen_p.add(cur)

    seen_p = set()
    for q, _, blocks in K.iter_paf_runs(os.path.join(work, "reads.paf.gz")):
        base, _, _ = q.rpartition("/")
        j = int(base[1:])
        if j != cur:
            if cur is not None:
                close()
            cur, mates = j, []
        if j in want_p:
            mates.append(K.genome_hits(blocks))
    if cur is not None:
        close()
    check["members_without_paf_rows"] = (len(set(want_c) - seen_c) + len(set(want_p) - seen_p))
    return acc, check


# ============================================================================ build
def source_dirs(cache_dir=None, extra=()):
    """Read-only source genome caches, searched in order: the pipeline cache, then the shared
    BV-BRC cache (refs.ensure_genome's order; nothing is linked or fetched into either), then
    `extra` (e.g. a private cache of genomes fetched for these builds; RULE amendment 3)."""
    extra = [os.path.abspath(d) for d in extra]
    if cache_dir:
        return [os.path.abspath(cache_dir), *extra]
    shared = C.SHARED_GENOME_CACHE
    if not os.path.isdir(shared):          # a worktree has no bvbrc_cache; use the main tree's
        shared = os.path.join(C.DOCS, "prFBA", "bvbrc_cache", "kbase_genome_cache")
    return [C.GENOME_CACHE, shared, *extra]


def find_source(gid, dirs):
    for d in dirs:
        p = os.path.join(d, f"{gid}.json")
        if os.path.isfile(p):
            return os.path.realpath(p)
    return None


def dna_coverage(path):
    """Features and CDSs of a built genome object, and how many carry DNA / a protein."""
    g = C.read_json(path)
    out = {}
    for part in ("features", "cdss"):
        fs = g.get(part) or []
        out[part] = len(fs)
        out[f"{part}_with_dna"] = sum(1 for f in fs if f.get("dna_sequence"))
        out[f"{part}_with_protein"] = sum(1 for f in fs if f.get("protein_translation"))
    out["dna_size"] = g.get("dna_size")
    out["object_bytes"] = os.path.getsize(path)
    return out


def build_genomes(genomes, out_dir, dirs, only=None, gene_seqs_store=None):
    """build_for_asv for each genome record (key -> selection record), source genomes read
    through out_dir/.source_links (symlinks into the read-only caches); returns {key: entry}.
    only: build just these keys (a smoke test); the rest get no entry. gene_seqs_store: a
    gene_seqs.py store; the source genomes then carry their BV-BRC gene DNA and proteins
    (RULE amendment 4) and each entry records the object's coverage ('gene_dna')."""
    import contextlib
    import build_synthetic_genomes as BSG
    from . import gene_seqs as G
    from . import synth as S
    links = os.path.join(out_dir, ".source_links")
    os.makedirs(links, exist_ok=True)
    for d in ("genome_objects", "taxonomies", "provenance"):
        os.makedirs(os.path.join(out_dir, d), exist_ok=True)
    entries = {}
    with S._cwd(out_dir):
        BSG._patch_taxonomy_viz()
        for key, rec in genomes.items():
            if only and key not in only:
                continue
            t0 = time.time()
            keep, missing = [], []
            for s in rec["selected"]:
                g = str(s["genome_id"])
                src = find_source(g, dirs)
                if src:
                    dst = os.path.join(links, f"{g}.json")
                    if not os.path.lexists(dst):
                        os.symlink(src, dst)
                    keep.append(s)
                else:
                    missing.append(g)
            src_counts = {}
            if keep:
                ctx = G.patch(gene_seqs_store, src_counts) if gene_seqs_store else contextlib.nullcontext()
                with ctx:
                    e = BSG.build_for_asv(key, dict(rec, selected=keep), genome_cache_dir=links,
                                          builder="fast", pfunc=None, digests={})
            else:
                e = {"status": "failed", "tier": rec["tier"],
                     "reason": "no reference in the genome cache"}
            e["missing_from_cache"] = missing
            if e.get("status") == "built" and missing:
                e["status"] = "partial"           # step 9's word for a build missing references
            e["build_seconds"] = round(time.time() - t0, 2)
            if e.get("status") in ("built", "partial"):
                e["genome_path"] = os.path.join(out_dir, e["genome_file"])
                e["genome_object_path"] = os.path.join(out_dir, "genome_objects", f"{key}.json")
                if gene_seqs_store:
                    e["gene_dna"] = dict(dna_coverage(e["genome_object_path"]),
                                         sources=src_counts,
                                         sources_not_in_store=sorted(g for g, n in src_counts.items()
                                                                     if not n["in_store"]))
            entries[key] = e
    return entries


def gene_dna_summary(manifest, genomes):
    """Totals of the per-genome gene_dna records."""
    recs = [manifest[k]["gene_dna"] for k in genomes if manifest[k].get("gene_dna")]
    tot = collections.Counter()
    for r in recs:
        for c in ("features", "features_with_dna", "features_with_protein", "cdss", "cdss_with_dna",
                  "object_bytes"):
            tot[c] += r[c] or 0
    shares = sorted(r["features_with_dna"] / max(r["features"], 1) for r in recs)
    return dict(n_genomes=len(recs), **tot,
                feature_dna_share=tot["features_with_dna"] / max(tot["features"], 1),
                min_genome_dna_share=shares[0] if shares else None,
                genomes_below_0_99=sum(1 for x in shares if x < 0.99),
                genomes_with_sources_not_in_store=sum(1 for r in recs if r["sources_not_in_store"]))


def selection_record(key, refs, tier, lin, flags, block):
    sel, fams = [], set()
    for i, (g, s, ident, cov, n) in enumerate(refs, 1):
        row = lin.get(g) or {}
        fam = T.clean_name(row.get("gtdb_Family")) or T.clean_name(row.get("Family"))
        fams.add(fam)
        sel.append(dict(rank=i, genome_id=g, taxon_id=int(g.split(".")[0]) if "." in g else None,
                        organism=T.clean_name(row.get("gtdb_Species")) or row.get("organism") or g,
                        score=round(s, 6), identity=round(ident, 4), coverage=round(cov, 4),
                        n_members_hit=n,
                        lineage={"Family": fam,
                                 "Genus": T.clean_name(row.get("gtdb_Genus"))
                                 or T.clean_name(row.get("Genus")),
                                 "Species": T.clean_name(row.get("gtdb_Species"))
                                 or T.clean_name(row.get("Species"))}))
    return dict(fragment=key, select_mode="cluster_lw_score", tier=tier, n_selected=len(sel),
                selected=sel, best_identity=round(refs[0][2], 4) if refs else None, flags=flags,
                consensus_family=next(iter(fams)) if len(fams) == 1 else None, cluster=block)


def run(run_dir, clusters_subdir, taxfold_dir, out_dir, *, lineages=None,
        exclude_credited_from=None, cache_dir=None, build=True, build_dir=None,
        build_only=None, extra_cache_dirs=(), gene_seqs_store=None):
    from . import cluster as K
    run_dir = os.path.abspath(run_dir)
    out_dir = os.path.abspath(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    rj = C.read_json(os.path.join(run_dir, "run.json"))
    sample = rj.get("sample") or os.path.basename(run_dir).split(".")[0]
    lineages = lineages or os.path.join(C.CACHE_ROOT, "refdb", "lineages.tsv")
    dirs = source_dirs(cache_dir, extra_cache_dirs)
    lin = lineage_rows(lineages)
    cs = C.read_json(os.path.join(run_dir, clusters_subdir, "summary.json"))
    rp = cs["pool"]["reads"]
    scale = rp["n_pool_before_cap"] / rp["n_pool"]

    excl = [credited_ordinals(os.path.join(run_dir, "recruit", "read_assignments.parquet"))]
    if exclude_credited_from:
        excl.append(credited_ordinals(exclude_credited_from))
    exclude = np.unique(np.concatenate(excl))
    tf, fc = scope_members(run_dir, clusters_subdir, taxfold_dir, exclude)
    kept = fc[~fc.dropped_credited]
    C.log(f"{len(tf)} unfolded clusters; {len(kept):,} members kept "
          f"({int(fc.dropped_credited.sum()):,} credited pairs dropped)", STAGE)
    acc, check = score_members(os.path.join(run_dir, clusters_subdir, "work"), kept)
    C.log(f"join check: {check['n']:,} members, {check['gid_mismatch']} best_gid and "
          f"{check['identity_mismatch']} identity mismatches", STAGE)
    if check["gid_mismatch"] or check["identity_mismatch"] or check["members_without_paf_rows"]:
        C.write_json(os.path.join(out_dir, "join_check_failed.json"), check)
        raise RuntimeError(f"join check failed: {check}")

    bp = kept.groupby("cluster").length.sum().to_dict()
    n_rp = kept[kept.kind == "read_pair"].groupby("cluster").size().to_dict()
    n_ct = kept[kept.kind == "contig"].groupby("cluster").size().to_dict()
    n_drop = fc[fc.dropped_credited].groupby("cluster").size().to_dict()
    mag_sets = {tuple(sorted(r)): m for m, r in
                T.selected_refs(C.read_json(os.path.join(run_dir, "final", "selection.json"))).items()
                if r}
    rows, groups = [], collections.defaultdict(list)
    for cl in sorted(tf):
        r = tf[cl]
        scored = score_cluster(acc.get(cl, {}), bp.get(cl, 0))
        refs = select(scored, min_score=MIN_SCORE)
        tier = K.tier_of(refs[0][2]) if refs else "below"
        refset = tuple(sorted(g for g, *_ in refs)) if refs and tier != "below" else None
        s_top = scored[0][1] if scored else 0.0
        abstain = ("" if refset else "no_hit" if not scored else
                   "score_below_floor" if s_top < MIN_SCORE else "tier_below")
        rows.append(dict(cluster=cl, reason=r["reason"], outcome=r["outcome"],
                         cluster_tier_step8=r["tier"], top_step8=r["top"],
                         n_read_pairs=int(n_rp.get(cl, 0)), n_contigs=int(n_ct.get(cl, 0)),
                         n_dropped_credited=int(n_drop.get(cl, 0)), bp=int(bp.get(cl, 0)),
                         pairs=round(n_rp.get(cl, 0) * scale, 1),
                         S_top=round(s_top, 6), tier=tier, abstain=abstain,
                         selected=";".join(g for g, *_ in refs) if refset else "",
                         top10=";".join(f"{g}:{s:.4f}:{i:.4f}:{c:.4f}:{n}"
                                        for g, s, i, c, n in scored[:10]),
                         genome_key=""))
        if refset:
            groups[refset].append((cl, refs))
    # genomes: one per reference set, keyed by pairs desc
    order = sorted(groups, key=lambda rs: (-sum(n_rp.get(c, 0) for c, _ in groups[rs]), rs))
    keys = {rs: f"{sample}{C.MAG_SEP}cpg.{i:04d}" for i, rs in enumerate(order, 1)}
    roots = [(keys[rs], iterative_root(lin.get(groups[rs][0][1][0][0]))) for rs in order]
    iids = assign_iterative_ids(roots)
    by_cluster = {c: keys[rs] for rs in order for c, _ in groups[rs]}
    for row in rows:
        row["genome_key"] = by_cluster.get(row["cluster"], "")
    genomes, meta = {}, {}
    for rs in order:
        key = keys[rs]
        members = groups[rs]
        # the record's per-genome values: from the cluster with the most bp in the group
        lead = max(members, key=lambda t: (bp.get(t[0], 0), -t[0]))
        flags = ["cluster_lw_score", "uncalibrated", "_c"]
        top = lead[1][0]
        phyla = {(lin.get(g) or {}).get("Phylum") or "" for g, *_ in lead[1]}
        if top[1] < LOW_SCORE:
            flags.append("low_score")
        if len(phyla) > 1:
            flags.append("mixed_phyla")
        present = [find_source(g, dirs) is not None for g, *_ in lead[1]]
        if not any(present):
            flags.append("no_reference_in_caches")
        elif not present[0]:
            flags.append("top_reference_missing")
        if rs in mag_sets:
            flags.append(f"same_references_as:{mag_sets[rs]}")
        reasons = sorted({tf[c]["reason"] for c, _ in members})
        block = dict(clusters=[c for c, _ in members], reasons=reasons,
                     n_read_pairs=sum(n_rp.get(c, 0) for c, _ in members),
                     n_contigs=sum(n_ct.get(c, 0) for c, _ in members),
                     bp=sum(bp.get(c, 0) for c, _ in members),
                     pairs=sum(n_rp.get(c, 0) for c, _ in members) * scale,
                     lead_cluster=lead[0],
                     rule=dict(score="sum matched bases / sum member bp", support_rel=SUPPORT_REL,
                               max_refs=MAX_REFS, tiers=K.TIERS))
        tier = K.tier_of(lead[1][0][2])
        genomes[key] = selection_record(key, lead[1], tier, lin, flags, block)
        meta[key] = dict(iterativeID=iids[key], **block, flags=flags,
                         S_top=top[1], identity_top=top[2], coverage_top=top[3],
                         n_phyla=len(phyla),
                         n_families_ncbi=len({(lin.get(g) or {}).get("Family") or ""
                                              for g, *_ in lead[1]}))
    C.write_json(os.path.join(out_dir, "selection.json"), genomes)
    C.write_tsv(os.path.join(out_dir, "cluster_scores.tsv"), rows, list(rows[0]) if rows else [])
    build_dir = os.path.abspath(build_dir or os.path.join(out_dir, "build"))
    gene_seqs_store = os.path.abspath(gene_seqs_store) if gene_seqs_store else None
    entries = (build_genomes(genomes, build_dir, dirs, only=build_only, gene_seqs_store=gene_seqs_store)
               if build else {})
    in_cache = {k: [s["genome_id"] for s in g["selected"] if not find_source(s["genome_id"], dirs)]
                for k, g in genomes.items()}
    manifest = {"_meta": {"stage": STAGE, "created": C.now_ct(), "run_dir": run_dir,
                          "build_dir": build_dir if build else None,
                          "clusters_subdir": clusters_subdir, "taxfold_dir": taxfold_dir,
                          "rule": "analysis/cluster_pgenome/RULE.md"}}
    for key in genomes:
        manifest[key] = dict(entries.get(key, {"status": "not_built"}), **meta[key])
    C.write_json(os.path.join(out_dir, "manifest.json"), manifest)
    C.write_tsv(os.path.join(out_dir, "genomes.tsv"),
                [dict(genome_key=k, iterativeID=meta[k]["iterativeID"],
                      status=manifest[k].get("status"), tier=genomes[k]["tier"],
                      n_selected=genomes[k]["n_selected"],
                      selected=";".join(s["genome_id"] for s in genomes[k]["selected"]),
                      family=genomes[k]["selected"][0]["lineage"]["Family"],
                      genus=genomes[k]["selected"][0]["lineage"]["Genus"],
                      n_clusters=len(meta[k]["clusters"]), reasons=";".join(meta[k]["reasons"]),
                      n_read_pairs=meta[k]["n_read_pairs"], n_contigs=meta[k]["n_contigs"],
                      bp=meta[k]["bp"], pairs=round(meta[k]["pairs"], 1),
                      S_top=round(meta[k]["S_top"], 6),
                      identity_top=round(meta[k]["identity_top"], 4),
                      coverage_top=round(meta[k]["coverage_top"], 4),
                      n_phyla=meta[k]["n_phyla"], n_families_ncbi=meta[k]["n_families_ncbi"],
                      n_features=manifest[k].get("n_features"),
                      dna_share=(round(manifest[k]["gene_dna"]["features_with_dna"]
                                       / max(manifest[k]["gene_dna"]["features"], 1), 4)
                                 if manifest[k].get("gene_dna") else None),
                      flags=";".join(meta[k]["flags"])) for k in genomes],
                ["genome_key", "iterativeID", "status", "tier", "n_selected", "selected",
                 "family", "genus", "n_clusters", "reasons", "n_read_pairs", "n_contigs", "bp",
                 "pairs", "S_top", "identity_top", "coverage_top", "n_phyla", "n_families_ncbi",
                 "n_features", "dna_share", "flags"])
    tiers = collections.Counter(r["tier"] for r in rows)
    summary = {
        "stage": STAGE, "created": C.now_ct(), "run_dir": run_dir, "sample": sample,
        "clusters_subdir": clusters_subdir, "taxfold_dir": os.path.abspath(taxfold_dir),
        "exclude_credited_from": exclude_credited_from, "scale": scale,
        "join_check": check,
        "n_scope_clusters": len(tf),
        "scope_by_reason": dict(collections.Counter(r["reason"] for r in tf.values())),
        "members": {"kept": int(len(kept)), "dropped_credited": int(fc.dropped_credited.sum()),
                    "read_pairs": int((kept.kind == "read_pair").sum()),
                    "contigs": int((kept.kind == "contig").sum())},
        "cluster_tiers": dict(tiers),
        "cluster_abstain": dict(collections.Counter(r["abstain"] or "selected" for r in rows)),
        "abstained_pairs": {a: round(sum(r["pairs"] for r in rows if r["abstain"] == a), 1)
                            for a in {r["abstain"] for r in rows} if a},
        "flag_counts": dict(collections.Counter(f for k in genomes for f in meta[k]["flags"])),
        "min_score": MIN_SCORE, "low_score": LOW_SCORE,
        "n_genomes": len(genomes),
        "n_selected_distribution": dict(collections.Counter(g["n_selected"]
                                                            for g in genomes.values())),
        "build_status": dict(collections.Counter(manifest[k].get("status") for k in genomes)),
        "same_references_as_mag": sum(1 for k in genomes
                                      if any(f.startswith("same_references_as:")
                                             for f in meta[k]["flags"])),
        "source_dirs": dirs,
        "gene_seqs_store": gene_seqs_store,
        "gene_dna": gene_dna_summary(manifest, genomes) if gene_seqs_store and build else None,
        "references_missing_from_caches": {k: v for k, v in in_cache.items() if v},
        "inputs": {"lineages": C.file_stamp(lineages),
                   "taxfold_clusters": C.file_stamp(os.path.join(taxfold_dir, "clusters.tsv")),
                   "exclude_credited_from": C.file_stamp(exclude_credited_from)
                   if exclude_credited_from else None},
        "code": C.code_provenance(),
    }
    C.write_json(os.path.join(out_dir, "summary.json"), summary)
    C.log(f"done: {len(genomes)} _c genomes from {len(tf)} clusters; {out_dir}", STAGE)
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--clusters-subdir", default="clusters_v3")
    ap.add_argument("--taxfold-dir", required=True, help="a taxfold --out-dir (its clusters.tsv)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--lineages")
    ap.add_argument("--exclude-credited-from",
                    help="another read_assignments.parquet whose credited pairs are dropped too")
    ap.add_argument("--cache-dir", help="one source genome cache (default: the pipeline cache, "
                    "then the shared BV-BRC cache; read only)")
    ap.add_argument("--no-build", action="store_true")
    ap.add_argument("--build-dir", help="where genome objects go (default <out-dir>/build); keep "
                    "it out of git: the objects are large and the source links are absolute")
    ap.add_argument("--build-only", nargs="+", help="build just these genome keys (smoke test)")
    ap.add_argument("--extra-cache-dir", action="append", default=[],
                    help="another read-only source genome cache, searched last (repeatable)")
    ap.add_argument("--gene-seqs-store", help="a gene_seqs.py store: the genomes then carry the "
                    "BV-BRC gene DNA and proteins of their references (RULE amendment 4)")
    a = ap.parse_args(argv)
    run(a.run_dir, a.clusters_subdir, a.taxfold_dir, a.out_dir, lineages=a.lineages,
        exclude_credited_from=a.exclude_credited_from, cache_dir=a.cache_dir,
        build=not a.no_build, build_dir=a.build_dir, build_only=a.build_only,
        extra_cache_dirs=a.extra_cache_dir, gene_seqs_store=a.gene_seqs_store)


if __name__ == "__main__":
    sys.exit(main())
