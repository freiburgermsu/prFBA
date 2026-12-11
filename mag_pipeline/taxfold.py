"""Taxonomic fold: read pairs of the step-8 clusters that do not become pool genomes, folded
onto the pool members of the same GTDB taxon (analysis/taxfold/RULE.md, declared 2026-12-07).

Read-only on the run dir, the campaign dir and cache/refdb/lineages.tsv; writes only to --out-dir.
It reads lineages.tsv directly and never calls refdb.manifest_info() or fragments.estimate(),
which can rebuild files in the shared cache.

Outputs (--out-dir):
  targets.tsv     one row per pool member: own pairs, folded pairs by rank, total, shares
  clusters.tsv    one row per in-scope cluster: TOP, its GTDB lineage, tier, pairs, fold rank,
                  targets, or the reason it was not folded
  clade_mass.tsv  unfolded in-scope mass by reason and TOP family/genus
  summary.json    totals, the remainder by reason, the LOW_IDENTITY diagnostic, provenance

Run (from prFBA/):
  ~/Documents/py_venv/bin/python -m mag_pipeline.taxfold --run-dir mag_pipeline/runs/R2A_B_H2O.v2 \
      --clusters-subdir clusters --out-dir <dir>
"""
import argparse
import collections
import os
import sys

import numpy as np

from . import common as C

STAGE = "taxfold"
RANKS = ("species", "genus", "family")                       # finest first
GTDB_COL = {"species": "gtdb_Species", "genus": "gtdb_Genus", "family": "gtdb_Family"}
TIER_RANKS = {"species": ("species", "genus", "family"), "genus": ("genus", "family"),
              "family": ("family",), "below": ()}
FOLD_OUTCOMES = ("too_small", "FAILED_QC", "NOT_ASSESSABLE")
POOLED = ("POOLED_HQ", "POOLED_MQ")
CREDITED = frozenset({"RECRUITED", "CLUSTER_CREDIT"})       # == cluster.CREDITED (tested)
EMPTY = frozenset({"", "nan", "na", "none", "null"})
FOLD_RANKS = ("species", "genus")     # Andrew 2026-12-09: fold at genus or finer only, everywhere
REASONS = ("no_gtdb_lineage", "tier_below", "above_genus", "nonpool_only", "no_match")

TARGET_COLUMNS = ("target", "kind", "references", "gtdb_family", "gtdb_genus", "gtdb_species",
                  "own_pairs", "own_binned", "own_credited", "credited_tier_L", "fold_species",
                  "fold_genus",
                  "fold_family", "fold_total", "total_pairs", "own_share", "total_share",
                  "fold_over_own", "folded_low_identity_same_mag")
CLUSTER_COLUMNS = ("cluster", "outcome", "tier", "top", "gtdb_family", "gtdb_genus",
                   "gtdb_species", "n_sampled", "pairs", "fold_rank", "fold_targets", "fold_kind",
                   "reason", "nonpool_match", "above_genus_match")
CLADE_COLUMNS = ("reason", "gtdb_family", "gtdb_genus", "n_clusters", "n_sampled", "pairs")


# ============================================================================ taxonomy
def clean_name(v):
    if v is None:
        return None
    s = str(v).strip()
    return None if s.lower() in EMPTY else s


def gtdb_lineages(path):
    """gid -> {rank: GTDB name or None}; only genomes with a GTDB lineage (any gtdb_* name)."""
    out = {}
    for r in C.read_tsv(path):
        lin = {k: clean_name(r.get(col)) for k, col in GTDB_COL.items()}
        if any(lin.values()):
            out[r["gid"]] = lin
    return out


def allowed_ranks(tier):
    return TIER_RANKS.get(tier, ())


def cap_lineage(lin, tier):
    """A target reference's lineage cut to its owner's step-1 tier (recruit.py's rule for MAG
    lineages): a genus-tier reference is another species, so its species name is dropped; a
    family-tier one keeps only the family. tier None: unchanged."""
    if not lin or tier is None:
        return lin
    keep = allowed_ranks(tier)
    return {r: (v if r in keep else None) for r, v in lin.items()}


def match(top_lin, target_lins, ranks):
    """Finest rank in `ranks` (RANKS order) at which some target shares TOP's name.
    target_lins: {target: [lineage, ...]}. Returns (rank, sorted targets) or (None, [])."""
    if not top_lin:
        return None, []
    for rank in RANKS:
        if rank not in ranks:
            continue
        name = top_lin.get(rank)
        if not name:
            continue
        hit = sorted(t for t, lins in target_lins.items()
                     if any(lin and lin.get(rank) == name for lin in lins))
        if hit:
            return rank, hit
    return None, []


def split(mass, targets, own):
    """mass split over targets in proportion to own[target]; equally if all are 0."""
    w = np.array([max(float(own.get(t, 0.0)), 0.0) for t in targets])
    if not len(targets):
        return {}
    if w.sum() <= 0:
        w = np.ones(len(targets))
    return {t: mass * x / w.sum() for t, x in zip(targets, w)}


# ============================================================================ own pairs
def load_mask(path, n):
    return np.unpackbits(np.load(path))[:n].astype(bool)


def binned_pairs(campaign_dir, sample, contig_mag, mags):
    """Per-MAG binned pairs: raw pairs outside the unassembled mask with >= 1
    assembly.mappings.parquet row on a final-MAG contig, each given to the MAG of its
    highest-scoring such row (ties between MAGs split equally). Returns (pairs array over
    `mags`, stats, binned mask)."""
    import pyarrow.parquet as pq
    cd = campaign_dir
    uj = C.read_json(os.path.join(cd, f"{sample}.unassembled.json"))
    n = int(uj["pairs"])
    un = load_mask(os.path.join(cd, f"{sample}.unassembled.mask.npy"), n)
    meta = C.read_json(os.path.join(cd, f"{sample}.assembly.mappings.meta.json"))
    names = [c.split("::", 1)[-1] for c in meta["contigs"]]
    mi = {m: i for i, m in enumerate(mags)}
    cmag = np.array([mi.get(contig_mag.get(c), -1) for c in names], np.int64)
    pf = pq.ParquetFile(os.path.join(cd, f"{sample}.assembly.mappings.parquet"))
    any_row = np.zeros(n, bool)
    ro_l, mg_l, sc_l = [], [], []
    for g in range(pf.metadata.num_row_groups):
        t = pf.read_row_group(g, columns=["read_ordinal", "contig_id", "score"])
        ro = t.column("read_ordinal").to_numpy()
        ci = t.column("contig_id").to_numpy()
        sc = t.column("score").to_numpy()
        any_row[ro] = True
        m = cmag[ci]
        keep = (m >= 0) & ~un[ro]
        ro_l.append(ro[keep].astype(np.int64))
        mg_l.append(m[keep])
        sc_l.append(sc[keep].astype(np.int64))
    ro = np.concatenate(ro_l) if ro_l else np.zeros(0, np.int64)
    mg = np.concatenate(mg_l) if mg_l else np.zeros(0, np.int64)
    sc = np.concatenate(sc_l) if sc_l else np.zeros(0, np.int64)
    per_mag = np.zeros(len(mags))
    binned = np.zeros(n, bool)
    if len(ro):
        order = np.lexsort((-sc, ro))
        ro, mg, sc = ro[order], mg[order], sc[order]
        starts = np.flatnonzero(np.r_[True, ro[1:] != ro[:-1]])
        best = np.repeat(sc[starts], np.diff(np.r_[starts, len(ro)]))
        top = sc == best
        key = np.unique(ro[top] * (len(mags) + 1) + mg[top])
        kro, kmg = key // (len(mags) + 1), key % (len(mags) + 1)
        _, inv, cnt = np.unique(kro, return_inverse=True, return_counts=True)
        per_mag = np.bincount(kmg, weights=1.0 / cnt[inv], minlength=len(mags))
        binned[np.unique(ro)] = True
    asm = ~un
    stats = {"pairs": n, "unassembled": int(un.sum()), "binned_pairs": int(binned.sum()),
             "assembled_without_rows": int((asm & ~any_row).sum()),
             "binned_contigs_in_index": int((cmag >= 0).sum()),
             "binned_contigs_not_in_index": len(set(contig_mag) - set(names)),
             "rule": "outside the unassembled mask and >= 1 assembly.mappings.parquet row on a "
                     "final-MAG contig; MAG of the highest-scoring such row, ties split"}
    return per_mag, stats, binned


def credited_pairs(ra_path):
    """Per-MAG credited step-6 pairs (status in CREDITED: since 2026-12-08 that includes the
    P and L read-credit tiers, column credit_tier). per_mag counts P (and every credited row
    without a tier, i.e. pre-tier tables); per_mag_l counts tier L, which is reported in its own
    column and is NOT part of a target's own pairs or of the fold's split weights (Andrew
    2026-12-08: keep the increased read abundance as a separate column). Also the status counts, the credit_tier counts
    when the column exists, for LOW_IDENTITY rows read_ordinal -> mag (the diagnostic), and the
    sorted ordinals of every credited pair (never folded: RULE.md amendment 4)."""
    import pyarrow.parquet as pq
    names = pq.ParquetFile(ra_path).schema_arrow.names
    cols = ["read_ordinal", "mag", "status"] + (["credit_tier"] if "credit_tier" in names else [])
    t = pq.read_table(ra_path, columns=cols).to_pandas()
    cred = t[t.status.isin(CREDITED)]
    is_l = (cred.credit_tier == "L") if "credit_tier" in cred else np.zeros(len(cred), bool)
    per_mag = cred[~is_l].groupby("mag").size().to_dict()          # P (and pre-tier RECRUITED)
    per_mag_l = cred[is_l].groupby("mag").size().to_dict()          # tier L: its own column
    low = t[t.status == "LOW_IDENTITY"][["read_ordinal", "mag"]]
    tiers = (cred.credit_tier.fillna("").value_counts().to_dict()
             if "credit_tier" in cred else None)
    return dict(per_mag={k: float(v) for k, v in per_mag.items()},
                per_mag_l={k: float(v) for k, v in per_mag_l.items()},
                status=t.status.value_counts().to_dict(), rows=int(len(t)), credit_tiers=tiers,
                low_mag=low.set_index("read_ordinal")["mag"],
                credited_ordinals=np.unique(cred.read_ordinal.to_numpy(np.int64)))


# ============================================================================ inputs
def selected_refs(selection):
    """MAG -> step-1 references (decisions with disposition 'selected')."""
    return {m: [d["genome_id"] for d in v.get("decisions", []) if d.get("disposition") == "selected"]
            for m, v in selection.items()}


def split_list(s):
    return [x for x in (s or "").replace(",", ";").split(";") if x]


def load_clusters(run_dir, clusters_subdir, exclude_ordinals=None):
    """Cluster records with outcome (pool outcome for built clusters, clusters.tsv status
    otherwise) and sampled read pairs; plus the cluster_qc rows by cluster id. Sampled read pairs
    whose ordinal is in exclude_ordinals (sorted; pairs step 6 credits now) are dropped before
    counting, and their number is returned in frag_counts['read_pair|clustered_now_credited']."""
    import pyarrow.parquet as pq
    cdir = os.path.join(run_dir, clusters_subdir)
    rows = C.read_tsv(os.path.join(cdir, "clusters.tsv"))
    qc = {r["cluster"]: r for r in C.read_tsv(os.path.join(run_dir, "pool", "cluster_qc.tsv"))}
    fc = pq.read_table(os.path.join(cdir, "fragment_clusters.parquet"),
                       columns=["fragment", "kind", "cluster", "status"]).to_pandas()
    rp = fc[(fc.kind == "read_pair") & (fc.status == "clustered")]
    n_excl = 0
    if exclude_ordinals is not None and len(exclude_ordinals) and len(rp):
        ords = rp.fragment.map(read_ordinal_of).to_numpy(np.int64)
        pos = np.searchsorted(exclude_ordinals, ords)
        hit = (pos < len(exclude_ordinals)) & (
            exclude_ordinals[np.minimum(pos, len(exclude_ordinals) - 1)] == ords)
        n_excl = int(hit.sum())
        rp = rp[~hit]
    n_by = rp.cluster.astype(np.int64).value_counts().to_dict()
    out = []
    for r in rows:
        cid = r["cluster"]
        q = qc.get(cid)
        if r.get("status") == "built" and q is None:
            raise ValueError(f"cluster {cid} is built but has no cluster_qc row: pool/ was built "
                             f"on another cluster set than {clusters_subdir}/")
        tops = split_list(r.get("top_gids"))
        out.append(dict(cluster=int(cid), status=r.get("status"),
                        outcome=q["outcome"] if q else r.get("status"), tier=r.get("tier"),
                        top=tops[0] if tops else None, genome_key=r.get("genome_key"),
                        n_sampled=int(n_by.get(int(cid), 0))))
    frag_counts = {f"{k}|{s}": int(v)
                   for (k, s), v in fc.groupby(["kind", "status"]).size().to_dict().items()}
    frag_counts["read_pair|clustered_now_credited"] = n_excl
    return out, qc, rp, frag_counts


def read_ordinal_of(fragment):
    return int(fragment.rsplit("|", 1)[-1])


# ============================================================================ fold
def fold(clusters, lin, targets, nonpool, own, scale, tiers=None, nonpool_fold=False,
         fold_ranks=FOLD_RANKS):
    """clusters: load_clusters records; lin: gtdb_lineages(); targets / nonpool: {name:
    [references]}; own: {target or non-pool MAG: own pairs}; tiers: {name: step-1 tier}
    (cap_lineage; amendment 2026-12-08). nonpool_fold (amendment 6): a cluster that matches no
    pool target but matches a non-pool MAG (one that failed the pool QC) folds onto that MAG,
    fold_kind 'nonpool', instead of staying unfolded as 'nonpool_only'. Pool targets always
    come first. fold_ranks (2026-12-09, Andrew: "only fold at the genus-level in all places"):
    the ranks a fold may use, FOLD_RANKS by default; a cluster that would match only at a
    coarser rank its tier allows (family) stays unfolded, reason 'above_genus', with that match
    in above_genus_match ('<kind>:<rank>:<targets>'). RANKS reproduces the earlier rule.
    Returns (per-cluster records, fold[target or MAG][rank])."""
    tiers = tiers or {}
    t_lins = {t: [cap_lineage(lin.get(g), tiers.get(t)) for g in refs] for t, refs in targets.items()}
    n_lins = {t: [cap_lineage(lin.get(g), tiers.get(t)) for g in refs] for t, refs in nonpool.items()}
    folded = collections.defaultdict(lambda: dict.fromkeys(RANKS, 0.0))
    recs = []
    for c in clusters:
        if c["outcome"] not in FOLD_OUTCOMES:
            continue
        top_lin = lin.get(c["top"]) if c["top"] else None
        ranks_all = allowed_ranks(c["tier"])
        ranks = tuple(r for r in ranks_all if r in fold_ranks)
        pairs = c["n_sampled"] * scale
        rec = dict(cluster=c["cluster"], outcome=c["outcome"], tier=c["tier"], top=c["top"],
                   gtdb_family=(top_lin or {}).get("family"), gtdb_genus=(top_lin or {}).get("genus"),
                   gtdb_species=(top_lin or {}).get("species"), n_sampled=c["n_sampled"],
                   pairs=pairs, fold_rank=None, fold_targets=[], fold_kind=None, reason=None,
                   nonpool_match=None, above_genus_match=None)
        if top_lin is None:
            rec["reason"] = "no_gtdb_lineage"
        elif not ranks_all:
            rec["reason"] = "tier_below"
        else:
            rank, hit = match(top_lin, t_lins, ranks) if ranks else (None, [])
            if rank:
                rec["fold_rank"], rec["fold_targets"], rec["fold_kind"] = rank, hit, "pool"
                for t, x in split(pairs, hit, own).items():
                    folded[t][rank] += x
            else:
                nrank, nhit = match(top_lin, n_lins, ranks) if ranks else (None, [])
                if nrank:
                    rec["nonpool_match"] = f"{nrank}:{';'.join(nhit)}"
                if nrank and nonpool_fold:
                    rec["fold_rank"], rec["fold_targets"], rec["fold_kind"] = nrank, nhit, "nonpool"
                    for t, x in split(pairs, nhit, own).items():
                        folded[t][nrank] += x
                else:
                    rec["reason"] = "nonpool_only" if nrank else "no_match"
                    coarse = [r for r in ranks_all if r not in ranks]
                    for kind, lins in (("pool", t_lins), ("nonpool", n_lins)):
                        crank, chit = match(top_lin, lins, coarse) if coarse else (None, [])
                        if crank and not nrank:
                            rec["reason"] = "above_genus"
                            rec["above_genus_match"] = f"{kind}:{crank}:{';'.join(chit)}"
                            break
        recs.append(rec)
    return recs, folded


def run(run_dir, clusters_subdir, out_dir, campaign_dir=None, lineages=None,
        exclude_credited_from=None, nonpool_fold=True, fold_ranks=FOLD_RANKS):
    run_dir = os.path.abspath(run_dir)
    os.makedirs(out_dir, exist_ok=True)
    rj = C.read_json(os.path.join(run_dir, "run.json"))
    sample = rj.get("sample") or os.path.basename(run_dir).split(".")[0]
    campaign_dir = campaign_dir or rj["inputs"]["campaign_dir"]
    lineages = lineages or os.path.join(C.CACHE_ROOT, "refdb", "lineages.tsv")
    lin = gtdb_lineages(lineages)

    selection = C.read_json(os.path.join(run_dir, "final", "selection.json"))
    refs = selected_refs(selection)
    manifest = C.read_json(os.path.join(run_dir, "pool", "manifest.json"))
    members = [k for k in manifest if k != "_meta"]
    ra_path = os.path.join(run_dir, "recruit", "read_assignments.parquet")
    cp = credited_pairs(ra_path)
    own_cred, ra_status, ra_rows, low_mag = cp["per_mag"], cp["status"], cp["rows"], cp["low_mag"]
    excl = cp["credited_ordinals"]
    if exclude_credited_from:           # e.g. a rewritten production table (RULE amendment 5)
        excl = np.unique(np.concatenate([excl, credited_pairs(exclude_credited_from)
                                         ["credited_ordinals"]]))
    clusters, qc, rp, frag_counts = load_clusters(run_dir, clusters_subdir, excl)
    by_key = {c["genome_key"]: c for c in clusters}

    cs = C.read_json(os.path.join(run_dir, clusters_subdir, "summary.json"))
    reads_pool = cs["pool"]["reads"]
    scale = reads_pool["n_pool_before_cap"] / reads_pool["n_pool"]

    # own pairs
    mem = C.read_tsv(os.path.join(run_dir, "final", "membership.tsv"))
    contig_mag = {r["original_contig"]: r["mag"] for r in mem}
    mags = sorted(set(contig_mag.values()))
    C.log(f"binned pairs from the campaign's assembly mappings ({campaign_dir})", STAGE)
    b_arr, b_stats, binned = binned_pairs(campaign_dir, sample, contig_mag, mags)
    own_binned = dict(zip(mags, b_arr.tolist()))
    rsum = (C.read_json(os.path.join(run_dir, "recruit", "summary.json")).get("reads") or {})
    um_path = os.path.join(run_dir, "recruit", "reads", "unbinned.mask.npy")
    check = {"read_assignments_rows": ra_rows,
             "partition": "binned + read_assignments rows + assembled_without_rows == pairs",
             "partition_ok": b_stats["binned_pairs"] + ra_rows + b_stats["assembled_without_rows"]
             == b_stats["pairs"]}
    if os.path.isfile(um_path):
        um = load_mask(um_path, b_stats["pairs"])
        check["unbinned_mask_popcount"] = int(um.sum())
        check["binned_disjoint_from_recruit_mask"] = not bool((um & binned).any())
    if not check["partition_ok"]:
        C.log(f"WARNING: pair partition does not close: {check}", STAGE)

    # targets
    targets, kinds, abstained = {}, {}, []
    for m in members:
        if m in by_key:                                            # pooled cluster genome
            q = qc[str(by_key[m]["cluster"])]
            targets[m] = split_list(q.get("built_refs"))
            kinds[m] = f"cluster_genome:{q['outcome']}"
        elif refs.get(m):
            targets[m] = refs[m]
            kinds[m] = "mag"
        else:
            abstained.append(m)
    nonpool = {m: r for m, r in refs.items() if m not in members and r}
    own, own_parts = {}, {}
    for t in list(targets) + abstained + sorted(nonpool):
        if t in by_key:
            o = by_key[t]["n_sampled"] * scale
            own_parts[t] = (o, 0.0)
        else:
            own_parts[t] = (own_binned.get(t, 0.0), own_cred.get(t, 0.0))
        own[t] = sum(own_parts[t])

    tiers = {m: v.get("tier") for m, v in selection.items()}
    for m in targets:
        if m in by_key:
            tiers[m] = qc[str(by_key[m]["cluster"])].get("tier")
    recs, folded = fold(clusters, lin, targets, nonpool, own, scale, tiers,
                        nonpool_fold=nonpool_fold, fold_ranks=tuple(fold_ranks))

    # LOW_IDENTITY diagnostic: folded sampled pairs that step 6 called LOW_IDENTITY to the target
    rp_ord = rp.assign(read_ordinal=rp.fragment.map(read_ordinal_of))
    fold_of = {r["cluster"]: r["fold_targets"] for r in recs if r["fold_rank"]}
    rp_f = rp_ord[rp_ord.cluster.astype(np.int64).isin(list(fold_of))]
    li = low_mag.reindex(rp_f.read_ordinal.to_numpy()).to_numpy()
    same = collections.Counter()
    n_low_any = 0
    for cl, m in zip(rp_f.cluster.astype(np.int64).to_numpy(), li):
        if isinstance(m, str):
            n_low_any += 1
            if m in fold_of[cl]:
                same[m] += 1

    n_pairs = b_stats["pairs"]
    rows = []
    all_refs = dict(targets, **nonpool)
    for m in nonpool:
        kinds[m] = "mag:nonpool (failed pool QC)"
    for t in list(targets) + abstained + (sorted(nonpool) if nonpool_fold else []):
        f = folded.get(t, dict.fromkeys(RANKS, 0.0))
        ft = sum(f.values())
        lins = [lin.get(g) or {} for g in all_refs.get(t, [])]
        rows.append(dict(
            target=t, kind=kinds.get(t, "mag:no_step1_reference"),
            references=";".join(all_refs.get(t, [])),
            gtdb_family=";".join(sorted({l.get("family") or "" for l in lins})),
            gtdb_genus=";".join(sorted({l.get("genus") or "" for l in lins})),
            gtdb_species=";".join(sorted({l.get("species") or "" for l in lins})),
            own_pairs=round(own[t], 1), own_binned=round(own_parts[t][0], 1),
            own_credited=round(own_parts[t][1], 1),
            credited_tier_L=round(cp["per_mag_l"].get(t, 0.0), 1),
            fold_species=round(f["species"], 1), fold_genus=round(f["genus"], 1),
            fold_family=round(f["family"], 1), fold_total=round(ft, 1),
            total_pairs=round(own[t] + ft, 1), own_share=f"{own[t] / n_pairs:.6f}",
            total_share=f"{(own[t] + ft) / n_pairs:.6f}",
            fold_over_own=f"{ft / own[t]:.4f}" if own[t] else "",
            folded_low_identity_same_mag=round(same.get(t, 0) * scale, 1)))
    C.write_tsv(os.path.join(out_dir, "targets.tsv"), rows, TARGET_COLUMNS)
    C.write_tsv(os.path.join(out_dir, "clusters.tsv"),
                [dict(r, pairs=round(r["pairs"], 1), fold_targets=";".join(r["fold_targets"]))
                 for r in recs], CLUSTER_COLUMNS)
    clade = collections.defaultdict(lambda: [0, 0, 0.0])
    for r in recs:
        if r["reason"]:
            k = (r["reason"], r["gtdb_family"] or "", r["gtdb_genus"] or "")
            clade[k][0] += 1
            clade[k][1] += r["n_sampled"]
            clade[k][2] += r["pairs"]
    C.write_tsv(os.path.join(out_dir, "clade_mass.tsv"),
                [dict(reason=k[0], gtdb_family=k[1], gtdb_genus=k[2], n_clusters=v[0],
                      n_sampled=v[1], pairs=round(v[2], 1))
                 for k, v in sorted(clade.items(), key=lambda kv: -kv[1][2])], CLADE_COLUMNS)

    by_outcome = collections.Counter()
    for c in clusters:
        by_outcome[c["outcome"]] += c["n_sampled"]
    in_scope = sum(r["n_sampled"] for r in recs)
    by_rank = {k: sum(r["n_sampled"] for r in recs if r["fold_rank"] == k) for k in RANKS}
    by_kind_rank = {kd: {k: sum(r["n_sampled"] for r in recs
                                if r["fold_rank"] == k and r["fold_kind"] == kd) for k in RANKS}
                    for kd in ("pool", "nonpool")}
    by_reason = {k: sum(r["n_sampled"] for r in recs if r["reason"] == k) for k in REASONS}
    own_sum = sum(own[t] for t in targets)
    fold_sum = sum(sum(f.values()) for t, f in folded.items() if t not in nonpool)
    fold_np = sum(sum(f.values()) for t, f in folded.items() if t in nonpool)
    own_np = sum(own[t] for t in nonpool)
    summary = {
        "stage": "taxfold (analysis/taxfold/RULE.md)", "created": C.now_ct(),
        "run_dir": run_dir, "sample": sample, "clusters_subdir": clusters_subdir,
        "pool_manifest_created": manifest.get("_meta", {}).get("created"),
        "clusters_created": cs.get("created"),
        "step6_reads": dict(
            {k: rsum.get(k) for k in ("created", "preset", "knobs", "db_key", "classified_pairs")},
            backend=rsum.get("backend") or (rsum.get("classify") or {}).get("backend")
            or "not recorded in recruit/summary.json (recruit.py classifies with --backend cpu; "
               "GPU imports must be checked)",
            read_assignments=C.file_stamp(ra_path)),
        "target_tiers": {t: tiers.get(t) for t in targets},
        "read_assignments_status": ra_status,
        "read_assignments_credit_tiers": cp["credit_tiers"],
        "exclude_credited_from": C.file_stamp(exclude_credited_from) if exclude_credited_from
        else None,
        "sampled_pairs_now_credited_not_folded": frag_counts["read_pair|clustered_now_credited"],
        "scale": {"n_pool_before_cap": reads_pool["n_pool_before_cap"],
                  "n_pool": reads_pool["n_pool"], "factor": scale},
        "sample_pairs": n_pairs,
        "own_pairs": {"binned": b_stats, "check": check},
        "fragments": frag_counts,
        "sampled_read_pairs_by_cluster_outcome": dict(by_outcome),
        "in_scope_sampled": in_scope,
        "folded_sampled_by_rank": by_rank,
        "folded_sampled_by_kind_and_rank": by_kind_rank,
        "nonpool_fold": nonpool_fold,
        "fold_ranks": list(fold_ranks),
        "unfolded_sampled_by_reason": by_reason,
        "targets": {"n": len(targets), "names": sorted(targets),
                    "pool_members_without_step1_reference": abstained,
                    "nonpool_mags_with_reference": sorted(nonpool)},
        "pairs": {"targets_own": own_sum, "folded": fold_sum,
                  "folded_share_of_sample": fold_sum / n_pairs,
                  "targets_own_share_of_sample": own_sum / n_pairs,
                  "targets_total_share_of_sample": (own_sum + fold_sum) / n_pairs,
                  "in_scope_share_of_sample": in_scope * scale / n_pairs,
                  "no_hit_share_of_sample":
                      frag_counts.get("read_pair|no_hit", 0) * scale / n_pairs,
                  "uninformative_share_of_sample":
                      frag_counts.get("read_pair|uninformative", 0) * scale / n_pairs,
                  "nonpool_mags_own": own_np, "folded_onto_nonpool_mags": fold_np,
                  "folded_onto_nonpool_share_of_sample": fold_np / n_pairs,
                  "nonpool_mags_total_share_of_sample": (own_np + fold_np) / n_pairs},
        "low_identity_diagnostic": {
            "folded_sampled": int(len(rp_f)), "folded_sampled_low_identity_any_mag": n_low_any,
            "folded_sampled_low_identity_same_target": int(sum(same.values()))},
        "inputs": {"lineages": C.file_stamp(lineages),
                   "selection": C.file_stamp(os.path.join(run_dir, "final", "selection.json")),
                   "pool_manifest": C.file_stamp(os.path.join(run_dir, "pool", "manifest.json")),
                   "cluster_qc": C.file_stamp(os.path.join(run_dir, "pool", "cluster_qc.tsv")),
                   "clusters_tsv": C.file_stamp(os.path.join(run_dir, clusters_subdir,
                                                             "clusters.tsv"))},
        "code": C.code_provenance(),
    }
    C.write_json(os.path.join(out_dir, "summary.json"), summary)
    C.log(f"done: {len(targets)} targets, folded {fold_sum:,.0f} pairs "
          f"({fold_sum / n_pairs:.2%} of the sample); {out_dir}", STAGE)
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--clusters-subdir", default="clusters_v3",
                    help="clusters/ (pre-V3; the pilot's pool) or clusters_v3/ (production)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--campaign-dir", help="default: run.json inputs.campaign_dir")
    ap.add_argument("--lineages", help="default: CACHE_ROOT/refdb/lineages.tsv (read only)")
    ap.add_argument("--exclude-credited-from",
                    help="another read_assignments.parquet whose credited pairs are not folded")
    ap.add_argument("--fold-ranks", default=",".join(FOLD_RANKS),
                    help="ranks a fold may use (default species,genus, Andrew 2026-12-09); "
                    "species,genus,family reproduces the earlier outputs")
    ap.add_argument("--no-nonpool-fold", action="store_true",
                    help="leave clusters that match only a non-pool MAG unfolded ('nonpool_only'), "
                    "as before amendment 6")
    a = ap.parse_args(argv)
    run(a.run_dir, a.clusters_subdir, a.out_dir, a.campaign_dir, a.lineages,
        a.exclude_credited_from, nonpool_fold=not a.no_nonpool_fold,
        fold_ranks=tuple(x for x in a.fold_ranks.split(",") if x))


if __name__ == "__main__":
    sys.exit(main())
