"""Decision B, labels only: which greedy genomes fold (Andrew 2026-12-16: "build greedy genomes and only fold them if
they fail QC"; 1:15 PM CST, (3): "keep this approach and flag the folded probabilistic genome that can be used later
for simulated abundances").

The greedy build's genus fold (cpg_algos FG, build/fold_genus.tsv) names fold candidates: greedy_map.tsv's
fold_outcome 'fold', with fold_rank and fold_targets (the MAGs it would fold onto). QC outcomes exist only after
cluster-pool (pool/cluster_qc.tsv), so the rule is applied there, per genome:

  fold_candidate   fold_outcome == 'fold' (the build's candidate set, unchanged: QC failure is necessary, not
                   sufficient)
  effective_fold   fold_candidate AND qc_outcome in FOLD_FAIL_OUTCOMES (('FAILED_QC', 'NOT_ASSESSABLE'): a genome
                   with member contigs that fail QC, or with none to score; taxfold.FOLD_OUTCOMES is the precedent)
  folded           the flag the genome carries (== effective_fold). The genome itself is kept: nothing is removed,
                   moved or re-credited, and no production code acts on the flag (what a fold does, read credit to
                   the targets or no object, waits for Andrew)
  targets_in_pool  all | some | none: how many of fold_targets are MAGs of pool/manifest.json (entries with source
                   'mag'); empty when the genome has no targets. Fold targets include MAGs that fail QC (RULE
                   amendment 9, PLAN.md, open)
  fold_status      not_candidate | kept:qc_passed (a candidate whose QC passed: it stays standing) | folds (an
                   effective fold with at least one pooled target) | folds:no_pooled_target

Join guard: greedy_map.tsv and cluster_qc.tsv must describe the same genomes (key sets), with the same references
(refs vs built_refs) and the same member counts (n_read_pairs, n_contigs; both after B1 under greedy format version 2),
else JoinRefused and nothing is written.

Writers: cluster-pool (cluster_pool.run with --clusters-subdir greedy, and `cluster-pool --labels-only`) writes
pool/greedy_fold.tsv (COLUMNS) and pool/greedy_fold.json (inputs' sha256, the greedy summary key, FOLD_FAIL_OUTCOMES,
counts); analysis/greedy_stage/fold_labels_chain.py labels taxfold's chain shadows the same way (read-only on them).
cluster_qc.tsv, greedy_map.tsv and pool/manifest.json gain no column or key (manifest non-_meta keys are pool members
to taxfold.py and cpg_assign.py).
"""
import collections
import os

from . import common as C

STAGE = "greedy-fold"
#: a fold candidate folds when its QC outcome is one of these (read at call time: a flip is a relabel,
#: `cluster-pool --labels-only`)
FOLD_FAIL_OUTCOMES = ("FAILED_QC", "NOT_ASSESSABLE")
QC_OUTCOMES = ("POOLED_HQ", "POOLED_MQ", "FAILED_QC", "NOT_ASSESSABLE")      # == cluster_pool.OUTCOMES (tested)
FOLD_STATUSES = ("not_candidate", "kept:qc_passed", "folds", "folds:no_pooled_target")
TARGETS_IN_POOL = ("all", "some", "none")
COLUMNS = ("cluster", "genome_key", "greedy_genome", "refs", "n_contigs", "n_read_pairs", "fold_outcome", "fold_rank",
           "fold_targets", "targets_in_pool", "qc_outcome", "fold_candidate", "effective_fold", "folded", "fold_status")
LABELS_TSV, LABELS_JSON = "greedy_fold.tsv", "greedy_fold.json"
RULE = ("fold_candidate = greedy_map fold_outcome 'fold'; effective_fold = candidate AND cluster_qc outcome in "
        "FOLD_FAIL_OUTCOMES; folded = effective_fold, a flag only (the genome is kept; nothing removed or re-credited); "
        "targets_in_pool against pool/manifest.json entries with source 'mag'")


class JoinRefused(ValueError):
    """greedy_map.tsv and cluster_qc.tsv do not describe the same genomes."""


def pooled_mags(manifest):
    """The MAG keys of a pool manifest (pool/manifest.json): entries with source 'mag' (not _meta, not pooled
    cluster genomes)."""
    return {k for k, v in manifest.items() if k != "_meta" and isinstance(v, dict) and v.get("source") == "mag"}


def _split(v):
    return [x for x in str(v or "").split(";") if x]


def _by_key(rows, what):
    out = {}
    for r in rows:
        k = r["genome_key"]
        if k in out:
            raise JoinRefused(f"{what}: genome_key {k} appears twice")
        out[k] = r
    return out


def join_guard(greedy_map_rows, cluster_qc_rows):
    """{genome_key: (greedy_map row, cluster_qc row)}, or JoinRefused naming the first differences: key sets,
    references (refs vs built_refs, in order) and member counts (n_read_pairs, n_contigs)."""
    gm, qc = _by_key(greedy_map_rows, "greedy_map.tsv"), _by_key(cluster_qc_rows, "cluster_qc.tsv")
    only_g, only_q = sorted(set(gm) - set(qc)), sorted(set(qc) - set(gm))
    if only_g or only_q:
        raise JoinRefused(f"greedy_map.tsv and cluster_qc.tsv hold other genomes: {len(only_g)} only in greedy_map "
                          f"(e.g. {only_g[:3]}), {len(only_q)} only in cluster_qc (e.g. {only_q[:3]}): rerun cluster-pool")
    bad = collections.defaultdict(list)
    for k, g in gm.items():
        q = qc[k]
        if _split(g["refs"]) != _split(q["built_refs"]):
            bad["refs"].append(k)
        for f in ("n_read_pairs", "n_contigs"):
            if str(g[f]).strip() != str(q[f]).strip():
                bad[f].append(k)
    if bad:
        raise JoinRefused("greedy_map.tsv and cluster_qc.tsv differ on " + "; ".join(
            f"{f} for {len(ks)} genomes (e.g. {sorted(ks)[:3]})" for f, ks in sorted(bad.items()))
            + ": the pool was made from another greedy table; rerun cluster-pool")
    return {k: (gm[k], qc[k]) for k in gm}


def targets_in_pool(targets, pooled):
    """'all' | 'some' | 'none' of targets that are in pooled; '' without targets."""
    if not targets:
        return ""
    n = sum(1 for t in targets if t in pooled)
    return "all" if n == len(targets) else ("some" if n else "none")


def labels(greedy_map_rows, cluster_qc_rows, pooled_mag_keys):
    """One row per greedy genome (COLUMNS; cluster order as in greedy_map.tsv), after join_guard. FOLD_FAIL_OUTCOMES
    is read now. Pure: reads and writes nothing."""
    fail = tuple(FOLD_FAIL_OUTCOMES)
    bad = sorted(set(fail) - set(QC_OUTCOMES))
    if bad:
        raise ValueError(f"FOLD_FAIL_OUTCOMES {fail}: {bad} are not cluster-pool outcomes {QC_OUTCOMES}")
    pooled = set(pooled_mag_keys)
    joined = join_guard(greedy_map_rows, cluster_qc_rows)
    out = []
    for g in greedy_map_rows:
        q = joined[g["genome_key"]][1]
        oc = q["outcome"]
        if oc not in QC_OUTCOMES:
            raise ValueError(f"{g['genome_key']}: cluster_qc outcome {oc!r} is not one of {QC_OUTCOMES}")
        targets = _split(g.get("fold_targets"))
        cand = g.get("fold_outcome") == "fold"
        eff = cand and oc in fail
        tip = targets_in_pool(targets, pooled)
        status = ("not_candidate" if not cand else "kept:qc_passed" if not eff
                  else "folds" if tip in ("all", "some") else "folds:no_pooled_target")
        out.append(dict(cluster=g["cluster"], genome_key=g["genome_key"], greedy_genome=g.get("greedy_genome", ""),
                        refs=g["refs"], n_contigs=g["n_contigs"], n_read_pairs=g["n_read_pairs"],
                        fold_outcome=g.get("fold_outcome", ""), fold_rank=g.get("fold_rank", ""),
                        fold_targets=";".join(targets), targets_in_pool=tip, qc_outcome=oc, fold_candidate=cand,
                        effective_fold=eff, folded=eff, fold_status=status))
    return out


def counts(rows):
    """Tallies of labels() rows: by fold_status (every status, zeros included), candidates by QC outcome and by
    targets_in_pool, and the read pairs and contigs the flagged (folded) genomes hold."""
    st = collections.Counter(r["fold_status"] for r in rows)
    cand = [r for r in rows if r["fold_candidate"]]
    fold = [r for r in rows if r["folded"]]
    return dict(genomes=len(rows), fold_status={s: st.get(s, 0) for s in FOLD_STATUSES},
                candidates=len(cand), folded=len(fold),
                candidates_by_qc_outcome=dict(collections.Counter(r["qc_outcome"] for r in cand)),
                candidates_by_targets_in_pool=dict(collections.Counter(r["targets_in_pool"] or "no_targets"
                                                                       for r in cand)),
                folded_read_pairs=sum(int(r["n_read_pairs"]) for r in fold),
                folded_contigs=sum(int(r["n_contigs"]) for r in fold))


def label_files(greedy_map, cluster_qc, manifest):
    """labels() from the three files (paths), and the json record's inputs: each file's sha256 and size."""
    rows = labels(C.read_tsv(greedy_map), C.read_tsv(cluster_qc), pooled_mags(C.read_json(manifest)))
    inputs = {}
    for name, p in (("greedy_map.tsv", greedy_map), ("cluster_qc.tsv", cluster_qc), ("manifest.json", manifest)):
        inputs[name] = dict(path=os.path.abspath(p), sha256=C.sha256_file(p), size=os.path.getsize(p))
    return rows, inputs


def write(out_dir, rows, inputs, *, greedy_key, extra=None):
    """out_dir/LABELS_TSV and LABELS_JSON (the json last); returns the json record."""
    C.write_tsv(os.path.join(out_dir, LABELS_TSV), rows, COLUMNS)
    rec = dict(stage="greedy fold labels (decision B)", created=C.now_ct(), rule=RULE,
               fold_fail_outcomes=list(FOLD_FAIL_OUTCOMES), greedy_key=greedy_key, inputs=inputs, counts=counts(rows),
               note="labels only: the folded genomes are kept and flagged; what a fold does waits for Andrew")
    rec.update(extra or {})
    C.write_json(os.path.join(out_dir, LABELS_JSON), rec)
    return rec
