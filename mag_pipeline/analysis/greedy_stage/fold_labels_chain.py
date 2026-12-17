"""Decision B's fold labels on taxfold's chain shadows: the old side of the old-vs-new comparison, labelled exactly as
cluster-pool labels the stage's pools (mag_pipeline.greedy_fold.labels: fold_candidate, effective_fold with
FOLD_FAIL_OUTCOMES, the folded flag, fold_status, targets_in_pool, and the join guard between greedy_map.tsv and
cluster_qc.tsv), so that effective folds are counted the same way on both sides.

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/greedy_stage/fold_labels_chain.py \
      [--root /mnt/hot/prfba_taxfold_runs/_cpg_pool] [--out mag_pipeline/analysis/greedy_stage/fold_labels_chain] \
      [--samples S ...]

Per shadow <root>/<S>/shadow (taxfold's cpg_pool shadow layout): clusters/greedy_map.tsv, pool/cluster_qc.tsv and
pool/manifest.json are read; nothing is written there (an --out inside the root, symlinks resolved, is refused). R2A_B_H2O.v2 (a pilot on another run dir) is excluded. A shadow
without a pool is listed as skipped; a shadow whose join guard fails is refused (listed with the reason, no labels
written for it) and the script exits 3 after writing the others. Outputs in --out: <S>.greedy_fold.tsv
(greedy_fold.COLUMNS) per shadow and summary.json (per sample: greedy_fold.counts and the inputs' sha256; totals;
FOLD_FAIL_OUTCOMES; refused and skipped shadows).

Expected on the 27 pre-amendment-11 shadows (wire_wf/fold/count_folds.py, 2026-12-16): 2,375 candidates, 2,238
FAILED_QC + 137 NOT_ASSESSABLE fold, 0 kept:qc_passed, 440 folds:no_pooled_target (no target among the pool's MAGs).
"""
import argparse
import collections
import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")))

from mag_pipeline import common as C  # noqa: E402
from mag_pipeline import greedy_fold as GF  # noqa: E402

ROOT = "/mnt/hot/prfba_taxfold_runs/_cpg_pool"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fold_labels_chain")
EXCLUDE = ("R2A_B_H2O.v2",)


def shadow_files(root, s):
    sh = os.path.join(root, s, "shadow")
    return (os.path.join(sh, "clusters", "greedy_map.tsv"), os.path.join(sh, "pool", "cluster_qc.tsv"),
            os.path.join(sh, "pool", "manifest.json"))


def samples_under(root):
    return sorted(s for s in os.listdir(root) if s not in EXCLUDE and os.path.isdir(os.path.join(root, s, "shadow")))


def resolved(p):
    """p with every symlink resolved, through its nearest existing ancestor when p does not exist yet."""
    p, rest = os.path.abspath(p), []
    while not os.path.exists(p) and os.path.dirname(p) != p:
        p, tail = os.path.split(p)
        rest.append(tail)
    return os.path.join(os.path.realpath(p), *reversed(rest))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--samples", nargs="*")
    a = ap.parse_args(argv)
    root, out = os.path.abspath(a.root), os.path.abspath(a.out)
    rroot, rout = resolved(root), resolved(out)             # through symlinks: a linked --out is where it writes
    if rout == rroot or rout.startswith(rroot + os.sep):
        sys.exit(f"--out {out} is inside the shadows' root {root}: read-only there")
    samples = [s for s in (a.samples or samples_under(root)) if s not in EXCLUDE]
    per, refused, skipped, total = {}, {}, {}, collections.Counter()
    labelled = []
    for s in samples:
        files = shadow_files(root, s)
        missing = [p for p in files if not os.path.isfile(p)]
        if missing:
            skipped[s] = f"missing {missing}"
            continue
        try:
            rows, inputs = GF.label_files(*files)
        except GF.JoinRefused as exc:
            refused[s] = str(exc)
            continue
        labelled.append((s, rows))
        c = GF.counts(rows)
        per[s] = dict(counts=c, inputs=inputs)
        for k, v in c["fold_status"].items():
            total[f"fold_status:{k}"] += v
        for k, v in c["candidates_by_qc_outcome"].items():
            total[f"candidates_qc:{k}"] += v
        for k, v in c["candidates_by_targets_in_pool"].items():
            total[f"candidates_targets_in_pool:{k}"] += v
        total["genomes"] += c["genomes"]
        total["candidates"] += c["candidates"]
        total["folded"] += c["folded"]
        total["folded_read_pairs"] += c["folded_read_pairs"]
    os.makedirs(out, exist_ok=True)
    for s, rows in labelled:
        C.write_tsv(os.path.join(out, f"{s}.{GF.LABELS_TSV}"), rows, GF.COLUMNS)
    rec = dict(stage="fold_labels_chain (decision B labels on taxfold's chain shadows)", created=C.now_ct(),
               root=root, rule=GF.RULE, fold_fail_outcomes=list(GF.FOLD_FAIL_OUTCOMES), excluded=list(EXCLUDE),
               samples=per, totals=dict(sorted(total.items())), refused=refused, skipped=skipped)
    C.write_json(os.path.join(out, "summary.json"), rec)
    print(f"{len(per)} shadows labelled, {len(refused)} refused, {len(skipped)} skipped -> {out}")
    print(" ".join(f"{k}={v}" for k, v in sorted(total.items())))
    return 3 if refused else 0


if __name__ == "__main__":
    sys.exit(main())
