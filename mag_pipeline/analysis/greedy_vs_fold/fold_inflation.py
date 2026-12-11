"""Context readout of the greedy-vs-fold evaluation (README.md, "Context reported beside the criterion"): how much
folding the standing greedy genomes would inflate each QC-passing MAG's abundance in one sample.

Read-only on: the run dir, taxfold's production build (fold_genus.tsv), cache/refdb/lineages.tsv, and the rollout's
own-library depth table (the run's inputs.depth_table, own_library column).

- A MAG's own read pairs = its length-weighted own-library mean depth x its total length / (2 x 151): metabat depth
  (pe151), so approximate (it trims read ends and counts aligned bases only). The depth table covers contigs >= 2,500
  bp only, so a MAG's shorter contigs take its mean depth (binning assumes one coverage per bin); the share of bp so
  imputed is reported per MAG.
- Genus fold = production's fold (outcome 'fold', its fold_targets split equally).
- Residual fold = the standing genomes (outcome != 'fold') onto the MAGs whose references share the finest rank with
  the genome's top reference, the step-0 rule (species, genus, family from GTDB; order, class, phylum from NCBI), split
  equally among them. Mass sharing no rank (other phylum, unknown) has no lineage neighbour and is reported unplaced.
Fold targets = final MAGs with step-1 references (selection.json decisions 'selected'), as in step 0.

    python analysis/greedy_vs_fold/fold_inflation.py R2_C_D2    # -> results/inflation_<S>.json
"""
from __future__ import annotations

import collections
import csv
import json
import os
import statistics
import sys

sys.path.insert(0, "/home/freiburger/Documents/prFBA")
from mag_pipeline import common as C  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import step0_distance as S0  # noqa: E402

READ_LEN = 151


def main(S):
    lin = {r["gid"]: {rk: S0._clean(r.get(col)) for rk, col in S0.RANKS} for r in C.read_tsv(S0.LIN)}
    run = os.path.join(S0.RUNS, f"{S}.combined_031")
    rj = json.load(open(os.path.join(run, "run.json")))
    lib = rj["inputs"]["own_library"]
    sel = json.load(open(os.path.join(run, "final", "selection.json")))
    mag_refs = {m: [d["genome_id"] for d in v.get("decisions", []) if d.get("disposition") == "selected"]
                for m, v in sel.items()}
    mag_refs = {m: r for m, r in mag_refs.items() if r}
    contigs = collections.defaultdict(list)
    for r in C.read_tsv(os.path.join(run, "final", "membership.tsv")):
        contigs[r["mag"]].append((r["original_contig"], int(r["length"])))
    depth = {}
    with open(rj["inputs"]["depth_table"]) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            depth[r["contigName"]] = (int(r["contigLen"]), float(r[f"{lib}.bam"]))
    own, imputed = {}, {}
    for m in mag_refs:
        cov_bp = cov_len = tot_len = 0.0
        for c, L in contigs.get(m, []):
            tot_len += L
            if c in depth:
                cov_bp += depth[c][0] * depth[c][1]
                cov_len += depth[c][0]
        own[m] = (cov_bp / cov_len) * tot_len / (2 * READ_LEN) if cov_len else 0.0
        imputed[m] = 1 - cov_len / tot_len if tot_len else None
    fg = C.read_tsv(os.path.join(S0.BUILD.format(S=S), "fold_genus.tsv"))
    genus_add, resid_add = collections.Counter(), collections.Counter()
    unplaced = collections.Counter()
    genus_off_target = 0.0
    for r in fg:
        w = float(r["free_read_pairs"] or 0)
        if r["outcome"] == "fold":
            tg = [t for t in (r.get("fold_targets") or "").split(";") if t]
            on = [t for t in tg if t in own]
            if not on:
                genus_off_target += w
            for t in on:
                genus_add[t] += w / len(on)
            continue
        tl = lin.get(r["top"]) or {}
        placed = False
        for rk, _ in S0.RANKS:
            name = tl.get(rk)
            if not name:
                continue
            near = [m for m, refs in mag_refs.items() if any((lin.get(g) or {}).get(rk) == name for g in refs)]
            if near:
                for m in near:
                    resid_add[m] += w / len(near)
                placed = True
                break
        if not placed:
            unplaced["no phylum on the top reference" if not tl.get("phylum") else "other phylum"] += w
    per = []
    for m in sorted(own):
        o = own[m]
        per.append(dict(mag=m, own_pairs=round(o, 1), genus_fold_pairs=round(genus_add[m], 1),
                        residual_fold_pairs=round(resid_add[m], 1),
                        x_genus_fold=(o + genus_add[m]) / o if o else None,
                        x_all_fold=(o + genus_add[m] + resid_add[m]) / o if o else None,
                        bp_share_depth_imputed=imputed[m]))
    tot_own = sum(own.values())

    def q(xs):
        xs = sorted(x for x in xs if x is not None)
        return dict(n=len(xs), median=statistics.median(xs), max=xs[-1],
                    n_over_1_5=sum(x > 1.5 for x in xs), n_over_2=sum(x > 2 for x in xs)) if xs else None

    out = dict(sample=S, own_library=lib, read_len=READ_LEN, n_fold_target_mags=len(own),
               own_pairs_total=tot_own, genus_fold_pairs=sum(genus_add.values()),
               genus_fold_pairs_off_target=genus_off_target,
               residual_placed_pairs=sum(resid_add.values()), residual_unplaced_pairs=dict(unplaced),
               unplaced_over_own_total=sum(unplaced.values()) / tot_own if tot_own else None,
               x_genus_fold=q([p["x_genus_fold"] for p in per]), x_all_fold=q([p["x_all_fold"] for p in per]),
               mags=per)
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    json.dump(out, open(os.path.join(HERE, "results", f"inflation_{S}.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "mags"}, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
