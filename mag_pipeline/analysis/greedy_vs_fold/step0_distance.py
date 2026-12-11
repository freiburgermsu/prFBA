"""Step 0 of the greedy-vs-fold evaluation (README.md): how far the greedy genomes that the genus fold leaves
standing sit from their sample's QC-passing MAGs. Read-only on the run dir, the taxfold session's production build
(/mnt/hot/prfba_taxfold_runs/_cpg_prod/<S>/build/amend1_G1m_all) and cache/refdb/lineages.tsv.

QC-passing MAGs: in production every final MAG with step-1 references is a fold target (cpg_algos.fold_inputs, prod).
Rank shared with the nearest of them: GTDB family/genus/species (the fold's own names), then NCBI order, class and
phylum, which lineages.tsv carries and GTDB columns do not.

    python analysis/greedy_vs_fold/step0_distance.py R2_C_D2    # -> results/step0_<S>.json
"""
from __future__ import annotations

import collections
import json
import os
import sys

sys.path.insert(0, "/home/freiburger/Documents/prFBA")
from mag_pipeline import common as C  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all"
BUILD = "/mnt/hot/prfba_taxfold_runs/_cpg_prod/{S}/build/amend1_G1m_all"
LIN = "/home/freiburger/Documents/prFBA/mag_pipeline/cache/refdb/lineages.tsv"
RANKS = (("species", "gtdb_Species"), ("genus", "gtdb_Genus"), ("family", "gtdb_Family"),
         ("order", "Order"), ("class", "Class"), ("phylum", "Phylum"))


def _clean(v):
    v = (v or "").strip()
    return None if v in ("", "None", "nan", "NA") or v.endswith("__") else v


def main(S):
    lin = {r["gid"]: {rk: _clean(r.get(col)) for rk, col in RANKS} for r in C.read_tsv(LIN)}
    run = os.path.join(RUNS, f"{S}.combined_031")
    sel = json.load(open(os.path.join(run, "final", "selection.json")))
    # taxfold.selected_refs: decisions with disposition 'selected'
    mag_refs = {m: [d["genome_id"] for d in v.get("decisions", []) if d.get("disposition") == "selected"]
                for m, v in sel.items()}
    mag_refs = {m: r for m, r in mag_refs.items() if r}
    b = BUILD.format(S=S)
    fg = C.read_tsv(os.path.join(b, "fold_genus.tsv"))
    gen = {r["genome"]: r for r in C.read_tsv(os.path.join(b, "genomes.tsv"))}
    out = dict(sample=S, n_mags_with_refs=len(mag_refs), n_genomes=len(fg))
    mass = collections.Counter()
    for r in fg:
        mass[r["outcome"]] += float(r["free_read_pairs"] or 0)
    out["read_pairs_by_outcome"] = dict(mass)
    shared = collections.Counter()
    shared_n = collections.Counter()
    n_refs = collections.Counter()
    tiers = collections.Counter()
    per = []
    for r in fg:
        if r["outcome"] == "fold":
            continue
        w = float(r["free_read_pairs"] or 0)
        tl = lin.get(r["top"]) or {}
        best = None
        for rk, _ in RANKS:
            name = tl.get(rk)
            if not name:
                continue
            if any((lin.get(g) or {}).get(rk) == name for refs in mag_refs.values() for g in refs):
                best = rk
                break
        if best is None:
            if not tl.get("phylum"):
                best = "unknown: top reference has no phylum"
            elif not any((lin.get(g) or {}).get("phylum") for refs in mag_refs.values() for g in refs):
                best = "unknown: no MAG reference has a phylum"
            else:
                best = "none: other phylum"
        shared[best] += w
        shared_n[best] += 1
        nr = len([x for x in (gen.get(r["genome"], {}).get("refs") or "").split(";") if x])
        n_refs["1" if nr == 1 else "2" if nr == 2 else "3-5" if nr <= 5 else ">5"] += w
        tiers[r["tier"] or "none"] += w
        per.append(dict(genome=r["genome"], top=r["top"], tier=r["tier"], identity=r["identity"],
                        read_pairs=w, shared_rank=best, n_refs=nr))
    tot = sum(shared.values()) or 1
    out["residual"] = dict(genomes=len(per), read_pairs=tot,
                           shared_rank_share={k: v / tot for k, v in shared.most_common()},
                           shared_rank_genomes=dict(shared_n),
                           n_refs_share={k: v / tot for k, v in sorted(n_refs.items())},
                           tier_share={k: v / tot for k, v in tiers.most_common()})
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    json.dump(dict(out, genomes=per), open(os.path.join(HERE, "results", f"step0_{S}.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
