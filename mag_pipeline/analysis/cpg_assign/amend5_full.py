"""RULE.md amendment 5: the pilot's whole step-8 pool mapped at -N 1000 (reads, contigs, MAG targets), then scored.

  map-refdb   reads, then contigs, against the 12,424 step-8 targets (fragsearch.map_fragments, split index 4G)
  map-mags    reads against the MAG-target FASTA of the cpg_assign work dir (one index, as in run_map.sh)
  hits        cpg_assign.build_hits from the -N 1000 PAFs (step-8 source 0, MAG targets source 1; contigs on the MAG
              targets reuse the -N 50 PAF, which had no query at the cap)
  score       step 8's tophits_from_pafs at cap 1000 against tophits.json; checks K1 and K2

Read-only on the run dir; writes only --out.
"""
import argparse
import collections
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")))
from mag_pipeline import cluster as K          # noqa: E402
from mag_pipeline import common as C           # noqa: E402
from mag_pipeline import cpg_assign as A       # noqa: E402
from mag_pipeline import fragsearch as F       # noqa: E402

N_NEW = 1000
READ_EXTRA = ("-c", "-N", str(N_NEW), "-p", "0.5", "--secondary=yes", "--frag=no")
CONTIG_EXTRA = ("-c", "-N", str(N_NEW), "-p", "0.5")
W8 = os.path.expanduser("~/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2/clusters/work")
OLD_WORK = "/mnt/hot/prfba_taxfold_runs/_cpg_assign"
OUT = "/mnt/hot/prfba_taxfold_runs/_cpg_assign_n1000"
REMAP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "amend4_remap", "capped_reads.N1000.paf.gz")


def cmd_map_refdb(a):
    os.makedirs(a.out, exist_ok=True)
    targets = K.read_targets_list(os.path.join(W8, "targets.tsv"))
    rec = {}
    for kind, q, preset, extra in (("read_pair", "queries_reads.fa.gz", K.READ_PRESET, READ_EXTRA),
                                   ("contig", "queries_contigs.fa", K.CONTIG_PRESET, CONTIG_EXTRA)):
        out = os.path.join(a.out, "reads.paf.gz" if kind == "read_pair" else "contigs.paf.gz")
        if os.path.isfile(out):
            print(f"{out} exists, skipped", flush=True)
            continue
        os.system("free -g | sed -n 2p")
        t0 = time.time()
        rec[kind] = F.map_fragments(os.path.join(W8, q), targets, out, preset=preset, threads=a.threads,
                                    split_index="4G", extra=extra, tmp_dir=os.path.join(a.out, f".mm2split.{kind}"),
                                    log_path=out + ".log")
        rec[kind]["wall_s"] = round(time.time() - t0, 1)
        json.dump(rec, open(os.path.join(a.out, "map_refdb.json"), "w"), indent=1, default=str)


def cmd_map_mags(a):
    os.makedirs(a.out, exist_ok=True)
    for f in ("mag_targets.fa", "mag_targets.json"):
        if not os.path.isfile(os.path.join(a.out, f)):
            shutil.copy2(os.path.join(OLD_WORK, f), os.path.join(a.out, f))
    out = os.path.join(a.out, "mags_reads.paf.gz")
    cmd = (f"{C.MINIMAP2} -x sr {' '.join(READ_EXTRA)} -t {a.threads} {os.path.join(a.out, 'mag_targets.fa')} "
           f"{os.path.join(W8, 'queries_reads.fa.gz')} 2> {out}.log | gzip -1 > {out}.tmp && mv {out}.tmp {out}")
    subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)
    src = os.path.join(OLD_WORK, "contigs.paf.gz")                  # no contig query reached -N 50 there
    dst = os.path.join(a.out, "mags_contigs.paf.gz")
    if not os.path.isfile(dst):
        shutil.copy2(src, dst)


def cmd_hits(a):
    pool = np.load(os.path.join(W8, "pool.npz"), allow_pickle=False)
    A.build_hits([(os.path.join(a.out, "contigs.paf.gz"), "contig", 0),
                  (os.path.join(a.out, "reads.paf.gz"), "read_pair", 0),
                  (os.path.join(a.out, "mags_contigs.paf.gz"), "contig", 1),
                  (os.path.join(a.out, "mags_reads.paf.gz"), "read_pair", 1)],
                 len(pool["contig_names"]), os.path.join(a.out, "hits.npz"))


def per_query(paf, want=None):
    """{query: (best AS, n secondary rows, frozenset genomes)}; want: optional set of query names."""
    out = {}
    for q, _ql, blocks in K.iter_paf_runs(paf):
        if want is not None and q not in want:
            continue
        out[q] = (max(b.AS for b in blocks), sum(1 for b in blocks if b.tp == "S"), frozenset(K.genome_hits(blocks)))
    return out


def compare(old, new, sel):
    qs = [q for q in old if sel(old[q])]
    same_best = sum(1 for q in qs if q in new and new[q][0] == old[q][0])
    same_set = sum(1 for q in qs if q in new and new[q][2] == old[q][2])
    both = sum(1 for q in qs if q in new and new[q][0] == old[q][0] and new[q][2] == old[q][2])
    return dict(n=len(qs), same_best=same_best, same_genomes=same_set, same_both=both,
                missing=sum(1 for q in qs if q not in new), share_same_both=both / max(len(qs), 1))


def cmd_score(a):
    nc = json.load(open(os.path.join(W8, "pool.json")))["n_contigs"]
    z = np.load(os.path.join(W8, "tophits.npz"), allow_pickle=True)
    n_pairs = len(z["status"]) - nc
    pool = np.load(os.path.join(W8, "pool.npz"), allow_pickle=False)
    new = K.tophits_from_pafs(nc, n_pairs, contig_paf=os.path.join(a.out, "contigs.paf.gz"),
                              read_paf=os.path.join(a.out, "reads.paf.gz"), cap_contig=N_NEW, cap_read=N_NEW)
    np.savez_compressed(os.path.join(a.out, "tophits_n1000.npz"), **new)
    name = K.FRAGMENT_STATUS
    rep = {"cap": N_NEW}
    for kind, sl in (("contig", slice(0, nc)), ("read_pair", slice(nc, None))):
        so, sn = z["status"][sl], new["status"][sl]
        d = dict(old={name[int(k)]: int(v) for k, v in zip(*np.unique(so, return_counts=True))},
                 new={name[int(k)]: int(v) for k, v in zip(*np.unique(sn, return_counts=True))},
                 old_capped=int(z["capped"][sl].sum()), new_capped=int(new["capped"][sl].sum()),
                 old_cap_uninformative=int(z["cap_trunc"][sl].sum()),
                 new_cap_uninformative=int(new["cap_trunc"][sl].sum()))
        tr = collections.Counter((name[int(x)], name[int(y)]) for x, y in zip(so, sn) if x != y)
        d["transitions"] = {f"{x}->{y}": v for (x, y), v in tr.items()}
        ok = (so == K.TH_OK) & (sn == K.TH_OK)
        d["mean_tophits_informative_old"] = float(z["n_top"][sl][so == K.TH_OK].mean())
        d["mean_tophits_informative_new"] = float(new["n_top"][sl][sn == K.TH_OK].mean())
        d["both_informative_same_best_genome"] = int((z["vocab"][z["best_g"][sl][ok]]
                                                       == new["vocab"][new["best_g"][sl][ok]]).sum())
        d["both_informative"] = int(ok.sum())
        rep[kind] = d
    # K1 controls and K2 reproducibility
    oc, ncq = per_query(os.path.join(W8, "contigs.paf.gz")), per_query(os.path.join(a.out, "contigs.paf.gz"))
    rep["K1_contigs_uncapped"] = compare(oc, ncq, lambda v: v[1] < 50)
    rep["contigs_capped"] = compare(oc, ncq, lambda v: v[1] >= 50)
    del oc, ncq
    orr, nr = per_query(os.path.join(W8, "reads.paf.gz")), per_query(os.path.join(a.out, "reads.paf.gz"))
    rep["K1_read_mates_uncapped"] = compare(orr, nr, lambda v: v[1] < 50)
    rep["read_mates_capped"] = compare(orr, nr, lambda v: v[1] >= 50)
    rep["read_mates_only_new"] = len(set(nr) - set(orr))
    capped = {q for q, v in orr.items() if v[1] >= 50}
    del orr
    rm = per_query(REMAP, capped)
    rep["K2_capped_mates_vs_amend4"] = compare(rm, nr, lambda v: True)
    rep["K1_passed"] = (rep["K1_contigs_uncapped"]["share_same_both"] >= 0.995
                        and rep["K1_read_mates_uncapped"]["share_same_both"] >= 0.995)
    rep["K2_passed"] = rep["K2_capped_mates_vs_amend4"]["share_same_both"] >= 0.995
    json.dump(rep, open(os.path.join(a.out, "score.json"), "w"), indent=1)
    shutil.copy2(os.path.join(a.out, "score.json"),
                 os.path.join(os.path.dirname(os.path.abspath(__file__)), "amend5_full_score.json"))
    print(json.dumps(rep, indent=1))
    _ = pool


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("map-refdb", "map-mags", "hits", "score"))
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    {"map-refdb": cmd_map_refdb, "map-mags": cmd_map_mags, "hits": cmd_hits, "score": cmd_score}[a.cmd](a)


if __name__ == "__main__":
    main()
