"""Amendment 11 (stop tolerance for G1m's hard E/M), replayed on the production builds' trajectories.

For every production build (/mnt/hot/prfba_taxfold_runs/_cpg_prod/<S>/build/amend1_G1m_all/trajectory.tsv, built
without a tolerance), replay cpg_algos.hard_stop round by round: the moved share of round i is
(build_read_pair_moved + build_contig_moved) / n_hits, where n_hits is build_read_pair_n_with_hits + build_contig_n_with_hits
from the build's metrics.json (free build fragments with hits, the rule's denominator; on R2_C_D2 this sum,
2,908,464, equals the "with hits" count of the "ctx all" log line, which the production chain did not keep). The first round whose share falls below
tol, or whose note says it repeats an earlier round, is where the build would have stopped; the moves of the rounds
after it are what the tolerance gives up. Read-only.

  python -m mag_pipeline.analysis.cpg_assign.amend11_stoptol [--tol 0.001] [--out amend11_stoptol.tsv]
"""
import argparse
import csv
import glob
import json
import os
import statistics

PROD = "/mnt/hot/prfba_taxfold_runs/_cpg_prod"
HERE = os.path.dirname(os.path.abspath(__file__))


def n_hits_of(metrics_json):
    m = json.load(open(metrics_json))
    return int(m["build_read_pair_n_with_hits"]) + int(m["build_contig_n_with_hits"])


def replay(traj, n_hits, tol):
    rows = list(csv.DictReader(open(traj), delimiter="\t"))
    moves = []
    for r in rows[1:]:
        mv = sum(float(r[k] or 0) for k in ("build_read_pair_moved", "build_contig_moved"))
        moves.append((int(r["iteration"]), mv, "repeats iteration" in (r["note"] or "")))
    stop, why = None, None
    for it, mv, rep in moves:
        if mv < 1e-9:
            stop, why = it, "fixed_point"
            break
        if mv < tol * n_hits:
            stop, why = it, "tolerance"
            break
        if rep:
            stop, why = it, "cycle"
            break
    last = moves[-1][0] if moves else 0
    if stop is None:
        stop, why = last, "limit"
    cut = sum(mv for it, mv, _ in moves if it > stop)
    return dict(rounds_run=last, fixed_point=any(mv < 1e-9 for _, mv, _ in moves), stop_round=stop, stop_reason=why,
                share_at_stop=next((mv for it, mv, _ in moves if it == stop), 0.0) / n_hits,
                moved_after_stop=cut, moved_after_stop_share=cut / n_hits)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tol", type=float, default=0.001)
    ap.add_argument("--out", default=os.path.join(HERE, "amend11_stoptol.tsv"))
    a = ap.parse_args(argv)
    out = []
    for traj in sorted(glob.glob(f"{PROD}/*/build/amend1_G1m_all/trajectory.tsv")):
        s = traj.split("/")[-4]
        if not open(f"{PROD}/{s}/chain.log").read().count("chain done"):
            continue                                       # SF2_A_H2O's stale -p 0.5 builds have no finished chain
        nh = n_hits_of(os.path.join(os.path.dirname(traj), "metrics.json"))
        if not nh:
            continue
        out.append(dict(sample=s, n_hits=nh, **replay(traj, nh, a.tol)))
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t")
        w.writeheader()
        w.writerows(out)
    st = [r["stop_round"] for r in out]
    cut = [r["moved_after_stop_share"] for r in out]
    summ = dict(tol=a.tol, builds=len(out), stop_reasons={k: sum(r["stop_reason"] == k for r in out)
                                                           for k in ("fixed_point", "tolerance", "cycle", "limit")},
                stop_round_median=statistics.median(st), stop_round_range=[min(st), max(st)],
                rounds_run_median=statistics.median(r["rounds_run"] for r in out),
                reached_fixed_point=sum(r["fixed_point"] for r in out),
                moved_after_stop_share_median=statistics.median(cut), moved_after_stop_share_max=max(cut))
    json.dump(summ, open(a.out.replace(".tsv", ".json"), "w"), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
