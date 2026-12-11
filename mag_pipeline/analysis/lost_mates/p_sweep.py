"""Amendment 1 of README.md: the all-genome effect of step 8's `-p 0.5` on top-hit decisions. One permissive map
of a 200,000-pair sample, minimap2's selection re-applied at pri_ratio 0.5 / 0.2 / 0.1 (0.01 = as mapped), production's
own rows as the control. Read-only on the run; outputs under /mnt/hot/lost_mates/SF2_A_H2O/p_sweep and results/.

    python analysis/lost_mates/p_sweep.py sample   # sample.fa + names
    python analysis/lost_mates/p_sweep.py map      # permissive.paf.gz (minimap2, 16 threads)
    python analysis/lost_mates/p_sweep.py prod     # production rows of the sampled mates
    python analysis/lost_mates/p_sweep.py score    # -> results/p_sweep.json
"""
from __future__ import annotations

import collections
import gzip
import json
import os
import resource
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, "/home/freiburger/Documents/prFBA")
from mag_pipeline import cluster as CL  # noqa: E402
from mag_pipeline import common as C  # noqa: E402
from mag_pipeline import fragsearch as F  # noqa: E402

RUN = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all/SF2_A_H2O.combined_031"
WORK = os.path.join(RUN, "clusters/work")
OUT = "/mnt/hot/lost_mates/SF2_A_H2O/p_sweep"
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
N_SAMPLE, SEED = 200_000, 20261210
PERMISSIVE = ("-c", "-N", "1000", "-p", "0.01", "--secondary=yes", "--frag=no")
ARMS = (0.5, 0.2, 0.1)
FILTER = dict(F.PRODUCTION_FILTER, best_n=1000, min_diff=2 * 21)
N_CAP = 1000


def cmd_sample():
    os.makedirs(OUT, exist_ok=True)
    n = json.load(open(os.path.join(WORK, "pool.json")))["reads"]["n_pool"]
    sel = np.sort(np.random.default_rng(SEED).choice(n, N_SAMPLE, replace=False))
    keep = np.zeros(n, dtype=bool)
    keep[sel] = True
    np.save(os.path.join(OUT, "sample_pairs.npy"), sel)
    w = 0
    with gzip.open(os.path.join(WORK, "queries_reads.fa.gz"), "rt") as fh, \
            open(os.path.join(OUT, "sample.fa"), "w") as out, open(os.path.join(OUT, "names.txt"), "w") as nm:
        take = False
        for line in fh:
            if line[0] == ">":
                q = line[1:].split()[0]
                take = bool(keep[int(q[1:q.index("/")])])
                if take:
                    nm.write(q + "\n")
                    w += 1
            if take:
                out.write(line)
    print(dict(pool_pairs=n, sampled_pairs=int(len(sel)), records=w), flush=True)


def cmd_map():
    targets = [r["path"] for r in C.read_tsv(os.path.join(WORK, "targets.tsv"))]
    t0 = time.time()
    s = F.map_fragments(os.path.join(OUT, "sample.fa"), targets, os.path.join(OUT, "permissive.paf.gz"),
                        preset="sr", threads=16, split_index="4G", extra=PERMISSIVE,
                        tmp_dir=os.path.join(OUT, "mm2split"))
    s["wall_s"] = round(time.time() - t0, 1)
    s["self_maxrss_gb"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e6
    json.dump(s, open(os.path.join(OUT, "map.json"), "w"), indent=1, default=str)
    print({k: s.get(k) for k in ("wall_s", "paf_lines", "peak_child_rss_gb", "seconds")}, flush=True)


def cmd_prod():
    names = os.path.join(OUT, "names.txt")
    cmd = (f"zcat {os.path.join(WORK, 'reads.paf.gz')} | awk -F'\\t' 'NR==FNR {{q[$1]=1; next}} ($1 in q)' "
           f"{names} - > {os.path.join(OUT, 'prod.paf')}")
    subprocess.run(["bash", "-c", "set -o pipefail; " + cmd], check=True)
    print("prod done", flush=True)


def runs(path):
    out = {}
    for q, qlen, blocks in CL.iter_paf_runs(path):
        out.setdefault(q, []).extend(blocks)
    return out


def n_sec(blocks):
    return sum(1 for b in blocks if b.tp == "S")


def decide(per_mate):
    """per_mate: [(blocks)] of the pair's mates -> (status, frozenset top set)."""
    hits = [CL.genome_hits(bl) for bl in per_mate]
    qi = [CL._query_info(bl, h, N_CAP) for h, bl in zip(hits, per_mate)]
    b = CL._TopHitBuilder(1, CL.TOPHIT_RATIO, CL.MAX_TOPHITS, cap_rule=CL.CAP_RULE)
    b.add(0, CL.merge_mates(*hits), any(c for _, c, _ in qi), qi)
    a = b.arrays()
    return int(a["status"][0]), frozenset(np.asarray(b.vocab)[a["gidx"]].tolist())


def cmd_score():
    os.makedirs(RES, exist_ok=True)
    sel = np.load(os.path.join(OUT, "sample_pairs.npy"))
    perm = runs(os.path.join(OUT, "permissive.paf.gz"))
    prod = runs(os.path.join(OUT, "prod.paf"))
    ctrl = collections.Counter()
    ctrl_ex = []
    rows = collections.Counter()
    status = {a: collections.Counter() for a in ARMS + (0.01,)}
    changed = {a: collections.Counter() for a in ARMS + (0.01,)}
    ch_ex = collections.defaultdict(list)
    n_perm_capped = 0
    vs001 = {a: collections.Counter() for a in ARMS}
    for j in sel.tolist():
        mates = (f"r{j}/1", f"r{j}/2")
        pm = [perm.get(q, []) for q in mates]
        capped_perm = any(n_sec(bl) >= N_CAP for bl in pm)
        n_perm_capped += capped_perm
        em = {0.01: pm}
        for a in ARMS:
            em[a] = [F.emulate_mm_filter(bl, **dict(FILTER, pri_ratio=a)) if bl else [] for bl in pm]
        for a, bls in em.items():
            rows[a] += sum(len(bl) for bl in bls)
        # control: the 0.5 arm against production's own rows, per mate
        for q, bl in zip(mates, em[0.5]):
            if any(n_sec(x) >= N_CAP for x in [perm.get(q, [])]):
                ctrl["skipped_perm_capped"] += 1
                continue
            got, want = CL.genome_hits(bl), CL.genome_hits(prod.get(q, []))
            same = set(got) == set(want) and all(abs(got[g][0] - want[g][0]) < 1e-6 for g in got)
            ctrl["same" if same else "differs"] += 1
            if not same and len(ctrl_ex) < 8:
                ctrl_ex.append(dict(query=q, only_emulated=sorted(set(got) - set(want))[:5],
                                    only_production=sorted(set(want) - set(got))[:5]))
        d = {a: decide(bls) for a, bls in em.items()}
        base = d[0.5]
        for a in ARMS:                                   # each arm against the permissive arm directly
            if d[a] != d[0.01]:
                vs001[a]["perm_capped" if capped_perm else "main"] += 1
                if d[0.01][0] == CL.TH_OK or d[a][0] == CL.TH_OK:
                    vs001[a][("perm_capped" if capped_perm else "main") + ", informative in either"] += 1
        for a in d:
            status[a][CL.FRAGMENT_STATUS[d[a][0]]] += 1
            if a == 0.5:
                continue
            stratum = "perm_capped" if capped_perm else "main"
            if d[a] != base:
                kind = (f"{CL.FRAGMENT_STATUS[base[0]]}->{CL.FRAGMENT_STATUS[d[a][0]]}" if base[0] != d[a][0]
                        else ("set grows" if base[1] < d[a][1] else "set shrinks" if d[a][1] < base[1]
                              else "set differs"))
                changed[a][f"{stratum}: {kind}"] += 1
                changed[a][f"{stratum}: changed"] += 1
                if base[0] == CL.TH_OK:
                    changed[a][f"{stratum}: changed, informative at 0.5"] += 1
                if a == 0.01 and len(ch_ex[kind]) < 5:
                    ch_ex[kind].append(dict(pair=j, at_05=[base[0], sorted(base[1])[:6]],
                                            at_001=[d[a][0], sorted(d[a][1])[:6]]))
    inf05 = status[0.5]["clustered"]
    c_total = ctrl["same"] + ctrl["differs"]
    out = dict(sample_pairs=int(len(sel)), perm_capped_pairs=int(n_perm_capped),
               control=dict(ctrl, share_same=ctrl["same"] / max(c_total, 1),
                            passed=bool(ctrl["same"] >= 0.99 * c_total)),
               control_examples=ctrl_ex, status_by_arm={str(a): dict(v) for a, v in status.items()},
               changed_vs_05={str(a): dict(v) for a, v in changed.items() if a != 0.5},
               informative_at_05=int(inf05),
               changed_share_of_informative={str(a): changed[a]["main: changed, informative at 0.5"] / max(inf05, 1)
                                             for a in changed if a != 0.5},
               changed_any_share_of_sample={str(a): (changed[a]["main: changed"] + changed[a]["perm_capped: changed"])
                                            / len(sel) for a in changed if a != 0.5},
               differs_from_001={str(a): dict(v) for a, v in vs001.items()},
               differs_from_001_share_of_informative={str(a): vs001[a]["main, informative in either"] / max(
                   status[0.01]["clustered"], 1) for a in ARMS},
               rows_by_arm={str(a): int(v) for a, v in rows.items()},
               rows_rel_05={str(a): rows[a] / max(rows[0.5], 1) for a in rows},
               map=json.load(open(os.path.join(OUT, "map.json"))) if os.path.isfile(os.path.join(OUT, "map.json"))
               else None, change_examples=ch_ex)
    v = out["changed_share_of_informative"]["0.01"]
    out["benign"] = bool(out["control"]["passed"] and v <= 0.001)
    json.dump(out, open(os.path.join(RES, "p_sweep.json"), "w"), indent=1, default=str)
    print(json.dumps({k: v for k, v in out.items() if k not in ("change_examples", "control_examples", "map")},
                     indent=1, default=str))


if __name__ == "__main__" and sys.argv[1] != "check":
    {"sample": cmd_sample, "map": cmd_map, "prod": cmd_prod, "score": cmd_score}[sys.argv[1]]()


def cmd_check():
    """Advisor checks (2026-12-10): (1) decisions re-based on production's own rows (prod.paf) instead of the emulated
    0.5 arm; how many of the control's differing mates sit in changed pairs; (2) taxfold's C0 on the sample: per (pair,
    step-1 reference) matched bases of each arm against the small MAG-target map (mags_reads.paf.gz)."""
    TFX = "/mnt/hot/prfba_taxfold_runs/_cpg_prod/SF2_A_H2O"
    small_paf = os.path.join(OUT, "small.paf")
    if not os.path.isfile(small_paf):
        cmd = (f"zcat {os.path.join(TFX, 'mags_reads.paf.gz')} | awk -F'\\t' 'NR==FNR {{q[$1]=1; next}} ($1 in q)' "
               f"{os.path.join(OUT, 'names.txt')} - > {small_paf}")
        subprocess.run(["bash", "-c", "set -o pipefail; " + cmd], check=True)
    refs = set(json.load(open(os.path.join(TFX, "mag_targets.json")))["refs"])
    sel = np.load(os.path.join(OUT, "sample_pairs.npy"))
    perm = runs(os.path.join(OUT, "permissive.paf.gz"))
    prod = runs(os.path.join(OUT, "prod.paf"))
    small = runs(small_paf)
    arms = (0.5, 0.2)
    ch = {a: collections.Counter() for a in ("prod_vs_0.01", "prod_vs_0.2", "emul05_vs_prod")}
    ctrl_diff_mates, ctrl_diff_in_changed, extra_side = 0, 0, collections.Counter()
    c0 = {k: collections.Counter() for k in ("prod", "0.5", "0.2", "0.01")}
    for j in sel.tolist():
        mates = (f"r{j}/1", f"r{j}/2")
        pm = [perm.get(q, []) for q in mates]
        capped_perm = any(n_sec(bl) >= N_CAP for bl in pm)
        em = {0.01: pm}
        for a in arms:
            em[a] = [F.emulate_mm_filter(bl, **dict(FILTER, pri_ratio=a)) if bl else [] for bl in pm]
        pr = [prod.get(q, []) for q in mates]
        dp, d01, d02, d05 = decide(pr), decide(em[0.01]), decide(em[0.2]), decide(em[0.5])
        st = "perm_capped" if capped_perm else "main"
        if dp != d01:
            ch["prod_vs_0.01"][st] += 1
            if dp[0] == CL.TH_OK or d01[0] == CL.TH_OK:
                ch["prod_vs_0.01"][st + ", informative in either"] += 1
        if dp != d02:
            ch["prod_vs_0.2"][st] += 1
        if dp != d05:
            ch["emul05_vs_prod"][st] += 1
        # the control's differing mates (uncapped mates only, as in score)
        pair_has_diff = False
        for q, bl05, blp, blperm in zip(mates, em[0.5], pr, pm):
            if n_sec(blperm) >= N_CAP:
                continue
            got, want = CL.genome_hits(bl05), CL.genome_hits(blp)
            if not (set(got) == set(want) and all(abs(got[g][0] - want[g][0]) < 1e-6 for g in got)):
                ctrl_diff_mates += 1
                pair_has_diff = True
                extra_side["production has genomes the emulation lacks"] += bool(set(want) - set(got))
                extra_side["emulation has genomes production lacks"] += bool(set(got) - set(want))
                extra_side["same genomes, other scores"] += set(got) == set(want)
        if pair_has_diff and dp != d01:
            ctrl_diff_in_changed += 1
        # C0 on the sample: matched bases per step-1 reference, merged over mates
        sm = CL.merge_mates(*[{g: v for g, v in CL.genome_hits(small.get(q, [])).items() if g in refs}
                              for q in mates])
        for name, bls in (("prod", pr), ("0.5", em[0.5]), ("0.2", em[0.2]), ("0.01", em[0.01])):
            big = CL.merge_mates(*[{g: v for g, v in CL.genome_hits(bl).items() if g in refs} for bl in bls])
            for g in set(big) & set(sm):
                c0[name]["both"] += 1
                c0[name]["equal"] += big[g][1] == sm[g][1]
                c0[name]["small_higher"] += sm[g][1] > big[g][1]
    infp = None
    out = dict(changed=dict((k, dict(v)) for k, v in ch.items()),
               control_differing_mates=ctrl_diff_mates, control_differing_in_pairs_changed_prod_vs_001=ctrl_diff_in_changed,
               control_difference_kind=dict(extra_side),
               c0_on_sample={k: dict(v, share_equal=v["equal"] / max(v["both"], 1)) for k, v in c0.items()})
    json.dump(out, open(os.path.join(RES, "p_sweep_check.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__" and sys.argv[1] == "check":
    cmd_check()
