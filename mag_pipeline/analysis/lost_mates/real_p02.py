"""Amendment 3 of README.md: SF2_A_H2O's production maps at -p 0.2 (the lane's redo, 2026-12-11) against Result 2's
permissive read map and Result 3's direct maps. Read-only on the run; outputs under /mnt/hot/lost_mates/SF2_A_H2O/
real_p02 and results/real_p02.json.

    python analysis/lost_mates/real_p02.py extract   # sampled mates' rows + sequences from the new step-8 work
    python analysis/lost_mates/real_p02.py score     # -> results/real_p02.json
"""
from __future__ import annotations

import collections
import gzip
import hashlib
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, "/home/freiburger/Documents/prFBA")
import p_sweep as PS  # noqa: E402
from mag_pipeline import cluster as CL  # noqa: E402
from mag_pipeline import common as C  # noqa: E402
from mag_pipeline import fragsearch as F  # noqa: E402

RUN = PS.RUN
WORK = os.path.join(RUN, "clusters/work")                       # the new (-p 0.2) step-8 work
OLD = "/mnt/hot/magp_runs/SF2_A_H2O/clusters/work_p05_2026-12-10"
FD = os.path.join(RUN, "fragments")
PSW = PS.OUT                                                    # Result 2's sample and maps
CSW = "/mnt/hot/lost_mates/SF2_A_H2O/contig_sweep"              # Result 3's direct maps
OUT = "/mnt/hot/lost_mates/SF2_A_H2O/real_p02"
RES = os.path.join(HERE, "results")
N_CAP = PS.N_CAP
OLD_READS = dict(paf_lines=137_067_156, seconds=4723.6, peak_child_rss_gb=42.68)   # clusters/work_p05/map.json


def _key(b):
    return (b.target, b.ts, b.te, b.qs, b.qe, b.strand, int(b.AS))


def _sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def _records(fh, keep=None):
    """{name: sequence} of a FASTA stream, only names in keep when given."""
    out, name, seq = {}, None, []
    for line in fh:
        if line[0] == ">":
            if name is not None:
                out[name] = "".join(seq)
            q = line[1:].split()[0]
            name, seq = (q if keep is None or q in keep else None), []
        elif name is not None:
            seq.append(line.strip())
    if name is not None:
        out[name] = "".join(seq)
    return out


def cmd_extract():
    os.makedirs(OUT, exist_ok=True)
    names = os.path.join(PSW, "names.txt")
    cmd = (f"zcat {os.path.join(WORK, 'reads.paf.gz')} | awk -F'\\t' 'NR==FNR {{q[$1]=1; next}} ($1 in q)' "
           f"{names} - > {os.path.join(OUT, 'real02.paf')}")
    subprocess.run(["bash", "-c", "set -o pipefail; " + cmd], check=True)
    keep = set(open(names).read().split())
    with gzip.open(os.path.join(WORK, "queries_reads.fa.gz"), "rt") as fh:
        new = _records(fh, keep)
    with open(os.path.join(PSW, "sample.fa")) as fh:
        old = _records(fh)
    diff = [q for q in keep if new.get(q) != old.get(q)]
    ident = dict(sampled_mates=len(keep), found_in_new_pool=len(new), in_sample_fa=len(old),
                 sequence_differs=len(diff), examples=sorted(diff)[:8])
    json.dump(ident, open(os.path.join(OUT, "sequences.json"), "w"), indent=1)
    print(ident, flush=True)


def _targets(path):
    return {r["gid"]: int(r["size"]) for r in C.read_tsv(path)}


def _map_stats(path, key):
    m = json.load(open(path))
    s = m.get(key) or {}
    params = (m.get("params") or {}).get({"contigs": "contig"}.get(key, key))       # map.json names it "contig"
    return dict(params=params, paf_lines=s.get("paf_lines"), seconds=s.get("seconds"),
                peak_child_rss_gb=s.get("peak_child_rss_gb"), cmd=s.get("cmd"))


def _same_rows(a_path, b_path):
    a, b = PS.runs(a_path), PS.runs(b_path)
    ka = {q: {_key(x) for x in bl} for q, bl in a.items()}
    kb = {q: {_key(x) for x in bl} for q, bl in b.items()}
    qs = set(ka) | set(kb)
    return dict(queries=len(qs), rows_a=sum(len(v) for v in ka.values()), rows_b=sum(len(v) for v in kb.values()),
                queries_equal=sum(ka.get(q, set()) == kb.get(q, set()) for q in qs))


def cmd_score():
    os.makedirs(RES, exist_ok=True)
    out = {}
    # ---- identity checks
    t_new, t_old = _targets(os.path.join(WORK, "targets.tsv")), _targets(os.path.join(OLD, "targets.tsv"))
    seqs = json.load(open(os.path.join(OUT, "sequences.json")))
    pool_new = json.load(open(os.path.join(WORK, "pool.json")))["reads"]["n_pool"]
    pool_old = json.load(open(os.path.join(OLD, "pool.json")))["reads"]["n_pool"]
    mnew = _map_stats(os.path.join(WORK, "map.json"), "reads")
    flags = list(mnew["params"] or [])
    p_flag = flags[flags.index("-p") + 1] if "-p" in flags else None
    ident = dict(targets_same=t_new == t_old, n_targets=len(t_new),
                 pool_pairs_same=pool_new == pool_old, pool_pairs=pool_new,
                 sequences_same=seqs["sequence_differs"] == 0 and seqs["found_in_new_pool"] == seqs["sampled_mates"],
                 reads_p=p_flag, sequences=seqs)
    ident["passed"] = bool(ident["targets_same"] and ident["pool_pairs_same"] and ident["sequences_same"]
                           and p_flag == "0.2")
    out["identity"] = ident

    # ---- reads: nesting, decisions, rows
    sel = np.load(os.path.join(PSW, "sample_pairs.npy"))
    perm = PS.runs(os.path.join(PSW, "permissive.paf.gz"))
    p05 = PS.runs(os.path.join(PSW, "prod.paf"))
    r02 = PS.runs(os.path.join(OUT, "real02.paf"))
    nest = collections.Counter()
    nest_ex = []
    status = {k: collections.Counter() for k in ("real02", "emu02", "perm", "p05")}
    diff = {k: collections.Counter() for k in ("vs_perm", "vs_emu02", "vs_p05")}
    ex = collections.defaultdict(list)
    rows = collections.Counter()
    for j in sel.tolist():
        mates = (f"r{j}/1", f"r{j}/2")
        pm = [perm.get(q, []) for q in mates]
        capped = any(PS.n_sec(bl) >= N_CAP for bl in pm)
        stratum = "perm_capped" if capped else "main"
        arms = dict(real02=[r02.get(q, []) for q in mates], perm=pm, p05=[p05.get(q, []) for q in mates],
                    emu02=[F.emulate_mm_filter(bl, **dict(PS.FILTER, pri_ratio=0.2)) if bl else [] for bl in pm])
        for k, bls in arms.items():
            rows[k] += sum(len(bl) for bl in bls)
        for q, bp, b2, b5 in zip(mates, pm, arms["real02"], arms["p05"]):
            if PS.n_sec(bp) >= N_CAP:
                nest["skipped_perm_capped"] += 1
                continue
            P, R, M = ({_key(b) for b in x} for x in (b5, b2, bp))
            nest["mates"] += 1
            nest["real02_in_perm"] += R <= M
            nest["p05_in_real02"] += P <= R
            if not (P <= R <= M) and len(nest_ex) < 8:
                nest_ex.append(dict(query=q, p05_not_in_real02=len(P - R), real02_not_in_perm=len(R - M)))
        d = {k: PS.decide(bls) for k, bls in arms.items()}
        for k in d:
            status[k][CL.FRAGMENT_STATUS[d[k][0]]] += 1
        for name, other in (("vs_perm", "perm"), ("vs_emu02", "emu02"), ("vs_p05", "p05")):
            a, b = d["real02"], d[other]
            if a != b:
                diff[name][f"{stratum}: changed"] += 1
                if a[0] == CL.TH_OK or b[0] == CL.TH_OK:
                    diff[name][f"{stratum}: changed, informative in either"] += 1
                kind = (f"{CL.FRAGMENT_STATUS[b[0]]}->{CL.FRAGMENT_STATUS[a[0]]}" if a[0] != b[0]
                        else ("set grows" if b[1] < a[1] else "set shrinks" if a[1] < b[1] else "set differs"))
                diff[name][f"{stratum}: {kind}"] += 1
                if len(ex[f"{name} {kind}"]) < 5:
                    ex[f"{name} {kind}"].append(dict(pair=j, stratum=stratum, real02=[a[0], sorted(a[1])[:6]],
                                                     other=[b[0], sorted(b[1])[:6]]))
    inf_perm = status["perm"]["clustered"]
    share = diff["vs_perm"]["main: changed, informative in either"] / max(inf_perm, 1)
    out["reads"] = dict(
        sample_pairs=int(len(sel)), nesting=dict(nest, examples=nest_ex),
        status={k: dict(v) for k, v in status.items()}, diff={k: dict(v) for k, v in diff.items()},
        informative_perm=int(inf_perm), changed_vs_perm_share_of_informative=share,
        rows=dict(rows), rows_real02_over_p05=rows["real02"] / max(rows["p05"], 1),
        # the prediction: emulated 0.2 over production's -p 0.5 rows (Result 2's 1.262 was over the emulated 0.5
        # arm, which keeps fewer rows than production: 1.170 on this sample, smoke test 2026-12-11)
        rows_emulated02_over_p05=rows["emu02"] / max(rows["p05"], 1),
        whole_map=dict(new={k: mnew[k] for k in ("paf_lines", "seconds", "peak_child_rss_gb")}, old=OLD_READS,
                       lines_ratio=(mnew["paf_lines"] or 0) / OLD_READS["paf_lines"]),
        examples=ex)
    out["confirmed"] = bool(ident["passed"] and share <= 0.001)

    # ---- side checks: E1 and contigs against Result 3's direct maps
    side = {"E1": _same_rows(os.path.join(FD, "e1", "hits.paf.gz"), os.path.join(CSW, "direct02_E.paf.gz"))}
    q_new, q_old = os.path.join(WORK, "queries_contigs.fa"), os.path.join(OLD, "queries_contigs.fa")
    same_q = _sha(q_new) == _sha(q_old)
    side["contigs"] = dict(queries_same=same_q, map=_map_stats(os.path.join(WORK, "map.json"), "contigs"),
                           **(_same_rows(os.path.join(WORK, "contigs.paf.gz"),
                                         os.path.join(CSW, "direct02_C.paf.gz")) if same_q else {}))
    out["side_checks"] = side
    json.dump(out, open(os.path.join(RES, "real_p02.json"), "w"), indent=1, default=str)
    print(json.dumps({k: v for k, v in out.items() if k != "reads"}, indent=1, default=str))
    print(json.dumps({k: v for k, v in out["reads"].items() if k != "examples"}, indent=1, default=str))


if __name__ == "__main__":
    {"extract": cmd_extract, "score": cmd_score}[sys.argv[1]]()
