"""Amendment 2 of README.md: the effect of `-p 0.5` on step 8's contigs (C) and on step 7's E1 fragments (E). One
permissive map-ont map per set against that set's own production targets; minimap2's selection re-applied at pri_ratio
0.5 / 0.2 / 0.1 (0.01 = as mapped); production's own rows as the control and as the base of the comparison.
Read-only on the run; outputs under OUT and results/.

    python analysis/lost_mates/contig_sweep.py map C     # permissive_C.paf.gz (minimap2, CPU)
    python analysis/lost_mates/contig_sweep.py map E     # permissive_E.paf.gz
    python analysis/lost_mates/contig_sweep.py map C 0.2 # direct02_C.paf.gz: production's flags with -p 0.2 (addendum)
    python analysis/lost_mates/contig_sweep.py map E 0.2 # direct02_E.paf.gz
    python analysis/lost_mates/contig_sweep.py score     # -> results/contig_sweep.json
"""
from __future__ import annotations

import collections
import functools
import json
import os
import resource
import sys
import time

import numpy as np

sys.path.insert(0, "/home/freiburger/Documents/prFBA")
from mag_pipeline import cluster as CL  # noqa: E402
from mag_pipeline import common as C  # noqa: E402
from mag_pipeline import fragments as FR  # noqa: E402
from mag_pipeline import fragsearch as F  # noqa: E402
from mag_pipeline import refdb as RD  # noqa: E402

RUN = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all/SF2_A_H2O.combined_031"
WORK = os.path.join(RUN, "clusters/work")
FD = os.path.join(RUN, "fragments")
OUT = "/mnt/hot/lost_mates/SF2_A_H2O/contig_sweep"
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
PERMISSIVE = ("-c", "-N", "1000", "-p", "0.01")
DIRECT02 = ("-c", "-N", "1000", "-p", "0.2")             # addendum: CONTIG_MM_EXTRA / E1_MM_EXTRA with -p 0.2
ARMS = (0.5, 0.2, 0.1)
FILTER = dict(F.PRODUCTION_FILTER, best_n=1000)          # min_diff 30 = 2k, map-ont
N_CAP = 1000
SETS = {"C": dict(query=os.path.join(WORK, "queries_contigs.fa"), targets=os.path.join(WORK, "targets.tsv"),
                  prod=os.path.join(WORK, "contigs.paf.gz")),
        "E": dict(query=os.path.join(FD, "queries_e1.fa"), targets=os.path.join(FD, "e1", "targets.tsv"),
                  prod=os.path.join(FD, "e1", "hits.paf.gz"))}
NEED_GB, FLOOR_GB = 36, 20       # production peaks: contigs 31.2 GB, E1 32.6 GB; FM floor (Andrew 2026-12-10)

assert FR.E1_PRESET == CL.CONTIG_PRESET == "map-ont"
assert F.PRODUCTION_FILTER["min_diff"] == 30


def _avail_gb():
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1048576
    raise RuntimeError("no MemAvailable")


def _paf(which, p):
    return os.path.join(OUT, (f"permissive_{which}" if p == "0.01" else f"direct02_{which}") + ".paf.gz")


def cmd_map(which, p="0.01"):
    s_ = SETS[which]
    extra = {"0.01": PERMISSIVE, "0.2": DIRECT02}[p]
    tag = which if p == "0.01" else f"{which}_02"
    os.makedirs(OUT, exist_ok=True)
    t_wait = time.time()
    while _avail_gb() < NEED_GB + FLOOR_GB:
        if time.time() - t_wait > 12 * 3600:
            raise SystemExit(f"waited 12 h for {NEED_GB + FLOOR_GB} GB available")
        time.sleep(60)
    targets = [r["path"] for r in C.read_tsv(s_["targets"])]
    t0 = time.time()
    s = F.map_fragments(s_["query"], targets, _paf(which, p), preset="map-ont",
                        threads=12, split_index="4G", extra=extra, tmp_dir=os.path.join(OUT, f"mm2split_{tag}"))
    s["waited_s"] = round(t0 - t_wait, 1)
    s["wall_s"] = round(time.time() - t0, 1)
    s["children_maxrss_gb"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1048576
    json.dump(s, open(os.path.join(OUT, f"map_{tag}.json"), "w"), indent=1, default=str)
    print({k: s.get(k) for k in ("waited_s", "wall_s", "paf_lines", "peak_child_rss_gb", "seconds")}, flush=True)


def runs(path):
    out = {}
    for q, qlen, blocks in CL.iter_paf_runs(path):
        out.setdefault(q, []).extend(blocks)
    return out


def n_sec(blocks):
    return sum(1 for b in blocks if b.tp == "S")


def decide_contig(blocks):
    """step 8's contig decision (tophits_from_pafs): (status, frozenset top set)."""
    hits = CL.genome_hits(blocks)
    qi = CL._query_info(blocks, hits, N_CAP)
    b = CL._TopHitBuilder(1, CL.TOPHIT_RATIO, CL.MAX_TOPHITS, cap_rule=CL.CAP_RULE)
    b.add(0, qi[0], qi[1], [qi])
    a = b.arrays()
    return int(a["status"][0]), frozenset(np.asarray(b.vocab)[a["gidx"]].tolist())


def _row_key(b):
    return (b.target, b.ts, b.te, b.qs, b.qe, b.strand, int(b.AS)) if hasattr(b, "strand") else \
        (b.target, b.ts, b.te, b.qs, b.qe, int(b.AS))


def nesting(prod, d02, perm):
    """Addendum check (a): for queries under the cap in the permissive map, production's rows within the direct
    -p 0.2 rows, and those within the permissive rows (target, coordinates, AS)."""
    c = collections.Counter()
    ex = []
    for q in set(prod) | set(d02) | set(perm):
        pm = perm.get(q, [])
        if n_sec(pm) >= N_CAP:
            c["skipped_perm_capped"] += 1
            continue
        P, D, M = ({_row_key(b) for b in x.get(q, [])} for x in (prod, d02, perm))
        c["queries"] += 1
        c["prod_in_d02"] += P <= D
        c["d02_in_perm"] += D <= M
        c["prod_in_perm"] += P <= M
        if not (P <= D <= M) and len(ex) < 8:
            ex.append(dict(query=q, prod_not_in_d02=len(P - D), d02_not_in_perm=len(D - M)))
    return dict(c, examples=ex)


def _same_hits(got, want, idx):
    return set(got) == set(want) and all(abs(float(got[g][idx]) - float(want[g][idx])) < 1e-6 for g in got)


def score_contigs():
    perm = runs(_paf("C", "0.01"))
    prod = runs(SETS["C"]["prod"])
    d02 = runs(_paf("C", "0.2")) if os.path.isfile(_paf("C", "0.2")) else None
    extra_q = set(prod) - set(perm)
    rows = collections.Counter()
    ctrl, ctrl_ex = collections.Counter(), []
    real = ("prod", "d02") if d02 is not None else ("prod",)
    status = {k: collections.Counter() for k in real + (0.5, 0.2, 0.1, 0.01)}
    diff = {k: collections.Counter() for k in real + (0.5, 0.2, 0.1)}
    inf_main = collections.Counter()           # main stratum, clustered at the arm or at 0.01
    ex = collections.defaultdict(list)
    n_capped = 0
    for q in sorted(set(perm) | set(prod) | set(d02 or ())):
        pm = perm.get(q, [])
        capped = n_sec(pm) >= N_CAP
        n_capped += capped
        st = "perm_capped" if capped else "main"
        em = {0.01: pm}
        for a in ARMS:
            em[a] = F.emulate_mm_filter(pm, **dict(FILTER, pri_ratio=a)) if pm else []
        em["prod"] = prod.get(q, [])
        if d02 is not None:
            em["d02"] = d02.get(q, [])
        for k, bl in em.items():
            rows[k] += len(bl)
        if not capped:
            same = _same_hits(CL.genome_hits(em[0.5]), CL.genome_hits(em["prod"]), 0)
            ctrl["same" if same else "differs"] += 1
            if not same and len(ctrl_ex) < 8:
                g, w = CL.genome_hits(em[0.5]), CL.genome_hits(em["prod"])
                ctrl_ex.append(dict(query=q, only_emulated=sorted(set(g) - set(w))[:5],
                                    only_production=sorted(set(w) - set(g))[:5]))
        d = {k: decide_contig(bl) for k, bl in em.items()}
        for k in status:
            status[k][CL.FRAGMENT_STATUS[d[k][0]]] += 1
        for k in diff:
            if st == "main" and (d[k][0] == CL.TH_OK or d[0.01][0] == CL.TH_OK):
                inf_main[k] += 1
            if d[k] != d[0.01]:
                diff[k][st] += 1
                if d[k][0] == CL.TH_OK or d[0.01][0] == CL.TH_OK:
                    diff[k][st + ", informative in either"] += 1
                    kind = (f"{CL.FRAGMENT_STATUS[d[k][0]]}->{CL.FRAGMENT_STATUS[d[0.01][0]]}" if d[k][0] != d[0.01][0]
                            else ("set grows" if d[k][1] < d[0.01][1] else "set shrinks" if d[0.01][1] < d[k][1]
                                  else "set differs"))
                    diff[k][f"{st}: {kind}"] += 1
                    if k in real and len(ex[f"{k}: {kind}"]) < 5:
                        ex[f"{k}: {kind}"].append(dict(query=q, arm=[d[k][0], sorted(d[k][1])[:6]],
                                             at_001=[d[0.01][0], sorted(d[0.01][1])[:6]]))
    n_ctrl = ctrl["same"] + ctrl["differs"]
    nest = nesting(prod, d02, perm) if d02 is not None else None
    out = dict(queries=len(set(perm) | set(prod) | set(d02 or ())), queries_only_in_production=len(extra_q),
               nesting=nest, rows_rel_prod={str(k): rows[k] / max(rows["prod"], 1) for k in rows},
               perm_capped=int(n_capped),
               control=dict(ctrl, share_same=ctrl["same"] / max(n_ctrl, 1), passed=bool(ctrl["same"] >= 0.99 * n_ctrl)),
               control_examples=ctrl_ex, status={str(k): dict(v) for k, v in status.items()},
               differs_from_001={str(k): dict(v) for k, v in diff.items()},
               rows={str(k): int(v) for k, v in rows.items()},
               rows_rel_05={str(k): rows[k] / max(rows[0.5], 1) for k in rows},
               informative_main_either={str(k): int(v) for k, v in inf_main.items()},
               share_changed_main={str(k): diff[k]["main, informative in either"] / max(inf_main[k], 1) for k in diff},
               examples=ex)
    return out


def _parse_with(emulate):
    return functools.partial(_ORIG_PARSE, emulate=emulate) if emulate else _ORIG_PARSE


_ORIG_PARSE = F.parse_paf


def select_arm(paf, frags, knobs, emulate):
    """fragments.select_e1 on `paf`, with its parse_paf given `emulate` (nothing else changes)."""
    F.parse_paf = _parse_with(emulate)
    try:
        return FR.select_e1(paf, frags, knobs, lineage_fn=RD.lineage)
    finally:
        F.parse_paf = _ORIG_PARSE


def _ekey(o):
    return tuple(sorted(str(x) for x in (o.get("selected") or [])))


def _resolved(o):
    return int(o.get("n_selected") or 0) > 0


def _ekind(oa, ob):
    ra, rb = _resolved(oa), _resolved(ob)
    if ra != rb:
        return "gained_resolution" if rb else "lost_resolution"
    if not ra:
        return "unresolved_both"
    if _ekey(oa) == _ekey(ob):
        return "same" if oa.get("tier") == ob.get("tier") else "same_set_other_tier"
    return "other_set"


def score_e1():
    frags = {r["fragment"]: int(r["length"]) for r in C.read_tsv(os.path.join(FD, "pool.tsv"))
             if r["sampled"] == "1" and r["band"] == "e1"}
    knobs = FR.settings_knobs()
    perm_paf = _paf("E", "0.01")
    res = {"prod": select_arm(SETS["E"]["prod"], frags, knobs, None), 0.01: select_arm(perm_paf, frags, knobs, None)}
    real = ("prod",)
    if os.path.isfile(_paf("E", "0.2")):
        res["d02"] = select_arm(_paf("E", "0.2"), frags, knobs, None)
        real = ("prod", "d02")
    for a in ARMS:
        res[a] = select_arm(perm_paf, frags, knobs, dict(FILTER, pri_ratio=a))
    # control and strata from the parsed hits
    pp = _ORIG_PARSE(perm_paf)
    p05 = _ORIG_PARSE(perm_paf, emulate=dict(FILTER, pri_ratio=0.5))
    pr = _ORIG_PARSE(SETS["E"]["prod"])
    capped = {f for f, h in pp.items() if h["n_secondary"] >= N_CAP}
    ctrl, ctrl_ex = collections.Counter(), []
    for f in frags:
        if f in capped:
            continue
        got = (p05.get(f) or {}).get("hits", {})
        want = (pr.get(f) or {}).get("hits", {})
        same = set(got) == set(want) and all(abs(got[g]["score"] - want[g]["score"]) < 1e-6 for g in got)
        ctrl["same" if same else "differs"] += 1
        if not same and len(ctrl_ex) < 8:
            ctrl_ex.append(dict(fragment=f, only_emulated=sorted(set(got) - set(want))[:5],
                                only_production=sorted(set(want) - set(got))[:5]))
    table = RD._lineage_table()
    diff = {k: collections.Counter() for k in real + (0.5, 0.2, 0.1)}
    ex = collections.defaultdict(list)
    for f in sorted(frags):
        st = "perm_capped" if f in capped else "main"
        for k in diff:
            kd = _ekind(res[k][f], res[0.01][f])
            diff[k][f"{st}: {kd}"] += 1
            if kd in ("same", "unresolved_both"):
                continue
            diff[k][st + ", changed"] += 1
            gs = set(_ekey(res[k][f])) | set(_ekey(res[0.01][f]))
            if any(g not in table for g in gs):
                diff[k][st + ", changed with a genome without lineage"] += 1
            if k in real and len(ex[f"{k}: {kd}"]) < 5:
                ex[f"{k}: {kd}"].append(dict(fragment=f, length=frags[f], arm=[res[k][f].get("tier"), _ekey(res[k][f])],
                                   at_001=[res[0.01][f].get("tier"), _ekey(res[0.01][f])]))
    resolved_either = {k: sum(1 for f in frags if f not in capped and (_resolved(res[k][f]) or _resolved(res[0.01][f])))
                       for k in diff}
    rows = {"prod": sum(h["n_blocks"] for h in pr.values()), "0.01": sum(h["n_blocks"] for h in pp.values())}
    if "d02" in res:
        rows["d02"] = sum(h["n_blocks"] for h in _ORIG_PARSE(_paf("E", "0.2")).values())
    perm_runs = runs(perm_paf)
    for a in ARMS:
        rows[str(a)] = sum(len(F.emulate_mm_filter(bl, **dict(FILTER, pri_ratio=a))) for bl in perm_runs.values())
    n_ctrl = ctrl["same"] + ctrl["differs"]
    nest = None
    if "d02" in res:
        nest = nesting(runs(SETS["E"]["prod"]), runs(_paf("E", "0.2")), perm_runs)
    allq = {k: dict(collections.Counter(_ekind(res["prod"][f], res[k][f]) for f in frags)) for k in res if k != "prod"}
    return dict(fragments=len(frags), perm_capped=len(capped), nesting=nest, prod_vs_arm_all_fragments=allq,
                rows_rel_prod={k: v / max(rows["prod"], 1) for k, v in rows.items()},
                control=dict(ctrl, share_same=ctrl["same"] / max(n_ctrl, 1), passed=bool(ctrl["same"] >= 0.99 * n_ctrl)),
                control_examples=ctrl_ex,
                resolved={str(k): sum(_resolved(o) for o in r.values()) for k, r in res.items()},
                differs_from_001={str(k): dict(v) for k, v in diff.items()},
                informative_main_either={str(k): v for k, v in resolved_either.items()},
                share_changed_main={str(k): diff[k]["main, changed"] / max(resolved_either[k], 1) for k in diff},
                rows=rows, rows_rel_05={k: v / max(rows["0.5"], 1) for k, v in rows.items()}, examples=ex)


def cmd_score():
    os.makedirs(RES, exist_ok=True)
    t0 = time.time()
    c = score_contigs()
    e = score_e1()
    out = dict(C=c, E=e, maps={w: json.load(open(os.path.join(OUT, f"map_{w}.json"))) for w in ("C", "E", "C_02", "E_02")
                               if os.path.isfile(os.path.join(OUT, f"map_{w}.json"))},
               seconds=round(time.time() - t0, 1), written=C.now_ct())
    json.dump(out, open(os.path.join(RES, "contig_sweep.json"), "w"), indent=1, default=str)
    print(json.dumps({s: {k: v for k, v in out[s].items() if k not in ("examples", "control_examples")}
                      for s in ("C", "E")}, indent=1, default=str))


if __name__ == "__main__":
    if sys.argv[1] == "map":
        cmd_map(sys.argv[2], *sys.argv[3:4])
    else:
        {"score": cmd_score}[sys.argv[1]]()
