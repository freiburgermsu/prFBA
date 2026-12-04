"""Tests of the cluster_sim tuning study (validation/cluster_sim/TUNING.md, README A7):
tune designs disjoint from the recomputed full plan and from each other (synthetic panel; the
real panel with CLUSTER_TUNE_REAL=1), target filling, the selection rule of tune.py on
synthetic results (eligibility, the 0.01 tie window and the order, no eligible rule, undefined
values, input refusals, the decision file), the scorer pointed at another clusters directory,
tune designs never recording a verdict or CALIBRATION.json, criterion version 3 (C4 reported,
not gating), the prereg binding of the tune decision and the README placeholder, and the CLI.
After the W6c-A review (2026-12-03): tune.py stamped at prepare and checked by `sim tune` and
tune-select, the same code across designs and equal to the current files, the decision's code
bound at the sign-off up to cluster.py's DEFAULT_RULE line, check_against and the tune decision
file, a SystemExit inside a tuning run recorded as failed, the truth-size check before the grid,
and the run's own seed in its summary.

Run: OMP_NUM_THREADS=4 ~/Documents/py_venv/bin/python -m pytest -q
     mag_pipeline/tests/test_cluster_tune.py
The scorer tests copy work/pilot2 (read-only regression fixture) and skip without it.
"""
from __future__ import annotations

import argparse
import collections
import copy
import json
import os
import random
import shutil
import types

import pytest

from mag_pipeline import cluster as CL
from mag_pipeline import common as C
from mag_pipeline.validation.cluster_sim import prereg as PR
from mag_pipeline.validation.cluster_sim import score as SC
from mag_pipeline.validation.cluster_sim import sim as SM
from mag_pipeline.validation.cluster_sim import tune as T
from mag_pipeline.validation.length_study import study as ST

PILOT2 = os.path.join(SM.HERE, "work", "pilot2")


# =============================================================== synthetic panel and designs
def synthetic_inputs(n_phyla=6, genera=12, per_genus=5, seed=7):
    """A load_inputs()-shaped namespace: genera of per_genus genomes, every pair of a genus at
    85-93% ANI (AF 40), member 0 -> member 1 of every third genus at 96% (one direction only,
    so ani95_rev matters), numeric gids with distinct taxon ids, 2-5 Mbp each."""
    rng = random.Random(seed)
    n500 = collections.defaultdict(list)
    lineages, sizes, panel = {}, {}, []
    taxon = 5000
    for p in range(n_phyla):
        for G in range(genera):
            mem = []
            for _ in range(per_genus):
                taxon += 1
                g = f"{taxon}.1"
                mem.append(g)
                panel.append(g)
                lineages[g] = dict(Phylum=f"P{p}", Family=f"F{p}_{G}", Genus=f"G{p}_{G}",
                                   Species=f"Sp {taxon}")
                sizes[g] = rng.randint(2_000_000, 5_000_000)
            for a in mem:
                for b in mem:
                    if a != b:
                        n500[a].append((b, round(85 + 8 * rng.random(), 2), 40.0, 40.0))
            if G % 3 == 0:
                a, b = mem[0], mem[1]
                n500[a] = [r for r in n500[a] if r[0] != b] + [(b, 96.0, 70.0, 70.0)]
    v4 = {g: dict(outcome="ok", f1=0.7, truth_size=1000) for g in panel}
    inp = types.SimpleNamespace(
        v4=v4, panel=sorted(panel), panel_set=set(panel), eligible=sorted(panel),
        lineages=lineages, unresolved=[], n500=dict(n500), rev95=SM.read_rev95(n500),
        sizes=sizes)
    inp.phylum_of = lambda g: (lineages.get(g) or {}).get("Phylum")
    return inp


SMALL_FULL = dict(n_sources=8, n_related=6, n_groups=2, n_pairs=1000, n_frags=100)
SMALL_TUNE = dict(n_sources=5, n_related=4, n_groups=1, n_pairs=1000, n_frags=100,
                  target_gbp=0.2)


def test_tune_designs_disjoint_from_recomputed_full_plan(monkeypatch):
    inp = synthetic_inputs()
    monkeypatch.setattr(SM, "FULL", dict(SMALL_FULL))
    monkeypatch.setattr(SM, "TUNE", dict(SMALL_TUNE))
    full = SM.select_design(inp, dict(SMALL_FULL), kind="full", seed_key=SM.SEED_KEY)
    e_full = set().union(*(full.sel.excl(s) for s in full.sources))
    prot = set(full.sel.protected)
    assert full.sources and prot and e_full > set(full.sources)   # exclusions beyond self
    designs = {}
    for i in SM.TUNE_DESIGNS:
        excl, rec = SM.tune_ineligible(inp, i)
        assert rec["full_plan"]["sources_sha256"] == SM._gid_digest(full.sources)
        assert (rec["full_sources"], rec["full_exclusion_union"], rec["full_protected"]) == (
            len(full.sources), len(e_full), len(prot))
        assert rec["earlier_tune_sources"] == {str(j): len(designs[j].sources)
                                               for j in range(1, i)}
        assert set(full.sources) | e_full | prot <= excl
        D = SM.select_design(inp, dict(SMALL_TUNE), kind="tune", seed_key=SM.tune_seed_key(i),
                             exclude=excl)
        designs[i] = D
        src = set(D.sources)
        assert src, f"tune{i} has no source"
        assert not src & set(full.sources)
        assert not src & e_full
        assert not src & prot
        for j in range(1, i):
            assert not src & set(designs[j].sources)
            assert set(designs[j].sources) <= excl
    # the same calls give the same designs (deterministic, nothing stored is read)
    again = SM.select_design(inp, dict(SMALL_TUNE), kind="tune", seed_key=SM.tune_seed_key(2),
                             exclude=SM.tune_ineligible(inp, 2)[0])
    assert again.sources == designs[2].sources


@pytest.mark.skipif(not os.environ.get("CLUSTER_TUNE_REAL"),
                    reason="real panel (about 1.5 min, 2.8 GB): set CLUSTER_TUNE_REAL=1")
def test_tune_designs_disjoint_real_panel():
    a = argparse.Namespace(v4_cells=SM.S.V4_CELLS, truth=ST.TRUTH, contigs=SM.F.PANEL_CONTIGS,
                           pgfams=SM.S.PGFAM_PANEL, hits_n500=ST.HITS_N500,
                           contig_counts=ST.CONTIG_COUNTS)
    inp = SM.load_inputs(a)
    full = SM.select_design(inp, dict(SM.FULL), kind="full", seed_key=SM.SEED_KEY)
    assert len(full.sources) == 120
    e_full = set().union(*(full.sel.excl(s) for s in full.sources))
    bad = set(full.sources) | e_full | set(full.sel.protected)
    seen = set()
    for i in SM.TUNE_DESIGNS:
        excl, rec = SM.tune_ineligible(inp, i)
        assert bad <= excl and seen <= excl
        D = SM.select_design(inp, dict(SM.TUNE), kind="tune", seed_key=SM.tune_seed_key(i),
                             exclude=excl)
        assert len(D.sources) == 40 and not set(D.sources) & (bad | seen)
        seen |= set(D.sources)


def test_stratified_fill_is_the_largest_fitting_sample():
    rng = random.Random(3)
    gids = [f"{1000 + k}.1" for k in range(60)]
    stratum = {g: f"P{k % 4}" for k, g in enumerate(gids)}
    sizes = {g: rng.randint(1_000_000, 9_000_000) for g in gids}
    key = "clustersim-v1|tune|9|targets"
    for budget in (0, 3e6, 47e6, 150e6, 1e12):
        sample, n, alloc, bp = SM.stratified_fill(gids, stratum.get, sizes, budget, key)
        assert bp == sum(sizes[g] for g in sample) and bp <= max(budget, 0)
        if n:
            assert sample == ST.stratified_sample(gids, stratum.get, n, key)[0]
        for m in range(n + 1, len(gids) + 1):     # no larger n fits (totals are not monotone)
            s2 = ST.stratified_sample(gids, stratum.get, m, key)[0]
            assert sum(sizes[g] for g in s2) > budget
    assert SM.stratified_fill(gids, stratum.get, sizes, 1e12, key)[1] == len(gids)


def test_tune_targets_keep_every_relative_and_fill_to_budget(monkeypatch):
    inp = synthetic_inputs()
    monkeypatch.setattr(SM, "FULL", dict(SMALL_FULL))
    excl, _ = SM.tune_ineligible(inp, 1)
    D = SM.select_design(inp, dict(SMALL_TUNE), kind="tune", seed_key=SM.tune_seed_key(1),
                         exclude=excl)
    E = set().union(*(D.sel.excl(s) for s in D.sources))
    P = dict(SMALL_TUNE)
    targets, rec = SM.tune_targets(inp, D.sources, D.groups, E, P, SM.tune_seed_key(1),
                                   pilot=False)
    rels = {r[0] for s in D.sources for r in SM.neighbours(inp.n500, s, inp.sizes)
            if r[0] not in E}
    assert rels <= set(targets) and not set(targets) & E
    bp = sum(inp.sizes[g] for g in targets)
    assert bp == rec["target_bp"] and rec["n_relatives"] == len(rels)
    assert bp <= P["target_gbp"] * 1e9 or rec["relatives_over_budget"]
    # the relatives alone over the budget: all kept, no sample
    P0 = dict(P, target_gbp=1e-6)
    t0, r0 = SM.tune_targets(inp, D.sources, D.groups, E, P0, SM.tune_seed_key(1), pilot=False)
    assert set(t0) == rels and r0["relatives_over_budget"] and r0["n_sample"] == 0


def test_groups_nearest_ties_and_af15():
    n500 = {"1.1": [("9.1", 90.0, 2.0, 2.0), ("8.1", 88.0, 40.0, 40.0), ("7.1", 90.0, 1.0, 1.0)],
            "2.1": [("8.1", 91.0, 30.0, 30.0), ("6.1", 97.0, 80.0, 80.0)],
            "3.1": [("9.1", 90.0, 2.0, 2.0), ("5.1", 89.0, 20.0, 20.0)]}
    tset = {"9.1", "8.1", "7.1", "5.1"}                 # 6.1 is not a target
    groups = [dict(id="g1", taxon="X", valid=True, members=["1.1", "2.1", "3.1"])]
    rows = {r["member"]: r for r in SM.groups_nearest(groups, n500, tset, {})}
    assert rows["1.1"]["nearest"] == "9.1"             # ANI tie: higher AF_query wins
    assert rows["1.1"]["nearest_af15"] == "8.1"
    assert rows["2.1"]["nearest"] == "8.1"             # 6.1 not a target
    assert rows["3.1"]["nearest"] == "9.1" and rows["3.1"]["nearest_af15"] == "5.1"
    assert rows["1.1"]["n_members_same_nearest"] == 2      # 1.1 and 3.1 share 9.1
    assert rows["1.1"]["n_members_same_nearest_af15"] == 2  # 1.1 and 2.1 share 8.1
    s = SM.groups_nearest_summary(list(rows.values()))[0]
    assert s["max_sharing_nearest"] == 2 and s["distinct_nearest"] == ["8.1", "9.1"]


# ======================================================================== prepare guards, CLI
def _prep_args(**kw):
    a = argparse.Namespace(tune=None, pilot=False, seed_key=SM.SEED_KEY, n_sources=None,
                           n_related=None, n_groups=None, n_pairs=None, n_frags=None)
    for k, v in kw.items():
        setattr(a, k, v)
    return a


def test_tune_prepare_fixes_seed_key_and_sizes():
    assert SM.tune_seed_key(2) == "clustersim-v1|tune|2"
    assert SM.tune_seed_key(2, pilot=True) == "clustersim-v1|tune|2|pilot"
    assert SM.kind_of(_prep_args(tune=1)) == "tune"
    assert SM.kind_of(_prep_args(tune=1, pilot=True)) == "tune"
    assert SM.kind_of(_prep_args(pilot=True)) == "pilot" and SM.kind_of(_prep_args()) == "full"
    assert SM.sizes_for(_prep_args(tune=3)) == SM.TUNE
    assert SM.sizes_for(_prep_args(tune=3, pilot=True)) == SM.TUNE_PILOT
    assert SM.TUNE == dict(n_sources=20, n_related=12, n_groups=3, n_pairs=300_000,
                           n_frags=3_000, target_gbp=6.0)
    assert SM.TUNE_PILOT["target_gbp"] <= 0.4 and SM.TUNE_PILOT["n_pairs"] <= 50_000
    with pytest.raises(SystemExit):
        SM.sizes_for(_prep_args(tune=1, n_sources=5))
    with pytest.raises(SystemExit):
        SM.seed_key_of(_prep_args(tune=1, seed_key="other"))
    assert SM.seed_key_of(_prep_args(tune=3)) == "clustersim-v1|tune|3"
    assert SM.preregistration_check(_prep_args(tune=1), SM.TUNE, {}) is None


def test_cluster_rule_and_cli(monkeypatch):
    ns = argparse.Namespace
    assert SM.cluster_rule(ns(rule=None, stop_after="ani")) == SM.ANI_STAGE_RULE
    assert CL.rule_spec(SM.ANI_STAGE_RULE)["ani"]
    assert SM.cluster_rule(ns(rule=None, stop_after=None)) == CL.DEFAULT_RULE
    assert SM.cluster_rule(ns(rule="cohit", stop_after="tophits")) == "cohit"
    with pytest.raises(SystemExit):
        SM.cluster_rule(ns(rule="genome", stop_after="ani"))
    seen = {}
    monkeypatch.setattr(SM, "cmd_cluster", lambda a: seen.setdefault("cluster", a))
    monkeypatch.setattr(SM, "cmd_tune", lambda a: seen.setdefault("tune", a))
    monkeypatch.setattr(SM, "cmd_tune_select", lambda a: seen.setdefault("select", a))
    SM.main(["cluster", "--work", "W", "--rule", "nbhd-post-85", "--stop-after", "ani"])
    assert seen["cluster"].rule == "nbhd-post-85"
    with pytest.raises(SystemExit):
        SM.main(["cluster", "--work", "W", "--rule", "no-such-rule"])
    SM.main(["tune", "--work", "W", "--seeds", "1729,1730", "--rules", "genome,refset"])
    assert (seen["tune"].seeds, seen["tune"].rules, seen["tune"].threads) == (
        "1729,1730", "genome,refset", 4)
    SM.main(["tune-select", "--works", "A", "B", "C", "--out", "D.json"])
    assert seen["select"].works == ["A", "B", "C"]
    with pytest.raises(SystemExit):
        SM.main(["prepare", "--work", "W", "--tune", "4"])


# ===================================================================== the selection rule
GOOD = dict(C2=0.95, C3=0.40, diff=0.0)
#: the current code as `sim tune` records it (tune.code_now() plus tune.py)
CODE = dict(T.code_now(), tune_py=T.tune_py_sha256())


def make_results(spec, *, designs=T.DESIGNS, seeds=T.SEEDS, pilot=False, n_src=4):
    """results.json dicts for designs from spec {rule: {C2, C3, diff}} (a value may be a
    callable (design, seed) -> value; diff None: the source does not answer). Rules missing
    from spec get GOOD. Each is stamped as `sim tune` stamps it under the current files
    (TUNING.md and tune.py at prepare and at `sim tune`, the code)."""
    out = []
    for d in designs:
        runs = []
        for rule, seed in T.grid(T.RULE_ORDER, seeds):
            sp = dict(GOOD, **spec.get(rule, {}))
            val = {k: (v(d, seed) if callable(v) else v) for k, v in sp.items()}
            cells = []
            for k in range(n_src):
                diff = val["diff"]
                cells.append(dict(gid=f"{d}00{k}.1", related=True, v4_outcome="ok", v4_f1=0.5,
                                  answered=diff is not None,
                                  f1=None if diff is None else 0.5 + diff))
            cells.append(dict(gid=f"{d}999.1", related=False, v4_outcome="ok", v4_f1=0.5,
                              answered=True, f1=0.1))           # not related: never a cell
            runs.append(dict(rule=rule, seed=seed, status="ok",
                             metrics=dict(C2=val["C2"], C3=val["C3"]), cells=cells))
        out.append(dict(kind=T.RESULTS_KIND, work=f"/w{d}",
                        design=dict(kind="tune", index=d, pilot=pilot,
                                    tuning_md_sha256=T.tuning_sha256(),
                                    tune_py_sha256=T.tune_py_sha256()),
                        tuning_md_sha256=T.tuning_sha256(), tune_py_sha256=T.tune_py_sha256(),
                        config_sha256=f"cfg{d}", code=dict(CODE), runs=runs))
    return out


def test_rule_chooses_highest_mean_c3_among_eligible():
    res = make_results({"nbhd-pre-85": dict(C3=0.70), "cohit": dict(C3=0.65)})
    T.check_inputs(res)
    dec = T.apply_rule(res)
    assert dec["chosen"] == "nbhd-pre-85" and dec["tied"] == ["nbhd-pre-85"]
    assert abs(dec["best_score"] - 0.70) < 1e-12
    assert set(dec["eligible"]) == set(T.RULE_ORDER)
    assert dec["rules"]["refset"]["seeds"] == [1729]
    assert dec["rules"]["genome"]["n_cells"] == 12          # 4 related sources x 3 designs


def test_tie_window_is_inclusive_and_order_breaks_ties():
    # exactly 0.01 below the best: tied, and nbhd-pre-90 precedes nbhd-pre-85
    dec = T.apply_rule(make_results({"nbhd-pre-85": dict(C3=0.60),
                                     "nbhd-pre-90": dict(C3=0.59), "genome": dict(C3=0.50)}))
    assert dec["chosen"] == "nbhd-pre-90" and dec["tied"] == ["nbhd-pre-90", "nbhd-pre-85"]
    # just outside the window
    dec = T.apply_rule(make_results({"nbhd-pre-85": dict(C3=0.60),
                                     "nbhd-pre-90": dict(C3=0.5899), "genome": dict(C3=0.50)}))
    assert dec["chosen"] == "nbhd-pre-85"
    # genome within the window wins (first in RULE_ORDER)
    dec = T.apply_rule(make_results({"refset": dict(C3=0.80), "genome": dict(C3=0.795)}))
    assert dec["chosen"] == "genome" and "refset" in dec["tied"]


def test_c2_gate_per_design_with_boundary():
    low = make_results({"cohit": dict(C3=0.9, C2=lambda d, s: 0.79 if d == 2 else 0.95)})
    dec = T.apply_rule(low)
    assert not dec["rules"]["cohit"]["eligible"] and dec["chosen"] != "cohit"
    assert any("tune2" in w for w in dec["rules"]["cohit"]["reasons"])
    # the mean over seeds decides: one seed below 0.80, the mean above
    mixed = make_results({"cohit": dict(C3=0.9, C2=lambda d, s: 0.78 if s == 1729 else 0.85)})
    assert T.apply_rule(mixed)["chosen"] == "cohit"
    edge = make_results({"cohit": dict(C3=0.9, C2=0.80)})
    assert T.apply_rule(edge)["chosen"] == "cohit"


def test_c1_gate_against_genome_with_boundary():
    worse = make_results({"genome": dict(diff=0.05), "refset": dict(C3=0.9, diff=0.0299)})
    dec = T.apply_rule(worse)
    assert not dec["rules"]["refset"]["eligible"] and dec["chosen"] != "refset"
    edge = make_results({"genome": dict(diff=0.05), "refset": dict(C3=0.9, diff=0.03)})
    assert T.apply_rule(edge)["chosen"] == "refset"
    better = make_results({"genome": dict(diff=0.05), "refset": dict(C3=0.9, diff=0.20)})
    assert T.apply_rule(better)["chosen"] == "refset"


def test_pooled_c1_cells_average_over_answering_seeds():
    # tune1: answers at 1729 (+0.1) and 1730 (+0.3) only -> cell +0.2 for each of 4 sources;
    # tune2, tune3: every seed -0.1 -> 8 cells; pooled = (4 x 0.2 + 8 x -0.1) / 12 = 0
    def diff(d, s):
        if d == 1:
            return {1729: 0.1, 1730: 0.3}.get(s)
        return -0.1
    n = T.rule_numbers(make_results({"cohit": dict(diff=diff)}), "cohit")
    assert n["n_cells"] == 12 and n["n_related_v4_ok"] == 12 and n["answer_rate"] == 1.0
    c1 = [c for c in n["cells"] if c["design"] == 1]
    assert all(c["n_seeds_answered"] == 2 and abs(c["cell"] - 0.2) < 1e-12 for c in c1)
    assert abs(n["pooled_C1"]) < 1e-12
    none = T.rule_numbers(make_results({"cohit": dict(diff=None)}), "cohit")
    assert none["pooled_C1"] is None and none["n_cells"] == 0 and none["answer_rate"] == 0.0


def test_no_eligible_rule_keeps_genome():
    dec = T.apply_rule(make_results({r: dict(C2=0.5) for r in T.RULE_ORDER}))
    assert dec["chosen"] == "genome" and dec["eligible"] == [] and dec["best_score"] is None
    assert dec["how"].startswith("no eligible rule")
    # genome's pooled C1 undefined: no reference, nothing is eligible, genome stays
    dec = T.apply_rule(make_results({"genome": dict(diff=None), "cohit": dict(C3=0.9)}))
    assert dec["chosen"] == "genome" and dec["eligible"] == []
    assert any("undefined" in w for w in dec["rules"]["cohit"]["reasons"])


def test_undefined_c3_is_not_considered():
    dec = T.apply_rule(make_results({"cohit": dict(C3=lambda d, s: None if s == 1731 else 0.99)}))
    n = dec["rules"]["cohit"]
    assert n["eligible"] and n["score"] is None and not n["considered"]
    assert dec["chosen"] != "cohit"


def test_check_inputs_refusals():
    res = make_results({})
    T.check_inputs(res)
    with pytest.raises(SystemExit):
        T.check_inputs(res[:2])                                     # a design missing
    with pytest.raises(SystemExit):
        T.check_inputs([res[0], res[0], res[1]])                    # a design twice
    with pytest.raises(SystemExit):
        T.check_inputs(make_results({}, pilot=True))                # pilot results
    bad = copy.deepcopy(res)
    bad[1]["runs"] = bad[1]["runs"][1:]
    with pytest.raises(SystemExit, match="missing"):
        T.check_inputs(bad)
    bad = copy.deepcopy(res)
    bad[2]["runs"][3]["status"] = "failed"
    with pytest.raises(SystemExit, match="never dropped"):
        T.check_inputs(bad)
    bad = copy.deepcopy(res)
    bad[0]["tuning_md_sha256"] = "0" * 64
    with pytest.raises(SystemExit, match="TUNING.md"):
        T.check_inputs(bad)
    bad = copy.deepcopy(res)
    bad[0]["design"]["tuning_md_sha256"] = "0" * 64
    with pytest.raises(SystemExit, match="prepared under another TUNING.md"):
        T.check_inputs(bad)
    bad = copy.deepcopy(res)
    bad[0]["tune_py_sha256"] = "0" * 64
    with pytest.raises(SystemExit, match="tune.py"):
        T.check_inputs(bad)
    bad = copy.deepcopy(res)
    bad[0]["kind"] = "something else"
    with pytest.raises(SystemExit):
        T.check_inputs(bad)


def test_check_inputs_code_and_tune_py_stamp():
    """Review W6c-A (2026-12-03): every design prepared under the current tune.py, and every
    results.json tuned with the same code, equal to the current files (cluster.py compared up
    to its DEFAULT_RULE line)."""
    res = make_results({})
    T.check_inputs(res)
    bad = copy.deepcopy(res)
    bad[1]["design"]["tune_py_sha256"] = "0" * 64           # prepared under another tune.py
    with pytest.raises(SystemExit, match="tune2: the design was prepared under another tune.py"):
        T.check_inputs(bad)
    bad = copy.deepcopy(res)
    del bad[0]["design"]["tune_py_sha256"]                  # prepared before tune.py was stamped
    with pytest.raises(SystemExit, match="void"):
        T.check_inputs(bad)
    for key in T.CODE_KEYS:                                  # one design tuned with other code
        bad = copy.deepcopy(res)
        bad[2]["code"][key] = "x" * 64
        with pytest.raises(SystemExit, match=f"tune3: tuned with other code than tune1 \\({key}"):
            T.check_inputs(bad)
    bad = copy.deepcopy(res)                                 # all three alike, not the current
    for r in bad:
        r["code"]["score_py"] = "y" * 64
    with pytest.raises(SystemExit, match="other code than the current files \\(score_py"):
        T.check_inputs(bad)
    bad = copy.deepcopy(res)
    del bad[0]["code"]                                       # results.json without `code`
    with pytest.raises(SystemExit, match="does not record the code"):
        T.check_inputs(bad)
    bad = copy.deepcopy(res)
    del bad[1]["code"]["scorer_py"]
    with pytest.raises(SystemExit, match="tune2: .*scorer_py"):
        T.check_inputs(bad)
    ok = copy.deepcopy(res)                 # cluster.py as is: recorded, not compared
    ok[1]["code"]["cluster_py"] = "z" * 64
    T.check_inputs(ok)
    pil = make_results({}, designs=(1,), seeds=(1729,), pilot=True)   # pilots: the same stamps
    T.check_inputs(pil, pilot=True, seeds=(1729,), designs=(1,))
    pil[0]["design"]["tune_py_sha256"] = None
    with pytest.raises(SystemExit, match="void"):
        T.check_inputs(pil, pilot=True, seeds=(1729,), designs=(1,))


def test_rule_free_hash_ignores_only_the_default_rule_line(tmp_path):
    path = CL.__file__.replace(".pyc", ".py")
    src = open(path, encoding="utf-8").read()
    line = T.DEFAULT_RULE_LINE.search(src).group(0)
    assert len(T.DEFAULT_RULE_LINE.findall(src)) == 1 and f'"{CL.DEFAULT_RULE}"' in line
    p = tmp_path / "cluster.py"
    p.write_text(src, encoding="utf-8")
    h0 = T.rule_free_sha256(str(p))
    assert h0 == T.code_now()["cluster_py_rule_free"] == CODE["cluster_py_rule_free"]
    p.write_text(src.replace(line, 'DEFAULT_RULE = "nbhd-pre-85"  # chosen'), encoding="utf-8")
    assert T.rule_free_sha256(str(p)) == h0 and C.sha256_file(str(p)) != C.sha256_file(path)
    p.write_text(src.replace("COHIT_JACCARD = 0.10", "COHIT_JACCARD = 0.11"), encoding="utf-8")
    assert T.rule_free_sha256(str(p)) != h0
    p.write_text(src + "\nDEFAULT_RULE = \"cohit\"\n", encoding="utf-8")
    with pytest.raises(ValueError, match="exactly one"):
        T.rule_free_sha256(str(p))


def test_select_writes_the_decision_with_hashes(tmp_path):
    res = make_results({"nbhd-pre-80": dict(C3=0.75)})
    works = []
    for r in res:
        w = tmp_path / f"tune{r['design']['index']}"
        (w / "tune").mkdir(parents=True)
        C.write_json(str(w / "tune" / "results.json"), r)
        works.append(str(w))
    out = str(tmp_path / "TUNE_DECISION.json")
    dec = T.select(works, out)
    on_disk = C.read_json(out)
    assert on_disk["chosen"] == dec["chosen"] == "nbhd-pre-80"
    assert on_disk["kind"] == T.DECISION_KIND and on_disk["bindable"] and not on_disk["pilot"]
    assert on_disk["tuning_md"]["sha256"] == C.sha256_file(SM.TUNING_MD)
    assert on_disk["tune_py"]["sha256"] == C.sha256_file(T.__file__.replace(".pyc", ".py"))
    for e, w in zip(on_disk["results"], works):
        p = os.path.join(w, "tune", "results.json")
        assert e["path"] == p and e["sha256"] == C.sha256_file(p) and e["work"] == w
        assert e["code"] == CODE and e["design_tune_py_sha256"] == T.tune_py_sha256()
    assert on_disk["code"] == {k: CODE[k] for k in T.CODE_KEYS}
    assert on_disk["readme_sections_sha256"] == PR.readme_sections()
    ent = PR.tuning_entry(out)
    assert ent["chosen"] == "nbhd-pre-80" and ent["sha256"] == C.sha256_file(out)
    assert ent["code"] == on_disk["code"]


def test_pilot_decision_stays_in_its_work_dir(tmp_path):
    res = make_results({}, designs=(1,), seeds=(1729, 1730), pilot=True)
    w = tmp_path / "tune_pilot"
    (w / "tune").mkdir(parents=True)
    C.write_json(str(w / "tune" / "results.json"), res[0])
    with pytest.raises(SystemExit, match="inside"):
        T.select([str(w)], str(tmp_path / "TUNE_DECISION.json"), pilot=None)
    dec = T.select([str(w)], str(w / "tune" / "decision_pilot.json"), pilot=None)
    assert dec["pilot"] and not dec["bindable"] and dec["grid"]["seeds"] == [1729, 1730]
    assert any("PILOT" in n for n in dec["notes"])
    probs = PR.tuning_problems(PR.tuning_entry(str(w / "tune" / "decision_pilot.json")),
                               default_rule=dec["chosen"], readme_rule=dec["chosen"],
                               tuning_md_sha256=T.tuning_sha256(),
                               tune_py_sha256=T.tune_py_sha256())
    assert probs == ["a pilot decision is never bindable"]
    with pytest.raises(SystemExit):        # pilot results never enter a binding decision
        T.select([str(w)], str(w / "x.json"), pilot=False)


# ============================================================ prereg: A7 binding, sections
def test_prereg_binds_the_tune_decision_and_the_readme_line(tmp_path):
    readme = str(tmp_path / "README.md")
    text = open(PR.README).read()
    m = PR.CHOSEN_RULE_RE.search(text)              # the line exists, once, in section 2
    assert m and len(PR.CHOSEN_RULE_RE.findall(text)) == 1
    assert text.index("## 2. ") < m.start() < text.index("## 3. ")
    if m.group(1) == PR.RULE_PLACEHOLDER:           # before the decision (2026-12-03)
        assert PR.readme_chosen_rule(PR.README) == PR.RULE_PLACEHOLDER
    text = text[:m.start(1)] + PR.RULE_PLACEHOLDER + text[m.end(1):]
    open(readme, "w").write(text)
    assert PR.readme_chosen_rule(readme) == PR.RULE_PLACEHOLDER
    good = dict(kind=T.DECISION_KIND, chosen="cohit", bindable=True, pilot=False,
                tuning_md_sha256="a", tune_py_sha256="b")
    kw = dict(default_rule="cohit", tuning_md_sha256="a", tune_py_sha256="b")
    assert PR.tuning_problems(good, readme_rule="cohit", **kw) == []
    assert any("placeholder" in w for w in
               PR.tuning_problems(good, readme_rule=PR.RULE_PLACEHOLDER, **kw))
    assert any("names" in w for w in PR.tuning_problems(good, readme_rule="genome", **kw))
    assert any("DEFAULT_RULE" in w for w in
               PR.tuning_problems(good, readme_rule="cohit", **dict(kw, default_rule="genome")))
    assert any("TUNING.md" in w for w in
               PR.tuning_problems(good, readme_rule="cohit", **dict(kw, tuning_md_sha256="x")))
    assert any("tune.py" in w for w in
               PR.tuning_problems(good, readme_rule="cohit", **dict(kw, tune_py_sha256="x")))
    assert text.count(f"`{PR.RULE_PLACEHOLDER}`") == 1
    open(readme, "w").write(text.replace(f"`{PR.RULE_PLACEHOLDER}`", "`nbhd-pre-85`"))
    assert PR.readme_chosen_rule(readme) == "nbhd-pre-85"
    open(readme, "w").write(text.replace("Chosen rule (A7 (ii))", "Rule"))
    assert PR.readme_chosen_rule(readme) is None


def test_prereg_hashes_the_a7_text(tmp_path):
    readme = str(tmp_path / "README.md")
    shutil.copy(PR.README, readme)
    h0 = PR.readme_sections(readme)
    text = open(readme).read()
    a7 = text.index("**Amendment A7")
    assert text.index("## 2. ") < a7 < text.index("## 3. ")
    for old, new in (("C4 becomes a reported diagnostic", "C4 becomes a gate"),
                     ("Chosen rule (A7 (ii)): `", "Chosen rule (A7 (ii)): `x")):
        open(readme, "w").write(text.replace(old, new, 1))
        h1 = PR.readme_sections(readme)
        assert h1["2"] != h0["2"] and h1["1"] == h0["1"]
    files = PR.code_entry()["files"]
    assert any(k.endswith("cluster_sim/tune.py") for k in files)
    assert any(k.endswith("cluster_sim/TUNING.md") for k in files)
    rec = PR.build_record(design={}, inputs={}, readme=readme, tuning={"chosen": "genome"})
    assert rec["tuning"] == {"chosen": "genome"}
    assert "tuning" not in PR.build_record(design={}, inputs={}, readme=readme)


def _write_results(tmp_path, res):
    works = []
    for r in res:
        w = tmp_path / f"tune{r['design']['index']}"
        (w / "tune").mkdir(parents=True)
        C.write_json(str(w / "tune" / "results.json"), r)
        works.append(str(w))
    return works


def test_preregister_binds_the_tuned_code(tmp_path):
    """Review W6c-A: the decision records the code its designs were tuned with, and the
    sign-off refuses unless the current code is the same, cluster.py up to its DEFAULT_RULE
    line (TUNING.md section 6's switch is the one change allowed). A2's post-decision order,
    walked on synthetic results through tuning_problems (nothing is pre-registered)."""
    out = str(tmp_path / "TUNE_DECISION.json")
    dec = T.select(_write_results(tmp_path, make_results({"nbhd-pre-80": dict(C3=0.75)})), out)
    assert dec["chosen"] == "nbhd-pre-80" and dec["bindable"]
    ent = PR.tuning_entry(out)
    now = {k: CODE[k] for k in T.CODE_KEYS}
    kw = dict(tuning_md_sha256=T.tuning_sha256(), tune_py_sha256=T.tune_py_sha256())
    # right after the decision: DEFAULT_RULE not yet switched, the README line a placeholder
    why = PR.tuning_problems(ent, default_rule="genome", readme_rule=PR.RULE_PLACEHOLDER,
                             code=now, **kw)
    assert len(why) == 2 and "DEFAULT_RULE" in why[0] and "placeholder" in why[1]
    # the switch (a copy of cluster.py with only its DEFAULT_RULE line changed), the README line
    src = open(CL.__file__.replace(".pyc", ".py"), encoding="utf-8").read()
    line = T.DEFAULT_RULE_LINE.search(src).group(0)
    p = tmp_path / "cluster.py"
    p.write_text(src.replace(line, 'DEFAULT_RULE = "nbhd-pre-80"'), encoding="utf-8")
    switched = dict(now, cluster_py_rule_free=T.rule_free_sha256(str(p)))
    after = dict(default_rule="nbhd-pre-80", readme_rule="nbhd-pre-80", **kw)
    assert PR.tuning_problems(ent, code=switched, **after) == []
    # any other change of cluster.py, sim.py, score.py or the scorer since the tuning runs
    p.write_text(src.replace(line, 'DEFAULT_RULE = "nbhd-pre-80"')
                 .replace("COHIT_JACCARD = 0.10", "COHIT_JACCARD = 0.11"), encoding="utf-8")
    why = PR.tuning_problems(ent, code=dict(now, cluster_py_rule_free=T.rule_free_sha256(str(p))),
                             **after)
    assert len(why) == 1 and "cluster_py_rule_free" in why[0]
    for k in ("sim_py", "score_py", "scorer_py"):
        why = PR.tuning_problems(ent, code=dict(switched, **{k: "0" * 64}), **after)
        assert len(why) == 1 and k in why[0] and "DEFAULT_RULE line" in why[0]
    # a decision that records no code is refused once the code is checked
    old = {k: v for k, v in ent.items() if k != "code"}
    assert any("does not record the code" in w
               for w in PR.tuning_problems(old, code=switched, **after))
    assert PR.tuning_problems(old, **after) == []                # without code: as before


def test_check_against_reports_a_changed_or_missing_tune_decision(tmp_path):
    dec = tmp_path / "TUNE_DECISION.json"
    C.write_json(str(dec), {"kind": T.DECISION_KIND, "chosen": "genome"})
    rec = PR.build_record(design={"d": 1}, inputs={"i": 1}, tuning=PR.tuning_entry(str(dec)))
    kw = dict(design={"d": 1}, inputs={"i": 1})
    assert PR.check_against(rec, **kw) == []
    C.write_json(str(dec), {"kind": T.DECISION_KIND, "chosen": "cohit"})     # replaced
    bad = PR.check_against(rec, **kw)
    assert len(bad) == 1 and bad[0].startswith("tuning.sha256: record")
    os.remove(dec)                                                           # gone
    bad = PR.check_against(rec, **kw)
    assert len(bad) == 1 and "missing" in bad[0]
    rec.pop("tuning")                                                        # binds none
    assert PR.check_against(rec, **kw) == []


# ================================================================ sim: stamps, the tune grid
def test_tune_stamps_and_cmd_tune_refuses_a_changed_tune_py(tmp_path):
    """Review W6c-A: `prepare --tune` stamps tune.py beside TUNING.md; `sim tune` refuses a
    design prepared under another tune.py, or before tune.py was stamped (void), before any
    work."""
    st = SM.tune_stamps()
    assert st == dict(tuning_md=SM.TUNING_MD, tuning_md_sha256=T.tuning_sha256(),
                      tune_py=T.TUNE_PY, tune_py_sha256=T.tune_py_sha256())
    assert st["tune_py_sha256"] == C.sha256_file(T.__file__.replace(".pyc", ".py"))
    SM.check_tune_stamps(dict(st, index=1))
    a = argparse.Namespace(work=str(tmp_path), rules=None, seeds=None, threads=1, redo=False)
    for tun, what in ((dict(index=1, tuning_md_sha256=st["tuning_md_sha256"]), "tune.py"),
                      (dict(st, index=1, tune_py_sha256="0" * 64), "tune.py"),
                      (dict(st, index=1, tuning_md_sha256="0" * 64), "TUNING.md")):
        C.write_json(str(tmp_path / "config.json"),
                     dict(design_kind="tune", seed_key="clustersim-v1|tune|1", tune=tun))
        with pytest.raises(SystemExit, match=f"{what} changed since tune1 was prepared"):
            SM.cmd_tune(a)
    assert not os.path.exists(tmp_path / "tune")


def test_tune_one_records_a_refusal_as_a_failed_run(tmp_path, monkeypatch):
    """Review W6c-A: a SystemExit inside a run (score.py refuses with SystemExit) is recorded
    as a failed run and the grid goes on; KeyboardInterrupt still stops it."""
    def refuse(*a, **k):
        raise SystemExit("score.py refused")

    def interrupt(*a, **k):
        raise KeyboardInterrupt
    ins, cfg = dict(th={}, pool={}, edges=None), dict(sample="sim", tune=dict(index=1))
    d = str(tmp_path / "tune" / "genome" / "1729")
    monkeypatch.setattr(CL, "cluster_tophits", refuse)
    run = SM.tune_one(str(tmp_path), cfg, None, ins, "genome", 1729, d, "fp", 1)
    assert run["status"] == "failed" and run["error"] == "SystemExit: score.py refused"
    assert (run["rule"], run["seed"], run["fingerprint"]) == ("genome", 1729, "fp")
    monkeypatch.setattr(CL, "cluster_tophits", interrupt)
    with pytest.raises(KeyboardInterrupt):
        SM.tune_one(str(tmp_path), cfg, None, ins, "genome", 1729, d, "fp", 1)


def test_tune_truth_check_refuses_before_the_grid():
    ctx = dict(sources={"1.1": {}, "2.1": {}}, pgf={"1.1": {"a", "b"}, "2.1": {"c"}},
               v4={"1.1": dict(truth_size=2), "2.1": dict(truth_size=1)},
               allow_truth_mismatch=False)
    SM.tune_truth_check(ctx)
    ctx["v4"]["2.1"]["truth_size"] = 3
    with pytest.raises(SystemExit, match="1 source.*no run was made"):
        SM.tune_truth_check(ctx)
    SM.tune_truth_check(dict(ctx, allow_truth_mismatch=True))


def test_tune_run_settings_carry_the_run_seed():
    """Review W6c-A: a tuning run's summary.json labels its own seed (settings and the rule
    binding's constants); at production's seed they equal production's."""
    for rule in ("genome", "nbhd-pre-85", "refset"):
        s, b = SM.tune_rule_record(rule, 1731)
        assert s["seed"] == 1731 and b["constants"] == s
        assert {k: v for k, v in s.items() if k != "seed"} == \
            {k: v for k, v in CL.rule_constants(rule).items() if k != "seed"}
        assert b["cluster_py_sha256"] == CL.code_sha256()
    s, b = SM.tune_rule_record("cohit", CL.SEED)
    assert s == CL.rule_constants("cohit") and b == CL.rule_binding("cohit")


def test_preregister_refuses_without_a_bindable_decision(tmp_path):
    a = argparse.Namespace(tune_decision=str(tmp_path / "none.json"), record=str(tmp_path / "R"),
                           supersede=False, seed_key=SM.SEED_KEY, sigma=SM.SIGMA,
                           n_sources=None, n_related=None, n_groups=None, n_pairs=None,
                           n_frags=None)
    with pytest.raises(SystemExit, match="no tune decision"):
        SM.cmd_preregister(a)
    assert not os.path.exists(a.record)


# ======================================================================= criterion version 3
def test_criterion_version_3():
    c, v2 = SM.CRITERION, SM.CRITERION_V2
    assert c["version"] == 3 and v2["version"] == 2
    assert c["gating"] == ["C1", "C2", "C3"] and c["reported"] == ["C4"]
    assert c["C4"].startswith("reported, not gating")
    for k in ("majority", "min_pairs", "margin", "B", "seed", "purity_min", "ari_min",
              "sep_share", "sep_groups_frac", "sep_groups_min", "gate_kinds", "C1", "C2", "C3"):
        assert c[k] == v2[k], k
    assert c["original"] is SM.CRITERION_V1 and "7:54 PM CST" in c["amended_a7"]
    assert "C4" not in c["PASS"].split("(")[0]


# ===================================================== scorer: other directory, tune guards
NEEDED = ("config.json", "sources.tsv", "lineages.json", "truth", "run/clusters/clusters.tsv",
          "run/clusters/fragment_clusters.parquet", "run/clusters/summary.json")


@pytest.fixture(scope="module")
def pilot2_copy(tmp_path_factory):
    if not all(os.path.exists(os.path.join(PILOT2, f)) for f in NEEDED):
        pytest.skip("work/pilot2 missing")
    w = tmp_path_factory.mktemp("p2") / "w"
    for f in NEEDED:
        src, dst = os.path.join(PILOT2, f), w / f
        dst.parent.mkdir(parents=True, exist_ok=True)
        (shutil.copytree if os.path.isdir(src) else shutil.copy2)(src, dst)
    return str(w)


def _variant(base, tmp_path, name, edit):
    """A copy of the pilot2 copy with config.json edited by edit(cfg)."""
    w = str(tmp_path / name)
    shutil.copytree(base, w)
    cfg = C.read_json(os.path.join(w, "config.json"))
    edit(cfg)
    C.write_json(os.path.join(w, "config.json"), cfg)
    return w


def _guards(tmp_path):
    return dict(verdict_log=str(tmp_path / "VERDICTS.jsonl"),
                calibration_path=str(tmp_path / "CALIBRATION.json"),
                prereg=str(tmp_path / "PREREGISTRATION.json"))


def test_score_reads_another_clusters_directory(pilot2_copy, tmp_path):
    w = _variant(pilot2_copy, tmp_path, "full",
                 lambda c: c.update(pilot=False, design_kind="full"))
    g = _guards(tmp_path)
    alt = os.path.join(w, "alt")
    shutil.copytree(os.path.join(w, "run", "clusters"), alt)
    os.remove(os.path.join(alt, "summary.json"))
    summ = C.read_json(os.path.join(w, "run", "clusters", "summary.json"))
    ctx = SC.load_context(w)
    res = SC.score(w, clusters_dir=alt, out_dir=alt, summary=summ, context=ctx, label="alt",
                   **g)
    assert os.path.isfile(os.path.join(alt, "score.json"))
    assert not os.path.exists(os.path.join(w, "score.json"))
    assert res["clusters_dir"] == alt and res["label"] == "alt" and res["design_kind"] == "full"
    assert res["verdict"]["applies"] is False and "another clusters directory" in \
        res["verdict"]["note"]
    assert not os.path.exists(g["verdict_log"]) and not os.path.exists(g["calibration_path"])
    own = SC.score(w, context=ctx, **g)                # the run's own directory: recorded
    assert own["verdict"]["applies"] is True and os.path.exists(g["verdict_log"])
    for k in ("C2", "C3", "C1_n", "C1_mean_diff", "C4_n_evaluable", "k0", "k"):
        assert SC.tune_metrics(res)[k] == SC.tune_metrics(own)[k], k
    assert SC.tune_cells(res) == SC.tune_cells(own)
    assert not os.path.exists(g["calibration_path"])   # pilot2's numbers do not pass


def test_tune_design_never_records(pilot2_copy, tmp_path):
    w = _variant(pilot2_copy, tmp_path, "tune",
                 lambda c: c.update(pilot=False, design_kind="tune",
                                    seed_key="clustersim-v1|tune|1",
                                    tune=dict(index=1, pilot=False)))
    g = _guards(tmp_path)
    cfg = C.read_json(os.path.join(w, "config.json"))
    assert SC.design_kind(cfg) == "tune"
    res = SC.score(w, **g)                              # even in its own run/clusters
    assert res["verdict"]["applies"] is False and res["design_kind"] == "tune"
    assert not os.path.exists(g["verdict_log"]) and not os.path.exists(g["calibration_path"])
    with pytest.raises(RuntimeError, match="never records"):
        SC._record_verdict(w, cfg, {}, res, write_calibration=True, **g)
    assert not os.path.exists(g["verdict_log"]) and not os.path.exists(g["calibration_path"])
    # a tune seed key alone marks a tune design, whatever design_kind says
    assert SC.design_kind(dict(design_kind="full", seed_key="clustersim-v1|tune|2")) == "tune"
    assert SC.design_kind(dict(pilot=True)) == "pilot" and SC.design_kind({}) == "full"


def test_v3_verdict_gates_c1_c3_and_reports_c4(pilot2_copy, tmp_path):
    def edit(c):
        crit = json.loads(json.dumps(SM.CRITERION))
        crit.update(min_pairs=5, ari_min=0.30)          # pilot2: C1 n 7, ARI 0.321, C4 merged
        c["criterion"] = crit
    w = _variant(pilot2_copy, tmp_path, "v3", edit)
    res = SC.score(w, **_guards(tmp_path))
    v = res["verdicts"]
    assert v["v3"]["C1"] and v["v3"]["C2"] and v["v3"]["C3"] and not v["v3"]["C4"]
    assert v["v3"]["passed"] and not v["v2"]["passed"]
    assert res["verdict"]["criterion_version"] == 3 and res["verdict"]["passed"]
    assert res["verdict"]["gating"] == ["C1", "C2", "C3"]
    rep = open(os.path.join(w, "REPORT.md")).read()
    assert "not gating" in rep


def test_tune_metrics_and_cells_shape(pilot2_copy, tmp_path):
    w = _variant(pilot2_copy, tmp_path, "m", lambda c: None)
    res = SC.score(w, **_guards(tmp_path))
    m = SC.tune_metrics(res)
    assert m["C2"] == res["clustering"]["gate"]["purity_consensus_clusters"]
    assert m["C3"] == res["clustering"]["gate"]["ari"]
    cells = SC.tune_cells(res)
    rel = [c for c in cells if c["related"] and c["v4_outcome"] == "ok" and c["answered"]]
    assert len(rel) == m["C1_n"]
    assert all(abs(c["diff"] - (c["f1"] - c["v4_f1"])) < 1e-12 for c in rel)
    assert all(c["diff"] is None for c in cells if not c["answered"])


def _set_source(res, rule, k, diff):
    """Source k (0..n_src-1) of every run of `rule` in every design answers with cell `diff`
    (None: it does not answer)."""
    for r in res:
        for run in r["runs"]:
            if run["rule"] == rule:
                c = run["cells"][k]
                c["answered"] = diff is not None
                c["f1"] = None if diff is None else c["v4_f1"] + diff
    return res


def test_c1_gate_is_paired_over_the_sources_both_rules_answer():
    """Amendment 1 (TUNING.md section 8): C1 compares a rule with genome over the sources both
    answer. The section-4 gate as first written (each rule's mean over its own answering
    sources) is reported beside the choice and never decides."""
    # genome answers sources 0-2 (+0.10), not 3; cohit equals it there and also answers the hard
    # source 3 (-0.30): eligible under the paired gate, refused by the unpaired one
    res = make_results({"genome": dict(diff=0.10), "cohit": dict(diff=0.10, C3=0.9)})
    _set_source(res, "genome", 3, None)
    _set_source(res, "cohit", 3, -0.30)
    dec = T.apply_rule(res)
    n = dec["rules"]["cohit"]
    assert dec["c1_gate"] == "paired" and T.constants()["c1_gate"] == "paired"
    assert n["n_common_cells"] == 9 and abs(n["paired_C1"]) < 1e-12
    assert n["eligible"] and dec["chosen"] == "cohit"
    assert not n["unpaired_gate"]["eligible"] and dec["unpaired_gate"]["chosen"] != "cohit"
    assert dec["rules"]["genome"]["paired_C1"] == 0.0
    # cohit 0.03 worse on the shared sources, plus an easy source genome does not answer:
    # refused by the paired gate, although the unpaired gate would take it
    res = make_results({"genome": dict(diff=0.10), "cohit": dict(diff=0.07, C3=0.9)})
    _set_source(res, "genome", 3, None)
    _set_source(res, "cohit", 3, 0.50)
    dec = T.apply_rule(res)
    n = dec["rules"]["cohit"]
    assert abs(n["paired_C1"] + 0.03) < 1e-9 and not n["eligible"]
    assert any("paired C1" in w and "9 sources" in w for w in n["reasons"])
    assert dec["chosen"] != "cohit"
    assert n["unpaired_gate"]["eligible"] and dec["unpaired_gate"]["chosen"] == "cohit"
    # no source answered under both: undefined, refused
    res = make_results({"genome": dict(diff=None), "cohit": dict(diff=None, C3=0.9)})
    _set_source(res, "genome", 0, 0.10)
    for k in (1, 2, 3):
        _set_source(res, "cohit", k, 0.10)
    dec = T.apply_rule(res)
    n = dec["rules"]["cohit"]
    assert n["n_common_cells"] == 0 and n["paired_C1"] is None and not n["eligible"]
    assert any("answers under both" in w for w in n["reasons"])
