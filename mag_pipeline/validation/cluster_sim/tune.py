"""The selection rule of the cluster_sim tuning study (TUNING.md section 4; written 2026-12-03
7:33 PM CST, before any tuning design was prepared; amended once after its freeze, Amendment 1
below). The constants below are frozen; Amendment 1 added C1_GATE to them. This module only
reads the designs' W/tune/results.json (written by `sim tune`) and chooses; it never runs a
clustering. `sim tune-select --works W1 W2 W3 --out FILE` calls select().

    from mag_pipeline.validation.cluster_sim import tune as T
    dec = T.apply_rule(results)          # results: the three designs' results.json dicts
    T.select([W1, W2, W3], out)          # checks, applies, writes the decision JSON

Per run, results.json holds metrics.C2 (fragment-weighted purity of the clusters with a
consensus genome, read pairs), metrics.C3 (ARI over clustered read pairs) and one cell per
source (related, v4_outcome, v4_f1, answered, f1). See TUNING.md for the definitions.

Input refusals added after the W6c-A review (2026-12-03, about 10:15 PM CST, before any real
tune design was prepared):
  * the design was prepared under the current tune.py (`prepare --tune` stamps it into
    config.json, as it stamps TUNING.md; a tune.py change after that voids the design);
  * every results.json records the code it was tuned with (CODE_KEYS: cluster.py up to its
    DEFAULT_RULE line, sim.py, score.py and the length study's scorer.py), the same for every
    design and equal to the current files.
The decision records that code; `sim preregister` refuses unless it signs off the same code
(prereg.tuning_problems), so the DEFAULT_RULE switch of TUNING.md section 6 is the only change
allowed between the tuning runs and the sign-off. When these refusals were added, TUNING.md and
the selection rule (apply_rule, rule_numbers) were unchanged, so TUNING.md section 4's "Inputs"
list names fewer refusals than check_inputs makes; TUNING.md section 8 records them. Amendment 1
(10:44-10:47 PM CST) then changed TUNING.md and apply_rule and added C1_GATE.

Amendment 1 (TUNING.md section 8; decided about 8:30 PM CST on 2026-12-03 and applied 10:44-10:47
PM CST, after the harness pilot and before any tune design was prepared): the C1 gate is paired.
A rule's C1 is compared with genome's over the cells (design, source) both have: paired C1 =
mean of cell_rule - cell_genome >= -C1_DROP (C1_GATE = "paired"). apply_rule also reports,
never deciding, what the section-4 gate as first written (pooled C1 >= genome's pooled C1 -
C1_DROP, each over its own cells) would choose (`unpaired_gate`). In unpaired_gate, genome's
reference is the mean of its cells, which equals its pooled C1 because check_inputs refuses a
design given twice. select() logs only the paired choice and flags no difference between the
two choices.

When rules are eligible but none has a defined score (mean C3), genome stays and `how` reads
"no eligible rule". This cannot happen with score.py's outputs: a run's C3 is undefined only
when it has no clustered read pair, and then its C2 is undefined too, so the rule is not
eligible.

Docstring revised 2026-12-04 at 12:52 AM CST (the review edits of Amendment 1,
TUNING.md section 8); no code changed.
"""
from __future__ import annotations

import hashlib
import os
import re

from mag_pipeline import cluster as CL
from mag_pipeline import common as C
from mag_pipeline.validation.cluster_sim import prereg as PR
from mag_pipeline.validation.length_study import scorer as S

HERE = os.path.dirname(os.path.abspath(__file__))
TUNING_MD = os.path.join(HERE, "TUNING.md")
TUNE_PY = os.path.join(HERE, "tune.py")
#: the code a tune design's runs depend on (results.json `code`, the decision's `code`): every
#: key must be equal across the designs, equal to the current files at tune-select, and equal
#: at the sign-off (cluster.py compared up to its DEFAULT_RULE line)
CODE_KEYS = ("cluster_py_rule_free", "sim_py", "score_py", "scorer_py")
#: the one line of cluster.py that TUNING.md section 6 changes after the decision
DEFAULT_RULE_LINE = re.compile(r"^DEFAULT_RULE = .*$", re.M)

# ---------------------------------------------------------------- frozen (TUNING.md section 4)
RULE_ORDER = ("genome", "nbhd-pre-90", "nbhd-pre-85", "nbhd-pre-80", "nbhd-post-85", "cohit",
              "refset")
SEEDS = (1729, 1730, 1731, 1732, 1733)
REFSET_SEEDS = (1729,)
DESIGNS = (1, 2, 3)
C2_MIN = 0.80
C1_DROP = 0.02
TIE = 0.01
EPS = 1e-9
REFERENCE = "genome"
DETERMINISTIC = ("refset",)
C1_GATE = "paired"   # Amendment 1 (TUNING.md section 8): C1 paired with genome's cells
RESULTS_KIND = "cluster_sim tune results"
DECISION_KIND = "cluster_sim tune decision"


def constants():
    return dict(rule_order=list(RULE_ORDER), seeds=list(SEEDS), refset_seeds=list(REFSET_SEEDS),
                designs=list(DESIGNS), c2_min=C2_MIN, c1_drop=C1_DROP, tie=TIE, eps=EPS,
                reference=REFERENCE, c1_gate=C1_GATE)


def seeds_of(rule, seeds=SEEDS, refset_seeds=REFSET_SEEDS):
    """The seeds a rule runs at: refset once (seed 1729, ignored), the k-means rules at every
    seed."""
    return tuple(refset_seeds) if rule in DETERMINISTIC else tuple(seeds)


def grid(rules=RULE_ORDER, seeds=SEEDS, refset_seeds=REFSET_SEEDS):
    """[(rule, seed)] of a design's runs, in RULE_ORDER then seed order."""
    return [(r, s) for r in rules for s in seeds_of(r, seeds, refset_seeds)]


def tuning_sha256():
    return C.sha256_file(TUNING_MD)


def tune_py_sha256():
    return C.sha256_file(os.path.abspath(__file__).replace(".pyc", ".py"))


def rule_free_sha256(path):
    """sha256 of a cluster.py whose one `DEFAULT_RULE = ...` line is replaced by a fixed
    token: the same before and after the switch of TUNING.md section 6, different for any
    other change. ValueError unless the line occurs exactly once."""
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    n = len(DEFAULT_RULE_LINE.findall(text))
    if n != 1:
        raise ValueError(f"{path}: {n} lines 'DEFAULT_RULE = ...' (exactly one expected)")
    norm = DEFAULT_RULE_LINE.sub("DEFAULT_RULE = <switched after the tune decision>", text)
    return hashlib.sha256(norm.encode()).hexdigest()


def code_now():
    """sha256 of the current code a tune design's runs depend on: cluster.py (as is and up to
    its DEFAULT_RULE line), sim.py, score.py and the length study's scorer.py (CODE_KEYS are
    the compared ones). `sim tune` records it at its start in results.json `code`."""
    cl = os.path.abspath(CL.__file__).replace(".pyc", ".py")
    return dict(cluster_py=C.sha256_file(cl), cluster_py_rule_free=rule_free_sha256(cl),
                sim_py=C.sha256_file(os.path.join(HERE, "sim.py")),
                score_py=C.sha256_file(os.path.join(HERE, "score.py")),
                scorer_py=C.sha256_file(os.path.abspath(S.__file__).replace(".pyc", ".py")))


def code_differences(code, other, keys=CODE_KEYS):
    """The keys of CODE_KEYS whose hash differs between two code dicts (a missing key or a
    missing dict differs)."""
    code, other = code or {}, other or {}
    return [k for k in keys if not code.get(k) or code.get(k) != other.get(k)]


def _mean(xs):
    return sum(xs) / len(xs) if xs else None


def _run_index(res):
    """{(rule, seed): run} of one results.json."""
    return {(r["rule"], int(r["seed"])): r for r in res["runs"]}


def check_inputs(results, *, pilot=False, seeds=SEEDS, refset_seeds=REFSET_SEEDS,
                 designs=DESIGNS):
    """Refusals of TUNING.md section 4 (inputs): exactly the designs 1, 2, 3 (each once; for a
    pilot decision: pilot results only, any designs), every run of the grid present with status
    ok, and every results.json stamped with the current TUNING.md and tune.py sha256. Since the
    W6c-A review (module docstring) also: every design prepared under the current tune.py (a
    tune.py change after `prepare --tune` voids the design: `sim tune` refuses it too), and
    every results.json recording the same code (CODE_KEYS), equal to the current files (a code
    change after `sim tune` needs `sim tune` again on every design; its runs are recomputed).
    Raises SystemExit on the first refusal."""
    if not results:
        raise SystemExit("no results.json given")
    idx = [int(r["design"]["index"]) for r in results]
    kinds = {r.get("kind") for r in results}
    if kinds != {RESULTS_KIND}:
        raise SystemExit(f"not tune results: kind {sorted(map(str, kinds))}")
    pil = [bool(r["design"].get("pilot")) for r in results]
    if pilot:
        if not all(pil):
            raise SystemExit("a pilot decision takes pilot results only")
    else:
        if any(pil):
            raise SystemExit("pilot results can never enter a decision (TUNING.md section 5)")
        if sorted(idx) != sorted(designs) or len(set(idx)) != len(idx):
            raise SystemExit(f"the decision needs the designs {list(designs)} once each, got "
                             f"{sorted(idx)}")
    if len(set(idx)) != len(idx):
        raise SystemExit(f"a design is given twice: {sorted(idx)}")
    want_md, want_py = tuning_sha256(), tune_py_sha256()
    now = code_now()
    first = results[0].get("code")
    for r in results:
        name = f"tune{r['design']['index']}"
        if r.get("tuning_md_sha256") != want_md:
            raise SystemExit(f"{name}: results.json was written under another TUNING.md "
                             f"({str(r.get('tuning_md_sha256'))[:12]} != {want_md[:12]})")
        cfg_md = (r.get("design") or {}).get("tuning_md_sha256")
        if cfg_md != want_md:
            raise SystemExit(f"{name}: the design was prepared under another TUNING.md "
                             f"({str(cfg_md)[:12]} != {want_md[:12]})")
        cfg_py = (r.get("design") or {}).get("tune_py_sha256")
        if cfg_py != want_py:
            raise SystemExit(f"{name}: the design was prepared under another tune.py, or before "
                             f"`prepare --tune` stamped tune.py ({str(cfg_py)[:12]} != "
                             f"{want_py[:12]}): the design is void")
        if r.get("tune_py_sha256") != want_py:
            raise SystemExit(f"{name}: results.json was written under another tune.py "
                             f"({str(r.get('tune_py_sha256'))[:12]} != {want_py[:12]}); rerun "
                             f"`sim tune --work {r.get('work')}`")
        code = r.get("code") or {}
        miss = [k for k in CODE_KEYS if not code.get(k)]
        if miss:
            raise SystemExit(f"{name}: results.json does not record the code it was tuned with "
                             f"({', '.join(miss)}); rerun `sim tune --work {r.get('work')}`")
        mixed = code_differences(code, first)
        if mixed:
            ref = f"tune{results[0]['design']['index']}"
            raise SystemExit(f"{name}: tuned with other code than {ref} ({', '.join(mixed)} "
                             f"differ): the designs must be tuned with the same code; rerun "
                             f"`sim tune` on every design with the current code")
        stale = code_differences(code, now)
        if stale:
            raise SystemExit(f"{name}: tuned with other code than the current files "
                             f"({', '.join(stale)} changed since `sim tune`); rerun `sim tune "
                             f"--work {r.get('work')}` (its runs are recomputed)")
        runs = _run_index(r)
        for rule, seed in grid(RULE_ORDER, seeds, refset_seeds):
            run = runs.get((rule, seed))
            if run is None:
                raise SystemExit(f"{name}: run {rule}/{seed} is missing (rerun `sim tune`)")
            if run.get("status") != "ok":
                raise SystemExit(f"{name}: run {rule}/{seed} has status {run.get('status')!r} "
                                 f"({run.get('error')}); rerun it, a failed run is never dropped")


def rule_numbers(results, rule, *, seeds=SEEDS, refset_seeds=REFSET_SEEDS):
    """One rule's numbers over the designs: per-design C2/C3 (mean over the rule's seeds;
    undefined when any run's value is), pooled C1 (cells = related V4-ok sources answering at
    >= 1 seed; a cell = the mean over its answering seeds of cluster F1 - V4 F1) and
    diagnostics (C4, completeness, k0, k, n_clusters; never used to choose)."""
    ss = seeds_of(rule, seeds, refset_seeds)
    per_design, cells, n_rel_ok = {}, [], 0
    for res in sorted(results, key=lambda r: int(r["design"]["index"])):
        d = int(res["design"]["index"])
        runs = _run_index(res)
        rr = [runs[(rule, s)] for s in ss if (rule, s) in runs]
        c2 = [(r.get("metrics") or {}).get("C2") for r in rr]
        c3 = [(r.get("metrics") or {}).get("C3") for r in rr]
        complete = len(rr) == len(ss)

        def mean_def(xs):
            return _mean(xs) if complete and xs and all(x is not None for x in xs) else None

        def diag(key):
            xs = [(r.get("metrics") or {}).get(key) for r in rr]
            xs = [x for x in xs if x is not None]
            return _mean(xs)
        ans = {}
        rel_ok = set()
        for r in rr:
            for c in r.get("cells") or ():
                if not (c.get("related") and c.get("v4_outcome") == "ok"
                        and c.get("v4_f1") is not None):
                    continue
                rel_ok.add(c["gid"])
                if c.get("answered") and c.get("f1") is not None:
                    ans.setdefault(c["gid"], []).append(float(c["f1"]) - float(c["v4_f1"]))
        n_rel_ok += len(rel_ok)
        for g, diffs in sorted(ans.items()):
            cells.append(dict(design=d, gid=g, n_seeds_answered=len(diffs), cell=_mean(diffs)))
        per_design[d] = dict(
            C2=mean_def(c2), C3=mean_def(c3), C2_runs=c2, C3_runs=c3,
            seeds=[int(r["seed"]) for r in rr], n_related_v4_ok=len(rel_ok),
            n_cells=len(ans),
            diagnostics=dict(C4_frac_separated=diag("C4_frac_separated"),
                             C4_n_separated=diag("C4_n_separated"),
                             C4_n_evaluable=diag("C4_n_evaluable"),
                             completeness=diag("completeness"),
                             completeness_macro=diag("completeness_macro"),
                             k0=diag("k0"), k=diag("k"), n_clusters=diag("n_clusters"),
                             silhouette_full=diag("silhouette_full"),
                             clustered_fraction=diag("clustered_fraction_read_pairs")))
    pooled = _mean([c["cell"] for c in cells])
    c3s = [v["C3"] for v in per_design.values()]
    score = _mean(c3s) if c3s and all(x is not None for x in c3s) else None
    return dict(rule=rule, seeds=list(ss), per_design=per_design, pooled_C1=pooled,
                n_cells=len(cells), n_related_v4_ok=n_rel_ok,
                answer_rate=(len(cells) / n_rel_ok) if n_rel_ok else None, cells=cells,
                score=score)


def _cell_map(n):
    """{(design, gid): cell} of one rule's numbers."""
    return {(c["design"], c["gid"]): c["cell"] for c in n["cells"]}


def _c1_eligibility(n, ref_cells, *, gate):
    """C1 reasons for one rule (empty when it passes) under gate 'paired' (Amendment 1) or
    'unpaired' (section 4 as written at 7:33 PM CST, reported beside the decision only)."""
    if gate == "unpaired":
        ref = _mean(list(ref_cells.values()))
        if n["pooled_C1"] is None:
            return ["pooled C1 undefined (no answering related V4-ok source)"]
        if ref is None:
            return [f"pooled C1 of {REFERENCE!r} undefined: no reference, no rule is eligible"]
        if n["pooled_C1"] < ref - C1_DROP - EPS:
            return [f"pooled C1 {n['pooled_C1']:+.4f} < {REFERENCE} {ref:+.4f} - {C1_DROP}"]
        return []
    if not ref_cells:
        return [f"C1 of {REFERENCE!r} undefined (no answering related V4-ok source): no "
                f"reference, no rule is eligible"]
    if n["paired_C1"] is None:
        return [f"paired C1 undefined: no related V4-ok source answers under both {n['rule']} "
                f"and {REFERENCE}"]
    if n["paired_C1"] < -C1_DROP - EPS:
        return [f"paired C1 {n['paired_C1']:+.4f} < -{C1_DROP} over the "
                f"{n['n_common_cells']} sources answered under both {n['rule']} and {REFERENCE}"]
    return []


def _choose(nums, eligible_of):
    """(chosen, how, best, tied, considered) among the rules eligible_of(rule) admits."""
    cons = [r for r in RULE_ORDER if eligible_of(r) and nums[r]["score"] is not None]
    if not cons:
        return REFERENCE, f"no eligible rule: {REFERENCE} stays", None, [], cons
    best = max(nums[r]["score"] for r in cons)
    tied = [r for r in cons if nums[r]["score"] >= best - TIE - EPS]
    how = (f"eligible rule with the highest mean C3 ({best:.4f}); "
           + (f"{len(tied)} rules within {TIE} of it ({', '.join(tied)}): the first in "
              f"RULE_ORDER wins" if len(tied) > 1 else f"no other rule within {TIE} of it"))
    return tied[0], how, best, tied, cons


def apply_rule(results, *, seeds=SEEDS, refset_seeds=REFSET_SEEDS, designs=DESIGNS):
    """TUNING.md section 4 with Amendment 1 (section 8) on loaded results (inputs already
    checked). C1 is paired: over the cells (design, source) that both the rule and genome have,
    the mean of cell_rule - cell_genome must be >= -C1_DROP. Returns the decision body: chosen,
    how, best, tied, eligible, considered, every rule's numbers, and `unpaired_gate`: what the
    section-4 gate as first written would have chosen (reported only)."""
    nums = {r: rule_numbers(results, r, seeds=seeds, refset_seeds=refset_seeds)
            for r in RULE_ORDER}
    ref_cells = _cell_map(nums[REFERENCE])
    present = sorted(int(r["design"]["index"]) for r in results)
    for r in RULE_ORDER:
        n = nums[r]
        own = _cell_map(n)
        common = sorted(set(own) & set(ref_cells))
        n["n_common_cells"] = len(common)
        n["paired_C1"] = _mean([own[k] - ref_cells[k] for k in common])
        c2_why = []
        for d in present:
            c2 = n["per_design"].get(d, {}).get("C2")
            if c2 is None:
                c2_why.append(f"C2 undefined in tune{d}")
            elif c2 < C2_MIN - EPS:
                c2_why.append(f"C2 {c2:.4f} < {C2_MIN} in tune{d}")
        why = c2_why + _c1_eligibility(n, ref_cells, gate=C1_GATE)
        unp = c2_why + _c1_eligibility(n, ref_cells, gate="unpaired")
        n["eligible"] = not why
        n["reasons"] = why
        n["considered"] = n["eligible"] and n["score"] is not None
        if n["eligible"] and n["score"] is None:
            n["reasons"] = ["eligible, but its score (mean C3) is undefined: not considered"]
        n["unpaired_gate"] = dict(eligible=not unp, reasons=unp)
    chosen, how, best, tied, cons = _choose(nums, lambda r: nums[r]["eligible"])
    u_chosen, u_how, u_best, u_tied, u_cons = _choose(
        nums, lambda r: nums[r]["unpaired_gate"]["eligible"])
    return dict(chosen=chosen, how=how, best_score=best, tied=tied,
                eligible=[r for r in RULE_ORDER if nums[r]["eligible"]], considered=cons,
                c1_gate=C1_GATE, reference_pooled_C1=nums[REFERENCE]["pooled_C1"],
                designs=present, rules=nums,
                unpaired_gate=dict(
                    note=("section 4 as written at 7:33 PM CST (pooled C1 >= genome's - 0.02, "
                          "each over its own answering cells); reported only, never decides "
                          "(Amendment 1, TUNING.md section 8)"),
                    chosen=u_chosen, how=u_how, best_score=u_best, tied=u_tied,
                    eligible=[r for r in RULE_ORDER if nums[r]["unpaired_gate"]["eligible"]],
                    considered=u_cons))


def load_results(work):
    path = os.path.join(os.path.abspath(work), "tune", "results.json")
    if not os.path.isfile(path):
        raise SystemExit(f"{path} missing: run `sim tune --work {work}` first")
    return path, C.read_json(path)


def select(works, out, *, pilot=False):
    """Load each work's tune/results.json, check the inputs (check_inputs), apply the rule and
    write the decision JSON to out. pilot None: a pilot decision when every result is a pilot's.
    A pilot decision (pilot results only) must be written inside a pilot work directory and is
    marked bindable false. Returns the decision."""
    loaded = [load_results(w) for w in works]
    results = [r for _, r in loaded]
    if pilot is None:
        pilot = all(bool(r["design"].get("pilot")) for r in results)
    seeds, rseeds, designs = SEEDS, REFSET_SEEDS, DESIGNS
    if pilot:
        # the pilot grid is whatever `sim tune` ran there (correctness only, never bindable)
        seeds = tuple(sorted({int(x["seed"]) for r in results for x in r["runs"]
                              if x["rule"] not in DETERMINISTIC}))
        rseeds = tuple(sorted({int(x["seed"]) for r in results for x in r["runs"]
                               if x["rule"] in DETERMINISTIC})) or REFSET_SEEDS
        designs = tuple(sorted(int(r["design"]["index"]) for r in results))
        out_abs = os.path.abspath(out)
        if not any(out_abs.startswith(os.path.abspath(w) + os.sep) for w in works):
            raise SystemExit("a pilot decision is written only inside its pilot work directory")
    check_inputs(results, pilot=pilot, seeds=seeds, refset_seeds=rseeds, designs=designs)
    body = apply_rule(results, seeds=seeds, refset_seeds=rseeds, designs=designs)
    dec = dict(kind=DECISION_KIND, created=C.now_ct(), pilot=bool(pilot),
               bindable=not pilot, **body,
               constants=constants(), grid=dict(seeds=list(seeds), refset_seeds=list(rseeds),
                                                designs=list(designs)),
               tuning_md=dict(path=TUNING_MD, sha256=tuning_sha256()),
               tune_py=dict(path=os.path.abspath(__file__).replace(".pyc", ".py"),
                            sha256=tune_py_sha256()),
               # the code every design was tuned with (check_inputs: equal across the designs
               # and to the current files); preregister refuses unless it signs off this code
               code={k: results[0]["code"][k] for k in CODE_KEYS},
               readme_sections_sha256=PR.readme_sections(),
               results=[dict(work=os.path.dirname(os.path.dirname(p)), path=p,
                             sha256=C.sha256_file(p), design=r["design"]["index"],
                             config_sha256=r.get("config_sha256"), code=r.get("code"),
                             design_tune_py_sha256=r["design"].get("tune_py_sha256"))
                        for p, r in loaded],
               notes=([("PILOT: correctness check of the harness only; never an input of "
                        "the decision (TUNING.md section 5)")] if pilot else []))
    C.write_json(out, dec)
    C.log(f"tune decision{' (PILOT)' if pilot else ''}: {dec['chosen']} - {dec['how']} -> {out}",
          "clustersim")
    return dec
