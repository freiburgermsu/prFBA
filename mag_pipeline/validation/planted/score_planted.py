#!/usr/bin/env python
"""Scoring of the planted-contaminant benchmark and the pre-declared default-rule criterion
(mag_pipeline DESIGN.md section 6).

    cd ~/Documents/prFBA
    ~/Documents/py_venv/bin/python -m mag_pipeline.validation.planted.score_planted \
        --work W --samples S [S ...] [--out W/score] [--scope chimera|sample] [--allow-partial]
    ... score_planted --compare-scopes --work W --samples S [S ...] [--out W/scope_compare]
    ... score_planted --check-fidelity --work W --samples S [--chimeras C ...]   (fidelity gate)
    ... score_planted --fidelity-genomes --work W --samples S --chimeras C .. [--retries 3]

Every rule of contig_audit.RULES and every point of the pre-declared parameter GRID is replayed
with contig_audit.decide on the stored evidence rows (no realignment). Only thresholds that
decide() alone reads are varied (BAKED_PARAMS are fixed when the evidence is gathered).

Inputs: the manifests (every chimera's realized dose must lie in its recorded dose band, so a
manifest made by an older dose rule is refused), truth.tsv, and the evidence of one panel scope
(evidence/ or evidence_sample/, schema plib.EVIDENCE_SCHEMA, made from the manifest's FASTA by
the current contig_audit.py and qc.py from step-1 records read in the canonical hit order
(run_planted.RAW_HIT_ORDER in its key); other evidence is refused). Evidence gathered while
panel genomes had no reference DNA (a non-empty `panel_missing_dna` in <chimera>.json:
run_planted dropped those competitors from the panel) is refused too, with every such evidence
file and genome named (RuntimeError: fetch the DNA with `run_planted prefetch-refs`, then rerun
`run_planted evidence`, which redoes these records by itself because their key holds the panel
without those genomes; deleting the files first is optional), so a failed BV-BRC fetch never
changes a score silently. load_sample applies these refusals, so they hold for the score, the
scope comparison, checkm2_subset and the panel arm's `beside` report alike.

Per contig: positive = donor contig (truth.tsv); removal = REMOVE_* after caps and guards;
the pre-cap flag = REMOVE_* or KEEP_CAPPED or KEEP_GUARD (a flag the caps or guards held back).
Baseline: recipient contigs flagged (pre-cap) in the matched dose-0 chimera of the same pair
(same recipient and donor absent, same rule and grid point) are the recipient's own baseline
contamination; they are excluded from false positives at every dose of that pair and
reported separately.

Cells: rule x grid point x relation class x dose x anchor AF_query stratum (the RECIPIENT's
step-1 anchor from the per-sample step 1, 'abstained' when it has none; constant over a pair's
doses, so a stratum's dose-response compares the same recipients): contig- and bp-level
precision and recall of removal (and of the pre-cap flags), genuine bp lost (non-baseline
recipient bp removed), contaminant bp left, baseline bp removed, guard trips (MINORITY_ANCHOR,
IDENTITY_CONFLICT, FLOOR), chimeras re-anchored (their own step-1 anchor differs from the
recipient's), and the realized-dose range. chimeras.tsv lists every scored chimera with the
recipient's and its own anchor.

Scope comparison (--compare-scopes): for the chimeras that have evidence under both panel
scopes, contig decisions per rule at the production defaults (changes by origin, transition
and the new competitor's role) and the pooled metrics and criterion under each scope.

Fidelity gate (--check-fidelity; full_run.sh `fidelity` runs it after `run_planted fidelity`
and `fidelity-compare` in both panel scopes): every report.json and compare.json of the sample
(run_planted.fidelity_dir) must exist, be a readable JSON object of its scope and cover exactly
--chimeras, with all_cells_equal and all_decisions_equal (report.json) and evidence_cells_equal
and decisions_equal (compare.json, with a direct audit under every rule) true for every
chimera; otherwise it exits 1, naming each failing report and flag (check_fidelity).

Fidelity genomes (--fidelity-genomes --samples S --chimeras C ..; full_run.sh
`fidelity-genomes`, which postmerge_chain.sh runs before the stages, and `fidelity` before its
mini runs): every MAG of a fidelity mini run (each bin of S but the chimera's recipient and
donor, plus the chimera) is built by synth.build from the features of its own references in
the pipeline's genome cache (refs.ensure_genome: mag_pipeline/cache/genomes, a link to the
shared cache, or a BV-BRC fetch). A chimera whose references lack them is built 'failed' in
the mini run while its batched evidence says 'built', so the gate would fail hours into the
chain. fetch_fidelity_genomes puts them in place, retrying failed fetches (--retries attempts,
default 3, waiting 20 s, 40 s, ...; 0: report only), writes a report (--out, default
work/<S>/fidelity_genomes.json) and exits 2 naming every genome still without its features.
A chimera without a current step-1 record is listed, not failed (its own references are known
once `search` has run; `fidelity` calls this again).

Criterion (DESIGN 6, verbatim): "among the rules of section 4.4 (and their parameter grid),
choose the one with the highest pooled bp-recall subject to pooled bp-precision >= 0.95 and
bp-precision >= 0.90 in every relation class with >= 20 planted contigs, on the real-chimera arm
with baseline-flagged contigs excluded; the panel arm's precision is reported beside it as the
clean-truth check. If no rule meets it, the most precise rule is the default and the shortfall
is reported."
Applied as: rules eligible = competitive and combined (DESIGN 4.4: `literal` is the baseline,
never the default; it is scored and reported). Pooled = bp sums over the dose > 0 chimeras of
the four known relation classes ('unknown' reported separately). A grid point that removes
nothing has undefined precision: it cannot qualify or be "most precise". A class with >= 20
planted contigs in which nothing is removed has no false removal; its precision clause is
counted as met and marked `vacuous` in the report. Ties: higher pooled bp-precision, then the
simpler rule (competitive before combined), then grid order (production defaults first).

Panel arm beside the criterion (--panel-summary): a panel_run.py summary (format
PANEL_SUMMARY_FORMAT) is rendered as a table of the panel arm's clean-truth pooled bp-precision
(and bp-recall, contig precision, class bp-precision, dose-0 false removals) per regime, for the
chosen grid point and for every rule's production default (panel_lines); any other JSON is
printed as given, as before. criterion.json keeps the whole summary under `panel_arm`.
"""
from __future__ import annotations

import argparse
import collections
import itertools
import json
import os
import statistics

from mag_pipeline import common as C
from mag_pipeline import contig_audit as A
from mag_pipeline.validation.planted import plib as P

ELIGIBLE = ("competitive", "combined")
RULE_ORDER = ("competitive", "combined", "literal")
FLAG_HELD = ("KEEP_CAPPED", "KEEP_GUARD")
GUARDS = ("MINORITY_ANCHOR", "IDENTITY_CONFLICT", "FLOOR")
MIN_CLASS_CONTIGS = 20
POOLED_MIN_PRECISION = 0.95
CLASS_MIN_PRECISION = 0.90
# evidence-time parameters: changing them needs new evidence, so the grid may not vary them
BAKED_PARAMS = ("own_aligned", "min_len_comp_cov", "tax_min_genes", "informative_depth",
                "comp_genera", "comp_af_min", "preset", "mm_args")


def _competitive_points():
    pts = []
    for comp_frac, delta_id, delta_m, slack in itertools.product(
            (0.30, 0.50), (0.03, 0.05), (0.10, 0.20), (0.02, 0.05)):
        pts.append({"comp_frac": comp_frac, "delta_id": delta_id, "delta_matches": delta_m,
                    "noown_median_slack": slack})
    return pts


def build_grid():
    """Pre-declared grid (fixed 2026-12-03 before any evidence was scored). The first point
    of every rule is the production default (contig_audit.DEFAULT_PARAMS)."""
    grid = []
    for v in (0.10, 0.30, 0.50):
        grid.append(("literal", {"literal_own_frac": v}))
    comp = _competitive_points()
    for gp in comp:
        grid.append(("competitive", gp))
    for gp in comp:
        for tax_max, z in itertools.product((1.0 / 3.0, 0.20), (3.0, 4.0)):
            grid.append(("combined", dict(gp, tax_max_frac=tax_max, tnf_z=z, cov_z=z,
                                          cov_profile_z=z)))
    out = []
    for i, (rule, gp) in enumerate(grid):
        bad = set(gp) & set(BAKED_PARAMS)
        if bad:
            raise ValueError(f"grid point varies evidence-time parameters {bad}")
        unknown = set(gp) - set(A.DEFAULT_PARAMS)
        if unknown:
            raise KeyError(f"unknown parameters {unknown}")
        out.append({"grid_id": f"{rule}:{i:03d}", "rule": rule, "params": gp,
                    "is_default": all(A.DEFAULT_PARAMS[k] == v for k, v in gp.items())})
    return out


GRID = build_grid()


# ------------------------------------------------------------------------------ data
def check_entry_dose(e):
    """A manifest entry's realized dose must lie in its recorded band (dose 0: exactly 0)."""
    band = e.get("dose_band")
    if band is None:
        raise ValueError(f"{e['chimera']}: manifest entry has no dose band (made by an older "
                         f"make_chimeras; rerun it with --rebuild)")
    lo, hi = band
    if not (lo - 1e-9 <= e["dose_realized"] <= hi + 1e-9):
        raise ValueError(f"{e['chimera']}: realized dose {e['dose_realized']} outside its band "
                         f"{band}")


def load_sample(work, sample, scope="chimera"):
    """[{chimera, entry, meta, rows, truth: {contig: (origin, length)}}] of a sample under a
    panel scope (chimeras without evidence are left out; `coverage` reports them). Evidence of
    another schema, FASTA, code version or step-1 hit order is refused (ValueError). Evidence
    that records panel genomes without reference DNA (`panel_missing_dna`) is refused after the
    sample's other checks, naming every such file and genome (RuntimeError, missing_dna_error)."""
    from mag_pipeline.validation.planted import run_planted as RP      # heavy: imported here
    man = P.load_manifest(work, sample)
    if not man:
        return []
    truth = collections.defaultdict(dict)
    for r in C.read_tsv(P.sdir(work, sample, "truth.tsv")):
        truth[r["chimera"]][r["contig"]] = (r["origin"], int(r["length"]))
    edir = P.evidence_dir(work, sample, scope)
    code = P.audit_code()
    out, no_dna = [], []
    for cid, e in sorted(man["chimeras"].items()):
        check_entry_dose(e)
        ev = os.path.join(edir, f"{cid}.tsv")
        js = os.path.join(edir, f"{cid}.json")
        if not os.path.exists(ev):
            continue
        meta = C.read_json(js) if os.path.exists(js) else {}
        if meta.get("schema") != P.EVIDENCE_SCHEMA:
            raise ValueError(f"{cid}: evidence meta schema {meta.get('schema')} is not "
                             f"{P.EVIDENCE_SCHEMA} (rerun `run_planted evidence`)")
        if (meta.get("key") or {}).get("fasta_sha256") != e["sha256"]:
            raise ValueError(f"{cid}: evidence was made from other chimera content (rerun "
                             f"`run_planted evidence`)")
        if (meta.get("key") or {}).get("audit_code") != code:
            raise ValueError(f"{cid}: evidence was gathered by another version of "
                             f"{'/'.join(P.AUDIT_CODE)} (rerun `run_planted evidence`; the "
                             f"alignments come from its cache)")
        if (meta.get("key") or {}).get("raw_hit_order") != RP.RAW_HIT_ORDER:
            raise ValueError(f"{cid}: evidence was made from step-1 records read in another hit "
                             f"order ({(meta.get('key') or {}).get('raw_hit_order')!r}, not "
                             f"{RP.RAW_HIT_ORDER}; rerun `run_planted evidence`)")
        rows = C.read_tsv(ev)
        t = truth[cid]
        if {r["contig"] for r in rows} != set(t):
            raise ValueError(f"{cid}: evidence contigs differ from truth")
        if meta.get("panel_missing_dna"):
            no_dna.append((ev, js, sorted(meta["panel_missing_dna"])))
        out.append({"chimera": cid, "sample": sample, "entry": e, "meta": meta, "rows": rows,
                    "truth": t})
    if no_dna:
        raise RuntimeError(missing_dna_error(work, sample, scope, no_dna))
    return out


def missing_dna_error(work, sample, scope, no_dna):
    """The refusal text for evidence gathered while panel genomes had no reference DNA
    (run_planted.evidence_sample drops such a competitor from the panel and records it in
    panel_missing_dna). no_dna: [(evidence .tsv, its .json, [genome ids])]. Rerunning
    `evidence` once the DNA is there redoes these records (their key holds the panel targets
    without those genomes), so deleting them first is optional."""
    genomes = sorted({g for _, _, gs in no_dna for g in gs})
    lines = [f"{sample}: {len(no_dna)} {scope}-scope evidence records were gathered while "
             f"{len(genomes)} panel genomes had no reference DNA (panel_missing_dna: those "
             f"competitors were left out of the panel, so scoring this evidence would change "
             f"the scores silently). Genomes: {', '.join(genomes)}. Evidence files:"]
    lines += [f"  {ev} {js}: {', '.join(gs)}" for ev, js, gs in no_dna]
    lines.append(f"Fetch the DNA (`run_planted --work {os.path.abspath(work)} prefetch-refs "
                 f"--samples {sample}`), then rerun `run_planted --work {os.path.abspath(work)} "
                 f"evidence --sample {sample} --scope {scope}`: it redoes these records by "
                 f"itself, since their key holds the panel without those genomes (to delete the "
                 f"evidence files above first is optional).")
    return "\n".join(lines)


def orig(contig):
    return C.split_contig_name(contig)[1]


# --------------------------------------------------------------------------- scoring
def decide_chimera(ch, rule, params):
    """Replay decide on the chimera's rows. -> ({contig: decision}, summary)."""
    p = {**A.DEFAULT_PARAMS, **(params or {})}
    summ = A.decide(ch["rows"], rule, p)
    return {r["contig"]: r["decision"] for r in ch["rows"]}, summ[ch["chimera"]]


def is_removed(dec):
    return dec.startswith("REMOVE")


def is_flagged(dec):
    return dec.startswith("REMOVE") or dec in FLAG_HELD


def pair_key(entry):
    return (entry["sample"], entry["recipient"], entry["donor"], entry["relation"])


def chimera_counts(ch, decisions, summary, baseline):
    """Per-chimera counts. baseline: set of original recipient contig ids flagged at dose 0."""
    c = collections.Counter()
    for contig, (origin, L) in ch["truth"].items():
        dec = decisions[contig]
        rm, fl = is_removed(dec), is_flagged(dec)
        if origin == "donor":
            c["n_planted"] += 1
            c["planted_bp"] += L
            for tag, hit in (("", rm), ("pre_", fl)):
                c[f"{tag}tp" if hit else f"{tag}fn"] += 1
                c[f"{tag}tp_bp" if hit else f"{tag}fn_bp"] += L
        else:
            base = orig(contig) in baseline
            c["recipient_bp"] += L
            if base:
                c["baseline_contigs"] += 1
                c["baseline_bp"] += L
                if rm:
                    c["baseline_removed"] += 1
                    c["baseline_removed_bp"] += L
                continue
            for tag, hit in (("", rm), ("pre_", fl)):
                if hit:
                    c[f"{tag}fp"] += 1
                    c[f"{tag}fp_bp"] += L
    g = summary.get("guard") or ""
    if g in GUARDS:
        c[f"guard_{g}"] += 1
    c["n_chimeras"] += 1
    if (ch.get("meta") or {}).get("reanchored"):
        c["n_reanchored"] += 1
    return c


def _ratio(a, b):
    return a / b if b else None


def finish(c):
    """Counts -> metrics (precision None when nothing is removed)."""
    out = {k: 0 for k in COUNT_KEYS}
    out.update(c)
    for tag in ("", "pre_"):
        out[f"{tag}precision"] = _ratio(c[f"{tag}tp"], c[f"{tag}tp"] + c[f"{tag}fp"])
        out[f"{tag}recall"] = _ratio(c[f"{tag}tp"], c[f"{tag}tp"] + c[f"{tag}fn"])
        out[f"{tag}bp_precision"] = _ratio(c[f"{tag}tp_bp"], c[f"{tag}tp_bp"] + c[f"{tag}fp_bp"])
        out[f"{tag}bp_recall"] = _ratio(c[f"{tag}tp_bp"], c[f"{tag}tp_bp"] + c[f"{tag}fn_bp"])
    out["genuine_bp_lost"] = c["fp_bp"]
    out["contaminant_bp_left"] = c["fn_bp"]
    return out


COUNT_KEYS = ("n_chimeras", "n_reanchored", "n_planted", "planted_bp", "recipient_bp", "tp",
              "fp", "fn",
              "tp_bp", "fp_bp", "fn_bp", "pre_tp", "pre_fp", "pre_fn", "pre_tp_bp",
              "pre_fp_bp", "pre_fn_bp", "baseline_contigs", "baseline_bp", "baseline_removed",
              "baseline_removed_bp") + tuple(f"guard_{g}" for g in GUARDS)
METRIC_KEYS = ("precision", "recall", "bp_precision", "bp_recall", "pre_precision",
               "pre_recall", "pre_bp_precision", "pre_bp_recall", "genuine_bp_lost",
               "contaminant_bp_left")
CELL_COLUMNS = ("rule", "grid_id", "is_default", "params", "relation", "dose", "stratum",
                "median_dose_realized", "min_dose_realized", "max_dose_realized") + COUNT_KEYS \
    + METRIC_KEYS
CHIMERA_COLUMNS = ("chimera", "sample", "recipient", "donor", "relation", "dose_target",
                   "dose_realized", "n_planted", "planted_bp", "af_stratum", "recipient_tier",
                   "recipient_anchor_gid", "recipient_af_query", "chimera_tier",
                   "chimera_anchor_gid", "chimera_af_query", "chimera_af_stratum", "reanchored",
                   "minority_anchor_avoided")
POOLED_COLUMNS = ("rule", "grid_id", "is_default", "params", "eligible", "removes_any",
                  "n_chimeras", "n_planted", "planted_bp", "tp_bp", "fp_bp", "fn_bp",
                  "bp_precision", "bp_recall", "precision", "recall", "pre_bp_precision",
                  "pre_bp_recall", "class_bp_precision", "classes_checked", "vacuous_classes",
                  "pooled_ok", "classes_ok", "qualifies", "fail_reason")
BASELINE_COLUMNS = ("rule", "grid_id", "sample", "recipient", "donor", "relation",
                    "dose0_chimera", "n_flagged", "bp_flagged", "n_removed", "bp_removed",
                    "guard")


def score(chimeras, grid=GRID):
    """-> (cells, pooled, baseline rows). chimeras: load_sample() records of all samples."""
    by_pair = collections.defaultdict(dict)
    for ch in chimeras:
        by_pair[pair_key(ch["entry"])][ch["entry"]["dose_target"]] = ch
    cells, pooled, base_rows = [], [], []
    for gp in grid:
        rule, params = gp["rule"], gp["params"]
        acc = collections.defaultdict(collections.Counter)
        realized = collections.defaultdict(list)
        pool = collections.Counter()
        per_class = collections.defaultdict(collections.Counter)
        for pk, doses in sorted(by_pair.items()):
            zero = doses.get(0.0)
            baseline = set()
            if zero is not None:
                dec0, s0 = decide_chimera(zero, rule, params)
                flagged = [c for c, d in dec0.items() if is_flagged(d)]
                baseline = {orig(c) for c in flagged}
                base_rows.append({
                    "rule": rule, "grid_id": gp["grid_id"], "sample": pk[0],
                    "recipient": pk[1], "donor": pk[2], "relation": pk[3],
                    "dose0_chimera": zero["chimera"], "n_flagged": len(flagged),
                    "bp_flagged": sum(zero["truth"][c][1] for c in flagged),
                    "n_removed": sum(1 for d in dec0.values() if is_removed(d)),
                    "bp_removed": sum(zero["truth"][c][1] for c, d in dec0.items()
                                      if is_removed(d)),
                    "guard": s0.get("guard") or ""})
            for dose, ch in sorted(doses.items()):
                if dose <= 0:
                    continue
                if zero is None:
                    raise ValueError(f"{ch['chimera']}: no dose-0 chimera for its pair")
                dec, summ = decide_chimera(ch, rule, params)
                cnt = chimera_counts(ch, dec, summ, baseline)
                stratum = ch["meta"].get("af_stratum") or "unknown"
                rel = ch["entry"]["relation"]
                keys = [(rel, dose, stratum), (rel, dose, "all"), (rel, "all", "all")]
                if rel in P.CLASSES:
                    keys += [("all_known", dose, "all"), ("all_known", "all", "all")]
                for key in keys:
                    acc[key].update(cnt)
                    realized[key].append(ch["entry"]["dose_realized"])
                if rel in P.CLASSES:
                    pool.update(cnt)
                    per_class[rel].update(cnt)
        for key in sorted(acc, key=str):
            m = finish(acc[key])
            cells.append({"rule": rule, "grid_id": gp["grid_id"], "is_default": gp["is_default"],
                          "params": json.dumps(params, sort_keys=True), "relation": key[0],
                          "dose": key[1], "stratum": key[2],
                          "median_dose_realized": statistics.median(realized[key]),
                          "min_dose_realized": min(realized[key]),
                          "max_dose_realized": max(realized[key]),
                          **{k: m.get(k, 0) for k in COUNT_KEYS},
                          **{k: m.get(k) for k in METRIC_KEYS}})
        pooled.append(criterion_row(gp, pool, per_class))
    return cells, pooled, base_rows


def criterion_row(gp, pool, per_class):
    m = finish(pool)
    cls_prec, checked, vacuous, cls_ok = {}, [], [], True
    for rel in P.CLASSES:
        c = per_class.get(rel)
        if not c or c["n_planted"] < MIN_CLASS_CONTIGS:
            continue
        checked.append(rel)
        bp_p = finish(c)["bp_precision"]
        cls_prec[rel] = bp_p
        if bp_p is None:
            vacuous.append(rel)
        elif bp_p < CLASS_MIN_PRECISION:
            cls_ok = False
    removes = (m["tp_bp"] + m["fp_bp"]) > 0
    pooled_ok = removes and m["bp_precision"] is not None and m["bp_precision"] >= POOLED_MIN_PRECISION
    eligible = gp["rule"] in ELIGIBLE
    reasons = []
    if not eligible:
        reasons.append("not eligible (literal is the baseline, DESIGN 4.4)")
    if not removes:
        reasons.append("removes nothing (precision undefined)")
    elif not pooled_ok:
        reasons.append(f"pooled bp-precision {m['bp_precision']:.4f} < {POOLED_MIN_PRECISION}")
    for rel, v in cls_prec.items():
        if v is not None and v < CLASS_MIN_PRECISION:
            reasons.append(f"{rel} bp-precision {v:.4f} < {CLASS_MIN_PRECISION}")
    return {"rule": gp["rule"], "grid_id": gp["grid_id"], "is_default": gp["is_default"],
            "params": json.dumps(gp["params"], sort_keys=True), "eligible": eligible,
            "removes_any": removes, "n_chimeras": m.get("n_chimeras", 0),
            "n_planted": m.get("n_planted", 0), "planted_bp": m.get("planted_bp", 0),
            "tp_bp": m.get("tp_bp", 0), "fp_bp": m.get("fp_bp", 0), "fn_bp": m.get("fn_bp", 0),
            "bp_precision": m["bp_precision"], "bp_recall": m["bp_recall"],
            "precision": m["precision"], "recall": m["recall"],
            "pre_bp_precision": m["pre_bp_precision"], "pre_bp_recall": m["pre_bp_recall"],
            "class_bp_precision": json.dumps(cls_prec, sort_keys=True),
            "classes_checked": checked, "vacuous_classes": vacuous,
            "pooled_ok": pooled_ok, "classes_ok": cls_ok,
            "qualifies": bool(eligible and pooled_ok and cls_ok),
            "fail_reason": "; ".join(reasons)}


def _order(row):
    return (RULE_ORDER.index(row["rule"]), row["grid_id"])


def choose(pooled):
    """Apply the criterion. -> dict(chosen row, mode 'criterion'|'most_precise'|'none',
    shortfall text)."""
    qual = [r for r in pooled if r["qualifies"]]
    if qual:
        best = sorted(qual, key=lambda r: (-r["bp_recall"], -r["bp_precision"], _order(r)))[0]
        return {"mode": "criterion", "chosen": best, "n_qualifying": len(qual),
                "shortfall": None}
    cand = [r for r in pooled if r["eligible"] and r["removes_any"]
            and r["bp_precision"] is not None]
    if not cand:
        return {"mode": "none", "chosen": None, "n_qualifying": 0,
                "shortfall": "no eligible rule/grid point removed anything"}
    best = sorted(cand, key=lambda r: (-r["bp_precision"], -(r["bp_recall"] or 0), _order(r)))[0]
    return {"mode": "most_precise", "chosen": best, "n_qualifying": 0,
            "shortfall": best["fail_reason"] or "criterion not met"}


# ---------------------------------------------------------------------------- report
def _fmt(x, nd=3):
    if x is None or x == "":
        return "–"
    if isinstance(x, float):
        return f"{x:.{nd}f}"
    return str(x)


PANEL_SUMMARY_FORMAT = "planted-panel-arm-summary/1"   # panel_run.py `score` writes it


def grid_key(grid=GRID):
    """sha256 of the grid (a panel summary scored on another grid is flagged in the report)."""
    return P.json_key(grid)


def panel_lines(panel, decision):
    """Report lines of the panel arm beside the criterion. A panel_run summary
    (PANEL_SUMMARY_FORMAT: {'regimes', 'defaults' {rule: grid_id}, 'by_grid' {grid_id: {rule,
    is_default, params, regimes: {regime: pooled metrics}}}, ...}) becomes a table of the
    chosen grid point and every rule's production default per regime; anything else is
    printed as given (the format before panel_run existed)."""
    if not isinstance(panel, dict) or panel.get("format") != PANEL_SUMMARY_FORMAT:
        return [f"Panel arm (clean truth) precision beside it: {panel}"]
    by_grid = panel.get("by_grid") or {}
    ch = (decision or {}).get("chosen")
    points = []
    if ch:
        points.append(("chosen", ch["grid_id"]))
    for rule in RULE_ORDER:
        gid = (panel.get("defaults") or {}).get(rule)
        if gid:
            points.append((f"{rule} default", gid))
    out = ["## Panel arm (clean truth) beside the criterion", "",
           f"Panel summary: {panel.get('n_units')} audit units, regimes "
           f"{', '.join(panel.get('regimes') or [])}"
           f"{' (PARTIAL)' if panel.get('partial') else ''}; created {panel.get('created')}. "
           f"Pooled = dose > 0 units of the panel classes; no baseline exclusion (every source "
           f"contig is genuine); dose-0 false removals beside them (contigs (bp) / dose-0 "
           f"audits: each regime audits each dose-0 MAG once per class)."]
    if panel.get("grid_key") and panel["grid_key"] != grid_key():
        out.append("**The panel summary was scored on another parameter grid**: grid ids may "
                   "not name the same points.")
    for k, v in sorted((panel.get("notes") or {}).items()):
        out.append(f"* {k}: {v}")
    out += ["", "| point | grid | regime | units | planted | bp-prec | bp-rec | prec | "
                "class bp-prec | dose-0 false removals (bp) / audits |",
            "|---|---|---|---|---|---|---|---|---|---|"]
    for label, gid in points:
        g = by_grid.get(gid)
        if not g:
            out.append(f"| {label} | {gid} | (not in the panel summary) | | | | | | | |")
            continue
        for reg in panel.get("regimes") or sorted(g.get("regimes") or {}):
            r = (g.get("regimes") or {}).get(reg)
            if r is None:
                continue
            cls = ", ".join(f"{k} {_fmt(v)}" for k, v in
                            sorted((r.get("class_bp_precision") or {}).items()))
            out.append(f"| {label} | {gid} | {reg} | {r.get('n_units')} | "
                       f"{r.get('n_planted')} | {_fmt(r.get('bp_precision'))} | "
                       f"{_fmt(r.get('bp_recall'))} | {_fmt(r.get('precision'))} | "
                       f"{cls or '–'} | {r.get('dose0_fp')} ({r.get('dose0_fp_bp')})"
                       f"{' / ' + str(r['dose0_units']) if r.get('dose0_units') is not None else ''}"
                       f" |")
    return out


def report_md(decision, pooled, cells, panel=None, samples=(), cov=None):
    lines = ["# Planted-contaminant benchmark: default-rule choice", "",
             f"Samples: {', '.join(samples)}. Created {C.now_ct()}.", ""]
    if cov:
        n_man = sum(v["manifest"] for v in cov.values())
        n_sc = sum(v["scored"] for v in cov.values())
        skipped = collections.Counter()
        for v in cov.values():
            skipped.update(v["skipped"])
        lines += [f"Chimeras scored: {n_sc} of {n_man} in the manifests"
                  f"{' (PARTIAL)' if n_sc < n_man else ''}; doses not made (make_chimeras "
                  f"skip reasons): {dict(sorted(skipped.items())) or 0}.", ""]
    ch = decision["chosen"]
    if decision["mode"] == "criterion":
        lines.append(f"**Chosen by the pre-declared criterion**: `{ch['rule']}` {ch['grid_id']} "
                     f"params {ch['params']} (pooled bp-precision {_fmt(ch['bp_precision'])}, "
                     f"bp-recall {_fmt(ch['bp_recall'])}; {decision['n_qualifying']} grid points "
                     f"qualify).")
    elif decision["mode"] == "most_precise":
        lines.append(f"**No rule meets the criterion.** Most precise eligible rule: `{ch['rule']}` "
                     f"{ch['grid_id']} params {ch['params']} (pooled bp-precision "
                     f"{_fmt(ch['bp_precision'])}, bp-recall {_fmt(ch['bp_recall'])}). "
                     f"Shortfall: {decision['shortfall']}.")
    else:
        lines.append(f"**No decision**: {decision['shortfall']}.")
    if panel:
        lines += [""] + panel_lines(panel, decision)
    lines += ["", "## Pooled (dose > 0, four known classes, baseline excluded)", "",
              "| rule | grid | default | bp-prec | bp-rec | prec | rec | pre-cap bp-prec | "
              "pre-cap bp-rec | class bp-prec | qualifies | why not |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in sorted(pooled, key=_order):
        lines.append(f"| {r['rule']} | {r['grid_id']} | {'yes' if r['is_default'] else ''} | "
                     f"{_fmt(r['bp_precision'])} | {_fmt(r['bp_recall'])} | "
                     f"{_fmt(r['precision'])} | {_fmt(r['recall'])} | "
                     f"{_fmt(r['pre_bp_precision'])} | {_fmt(r['pre_bp_recall'])} | "
                     f"{r['class_bp_precision']} | {'yes' if r['qualifies'] else 'no'} | "
                     f"{r['fail_reason']} |")
    lines += ["", "## Default parameters per relation class x dose (all strata)", "",
              "| rule | class | dose | chimeras | planted | bp-prec | bp-rec | genuine bp lost | "
              "contaminant bp left | baseline bp removed | MINORITY_ANCHOR | IDENTITY_CONFLICT | "
              "FLOOR |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for c in cells:
        if not c["is_default"] or c["stratum"] != "all" or c["dose"] == "all":
            continue
        lines.append(f"| {c['rule']} | {c['relation']} | {c['dose']} | {c['n_chimeras']} | "
                     f"{c['n_planted']} | {_fmt(c['bp_precision'])} | {_fmt(c['bp_recall'])} | "
                     f"{c['genuine_bp_lost']} | {c['contaminant_bp_left']} | "
                     f"{c['baseline_removed_bp']} | {c['guard_MINORITY_ANCHOR']} | "
                     f"{c['guard_IDENTITY_CONFLICT']} | {c['guard_FLOOR']} |")
    lines += ["", "Full tables: cells.tsv (every rule x grid point x class x dose x AF stratum), "
                  "pooled.tsv, baseline.tsv, criterion.json.", ""]
    return "\n".join(lines)


def chimera_rows(chims):
    """CHIMERA_COLUMNS rows: the recipient's anchor (the stratum) beside the chimera's own."""
    rows = []
    for ch in chims:
        e, m = ch["entry"], ch["meta"]
        donor = [L for o, L in ch["truth"].values() if o == "donor"]
        rows.append({"chimera": ch["chimera"], "sample": ch["sample"],
                     "recipient": e["recipient"], "donor": e["donor"],
                     "relation": e["relation"], "dose_target": e["dose_target"],
                     "dose_realized": e["dose_realized"], "n_planted": len(donor),
                     "planted_bp": sum(donor), "af_stratum": m.get("af_stratum"),
                     "recipient_tier": m.get("recipient_tier"),
                     "recipient_anchor_gid": m.get("recipient_anchor_gid"),
                     "recipient_af_query": m.get("recipient_af_query"),
                     "chimera_tier": m.get("tier"), "chimera_anchor_gid": m.get("anchor_gid"),
                     "chimera_af_query": m.get("anchor_af_query"),
                     "chimera_af_stratum": m.get("chimera_af_stratum"),
                     "reanchored": m.get("reanchored"),
                     "minority_anchor_avoided": m.get("minority_anchor_avoided")})
    return rows


def coverage(work, samples, chims):
    """Manifest chimeras vs chimeras with evidence, per sample, with the doses make_chimeras
    skipped counted by reason (shortfall, off_target, duplicate)."""
    have = collections.defaultdict(set)
    for ch in chims:
        have[ch["sample"]].add(ch["chimera"])
    out = {}
    for s in samples:
        man = P.load_manifest(work, s) or {"chimeras": {}, "skipped": {}}
        missing = sorted(set(man["chimeras"]) - have[s])
        skipped = collections.Counter(e.get("reason") or "unknown"
                                      for e in (man.get("skipped") or {}).values())
        out[s] = {"manifest": len(man["chimeras"]), "scored": len(have[s]),
                  "skipped": dict(sorted(skipped.items())), "missing": missing}
    return out


def run(work, samples, out=None, panel_summary=None, allow_partial=False, scope="chimera"):
    out = P.guard_work(out or os.path.join(os.path.abspath(work),
                                           "score" if scope == "chimera" else f"score_{scope}"))
    chims = []
    for s in samples:
        chims += load_sample(work, s, scope)
    if not chims:
        raise SystemExit("no evidence to score")
    cov = coverage(work, samples, chims)
    n_missing = sum(len(v["missing"]) for v in cov.values())
    if n_missing and not allow_partial:
        raise SystemExit(f"{n_missing} manifest chimeras have no evidence "
                         f"({ {s: len(v['missing']) for s, v in cov.items() if v['missing']} }); "
                         f"finish the evidence stage or pass --allow-partial")
    cells, pooled, base = score(chims)
    decision = choose(pooled)
    C.write_tsv(os.path.join(out, "cells.tsv"), cells, CELL_COLUMNS)
    C.write_tsv(os.path.join(out, "pooled.tsv"), pooled, POOLED_COLUMNS)
    C.write_tsv(os.path.join(out, "baseline.tsv"), base, BASELINE_COLUMNS)
    C.write_tsv(os.path.join(out, "chimeras.tsv"), chimera_rows(chims), CHIMERA_COLUMNS)
    panel = None
    if panel_summary and os.path.exists(panel_summary):
        panel = C.read_json(panel_summary)
    C.write_json(os.path.join(out, "criterion.json"), {
        "decision": decision, "samples": list(samples), "scope": scope,
        "n_chimeras": len(chims),
        "coverage": cov, "partial": bool(n_missing),
        "criterion": {"pooled_min_bp_precision": POOLED_MIN_PRECISION,
                      "class_min_bp_precision": CLASS_MIN_PRECISION,
                      "class_min_planted_contigs": MIN_CLASS_CONTIGS, "eligible": ELIGIBLE},
        "grid": GRID, "panel_arm": panel, "created": C.now_ct(), "code": C.code_provenance()})
    with C.atomic_open(os.path.join(out, "REPORT.md")) as fh:
        fh.write(report_md(decision, pooled, cells, panel, samples, cov))
    ch = decision["chosen"]
    C.log(f"criterion: {decision['mode']} -> "
          f"{(ch or {}).get('rule')} {(ch or {}).get('grid_id')} "
          f"(bp-precision {_fmt((ch or {}).get('bp_precision'))}, "
          f"bp-recall {_fmt((ch or {}).get('bp_recall'))})", "planted")
    return decision


# ------------------------------------------------------------------- scope comparison
DELTA_COLUMNS = ("rule", "dose", "origin", "chimera_scope", "sample_scope", "comp_role_sample",
                 "n_contigs", "bp")


def compare_scopes(work, samples, out=None):
    """Chimeras with evidence under both panel scopes: contig decision changes per rule at the
    production defaults, and the pooled metrics + criterion under each scope (same chimeras).
    -> summary dict; writes deltas.tsv, pooled_<scope>.tsv and scope_compare.json to out."""
    out = P.guard_work(out or os.path.join(os.path.abspath(work), "scope_compare"))
    by = {}
    for scope in P.SCOPES:
        by[scope] = {ch["chimera"]: ch for s in samples for ch in load_sample(work, s, scope)}
    both = sorted(set(by["chimera"]) & set(by["sample"]))
    if not both:
        raise SystemExit("no chimera has evidence under both scopes")
    deltas = collections.Counter()
    for cid in both:
        a, b = by["chimera"][cid], by["sample"][cid]
        dose = "0" if a["entry"]["dose_target"] == 0 else ">0"
        for rule in RULE_ORDER:
            da, _ = decide_chimera(a, rule, None)
            db, _ = decide_chimera(b, rule, None)
            role = {r["contig"]: r.get("comp_role") or "" for r in b["rows"]}
            for contig, d1 in da.items():
                d2 = db[contig]
                if d1 != d2:
                    origin, L = a["truth"][contig]
                    k = (rule, dose, origin, d1, d2, role[contig])
                    deltas[k + ("n",)] += 1
                    deltas[k + ("bp",)] += L
    rows = sorted({k[:6] for k in deltas})
    delta_rows = [dict(zip(DELTA_COLUMNS[:6], k), n_contigs=deltas[k + ("n",)],
                       bp=deltas[k + ("bp",)]) for k in rows]
    C.write_tsv(os.path.join(out, "deltas.tsv"), delta_rows, DELTA_COLUMNS)
    summary = {"samples": list(samples), "n_chimeras": len(both), "created": C.now_ct(),
               "contigs_changed": {r: sum(v["n_contigs"] for v in delta_rows if v["rule"] == r)
                                   for r in RULE_ORDER},
               "recipient_removals_changed": {
                   r: sum(v["n_contigs"] for v in delta_rows if v["rule"] == r
                          and v["origin"] == "recipient"
                          and (is_removed(v["chimera_scope"]) or is_removed(v["sample_scope"])))
                   for r in RULE_ORDER},
               "scopes": {}}
    for scope in P.SCOPES:
        chims = [by[scope][c] for c in both]
        _, pooled, _ = score(chims)
        C.write_tsv(os.path.join(out, f"pooled_{scope}.tsv"), pooled, POOLED_COLUMNS)
        d = choose(pooled)
        dflt = {r["rule"]: {k: r[k] for k in ("bp_precision", "bp_recall", "qualifies")}
                for r in pooled if r["is_default"]}
        summary["scopes"][scope] = {
            "decision_mode": d["mode"],
            "chosen": {k: (d["chosen"] or {}).get(k) for k in ("rule", "grid_id", "params",
                                                               "bp_precision", "bp_recall")},
            "defaults": dflt}
    summary["same_choice"] = (summary["scopes"]["chimera"]["chosen"]["grid_id"]
                              == summary["scopes"]["sample"]["chosen"]["grid_id"])
    C.write_json(os.path.join(out, "scope_compare.json"), summary)
    C.log(f"scope compare over {len(both)} chimeras: contigs changed {summary['contigs_changed']}"
          f"; same criterion choice {summary['same_choice']}", "planted")
    return summary


# ------------------------------------------------------------------------ fidelity gate
FIDELITY_REPORT_FLAGS = ("all_cells_equal", "all_decisions_equal")      # report.json (fidelity)
FIDELITY_COMPARE_FLAGS = ("evidence_cells_equal", "decisions_equal")    # compare.json


def _is_true(obj, key):
    return isinstance(obj, dict) and obj.get(key) is True


def check_fidelity(work, sample, chimeras=None, scopes=P.SCOPES):
    """The fidelity gate of one sample (DESIGN 6): in each scope, report.json (run_planted
    fidelity) and compare.json (fidelity-compare) in run_planted.fidelity_dir must exist, be
    readable JSON objects of that scope and sample and cover exactly `chimeras` (when given;
    else at least one chimera). report.json's all_cells_equal and all_decisions_equal must be
    true for the report and for every chimera in it; compare.json's evidence_cells_equal and
    decisions_equal must be true for every chimera, each with a direct audit under every rule of
    contig_audit.RULES. -> problems, each naming the report and the flag (empty: the gate
    passes)."""
    from mag_pipeline.validation.planted import run_planted as RP      # heavy: only here
    want = sorted(set(chimeras)) if chimeras is not None else None
    problems = []
    for scope in scopes:
        fdir = RP.fidelity_dir(work, sample, scope)
        for name, flags in (("report.json", FIDELITY_REPORT_FLAGS),
                            ("compare.json", FIDELITY_COMPARE_FLAGS)):
            path = os.path.join(fdir, name)
            if not os.path.exists(path):
                problems.append(f"{path}: missing (run `run_planted fidelity` and "
                                f"`fidelity-compare` --sample {sample} --scope {scope})")
                continue
            try:
                rep = C.read_json(path)
            except (OSError, ValueError) as err:          # truncated, not JSON, not a file
                problems.append(f"{path}: unreadable ({err})")
                continue
            if not isinstance(rep, dict) or not isinstance(rep.get("chimeras") or {}, dict):
                problems.append(f"{path}: unreadable (not a {name} object with a 'chimeras' "
                                f"object)")
                continue
            for field, value in (("scope", scope), ("sample", sample)):
                if rep.get(field) != value:
                    problems.append(f"{path}: {field} is {rep.get(field)!r}, not {value!r}")
            got = rep.get("chimeras") or {}
            if want is None:
                check = sorted(got)
                if not check:
                    problems.append(f"{path}: holds no chimera")
            else:
                check = [c for c in want if c in got]
                lack, extra = sorted(set(want) - set(got)), sorted(set(got) - set(want))
                if lack or extra:
                    problems.append(f"{path}: covers other chimeras than requested (missing "
                                    f"{lack}, extra {extra})")
            for flag in flags:
                bad = [c for c in check if not _is_true(got.get(c), flag)]
                if bad:
                    problems.append(f"{path}: {flag} is not true for {len(bad)} of "
                                    f"{len(check)} chimeras: {', '.join(bad)}")
                elif name == "report.json" and rep.get(flag) is not True:
                    problems.append(f"{path}: {flag} is {rep.get(flag)!r}")
            if name == "compare.json":
                for c in check:
                    rules = got[c].get("rules") if isinstance(got[c], dict) else None
                    rules = rules if isinstance(rules, dict) else {}
                    absent = sorted(r for r in A.RULES if rules.get(r) is None)
                    if absent:
                        problems.append(f"{path}: {c} has no direct audit for rule(s) "
                                        f"{', '.join(absent)}")
    return problems


def fidelity_gate(work, samples, chimeras=None):
    """check_fidelity of every sample, each with its own chimeras of `chimeras` (by id).
    SystemExit naming every failing report and flag; else a log line. -> [] (no problem)."""
    problems = []
    if chimeras is not None:
        stray = sorted(c for c in chimeras if P.sample_of(c) not in samples)
        if stray:
            problems.append(f"--chimeras of no sample in --samples: {', '.join(stray)}")
    for s in samples:
        want = None
        if chimeras is not None:
            want = [c for c in chimeras if P.sample_of(c) == s]
            if not want:
                problems.append(f"{s}: none of --chimeras belongs to it")
                continue
        problems += check_fidelity(work, s, want)
    if problems:
        raise SystemExit("fidelity gate FAILED (batched evidence vs audit_iteration, DESIGN 6):\n"
                         + "\n".join(f"  {p}" for p in problems))
    C.log(f"fidelity gate passed for {', '.join(samples)}: report.json and compare.json of "
          f"scopes {', '.join(P.SCOPES)} show equal cells and decisions", "planted")
    return problems


# ------------------------------------------------------------------- fidelity genomes
FIDELITY_GENOMES_REPORT = "fidelity_genomes.json"   # in work/<S>/: --fidelity-genomes' report
FIDELITY_FETCH_BACKOFF_S = 20                       # as prefetch-refs: 20 s, 40 s, ... between
#                                                     fetch attempts


def fidelity_source_genomes(work, sample, chimeras):
    """The source genomes whose features (refs.ensure_genome: the pipeline's genome cache) the
    fidelity mini runs of `chimeras` build from: run_planted.fidelity runs synth.run_step1 on
    every MAG of a mini run (each bin of the per-sample step 1 but the chimera's recipient and
    donor, plus the chimera), and synth.build builds each from its own references (the bins'
    from the per-sample step 1, the chimera's from its step-1 record in the canonical hit order,
    run_planted.load_chimera_step1, as fidelity serves them).
    -> ({genome: [MAGs and chimeras built from it]}, [chimeras without a current step-1
    record: their own references are not known yet])."""
    from mag_pipeline import synth as S
    from mag_pipeline.validation.planted import run_planted as RP      # heavy: only here
    man = P.load_manifest(work, sample)
    if not man:
        raise FileNotFoundError(f"{sample}: no chimera manifest in {os.path.abspath(work)} "
                                f"(run make_chimeras)")
    s1 = RP.load_sample_step1(work, sample)
    need, no_step1 = collections.defaultdict(set), []
    for cid in chimeras:
        e = man["chimeras"].get(cid)
        if e is None:
            raise ValueError(f"{cid}: not in {sample}'s chimera manifest")
        for m, rec in s1["selection"].items():
            if m not in (e["recipient"], e["donor"]):
                for g in S.own_refs(rec):
                    need[g].add(m)
        if RP.step1_fresh(work, sample, e):
            for g in S.own_refs(RP.load_chimera_step1(work, sample, cid)["selection"]):
                need[g].add(cid)
        else:
            no_step1.append(cid)
    return {g: sorted(v) for g, v in sorted(need.items())}, sorted(no_step1)


def fetch_fidelity_genomes(work, sample, chimeras, *, retries=3, workers=4,
                           backoff=FIDELITY_FETCH_BACKOFF_S, sleep=None, out=None):
    """Put the features of every source genome of the fidelity mini runs of `chimeras`
    (fidelity_source_genomes) in the pipeline's genome cache: refs.ensure_genomes (a link to
    the shared cache or a BV-BRC fetch) on those not there, up to `retries` attempts (0: report
    only), waiting backoff * i seconds before attempt i + 1. Writes the report {counts, needed
    (genome: what is built from it), present, fetched, missing, errors, chimeras_without_step1,
    attempts} to `out` (default work/<S>/fidelity_genomes.json). -> the report; `missing` (the
    genomes still without features) makes main exit 2."""
    import time
    from mag_pipeline import refs as R
    sleep = sleep or time.sleep
    need, no_step1 = fidelity_source_genomes(work, sample, chimeras)

    def have(g):
        return os.path.exists(R.genome_path(g))
    present = sorted(g for g in need if have(g))
    missing = sorted(set(need) - set(present))
    fetched, attempts, errors = [], [], {}
    for i in range(max(0, retries)):
        if not missing:
            break
        if i:
            sleep(backoff * i)
        got = R.ensure_genomes(missing, workers=workers)
        now = sorted(g for g in missing if "error" not in (got.get(g) or {"error": None})
                     and have(g))
        errors = {g: (got.get(g) or {}).get("error") or "no cache file after refs.ensure_genome"
                  for g in missing if g not in now}
        attempts.append({"attempt": i + 1, "tried": len(missing), "fetched": len(now),
                         "at": C.now_ct()})
        fetched += now
        missing = sorted(set(missing) - set(now))
    rep = {"sample": sample, "chimeras": sorted(chimeras), "retries": retries,
           "cache": os.path.dirname(R.genome_path("0")),
           "counts": {"needed": len(need), "present": len(present), "fetched": len(fetched),
                      "missing": len(missing), "chimeras_without_step1": len(no_step1)},
           "needed": need, "present": present, "fetched": sorted(fetched), "missing": missing,
           "errors": {g: errors.get(g, "not fetched (report only)") for g in missing},
           "chimeras_without_step1": no_step1, "attempts": attempts, "created": C.now_ct()}
    out = out or P.sdir(work, sample, FIDELITY_GENOMES_REPORT)
    C.write_json(P.checked(out), rep)
    C.log(f"fidelity genomes of {sample} ({len(chimeras)} chimeras): {len(need)} source genomes, "
          f"{len(present)} in the genome cache, {len(fetched)} fetched, {len(missing)} still "
          f"without features; {len(no_step1)} chimeras without a current step-1 record -> {out}",
          "planted")
    for g in missing:
        C.log(f"  {g}: {rep['errors'][g]}; built from it: {', '.join(need[g])}", "planted")
    return rep


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", default=P.WORK_DEFAULT)
    ap.add_argument("--samples", nargs="+", default=list(P.SAMPLES))
    ap.add_argument("--out")
    ap.add_argument("--scope", choices=P.SCOPES, default="chimera",
                    help="panel scope of the evidence to score (default chimera)")
    ap.add_argument("--panel-summary", help="panel arm summary JSON (precision per rule)")
    ap.add_argument("--allow-partial", action="store_true",
                    help="score although some manifest chimeras have no evidence yet")
    ap.add_argument("--compare-scopes", action="store_true",
                    help="compare the chimera- and sample-scope evidence instead of scoring")
    ap.add_argument("--check-fidelity", action="store_true",
                    help="instead of scoring: the fidelity gate of --samples (both scopes' "
                         "report.json and compare.json; exit 1 naming each failing report "
                         "and flag)")
    ap.add_argument("--fidelity-genomes", action="store_true",
                    help="instead of scoring: put the genome features the fidelity mini runs "
                         "of --chimeras (of the one sample in --samples) build from in the "
                         "genome cache (BV-BRC, retried); report to --out; exit 2 when any "
                         "is still missing")
    ap.add_argument("--chimeras", nargs="+",
                    help="with --check-fidelity or --fidelity-genomes: the chimeras of the "
                         "fidelity stage")
    ap.add_argument("--retries", type=int, default=3,
                    help="with --fidelity-genomes: fetch attempts (0: report only)")
    ap.add_argument("--workers", type=int, default=4, help="with --fidelity-genomes")
    a = ap.parse_args(argv)
    if sum((a.check_fidelity, a.compare_scopes, a.fidelity_genomes)) > 1:
        ap.error("--check-fidelity, --compare-scopes and --fidelity-genomes are separate runs")
    if a.chimeras and not (a.check_fidelity or a.fidelity_genomes):
        ap.error("--chimeras goes with --check-fidelity or --fidelity-genomes")
    if a.fidelity_genomes:
        if len(a.samples) != 1 or not a.chimeras:
            ap.error("--fidelity-genomes takes one sample (--samples S) and its --chimeras")
        stray = sorted(c for c in a.chimeras if P.sample_of(c) != a.samples[0])
        if stray:
            ap.error(f"--chimeras of another sample than {a.samples[0]}: {', '.join(stray)}")
        rep = fetch_fidelity_genomes(a.work, a.samples[0], a.chimeras, retries=a.retries,
                                     workers=a.workers, out=a.out)
        if rep["missing"]:
            raise SystemExit(2)
    elif a.check_fidelity:
        fidelity_gate(a.work, a.samples, a.chimeras)
    elif a.compare_scopes:
        compare_scopes(a.work, a.samples, a.out)
    else:
        run(a.work, a.samples, a.out, a.panel_summary, a.allow_partial, a.scope)


if __name__ == "__main__":
    main()
