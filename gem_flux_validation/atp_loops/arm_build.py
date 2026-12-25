#!/usr/bin/env python
"""Rebuild panel-10k truth models under a patched gapfiller and/or patched templates.

Arms (everything else is the panel's p10k_build.build_unit, unchanged):
  A0  c2e31a0 + templates 21a8084            the panel's own pins (identity check)
  A1  c2e31a0 + ModelSEEDpy 311f720 only     the prefilter may no longer block the ATP test's objective
  A2  c2e31a0 + template patch T             template_patch.py, gapfiller unchanged
  A3  A1 + T
  A5  ModelSEEDpy 311f720 as a whole + templates 21a8084   (moving the pin forward)
  A7  A1 + resolve_patch.py                                (fix 2: the re-solve after a failed re-test is checked)
  A8  A7 + a 1e-6 tolerance on the ATP caps                (fix 3: no runaway blocking on ties)
  A9  c2e31a0 + only the 14 direction edits of the template PR (ModelSEEDTemplates-loops14 = 21a8084 + 14)
  A10 A8 + the same 14 edits
  A11 A9 + the nine of the follow-up PR (ModelSEEDTemplates-loops23 = loops14 + eight; rxn08167 is already in 21a8084)
  A12 A10 + the same nine
  A13 A11 + rxn00145, the L-lactate twin of rxn00146 (ModelSEEDTemplates-loops24; not proposed, a question for Andrew)
  A6  A1's gapfiller + templates 2294299                   (without the five-reaction fix 21a8084)
Each record also keeps every prefilter call: directions offered and blocked, split into gapfill
candidates and draft reactions, and the draft directions the gapfiller closed only in its own copy.
Resumable. Output data/arms/<arm>/<unit>.json (+ .json.gz model)."""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
import gf_core as G  # noqa: E402

ARM = os.environ.get("ATPL_ARM", "A0")
MSP = {"A0": "ModelSEEDpy-c2e31a0", "A2": "ModelSEEDpy-c2e31a0", "A9": "ModelSEEDpy-c2e31a0", "A11": "ModelSEEDpy-c2e31a0", "A13": "ModelSEEDpy-c2e31a0", "A5": "ModelSEEDpy-311f720"}.get(ARM, "ModelSEEDpy-c2e31a0-gfcand")
TPL = {"A2": "ModelSEEDTemplates-looppatch", "A3": "ModelSEEDTemplates-looppatch",
       "A6": "ModelSEEDTemplates-main2294299", "A9": "ModelSEEDTemplates-loops14", "A10": "ModelSEEDTemplates-loops14",
       "A11": "ModelSEEDTemplates-loops23", "A12": "ModelSEEDTemplates-loops23", "A13": "ModelSEEDTemplates-loops24"}.get(ARM, "ModelSEEDTemplates-c12run")
G.PINS["modelseedpy"] = os.path.join(G.DOCS, MSP)
G.PINS["templates"] = os.path.join(G.DOCS, TPL, "templates", "v7.0") + "/"
import p10k_build as B  # noqa: E402

_orig_gapfill = G.gapfill


def gapfill_logged(base, tmpl_key, tests, gf_ms):
    from modelseedpy.core.msmodelutl import MSModelUtil
    from modelseedpy import MSGapfill
    calls, held = [], {}
    base_ids = {r.id for r in base.reactions}
    orig, oinit = MSModelUtil.reaction_expansion_test, MSGapfill.__init__

    def wrapped(self, rl, cl, *a, **k):
        n = len(rl)
        res = orig(self, rl, cl, *a, **k)
        calls.append({"offered": n, "change": any(c.get("change") for c in cl),
                      "blocked": None if res is None else
                      [[x[0].id, x[1], "draft" if x[0].id in base_ids else "cand"] for x in res]})
        return res

    def init(self, *a, **k):
        oinit(self, *a, **k)
        held["gf"] = self
    MSModelUtil.reaction_expansion_test, MSGapfill.__init__ = wrapped, init
    try:
        mdl, gfb = _orig_gapfill(base, tmpl_key, tests, gf_ms)
    finally:
        MSModelUtil.reaction_expansion_test, MSGapfill.__init__ = orig, oinit
    gfm, diff = held["gf"].gfmodel, []
    for r in mdl.reactions:
        if r.id in gfm.reactions and not r.id.startswith(("EX_", "ATPM")):
            g = gfm.reactions.get_by_id(r.id)
            if r.upper_bound > 0 and g.upper_bound <= 0:
                diff.append([r.id, ">", bool(r.genes)])
            if r.lower_bound < 0 and g.lower_bound >= 0:
                diff.append([r.id, "<", bool(r.genes)])
    gfb["prefilter"] = [{"offered": c["offered"], "change": c["change"],
                         "n_blocked": None if c["blocked"] is None else len(c["blocked"]),
                         "n_draft": None if c["blocked"] is None else sum(x[2] == "draft" for x in c["blocked"]),
                         "atpm": any(x[0].startswith("ATPM") for x in c["blocked"] or []),
                         "draft": [x[:2] for x in (c["blocked"] or []) if x[2] == "draft"],
                         "cand": [x[0] + x[1] for x in (c["blocked"] or []) if x[2] == "cand"][:400]}
                        for c in calls]
    gfb["draft_closed_in_gapfiller_only"] = diff
    gfb["resolve_log"] = held["gf"].gfpkgmgr.getpkg("GapfillingPkg").__dict__.get("resolve_log")
    return mdl, gfb


G.gapfill = gapfill_logged
if ARM in ("A7", "A8", "A10", "A12"):
    import resolve_patch
    resolve_patch.apply()
    if ARM in ("A8", "A10", "A12"):
        resolve_patch.apply_tolerance()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--units", required=True)
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--shard", default="0/1")
    ap.add_argument("--maxtasks", type=int, default=10)
    ap.add_argument("--unitsjson", default=None)
    ap.add_argument("--tag", default="", help="suffix of the output folder")
    a = ap.parse_args()
    G.check_pins()
    out = os.path.join(HERE, "data", "arms", ARM + (a.tag or ""))
    os.makedirs(out, exist_ok=True)
    uj = a.unitsjson or os.path.join(B.OUT, "units_truth.json")
    units = json.load(open(uj))
    i, n = (int(x) for x in a.shard.split("/"))
    todo = [u for k, u in enumerate(open(a.units).read().split()) if k % n == i and not B.done(out, u)]
    print(ARM, MSP, TPL, len(todo), "units", a.workers, "workers", flush=True)
    import multiprocessing as mp
    t0, bad = time.time(), 0
    with mp.get_context("spawn").Pool(a.workers, maxtasksperchild=a.maxtasks) as pool:
        for k, (uid, st, tt, err) in enumerate(pool.imap_unordered(B.build_unit, [(u, units[u], out) for u in todo]), 1):
            bad += st != "ok"
            if k % 25 == 0 or st != "ok" or k == len(todo):
                print(time.strftime("%H:%M:%S"), f"{k}/{len(todo)} {uid} {st} {tt}s err={bad} eta={(time.time()-t0)/k*(len(todo)-k)/60:.0f}m", err[:300], flush=True)


if __name__ == "__main__":
    main()
