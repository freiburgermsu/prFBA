#!/usr/bin/env python
"""Truth models of the corrected panel-10k rebuild built again with other templates: p10k_rebuild.py's builder (ModelSEEDpy-p10kfix, split
function strings) imported unchanged, only the template folder differs. Baseline = data/panel10k_fix/models_split (templates 21a8084).
  T0   ModelSEEDTemplates-c12run  (21a8084; control, must reproduce the baseline)
  T14  ModelSEEDTemplates-loops14 (T0 + the 14 of ModelSEEDTemplates#22)
  T23  ModelSEEDTemplates-loops23 (T14 + the nine follow-up reactions)
  T24  ModelSEEDTemplates-loops24 (T23 + rxn00145, the L-lactate twin; a question for Andrew, not proposed)
  T25  ModelSEEDTemplates-loops25 (T24 + rxn48586 forward-only; a question for Andrew, not proposed)
  TA   ModelSEEDTemplates-loopsA0 (copy of panel-all: every open pull request + the nine)
  TB   ModelSEEDTemplates-loopsA3 (TA + rxn00145, rxn48583, rxn48586 forward-only; a question for Andrew)
  PYTHONPATH=~/Documents/ModelSEEDpy-p10kfix ATPL_ARM=T23 python split_arm.py --units FILE --workers 20     -> data/arms_split/<arm>/ (resumable)"""
import argparse, json, os, sys, time
os.environ["P10K_SPLIT"] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
import p10k_rebuild as PR  # noqa: E402
G, B = PR.G, PR.B
ARM = os.environ["ATPL_ARM"]; TPL = {"T0": "c12run", "T14": "loops14", "T23": "loops23", "T24": "loops24", "T25": "loops25", "TA": "loopsA0", "TB": "loopsA3"}[ARM]
G.PINS["templates"] = os.path.join(G.DOCS, "ModelSEEDTemplates-" + TPL, "templates", "v7.0") + "/"

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--units", required=True); ap.add_argument("--workers", type=int, default=16); a = ap.parse_args()
    G.check_pins(); out = os.path.join(HERE, "data", "arms_split", ARM); os.makedirs(out, exist_ok=True)
    units = json.load(open(os.path.join(PR.RUN, "units_rebuild.json"))); todo = [u for u in open(a.units).read().split() if not B.done(out, u)]
    print(ARM, G.PINS["modelseedpy"], G.PINS["templates"], len(todo), "units", flush=True)
    import multiprocessing as mp
    t, bad = time.time(), 0
    with mp.get_context("spawn").Pool(a.workers, maxtasksperchild=6) as pool:
        for k, (uid, st, tt, err) in enumerate(pool.imap_unordered(B.build_unit, [(u, units[u], out) for u in todo]), 1):
            bad += st != "ok"; print(time.strftime("%H:%M:%S"), f"{k}/{len(todo)} {uid} {st} {tt}s err={bad} eta={(time.time()-t)/k*(len(todo)-k)/60:.0f}m", (err or "")[:200], flush=True)
