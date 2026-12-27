#!/usr/bin/env python
"""The 200-organism comparison (data/main) built again as the panel was (PANEL10K_DESIGN.md, "200-organism comparison"): ModelSEEDpy-p10kfix,
annotations that name several functions split, templates `curated`. The plan, selections, weights, media and readouts are run_models.py's and
data/main's, unchanged; only the model building differs.
  P10K_SPLIT=1 P10K_TEMPLATES=curated PYTHONPATH=~/Documents/ModelSEEDpy-p10kfix python main200_rebuild.py --plan data/main/plan.json \\
      --out data/main_curated --workers 40
MAIN200_RELEASED=1 takes the genomes' function sets from data/panel10k_release (p10k_release.py) instead of the genome cache.
The patches are made at import, so that the spawned workers, which import this file again, have them too."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
assert os.environ.get("P10K_SPLIT") == "1" and os.environ.get("P10K_TEMPLATES") == "curated"
import p10k_rebuild as R  # noqa: E402  (pins, templates, gapfill log, split strings in build_model)
import run_models as RM  # noqa: E402

_weights = RM.arm_weights


def arm_weights(*a):
    """The parts take the weight of their string. Added here, not only in build_model, because run_org maps the weights onto the model's
    genes by their place in the sorted list of functions."""
    return R.with_parts(_weights(*a))


RM.arm_weights = arm_weights
if os.environ.get("MAIN200_RELEASED") == "1":
    import p10k_release
    _sets = p10k_release.main200_sets()
    RM.G.source_genome = lambda g: {"features": [{"functions": _sets[str(g)]}]}

if __name__ == "__main__":
    RM.main()
