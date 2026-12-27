"""Shared paths and loaders of the domain-filter validation (2026-12-24).

Read-only on every repository: the filter code comes from the worktree ~/Documents/prFBA-fvdom
(branch fv-domain), the benchmark harness from ~/Documents/prFBA/region_validation/shared_reference
and ~/prfba_funcvote/fv_bench, and nothing here writes outside ~/prfba_funcvote/deploy_fv/validate.

THE FILTER UNDER TEST (select_references.DomainFilter, mode 'species'): per query, count the
distinct NCBI species of its bacterial and of its archaeal hits (unweighted, domain and species
from the NCBI taxdump by the genome's taxid); the domain with more species wins and the other
domain's hits are dropped before selection, vote, pricing and abstention. A tie, no
bacterial/archaeal hit and an empty hit list drop nothing; a hit of a third domain or with an
unknown taxid counts in neither side and is never dropped.
"""
import importlib.util
import json
import os
import sys
import time

HOME = os.path.expanduser("~")
DOCS = os.path.join(HOME, "Documents")
WT = os.path.join(DOCS, "prFBA-fvdom")            # the worktree under test (read-only here)
REPO = os.path.join(DOCS, "prFBA")                # the live tree (read-only)
SR = os.path.join(REPO, "region_validation", "shared_reference")
BD = os.path.join(SR, "data")
CONS = os.path.join(SR, "picrust2_matching_review", "consensus")
FVB = os.path.join(HOME, "prfba_funcvote", "fv_bench")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("DFV_OUT") or os.path.join(HERE, "out")
CODIF = os.path.join(DOCS, "codiffusion_bioreactor")

#: the benchmark's frozen selection knobs (data/fold_plan.json meta.frozen.prfba, select mode
#: 'exact_tie' = the shipped union defaults) -- run_prfba_fold.py base_knobs
KNOB_KEYS = ("t_species", "t_genus", "t_family", "family_floor", "decay_tau")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def module(name, path):
    """Load one file as a module without putting its directory on sys.path."""
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    sys.modules[name] = m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def worktree():
    """select_references (with the filter) and pfunc_estimator from the fv-domain worktree.

    The worktree is put on sys.path FIRST so that select_references' own imports
    (pfunc_strings, function_strings, pfunc_estimator) resolve inside it, not in the live tree.
    """
    if WT not in sys.path:
        sys.path.insert(0, WT)
    import pfunc_estimator as PE
    import select_references as SR_
    assert os.path.dirname(os.path.abspath(SR_.__file__)) == WT, SR_.__file__
    assert os.path.dirname(os.path.abspath(PE.__file__)) == WT, PE.__file__
    return SR_, PE


def frozen_knobs():
    plan = json.load(open(os.path.join(BD, "fold_plan.json")))
    fz = plan["meta"]["frozen"]["prfba"]
    knobs = {k: fz[k] for k in KNOB_KEYS if k in fz}
    assert fz["select_modes"]["exact_tie"] == {}, fz["select_modes"]
    return knobs, fz


def panel_taxids():
    """Every taxid of the benchmark panel (the reference and test genomes of all folds)."""
    plan = json.load(open(os.path.join(BD, "fold_plan.json")))
    return sorted({int(str(g).split(".")[0]) for g in plan["genome_group"]})


def dump(obj, path):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as fh:
        json.dump(obj, fh, indent=1, sort_keys=False)
    os.replace(tmp, path)


DOMAIN_MAP = os.path.join(OUT, "domain_map.json")


def domain_filter(map_path=DOMAIN_MAP, mode="species"):
    """The DomainFilter under test, resolving taxids through the cached taxdump map."""
    SR_, _ = worktree()
    res = SR_.TaxdumpDomains(cache=map_path, log=log)
    return SR_.DomainFilter(mode, resolver=res, log=log)
