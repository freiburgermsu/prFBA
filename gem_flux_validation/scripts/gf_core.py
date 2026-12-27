#!/usr/bin/env python
"""Core of the GEM flux validation: the TRUE genome and the probabilistic genome prFBA builds
for the same organism (from a 16S amplicon or a synthetic MAG) are reconstructed into ModelSEED
GEMs by ONE procedure, and the two models are compared on media panels.

What is held fixed, so the only live variable is gene content (the set of RAST function
strings the model is built from):

  * Genome -> MSGenome: one feature per distinct BV-BRC PATRIC function string of the genome
    set (the production merge's key, codiffusion LocalGenomeConverter.create_synthetic_genome),
    the string as its RAST ontology term, unsplit (production default, CODIF_SPLIT_RAST=0).
    Source genome dicts come from build_synthetic_genomes.build_genome (PATRIC only).
  * Draft: production's rule (codiffusion build_prfba_community_models._build_one):
    MSBuilder(genome, template, name=id).build_base_model(id, "0",
    allow_all_non_grp_reactions=True, annotate_with_rast=False) + ATPM.
  * Template: a pure function of the SOURCE genome's true lineage (phenotype_arm.template_for:
    archaea / gram-positive phyla / gram-negative), identical for every arm of one organism.
  * ATP correction and gapfilling: the A-C13 phenotype pass's inlined build_and_gapfill
    (phenotype_fold.gapfill_block): MSATPCorrection against Core-V6 on the 54 ModelSEED ATP
    media -> determine/apply growth media -> expand to genome scale -> build_tests ->
    MSGapfill on the gapfill medium -> integrate solution + the gapfiller's reversals.
  * Pins: ModelSEEDpy c2e31a0 (clone, via PYTHONPATH), ModelSEEDTemplates 21a8084 (c12run),
    ModelSEEDDatabase e8446e3e; Gurobi, one thread per worker.

Gapfilling and ATP correction have no GPU path, and the batched GPU LP solver did not converge
on these models (DESIGN.md, Compute), so all of this runs on Gurobi on CPU.
"""
import hashlib
import json
import math
import os
import re
import sys
import time

# GF_DOCS relocates the tree (another host's copy of ~/Documents: prFBA, the three pins); unset on FM
DOCS = os.environ.get("GF_DOCS", "/home/freiburger/Documents")
REPO = os.path.join(DOCS, "prFBA")
PINS = {
    "modelseedpy": os.path.join(DOCS, "ModelSEEDpy-c2e31a0"),
    "modelseedpy_commit": "c2e31a0",
    "templates": os.path.join(DOCS, "ModelSEEDTemplates-c12run", "templates", "v7.0") + "/",
    "templates_commit": "21a8084",
    "msd": os.path.join(DOCS, "ModelSEEDDatabase-e8446e3e"),
    "msd_commit": "e8446e3e",
}
GENOME_CACHE = os.path.join(REPO, "bvbrc_cache", "kbase_genome_cache")
KB_MEDIA = os.path.join(PINS["msd"], "Media", "media_list_with_meta.txt")
KB_COMPLETE_CPD = os.path.join(PINS["msd"], "Media", "KBaseMedia.cpd")
ATP_MEDIAS = os.path.join(PINS["modelseedpy"], "modelseedpy", "data", "atp_medias.tsv")
GLUCOSE_MEDIUM = "Carbon-D-Glucose"          # KBase glucose minimal (custom, Minimal=0)
GROWTH_THRESH = 1e-5
ATP_THRESH = 1e-6
BIOLOG_PREFIXES = ("Carbon-", "Nitrogen-", "Phosphate-", "Sulfate-")

for p in (REPO,
          os.path.join(REPO, "region_validation", "shared_reference", "scripts"),
          os.path.join(REPO, "region_validation", "picrust2_comparison", "scripts")):
    if p not in sys.path:
        sys.path.insert(0, p)

_W = {"ready": False}


# ----------------------------------------------------------------------------- setup
def check_pins():
    import modelseedpy
    f = os.path.realpath(modelseedpy.__file__)
    if not f.startswith(os.path.realpath(PINS["modelseedpy"])):
        raise SystemExit(f"modelseedpy imported from {f}, not the pinned clone "
                         f"{PINS['modelseedpy']} (set PYTHONPATH)")
    return f


def git_head(path):
    import subprocess
    try:
        return subprocess.run(["git", "-C", path, "rev-parse", "--short", "HEAD"],
                              capture_output=True, text=True, timeout=20).stdout.strip()
    except Exception:
        return ""


def worker_init():
    """Per process: biochemistry, templates, Gurobi one thread, quiet logs."""
    if _W["ready"]:
        return
    check_pins()
    import phenotype_fold as PF
    PF.worker_init(PINS["msd"], True, PINS["templates"], integrate_reversals=True)
    import phenotype_arm as pa
    pa.KB_MEDIA = KB_MEDIA
    pa.KB_COMPLETE_CPD = KB_COMPLETE_CPD
    pa.ATP_MEDIAS = ATP_MEDIAS
    for k in ("gramneg", "grampos", "archaea", "core"):
        pa.load_template(k)
    _W.update(ready=True, pa=pa, PF=PF,
              atp_panel=pa.load_atp_media_panel(ATP_MEDIAS),
              biolog={pre: pa.load_kbase_media(KB_MEDIA, prefix=pre, minimal_only=True)
                      for pre in BIOLOG_PREFIXES},
              glucose=load_named_medium(GLUCOSE_MEDIUM))


def load_named_medium(name):
    """One medium of media_list_with_meta.txt by exact name -> ({cpd: (lb, ub)}, MSMedia)."""
    from modelseedpy.core.msmedia import MSMedia
    with open(KB_MEDIA) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f and f[0] == name:
                cpds = {}
                for tok in f[5:]:
                    p = tok.split(";")
                    if len(p) >= 3 and p[0]:
                        # KBase minFlux;maxFlux (positive = uptake) -> cobra (-max, -min)
                        cpds[p[0]] = (-float(p[2]), -float(p[1]))
                ms = MSMedia.from_dict(dict(cpds))      # tuple -> MediaCompound(lb, ub)
                ms.id = name
                return cpds, ms
    raise KeyError(name)


def gapfill_medium(name):
    pa = _W["pa"]
    if name == "complete":
        ms, cpds = pa.complete_media()
        return ms, cpds
    if name == "glucose":
        cpds, ms = _W["glucose"]
        return ms, cpds
    raise KeyError(name)


# ----------------------------------------------------------------------------- genomes
def safe_id(*parts):
    return re.sub(r"[^A-Za-z0-9]+", "_", "_".join(str(p) for p in parts))


def source_genome(gid):
    """BV-BRC PATRIC genome dict (cache or fetch-and-cache, build_synthetic_genomes rule)."""
    import build_synthetic_genomes as BSG
    return BSG.build_genome(str(gid), GENOME_CACHE, "fast")


def function_set(genome_dict):
    out = set()
    for ft in genome_dict.get("features", []):
        for fn in ft.get("functions") or []:
            if fn:
                out.add(fn)
    return out


def kn_weights(gids, fsets):
    """The production merge: one feature per distinct function string over the genome set,
    weight k/n (number of genomes carrying it / number of genomes)."""
    from collections import Counter
    c = Counter()
    for g in gids:
        c.update(fsets[g])
    n = len(gids)
    return {f: v / n for f, v in c.items()}


def msgenome(label, fn_weights):
    """MSGenome with one MSFeature per function (RAST term = the function string, unsplit,
    as codiffusion's GenomeLoader.get_msgenome does with CODIF_SPLIT_RAST off)."""
    from modelseedpy.core.msgenome import MSGenome, MSFeature
    g = MSGenome()
    g.id = label
    feats, probs = [], {}
    base = safe_id(label)
    for i, fn in enumerate(sorted(fn_weights)):
        fid = f"{base}_{i}"
        f = MSFeature(fid, "", description=fn)
        f.add_ontology_term("RAST", fn)
        feats.append(f)
        probs[fid] = float(fn_weights[fn])
    g.add_features(feats)
    return g, probs


def fn_digest(fns):
    h = hashlib.sha256()
    for f in sorted(fns):
        h.update(f.encode())
        h.update(b"\n")
    return h.hexdigest()[:16]


# ----------------------------------------------------------------------------- build
def rxn_sets(model):
    core = {r.id for r in model.reactions if r.id.startswith("rxn")}
    gpr = {r.id for r in model.reactions if r.id.startswith("rxn") and r.genes}
    return core, gpr


def build_draft(fn_weights, tmpl_key, model_id):
    from modelseedpy.core.msbuilder import MSBuilder
    pa = _W["pa"]
    tmpl = pa.load_template(tmpl_key)[0]
    g, probs = msgenome(model_id, fn_weights)
    base = MSBuilder(g, tmpl, name=model_id).build_base_model(
        model_id, "0", allow_all_non_grp_reactions=True, annotate_with_rast=False)
    MSBuilder.add_atpm(base)
    return base, probs


def atp_correct(base, tmpl_key):
    """MSATPCorrection exactly as gapfill_block runs it (as_shipped pipeline). Returns the
    core ATP vector (pre-gapfill, core-restricted draft; == phenotype_arm.core_atp_vector),
    the selected media and the tests. Mutates base (ATP gapfilling + genome-scale expansion)."""
    from modelseedpy.core.msatpcorrection import MSATPCorrection, load_default_medias
    pa = _W["pa"]
    core_t = pa.load_template("core")[0]
    atpc = MSATPCorrection(base, core_t, load_default_medias(), compartment="c0",
                           atp_hydrolysis_id="ATPM_c0", load_default_medias=False)
    media_eval = atpc.evaluate_growth_media()
    atpc.determine_growth_media()
    atpc.apply_growth_media_gapfilling()
    atpc.expand_model_to_genome_scale()
    tests = atpc.build_tests()
    core_vec = {k: (0.0 if (v is None or v != v) else float(v)) for k, v in media_eval.items()}
    n_atp_gf = 0
    for md, st in (atpc.media_gapfill_stats or {}).items():
        if md in (atpc.selected_media or []) and st:
            n_atp_gf += len(st.get("new") or {}) + len(st.get("reversed") or {})
    return core_vec, [md.id for md in (atpc.selected_media or [])], tests, n_atp_gf


def gapfill(base, tmpl_key, tests, gf_ms):
    """MSGapfill on the gapfill medium + integration + reversals (gapfill_block's code), plus
    the solution's auto-sink DM_ reactions (DESIGN.md Amendment 1)."""
    from modelseedpy import MSGapfill
    from modelseedpy.core.msbuilder import MSBuilder
    from modelseedpy.core.msmodel import get_reaction_constraints_from_direction
    pa = _W["pa"]
    tmpl = pa.load_template(tmpl_key)[0]
    gf = MSGapfill(base, default_gapfill_templates=[tmpl], test_conditions=tests,
                   default_target="bio1")
    err = ""
    try:
        res = gf.run_gapfilling(gf_ms)
    except Exception as exc:  # noqa: BLE001
        res, err = None, f"gapfill_exception:{type(exc).__name__}:{str(exc)[:120]}"
    gap_sol, sinks, sol_ex = {}, {}, []
    if res and res.get("new"):
        for rid, d in res["new"].items():
            if rid[:-1] in tmpl.reactions:
                gap_sol[rid[:-1]] = get_reaction_constraints_from_direction(d)
            elif rid.startswith("DM_"):
                # Amendment 1 (DESIGN.md): the gapfiller's auto-sink demand reactions
                # (MSGapfill.auto_sink: byproducts of cofactor synthesis, e.g. cpd02701 from
                # biotin synthase) are not template reactions, so gapfill_block's template
                # filter dropped them; on a minimal medium biomass is then infeasible.
                sinks[rid] = d
            elif rid.startswith("EX_"):
                sol_ex.append(rid)
            else:
                raise RuntimeError(f"gapfill solution reaction {rid} is neither a template "
                                   "reaction, an auto-sink DM_ nor an exchange")
    elif res is None and not err:
        err = "gapfill_infeasible"
    proposed_rev = dict((res or {}).get("reversed") or {})
    mdl = base.copy()
    MSBuilder.integrate_gapfill_solution(tmpl, mdl, gap_sol)
    for rid, d in sorted(sinks.items()):
        if rid not in mdl.reactions:
            mdl.add_reactions([gf.gfmodel.reactions.get_by_id(rid).copy()])
        mdl.reactions.get_by_id(rid).bounds = get_reaction_constraints_from_direction(d)
    missing_ex = [r for r in sol_ex if r not in mdl.reactions]
    if missing_ex:
        raise RuntimeError(f"gapfill exchanges not present after integration: {missing_ex}")
    applied = []
    for rid, d in sorted(proposed_rev.items()):
        if rid in mdl.reactions:
            r = mdl.reactions.get_by_id(rid)
            if d in (">", "="):
                r.upper_bound = max(r.upper_bound, 1000.0)
            if d in ("<", "="):
                r.lower_bound = min(r.lower_bound, -1000.0)
            applied.append(rid)
    return mdl, {"n_new_rxn": len(gap_sol), "new_rxn": sorted(gap_sol),
                 "sinks": sorted(sinks), "n_solution_ex": len(sol_ex),
                 "reversed_applied": applied, "error": err}


# ----------------------------------------------------------------------------- readouts
def growth_on(model, cpds, target="bio1"):
    pa = _W["pa"]
    v = pa.growth_vector(model, {"m": cpds}, target=target, thresh=GROWTH_THRESH)
    return float(v["m"])


def biolog_vectors(model):
    pa = _W["pa"]
    out = {}
    for pre, media in _W["biolog"].items():
        out[pre.rstrip("-")] = {k: round(v, 6) for k, v in
                                pa.growth_vector(model, media, thresh=GROWTH_THRESH).items()}
    return out


def genome_scale_atp(model):
    pa = _W["pa"]
    v = pa.atp_yield_vector(model.copy(), panel=_W["atp_panel"], thresh=ATP_THRESH)
    return {k: round(float(x), 6) for k, x in v.items()}


def pfba_fluxes(model, cpds, frac=1.0):
    """pFBA on one medium -> (growth, {rxn: flux} non-zero, exchange profile)."""
    import cobra
    pa = _W["pa"]
    pa.ensure_exchanges(model, set(cpds))
    with model:
        model.objective = "bio1"
        pa.set_media_bounds(model, cpds)
        g = model.slim_optimize()
        if g is None or g != g or g < GROWTH_THRESH:
            return 0.0, {}, {}
        sol = cobra.flux_analysis.pfba(model, fraction_of_optimum=frac)
        fl = {r: round(float(x), 6) for r, x in sol.fluxes.items() if abs(x) > 1e-7}
    ex = {r[3:]: v for r, v in fl.items() if r.startswith("EX_")}
    return float(g), {r: v for r, v in fl.items() if not r.startswith("EX_")}, ex


def fva_ranges(model, cpds, rxn_ids=None, frac=0.95):
    import cobra
    pa = _W["pa"]
    pa.ensure_exchanges(model, set(cpds))
    with model:
        model.objective = "bio1"
        pa.set_media_bounds(model, cpds)
        g = model.slim_optimize()
        if g is None or g != g or g < GROWTH_THRESH:
            return None
        ids = rxn_ids or [r.id for r in model.reactions]
        ids = [r for r in ids if r in model.reactions]
        df = cobra.flux_analysis.flux_variability_analysis(
            model, reaction_list=ids, fraction_of_optimum=frac, processes=1)
    return {r: (round(float(a), 6), round(float(b), 6))
            for r, a, b in zip(df.index, df["minimum"], df["maximum"])}


def jsafe(x):
    if isinstance(x, float) and (math.isnan(x) or math.isinf(x)):
        return None
    return x
