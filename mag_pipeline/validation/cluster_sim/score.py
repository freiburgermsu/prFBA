"""Scoring of cluster_sim (README.md section 2: criterion fixed 2026-12-03 14:07 CST, amended
by A1-A6 at 17:33 CST after the pilot and the reviewers' findings on W6b, and by A7 on
2026-12-03 CST, both before any full-run simulation).

Reads only the sim work directory: config.json (criterion, strata, stamped inputs),
sources.tsv, lineages.json, truth/, and the clustering outputs {fragment_clusters.parquet,
clusters.tsv, summary.json} of a clusters directory: run/clusters/ (the pipeline run) by
default, or another one (clusters_dir; the tuning harness scores W/tune/<rule>/<seed>/ this
way, with a summary dict it builds from the stage records). Gene capture goes through the
length study's scorer (score_selection = region_validation's score_genecap.score_one with the
panel PGFam sets; paired_stats with the criterion's B, seed, margin and min_pairs passed
explicitly), so a cluster's consensus is scored exactly as a length-study window and as the V4
arm. The V4 cells and the PGFam panel are read from config.json's stamped paths and their
sha256 checked; a truth-size mismatch refuses unless allow_truth_mismatch. load_context() reads
all of that once (the tuning harness scores 31 runs per design with one context).

Verdicts: a config prepared under criterion version 3 (A7) passes on C1, C2 and C3 over the
gating kinds (read pairs), C4 reported; version 2 (17:33) needed C1-C4; the original criterion
(version 1, as declared at 14:07 with min_pairs 10) is computed beside them. All three are in
score.json ('verdicts'); 'verdict' is the one of the config's version. Only a full design
(design_kind 'full': not a pilot, not a tune design) scored in its own run/clusters/ applies:
its verdict, pass or fail, is appended to VERDICTS.jsonl, and CALIBRATION.json is written only
for a passing run whose config.json, code and rule binding match the pre-registration record
(prereg.py). A pilot or tune design never records a verdict and never writes CALIBRATION.json
(_record_verdict refuses them).
"""
from __future__ import annotations

import collections
import os

import numpy as np

from mag_pipeline import cluster as CL
from mag_pipeline import common as C
from mag_pipeline.validation.cluster_sim import prereg as PR
from mag_pipeline.validation.length_study import scorer as S

HAS_CONSENSUS = ("built", "not_built", "build_failed")
CALIBRATION_FILE = CL.CALIBRATION_FILE
NOT_POP = ("truth_empty", "pgfam_missing")


def load_truth(work, sample):
    """{fragment id as written by cluster.py: source gid}."""
    out = {}
    for r in C.read_tsv(os.path.join(work, "truth", "pairs.tsv.gz")):
        out[f"{sample}__reads{C.SEP}{r['ordinal']}"] = r["src"]
    for r in C.read_tsv(os.path.join(work, "truth", "fragments.tsv")):
        out[r["fragment"]] = r["src"]
    return out


def clustering_metrics(src, lab):
    """ARI, purity, completeness and sklearn's entropy measures of clustered fragments
    (src, lab: equal-length arrays)."""
    from sklearn.metrics import adjusted_rand_score, homogeneity_completeness_v_measure
    src, lab = np.asarray(src), np.asarray(lab)
    n = len(src)
    if n == 0:
        return dict(n=0, ari=None, purity=None, completeness=None, completeness_macro=None,
                    homogeneity=None, completeness_entropy=None, v_measure=None,
                    n_clusters=0, n_sources=0)
    tab = collections.Counter(zip(lab, src))
    by_c, by_s = collections.defaultdict(dict), collections.defaultdict(dict)
    for (c, s), k in tab.items():
        by_c[c][s] = k
        by_s[s][c] = k
    purity = sum(max(d.values()) for d in by_c.values()) / n
    comp = sum(max(d.values()) for d in by_s.values()) / n
    comp_macro = float(np.mean([max(d.values()) / sum(d.values()) for d in by_s.values()]))
    h, c, v = homogeneity_completeness_v_measure(src, lab)
    return dict(n=n, ari=float(adjusted_rand_score(src, lab)), purity=purity, completeness=comp,
                completeness_macro=comp_macro, homogeneity=float(h),
                completeness_entropy=float(c), v_measure=float(v),
                n_clusters=len(by_c), n_sources=len(by_s))


def purity_of(src, lab, keep_clusters):
    src, lab = np.asarray(src), np.asarray(lab)
    m = np.isin(lab, list(keep_clusters))
    if not m.any():
        return None, 0
    tab = collections.Counter(zip(lab[m], src[m]))
    best = collections.defaultdict(int)
    for (c, _s), k in tab.items():
        best[c] = max(best[c], k)
    return sum(best.values()) / int(m.sum()), int(m.sum())


def merged_by_consensus(src, lab, crows):
    """Diagnostic (not gating): clusters whose consensus sets (top_gids) are identical merged
    into one label (the smallest cluster id of the set); clustering_metrics of that labelling
    plus the groups of more than one cluster."""
    key_of = {c: frozenset(g for g in (r["top_gids"] or "").split(";") if g)
              for c, r in crows.items()}
    first = {}
    for c in sorted(key_of):
        if key_of[c]:
            first.setdefault(key_of[c], c)
    to = {c: (first[key_of[c]] if key_of[c] else c) for c in key_of}
    groups = collections.defaultdict(list)
    for c, t in to.items():
        groups[t].append(c)
    dup = {t: sorted(cs) for t, cs in groups.items() if len(cs) > 1}
    merged = np.asarray([to.get(int(x), int(x)) for x in lab], dtype=np.int64)
    met = clustering_metrics(src, merged)
    return dict(n_groups=len(dup), n_clusters_in_groups=sum(len(v) for v in dup.values()),
                groups=[dict(clusters=v, top_gids=crows[v[0]]["top_gids"],
                             n_members=sum(int(crows[c]["n_members"]) for c in v))
                        for _, v in sorted(dup.items())],
                ari=met["ari"], purity=met["purity"], completeness=met["completeness"],
                completeness_macro=met["completeness_macro"], n_clusters=met.get("n_clusters"))


def _selection(row):
    gids = [g for g in (row["top_gids"] or "").split(";") if g]
    return {"selected": [{"genome_id": g} for g in gids], "tier": row["tier"],
            "n_selected": len(gids), "best_identity": None}


# ------------------------------------------------------------------------- building blocks
def cluster_tables(cl):
    """From clustered fragments (DataFrame with src, cluster, length): (n per (src, cluster),
    representative cluster per source = plurality, ties more bp then lower id; majority source
    per cluster = plurality, ties more bp then larger gid; fragments per cluster)."""
    n_cs = collections.Counter(zip(cl.src, cl.cluster.astype(int)))
    bp_cs = collections.Counter()
    for s_, c_, L in zip(cl.src, cl.cluster.astype(int), cl.length):
        bp_cs[(s_, c_)] += int(L)
    rep, maj, n_c = {}, {}, collections.Counter()
    for (s_, c_), k in n_cs.items():
        n_c[c_] += k
        key = (k, bp_cs[(s_, c_)], -c_)
        if s_ not in rep or key > rep[s_][0]:
            rep[s_] = (key, c_)
        key = (k, bp_cs[(s_, c_)], s_)
        if c_ not in maj or key > maj[c_][0]:
            maj[c_] = (key, s_)
    return n_cs, {s: v[1] for s, v in rep.items()}, {c: v[1] for c, v in maj.items()}, n_c


def source_view(sources, tables, crows, cell, *, majority):
    """Per source under one answers rule: representative cluster, share, purity and the cell.
    majority None: the original rule (plurality cluster answers); a float: the source must hold
    more than that share of its representative cluster's fragments (A3)."""
    n_cs, rep, _maj, n_c = tables
    n_cl = collections.Counter()
    for (s_, _c), k in n_cs.items():
        n_cl[s_] += k
    out = {}
    for s_ in sorted(sources):
        r = dict(n_clustered=int(n_cl.get(s_, 0)), rep_cluster=None, rep_status=None,
                 rep_tier=None, rep_top_gids=None, rep_share=None, rep_purity=None,
                 rep_majority=None, cell_outcome=None, outcome="no_cluster", f1=None,
                 recall=None, precision=None, answered=False)
        if s_ in rep:
            c = rep[s_]
            rc = crows[c]
            k = n_cs[(s_, c)]
            pur = k / n_c[c]
            r.update(rep_cluster=c, rep_status=rc["status"], rep_tier=rc["tier"],
                     rep_top_gids=rc["top_gids"], rep_share=k / max(1, r["n_clustered"]),
                     rep_purity=pur, rep_majority=bool(majority is None or pur > majority))
            if rc["status"] in HAS_CONSENSUS:
                x = cell(c, s_)
                r.update(cell_outcome=x["outcome"], recall=x["recall"], precision=x["precision"])
                if not r["rep_majority"]:
                    r["outcome"] = "not_majority"
                else:
                    r.update(outcome=x["outcome"], answered=x["outcome"] == "ok",
                             f1=x["f1"] if x["outcome"] == "ok" else None)
            else:
                r["outcome"] = "no_genome"
        out[s_] = r
    return out


def paired(view, v4, subset):
    """(conditional pairs, population pairs) [(gid, cluster F1, V4 F1)] over subset."""
    cond, pop = [], []
    for s_ in sorted(subset):
        vc, r = v4[s_], view[s_]
        if r["answered"] and vc["outcome"] == "ok" and vc["f1"] is not None:
            cond.append((s_, r["f1"], vc["f1"]))
        if vc["outcome"] in S.POP_OUTCOMES and r["cell_outcome"] not in NOT_POP:
            pop.append((s_, r["f1"] if r["answered"] else 0.0,
                        vc["f1"] if vc["outcome"] == "ok" else 0.0))
    return cond, pop


def stats(pairs, crit):
    return S.paired_stats(sorted(pairs), B=crit.get("B", S.B_BOOT), seed=crit.get("seed", S.SEED),
                          margin=crit["margin"], min_pairs=crit["min_pairs"])


def separation(groups, tables, cl, crit):
    """Confusable-stratum separation (A2, C4). A member's lead share is the fraction of its
    clustered fragments that sit in clusters whose plurality source it is; a group is evaluable
    when it is valid (every pair shares a relative among the targets) and >= 2 members have
    clustered fragments, and separated when every such member's lead share exceeds sep_share.
    Within-group purity and ARI (over the group's own clustered fragments) are reported only."""
    n_cs, _rep, maj, _n_c = tables
    rows = []
    for grp in groups:
        mem = list(grp["members"])
        shares = {}
        for s_ in mem:
            tot = sum(k for (x, _c), k in n_cs.items() if x == s_)
            if tot:
                shares[s_] = sum(k for (x, c), k in n_cs.items() if x == s_ and maj[c] == s_) / tot
        evaluable = bool(grp.get("valid", True)) and len(shares) >= 2
        sub = cl[cl.src.isin(mem)]
        m = clustering_metrics(sub.src.to_numpy(), sub.cluster.to_numpy().astype(np.int64))
        rows.append(dict(id=grp["id"], taxon=grp.get("taxon"), members=mem,
                         valid=bool(grp.get("valid", True)), lead_share=shares,
                         evaluable=evaluable,
                         separated=bool(evaluable and all(v > crit["sep_share"]
                                                          for v in shares.values())),
                         n=m["n"], purity=m["purity"], ari=m["ari"],
                         n_clusters=m.get("n_clusters")))
    n_eval = sum(r["evaluable"] for r in rows)
    n_sep = sum(r["separated"] for r in rows)
    holds = bool(n_eval >= crit["sep_groups_min"] and n_sep >= crit["sep_groups_frac"] * n_eval)
    return dict(groups=rows, n_groups=len(rows), n_evaluable=n_eval, n_separated=n_sep,
                frac_separated=(n_sep / n_eval) if n_eval else None, holds=holds)


def tier_calibration(crows, consensus, maj_all, lineages):
    """A4: every cluster with a consensus genome against its majority source's true lineage.
    'species' is wrong by construction (every same-species or ANI >= 95 genome of every source
    is excluded from the targets); 'genus' / 'family' are right when all consensus references
    (and, separately, the first) share the majority source's genus / family."""
    rows = []
    for c in sorted(consensus):
        if c not in maj_all:
            continue
        s_ = maj_all[c]
        sl = lineages.get(s_) or {}
        refs = [g for g in (crows[c]["top_gids"] or "").split(";") if g]
        rl = [lineages.get(g) or {} for g in refs]
        row = dict(cluster=c, tier=crows[c]["tier"], majority_src=s_, n_refs=len(refs))
        for rank in ("Genus", "Family"):
            want = sl.get(rank)
            row[f"{rank.lower()}_all"] = bool(want and rl and all(x.get(rank) == want for x in rl))
            row[f"{rank.lower()}_first"] = bool(want and rl and rl[0].get(rank) == want)
        row["correct"] = {"species": False, "genus": row["genus_all"],
                          "family": row["family_all"]}.get(row["tier"])
        rows.append(row)
    by = {}
    for t in sorted({r["tier"] for r in rows}):
        rr = [r for r in rows if r["tier"] == t]
        by[t] = dict(n=len(rr), correct=sum(1 for r in rr if r["correct"]),
                     genus_all=sum(r["genus_all"] for r in rr),
                     family_all=sum(r["family_all"] for r in rr))
    return dict(by_tier=by, clusters=rows,
                note="species tier is wrong by construction in cluster_sim (A4); tier labels are "
                     "reported, never gating, and CALIBRATION.json does not certify them")


def stamped_input(cfg, key, override=None):
    """Path of a config.json-stamped input after checking its sha256 (#16)."""
    st = (cfg.get("inputs") or {}).get(key)
    if not isinstance(st, dict) or not st.get("sha256"):
        raise SystemExit(f"config.json has no sha256 stamp for {key}")
    path = override or st["path"]
    sha = C.sha256_file(path)
    if sha != st["sha256"]:
        raise SystemExit(f"{path}: sha256 {sha[:12]}... differs from config.json's {key} stamp "
                         f"{st['sha256'][:12]}... (the run was prepared from another file)")
    return path


def strata_of(work):
    """(related set or None, groups list or None) as fixed at prepare (sources.tsv columns,
    config.json strata); None for work dirs prepared before A2."""
    cfg = C.read_json(os.path.join(work, "config.json"))
    rows = C.read_tsv(os.path.join(work, "sources.tsv"))
    related = ({r["gid"] for r in rows if str(r["related"]) == "1"}
               if rows and "related" in rows[0] else None)
    st = cfg.get("strata")
    groups = st.get("groups") if isinstance(st, dict) else None
    return related, groups


DESIGN_KINDS = ("full", "pilot", "tune")


def design_kind(cfg):
    """'full', 'pilot' or 'tune' (a tune pilot is 'tune'). config.json's design_kind (written
    since A7); older configs: 'pilot' when pilot, else 'full'. A config with a 'tune' entry or a
    '|tune|' seed key is a tune design whatever else it says."""
    if cfg.get("tune") or "|tune|" in str(cfg.get("seed_key") or ""):
        return "tune"
    k = cfg.get("design_kind")
    if k in DESIGN_KINDS:
        return k
    return "pilot" if cfg.get("pilot") else "full"


def load_context(work, *, pgfams=None, allow_truth_mismatch=False, want=None):
    """What score() reads that does not depend on the clustering: config.json and its criterion
    versions, sources, lineages, strata, the truth table, the V4 cells (sha256 checked) and the
    PGFam panel path (sha256 checked). With want (genome ids), the PGFam sets of the sources and
    of want are loaded here once (the tuning harness passes every top-hit genome, so every
    consensus reference of every run is loaded); otherwise score() loads them per run."""
    from mag_pipeline.validation.cluster_sim import sim as SM
    work = os.path.abspath(work)
    cfg = C.read_json(os.path.join(work, "config.json"))
    crit_cfg = cfg["criterion"]
    version = int(crit_cfg.get("version", 1))
    sources = {r["gid"]: r for r in C.read_tsv(os.path.join(work, "sources.tsv"))}
    related, groups = strata_of(work)
    ctx = dict(work=work, cfg=cfg, sample=cfg["sample"], kind=design_kind(cfg),
               crit_cfg=crit_cfg, version=version,
               crit=crit_cfg if version >= 2 else SM.CRITERION,   # amended metrics (v1: reported)
               crit_v1=crit_cfg.get("original", crit_cfg) if version >= 2 else crit_cfg,
               sources=sources, lineages=C.read_json(os.path.join(work, "lineages.json")),
               related=related, groups=groups, truth=load_truth(work, cfg["sample"]),
               v4=S.load_v4_cells(stamped_input(cfg, "v4_cells")),
               pgf_path=stamped_input(cfg, "pgfams", pgfams), pgf=None, pgf_want=None,
               allow_truth_mismatch=bool(allow_truth_mismatch))
    if want is not None:
        ctx["pgf_want"] = set(sources) | {str(g) for g in want}
        ctx["pgf"] = S.load_pgfams(ctx["pgf_path"], want=ctx["pgf_want"])
    return ctx


# ----------------------------------------------------------------------------------- score
def score(work, *, pgfams=None, write_calibration=True, allow_truth_mismatch=False,
          prereg=None, calibration_path=None, verdict_log=None, clusters_dir=None,
          out_dir=None, summary=None, context=None, label=None):
    """Score one clustering of the design in `work` and write score.json and REPORT.md to
    out_dir (default work). clusters_dir: where clusters.tsv, fragment_clusters.parquet and
    (unless `summary` is given) summary.json are read (default work/run/clusters). context:
    load_context(work, ...) to reuse. label: what the report calls this clustering (tuning
    runs: '<rule> seed <seed>'). The verdict is recorded (VERDICTS.jsonl, CALIBRATION.json)
    only for a full design scored in its own run/clusters/ and written to work itself."""
    import pyarrow.parquet as pq
    work = os.path.abspath(work)
    ctx = context or load_context(work, pgfams=pgfams, allow_truth_mismatch=allow_truth_mismatch)
    if ctx["work"] != work:
        raise ValueError(f"context of {ctx['work']}, not {work}")
    cfg, sample, kind = ctx["cfg"], ctx["sample"], ctx["kind"]
    crit_cfg, version, crit, crit_v1 = (ctx["crit_cfg"], ctx["version"], ctx["crit"],
                                        ctx["crit_v1"])
    allow_truth_mismatch = ctx["allow_truth_mismatch"]
    run_clusters = os.path.join(work, "run", "clusters")
    in_dir = os.path.abspath(clusters_dir or run_clusters)
    out_dir = os.path.abspath(out_dir or work)
    summ = summary if summary is not None else C.read_json(os.path.join(in_dir, "summary.json"))
    df = pq.read_table(os.path.join(in_dir, "fragment_clusters.parquet")).to_pandas()
    crows = {int(r["cluster"]): r for r in C.read_tsv(os.path.join(in_dir, "clusters.tsv"))}
    sources, lineages = ctx["sources"], ctx["lineages"]
    related, groups = ctx["related"], ctx["groups"]
    truth = ctx["truth"]
    missing = [f for f in df.fragment if f not in truth]
    if missing:
        raise KeyError(f"{len(missing)} pool fragments without truth, e.g. {missing[:3]}")
    df["src"] = [truth[f] for f in df.fragment]
    pool_n = collections.Counter(df.src)
    kinds = sorted(set(df.kind))
    gate_kinds = list(crit.get("gate_kinds") or kinds)
    consensus = {c for c, r in crows.items() if r["status"] in HAS_CONSENSUS}

    # ---------------------------------------------------------------- clustering metrics
    clustered = df.status == "clustered"

    def block(mask):
        sub = df[mask & clustered]
        src, lab = sub.src.to_numpy(), sub.cluster.to_numpy().astype(np.int64)
        met = clustering_metrics(src, lab)
        pur, n_in = purity_of(src, lab, consensus)
        met.update(purity_consensus_clusters=pur, n_fragments_in_consensus_clusters=n_in)
        return met
    gmask = df.kind.isin(gate_kinds)
    met_all = block(df.kind.notna())
    met_gate = block(gmask)
    met_kind = {k: block(df.kind == k) for k in kinds}
    cl_all, cl_gate = df[clustered], df[clustered & gmask]
    merged = (merged_by_consensus(cl_all.src.to_numpy(), cl_all.cluster.to_numpy(), crows)
              if len(cl_all) else None)
    status_by_kind = {k: dict(collections.Counter(df.status[df.kind == k])) for k in kinds}
    frac = {k: (int((df.kind == k).sum()) and
                float(((df.kind == k) & clustered).sum() / (df.kind == k).sum())) for k in kinds}
    frac["all"] = float(clustered.mean()) if len(df) else None

    # ------------------------------------------------------------------- gene capture
    v4 = ctx["v4"]
    need = set(sources)
    for c in consensus:
        need |= {g for g in (crows[c]["top_gids"] or "").split(";") if g}
    if ctx["pgf"] is not None and need <= ctx["pgf_want"]:
        pgf = ctx["pgf"]          # a superset: score_one only asks whether a genome is present
    else:
        pgf = S.load_pgfams(ctx["pgf_path"], want=need)
    bad = S.check_truth_sizes(sorted(sources), pgf, v4)
    if bad and not allow_truth_mismatch:
        raise SystemExit(f"{len(bad)} source(s) whose panel PGFam set size differs from the V4 "
                         f"cell's truth_size, e.g. {bad[:3]}: both arms must score against the "
                         f"same truth (--allow-truth-mismatch to score anyway)")
    cache = {}

    def cell(c, s_):
        if (c, s_) not in cache:
            cache[(c, s_)] = S.score_selection(f"{sample}@cluster{c}", s_, _selection(crows[c]),
                                               pgf, label="cluster")
        return cache[(c, s_)]

    t_all, t_gate = cluster_tables(cl_all), cluster_tables(cl_gate)
    view_v1 = source_view(sources, t_all, crows, cell, majority=None)
    view_v2 = source_view(sources, t_gate, crows, cell, majority=crit["majority"])
    cond_v1, pop_v1 = paired(view_v1, v4, sources)
    st_v1 = dict(conditional=stats(cond_v1, crit_v1), population=stats(pop_v1, crit_v1))
    gc2 = {}
    for name, subset in (("all", set(sources)),
                         ("related", related), ("not_related",
                                                None if related is None
                                                else set(sources) - related)):
        if subset is None:
            gc2[name] = None
            continue
        cond, pop = paired(view_v2, v4, subset)
        gc2[name] = dict(n_sources=len(subset), conditional=stats(cond, crit),
                         population=stats(pop, crit),
                         answer_rate_cluster=(sum(view_v2[s]["answered"] for s in subset)
                                              / len(subset)) if subset else None,
                         answer_rate_v4=(sum(v4[s]["outcome"] == "ok" for s in subset)
                                         / len(subset)) if subset else None,
                         not_majority=sum(view_v2[s]["outcome"] == "not_majority"
                                          for s in subset))
    sep = separation(groups, t_gate, cl_gate, crit) if groups is not None else None

    # cluster-level cells (all kinds): every cluster with a consensus vs its majority source
    maj_all = t_all[2]
    ccells = []
    for c in sorted(consensus):
        if c not in maj_all:
            continue
        s_ = maj_all[c]
        x = cell(c, s_)
        ccells.append(dict(cluster=c, majority_src=s_, n_members=int(crows[c]["n_members"]),
                           purity=t_all[0][(s_, c)] / int(crows[c]["n_members"]),
                           tier=crows[c]["tier"], outcome=x["outcome"],
                           f1=x["f1"] if x["outcome"] == "ok" else None))
    fw = collections.defaultdict(list)
    for (s_, c), k in t_all[0].items():
        if c in consensus:
            x = cell(c, s_)
            fw[s_].append((k, x["f1"] if x["outcome"] == "ok" else 0.0))
    fw_cond = {s_: sum(k * f for k, f in v) / sum(k for k, _ in v) for s_, v in fw.items()}
    fw_pop = {s_: sum(k * f for k, f in fw.get(s_, [])) / max(1, pool_n.get(s_, 0))
              for s_ in sources}
    tiers = tier_calibration(crows, consensus, maj_all, lineages)

    # ---------------------------------------------------------------------- verdicts
    v1 = dict(C1=bool(st_v1["conditional"]["n"] >= crit_v1["min_pairs"]
                      and st_v1["conditional"]["holds"]),
              C2=bool(met_all["purity_consensus_clusters"] is not None
                      and met_all["purity_consensus_clusters"] >= crit_v1["purity_min"]),
              C3=bool(met_all["ari"] is not None and met_all["ari"] >= crit_v1["ari_min"]))
    v1["passed"] = bool(v1["C1"] and v1["C2"] and v1["C3"])
    unavailable = [x for x, ok in (("C1 (no related flags: prepared before A2)", related is not None),
                                   ("C4 (no groups: prepared before A2)", groups is not None))
                   if not ok]
    v2 = dict(C1=bool(gc2["related"] and gc2["related"]["conditional"]["holds"]),
              C2=bool(met_gate["purity_consensus_clusters"] is not None
                      and met_gate["purity_consensus_clusters"] >= crit["purity_min"]),
              C3=bool(met_gate["ari"] is not None and met_gate["ari"] >= crit["ari_min"]),
              C4=bool(sep and sep["holds"]), unavailable=unavailable)
    v2["passed"] = bool(v2["C1"] and v2["C2"] and v2["C3"] and v2["C4"])
    # A7 (criterion version 3): C4 is a reported diagnostic; C1, C2 and C3 gate
    v3 = dict(C1=v2["C1"], C2=v2["C2"], C3=v2["C3"], C4=v2["C4"], gating=["C1", "C2", "C3"],
              reported=["C4"], unavailable=[x for x in unavailable if x.startswith("C1")],
              unavailable_reported=[x for x in unavailable if x.startswith("C4")])
    v3["passed"] = bool(v3["C1"] and v3["C2"] and v3["C3"])
    own_run = in_dir == os.path.abspath(run_clusters) and out_dir == work
    applies = kind == "full" and own_run
    main = v3 if version >= 3 else v2 if version == 2 else v1
    note = None
    if kind == "pilot":
        note = ("pilot: correctness check only; the criterion applies to the full run and the "
                "pilot never writes CALIBRATION.json")
    elif kind == "tune":
        note = ("tune design (TUNING.md): scored for the rule choice only; it never records a "
                "verdict and never writes CALIBRATION.json")
    elif not own_run:
        note = ("scored from another clusters directory than the run's own: no verdict is "
                "recorded")
    verdict = dict(main, criterion_version=version, applies=applies, note=note)
    v4_ok = [s_ for s_ in sources if v4[s_]["outcome"] == "ok"]
    per_source = []
    for s_ in sorted(sources):
        a2, a1 = view_v2[s_], view_v1[s_]
        per_source.append(dict(
            gid=s_, role=sources[s_].get("role"), group=sources[s_].get("group") or None,
            related=(s_ in related) if related is not None else None,
            phylum=sources[s_]["phylum"], n_pool=pool_n.get(s_, 0),
            v4_outcome=v4[s_]["outcome"], v4_f1=v4[s_]["f1"], **a2,
            v1={k: a1[k] for k in ("n_clustered", "rep_cluster", "rep_share", "rep_purity",
                                   "outcome", "f1", "answered")}))
    res = dict(
        created=C.now_ct(), work=work, pilot=cfg["pilot"], criterion=crit_cfg,
        design_kind=kind, clusters_dir=in_dir, label=label,
        gate_kinds=gate_kinds, verdict=verdict, verdict_v1_as_declared=v1,
        verdict_amended=v2, verdicts=dict(v1=v1, v2=v2, v3=v3),
        counts=dict(pool=int(len(df)), by_kind_status=status_by_kind, clustered_fraction=frac,
                    clusters=int(len(crows)),
                    cluster_status=dict(collections.Counter(r["status"] for r in crows.values())),
                    tiers=dict(collections.Counter(crows[c]["tier"] for c in consensus)),
                    tophits=summ.get("tophits")),
        clustering=dict(gate=met_gate, all=met_all, by_kind=met_kind),
        merged_identical_consensus=merged,
        k_selection={k: summ["clustering"].get(k) for k in ("k0", "k", "curve",
                                                            "silhouette_subsample",
                                                            "silhouette_full", "n_informative")},
        strata=dict(related=sorted(related) if related is not None else None,
                    n_related=len(related) if related is not None else None,
                    groups=[g["id"] for g in groups] if groups is not None else None),
        gene_capture=dict(
            amended=gc2, separation=sep, v1_as_declared=st_v1,
            answer_rate_v4=len(v4_ok) / len(sources), truth_size_mismatches=bad,
            truth_mismatch_allowed=bool(bad and allow_truth_mismatch),
            cluster_cells=dict(
                n=len(ccells), ok=sum(1 for x in ccells if x["outcome"] == "ok"),
                mean_f1=(float(np.mean([x["f1"] for x in ccells if x["f1"] is not None]))
                         if any(x["f1"] is not None for x in ccells) else None)),
            fragment_weighted=dict(
                mean_conditional=float(np.mean(list(fw_cond.values()))) if fw_cond else None,
                mean_population=float(np.mean(list(fw_pop.values()))))),
        tier_calibration=tiers, per_source=per_source, cluster_cells=ccells,
        mapping={k: (summ["mapping"].get(k) or {}) for k in ("contigs", "reads", "targets")},
        rule=summ.get("rule"), seconds_pipeline=summ.get("seconds"),
        inputs={k: (cfg.get("inputs") or {}).get(k) for k in ("v4_cells", "pgfams")},
        provenance=C.code_provenance(extra=[__file__, PR.__file__]))
    C.write_json(os.path.join(out_dir, "score.json"), res)
    write_report(out_dir, res)
    if applies:
        _record_verdict(work, cfg, summ, res, prereg=prereg or PR.RECORD,
                        calibration_path=calibration_path or CL.CALIBRATION_FILE,
                        write_calibration=write_calibration,
                        verdict_log=verdict_log or PR.VERDICTS)
    C.log(f"verdict {verdict}" + (f" ({label})" if label else ""), "clustersim")
    return res


def tune_metrics(res):
    """The per-run numbers of the tuning study (TUNING.md section 3) from a score() result:
    C2 (purity of the clusters with a consensus genome, read pairs), C3 (ARI, read pairs), the
    related stratum's C1 statistics, C4 counts, completeness, k0, k, cluster counts."""
    g = res["clustering"]["gate"]
    a = res["clustering"]["all"]
    rel = ((res["gene_capture"]["amended"] or {}).get("related") or {})
    cond = rel.get("conditional") or {}
    sep = res["gene_capture"].get("separation") or {}
    ks = res["k_selection"]
    return dict(
        C2=g.get("purity_consensus_clusters"), C3=g.get("ari"),
        completeness=g.get("completeness"), completeness_macro=g.get("completeness_macro"),
        purity=g.get("purity"), v_measure=g.get("v_measure"),
        n_clustered_read_pairs=g.get("n"), n_clusters_read_pairs=g.get("n_clusters"),
        n_clusters=res["counts"]["clusters"], cluster_status=res["counts"]["cluster_status"],
        clustered_fraction_read_pairs=res["counts"]["clustered_fraction"].get("read_pair"),
        ari_all_kinds=a.get("ari"), purity_consensus_all_kinds=a.get("purity_consensus_clusters"),
        k0=ks.get("k0"), k=ks.get("k"), silhouette_full=ks.get("silhouette_full"),
        silhouette_subsample=ks.get("silhouette_subsample"), n_informative=ks.get("n_informative"),
        C1_n=cond.get("n"), C1_mean_diff=cond.get("mean_diff"), C1_ci_lo=cond.get("ci_lo"),
        C1_ci_hi=cond.get("ci_hi"), C1_holds=cond.get("holds"),
        C1_answer_rate=rel.get("answer_rate_cluster"), C1_not_majority=rel.get("not_majority"),
        C1_n_sources=rel.get("n_sources"),
        C4_n_groups=sep.get("n_groups"), C4_n_evaluable=sep.get("n_evaluable"),
        C4_n_separated=sep.get("n_separated"), C4_frac_separated=sep.get("frac_separated"),
        C4_holds=sep.get("holds"),
        verdict_v3=res["verdicts"]["v3"]["passed"], verdict_v2=res["verdicts"]["v2"]["passed"])


TUNE_CELL_KEYS = ("gid", "role", "group", "related", "v4_outcome", "v4_f1", "outcome",
                  "answered", "f1", "n_pool", "n_clustered", "rep_cluster", "rep_status",
                  "rep_tier", "rep_share", "rep_purity", "rep_majority")


def tune_cells(res):
    """One row per source of a score() result (read pairs, A3 answers): the C1 cell inputs
    (related, V4 outcome and F1, answered, cluster F1) plus diff = F1 - V4 F1 when both are
    defined and the source answered."""
    out = []
    for r in res["per_source"]:
        row = {k: r.get(k) for k in TUNE_CELL_KEYS}
        row["diff"] = (float(r["f1"]) - float(r["v4_f1"])
                       if r.get("answered") and r.get("f1") is not None
                       and r.get("v4_outcome") == "ok" and r.get("v4_f1") is not None else None)
        out.append(row)
    return out


def prereg_match(cfg, summ, prereg):
    """Reasons why this run does not match the pre-registration record ([] = it matches)."""
    rec = PR.load_record(prereg)
    if rec is None:
        return [f"no pre-registration record {prereg}"]
    why = []
    if (cfg.get("preregistration") or {}).get("sha256") != PR.record_sha256(prereg):
        why.append("config.json was not prepared against the current record")
    if cfg.get("design") != (rec.get("design") or {}):
        why += PR.diff(rec.get("design"), cfg.get("design"), "design")[:5] or ["design"]
    why += PR.diff((rec.get("code") or {}), PR.code_entry(), "code")[:5]
    rb = summ.get("rule")
    if rb != (rec.get("code") or {}).get("cluster"):
        why.append("the run clustered under another rule binding than the record's")
    used = ((rb or {}).get("constants") or {}).get("rule", CL.DEFAULT_RULE)
    if used != CL.DEFAULT_RULE:
        why.append(f"the run used rule {used!r}, not the default {CL.DEFAULT_RULE!r}")
    if rb != CL.rule_binding():
        why.append("cluster.py, fragsearch.py or the rule constants changed since the run")
    return why


def _record_verdict(work, cfg, summ, res, *, prereg, calibration_path, write_calibration,
                    verdict_log):
    """A6: append the verdict to the verdict log (VERDICTS.jsonl by default, whatever record
    was used); write CALIBRATION.json only for a pass that matches the record, and the
    canonical CALIBRATION.json (cluster.CALIBRATION_FILE) only against the canonical record
    (prereg.RECORD): a private record (--prereg) can never calibrate production. A pilot or a
    tune design (design_kind) is refused outright: it can never record a verdict or calibrate
    (TUNING.md section 2)."""
    kind = design_kind(cfg)
    if kind != "full":
        raise RuntimeError(f"{work}: a {kind} design never records a verdict and never writes "
                           f"CALIBRATION.json")
    v = res["verdict"]
    why = prereg_match(cfg, summ, prereg)
    if (os.path.abspath(calibration_path) == os.path.abspath(CL.CALIBRATION_FILE)
            and os.path.abspath(prereg) != os.path.abspath(PR.RECORD)):
        why.append(f"{prereg} is not the canonical record {PR.RECORD}")
    rb = summ.get("rule") or {}
    PR.append_verdict(dict(created=res["created"], work=work, verdict=v,
                           verdict_v1_as_declared=res["verdict_v1_as_declared"],
                           preregistration=dict(path=prereg, sha256=PR.record_sha256(prereg),
                                                matched=not why, reasons=why),
                           rule=rb, score_json=C.sha256_file(os.path.join(work, "score.json"))),
                      path=verdict_log)
    if not v["passed"]:
        return
    if why:
        C.log(f"PASS, but CALIBRATION.json not written: {'; '.join(why[:5])}", "clustersim")
        return
    if not write_calibration:
        return
    C.write_json(calibration_path, dict(
        passed=True, date=C.now_ct(), work=work, criterion=cfg["criterion"], verdict=v,
        rule_constants=rb["constants"], cluster_py_sha256=rb["cluster_py_sha256"],
        fragsearch_py_sha256=rb["fragsearch_py_sha256"], tier="not_certified",
        certifies=dict(clustering=True, gene_capture=True, tier=False),
        preregistration=dict(path=prereg, sha256=PR.record_sha256(prereg)),
        provenance=res["provenance"]))
    C.log(f"PASS: wrote {calibration_path}", "clustersim")


# ---------------------------------------------------------------------------------- report
def _f(x, nd=3):
    if x is None:
        return "-"
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, float):
        return f"{x:.{nd}f}"
    return str(x)


def _pst(p):
    if not p:
        return "unavailable"
    return (f"n {p['n']}, cluster {_f(p['mean_fragment'])}, V4 {_f(p['mean_v4'])}, mean diff "
            f"{_f(p['mean_diff'])} [{_f(p['ci_lo'])}, {_f(p['ci_hi'])}], holds {_f(p['holds'])}")


def write_report(work, res):
    g, v, v1 = res["gene_capture"], res["verdict"], res["verdict_v1_as_declared"]
    cg, ca = res["clustering"]["gate"], res["clustering"]["all"]
    mg = res.get("merged_identical_consensus") or {}
    rel = (g["amended"] or {}).get("related")
    sep = g.get("separation")
    crit_v = v["criterion_version"]
    head = (f"C1 {_f(v['C1'])}, C2 {_f(v['C2'])}, C3 {_f(v['C3'])}"
            + (f", C4 {_f(v.get('C4'))}" if crit_v == 2 else "")
            + (f" (C4 reported, not gating since A7: {_f(v.get('C4'))})" if crit_v >= 3 else ""))
    kind = res.get("design_kind") or ("pilot" if res["pilot"] else "full")
    what = {"pilot": "pilot", "full": "full run", "tune": "tune design"}.get(kind, kind)
    if res.get("label"):
        what += f", {res['label']}"
    v2 = (res.get("verdicts") or {}).get("v2")
    L = [f"# cluster_sim {what} ({res['created']})", "",
         f"Verdict (criterion version {crit_v}, gating kinds {', '.join(res['gate_kinds'])}): "
         f"{head} -> {'PASS' if v['passed'] else 'FAIL'}"
         + (f" ({v['note']})" if v.get("note") else "")
         + (f"; unavailable: {', '.join(v.get('unavailable') or [])}" if v.get("unavailable")
            else ""), ""]
    if crit_v >= 3 and v2:
        L += [f"Criterion version 2 (17:33 amendment, C4 gating), reported only: C1 "
              f"{_f(v2['C1'])}, C2 {_f(v2['C2'])}, C3 {_f(v2['C3'])}, C4 {_f(v2['C4'])} -> "
              f"{'PASS' if v2['passed'] else 'FAIL'}.", ""]
    L += [
         f"Original criterion as declared at 14:07 (all kinds, plurality answers, min_pairs 10), "
         f"reported only: C1 {_f(v1['C1'])}, C2 {_f(v1['C2'])}, C3 {_f(v1['C3'])}.", "",
         "| metric | value |", "|---|---|",
         f"| pool fragments | {res['counts']['pool']} |",
         "| clustered fraction (all / by kind) | "
         f"{_f(res['counts']['clustered_fraction'].get('all'))} / "
         + ", ".join(f"{k} {_f(x)}" for k, x in res['counts']['clustered_fraction'].items()
                     if k != "all") + " |",
         f"| k0 / k / silhouette (subsample, full) | {res['k_selection']['k0']} / "
         f"{res['k_selection']['k']} / {_f(res['k_selection']['silhouette_subsample'])}, "
         f"{_f(res['k_selection']['silhouette_full'])} |",
         f"| clusters (status) | {res['counts']['clusters']} {res['counts']['cluster_status']} |",
         f"| C3 ARI, gating kinds (>= 0.50); all kinds | {_f(cg['ari'])}; {_f(ca['ari'])} |",
         f"| C2 purity of clusters with a consensus, gating kinds (>= 0.80); all kinds | "
         f"{_f(cg.get('purity_consensus_clusters'))}; {_f(ca.get('purity_consensus_clusters'))} |"]
    for k, m in res["clustering"]["by_kind"].items():
        L.append(f"| {k} only: n, ARI, purity (consensus clusters), completeness | {m['n']}, "
                 f"{_f(m['ari'])}, {_f(m.get('purity_consensus_clusters'))}, "
                 f"{_f(m['completeness'])} |")
    L += [f"| purity / completeness (gating kinds; macro) | {_f(cg['purity'])} / "
          f"{_f(cg['completeness'])} ({_f(cg['completeness_macro'])}) |",
          f"| homogeneity / completeness / V (entropy, gating kinds) | {_f(cg['homogeneity'])} / "
          f"{_f(cg['completeness_entropy'])} / {_f(cg['v_measure'])} |",
          f"| diagnostic, identical consensus sets merged: groups (clusters), ARI, purity, "
          f"completeness | {_f(mg.get('n_groups'))} ({_f(mg.get('n_clusters_in_groups'))}), "
          f"{_f(mg.get('ari'))}, {_f(mg.get('purity'))}, {_f(mg.get('completeness'))} |",
          f"| C1 related stratum ({_f((rel or {}).get('n_sources'))} sources): conditional | "
          f"{_pst((rel or {}).get('conditional'))} |",
          f"| related stratum: answer rate cluster / V4; not majority | "
          f"{_f((rel or {}).get('answer_rate_cluster'))} / {_f((rel or {}).get('answer_rate_v4'))}"
          f"; {_f((rel or {}).get('not_majority'))} |",
          f"| related stratum: population | {_pst((rel or {}).get('population'))} |"]
    nr = (g["amended"] or {}).get("not_related")
    L += [f"| not related ({_f((nr or {}).get('n_sources'))} sources), reported: conditional | "
          f"{_pst((nr or {}).get('conditional'))} |",
          f"| all sources, amended answers rule: conditional | "
          f"{_pst(((g['amended'] or {}).get('all') or {}).get('conditional'))} |",
          f"| original C1 as declared (all sources, plurality, all kinds) | "
          f"{_pst(g['v1_as_declared']['conditional'])} |",
          ("| C4 confusable groups (reported, not gating since A7): evaluable, separated "
           "(>= 80% of >= 5) | " if crit_v >= 3 else
           "| C4 confusable groups: evaluable, separated (>= 80% of >= 5) | ")
          + (f"{sep['n_evaluable']} of {sep['n_groups']}, {sep['n_separated']} |" if sep
             else "unavailable |"),
          f"| cluster-level cells: n, ok, mean F1 | {g['cluster_cells']['n']}, "
          f"{g['cluster_cells']['ok']}, {_f(g['cluster_cells']['mean_f1'])} |",
          f"| fragment-weighted F1 (conditional / population) | "
          f"{_f(g['fragment_weighted']['mean_conditional'])} / "
          f"{_f(g['fragment_weighted']['mean_population'])} |",
          "| tier calibration (A4; species tier wrong by construction): tier n correct | "
          + "; ".join(f"{t} {d['n']} {d['correct']}"
                      for t, d in res["tier_calibration"]["by_tier"].items()) + " |", ""]
    if sep:
        L += ["## Confusable groups (C4)", "",
              "| group | taxon | members | valid | lead share per member | separated | "
              "purity | ARI |", "|---|---|---|---|---|---|---|---|"]
        for r in sep["groups"]:
            L.append(f"| {r['id']} | {r['taxon']} | {', '.join(r['members'])} | {_f(r['valid'])} | "
                     + ", ".join(f"{k} {_f(x)}" for k, x in r["lead_share"].items())
                     + f" | {_f(r['separated'])} | {_f(r['purity'])} | {_f(r['ari'])} |")
        L.append("")
    L += ["## Per source (gating kinds, amended answers rule)", "",
          "| gid | role | group | related | phylum | pool | clustered | rep cluster | status | "
          "tier | share | purity | outcome | F1 | V4 | original rule: outcome, F1 |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in res["per_source"]:
        L.append(f"| {r['gid']} | {_f(r['role'])} | {_f(r['group'])} | {_f(r['related'])} | "
                 f"{r['phylum']} | {r['n_pool']} | {r['n_clustered']} | {_f(r['rep_cluster'])} | "
                 f"{_f(r['rep_status'])} | {_f(r['rep_tier'])} | {_f(r['rep_share'])} | "
                 f"{_f(r['rep_purity'])} | {r['outcome']} | {_f(r['f1'])} | "
                 f"{r['v4_outcome']} {_f(r['v4_f1'])} | {r['v1']['outcome']}, "
                 f"{_f(r['v1']['f1'])} |")
    L += ["", "## k selection (subsample silhouette)", "",
          ", ".join(f"k={c['k']}: {_f(c['silhouette'])}" for c in res["k_selection"]["curve"] or []),
          "", "## Mapping", ""]
    for k in ("contigs", "reads"):
        mm = res["mapping"].get(k) or {}
        if mm.get("imported"):
            L.append(f"* {k}: imported {mm['imported']['path']} (`{mm['imported']['cmd'][:160]}`)")
        elif mm:
            L.append(f"* {k}: {mm.get('paf_lines')} PAF lines in {mm.get('seconds')} s, peak child "
                     f"RSS {mm.get('peak_child_rss_gb')} GB, `{' '.join(mm.get('cmd', [])[:12])} ...`")
    t = res["mapping"].get("targets") or {}
    L.append(f"* targets: {t.get('n')} genomes, {t.get('bytes')} bytes")
    with C.atomic_open(os.path.join(work, "REPORT.md")) as fh:
        fh.write("\n".join(L) + "\n")
