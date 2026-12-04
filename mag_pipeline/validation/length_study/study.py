#!/usr/bin/env python
"""Driver of the step-7 fragment-length study (mag_pipeline DESIGN.md 8.1-8.2).

    cd ~/Documents/prFBA
    PY=~/Documents/py_venv/bin/python
    $PY -m mag_pipeline.validation.length_study.study prepare   --work W [--pilot]
    $PY -m mag_pipeline.validation.length_study.study map-e1    --work W --threads 16 --split-index 4G
    $PY -m mag_pipeline.validation.length_study.study search-e2 --work W --threads 16
    $PY -m mag_pipeline.validation.length_study.study score     --work W
    $PY -m mag_pipeline.validation.length_study.study report    --work W
  pilot-only correctness checks:
    ... map-e1 --work W --out-name e1_naive --extra production   (the shadowed naive run)
    ... check-split --work W        one-part vs split index (same flags, both --split-prefix):
                                    identical blocks? identical primary selections?
    ... check-exclusion --work W    per source, map against targets minus its excluded genomes
                                    with the frozen flags; compare with the study's selections

Stages and files (all under --work; nothing outside it is written):
  prepare   config.json, genomes.tsv (phylum-stratified sample with V4 cells), exclusion.tsv
            (genome-level self-exclusion table, identical at every L), lineages.json,
            windows.tsv + shortfall.tsv, queries_e1.fa (every window), queries_e2.fa
            (windows >= 1 kb), targets.txt (target FASTAs).
  map-e1    e1/hits.paf.gz (+ map.json): minimap2 -x map-ont with fragsearch.STUDY_MM_EXTRA
            (permissive; see fragsearch's docstring on the self-hit shadow), split index.
  search-e2 e2/hits.tsv.gz (+ search.json): skani search vs the panel sketch, --qi.
  score     cells.tsv.gz: one row per (engine, variant, window); selection runs from the stored
            hits, so variants (exclusion rule, cov_min, emulation) cost no remapping.
  report    report.json, REPORT.md, curves.png (report.py).

Variants (`VARIANTS`): primary = literal exclusion (DESIGN 8.2's table: source + panel genomes
at whole-genome ANI >= 95 in the c100 rows of hits_n500 at any AF + same NCBI species + same
taxon id), production minimap2 selection re-applied after exclusion, FRAGMENT_KNOBS (exact-score
tie union). Secondary:
  excl_genus     literal + every panel genome of the source's NCBI genus (lineage Genus; a
                 source without a genus keeps the literal set: genomes.tsv `genus` is empty);
  excl_v4        literal + every panel genome at V4-amplicon identity >= 0.987 in the source's
                 V4 d100 hit record, i.e. what V4 exclude_0.987 itself removed (a lower bound
                 when the record is saturated: all of its 100 hits >= 0.987, genomes.tsv
                 `v4_saturated`). V4 exclude_0.987 reaches well into the source's genus while the
                 literal rule removes only the species, so the paired difference is biased
                 towards the fragment arm under literal exclusion; these two variants measure
                 the fragment arm at (approximately) the V4 arm's novelty;
  excl_af15      ANI >= 95 counts only with max(AF_query, AF_ref) >= 15 (about 80% of the
                 ANI >= 95 pairs cover < 3% of the genome: shared rRNA operons, mobile elements);
  identity_ties  select_references' exact-identity-tie union instead of exact-score ties;
  cov0.3 / cov0.8, and no_emulation (E1 hits used as mapped).
"""
from __future__ import annotations

import argparse
import collections
import csv
import glob
import json
import math
import os
import sys
import time
import zlib

from mag_pipeline import common as C
from mag_pipeline import fragsearch as F
from mag_pipeline.validation.length_study import scorer as S

HERE = os.path.dirname(os.path.abspath(__file__))
WORK_DEFAULT = os.path.join(HERE, "work", "full")
LADDER = (150, 300, 500, 1000, 2000, 3000, 5000, 10000, 20000, 50000)
HITS_N500 = os.path.join(C.PRFBA, "mag_validation", "hits_n500")
TRUTH = os.path.join(C.PRFBA, "region_validation", "data", "benchmark_truth.json")
CONTIG_COUNTS = os.path.join(C.PRFBA, "mag_validation", "data", "contig_counts.tsv")
SEED_KEY = "lenstudy-v1"
TAU_ANI = 95.0
EXCL_AF_MIN = 15.0
V4_TAU = 0.987          # score_genecap.TAU: V4 exclude_0.987 drops hits with identity >= this
V4_DEPTH = 100          # d100: a V4 hit record holds the amplicon's best 100 hits
HITS_D100 = os.path.join(C.PRFBA, "region_validation_d100", "data", "hits",
                         "asv_top20_alignment_hits.json")
FLOOR_PROBE = (400, 520, 550, 600, 700, 800)

GENOME_COLS = ("gid", "phylum", "stratum_N", "stratum_n", "v4_outcome", "v4_f1",
               "v4_truth_size", "genome_bp", "n_contigs", "max_contig_bp", "role", "genus",
               "v4_record_hits", "v4_saturated")
EXCL_COLS = ("src", "gid", "reasons", "ani", "af_query", "af_ref", "v4_identity")
#: reasons of DESIGN 8.2's (literal) exclusion; 'genus' and 'v4' rows only widen their variants
LITERAL_REASONS = ("self", "ani95", "species", "taxid")
EXCLUSION_RULES = ("literal", "af15", "genus", "v4")
WINDOW_COLS = ("fragment", "src", "L", "window", "contig", "start", "end", "bp", "acgt_bp")
SHORTFALL_COLS = ("src", "L", "n_requested", "n_realized", "n_eligible_contigs", "reason")
CELL_COLS = ("engine", "variant", "fragment", "src", "L", "window", "n_hits_raw",
             "n_hits_excluded", "n_hits", "capped", "best_identity", "best_coverage", "tier",
             "n_selected", "selected", "truth_size", "pred_size", "intersection", "recall",
             "precision", "f1", "jaccard", "outcome")

VARIANTS = collections.OrderedDict([
    ("primary", dict(exclusion="literal", emulate=True, knobs={})),
    ("excl_genus", dict(exclusion="genus", emulate=True, knobs={})),
    ("excl_v4", dict(exclusion="v4", emulate=True, knobs={})),
    ("excl_af15", dict(exclusion="af15", emulate=True, knobs={})),
    ("identity_ties", dict(exclusion="literal", emulate=True, knobs={"tie_on": "identity"})),
    ("cov0.3", dict(exclusion="literal", emulate=True, knobs={"cov_min": 0.3})),
    ("cov0.8", dict(exclusion="literal", emulate=True, knobs={"cov_min": 0.8})),
    ("no_emulation", dict(exclusion="literal", emulate=False, knobs={}, kinds=("paf",))),
])
#: variants that differ from the primary only in the exclusion rule (reported beside its L*)
EXCLUSION_VARIANTS = ("primary", "excl_genus", "excl_v4", "excl_af15")
ENGINES = {"e1": "paf", "e1_naive": "paf", "e2": "skani"}


def fragment_id(gid, L, i):
    return f"{gid}__L{L}__w{i}"


def wpath(work, *parts):
    return os.path.join(work, *parts)


def mem_available_gb():
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1048576
    return float("nan")


def guard_memory(need_gb, keep_free_gb):
    avail = mem_available_gb()
    if avail < need_gb + keep_free_gb:
        raise SystemExit(f"only {avail:.0f} GB available; this step needs ~{need_gb} GB and "
                         f"{keep_free_gb} GB must stay free")
    C.log(f"memory check: {avail:.0f} GB available (need ~{need_gb} + keep {keep_free_gb})",
          "lenstudy")


# =================================================================================== inputs
def load_truth_lineages(path=TRUTH):
    out = {}
    with open(path) as fh:
        for v in json.load(fh).values():
            out.setdefault(v["src_genome_id"], v.get("truth_lineage") or {})
    return out


def read_n500_c100(hits_dir=HITS_N500, srcs=None):
    """{src: [(ref, ani, af_query, af_ref)]} from the rows whose query is the whole source
    genome ('<src>_c100_x0.fna'); Ref_file stem = reference gid."""
    out = collections.defaultdict(list)
    for path in sorted(glob.glob(os.path.join(hits_dir, "*.tsv"))):
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                q = os.path.basename(r["Query_file"])
                if not q.endswith("_c100_x0.fna"):
                    continue
                src = q[:-len("_c100_x0.fna")]
                if srcs is not None and src not in srcs:
                    continue
                out[src].append((C.fasta_stem(r["Ref_file"]), float(r["ANI"]),
                                 float(r["Align_fraction_query"]), float(r["Align_fraction_ref"])))
    return out


def resolve_lineages(gids, truth_lin):
    """{gid: lineage} for gids: benchmark_truth's truth_lineage (built by _common.lineage_for)
    where present, else _common.lineage_for(taxon id) (taxopy; loaded only if needed)."""
    out, missing = {}, []
    for g in gids:
        if g in truth_lin:
            out[g] = dict(truth_lin[g], _source="truth")
        else:
            missing.append(g)
    if missing:
        C.log(f"resolving {len(missing)} lineages with taxopy (not in benchmark_truth)",
              "lenstudy")
        sys.path.insert(0, S.GENECAP_SCRIPTS)
        import _common
        for g in missing:
            out[g] = dict(_common.lineage_for(F.taxon_of(g)), _source="taxopy")
    return out


def exclusion_table(srcs, n500, lineages, panel, v4_nbrs=None):
    """Rows (src, gid, reasons, ani, af_query, af_ref, v4_identity) of every panel genome
    excluded for a source by some rule. Literal reasons (DESIGN 8.2): 'self'; 'ani95' (ANI >= 95
    in its whole-genome (c100) search rows, any AF; the AF is kept so the AF-gated variant can
    be derived); 'species' (same NCBI species, lineage Species); 'taxid' (same taxon id).
    Matched-exclusion reasons, used only by their variants: 'genus' (same lineage Genus, when
    the source has one) and 'v4' (v4_nbrs {src: [(gid, V4 identity)]}: panel genomes the
    source's V4 exclude_0.987 cell removed, see v4_panel_neighbours)."""
    by_sp, by_tid, by_gen = (collections.defaultdict(set) for _ in range(3))
    for g in panel:
        lin = lineages.get(g) or {}
        if lin.get("Species"):
            by_sp[lin["Species"]].add(g)
        if lin.get("Genus"):
            by_gen[lin["Genus"]].add(g)
        by_tid[F.taxon_of(g)].add(g)

    def blank():
        return dict(reasons=[], ani=None, af_query=None, af_ref=None, v4_identity=None)
    rows = []
    for s in sorted(srcs):
        ex = collections.OrderedDict()
        ex[s] = dict(blank(), reasons=["self"])
        for ref, ani, afq, afr in sorted(n500.get(s, []), key=lambda r: (-r[1], r[0])):
            if ref == s or ani < TAU_ANI or ref not in panel:
                continue
            e = ex.setdefault(ref, blank())
            if "ani95" not in e["reasons"]:
                e["reasons"].append("ani95")
                e.update(ani=ani, af_query=afq, af_ref=afr)
        lin = lineages.get(s) or {}
        sp, gen = lin.get("Species"), lin.get("Genus")
        for g in sorted(by_sp.get(sp, ())) if sp else ():
            if g != s:
                ex.setdefault(g, blank())["reasons"].append("species")
        for g in sorted(by_tid.get(F.taxon_of(s), ())):
            if g != s:
                ex.setdefault(g, blank())["reasons"].append("taxid")
        for g in sorted(by_gen.get(gen, ())) if gen else ():
            if g != s:
                ex.setdefault(g, blank())["reasons"].append("genus")
        for g, ident in sorted((v4_nbrs or {}).get(s, ())):
            if g != s and g in panel:
                e = ex.setdefault(g, blank())
                e["reasons"].append("v4")
                e["v4_identity"] = ident
        for g, e in ex.items():
            rows.append(dict(src=s, gid=g, **e))
    return rows


def exclusion_sets(rows, rule):
    """{src: set(gid)} for one rule: 'literal' (rows with a literal reason: self, ani95,
    species, taxid), 'af15' (literal, but ani95-only rows need max(AF_query, AF_ref) >= 15),
    'genus' (literal + 'genus' rows) or 'v4' (literal + 'v4' rows)."""
    if rule not in EXCLUSION_RULES:
        raise ValueError(f"unknown exclusion rule {rule!r}")
    out = collections.defaultdict(set)
    for r in rows:
        reasons = r["reasons"] if isinstance(r["reasons"], list) else str(r["reasons"]).split(";")
        lit = [x for x in reasons if x in LITERAL_REASONS]
        if rule == "af15" and lit == ["ani95"]:
            afq = float(r["af_query"] or 0)
            afr = float(r["af_ref"] or 0)
            if max(afq, afr) < EXCL_AF_MIN:
                continue
        if lit or (rule in ("genus", "v4") and rule in reasons):
            out[r["src"]].add(r["gid"])
    return out


def exclusion_summary(rows, sources):
    """{rule: {n_genomes, median_per_source, max_per_source}}: excluded panel genomes per source
    under each rule (the source itself included)."""
    out = {}
    for rule in EXCLUSION_RULES:
        d = exclusion_sets(rows, rule)
        n = sorted(len(d.get(s, ())) for s in sources)
        out[rule] = dict(n_genomes=sum(n), median_per_source=n[len(n) // 2] if n else None,
                         max_per_source=n[-1] if n else None)
    return out


def v4_panel_neighbours(srcs, v4_cells, panel, hits_json=HITS_D100):
    """Per source, what its V4 exclude_0.987 cell removed that is a panel genome: {src:
    dict(record_hits, n_ge_tau, saturated, missing, nbrs=[(gid, identity)])} from the source's
    V4 d100 hit record (ampliconKey of the cell), nbrs = panel genomes other than the source with
    identity >= V4_TAU. saturated: the record holds V4_DEPTH hits, all >= V4_TAU, so more genomes
    at >= V4_TAU may exist below its depth (the V4 rule is then a lower bound). Reads the 4 GB
    hits JSON by mmap, decoding only the wanted records (build_fidelity_fixture.mmap_values)."""
    from mag_pipeline.validation.length_study import build_fidelity_fixture as BF
    keys = {v4_cells[s]["ampliconKey"]: s for s in srcs if v4_cells.get(s, {}).get("ampliconKey")}
    t0 = time.time()
    recs = BF.mmap_values(hits_json, sorted(keys), BF.KEY_AMPLICON) if keys else {}
    C.log(f"V4 hit records: {len(recs)} of {len(keys)} read in {time.time() - t0:.0f} s",
          "lenstudy")
    out = {}
    for s in srcs:
        k = (v4_cells.get(s) or {}).get("ampliconKey")
        top = (recs.get(k) or {}).get("top20") or [] if k else []
        ids = [float(h.get("identity") or 0.0) for h in top]
        nb = {}
        for h, x in zip(top, ids):
            g = str(h.get("genome_id"))
            if x >= V4_TAU and g != s and g in panel:
                nb[g] = max(x, nb.get(g, 0.0))
        out[s] = dict(record_hits=len(top), n_ge_tau=sum(1 for x in ids if x >= V4_TAU),
                      saturated=bool(top) and len(top) >= V4_DEPTH and min(ids) >= V4_TAU,
                      missing=k not in recs, nbrs=sorted(nb.items()))
    return out


def stratified_sample(gids, stratum_of, n, seed_key=SEED_KEY):
    """Proportional allocation over strata (largest remainder), CRC32-ordered within a
    stratum. Returns (sorted sample, {stratum: (N, n)})."""
    groups = collections.defaultdict(list)
    for g in gids:
        groups[stratum_of(g) or "unknown"].append(g)
    N = len(gids)
    n = min(n, N)
    quota = {p: n * len(v) / N for p, v in groups.items()}
    alloc = {p: int(math.floor(q)) for p, q in quota.items()}
    rest = n - sum(alloc.values())
    for p in sorted(groups, key=lambda p: (-(quota[p] - alloc[p]), -len(groups[p]), p))[:rest]:
        alloc[p] += 1
    picked = []
    for p, k in alloc.items():
        picked += sorted(groups[p], key=lambda g: zlib.crc32(f"{seed_key}|{g}".encode()))[:k]
    return sorted(picked), {p: (len(groups[p]), alloc[p]) for p in sorted(groups)}


def contig_bp(path=CONTIG_COUNTS):
    out = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["genome_id"]] = int(r["total_bp"])
    return out


def choose_pilot(eligible, n500, sizes, phylum_of, contigs_dir, *, n=30, n_others=70,
                 max_bp=4.0e8, seed_key=SEED_KEY, keep=None):
    """Pilot sources and targets (correctness only). Sources: phylum-stratified among eligible
    genomes <= 6 Mbp with a non-excluded neighbour (80 <= ANI < 95, AF_query >= 15), with quotas
    for sources that have an ANI >= 95 neighbour at AF >= 15 (exclusion must visibly drop hits)
    and sources with no 50-kb contig (window shortfall). Targets: the sources plus, per source,
    up to 2 ANI >= 95 neighbours and the 2 best 80-95 ANI neighbours, within n_others and
    max_bp."""
    def nbrs(s, lo, hi, af=15.0):
        return [r for r in sorted(n500.get(s, []), key=lambda r: (-r[1], r[0]))
                if r[0] != s and lo <= r[1] < hi and r[2] >= af and r[0] in sizes
                and (keep is None or keep(r[0]))]
    pool = [g for g in eligible if sizes.get(g, 9e9) <= 6e6 and nbrs(g, 80, 95)
            and (keep is None or keep(g))]
    order = sorted(pool, key=lambda g: zlib.crc32(f"{seed_key}|pilot|{g}".encode()))
    picked = []
    for g in order:                                   # quota 1: ANI >= 95 neighbour, AF >= 15
        if len(picked) >= 4:
            break
        if nbrs(g, 95, 101):
            picked.append(g)
    short = 0
    for g in order:                                   # quota 2: no contig >= 50 kb
        if short >= 3:
            break
        if g in picked:
            continue
        mx = max((len(s) for _, s in F.load_contigs(os.path.join(contigs_dir, g + ".fna"))),
                 default=0)
        if mx < 50000:
            picked.append(g)
            short += 1
    rest, _ = stratified_sample([g for g in pool if g not in picked], phylum_of,
                                n - len(picked), seed_key + "|pilot")
    sources = sorted(picked + rest)
    others, bp = [], sum(sizes[g] for g in sources)
    cand = []
    for s in sources:
        cand += [r[0] for r in nbrs(s, 95, 101)[:2]] + [r[0] for r in nbrs(s, 80, 95)[:2]]
    for g in cand:
        if g in sources or g in others or len(others) >= n_others:
            continue
        if bp + sizes[g] > max_bp:
            continue
        others.append(g)
        bp += sizes[g]
    return sources, sorted(others), bp


# ================================================================================= prepare
def cmd_prepare(a):
    work = a.work
    os.makedirs(work, exist_ok=True)
    ladder = tuple(int(x) for x in a.ladder.split(","))
    v4 = S.load_v4_cells(a.v4_cells)
    truth_lin = load_truth_lineages(a.truth)
    panel = sorted(C.fasta_stem(p) for p in C.list_fastas(a.contigs))
    panel_set = set(panel)
    C.log(f"panel {len(panel)} genomes; V4 cells {len(v4)}", "lenstudy")
    pg_keys = S.panel_index_keys(a.pgfams)
    eligible = sorted(g for g, c in v4.items() if c["outcome"] in S.POP_OUTCOMES
                      and g in panel_set and g in pg_keys)
    phylum_of = lambda g: (truth_lin.get(g) or {}).get("Phylum")      # noqa: E731
    C.log(f"eligible sources (V4 exclude_0.987 scorable, FASTA, PGFams): {len(eligible)}",
          "lenstudy")
    n500 = read_n500_c100(a.hits_n500)
    sizes = contig_bp(a.contig_counts) if os.path.exists(a.contig_counts) else {}
    targets = panel
    if a.genomes_list:
        sources = sorted({x.strip() for x in open(a.genomes_list) if x.strip()})
        bad = [g for g in sources if g not in eligible]
        if bad:
            raise SystemExit(f"not eligible: {bad[:10]}")
        alloc = {}
    elif a.pilot:
        # pilot genomes with a benchmark_truth lineage only (no taxopy load in the pilot)
        sources, others, tbp = choose_pilot(eligible, n500, sizes, phylum_of, a.contigs,
                                            n=a.n_genomes, n_others=a.pilot_others,
                                            max_bp=a.pilot_max_bp, keep=truth_lin.__contains__)
        targets = sorted(set(sources) | set(others))
        C.log(f"pilot: {len(sources)} sources + {len(others)} other targets = "
              f"{tbp / 1e9:.3f} Gbp", "lenstudy")
        alloc = {}
    else:
        sources, alloc = stratified_sample(eligible, phylum_of, a.n_genomes, a.seed_key)
    if a.targets_list:
        targets = sorted({x.strip() for x in open(a.targets_list) if x.strip()})
    tset = set(targets)
    missing_t = [g for g in sources if g not in tset]
    if missing_t:
        raise SystemExit(f"sources must be targets (self-exclusion is post hoc): {missing_t[:5]}")
    lineages = resolve_lineages(sorted(set(targets) | set(sources)), truth_lin)
    C.write_json(wpath(work, "lineages.json"), lineages)
    v4n = v4_panel_neighbours(sources, v4, panel_set, a.v4_hits)
    ex_rows = exclusion_table(sources, n500, lineages, panel_set,
                              {s: d["nbrs"] for s, d in v4n.items()})
    C.write_tsv(wpath(work, "exclusion.tsv"), ex_rows, EXCL_COLS)

    stratum = collections.Counter(phylum_of(g) or "unknown" for g in eligible)
    sample_c = collections.Counter(phylum_of(g) or "unknown" for g in sources)
    grows, wrows, srows = [], [], []
    q1, q2 = [], []
    for g in sources:
        contigs = F.load_contigs(os.path.join(a.contigs, g + ".fna"))
        lens = [len(s) for _, s in contigs]
        c = v4[g]
        grows.append(dict(gid=g, phylum=phylum_of(g) or "unknown",
                          stratum_N=stratum[phylum_of(g) or "unknown"],
                          stratum_n=sample_c[phylum_of(g) or "unknown"], v4_outcome=c["outcome"],
                          v4_f1=c["f1"], v4_truth_size=c["truth_size"], genome_bp=sum(lens),
                          n_contigs=len(lens), max_contig_bp=max(lens, default=0), role="source",
                          genus=(lineages.get(g) or {}).get("Genus"),
                          v4_record_hits=v4n[g]["record_hits"], v4_saturated=v4n[g]["saturated"]))
        for L in ladder:
            ws = F.sample_windows(os.path.join(a.contigs, g + ".fna"), L, a.windows,
                                  f"{a.seed_key}|{g}", contigs=contigs)
            if ws["reason"]:
                srows.append(dict(src=g, L=L, n_requested=a.windows,
                                  n_realized=len(ws["windows"]),
                                  n_eligible_contigs=ws["n_eligible_contigs"], reason=ws["reason"]))
            for w in ws["windows"]:
                fid = fragment_id(g, L, w["window"])
                wrows.append(dict(fragment=fid, src=g, L=L, window=w["window"],
                                  contig=w["contig"], start=w["start"], end=w["end"],
                                  bp=w["bp"], acgt_bp=w["acgt_bp"]))
                rec = (fid, f"{w['contig']}:{w['start']}-{w['end']}", w["seq"])
                q1.append(rec)
                if L >= F.E2_MIN_LEN:
                    q2.append(rec)
        if a.pilot:
            for L in FLOOR_PROBE:
                ws = F.sample_windows(os.path.join(a.contigs, g + ".fna"), L, 1,
                                      f"{a.seed_key}|{g}", contigs=contigs)
                for w in ws["windows"]:
                    q2.append((f"floorprobe__{g}__L{L}__w0",
                               f"{w['contig']}:{w['start']}-{w['end']}", w["seq"]))
    C.write_tsv(wpath(work, "genomes.tsv"), grows, GENOME_COLS)
    C.write_tsv(wpath(work, "windows.tsv"), wrows, WINDOW_COLS)
    C.write_tsv(wpath(work, "shortfall.tsv"), srows, SHORTFALL_COLS)
    C.write_fasta(wpath(work, "queries_e1.fa"), q1)
    C.write_fasta(wpath(work, "queries_e2.fa"), q2)
    with C.atomic_open(wpath(work, "targets.txt")) as fh:
        for g in targets:
            fh.write(os.path.join(a.contigs, g + ".fna") + "\n")
    cfg = dict(created=C.now_ct(), work=os.path.abspath(work), pilot=a.pilot, ladder=ladder,
               windows_per_genome=a.windows, seed_key=a.seed_key, n_genomes=len(sources),
               n_targets=len(targets), targets_all_panel=(len(targets) == len(panel)),
               n_eligible=len(eligible), allocation=alloc, tau_ani=TAU_ANI,
               excl_af_min=EXCL_AF_MIN, fragment_knobs=F.FRAGMENT_KNOBS,
               variants=VARIANTS, margin=S.MARGIN, bootstrap_B=S.B_BOOT, seed=S.SEED,
               e2_min_len=F.E2_MIN_LEN,
               v4_tau=V4_TAU, exclusion_rules=EXCLUSION_RULES,
               inputs=dict(v4_cells=C.file_stamp(a.v4_cells), truth=C.file_stamp(a.truth),
                           pgfams=C.file_stamp(a.pgfams), contigs_dir=os.path.abspath(a.contigs),
                           v4_hits=C.file_stamp(a.v4_hits),
                           hits_n500=[C.file_stamp(p) for p in
                                      sorted(glob.glob(os.path.join(a.hits_n500, "*.tsv")))]),
               counts=dict(windows=len(wrows), queries_e2=len(q2), shortfall_rows=len(srows),
                           exclusion_rows=len(ex_rows),
                           exclusion_sets=exclusion_summary(ex_rows, sources),
                           sources_without_genus=sorted(
                               g for g in sources if not (lineages.get(g) or {}).get("Genus")),
                           v4_saturated=sorted(g for g in sources if v4n[g]["saturated"]),
                           v4_record_missing=sorted(g for g in sources if v4n[g]["missing"])),
               provenance=C.code_provenance(extra=[__file__, S.__file__]))
    C.write_json(wpath(work, "config.json"), cfg)
    C.log(f"prepared {len(sources)} genomes, {len(wrows)} windows ({len(q2)} for E2), "
          f"{len(targets)} targets, {len(ex_rows)} exclusion rows", "lenstudy")


def read_config(work):
    return C.read_json(wpath(work, "config.json"))


def target_paths(work):
    return [x.strip() for x in open(wpath(work, "targets.txt")) if x.strip()]


# ================================================================================ engines
EXTRAS = {"study": F.STUDY_MM_EXTRA, "production": F.PRODUCTION_MM_EXTRA}


def cmd_map_e1(a):
    work = a.work
    out_dir = wpath(work, a.out_name)
    if a.min_free_gb:
        guard_memory(a.expect_gb, a.min_free_gb)
    summary = F.map_fragments(wpath(work, "queries_e1.fa"), target_paths(work),
                              os.path.join(out_dir, "hits.paf.gz"), preset="map-ont",
                              threads=a.threads, split_index=a.split_index or None,
                              extra=EXTRAS[a.extra], tmp_dir=a.tmp_dir)
    summary.update(extra_name=a.extra, provenance=C.code_provenance())
    C.write_json(os.path.join(out_dir, "map.json"), summary)


def cmd_search_e2(a):
    out_dir = wpath(a.work, "e2")
    summary = F.search_skani(wpath(a.work, "queries_e2.fa"), os.path.join(out_dir, "hits.tsv.gz"),
                             db=a.db, threads=a.threads)
    summary.update(db=os.path.abspath(a.db), provenance=C.code_provenance())
    C.write_json(os.path.join(out_dir, "search.json"), summary)


# ================================================================================== score
def _window_rows(work):
    rows = C.read_tsv(wpath(work, "windows.tsv"))
    for r in rows:
        r["L"] = int(r["L"])
        r["window"] = int(r["window"])
    return rows


def _n_cap(extra):
    ex = list(extra)
    return int(ex[ex.index("-N") + 1]) if "-N" in ex else 5


def _summ(sel):
    if sel is None:
        return dict(best_identity=None, tier="below", n_selected=0, selected=[])
    return dict(best_identity=sel.get("best_identity"), tier=sel.get("tier"),
                n_selected=sel.get("n_selected", 0), selected=F.selected_gids(sel))


def select_paf_engine(paf, map_info, windows, excl, lineage_fn, allowed, variants):
    """{(variant, fragment): (summary, counts)} for a minimap2 engine; windows without a PAF
    row are abstentions."""
    extra = map_info.get("extra") or list(F.PRODUCTION_MM_EXTRA)
    permissive = list(extra) != list(F.PRODUCTION_MM_EXTRA)
    cap = _n_cap(extra)
    wins = {w["fragment"]: w for w in windows}
    out, seen = {}, set()
    for q, qlen, blocks in F.iter_paf(paf):
        w = wins.get(q)
        if w is None:
            continue
        seen.add(q)
        capped = permissive and sum(1 for b in blocks if b.tp == "S") >= cap
        if allowed is not None:
            blocks = [b for b in blocks if b.genome in allowed]
        raw = {b.genome for b in blocks}
        for vname, spec in variants.items():
            ex = excl[spec["exclusion"]].get(w["src"], set())
            surv = [b for b in blocks if b.genome not in ex]
            kept = (F.emulate_mm_filter(surv, **F.PRODUCTION_FILTER)
                    if (spec["emulate"] and permissive) else surv)
            hits = F.aggregate_blocks(kept)
            knobs = dict(F.FRAGMENT_KNOBS, **spec["knobs"])
            rec = F.to_record(q, qlen, hits, lineage_fn, cov_min=knobs["cov_min"])
            sel = F.select_fragment(rec, knobs)
            out[(vname, q)] = (_summ(sel), dict(n_hits_raw=len(raw), n_hits_excluded=len(raw & ex),
                                                n_hits=len(hits), capped=capped,
                                                best_coverage=_best_cov(rec)))
    for q in wins:
        if q not in seen:
            for vname in variants:
                out[(vname, q)] = (_summ(None), dict(n_hits_raw=0, n_hits_excluded=0, n_hits=0,
                                                     capped=False, best_coverage=None))
    return out


def _best_cov(rec):
    L = rec["asv_len"]
    return max((min(h["aligned_len"] / L, 1.0) for h in rec["top20"]), default=None)


def select_skani_engine(tsv, windows, excl, lineage_fn, allowed, variants):
    wins = {w["fragment"]: w for w in windows if w["L"] >= F.E2_MIN_LEN}
    lengths = {q: w["L"] for q, w in wins.items()}
    raw = {}
    with C.open_text(tsv) as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        rows = [r for r in rdr if r["Query_name"].split()[0] in wins]
    tmp = collections.defaultdict(list)
    for r in rows:
        tmp[r["Query_name"].split()[0]].append(r)
    for q, rs in tmp.items():
        hits = {}
        for r in rs:
            g = F.ref_genome_of(r["Ref_file"])
            if allowed is not None and g not in allowed:
                continue
            ani, afq = float(r["ANI"]), float(r["Align_fraction_query"])
            L = lengths[q]
            ident, aln = ani / 100.0, int(round(afq / 100.0 * L))
            if g not in hits or ident * aln > hits[g]["score"]:
                hits[g] = dict(aligned_len=aln, identity=ident, score=ident * aln,
                               matches=ident * aln, n_blocks=None, ani=ani, af_query=afq,
                               af_ref=float(r["Align_fraction_ref"]))
        raw[q] = hits
    out = {}
    for q, w in wins.items():
        hits_all = raw.get(q, {})
        for vname, spec in variants.items():
            ex = excl[spec["exclusion"]].get(w["src"], set())
            hits = {g: h for g, h in hits_all.items() if g not in ex}
            knobs = dict(F.FRAGMENT_KNOBS, **spec["knobs"])
            rec = F.to_record(q, w["L"], hits, lineage_fn, cov_min=knobs["cov_min"])
            sel = F.select_fragment(rec, knobs)
            out[(vname, q)] = (_summ(sel), dict(n_hits_raw=len(hits_all),
                                                n_hits_excluded=len(set(hits_all) & ex),
                                                n_hits=len(hits), capped=False,
                                                best_coverage=_best_cov(rec)))
    return out


def load_exclusions(work):
    """{rule: {src: set(gid)}} for every EXCLUSION_RULES rule. An exclusion.tsv written before
    the genus / v4 rows existed gives those rules the literal sets: re-run prepare."""
    rows = C.read_tsv(wpath(work, "exclusion.tsv"))
    return {rule: exclusion_sets(rows, rule) for rule in EXCLUSION_RULES}


def cmd_score(a):
    work = a.work
    cfg = read_config(work)
    windows = _window_rows(work)
    excl = load_exclusions(work)
    lineages = C.read_json(wpath(work, "lineages.json"))
    lineage_fn = lineages.get
    allowed = None if cfg.get("targets_all_panel") else {C.fasta_stem(p)
                                                         for p in target_paths(work)}
    genomes = {r["gid"]: r for r in C.read_tsv(wpath(work, "genomes.tsv"))}
    t0 = time.time()
    sels = {}
    engines = [e for e in a.engines.split(",") if e]
    for eng in engines:
        kind = ENGINES[eng]
        variants = collections.OrderedDict((k, v) for k, v in VARIANTS.items()
                                           if kind in v.get("kinds", (kind,)))
        if kind == "paf":
            paf = wpath(work, eng, "hits.paf.gz")
            if not os.path.exists(paf):
                C.log(f"{eng}: no {paf}; skipped", "lenstudy")
                continue
            info = C.read_json(wpath(work, eng, "map.json"))
            sels[eng] = select_paf_engine(paf, info, windows, excl, lineage_fn, allowed, variants)
        else:
            tsv = wpath(work, eng, "hits.tsv.gz")
            if not os.path.exists(tsv):
                C.log(f"{eng}: no {tsv}; skipped", "lenstudy")
                continue
            sels[eng] = select_skani_engine(tsv, windows, excl, lineage_fn, allowed, variants)
        C.log(f"{eng}: {len(sels[eng])} selections ({time.time() - t0:.0f} s)", "lenstudy")
    need = set(genomes)
    for d in sels.values():
        for summ, _ in d.values():
            need |= set(summ["selected"])
    pgf = S.load_pgfams(a.pgfams, want=need)
    v4 = {g: dict(truth_size=int(r["v4_truth_size"])) for g, r in genomes.items()}
    bad = S.check_truth_sizes(sorted(genomes), pgf, v4)
    if bad and not a.allow_truth_mismatch:
        raise SystemExit(f"{len(bad)} sources whose panel PGFam set size differs from the V4 "
                         f"cell's truth_size, e.g. {bad[:5]} (--allow-truth-mismatch to go on)")
    wins = {w["fragment"]: w for w in windows}
    cells = []
    for eng, d in sels.items():
        for (vname, q), (summ, cnt) in sorted(d.items()):
            w = wins[q]
            sel = {"selected": [{"genome_id": g} for g in summ["selected"]],
                   "tier": summ["tier"], "n_selected": summ["n_selected"],
                   "best_identity": summ["best_identity"]}
            c = S.score_selection(q, w["src"], sel, pgf, label=f"L{w['L']}")
            cells.append(dict(engine=eng, variant=vname, fragment=q, src=w["src"], L=w["L"],
                              window=w["window"], n_hits_raw=cnt["n_hits_raw"],
                              n_hits_excluded=cnt["n_hits_excluded"], n_hits=cnt["n_hits"],
                              capped=cnt["capped"], best_identity=summ["best_identity"],
                              best_coverage=cnt["best_coverage"], tier=summ["tier"],
                              n_selected=summ["n_selected"], selected=summ["selected"],
                              truth_size=c["truth_size"], pred_size=c["pred_size"],
                              intersection=c["intersection"], recall=c["recall"],
                              precision=c["precision"], f1=c["f1"], jaccard=c["jaccard"],
                              outcome=c["outcome"]))
    C.write_tsv(wpath(work, "cells.tsv.gz"), cells, CELL_COLS)
    oc = collections.Counter((c["engine"], c["variant"], c["outcome"]) for c in cells)
    C.write_json(wpath(work, "score.json"), dict(
        finished=C.now_ct(), seconds=round(time.time() - t0, 1), engines=list(sels),
        n_cells=len(cells), truth_size_mismatches=bad, n_pgfam_genomes=len(pgf),
        outcomes={f"{e}|{v}|{o}": n for (e, v, o), n in sorted(oc.items())},
        restricted_to_targets=allowed is not None, provenance=C.code_provenance()))
    C.log(f"scored {len(cells)} cells in {time.time() - t0:.0f} s", "lenstudy")


# ================================================================================= checks
def _block_key(b):
    return (b.target, b.qs, b.qe, b.strand, b.ts, b.te, b.matches, b.blen, b.AS)


def compare_pafs(p1, p2):
    a = {q: sorted(map(_block_key, bl)) for q, _, bl in F.iter_paf(p1)}
    b = {q: sorted(map(_block_key, bl)) for q, _, bl in F.iter_paf(p2)}
    qs = set(a) | set(b)
    same = sum(1 for q in qs if a.get(q) == b.get(q))
    diff = sorted(q for q in qs if a.get(q) != b.get(q))
    return dict(n_queries=len(qs), identical=same, differing=len(diff), examples=diff[:10],
                lines=(sum(map(len, a.values())), sum(map(len, b.values()))))


def selection_agreement(work, paf_a, paf_b, extra=F.STUDY_MM_EXTRA):
    """Primary-variant selections from two PAFs of the same windows: how many agree."""
    cfg = read_config(work)
    windows = _window_rows(work)
    excl = load_exclusions(work)
    lineages = C.read_json(wpath(work, "lineages.json"))
    allowed = None if cfg.get("targets_all_panel") else {C.fasta_stem(p)
                                                         for p in target_paths(work)}
    prim = collections.OrderedDict(primary=VARIANTS["primary"])
    info = dict(extra=list(extra))
    sa = select_paf_engine(paf_a, info, windows, excl, lineages.get, allowed, prim)
    sb = select_paf_engine(paf_b, info, windows, excl, lineages.get, allowed, prim)
    diff = sorted(k[1] for k in sa if sa[k][0]["selected"] != sb[k][0]["selected"])
    return dict(n_windows=len(sa), selection_equal=len(sa) - len(diff), differing=diff[:20],
                differing_detail={q: (sa[("primary", q)][0]["selected"],
                                      sb[("primary", q)][0]["selected"]) for q in diff[:10]})


def cmd_check_split(a):
    """The study's split-index map (e1, -I as given to map-e1) against a one-part index of the
    same targets (both --split-prefix): block-level identity, and primary-variant selections."""
    work = a.work
    out = wpath(work, "e1_single", "hits.paf.gz")
    if a.reuse and os.path.exists(out):
        s = C.read_json(wpath(work, "e1_single", "compare.json")).get("single")
    else:
        s = F.map_fragments(wpath(work, "queries_e1.fa"), target_paths(work), out,
                            preset="map-ont", threads=a.threads, split_index=None,
                            extra=F.STUDY_MM_EXTRA)
    res = compare_pafs(wpath(work, "e1", "hits.paf.gz"), out)
    res["selection"] = selection_agreement(work, wpath(work, "e1", "hits.paf.gz"), out)
    res.update(single=s, split=C.read_json(wpath(work, "e1", "map.json")))
    C.write_json(wpath(work, "e1_single", "compare.json"), res)
    C.log(f"split vs single: {res['identical']}/{res['n_queries']} queries block-identical; "
          f"primary selections equal {res['selection']['selection_equal']}/"
          f"{res['selection']['n_windows']}", "lenstudy")


def cmd_check_exclusion(a):
    """Per source: map its windows with the frozen flags against the targets minus its
    excluded genomes (the production scenario the post-hoc exclusion stands for), then compare
    aggregated hits and selections with the study path (permissive map + exclusion +
    emulation) and with the naive path (frozen-flag map + exclusion)."""
    work = a.work
    windows = _window_rows(work)
    excl = load_exclusions(work)["literal"]
    lineages = C.read_json(wpath(work, "lineages.json"))
    tpaths = {C.fasta_stem(p): p for p in target_paths(work)}
    seqs = {n: s for n, _, s in C.read_fasta(wpath(work, "queries_e1.fa"))}
    by_src = collections.defaultdict(list)
    for w in windows:
        by_src[w["src"]].append(w["fragment"])
    study = {}
    for q, qlen, blocks in F.iter_paf(wpath(work, "e1", "hits.paf.gz")):
        study[q] = (qlen, blocks)
    naive = {}
    npaf = wpath(work, "e1_naive", "hits.paf.gz")
    if os.path.exists(npaf):
        for q, qlen, blocks in F.iter_paf(npaf):
            naive[q] = (qlen, blocks)
    srcs = sorted(by_src)[:a.max_sources] if a.max_sources else sorted(by_src)
    res = dict(per_window=[], sources=len(srcs))
    for s in srcs:
        d = wpath(work, "check_exclusion", s)
        os.makedirs(d, exist_ok=True)
        qfa = os.path.join(d, "q.fa")
        C.write_fasta(qfa, [(f, seqs[f]) for f in by_src[s]])
        tg = [p for g, p in sorted(tpaths.items()) if g not in excl.get(s, set())]
        if not (a.reuse and os.path.exists(os.path.join(d, "phys.paf.gz"))):
            F.map_fragments(qfa, tg, os.path.join(d, "phys.paf.gz"), threads=a.threads,
                            split_index=a.split_index or None, extra=F.PRODUCTION_MM_EXTRA)
        phys = {q: (ql, bl) for q, ql, bl in F.iter_paf(os.path.join(d, "phys.paf.gz"))}
        for f in by_src[s]:
            L = int(f.split("__L")[1].split("__")[0])
            ex = excl.get(s, set())

            def hits_of(src_map, emulate):
                if f not in src_map:
                    return {}
                bl = [b for b in src_map[f][1] if b.genome not in ex]
                if emulate:
                    bl = F.emulate_mm_filter(bl, **F.PRODUCTION_FILTER)
                return F.aggregate_blocks(bl)

            hp, hs = hits_of(phys, False), hits_of(study, True)
            hn = hits_of(naive, False) if naive else None

            def sel_of(h):
                return F.selected_gids(F.select_fragment(F.to_record(f, L, h, lineages.get)))
            sp, ss = sel_of(hp), sel_of(hs)
            row = dict(fragment=f, src=s, L=L, n_hits_phys=len(hp), n_hits_study=len(hs),
                       hits_equal=(hp == hs), selection_equal=(sorted(sp) == sorted(ss)),
                       phys_selected=sp, study_selected=ss)
            if hn is not None:
                sn = sel_of(hn)
                row.update(n_hits_naive=len(hn), naive_hits_equal=(hp == hn),
                           naive_selection_equal=(sorted(sp) == sorted(sn)), naive_selected=sn)
            res["per_window"].append(row)
    pw = res["per_window"]
    res["summary"] = dict(
        n_windows=len(pw),
        study_hits_equal=sum(r["hits_equal"] for r in pw),
        study_selection_equal=sum(r["selection_equal"] for r in pw),
        naive_hits_equal=sum(r.get("naive_hits_equal", False) for r in pw) if naive else None,
        naive_selection_equal=(sum(r.get("naive_selection_equal", False) for r in pw)
                               if naive else None),
        phys_resolved=sum(1 for r in pw if r["phys_selected"]),
        study_resolved=sum(1 for r in pw if r["study_selected"]),
        naive_resolved=(sum(1 for r in pw if r.get("naive_selected")) if naive else None))
    C.write_json(wpath(work, "check_exclusion.json"), res)
    C.log(f"exclusion check: {res['summary']}", "lenstudy")


def cmd_report(a):
    from mag_pipeline.validation.length_study import report as R
    R.write_report(a.work, png=not a.no_png)


# =================================================================================== CLI
def main(argv=None):
    ap = argparse.ArgumentParser(prog="length_study", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def add(name, fn, help_):
        p = sub.add_parser(name, help=help_)
        p.add_argument("--work", default=WORK_DEFAULT, help="study directory (default work/full)")
        p.set_defaults(fn=fn)
        return p

    p = add("prepare", cmd_prepare, "sample genomes, exclusion table, windows, queries")
    p.add_argument("--n-genomes", type=int, default=1000)
    p.add_argument("--windows", type=int, default=3)
    p.add_argument("--ladder", default=",".join(map(str, LADDER)))
    p.add_argument("--seed-key", default=SEED_KEY)
    p.add_argument("--genomes-list", help="explicit source genome ids (one per line)")
    p.add_argument("--targets-list", help="explicit target genome ids (default: whole panel)")
    p.add_argument("--pilot", action="store_true",
                   help="pilot sources (quotas) and targets (sources + neighbours)")
    p.add_argument("--pilot-others", type=int, default=70)
    p.add_argument("--pilot-max-bp", type=float, default=4.0e8)
    p.add_argument("--contigs", default=F.PANEL_CONTIGS)
    p.add_argument("--hits-n500", default=HITS_N500)
    p.add_argument("--truth", default=TRUTH)
    p.add_argument("--v4-cells", default=S.V4_CELLS)
    p.add_argument("--v4-hits", default=HITS_D100,
                   help="V4 d100 hit records (for the excl_v4 variant; read by mmap)")
    p.add_argument("--pgfams", default=S.PGFAM_PANEL)
    p.add_argument("--contig-counts", default=CONTIG_COUNTS)

    p = add("map-e1", cmd_map_e1, "minimap2 of every window against the targets")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--split-index", default="4G", help="minimap2 -I (empty: single index)")
    p.add_argument("--extra", choices=sorted(EXTRAS), default="study")
    p.add_argument("--out-name", default="e1")
    p.add_argument("--tmp-dir", default=None, help="--split-prefix directory (default in work)")
    p.add_argument("--min-free-gb", type=float, default=0,
                   help="refuse to start unless MemAvailable >= expect + this")
    p.add_argument("--expect-gb", type=float, default=25,
                   help="memory reserved for minimap2; under a systemd unit pass its MemoryMax "
                        "(run_stages.sh: MEM_CAP_GB), so the unit can never eat the reserve")

    p = add("search-e2", cmd_search_e2, "skani search of the >= 1 kb windows")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--db", default=F.PANEL_SKANI_DB)

    p = add("score", cmd_score, "selection from stored hits + gene-capture cells")
    p.add_argument("--engines", default="e1,e2")
    p.add_argument("--pgfams", default=S.PGFAM_PANEL)
    p.add_argument("--allow-truth-mismatch", action="store_true")

    p = add("report", cmd_report, "statistics, L*, report.json / REPORT.md / curves.png")
    p.add_argument("--no-png", action="store_true")

    p = add("check-split", cmd_check_split, "pilot: split vs single index, same flags")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--reuse", action="store_true", help="reuse an existing e1_single PAF")

    p = add("check-exclusion", cmd_check_exclusion, "pilot: physical vs post-hoc exclusion")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--split-index", default="100M")
    p.add_argument("--max-sources", type=int, default=0)
    p.add_argument("--reuse", action="store_true",
                   help="reuse existing per-source phys.paf.gz (they depend only on the queries, "
                        "targets and literal exclusion, not on aggregation or selection)")

    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main() or 0)
