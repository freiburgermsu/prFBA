#!/usr/bin/env python
"""Read arm of the step-7 length study (mag_pipeline DESIGN.md 8.1 rule; queued by DESIGN 8.3's
decision of 2026-12-03 CST that reads stay out of step 7 on the engine ground).

Question. Does a 2 x 150 read pair, mapped as production maps reads (minimap2 -x sr with
cluster.READ_MM_EXTRA: -c -N 50 -p 0.5 --secondary=yes --frag=no, the mates aggregated per
genome and joined by cluster.merge_mates), resolve to references whose gene capture is
non-inferior to V4 exclude_0.987 by DESIGN 8.1's rule (paired conditional F1, fragment - V4,
95% percentile bootstrap, B 2000, rng 1729, holds when n >= 20 paired genomes and CI lo > -0.02)?

    cd ~/Documents/prFBA
    PY=~/Documents/py_venv/bin/python
    M="-m mag_pipeline.validation.length_study.read_arm"
    $PY $M prepare --work W [--pilot]      # genomes, exclusion, targets, pairs.fa
    $PY $M map     --work W --threads 12 --split-index 4G --min-free-gb 40 --expect-gb 44
    $PY $M score   --work W
    $PY $M report  --work W
  map's memory guard (refuse unless MemAvailable >= expect + min-free) is on by default for a
  full arm (--min-free-gb 40, FM's rule; --expect-gb 44, the launcher's MemoryMax) and off by
  default for a pilot (<= 0.4 Gbp of targets, ~2 GB); --min-free-gb 0 switches it off.
  pilot-only checks:
    $PY $M check-exclusion --work W        # per source: production flags against the targets
                                           # minus its excluded genomes vs the post-hoc path
    $PY $M explain --work W --pair <gid>__p<i> [--variant excl_v4]   # one pair, end to end
The full run is launched by run_read_arm_fm.sh (a systemd user unit; not by its author).

Design (mirrors study.py and imports its functions; nothing here re-implements them):
  genomes   the full study's common set (work/full: genomes with >= 1 window at every ladder
            length, report.compute's rule; checked against report.json meta.n_common = 920),
            with the same V4 cells (genomes.tsv), exclusion table (exclusion.tsv, rows of these
            sources), lineages and targets (targets.txt: the whole 9,997-genome panel).
  variants  excl_v4 (the deciding variant, report.DECIDING) first; primary (literal), excl_genus
            and excl_af15 reported beside it (study.VARIANTS entries, FRAGMENT_KNOBS).
  pairs     PAIRS_PER_GENOME = 10 per genome, pair i drawn by cluster_sim's simulator
            (simulate.simulate_pairs, one pair per call: insert N(300, 30) clipped to [160,
            contig], mate 1 = the fragment's first 150 bp, mate 2 = the reverse complement of its
            last 150 bp, 0.5% substitutions) from numpy default_rng(CRC32('lenstudy-readarm|
            <gid>|<i>')), so pair i does not depend on how many pairs are drawn. pairs.fa names
            the mates '<gid>__p<i>/1' and '/2'; pairs.tsv holds the truth (contig, start,
            insert, strand).
  mapping   like study map-e1: permissive (fragsearch.STUDY_MM_EXTRA -c -N 1000 -p 0.01 with
            the read flags --secondary=yes --frag=no, preset sr), split index -I 4G
            --split-prefix against the targets, so one mapping serves every variant.
  selection per variant and pair: drop the source's excluded genomes from each mate's blocks,
            re-apply production's minimap2 selection per mate (fragsearch.emulate_mm_filter with
            READ_FILTER: -p 0.5, -N 50 from cluster.READ_MM_EXTRA, mask_level 0.5 and min_diff
            = 2k = 42, minimap2's mm_select_sub argument for the sr preset's k = 21; map-ont's
            PRODUCTION_FILTER uses 30 = 2 x 15), aggregate each mate per genome
            (cluster.genome_hits = fragsearch.aggregate_blocks), merge the mates per genome
            (cluster.merge_mates: score summed, identity = (m1 + m2) / (b1 + b2), b the aligned
            columns, gaps excluded) into one fragment of length len(mate 1) + len(mate 2) whose
            aligned_len is the mates' aligned_len summed and capped at that length;
            fragsearch.to_record -> select_fragment(FRAGMENT_KNOBS) -> scorer.score_selection
            (PGFam union of the selected references vs the source's PGFams).
  genome    a genome's 10 pairs are aggregated as the study aggregates its windows at one L
            (scorer.genome_table, report.ladder_rows): conditional F1 over its ok pairs; it
            answers when any pair is ok; population F1 with abstentions scored 0. Paired with
            its V4 cell by scorer.pairs_for / paired_stats (B 2000, seed 1729, margin 0.02,
            MIN_PAIRS 20). The same numbers over the first 3 pairs of every genome ('first 3
            pairs') are reported for a like-for-like comparison with the study's 3 windows.
  report    one row 'pair 2x150 (sr)' (n paired, fragment F1, V4 F1, diff, CI, holds, pair
            resolve, single-pair resolve, genome answer, population view) beside E1's 150 and
            300 bp rows, taken from the study's report.json (common view) and recomputed on
            the arm's genomes from the study's cells.tsv.gz (they must agree when the arm's
            genomes are the common set).
  verdict   read from VERDICT_ROW, the all-pairs row 'pair 2x150 (sr)', under the deciding
            variant (report.json 'verdict', REPORT.md's Answer line). The first-3-pairs row (the
            study's estimand: 3 fragments per genome) is reported beside it as 'like_for_like'
            and does not enter the verdict; REPORT.md says when the two rows disagree.
Outputs (under --work; nothing outside it is written): config.json, genomes.tsv, exclusion.tsv,
lineages.json, targets.txt, pairs.fa, pairs.tsv, hits.paf.gz + map.json, cells.tsv.gz +
score.json, report.json + REPORT.md (+ check_exclusion.json, check_exclusion/ in the pilot).

Caveats the report repeats: a genome hit by one mate only covers at most 150 of 300 bp, so with
cov_min 0.5 it covers only when that mate aligns end to end; 10 pairs per genome vs the study's
3 windows (hence the first-3-pairs row); sr pairs vs map-ont windows (E1's rows), and the pairs
carry the simulator's 0.5% substitutions (simulate.SUB_RATE) while E1's windows are exact
substrings of the source (fragsearch.sample_windows), so beside E1 the error model differs as
well as the engine; when > 50 secondaries of a mate tie, minimap2's hash order and the
emulation's order (s1, ms, query start, target) can keep different genomes at the -N 50 cap
(cells column prod_capped counts the pairs whose emulated cap truncated anything).
Limit of the post-hoc path: it equals physical exclusion (production's flags against the targets
minus the excluded genomes) only while (a) no mate reaches the permissive -N 1000 cap (cells
column capped) and (b) the excluded genomes do not lift any of a mate's minimizers above sr's
fixed occurrence cutoff (minimap2 2.28 -x sr: mid_occ 1000, counted per -I index part; a 4G
part holds about 1,100 panel genomes). A seed that crosses the cutoff only because of the
excluded genomes is dropped by the permissive map but kept by production's; minimap2 re-chains
with max_occ 5000 only when a mate has no chain at all, so a hit to a kept genome that needs
such seeds is lost while the source and its excluded relatives are still found, and nothing in
the PAF shows it (capped stays false, the rl tag 0: test_read_arm's 998 / 999-copy toy). The
pilot (88 targets, 0.27 GB; 1.14-1.25 occurrences per minimizer on average in its two index
parts) is far below that regime; at panel scale the effect (multi-copy conserved regions: rRNA
operons, IS elements) is unmeasured.
"""
from __future__ import annotations

import argparse
import collections
import csv
import os
import time

from mag_pipeline import cluster as CL
from mag_pipeline import common as C
from mag_pipeline import fragsearch as F
from mag_pipeline.validation.cluster_sim import simulate as SIM
from mag_pipeline.validation.length_study import report as R
from mag_pipeline.validation.length_study import scorer as S
from mag_pipeline.validation.length_study import study as ST

HERE = os.path.dirname(os.path.abspath(__file__))
STUDY_WORK = ST.WORK_DEFAULT                              # work/full
WORK_DEFAULT = os.path.join(HERE, "work", "read_arm")
PILOT_WORK = os.path.join(HERE, "work", "read_arm_pilot")
SEED_KEY = "lenstudy-readarm"
PILOT_SEED_KEY = "lenstudy-readarm-pilot"
PAIRS_PER_GENOME = 10
FIRST_N = 3                                              # the study's windows per genome
ENGINE = "pair_sr"
ENGINE_FIRST = "pair_sr_first3"
LABEL = "pair 2x150 (sr)"
LABEL_FIRST = "pair 2x150 (sr), first 3 pairs"
#: the row the verdict is read from (all PAIRS_PER_GENOME pairs of a genome); LABEL_FIRST is
#: reported beside it ('like_for_like') and never enters the verdict
VERDICT_ROW = LABEL
E1_LS = (150, 300)
#: every pair is aggregated at this length (2 x 150: a common-set genome has a >= 50 kb contig,
#: so no insert is clipped below 150); a pair of another length is counted, not dropped
PAIR_L = 2 * SIM.READ_LEN
PRESET = CL.READ_PRESET                                  # 'sr'
#: the production read flags this study ran with: step 8's -c -N 50 -p 0.5 --secondary=yes --frag=no. Step 8 moved to
#: -N 1000 on 2026-12-10 (cluster.STEP8_N_CAP); the study keeps the flags it used, so its results stay reproducible.
STUDY_PRODUCTION_READ_MM_EXTRA = (*F.PRODUCTION_MM_EXTRA, "--secondary=yes", "--frag=no")
#: what production adds to the frozen flags for reads (--secondary=yes --frag=no)
READ_ADDED = tuple(STUDY_PRODUCTION_READ_MM_EXTRA[len(F.PRODUCTION_MM_EXTRA):])
assert tuple(CL.READ_MM_EXTRA[len(CL.CONTIG_MM_EXTRA):]) == READ_ADDED
#: the permissive mapping: study flags (-c -N 1000 -p 0.01) + the read flags
READ_STUDY_MM_EXTRA = (*F.STUDY_MM_EXTRA, *READ_ADDED)
SR_K = 21                                                # minimap2 2.28 -x sr: k 21, w 11
KEEP_FREE_GB = 40              # FM keeps this much memory available (CLAUDE.md): map's default
MAP_EXPECT_GB = 44             # the launcher's MemoryMax: ceil(1.5 x refdb.part_rss_gb('4G'))


def _flag(extra, name, typ):
    ex = list(extra)
    return typ(ex[ex.index(name) + 1])


#: production's minimap2 selection for reads, re-applied after exclusion (emulate_mm_filter):
#: -p / -N from cluster.READ_MM_EXTRA; min_diff = mm_select_sub's 2k for the sr preset
READ_FILTER = dict(F.PRODUCTION_FILTER, pri_ratio=_flag(STUDY_PRODUCTION_READ_MM_EXTRA, "-p", float),
                   best_n=_flag(STUDY_PRODUCTION_READ_MM_EXTRA, "-N", int), min_diff=2 * SR_K)
VARIANT_NAMES = ("excl_v4", "primary", "excl_genus", "excl_af15")
VARIANTS = collections.OrderedDict((v, ST.VARIANTS[v]) for v in VARIANT_NAMES)
DECIDING = R.DECIDING["variant"]
assert DECIDING == VARIANT_NAMES[0] and set(VARIANT_NAMES) == set(ST.EXCLUSION_VARIANTS)
CELL_COLS = (*ST.CELL_COLS, "n_mates_hit", "n_mates_anchor", "prod_capped")
PAIR_COLS = ("pair", "src", "i", "contig", "start", "insert", "strand", "len1", "len2",
             "n_sub")
STUDY_FILES = ("config.json", "genomes.tsv", "windows.tsv", "exclusion.tsv", "lineages.json",
               "targets.txt", "report.json")


def wpath(work, *parts):
    return os.path.join(work, *parts)


def read_config(work):
    return C.read_json(wpath(work, "config.json"))


def pair_id(gid, i):
    return f"{gid}__p{i}"


def split_pair(name):
    """'<gid>__p<i>' -> (gid, i)."""
    src, _, i = name.rpartition("__p")
    if not src or not i.isdigit():
        raise ValueError(f"not a read-arm pair name: {name!r}")
    return src, int(i)


# ================================================================================== inputs
def common_set(study_work, ladder):
    """The study's common genome set (report.compute): its genomes with >= 1 window at every
    ladder length."""
    common = {r["gid"] for r in C.read_tsv(wpath(study_work, "genomes.tsv"))}
    by_L = collections.defaultdict(set)
    for w in C.read_tsv(wpath(study_work, "windows.tsv")):
        by_L[int(w["L"])].add(w["src"])
    for L in ladder:
        common &= by_L[int(L)]
    return common


def simulate_genome_pairs(gid, contigs, n, seed_key=SEED_KEY):
    """[(i, mate1, mate2, truth)] for pairs 0..n-1 of one genome: pair i is simulate_pairs(...,
    1, rng_for(seed_key, gid, i)), so it does not depend on n. contigs [(name, str|bytes)]."""
    cb = [(nm, s.encode() if isinstance(s, str) else s) for nm, s in contigs]
    out = []
    for i in range(n):
        r1, r2, t = SIM.simulate_pairs(cb, 1, SIM.rng_for(seed_key, gid, i))
        out.append((i, r1[0].decode(), r2[0].decode(),
                    dict(contig=cb[int(t["contig"][0])][0], start=int(t["start"][0]),
                         insert=int(t["insert"][0]), strand="-" if bool(t["strand"][0]) else "+",
                         n_sub=int(t["n_sub"]))))
    return out


def choose_pilot(common, genomes, excl_rows, n500, tbytes, *, n=20, max_bp=4.0e8,
                 max_genome_bp=6.0e6, n_relatives=3, n_excluded=2, seed_key=PILOT_SEED_KEY):
    """Pilot sources and targets. Candidates: common-set genomes of <= max_genome_bp with at
    least one relative that the deciding (excl_v4) rule keeps (whole-genome ANI 80-95 with
    AF_query >= 15 in the c100 rows of hits_n500, study.choose_pilot's neighbour); n of them
    phylum-stratified (study.stratified_sample). Targets, within max_bp of FASTA bytes, added
    in rounds: the
    sources, each source's best kept relative, its best excluded genome (so post-hoc exclusion
    has something to remove), then the further relatives and excluded genomes (up to
    n_relatives / n_excluded each). Returns (sources, targets, info)."""
    v4ex = ST.exclusion_sets(excl_rows, "v4")
    rel, exn = {}, {}
    for s in sorted(common):
        if int(genomes[s]["genome_bp"]) > max_genome_bp or s not in tbytes:
            continue
        ex = v4ex.get(s, set())
        rows = sorted(n500.get(s, []), key=lambda r: (-r[1], r[0]))
        kept = [g for g, ani, afq, afr in rows if g != s and g not in ex and g in tbytes
                and 80.0 <= ani < ST.TAU_ANI and afq >= ST.EXCL_AF_MIN]
        if kept:
            rel[s] = kept[:n_relatives]
            exn[s] = [g for g, *_ in rows if g != s and g in ex and g in tbytes][:n_excluded]
    sources, alloc = ST.stratified_sample(sorted(rel), lambda g: genomes[g]["phylum"], n,
                                          seed_key)
    targets, used = [], 0

    def add(g):
        nonlocal used
        if g in targets_set or used + tbytes[g] > max_bp:
            return False
        targets.append(g)
        targets_set.add(g)
        used += tbytes[g]
        return True
    targets_set = set()
    for s in sources:
        if not add(s):
            raise SystemExit(f"the pilot sources alone exceed {max_bp / 1e9:.2f} Gbp")
    rounds = [[rel[s][:1] for s in sources], [exn[s][:1] for s in sources],
              [rel[s][1:] for s in sources], [exn[s][1:] for s in sources]]
    skipped = 0
    for rnd in rounds:
        for gs in rnd:
            for g in gs:
                if g not in targets_set and not add(g):
                    skipped += 1
    info = dict(n_candidates=len(rel), allocation=alloc, target_bytes=used,
                n_skipped_for_budget=skipped,
                kept_relatives={s: [g for g in rel[s] if g in targets_set] for s in sources},
                excluded_targets={s: [g for g in exn[s] if g in targets_set] for s in sources})
    return sources, sorted(targets), info


def cmd_prepare(a):
    work, study = a.work, a.study
    os.makedirs(work, exist_ok=True)
    scfg = ST.read_config(study)
    rep = C.read_json(wpath(study, "report.json"))
    if (rep.get("meta") or {}).get("pilot") or scfg.get("pilot"):
        raise SystemExit(f"{study} is a pilot study: the read arm mirrors the full study")
    common = common_set(study, scfg["ladder"])
    if len(common) != rep["meta"]["n_common"]:
        raise SystemExit(f"common set {len(common)} != report.json meta.n_common "
                         f"{rep['meta']['n_common']}: the study changed since its report")
    genomes = {r["gid"]: r for r in C.read_tsv(wpath(study, "genomes.tsv"))}
    ex_all = C.read_tsv(wpath(study, "exclusion.tsv"))
    lineages = C.read_json(wpath(study, "lineages.json"))
    contigs_dir = scfg["inputs"]["contigs_dir"]
    study_targets = ST.target_paths(study)
    pilot_info = None
    if a.pilot:
        tbytes = {C.fasta_stem(p): os.path.getsize(p) for p in study_targets}
        n500 = ST.read_n500_c100(a.hits_n500, srcs=common)
        sources, tg, pilot_info = choose_pilot(common, genomes, ex_all, n500, tbytes,
                                               n=a.n_genomes, max_bp=a.max_target_bp)
        tdir = {C.fasta_stem(p): p for p in study_targets}
        targets = [tdir[g] for g in tg]
    else:
        sources = sorted(common)
        targets = study_targets
    srcset = set(sources)
    tgids = {C.fasta_stem(p) for p in targets}
    missing = sorted(srcset - tgids)
    if missing:
        raise SystemExit(f"sources must be targets (self-exclusion is post hoc): {missing[:5]}")
    C.write_tsv(wpath(work, "genomes.tsv"), [genomes[g] for g in sources], ST.GENOME_COLS)
    C.write_tsv(wpath(work, "exclusion.tsv"), [r for r in ex_all if r["src"] in srcset],
                ST.EXCL_COLS)
    C.write_json(wpath(work, "lineages.json"),
                 {g: lineages[g] for g in sorted(tgids | srcset) if g in lineages})
    with C.atomic_open(wpath(work, "targets.txt")) as fh:
        fh.write("".join(p + "\n" for p in targets))
    recs, rows, t0 = [], [], time.time()
    for g in sources:
        contigs = F.load_contigs(os.path.join(contigs_dir, g + ".fna"))
        for i, m1, m2, t in simulate_genome_pairs(g, contigs, a.pairs, a.seed_key):
            p = pair_id(g, i)
            recs += [(f"{p}/1", m1), (f"{p}/2", m2)]
            rows.append(dict(pair=p, src=g, i=i, len1=len(m1), len2=len(m2), **t))
    C.write_fasta(wpath(work, "pairs.fa"), recs)
    C.write_tsv(wpath(work, "pairs.tsv"), rows, PAIR_COLS)
    tb = sum(os.path.getsize(p) for p in targets)
    cfg = dict(
        created=C.now_ct(), work=os.path.abspath(work), pilot=bool(a.pilot),
        question=("2 x 150 read pairs mapped as production maps reads (sr, "
                  "cluster.READ_MM_EXTRA) vs V4 exclude_0.987, DESIGN 8.1's rule"),
        study=dict(work=os.path.abspath(study), files={f: C.file_stamp(wpath(study, f))
                                                       for f in STUDY_FILES}),
        n_genomes=len(sources), n_common=len(common), genomes_are_common_set=(srcset == common),
        pairs_per_genome=a.pairs, seed_key=a.seed_key, n_pairs=len(rows),
        simulator=dict(module="validation/cluster_sim/simulate.py", read_len=SIM.READ_LEN,
                       insert_mean=SIM.INSERT_MEAN, insert_sd=SIM.INSERT_SD,
                       insert_min=SIM.INSERT_MIN, sub_rate=SIM.SUB_RATE),
        preset=PRESET, mm_extra=list(READ_STUDY_MM_EXTRA),
        production_mm_extra=list(STUDY_PRODUCTION_READ_MM_EXTRA), read_filter=READ_FILTER,
        variants=VARIANTS, deciding=DECIDING, fragment_knobs=F.FRAGMENT_KNOBS,
        n_targets=len(targets), target_bytes=tb,
        targets_all_panel=bool(scfg.get("targets_all_panel")) and not a.pilot,
        contigs_dir=contigs_dir, pilot_selection=pilot_info,
        margin=S.MARGIN, bootstrap_B=S.B_BOOT, seed=S.SEED, min_pairs=S.MIN_PAIRS,
        provenance=C.code_provenance(extra=[__file__, ST.__file__, S.__file__, SIM.__file__]))
    C.write_json(wpath(work, "config.json"), cfg)
    C.log(f"read arm prepared: {len(sources)} genomes, {len(rows)} pairs in "
          f"{time.time() - t0:.0f} s; {len(targets)} targets ({tb / 1e9:.3f} GB)", "readarm")


# ===================================================================================== map
def cmd_map(a):
    work = a.work
    cfg = read_config(work)
    min_free = a.min_free_gb
    if min_free is None:         # on for a full arm; a pilot maps <= 0.4 Gbp of targets (~2 GB)
        min_free = 0 if cfg.get("pilot") else KEEP_FREE_GB
    if min_free:
        ST.guard_memory(a.expect_gb, min_free)
    avail = ST.mem_available_gb()
    summary = F.map_fragments(wpath(work, "pairs.fa"), ST.target_paths(work),
                              wpath(work, "hits.paf.gz"), preset=PRESET, threads=a.threads,
                              split_index=a.split_index or None, extra=READ_STUDY_MM_EXTRA,
                              tmp_dir=a.tmp_dir)
    summary.update(mem_available_gb_at_start=round(avail, 1),
                   provenance=C.code_provenance(extra=[__file__]))
    C.write_json(wpath(work, "map.json"), summary)


# =================================================================================== score
def pair_hits(mates, L, ex=frozenset(), *, allowed=None, filt=READ_FILTER):
    """Production's per-pair hits {gid: hit} after exclusion, and counts.

    mates  {mate: [Block]} of one pair (a mate without PAF rows may be absent);
    ex     genomes removed before anything else (the source's excluded set);
    filt   emulate_mm_filter arguments re-applied to each mate's surviving blocks (READ_FILTER;
           None = take the blocks as mapped, for a PAF mapped with the production flags).
    Per mate: cluster.genome_hits (score, matches, aligned columns) and aggregate_blocks'
    aligned_len; per genome over the mates: cluster.merge_mates, identity = matches / aligned
    columns, aligned_len = sum over mates capped at L, n_blocks summed, n_mates = mates hitting
    it. prod_capped: some mate's emulated selection dropped secondaries at best_n."""
    per, raw, capped = [], set(), False
    for mate in sorted(mates):
        bl = mates[mate]
        if allowed is not None:
            bl = [b for b in bl if b.genome in allowed]
        raw |= {b.genome for b in bl}
        surv = [b for b in bl if b.genome not in ex]
        if filt is not None:
            kept = F.emulate_mm_filter(surv, **filt)
            # the cap can only bind with more than best_n candidate secondaries
            if len(surv) > filt["best_n"] and len(kept) < len(
                    F.emulate_mm_filter(surv, **dict(filt, best_n=10 ** 9))):
                capped = True
        else:
            kept = surv
        per.append((CL.genome_hits(kept), F.aggregate_blocks(kept)))
    merged = CL.merge_mates(*(gh for gh, _ in per))
    hits = {}
    for g, (s, m, b) in merged.items():
        ag = [agg[g] for _, agg in per if g in agg]
        hits[g] = dict(aligned_len=min(sum(x["aligned_len"] for x in ag), L),
                       identity=(m / b) if b > 0 else 0.0, score=s, matches=m,
                       n_blocks=sum(x["n_blocks"] for x in ag), n_mates=len(ag))
    return hits, dict(raw=raw, n_mates_hit=sum(1 for gh, _ in per if gh), prod_capped=capped)


def iter_pair_blocks(paf, pairs):
    """Yield (pair, {mate: [Block]}, {mate: qlen}) for every pair of `pairs` (pair name ->
    (len1, len2)) in pairs' order, pairs without PAF rows included ({}). The mates of a pair
    must be adjacent and every query must be '<pair>/1|2' of a known pair with its length."""
    order = list(pairs)
    pos = {p: k for k, p in enumerate(order)}
    nxt, cur, acc, ql = 0, None, {}, {}
    for q, qlen, blocks in F.iter_paf(paf):
        p, _, mate = q.rpartition("/")
        if mate not in ("1", "2") or p not in pos:
            raise ValueError(f"{paf}: unexpected query {q}")
        want = pairs[p][int(mate) - 1]
        if int(qlen) != int(want):
            raise ValueError(f"{paf}: {q} is {qlen} bp, the pairs file says {want}")
        if p != cur:
            if cur is not None:
                yield cur, acc, ql
            if pos[p] < nxt:
                raise ValueError(f"{paf}: pair {p} out of order (its mates must be adjacent)")
            while order[nxt] != p:
                yield order[nxt], {}, {}
                nxt += 1
            nxt += 1
            cur, acc, ql = p, {}, {}
        if mate in acc:
            raise ValueError(f"{paf}: {q} appears in two separate runs of rows")
        acc[mate], ql[mate] = blocks, int(qlen)
    if cur is not None:
        yield cur, acc, ql
    for p in order[nxt:]:
        yield p, {}, {}


def read_pairs(work):
    rows = C.read_tsv(wpath(work, "pairs.tsv"))
    return collections.OrderedDict((r["pair"], (int(r["len1"]), int(r["len2"]))) for r in rows), \
        {r["pair"]: r for r in rows}


def select_pairs(work, variants=VARIANTS):
    """{(variant, pair): (summary, counts)} from the stored permissive PAF (study.select_paf_
    engine's shape for pairs)."""
    cfg = read_config(work)
    pairs, _ = read_pairs(work)
    excl = ST.load_exclusions(work)
    lin = C.read_json(wpath(work, "lineages.json"))
    allowed = None if cfg.get("targets_all_panel") else {C.fasta_stem(p)
                                                         for p in ST.target_paths(work)}
    cap = ST._n_cap(cfg.get("mm_extra") or READ_STUDY_MM_EXTRA)
    out = {}
    for p, mates, _ in iter_pair_blocks(wpath(work, "hits.paf.gz"), pairs):
        src, _ = split_pair(p)
        L = sum(pairs[p])
        capped = any(sum(1 for b in bl if b.tp == "S") >= cap for bl in mates.values())
        for vname, spec in variants.items():
            ex = excl[spec["exclusion"]].get(src, set())
            hits, info = pair_hits(mates, L, ex, allowed=allowed)
            knobs = dict(F.FRAGMENT_KNOBS, **spec["knobs"])
            rec = F.to_record(p, L, hits, lin.get, cov_min=knobs["cov_min"])
            sel = F.select_fragment(rec, knobs)
            summ = ST._summ(sel)
            anchor = summ["selected"][0] if summ["selected"] else None
            out[(vname, p)] = (summ, dict(
                n_hits_raw=len(info["raw"]), n_hits_excluded=len(info["raw"] & ex),
                n_hits=len(hits), capped=capped, best_coverage=ST._best_cov(rec),
                n_mates_hit=info["n_mates_hit"],
                n_mates_anchor=hits[anchor]["n_mates"] if anchor else 0,
                prod_capped=info["prod_capped"]))
    return out


def cmd_score(a):
    work = a.work
    t0 = time.time()
    pairs, _ = read_pairs(work)
    genomes = {r["gid"]: r for r in C.read_tsv(wpath(work, "genomes.tsv"))}
    sels = select_pairs(work)
    need = set(genomes)
    for summ, _ in sels.values():
        need |= set(summ["selected"])
    pgf = S.load_pgfams(a.pgfams, want=need)
    v4 = {g: dict(truth_size=int(r["v4_truth_size"])) for g, r in genomes.items()}
    bad = S.check_truth_sizes(sorted(genomes), pgf, v4)
    if bad and not a.allow_truth_mismatch:
        raise SystemExit(f"{len(bad)} sources whose panel PGFam set size differs from the V4 "
                         f"cell's truth_size, e.g. {bad[:5]} (--allow-truth-mismatch to go on)")
    cells = []
    for (vname, p), (summ, cnt) in sorted(sels.items(), key=lambda kv: (
            VARIANT_NAMES.index(kv[0][0]), kv[0][1])):
        src, i = split_pair(p)
        sel = {"selected": [{"genome_id": g} for g in summ["selected"]], "tier": summ["tier"],
               "n_selected": summ["n_selected"], "best_identity": summ["best_identity"]}
        c = S.score_selection(p, src, sel, pgf, label=LABEL)
        cells.append(dict(engine=ENGINE, variant=vname, fragment=p, src=src, L=sum(pairs[p]),
                          window=i, best_identity=summ["best_identity"], tier=summ["tier"],
                          n_selected=summ["n_selected"], selected=summ["selected"],
                          **{k: c[k] for k in ("truth_size", "pred_size", "intersection",
                                               "recall", "precision", "f1", "jaccard",
                                               "outcome")}, **cnt))
    C.write_tsv(wpath(work, "cells.tsv.gz"), cells, CELL_COLS)
    oc = collections.Counter((c["variant"], c["outcome"]) for c in cells)
    C.write_json(wpath(work, "score.json"), dict(
        finished=C.now_ct(), seconds=round(time.time() - t0, 1), n_cells=len(cells),
        n_pairs=len(pairs), truth_size_mismatches=bad, n_pgfam_genomes=len(pgf),
        outcomes={f"{v}|{o}": n for (v, o), n in sorted(oc.items())},
        capped={v: sum(1 for c in cells if c["variant"] == v and c["capped"])
                for v in VARIANTS},
        prod_capped={v: sum(1 for c in cells if c["variant"] == v and c["prod_capped"])
                     for v in VARIANTS},
        provenance=C.code_provenance(extra=[__file__])))
    C.log(f"read arm: scored {len(cells)} cells in {time.time() - t0:.0f} s", "readarm")


# ================================================================================== report
def _study_e1_cells(study_work, genomes, variants=VARIANT_NAMES, Ls=E1_LS):
    """The study's E1 window cells at Ls for these source genomes (streamed)."""
    want_L = {str(L) for L in Ls}
    with C.open_text(wpath(study_work, "cells.tsv.gz")) as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t")
                if r["engine"] == "e1" and r["variant"] in variants and r["L"] in want_L
                and r["src"] in genomes]


def _same_stats(a, b, keys=("n", "mean_fragment", "mean_v4", "mean_diff", "ci_lo", "ci_hi",
                            "holds")):
    def eq(x, y):
        if isinstance(x, float) or isinstance(y, float):
            return x is not None and y is not None and abs(x - y) < 1e-9
        return x == y
    return all(eq(a["cond"][k], b["cond"][k]) and eq(a["pop"][k], b["pop"][k]) for k in keys)


def compute(work, study_work=None):
    cfg = read_config(work)
    study_work = study_work or cfg["study"]["work"]
    genomes = {r["gid"]: r for r in C.read_tsv(wpath(work, "genomes.tsv"))}
    arm = set(genomes)
    v4 = {g: dict(outcome=r["v4_outcome"], f1=(float(r["v4_f1"]) if r["v4_f1"] else None))
          for g, r in genomes.items()}
    cells = C.read_tsv(wpath(work, "cells.tsv.gz"))
    n_other_len = sum(1 for c in cells if int(c["L"]) != PAIR_L) // len(VARIANTS)
    cells = [dict(c, L=PAIR_L) for c in cells]
    first = [dict(c, engine=ENGINE_FIRST) for c in cells if int(c["window"]) < FIRST_N]
    allc = cells + first
    gtab = S.genome_table(allc)
    rows = collections.OrderedDict()
    for v in VARIANTS:
        rows[v] = collections.OrderedDict()
        for eng, lab in ((ENGINE, LABEL), (ENGINE_FIRST, LABEL_FIRST)):
            cs = [c for c in allc if c["engine"] == eng and c["variant"] == v]
            lr = R.ladder_rows(cs, gtab, v4, eng, v, genomes=arm)
            if len(lr) != 1:
                raise ValueError(f"{eng}/{v}: pairs of {len(lr)} lengths (expected one)")
            rows[v][lab] = dict(lr[0], label=lab)
    # E1 beside it: the study's report.json (common view) and recomputed on these genomes
    srep_path = wpath(study_work, "report.json")
    srep = C.read_json(srep_path)
    e1c = _study_e1_cells(study_work, arm)
    gt1 = S.genome_table(e1c)
    common_ok = bool(cfg.get("genomes_are_common_set"))
    e1 = collections.OrderedDict()
    for v in VARIANTS:
        rec = {r["L"]: r for r in R.ladder_rows([c for c in e1c if c["variant"] == v], gt1, v4,
                                                "e1", v, genomes=arm)}
        pub = {r["L"]: r for r in ((srep["engines"]["e1"].get(v) or {}).get("common") or {})
               .get("ladder", []) if r["L"] in E1_LS}
        e1[v] = dict(recomputed={L: rec.get(L) for L in E1_LS},
                     report_json={L: pub.get(L) for L in E1_LS} if common_ok else None,
                     matches_report_json=(all(rec.get(L) is not None and pub.get(L) is not None
                                              and _same_stats(rec[L], pub[L]) for L in E1_LS)
                                          if common_ok else None))
    sc = C.read_json(wpath(work, "score.json")) if os.path.exists(wpath(work, "score.json")) \
        else {}
    mates = collections.OrderedDict()
    for v in VARIANTS:
        ok = [c for c in cells if c["variant"] == v and c["outcome"] == "ok"]
        mates[v] = dict(n_ok=len(ok),
                        anchor_both_mates=sum(1 for c in ok if c["n_mates_anchor"] == "2"),
                        anchor_one_mate=sum(1 for c in ok if c["n_mates_anchor"] == "1"))
    def row_status(v, lab):
        return dict(row=lab, holds=rows[v][lab]["cond"]["holds"],
                    estimable=rows[v][lab]["cond"]["estimable"])
    verdict = {v: row_status(v, VERDICT_ROW) for v in VARIANTS}
    like_for_like = {v: row_status(v, LABEL_FIRST) for v in VARIANTS}
    ce = None
    if os.path.exists(wpath(work, "check_exclusion.json")):
        d = C.read_json(wpath(work, "check_exclusion.json"))
        ce = dict(summary=d.get("summary"), sources=d.get("sources"), finished=d.get("finished"),
                  mismatches=[r for r in d.get("per_pair", []) if not r["selection_equal"]][:20])
    return dict(
        meta=dict(generated=C.now_ct(), work=os.path.abspath(work), pilot=cfg["pilot"],
                  n_genomes=len(arm), genomes_are_common_set=common_ok,
                  pairs_per_genome=cfg["pairs_per_genome"], seed_key=cfg["seed_key"],
                  preset=cfg["preset"], mm_extra=cfg["mm_extra"],
                  production_mm_extra=cfg["production_mm_extra"],
                  read_filter=cfg["read_filter"], fragment_knobs=cfg["fragment_knobs"],
                  n_targets=cfg["n_targets"], target_bytes=cfg["target_bytes"],
                  targets_all_panel=cfg["targets_all_panel"], margin=S.MARGIN,
                  bootstrap_B=S.B_BOOT, seed=S.SEED, min_pairs=S.MIN_PAIRS, deciding=DECIDING,
                  verdict_row=VERDICT_ROW, pair_len=PAIR_L, n_pairs_other_len=n_other_len,
                  sub_rate=(cfg.get("simulator") or {}).get("sub_rate"),
                  study_report=dict(path=srep_path, sha256=C.sha256_file(srep_path)),
                  map=_map_meta(work)),
        rows=rows, e1=e1, verdict=verdict, like_for_like=like_for_like, mates=mates,
        outcomes=sc.get("outcomes"), capped=sc.get("capped"), prod_capped=sc.get("prod_capped"),
        truth_size_mismatches=sc.get("truth_size_mismatches"), check_exclusion=ce)


def _map_meta(work):
    p = wpath(work, "map.json")
    if not os.path.exists(p):
        return None
    m = C.read_json(p)
    return {k: m.get(k) for k in ("seconds", "paf_lines", "peak_child_rss_gb", "threads",
                                  "split_index", "target_bytes", "finished", "minimap2")}


def _fmt(x, nd=3):
    return R._fmt(x, nd)


def _fmt_rate(x):
    return "?" if x is None else f"{100 * float(x):g}%"


def _row_md(lab, r):
    c, p = r["cond"], r["pop"]
    return (f"| {lab} | {c['n']} | {_fmt(c['mean_fragment'])} | {_fmt(c['mean_v4'])} | "
            f"{_fmt(c['mean_diff'])} | {R._ci(c)} | {R._holds(c)} | "
            f"{_fmt(r['window_resolve_rate'])} | {_fmt(r['single_window_resolve_rate'])} | "
            f"{_fmt(r['genome_answer_rate'])} | {_fmt(p['mean_diff'])} {R._ci(p)} (n {p['n']}) |")


def markdown(rep):
    m = rep["meta"]
    L = [f"# Read arm of the step-7 length study{' (PILOT)' if m['pilot'] else ''}", "",
         f"Generated {m['generated']}. Question (DESIGN 8.3, queued 2026-12-03): does a 2 x 150 "
         f"read pair mapped as production maps reads (minimap2 -x {m['preset']}, "
         f"{' '.join(m['production_mm_extra'])}; mates aggregated per genome and joined by "
         "cluster.merge_mates) resolve to references whose gene capture is non-inferior to V4 "
         "exclude_0.987 by DESIGN 8.1's rule?", ""]
    def status(x):
        return ("non-inferior (holds)" if x["holds"] else
                ("not shown (CI lower bound <= -margin)" if x["estimable"] else
                 f"not estimable (n < {m['min_pairs']})"))
    v = rep["verdict"][m["deciding"]]
    L.append(f"**Answer under the deciding rule ({m['deciding']} exclusion):** {status(v)} for "
             f"'{v.get('row', LABEL)}' (the verdict row: all {m['pairs_per_genome']} pairs of "
             "each genome). Other exclusion variants follow for comparison.")
    lf = (rep.get("like_for_like") or {}).get(m["deciding"])
    if lf:
        L.append(f"Like-for-like row '{lf['row']}' (the study's 3 fragments per genome; "
                 f"reported beside the verdict, not part of it): {status(lf)}"
                 + ("; the two rows DISAGREE." if (lf["holds"], lf["estimable"]) !=
                    (v["holds"], v["estimable"]) else "; the two rows agree."))
    L.append("")
    L.append(f"Genomes: {m['n_genomes']}"
             + (" (the full study's common set)" if m["genomes_are_common_set"] else
                " (NOT the full study's common set: pilot)")
             + f", {m['pairs_per_genome']} pairs each (seed key '{m['seed_key']}'); targets "
             f"{m['n_targets']} genomes ({m['target_bytes'] / 1e9:.3f} GB of FASTA"
             + (", the whole panel" if m["targets_all_panel"] else ", a pilot subset") + ").")
    if m.get("map"):
        mp = m["map"]
        L.append(f"Mapping: {mp['seconds']} s at {mp['threads']} threads, -I {mp['split_index']},"
                 f" {mp['paf_lines']} PAF lines, peak RSS {mp['peak_child_rss_gb']} GB, "
                 f"finished {mp['finished']}.")
    L.append("")
    hdr = ("| row | n paired | fragment F1 | V4 F1 | diff | 95% CI | holds | pair / window "
           "resolve | single-pair / window resolve | genome answer | population diff [CI] |")
    for var, rr in rep["rows"].items():
        L += [f"## {var}{' (deciding)' if var == m['deciding'] else ''}", "", hdr,
              "|" + "---|" * 11]
        for lab, r in rr.items():
            L.append(_row_md(lab, r))
        e1 = rep["e1"][var]
        src = e1["report_json"] if e1["report_json"] else e1["recomputed"]
        tag = "report.json, common view" if e1["report_json"] else \
            "recomputed from the study's cells on these genomes, full-panel targets"
        for Lb in E1_LS:
            if src.get(Lb):
                L.append(_row_md(f"E1 {Lb} bp window (map-ont; {tag})", src[Lb]))
        if e1["matches_report_json"] is not None:
            L.append("")
            L.append(f"E1 rows recomputed on the arm's genomes equal report.json's: "
                     f"{'yes' if e1['matches_report_json'] else 'NO'}.")
        mt = rep["mates"][var]
        L += ["", f"Resolved pairs ({mt['n_ok']} ok): the anchor reference was hit by both mates "
                  f"in {mt['anchor_both_mates']}, by one mate in {mt['anchor_one_mate']}.", ""]
    L += ["## Caveats", "",
          "* A genome hit by one mate covers at most 150 of 300 bp: with cov_min 0.5 it counts "
          "only when that mate aligns end to end (counts above).",
          f"* {m['pairs_per_genome']} pairs per genome against the study's 3 windows: a genome "
          "answers when any pair resolves, so genome answer and n paired grow with the number "
          f"of pairs; the '{LABEL_FIRST}' row is the like-for-like comparison.",
          "* Pairs are mapped with the sr preset (production's read path), the E1 rows are "
          "single windows mapped with map-ont: the comparison is across engines, which is why "
          "DESIGN 8.3 kept reads out of step 7 until this arm.",
          f"* Error model: the pairs carry the simulator's {_fmt_rate(m.get('sub_rate'))} "
          "substitutions; the E1 windows are exact substrings of the source genome, so beside "
          "E1's rows the error model differs as well as the engine.",
          "* Post-hoc exclusion stands for physical exclusion only while no mate reaches the "
          "permissive -N 1000 cap (counted below) and the excluded genomes lift none of a "
          "mate's minimizers above sr's occurrence cutoff (mid_occ 1000 per -I index part): "
          "a seed that crosses it only because of the excluded genomes is dropped by the "
          "permissive map but kept by production's, and a kept genome's hit that needs it is "
          "lost without a trace in the PAF. The size of that effect at panel scale is "
          "unmeasured.",
          "* excl_v4 is a lower bound on V4's exclusion for saturated V4 records (as in the "
          "study), so it can still favour the fragment arm slightly.",
          f"* Production cap: pairs whose emulated -N {m['read_filter']['best_n']} selection "
          f"dropped secondaries (prod_capped): {rep.get('prod_capped')}; at the cap minimap2's "
          "tie order (hash) and the emulation's can keep different genomes. Permissive-run cap "
          f"(-N 1000 reached): {rep.get('capped')}."]
    if m["pilot"]:
        L.append("* PILOT: targets are a <= 0.4 Gbp subset (the sources, their kept relatives "
                 "and some excluded genomes), so these numbers are plumbing checks, not "
                 "comparable with the full study's.")
    ce = rep.get("check_exclusion")
    if ce:
        L += ["", f"Exclusion check ({ce['sources']} sources, finished {ce['finished']}): the "
                  "post-hoc path (permissive map, exclusion, READ_FILTER emulation) against "
                  "physical exclusion (production read flags, targets minus the excluded "
                  "genomes), per rule. Equal per-genome hits test the emulation; equal "
                  "selections test it only where the emulation changes a selection, and the "
                  "check covers the pilot's targets only (not the panel's occurrence regime):"]
        for rule, x in (ce["summary"] or {}).items():
            L.append(f"* {rule}: {x['n_pairs']} pairs; genome sets equal {x['genomes_equal']}, "
                     f"hits equal {x['hits_equal']}, selections equal {x['selection_equal']} "
                     f"(resolved: physical {x['phys_resolved']}, post hoc "
                     f"{x['study_resolved']}); with map-ont's min_diff 30 instead of 42: "
                     f"genome sets {x.get('genomes_equal_md30')}, hits "
                     f"{x.get('hits_equal_md30')}, selections {x.get('selection_equal_md30')}")
    L += ["", f"Outcomes per variant: {rep.get('outcomes')}",
          f"Truth-size mismatches: {rep.get('truth_size_mismatches')}", ""]
    return "\n".join(L) + "\n"


def write_report(work, study_work=None):
    rep = compute(work, study_work)
    C.write_json(wpath(work, "report.json"), rep)
    with C.atomic_open(wpath(work, "REPORT.md")) as fh:
        fh.write(markdown(rep))
    v = rep["verdict"][DECIDING]
    C.log(f"read arm report: {DECIDING} holds={v['holds']} (estimable {v['estimable']})",
          "readarm")
    return rep


def cmd_report(a):
    write_report(a.work, a.study)


# ================================================================================== checks
def cmd_check_exclusion(a):
    """Per source (pilot only): map its pairs with the production read flags against the
    targets minus its excluded genomes (the production scenario the post-hoc exclusion stands
    for) and compare per pair, per rule, the merged hits and the selections with the study path
    (permissive map + exclusion + READ_FILTER emulation). The same comparison with map-ont's
    min_diff 30 (fragsearch.PRODUCTION_FILTER) instead of sr's 42 is recorded beside it
    (*_md30), to show whether the sr value matters."""
    work = a.work
    cfg = read_config(work)
    if not cfg.get("pilot"):
        raise SystemExit("check-exclusion maps every source against its own target set: pilot "
                         "only (<= 0.4 Gbp of targets on FM)")
    pairs, _ = read_pairs(work)
    excl = ST.load_exclusions(work)
    lin = C.read_json(wpath(work, "lineages.json"))
    tpaths = {C.fasta_stem(p): p for p in ST.target_paths(work)}
    allowed = set(tpaths)
    seqs = {n: s for n, _, s in C.read_fasta(wpath(work, "pairs.fa"))}
    study = {p: m for p, m, _ in iter_pair_blocks(wpath(work, "hits.paf.gz"), pairs)}
    by_src = collections.defaultdict(list)
    for p in pairs:
        by_src[split_pair(p)[0]].append(p)
    srcs = sorted(by_src)[:a.max_sources] if a.max_sources else sorted(by_src)
    rules = [r for r in a.rules.split(",") if r]
    res = dict(created=C.now_ct(), rules=rules, sources=len(srcs), per_pair=[],
               production_mm_extra=list(STUDY_PRODUCTION_READ_MM_EXTRA), read_filter=READ_FILTER)
    for rule in rules:
        for s in srcs:
            d = wpath(work, "check_exclusion", rule, s)
            os.makedirs(d, exist_ok=True)
            qfa, ppaf = os.path.join(d, "q.fa"), os.path.join(d, "phys.paf.gz")
            C.write_fasta(qfa, [(f"{p}/{k}", seqs[f"{p}/{k}"]) for p in by_src[s]
                                for k in (1, 2)])
            ex = excl[rule].get(s, set())
            tg = [pth for g, pth in sorted(tpaths.items()) if g not in ex]
            if not (a.reuse and os.path.exists(ppaf)):
                F.map_fragments(qfa, tg, ppaf, preset=PRESET, threads=a.threads,
                                split_index=a.split_index or None, extra=STUDY_PRODUCTION_READ_MM_EXTRA)
            sub = collections.OrderedDict((p, pairs[p]) for p in by_src[s])
            phys = {p: m for p, m, _ in iter_pair_blocks(ppaf, sub)}
            for p in by_src[s]:
                L = sum(pairs[p])
                hp, _ = pair_hits(phys[p], L, filt=None)
                hs, _ = pair_hits(study[p], L, ex, allowed=allowed)
                h30, _ = pair_hits(study[p], L, ex, allowed=allowed, filt=F.PRODUCTION_FILTER)

                def sel_of(h):
                    return F.selected_gids(F.select_fragment(
                        F.to_record(p, L, h, lin.get), F.FRAGMENT_KNOBS))
                sp, ss, s30 = sel_of(hp), sel_of(hs), sel_of(h30)
                key = lambda h: {g: (x["score"], x["matches"], x["aligned_len"])  # noqa: E731
                                 for g, x in h.items()}
                res["per_pair"].append(dict(
                    rule=rule, pair=p, src=s, n_hits_phys=len(hp), n_hits_study=len(hs),
                    genomes_equal=set(hp) == set(hs), hits_equal=key(hp) == key(hs),
                    selection_equal=sorted(sp) == sorted(ss), phys_selected=sp,
                    study_selected=ss, only_phys=sorted(set(hp) - set(hs))[:5],
                    only_study=sorted(set(hs) - set(hp))[:5],
                    genomes_equal_md30=set(hp) == set(h30), hits_equal_md30=key(hp) == key(h30),
                    selection_equal_md30=sorted(sp) == sorted(s30)))
    pp = res["per_pair"]
    res["summary"] = {rule: dict(
        n_pairs=sum(1 for r in pp if r["rule"] == rule),
        genomes_equal=sum(r["genomes_equal"] for r in pp if r["rule"] == rule),
        hits_equal=sum(r["hits_equal"] for r in pp if r["rule"] == rule),
        selection_equal=sum(r["selection_equal"] for r in pp if r["rule"] == rule),
        genomes_equal_md30=sum(r["genomes_equal_md30"] for r in pp if r["rule"] == rule),
        hits_equal_md30=sum(r["hits_equal_md30"] for r in pp if r["rule"] == rule),
        selection_equal_md30=sum(r["selection_equal_md30"] for r in pp if r["rule"] == rule),
        phys_resolved=sum(1 for r in pp if r["rule"] == rule and r["phys_selected"]),
        study_resolved=sum(1 for r in pp if r["rule"] == rule and r["study_selected"]))
        for rule in rules}
    res["finished"] = C.now_ct()
    C.write_json(wpath(work, "check_exclusion.json"), res)
    C.log(f"read-arm exclusion check: {res['summary']}", "readarm")


def explain(work, pair, variant=DECIDING, pgfams=S.PGFAM_PANEL):
    """One pair end to end (for a hand check): truth, mates, raw PAF blocks, exclusion,
    emulated blocks, per-mate aggregates, merged hits, record, selection and its cell."""
    cfg = read_config(work)
    pairs, prow = read_pairs(work)
    spec = VARIANTS[variant]
    src, i = split_pair(pair)
    ex = ST.load_exclusions(work)[spec["exclusion"]].get(src, set())
    seqs = {n: s for n, _, s in C.read_fasta(wpath(work, "pairs.fa")) if n.startswith(pair + "/")}
    mates = next(m for p, m, _ in iter_pair_blocks(wpath(work, "hits.paf.gz"), pairs) if p == pair)
    allowed = None if cfg.get("targets_all_panel") else {C.fasta_stem(p)
                                                         for p in ST.target_paths(work)}
    L = sum(pairs[pair])
    per_mate = {}
    for mate, bl in sorted(mates.items()):
        bl2 = [b for b in bl if allowed is None or b.genome in allowed]
        surv = [b for b in bl2 if b.genome not in ex]
        kept = F.emulate_mm_filter(surv, **READ_FILTER)
        per_mate[mate] = dict(
            raw=[b._asdict() for b in bl2], excluded=sorted({b.genome for b in bl2} & ex),
            kept=[b._asdict() for b in kept],
            aggregate={g: h for g, h in F.aggregate_blocks(kept).items()},
            genome_hits={g: list(v) for g, v in CL.genome_hits(kept).items()})
    hits, info = pair_hits(mates, L, ex, allowed=allowed)
    knobs = dict(F.FRAGMENT_KNOBS, **spec["knobs"])
    lin = C.read_json(wpath(work, "lineages.json"))
    rec = F.to_record(pair, L, hits, lin.get, cov_min=knobs["cov_min"])
    sel = F.select_fragment(rec, knobs)
    summ = ST._summ(sel)
    pgf = S.load_pgfams(pgfams, want={src, *summ["selected"]})
    cell = S.score_selection(pair, src, {"selected": [{"genome_id": g} for g in summ["selected"]],
                                         "tier": summ["tier"], "n_selected": summ["n_selected"],
                                         "best_identity": summ["best_identity"]}, pgf, label=LABEL)
    truth = pgf.get(src, frozenset())
    pred = frozenset().union(*(pgf.get(g, frozenset()) for g in summ["selected"])) \
        if summ["selected"] else frozenset()
    return dict(pair=pair, variant=variant, truth=prow[pair], mates=seqs, excluded_set_size=len(ex),
                per_mate=per_mate, merged=hits, pair_info=dict(info, raw=sorted(info["raw"])),
                record_top=[{k: h[k] for k in ("genome_id", "identity", "align_score",
                                               "aligned_len", "organism")} for h in rec["top20"]],
                selection=dict(summ, flags=sel.get("flags"), n_tied=sel.get("n_tied")),
                cell=cell, direct=dict(truth_size=len(truth), pred_size=len(pred),
                                       intersection=len(truth & pred),
                                       f1=(2 * len(truth & pred) / (len(truth) + len(pred))
                                           if truth or pred else None)))


def cmd_explain(a):
    import json
    print(json.dumps(explain(a.work, a.pair, a.variant, a.pgfams), indent=1, default=str))


# ===================================================================================== CLI
def main(argv=None):
    ap = argparse.ArgumentParser(prog="read_arm", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def add(name, fn, help_):
        p = sub.add_parser(name, help=help_)
        p.add_argument("--work", default=WORK_DEFAULT, help="arm directory (default "
                                                            "work/read_arm)")
        p.set_defaults(fn=fn)
        return p

    p = add("prepare", cmd_prepare, "genomes, exclusion, targets, simulated pairs")
    p.add_argument("--study", default=STUDY_WORK, help="the full study's directory (work/full)")
    p.add_argument("--pairs", type=int, default=PAIRS_PER_GENOME)
    p.add_argument("--seed-key", default=SEED_KEY)
    p.add_argument("--pilot", action="store_true", help="pilot sources and a target subset")
    p.add_argument("--n-genomes", type=int, default=20, help="pilot sources")
    p.add_argument("--max-target-bp", type=float, default=4.0e8, help="pilot target budget")
    p.add_argument("--hits-n500", default=ST.HITS_N500)

    p = add("map", cmd_map, "minimap2 -x sr (permissive) of every mate against the targets")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--split-index", default="4G", help="minimap2 -I (empty: single index)")
    p.add_argument("--tmp-dir", default=None)
    p.add_argument("--min-free-gb", type=float, default=None,
                   help="refuse to start unless MemAvailable >= expect + this (default: "
                        f"{KEEP_FREE_GB} for a full arm, off for a pilot; 0 = off)")
    p.add_argument("--expect-gb", type=float, default=MAP_EXPECT_GB,
                   help="the map's expected peak (default: the launcher's MemoryMax)")

    p = add("score", cmd_score, "selection per variant + gene-capture cells")
    p.add_argument("--pgfams", default=S.PGFAM_PANEL)
    p.add_argument("--allow-truth-mismatch", action="store_true")

    p = add("report", cmd_report, "statistics beside E1's 150 / 300 bp rows")
    p.add_argument("--study", default=None, help="default: the study recorded at prepare")

    p = add("check-exclusion", cmd_check_exclusion, "pilot: physical vs post-hoc exclusion")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--split-index", default="200M")
    p.add_argument("--rules", default="v4,literal")
    p.add_argument("--max-sources", type=int, default=0)
    p.add_argument("--reuse", action="store_true")

    p = add("explain", cmd_explain, "one pair end to end (JSON on stdout)")
    p.add_argument("--pair", required=True)
    p.add_argument("--variant", default=DECIDING, choices=VARIANT_NAMES)
    p.add_argument("--pgfams", default=S.PGFAM_PANEL)

    a = ap.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
