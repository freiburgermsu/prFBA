#!/usr/bin/env python
"""Panel arm of the planted-contaminant benchmark (mag_pipeline DESIGN.md section 6): synthetic
MAGs made from complete panel genomes (BV-BRC assemblies in mag_validation/contigs/<gid>.fna,
read only) with planted donor fragments; FASTAs are kept with '<mag>|s<i>' (source) and
'<mag>|x<i>' (donor) contig names, so the truth is in every header.

    cd ~/Documents/prFBA
    ~/Documents/py_venv/bin/python -m mag_pipeline.validation.planted.panel_arm make \
        --out W/panel (--n-sources 100 | --gids G ...) [--completeness 0.5 0.6 0.7] \
        [--doses 0.05 0.10 0.20 0.30] [--classes same_genus same_family diff_phylum]
    ~/Documents/py_venv/bin/python -m mag_pipeline.validation.planted.panel_arm plan \
        (--n-sources N | --gids G ...) [same options]          (JSON on stdout, no writes)

`make` keeps a panel made with the same settings (panel.json `settings`: sources, selection,
completeness, doses, classes, fragment sizes, seed, contigs dir) whose FASTAs all still have
the sha256 recorded in their entries (`fasta`, `sha256`): nothing is rewritten. Otherwise it
removes panel.json, rewrites every MAG (deterministically), removes FASTAs that are not in the
new manifest and writes panel.json last. `plan` computes in memory what `make` would plant
(MAGs, planted contigs and bp per class x dose x completeness, shortfalls), to size a run
(DESIGN 6: >= 20 planted contigs per class). panel_run.py runs the arm through step 1, GUNC,
the audit and scoring.

Copied from mag_validation/synth_mags.py (not imported, not edited): fragment_seqs()
(= synth_mags.fragment: each deposited contig cut into ~exponential pieces, mean 50 kb, min
2.5 kb, deposited boundaries never joined), take_to_fraction() (with the allow_empty graft fix
of mag_validation/out/CORRECTIONS.md) and the '|s<i>' / '|x<i>' header layout. Dose fixes:

  1. The first-fragment floor (CORRECTIONS.md "WITHDRAWN"): the old guard could not skip the
     first shuffled fragment, so a 10% graft was at least one whole fragment (realized up to
     0.97). synth_mags' allow_empty mode (first fragment skippable, an overshooting fragment
     truncated to the remaining room) is kept; test_planted verifies the realized dose tracks
     the target at 10-100% completeness and for targets smaller than any fragment.
  2. Dose = donor bp / retained source bp (the real-chimera arm's share of recipient bp),
     recorded as dose_target / dose_realized; synth_mags' donor/(source+donor) share is kept as
     contamination_share (it read 0.0909 for a 0.10 target: a definition difference).
  3. No silent cap or zero: synth_mags grafted at most the whole donor (min(1.0, want/donor))
     and returned an empty graft for targets under MIN_FRAG, both without a flag; here either
     case is status 'shortfall' with the realized dose recorded.
  4. Donor pieces < MIN_FRAG are never grafted (fragment_seqs keeps a sub-MIN_FRAG first piece
     so a source is never empty; that rule is for the source only).
  5. Nested doses: the retained source is the same for every dose and class of a (source,
     completeness) (seeded by gid and completeness only) and the donor fragments are taken in
     one seeded order per (source, completeness, donor), so dose 0 is a true baseline.

Relation classes (DESIGN 6 panel arm: same genus, same family, cross-phylum) come from the
panel genomes' GTDB r226 lineages (reference_maps accession map -> GTDB taxonomy); a same-genus
donor must be another species. Regimes (DESIGN 6): `include` uses the chimera's skani record as
is; `exclude` removes the hits to the source genome's GTDB accession(s) and to references
>= 95% ANI to the source (from a skani search of the intact source genome) before translation
and selection (exclude_hits); panel_run.py applies them (and the donor regimes) per audit unit.
"""
from __future__ import annotations

import argparse
import collections
import gzip
import json
import os
import random
import sys

from mag_pipeline import common as C
from mag_pipeline import refs as R
from mag_pipeline.validation.planted import plib as P

import mag_skani_hits as MSH            # noqa: E402  (read-only import, as contig_audit does)

MEAN_FRAG = 50_000          # synth_mags.MEAN_FRAG
MIN_FRAG = 2_500            # synth_mags.MIN_FRAG (MetaBAT2's default minimum contig length)
SEED = 1729                 # synth_mags.SEED
PANEL_CONTIGS = os.path.join(C.PRFBA, "mag_validation", "contigs")
PANEL_SAMPLE = "panel"
PANEL_CLASSES = ("same_genus", "same_family", "diff_phylum")
COMPLETENESS = (0.5, 0.6, 0.7)
EXCLUDE_ANI = 95.0
TRUTH_COLUMNS = ("mag", "contig", "length", "origin", "source", "donor", "relation",
                 "completeness_target", "dose_target")


# ------------------------------------------------------- copied from synth_mags.py
def fragment_seqs(contigs, rng, mean_len=MEAN_FRAG, min_len=MIN_FRAG):
    """synth_mags.fragment: cut each deposited contig into synthetic contigs of ~exponential
    length (a runt tail is absorbed; a sub-min_len piece is emitted only if nothing was)."""
    out = []
    for seq in contigs:
        i, n = 0, len(seq)
        while i < n:
            L = max(min_len, int(rng.expovariate(1.0 / mean_len)))
            piece = seq[i:i + L]
            if n - (i + len(piece)) < min_len:
                piece = seq[i:]
            if len(piece) >= min_len or not out:
                out.append(piece)
            i += len(piece)
    return out


def take_to_fraction(frags, frac, rng, allow_empty=False):
    """synth_mags.take_to_fraction (with its allow_empty fix): shuffle, then accumulate whole
    fragments up to frac of total bases; in allow_empty mode the first fragment is skippable
    and an overshooting fragment is truncated to the remaining room (if >= MIN_FRAG), then
    stop. -> (kept, acc, total)."""
    total = sum(map(len, frags))
    target = frac * total
    if target <= 0:
        return [], 0, total
    order = list(frags)
    rng.shuffle(order)
    kept, acc = [], 0
    for f in order:
        if acc >= target:
            break
        room = target - acc
        if len(f) <= room:
            kept.append(f)
            acc += len(f)
        elif allow_empty:
            if room >= MIN_FRAG:
                kept.append(f[:int(room)])
                acc += int(room)
            break
        elif not kept:
            kept.append(f)
            acc += len(f)
    return kept, acc, total


# ------------------------------------------------------------------- dose-correct API
def rng_for(*parts):
    """Deterministic RNG (CRC32 of the parts; Python's str hash is salted per process)."""
    return random.Random(SEED + P.crc32("|".join(str(p) for p in parts)))


def degrade(genome, completeness, keep_rng, frag_rng):
    """Retained source fragments of a genome [(name, seq)] at a completeness target.
    frag_rng cuts the contigs (seed by gid), keep_rng picks fragments (seed by gid and
    completeness only). -> ([('s<i>', seq)], meta)."""
    seqs = [s for _, s in genome]
    deposited = sum(map(len, seqs))
    frags = fragment_seqs(seqs, frag_rng)
    kept, acc, total = take_to_fraction(frags, completeness, keep_rng)
    meta = {"completeness_target": completeness, "src_bp": acc, "total_src_bp": total,
            "deposited_bp": deposited,
            "completeness_actual": round(acc / deposited, 4) if deposited else 0.0,
            "completeness_vs_pool": round(acc / total, 4) if total else 0.0,
            "n_src_contigs": len(kept)}
    return [(f"s{i}", s) for i, s in enumerate(kept)], meta


def donor_fragments(donor, frag_rng):
    """Donor genome [(name, seq)] -> its fragments >= MIN_FRAG (fix 4)."""
    return [f for f in fragment_seqs([s for _, s in donor], frag_rng) if len(f) >= MIN_FRAG]


def plant(src, frags, dose, graft_rng):
    """Graft donor fragments `frags` onto retained source fragments `src` [(name, seq)] at
    `dose` (share of the retained source bp) with the fixed take_to_fraction(allow_empty);
    the target is never capped silently. -> ([('x<i>', seq)], meta: dose_target,
    dose_realized, donor_bp, contamination_share, shortfall_bp, status 'ok' (within one
    MIN_FRAG of the target) | 'shortfall')."""
    src_bp = sum(len(s) for _, s in src)
    dtot = sum(map(len, frags))
    want = dose * src_bp
    if dtot == 0 or want <= 0:
        graft = []
    elif want >= dtot:
        graft = list(frags)                         # the whole donor: a recorded shortfall
        graft_rng.shuffle(graft)
    else:
        graft, _, _ = take_to_fraction(frags, want / dtot, graft_rng, allow_empty=True)
    dbp = sum(map(len, graft))
    ok = want <= 0 or (dbp > 0 and want - dbp < MIN_FRAG)
    meta = {"dose_target": dose, "src_bp": src_bp, "donor_bp": dbp, "donor_pool_bp": dtot,
            "dose_realized": round(dbp / src_bp, 6) if src_bp else 0.0,
            "contamination_share": round(dbp / (src_bp + dbp), 6) if (src_bp + dbp) else 0.0,
            "shortfall_bp": max(0, int(round(want - dbp))),
            "status": "ok" if ok else "shortfall", "n_donor_contigs": len(graft)}
    return [(f"x{i}", s) for i, s in enumerate(graft)], meta


def write_panel_mag(path, mag, src, graft):
    """'<mag>|s<i>' then '<mag>|x<i>' (synth_mags.write layout, pipeline contig names)."""
    P.check_id(mag)
    return C.write_fasta(path, [(C.contig_name(mag, n), s) for n, s in list(src) + list(graft)])


def truth_rows(mag, src, graft, extra):
    rows = [dict(extra, mag=mag, contig=C.contig_name(mag, n), length=len(s), origin="source")
            for n, s in src]
    rows += [dict(extra, mag=mag, contig=C.contig_name(mag, n), length=len(s), origin="donor")
             for n, s in graft]
    return rows


# ------------------------------------------------------------------------ regimes
def exclusion_set(source_accessions, source_record, ani_min=EXCLUDE_ANI):
    """GTDB accessions removed in the `exclude` regime: the source genome's own accession(s)
    and every reference >= ani_min ANI to it in the intact source genome's raw skani record."""
    out = set(source_accessions)
    for h in (source_record or {}).get("top20") or []:
        if (h.get("ani") or 0) >= ani_min:
            out.add(h["genome_id"])
    return out


def exclude_hits(record, accessions, af_min=R.AF_SELECT_MIN):
    """A raw mag_skani_hits record (before refs.translate_record) without the hits to
    `accessions`, as if those genomes were absent from the database: ranks renumbered and
    best_* / af_pass / ani_class recomputed over the remaining hits exactly as
    mag_skani_hits.cmd_search does (best_hit, classify). Limit: skani kept only its top-k hits,
    so a hit ranked below k that a database without those genomes would admit is not
    recovered."""
    acc = set(accessions)
    out = dict(record)
    keep = [dict(h) for h in record.get("top20") or [] if h["genome_id"] not in acc]
    keep.sort(key=lambda h: -h["ani"])
    for i, h in enumerate(keep, 1):
        h["rank"] = i
    b = MSH.best_hit(keep, af_min) if keep else None
    cls, interp = MSH.classify(dict(b or {}, _dbword="GTDB"), len(keep), af_min)
    out.update({
        "top20": keep, "n_hits": len(keep),
        "best_identity": round(b["ani"] / 100.0, 4) if (b and b["af_pass"]) else None,
        "best_align_score": b["ani"] if b else None, "best_ani": b["ani"] if b else None,
        "best_af_query": b["af_query"] if b else None, "best_af_ref": b["af_ref"] if b else None,
        "best_ref": b["genome_id"] if b else None, "af_pass": b["af_pass"] if b else False,
        "ani_class": cls, "novelty_interpretation": interp,
        "excluded_hits": [h["genome_id"] for h in record.get("top20") or []
                          if h["genome_id"] in acc]})
    return out


# ----------------------------------------------------------------------- taxonomy
def panel_ids(contigs_dir=PANEL_CONTIGS):
    return sorted(f[:-4] for f in os.listdir(contigs_dir) if f.endswith(".fna"))


def panel_lineages(gids, acc_map_path=C.ACC_MAP):
    """{gid: {'accessions', 'lineage', 'length'}} for panel genomes found in the GTDB r226 ->
    BV-BRC accession map (lineage of the first sorted accession; length = BV-BRC genome
    length)."""
    want = set(gids)
    accs, length = {}, {}
    with gzip.open(acc_map_path, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ia, ib = head.index("gtdb_accession"), head.index("bvbrc_genome_id")
        il = head.index("bvbrc_genome_length")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            gid = f[ib].strip()
            if gid in want:
                accs.setdefault(gid, set()).add(f[ia])
                try:
                    length[gid] = int(f[il])
                except ValueError:
                    pass
    out = {}
    for gid, a in accs.items():
        a = sorted(a)
        lin = {k: v for k, v in R.gtdb_lineage(a[0]).items() if v}
        out[gid] = {"accessions": a, "lineage": lin, "length": length.get(gid, 0)}
    return out


def panel_relation(a, b):
    """plib.relation plus the species split: a same-genus pair of one species is
    'same_species' (not a contaminant at species resolution; never a donor class)."""
    rel = P.relation(a, b)
    if rel == "same_genus" and a.get("species") and a.get("species") == b.get("species"):
        return "same_species"
    return rel


def choose_donor(gid, cls, lineages, need_bp):
    """CRC32('<gid>|<class>') over the sorted panel genomes of that relation whose genome
    length can supply the largest dose (all of the class when none can).
    -> (donor, pool kind)."""
    lin = lineages[gid]["lineage"]
    cands = sorted(d for d in lineages
                   if d != gid and panel_relation(lin, lineages[d]["lineage"]) == cls)
    if not cands:
        return None, None
    reach = [d for d in cands if lineages[d].get("length", 0) >= need_bp]
    pool, kind = (reach, "reachable") if reach else (cands, "all")
    return pool[P.crc32(f"{gid}|{cls}") % len(pool)], kind


def select_sources(lineages, n, classes=PANEL_CLASSES):
    """n sources in CRC32(gid) order among genomes with a genus and a donor in every class."""
    out = []
    for gid in sorted(lineages, key=lambda g: (P.crc32(g), g)):
        lin = lineages[gid]["lineage"]
        if not lin.get("genus"):
            continue
        have = {panel_relation(lin, lineages[d]["lineage"]) for d in lineages if d != gid}
        if all(c in have for c in classes):
            out.append(gid)
        if len(out) >= n:
            break
    return out


# -------------------------------------------------------------------------- driver
def panel_mag_id(gid, comp, cls, dose):
    return P.check_id(f"{PANEL_SAMPLE}{C.MAG_SEP}{gid}_c{int(round(comp * 100)):02d}_{cls}_"
                      f"{P.dose_code(dose)}")


def _read_genome(contigs_dir, gid):
    return [(n, s) for n, _, s in C.read_fasta(os.path.join(contigs_dir, f"{gid}.fna"))]


def make_settings(gids, completeness, doses, classes, contigs_dir, selection="gids"):
    """What a panel depends on (JSON-normalised; stored as panel.json `settings`)."""
    return json.loads(json.dumps({
        "gids": list(gids), "selection": selection, "completeness": list(completeness),
        "doses": sorted(doses), "classes": list(classes), "mean_frag": MEAN_FRAG,
        "min_frag": MIN_FRAG, "seed": SEED, "contigs_dir": os.path.abspath(contigs_dir)}))


def panel_current(out, settings):
    """The stored manifest when it was made with these settings and every FASTA still has its
    recorded sha256; else None (make then rebuilds)."""
    mpath = os.path.join(out, "panel.json")
    if not os.path.exists(mpath):
        return None
    old = C.read_json(mpath)
    if old.get("settings") != settings:
        return None
    for e in old["mags"].values():
        f = e.get("fasta")
        if not (f and e.get("sha256") and os.path.exists(f) and C.sha256_file(f) == e["sha256"]):
            return None
    return old


def make(out, gids, *, completeness=COMPLETENESS, doses=P.DOSES, classes=PANEL_CLASSES,
         contigs_dir=PANEL_CONTIGS, lineages=None, selection="gids"):
    """Write out/bins/<mag>.fa, out/panel.json (manifest) and out/truth.tsv. Source and donor
    genomes are read from contigs_dir (read only). Every entry records its FASTA path and
    sha256; panel.json records the settings. A panel made with the same settings whose FASTAs
    all still have their sha256 is kept as it is (nothing is rewritten); otherwise everything
    is rewritten (deterministically) and FASTAs that are not in the new manifest are removed,
    with panel.json written last."""
    settings = make_settings(gids, completeness, doses, classes, contigs_dir, selection)
    old = panel_current(out, settings)
    if old is not None:
        C.log(f"panel {out}: {len(old['mags'])} MAGs current (same settings, FASTA sha256 "
              f"unchanged); nothing rewritten", "planted")
        return old["mags"]
    lin = lineages if lineages is not None else panel_lineages(panel_ids(contigs_dir))
    bins = os.path.join(out, "bins")
    mpath = os.path.join(out, "panel.json")
    if os.path.exists(mpath):
        P.remove(mpath)                    # no manifest until the new one is complete
    entries, truth = {}, []
    for gid in gids:
        if gid not in lin:
            C.log(f"panel {gid}: not in the GTDB accession map, skipped", "planted")
            continue
        genome = _read_genome(contigs_dir, gid)
        for comp in completeness:
            src, smeta = degrade(genome, comp, rng_for("keep", gid, comp), rng_for("frag", gid))
            m0 = panel_mag_id(gid, comp, "none", 0.0)
            write_panel_mag(os.path.join(bins, f"{m0}.fa"), m0, src, [])
            base = {"source": gid, "source_accessions": lin[gid]["accessions"]}
            entries[m0] = dict(smeta, **base, mag=m0, donor=None, relation=None,
                               dose_target=0.0, dose_realized=0.0, status="ok")
            truth += truth_rows(m0, src, [], {"source": gid, "donor": "", "relation": "",
                                              "completeness_target": comp, "dose_target": 0.0})
            for cls in classes:
                donor, kind = choose_donor(gid, cls, lin, max(doses) * smeta["src_bp"])
                if donor is None:
                    C.log(f"panel {gid}: no {cls} donor", "planted")
                    continue
                dfr = donor_fragments(_read_genome(contigs_dir, donor), rng_for("frag", donor))
                for dose in sorted(doses):
                    graft, dmeta = plant(src, dfr, dose, rng_for("graft", gid, comp, donor))
                    m = panel_mag_id(gid, comp, cls, dose)
                    write_panel_mag(os.path.join(bins, f"{m}.fa"), m, src, graft)
                    entries[m] = dict(smeta, **dmeta, **base, mag=m, donor=donor, relation=cls,
                                      donor_pool=kind,
                                      donor_accessions=lin[donor]["accessions"],
                                      baseline_mag=m0)
                    truth += truth_rows(m, src, graft, {
                        "source": gid, "donor": donor, "relation": cls,
                        "completeness_target": comp, "dose_target": dose})
    for m, e in entries.items():
        e["fasta"] = os.path.abspath(os.path.join(bins, f"{m}.fa"))
        e["sha256"] = C.sha256_file(e["fasta"])
    if os.path.isdir(bins):
        for f in C.list_fastas(bins):
            if C.fasta_stem(f) not in entries:
                P.remove(f)                # a MAG of an earlier panel with other settings
    C.write_tsv(os.path.join(out, "truth.tsv"), truth, TRUTH_COLUMNS)
    C.write_json(mpath, {
        "mags": entries, "completeness": list(completeness), "doses": list(doses),
        "classes": list(classes), "mean_frag": MEAN_FRAG, "min_frag": MIN_FRAG, "seed": SEED,
        "settings": settings, "created": C.now_ct(), "code": C.code_provenance()})
    return entries


def plan_counts(gids, *, completeness=COMPLETENESS, doses=P.DOSES, classes=PANEL_CLASSES,
                contigs_dir=PANEL_CONTIGS, lineages=None):
    """What make() would plant, computed in memory (nothing is written): per (class, dose,
    completeness) the number of MAGs with status ok, planted contigs and planted bp, plus
    the shortfall MAGs. Used to size the full run (DESIGN 6: >= 20 planted contigs per class)."""
    lin = lineages if lineages is not None else panel_lineages(panel_ids(contigs_dir))
    cells = collections.defaultdict(lambda: {"mags": 0, "contigs": 0, "bp": 0, "shortfall": 0})
    genomes = {}

    def genome(g):
        if g not in genomes:
            genomes[g] = _read_genome(contigs_dir, g)
        return genomes[g]
    n_src = 0
    for gid in gids:
        if gid not in lin:
            continue
        n_src += 1
        for comp in completeness:
            src, smeta = degrade(genome(gid), comp, rng_for("keep", gid, comp),
                                 rng_for("frag", gid))
            for cls in classes:
                donor, _ = choose_donor(gid, cls, lin, max(doses) * smeta["src_bp"])
                if donor is None:
                    continue
                dfr = donor_fragments(genome(donor), rng_for("frag", donor))
                for dose in sorted(doses):
                    graft, dmeta = plant(src, dfr, dose, rng_for("graft", gid, comp, donor))
                    c = cells[(cls, dose, comp)]
                    if dmeta["status"] != "ok":
                        c["shortfall"] += 1
                        continue
                    c["mags"] += 1
                    c["contigs"] += len(graft)
                    c["bp"] += dmeta["donor_bp"]
        genomes.clear()
    by_class = collections.defaultdict(lambda: {"mags": 0, "contigs": 0, "bp": 0,
                                                "shortfall": 0})
    for (cls, _, _), c in cells.items():
        for k, v in c.items():
            by_class[cls][k] += v
    return {"n_sources": n_src, "completeness": list(completeness), "doses": sorted(doses),
            "classes": list(classes),
            "cells": [dict(c, relation=k[0], dose=k[1], completeness=k[2])
                      for k, c in sorted(cells.items())],
            "by_class": {k: dict(v) for k, v in sorted(by_class.items())}}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, hlp in (("make", "write panel-arm MAGs, manifest and truth (kept when current)"),
                      ("plan", "planted contigs per class x dose x completeness, computed in "
                               "memory (nothing written; JSON on stdout)")):
        p = sub.add_parser(name, help=hlp)
        if name == "make":
            p.add_argument("--out", required=True)
        g = p.add_mutually_exclusive_group(required=True)
        g.add_argument("--gids", nargs="+")
        g.add_argument("--n-sources", type=int)
        p.add_argument("--completeness", nargs="+", type=float, default=list(COMPLETENESS))
        p.add_argument("--doses", nargs="+", type=float, default=list(P.DOSES))
        p.add_argument("--classes", nargs="+", default=list(PANEL_CLASSES))
    a = ap.parse_args(argv)
    if a.cmd == "make":
        P.guard_work(a.out)
    lin = panel_lineages(panel_ids())
    gids = a.gids or select_sources(lin, a.n_sources, tuple(a.classes))
    if a.cmd == "plan":
        out = plan_counts(gids, completeness=tuple(a.completeness), doses=tuple(a.doses),
                          classes=tuple(a.classes), lineages=lin)
        json.dump(dict(out, gids=gids), sys.stdout, indent=1)
        sys.stdout.write("\n")
        return out
    make(a.out, gids, completeness=tuple(a.completeness), doses=tuple(a.doses),
         classes=tuple(a.classes), lineages=lin,
         selection=f"n_sources={a.n_sources}" if a.n_sources else "gids")


if __name__ == "__main__":
    main()
