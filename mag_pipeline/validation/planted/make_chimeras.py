#!/usr/bin/env python
"""Real-chimera arm generator (mag_pipeline DESIGN.md section 6).

    cd ~/Documents/prFBA
    PY=~/Documents/py_venv/bin/python
    $PY -m mag_pipeline.validation.planted.make_chimeras --work W --samples S [S ...]
        [--recipients MAG ...] [--classes same_phylum diff_phylum] [--doses 0.10 0.30]
        [--relation-source r232|r226] [--donor-pool all|reachable] [--rebuild]

Recipients are the sample's HQ bins (keep/bins.tsv quality HQ = CheckM2 >= 90 / < 5 and GUNC
pass). Donors are other HQ bins of the same sample, so coverage profiles come from the same
depth tables. For each recipient and relation class, one donor is chosen deterministically:
CRC32('<recipient>|<class>') modulo the number of sorted candidates of that class (the brief's
rule; default `--donor-pool all`). Opt-in `--donor-pool reachable` first sets aside candidates
whose contigs >= 1 kb cannot reach the band of the largest design dose (at least 27% of the
recipient's bp, see Doses) when any candidate can. The choice depends only on the sample's HQ bins and the full design (never
on --recipients/--doses subsets), so a pilot chimera is byte-identical to the same chimera of
the full run.

Doses (take_doses, rule plib.DOSE_RULE): the donor's contigs >= 1 kb are put in one
CRC32('<recipient>|<donor>|<contig>') order per pair and taken whole. The doses of a pair are
built in ascending order over the full design (always all of plib.DOSES, whatever --doses asks
for), each starting from the previous dose's set: the order is walked from its start and every
unused contig is added whose length keeps the total at or below dose x (1 + DOSE_TOL) of the
recipient's bp, until the total reaches the dose itself. The dose is emitted when the total lies
in its band, dose x (1 +- DOSE_TOL): so the realized dose is at or above the target unless no
unused contig fits under the band's top (then at least dose x (1 - DOSE_TOL)), and never above
the top. Doses are nested (each dose's set contains the lower doses' sets; the bands are
disjoint, so no two doses share a set); a contig too long for a low dose's band waits for a
higher dose. A dose is not emitted when the donor's usable bp cannot reach the band
(`shortfall`) or the walk ends outside it (`off_target`); both are recorded under `skipped`. Dose 0 is the recipient alone, one per pair, audited later with that
pair's donor absent (its flags are the recipient's baseline under that panel).

Outputs (work/<S>/): chimeras/<cid>.fa (contigs '<cid>|<original id>', recipient contigs in
file order, then the donor contigs in the pair's CRC32 order), chimeras.json (manifest: settings,
pairs, chimeras, skipped), truth.tsv (chimera contig length origin donor_mag relation
dose_target dose_realized), pairs.tsv.

Reruns: a manifest made with other settings (relation source, donor-pool rule, dose rule or
tolerance, minimum donor contig, design doses) is refused before anything is written, unless
--rebuild (the sample's chimeras are then planned afresh). A chimera FASTA is kept only when
its manifest entry has the same donor and donor contigs and the file's sha256 equals the
recorded one; otherwise it is rewritten. Entries the current plan no longer emits (a dose now
skipped, a pair no longer planned) are pruned from the manifest and their FASTAs removed.
"""
from __future__ import annotations

import argparse
import math
import os

from mag_pipeline import common as C
from mag_pipeline.validation.planted import plib as P

TRUTH_COLUMNS = ("chimera", "contig", "length", "origin", "donor_mag", "relation",
                 "dose_target", "dose_realized")
PAIR_COLUMNS = ("sample", "recipient", "relation", "donor", "n_candidates", "n_reachable",
                "donor_pool", "relation_r232", "relation_r226", "recipient_bp",
                "donor_bp_usable")
SKIP_REASONS = ("shortfall", "off_target", "duplicate")


# ------------------------------------------------------------------------ core logic
def pair_order(recipient, donor, donor_contigs, min_len=P.MIN_DONOR_CONTIG):
    """Donor contigs >= min_len in the pair's CRC32 order: [(name, seq)]."""
    usable = [(n, s) for n, s in donor_contigs if len(s) >= min_len]
    return sorted(usable, key=lambda ns: (P.crc32(f"{recipient}|{donor}|{ns[0]}"), ns[0]))


def dose_band(dose, tol=P.DOSE_TOL):
    """(low, high) realized-dose fractions accepted for a target dose."""
    return dose * (1 - tol), dose * (1 + tol)


def dose_bounds(dose, recipient_bp, tol=P.DOSE_TOL):
    """(low, high) donor bp accepted for a target dose: its band in whole bp, inclusive. A
    1e-6 bp slack absorbs float error, so an exact edge (0.18 x 100 kb = 18 kb) is inside."""
    lo, hi = dose_band(dose, tol)
    return math.ceil(lo * recipient_bp - 1e-6), math.floor(hi * recipient_bp + 1e-6)


def target_bp(dose, recipient_bp):
    """The dose in whole bp (the walk stops once its total reaches it); the same 1e-6 bp slack
    as dose_bounds."""
    return math.ceil(dose * recipient_bp - 1e-6)


def check_bands(doses=P.DOSES, tol=P.DOSE_TOL):
    """The bands of consecutive doses must not overlap (otherwise two doses could share one
    contig set)."""
    ds = sorted(doses)
    for a, b in zip(ds, ds[1:]):
        if dose_band(a, tol)[1] >= dose_band(b, tol)[0]:
            raise ValueError(f"dose bands of {a} and {b} overlap at tolerance {tol}")


def take_doses(order, recipient_bp, doses=P.DOSES, tol=P.DOSE_TOL):
    """Nested whole-contig dose sets of one pair (see the module docstring).
    -> {dose: (chosen [(name, seq)] in the pair's order, bp, status)}, status 'ok' (realized
    dose within the band: at or above the target, or below it only when no unused contig fits
    under the band's top), 'shortfall' (the donor's usable bp is below the band) or
    'off_target' (enough bp, but the walk ends outside the band)."""
    check_bands(doses, tol)
    rank = {name: i for i, (name, _) in enumerate(order)}
    total = sum(len(s) for _, s in order)
    used, bp, out = {}, 0, {}
    for dose in sorted(doses):
        lo, hi = dose_bounds(dose, recipient_bp, tol)
        tgt = target_bp(dose, recipient_bp)
        for name, seq in order:
            if bp >= tgt:
                break
            if name in used or bp + len(seq) > hi:
                continue
            used[name] = seq
            bp += len(seq)
        status = "ok" if lo <= bp <= hi else ("shortfall" if total < lo else "off_target")
        out[dose] = (sorted(used.items(), key=lambda kv: rank[kv[0]]), bp, status)
    return out


def choose_donor(recipient, cls, candidates, usable_bp, recipient_bp, max_dose=max(P.DOSES),
                 reachable_only=False):
    """Deterministic donor of a class: CRC32('<recipient>|<class>') over the sorted candidates
    (the brief's rule). With reachable_only, over the candidates whose usable bp reaches the
    lower edge of max_dose's band (all candidates when none can).
    -> (donor, pool kind, n_reachable)."""
    cands = sorted(candidates)
    if not cands:
        return None, None, 0
    need = dose_bounds(max_dose, recipient_bp)[0]
    reach = [m for m in cands if usable_bp[m] >= need]
    pool, kind = (reach, "reachable") if (reachable_only and reach) else (cands, "all")
    return pool[P.crc32(f"{recipient}|{cls}") % len(pool)], kind, len(reach)


def plan_sample(sample, lineages, relation_source="r232", classes=P.ALL_CLASSES,
                recipients=None, bins=None, donor_pool="all"):
    """Pairs of one sample. lineages: {mag: {'r232': {...}, 'r226': {...}}}; bins: {mag:
    [(contig, seq)]} (read from the rollout when None). -> list of pair dicts."""
    hq = sorted(lineages)
    bins = bins if bins is not None else {m: P.read_bin(sample, m) for m in hq}
    total_bp = {m: sum(len(s) for _, s in bins[m]) for m in hq}
    usable = {m: sum(len(s) for _, s in bins[m] if len(s) >= P.MIN_DONOR_CONTIG) for m in hq}
    pairs = []
    for rec in hq:
        if recipients is not None and rec not in recipients:
            continue
        by_cls = {}
        for d in hq:
            if d == rec:
                continue
            cls = P.relation(lineages[rec].get(relation_source), lineages[d].get(relation_source))
            by_cls.setdefault(cls, []).append(d)
        for cls in P.ALL_CLASSES:
            if cls not in classes or cls not in by_cls:
                continue
            donor, kind, n_reach = choose_donor(rec, cls, by_cls[cls], usable, total_bp[rec],
                                                reachable_only=(donor_pool == "reachable"))
            other = "r226" if relation_source == "r232" else "r232"
            pairs.append({
                "sample": sample, "recipient": rec, "relation": cls, "donor": donor,
                "n_candidates": len(by_cls[cls]), "n_reachable": n_reach, "donor_pool": kind,
                "relation_r232": P.relation(lineages[rec].get("r232"), lineages[donor].get("r232")),
                "relation_r226": P.relation(lineages[rec].get("r226"), lineages[donor].get("r226")),
                "relation_source": relation_source, "relation_other_source": other,
                "recipient_bp": total_bp[rec], "donor_bp_usable": usable[donor],
            })
    return pairs, bins


def build_series(pair, bins, doses=P.DOSES, tol=P.DOSE_TOL):
    """Chimeras of one pair at dose 0 and the requested doses. The dose sets are always planned
    over the full design (plib.DOSES): a chimera does not depend on which doses are requested,
    so the pilot's chimeras equal the full run's.
    -> (emitted [(entry, records, truth_rows)], skipped [entry with 'reason'])."""
    unknown = set(doses) - set(P.DOSES)
    if unknown:
        raise ValueError(f"not design doses: {sorted(unknown)} (design {P.DOSES})")
    rec, donor, cls = pair["recipient"], pair["donor"], pair["relation"]
    rec_contigs = bins[rec]
    rec_bp = sum(len(s) for _, s in rec_contigs)
    order = pair_order(rec, donor, bins[donor])
    plan = take_doses(order, rec_bp, P.DOSES, tol)
    want = {0.0, *doses}
    emitted, skipped, prev_ok = [], [], None
    for dose in (0.0,) + tuple(sorted(P.DOSES)):
        chosen, dbp, status = plan[dose] if dose > 0 else ([], 0, "ok")
        names = [n for n, _ in chosen]
        if dose > 0 and status == "ok":
            if prev_ok is not None and set(names) == prev_ok:
                status = "duplicate"          # cannot happen with disjoint bands; kept as a guard
            else:
                prev_ok = set(names)
        if dose not in want:
            continue
        cid = P.chimera_id(rec, cls, dose)
        realized = dbp / rec_bp if rec_bp else 0.0
        entry = {
            "chimera": cid, "sample": pair["sample"], "recipient": rec, "donor": donor,
            "relation": cls, "relation_r232": pair["relation_r232"],
            "relation_r226": pair["relation_r226"], "relation_source": pair["relation_source"],
            "dose_target": dose, "dose_realized": round(realized, 6),
            "dose_band": [round(x, 6) for x in dose_band(dose, tol)] if dose > 0 else [0.0, 0.0],
            "overshoot": round(realized / dose, 4) if dose > 0 else None,
            "recipient_bp": rec_bp, "recipient_contigs": len(rec_contigs),
            "donor_bp_usable": pair["donor_bp_usable"], "donor_bp_added": dbp,
            "donor_contigs": names, "donor_pool": pair["donor_pool"], "status": status,
        }
        if status != "ok":
            skipped.append(dict(entry, reason=status))
            continue
        records = [(C.contig_name(cid, n), s) for n, s in rec_contigs] + \
                  [(C.contig_name(cid, n), s) for n, s in chosen]
        if len({n for n, _ in records}) != len(records):
            raise ValueError(f"{cid}: duplicate contig names (recipient and donor overlap?)")
        truth = [{"chimera": cid, "contig": C.contig_name(cid, n), "length": len(s),
                  "origin": "recipient", "donor_mag": donor, "relation": cls,
                  "dose_target": dose, "dose_realized": realized} for n, s in rec_contigs]
        truth += [{"chimera": cid, "contig": C.contig_name(cid, n), "length": len(s),
                   "origin": "donor", "donor_mag": donor, "relation": cls,
                   "dose_target": dose, "dose_realized": realized} for n, s in chosen]
        emitted.append((entry, records, truth))
    return emitted, skipped


def lineages_for(sample, mags, step1=None, check_identity=True):
    """{mag: {'r232': lineage, 'r226': lineage, 'r232_identical': bool}} of the HQ bins."""
    g = P.gtdbtk_r232(mags, check_identity=check_identity)
    out = {}
    for m in mags:
        r226 = {}
        if step1:
            r226 = P.r226_lineage(step1["selection"].get(m), step1["hits_mapped"].get(m))
        out[m] = {"r232": (g.get(m) or {}).get("lineage") or {}, "r226": r226,
                  "r232_identical": (g.get(m) or {}).get("identical")}
    return out


def manifest_settings(relation_source, donor_pool):
    """Settings a manifest is made with; a rerun with others is refused (or --rebuild)."""
    return {"relation_source": relation_source, "donor_pool_rule": donor_pool,
            "dose_rule": P.DOSE_RULE, "dose_tolerance": P.DOSE_TOL,
            "min_donor_contig": P.MIN_DONOR_CONTIG, "doses_design": list(P.DOSES)}


def _settings_diff(man, settings):
    return {k: [man.get(k), v] for k, v in settings.items() if man.get(k) != v}


def make_sample(work, sample, *, recipients=None, classes=P.ALL_CLASSES, doses=P.DOSES,
                relation_source="r232", check_identity=True, donor_pool="all", rebuild=False):
    """Write/refresh work/<S>/{chimeras/, chimeras.json, truth.tsv, pairs.tsv} (see the module
    docstring for the rerun rules). Everything is planned in memory before the first write."""
    settings = manifest_settings(relation_source, donor_pool)
    old = P.load_manifest(work, sample)
    if old and not rebuild:
        diff = _settings_diff(old, settings)
        if diff:
            raise ValueError(f"{sample}: chimeras.json was made with other settings {diff}; "
                             f"nothing written (pass --rebuild to plan this sample afresh)")
    hq = P.hq_bins(sample)
    if len(hq) < 2:
        C.log(f"{sample}: {len(hq)} HQ bins, no pairs", "planted")
        return None
    try:
        step1 = P.load_sample_step1(work, sample)
    except FileNotFoundError:
        if relation_source == "r226":
            raise
        step1 = None
    lin = lineages_for(sample, sorted(hq), step1, check_identity)
    not_ident = sorted(m for m, v in lin.items() if v["r232_identical"] is False)
    if not_ident and relation_source == "r232":
        C.log(f"{sample}: {len(not_ident)} HQ bins differ from the classified FASTAs; their "
              f"R232 lineage is dropped (class unknown): {not_ident[:5]}", "planted")
    recs = set(recipients) if recipients else None
    pairs, bins = plan_sample(sample, lin, relation_source, classes, recs, donor_pool=donor_pool)
    series = [(p, *build_series(p, bins, doses)) for p in pairs]

    keep_old = old if (old and not rebuild) else None
    man = {"sample": sample, "chimeras": dict((keep_old or {}).get("chimeras") or {}),
           "skipped": dict((keep_old or {}).get("skipped") or {}),
           "pairs": dict((keep_old or {}).get("pairs") or {})}
    # prune what the plan no longer makes, within the scope of this call (recipients x classes)
    planned_pairs = {f"{p['recipient']}|{p['relation']}" for p in pairs}
    in_scope = (lambda e: (recs is None or e["recipient"] in recs) and e["relation"] in classes)
    stale = []
    for book in ("chimeras", "skipped"):
        for cid, e in list(man[book].items()):
            if in_scope(e) and f"{e['recipient']}|{e['relation']}" not in planned_pairs:
                man[book].pop(cid)
                stale.append(cid)
    for k, row in list(man["pairs"].items()):
        if in_scope(row) and k not in planned_pairs:
            man["pairs"].pop(k)
    n_written = n_kept = 0
    for pair, emitted, skipped in series:
        man["pairs"][f"{pair['recipient']}|{pair['relation']}"] = {k: pair[k] for k in PAIR_COLUMNS}
        for entry, records, _ in emitted:
            cid = entry["chimera"]
            fa = P.chimera_fasta(work, sample, cid)
            prev = man["chimeras"].get(cid)
            if prev and os.path.exists(fa) and prev.get("donor") == entry["donor"] \
                    and prev.get("donor_contigs") == entry["donor_contigs"] \
                    and prev.get("sha256") == C.sha256_file(fa):
                n_kept += 1
            else:
                P.checked(fa)
                C.write_fasta(fa, records)
                n_written += 1
            entry["fasta"] = fa
            entry["sha256"] = C.sha256_file(fa)
            man["chimeras"][cid] = entry
            man["skipped"].pop(cid, None)
        for entry in skipped:
            cid = entry["chimera"]
            if man["chimeras"].pop(cid, None) is not None:
                stale.append(cid)
            man["skipped"][cid] = entry
    keep = set(man["chimeras"])
    for cid in sorted(set(stale) - keep):
        fa = P.chimera_fasta(work, sample, cid)
        if os.path.exists(fa):
            P.remove(fa)
    if rebuild and old:
        for cid in sorted(set(old.get("chimeras") or {}) - keep):
            fa = P.chimera_fasta(work, sample, cid)
            if os.path.exists(fa):
                P.remove(fa)
    man.update(settings)
    man.update({"hq_bins": sorted(hq),
                "lineages": {m: {"r232": v["r232"], "r226": v["r226"],
                                 "r232_identical": v["r232_identical"]} for m, v in lin.items()},
                "updated": C.now_ct(), "code": C.code_provenance()})
    truth = truth_rows(man)               # verifies every FASTA against its entry first
    C.write_json(P.sdir(work, sample, "chimeras.json"), man)
    C.write_tsv(P.sdir(work, sample, "truth.tsv"), truth, TRUTH_COLUMNS)
    C.write_tsv(P.sdir(work, sample, "pairs.tsv"),
                [man["pairs"][k] for k in sorted(man["pairs"])], PAIR_COLUMNS)
    reasons = {}
    for e in man["skipped"].values():
        reasons[e["reason"]] = reasons.get(e["reason"], 0) + 1
    C.log(f"{sample}: {len(pairs)} pairs planned; {len(man['chimeras'])} chimeras in the "
          f"manifest ({n_written} written, {n_kept} kept); skipped {reasons}; "
          f"{len(set(stale) - keep)} pruned", "planted")
    return man


def truth_rows(man):
    """Per-contig truth rows from the manifest and the chimera FASTAs. Each FASTA must still
    have the sha256 its manifest entry records (ValueError otherwise)."""
    rows = []
    for cid in sorted(man["chimeras"]):
        e = man["chimeras"][cid]
        if C.sha256_file(e["fasta"]) != e["sha256"]:
            raise ValueError(f"{cid}: {e['fasta']} differs from its manifest entry "
                             f"(rerun make_chimeras)")
        donor = set(e["donor_contigs"])
        for name, _, seq in C.read_fasta(e["fasta"]):
            orig = C.split_contig_name(name)[1]
            rows.append({"chimera": cid, "contig": name, "length": len(seq),
                         "origin": "donor" if orig in donor else "recipient",
                         "donor_mag": e["donor"], "relation": e["relation"],
                         "dose_target": e["dose_target"], "dose_realized": e["dose_realized"]})
    return rows


def write_truth(work, sample, man):
    """truth.tsv from the manifest and the chimera FASTAs (rebuilt every time)."""
    rows = truth_rows(man)
    C.write_tsv(P.sdir(work, sample, "truth.tsv"), rows, TRUTH_COLUMNS)
    return rows


# ------------------------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", default=P.WORK_DEFAULT)
    ap.add_argument("--samples", nargs="+", default=list(P.SAMPLES))
    ap.add_argument("--recipients", nargs="*", help="only these recipient MAG ids (pilot)")
    ap.add_argument("--classes", nargs="*", default=list(P.ALL_CLASSES))
    ap.add_argument("--doses", nargs="*", type=float, default=list(P.DOSES),
                    help="doses besides 0 (fractions of recipient bp)")
    ap.add_argument("--relation-source", choices=("r232", "r226"), default="r232")
    ap.add_argument("--donor-pool", choices=("all", "reachable"), default="all",
                    help="CRC32 over all candidates of a class (default, the brief's rule) or "
                         "only over those that can supply the largest dose")
    ap.add_argument("--rebuild", action="store_true",
                    help="plan the samples afresh although chimeras.json was made with other "
                         "settings (its chimeras are replaced)")
    ap.add_argument("--no-identity-check", action="store_true",
                    help="skip the sha256 check of local bins vs the GTDB-Tk-classified FASTAs")
    a = ap.parse_args(argv)
    work = P.guard_work(a.work)
    for d in a.doses:
        if d not in P.DOSES:
            raise SystemExit(f"dose {d} is not a design dose {P.DOSES}")
    for s in a.samples:
        make_sample(work, s, recipients=a.recipients or None, classes=tuple(a.classes),
                    doses=tuple(a.doses), relation_source=a.relation_source,
                    check_identity=not a.no_identity_check, donor_pool=a.donor_pool,
                    rebuild=a.rebuild)


if __name__ == "__main__":
    main()
