"""Build reference_maps/clearinghouse_r232_twins.tsv.gz (+ .json stamps): for each of the clearinghouse's 78,132 novel
representatives, its GTDB r232 twin, if the clearinghouse's own skani census shows one. Landing 2 (2026-12-16).

Why: the novel representatives were chosen in 2026-10 as genomes outside the GTDB r220 species (clearinghouse
novel_all_representatives, 2026-10-04). GTDB r232 named many new species since, and about 29% of the novel reps now
fall inside an r232 species. clearinghouse.py tags a profile row or contig call whose best reference is such a rep
with its twin's r232 species (taxonomy_status 'novel_rep:r232_twin'), and splits the joint reads share three ways:
GTDB r232 / novel reps with an r232 twin / novel reps beyond r232 (unresolved reps counted on their own).

Criterion (CRITERION, in every row): the best GTDB r232 genome at skani ANI >= 95 in the clearinghouse skani_distances
census, ANI-only (no alignment-fraction bar); species via GTDB r232 taxonomy. The census input (--census,
rep_to_gtdb95.tsv: novel_rep, best_ani, gtdb_genome; 23,151 rows) was made on poplar from the KBDL
genome_clearhouse.skani_distances parquet (rows of GTDB genomes against novel_all_representatives; ANI =
round(100 x (1 - distance), 2); the best GTDB genome per novel rep at ANI >= 95, over every GTDB genome in the store,
r220 and r232 loads alike). The best genome is NOT always a species representative; its r232 species comes from the
full r232 taxonomy (--r232-taxonomy, bac120 + ar53, 901,341 genomes) and the species representative from the reps
taxonomy (--gtdb-reps-taxonomy, one genome per species).

Statuses (r232_twin_status):
  r232_twin     the census genome is in GTDB r232: exactly (accession_match exact) or as its GCA/GCF pair of the
                same version (gca_gcf_pair, the same assembly). It is then also the best r232 genome.
  beyond_r232   no GTDB genome of the store at ANI >= 95 (the store holds 897,560 of r232's 901,341 genomes)
  unresolved    the census genome is not an r232 genome (an r220-only genome, or r232 holds another version of it):
                an r232 genome at ANI >= 95 may still exist, but the census input names only the best one. Counted on
                its own, never as beyond_r232.

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/greedy_stage/build_r232_twins.py

Inputs kept in the repo (RAW = reference_maps/raw/clearinghouse_r232_twins/, copied byte for byte on 2026-12-17 from
the scratch files the table was first built from, so the build reproduces after scratch cleanup): the census
RAW/rep_to_gtdb95.tsv and GTDB r232's full taxonomy RAW/gtdb232dir_r232_{bac120,ar53}_taxonomy.tsv.gz (GTDB data,
CC BY-SA 4.0). They are the defaults of --census and --r232-taxonomy. The other two inputs are outside the repo:
the reps taxonomy of the local GTDB-Tk r232 package (~/Documents/gtdbtk_data/release232/taxonomy/gtdb_taxonomy.tsv)
and taxfold's novel_reps_names.txt (build_self_derived.DEFAULTS).

Read only on every input; writes only --out/clearinghouse_r232_twins.{tsv.gz,json}. The json stamps every input by
role (file name, path: repo-relative inside the repo, else with ~ for the home, sha256, size) and the counts, including the unresolved
ones and why.
"""
import argparse
import collections
import csv
import gzip
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_self_derived import DEFAULTS, N_GTDB, N_NOVEL, PRFBA, gca_gcf_pair, sha256, strip_gtdb_prefix  # noqa: E402

TABLE = "clearinghouse_r232_twins.tsv.gz"
COLUMNS = ("genome_id", "r232_twin_status", "r232_twin_genome", "r232_twin_species", "r232_twin_species_rep",
           "twin_ani", "census_gtdb_genome", "accession_match", "unresolved_reason", "criterion")
CRITERION = ("best GTDB r232 genome at skani ANI >= 95 in the clearinghouse skani_distances census, ANI-only; "
             "species via GTDB r232 taxonomy")
STATUSES = ("r232_twin", "beyond_r232", "unresolved")
N_CENSUS = 23151
RAW = os.path.join(PRFBA, "reference_maps", "raw", "clearinghouse_r232_twins")
RAW_DEFAULTS = dict(census=os.path.join(RAW, "rep_to_gtdb95.tsv"),
                    r232_taxonomy=[os.path.join(RAW, f"gtdb232dir_r232_{d}_taxonomy.tsv.gz") for d in ("bac120", "ar53")])


def _open(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def read_taxonomy(paths):
    """{accession (RS_/GB_ stripped): lineage} of GTDB taxonomy tables."""
    out = {}
    for p in paths:
        with _open(p) as fh:
            for line in fh:
                if line.strip():
                    acc, lin = line.rstrip("\n").split("\t")
                    acc = strip_gtdb_prefix(acc)
                    if acc in out:
                        raise SystemExit(f"{acc} twice in the r232 taxonomy")
                    out[acc] = lin
    return out


def _where(p):
    """p relative to the repo root when inside it (a durable, tracked input), else absolute with ~ for the home."""
    p, home = os.path.abspath(p), os.path.expanduser("~")
    if p.startswith(PRFBA + os.sep):
        return os.path.relpath(p, PRFBA)
    return "~" + p[len(home):] if p.startswith(home + os.sep) else p


def build(a):
    names = sorted(x.strip() for x in open(a.novel_names) if x.strip())
    if len(names) != N_NOVEL or len(set(names)) != N_NOVEL:
        raise SystemExit(f"{a.novel_names}: expected {N_NOVEL:,} unique novel rep ids")
    tax = read_taxonomy(a.r232_taxonomy)
    reps = read_taxonomy([a.gtdb_reps_taxonomy])
    if len(reps) != N_GTDB:
        raise SystemExit(f"{a.gtdb_reps_taxonomy}: {len(reps):,} reps, expected {N_GTDB:,}")
    rep_of = {}
    for acc, lin in reps.items():
        sp = lin.split(";")[-1]
        if not sp.startswith("s__") or sp in rep_of:
            raise SystemExit(f"reps taxonomy: species {sp!r} of {acc} is not one rep's own")
        if tax.get(acc) != lin:
            raise SystemExit(f"reps taxonomy: {acc} is not in the full r232 taxonomy with the same lineage")
        rep_of[sp] = acc
    by_number = collections.defaultdict(list)                # 'GCA_123.1' -> 123: other versions of one assembly
    for acc in tax:
        by_number[acc[4:].split(".")[0]].append(acc)
    census = {}
    with open(a.census) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["novel_rep"] in census:
                raise SystemExit(f"{r['novel_rep']} twice in {a.census}")
            if float(r["best_ani"]) < 95:
                raise SystemExit(f"{r['novel_rep']}: census ANI {r['best_ani']} < 95")
            census[r["novel_rep"]] = r
    if len(census) != N_CENSUS:
        raise SystemExit(f"{a.census}: {len(census):,} novel reps, expected {N_CENSUS:,}")
    outside = sorted(set(census) - set(names))
    if outside:
        raise SystemExit(f"{len(outside)} census reps are not novel reps, e.g. {outside[:3]}")
    rows, why = [], collections.Counter()
    for g in names:
        c = census.get(g)
        row = dict(genome_id=g, r232_twin_status="beyond_r232", r232_twin_genome="", r232_twin_species="",
                   r232_twin_species_rep="", twin_ani="", census_gtdb_genome="", accession_match="",
                   unresolved_reason="", criterion=CRITERION)
        if c is not None:
            cg = c["gtdb_genome"]
            row.update(census_gtdb_genome=cg, twin_ani=c["best_ani"])
            if cg in tax:
                twin, match = cg, "exact"
            elif gca_gcf_pair(cg) in tax:
                twin, match = gca_gcf_pair(cg), "gca_gcf_pair"
            else:
                twin, match = None, None
                others = sorted(x for x in by_number.get(cg[4:].split(".")[0], ()) if x != cg)
                reason = (f"r232 holds another version: {';'.join(others)}" if others
                          else "census genome not in GTDB r232")
                row.update(r232_twin_status="unresolved", unresolved_reason=reason)
                why["another_version" if others else "not_in_r232"] += 1
            if twin:
                sp = tax[twin].split(";")[-1]
                if sp not in rep_of:
                    raise SystemExit(f"{g}: twin {twin}'s species {sp!r} has no representative")
                row.update(r232_twin_status="r232_twin", r232_twin_genome=twin, r232_twin_species=sp,
                           r232_twin_species_rep=rep_of[sp], accession_match=match)
        rows.append(row)
    counts = collections.Counter(r["r232_twin_status"] for r in rows)
    match = collections.Counter(r["accession_match"] for r in rows if r["accession_match"])
    if counts["r232_twin"] + counts["unresolved"] != N_CENSUS:
        raise SystemExit("census rows lost")
    os.makedirs(a.out, exist_ok=True)
    tsv = os.path.join(a.out, TABLE)
    tmp = tsv + f".tmp.{os.getpid()}"
    with open(tmp, "wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:   # same bytes per rows
        gz.write(("\t".join(COLUMNS) + "\n").encode())
        for r in rows:
            gz.write(("\t".join(r[k] for k in COLUMNS) + "\n").encode())
    os.replace(tmp, tsv)
    twins = [r for r in rows if r["r232_twin_status"] == "r232_twin"]
    roles = dict(census="rep_to_gtdb95.tsv: per novel rep, the best GTDB genome of the clearinghouse store at ANI >= 95 "
                        "(KBDL genome_clearhouse.skani_distances, GTDB rows vs novel_all_representatives; poplar, "
                        "2026-12-16 ~2:35 PM CST)",
                 r232_taxonomy="GTDB r232 bac120 + ar53 taxonomy (every r232 genome)",
                 gtdb_reps_taxonomy="GTDB-Tk r232 package taxonomy/gtdb_taxonomy.tsv (the 199,923 species reps)",
                 novel_names="taxfold analysis/novel_reps_sylph/novel_reps_names.txt (the 78,132 novel reps)")
    inputs = {}
    for k, w in roles.items():
        ps = getattr(a, k) if isinstance(getattr(a, k), list) else [getattr(a, k)]
        inputs[k] = [dict(file=os.path.basename(p), path=_where(p), sha256=sha256(p), size=os.path.getsize(p),
                          what=w) for p in ps]
    stamp = dict(file=TABLE, sha256=sha256(tsv), rows=len(rows), columns=list(COLUMNS), criterion=CRITERION,
                 counts=dict(counts), accession_match=dict(match), unresolved_why=dict(why),
                 census_rows=len(census), r232_genomes=len(tax), r232_species=len(rep_of),
                 twins_at_a_species_rep=sum(r["r232_twin_genome"] == r["r232_twin_species_rep"] for r in twins),
                 twin_species=len({r["r232_twin_species"] for r in twins}),
                 note="novel reps were selected outside GTDB r220 species (2026-10-04); r232_twin rows fall inside an "
                      "r232 species by this criterion. A twin tags a hit; it changes no call or share.",
                 inputs=inputs, built=time.strftime("%Y-%m-%d %I:%M %p %Z"),
                 script=os.path.relpath(os.path.abspath(__file__), PRFBA))
    with open(os.path.join(a.out, TABLE.replace(".tsv.gz", ".json")), "w") as fh:
        json.dump(stamp, fh, indent=1)
        fh.write("\n")
    return stamp


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--census", default=RAW_DEFAULTS["census"],
                    help="rep_to_gtdb95.tsv (novel_rep, best_ani, gtdb_genome); default the repo's copy in RAW")
    ap.add_argument("--r232-taxonomy", dest="r232_taxonomy", action="append", default=None,
                    help="a full GTDB r232 taxonomy table (bac120, ar53; repeat); default the repo's two in RAW")
    ap.add_argument("--gtdb-reps-taxonomy", dest="gtdb_reps_taxonomy", default=DEFAULTS["gtdb_reps_taxonomy"])
    ap.add_argument("--novel-names", dest="novel_names", default=DEFAULTS["novel_names"])
    ap.add_argument("--out", default=os.path.join(PRFBA, "reference_maps"))
    a = ap.parse_args(argv)
    if a.r232_taxonomy is None:                 # append with a list default would add to it, so the default is set here
        a.r232_taxonomy = list(RAW_DEFAULTS["r232_taxonomy"])
    stamp = build(a)
    json.dump({k: stamp[k] for k in ("file", "sha256", "rows", "counts", "accession_match", "unresolved_why",
                                     "twins_at_a_species_rep", "twin_species")}, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
