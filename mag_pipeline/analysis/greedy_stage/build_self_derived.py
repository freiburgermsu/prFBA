"""Build reference_maps/clearinghouse_self_derived.tsv.gz (+ .json stamps): one row per genome of the clearinghouse's
two sylph databases, the GTDB r232 species representatives (199,923) and the 78,132 novel representatives, with its
source and whether it was binned from one of the 39 salterns metagenomes (`self_derived`, the hit side of novel_db's
class B-self, novel_db.py:213-223). Landing 2 (2026-12-16), from the C1 prototype p5wf/c1/bself/build_table.py.

clearinghouse.py reads it with ref_table() (one loader, joined there with the sibling clearinghouse_r232_twins.tsv.gz
that build_r232_twins.py writes) to tag each sylph profile row: db, source, self_derived; an id missing from it makes
the summary's joint block 'mismatch'.

Columns: genome_id, db (gtdb_r232 | novel_reps), source, self_derived (1 / 0 / unchecked), salterns_sample, how.
  novel_reps (taxfold's novel_reps_names.txt, the genomes of novel_reps_c200.syldb):
    SPIRE (64,161)       SPIRE v1 metadata derived_from_sample is one of the 39 salterns BioSamples -> 1, else 0
                         (novel_db's network provenance agrees on all 130 SPIRE reps it looked up: 106 x 1, 24 x 0)
    ATB (4,116)          the id is a BioSample: one of the 39 -> 1, else 0
    MGnify (9,844),      novel_db provenance.tsv where it has a 0/1 row, else 'unchecked' (an MGnify API or BioSample
    BV-BRC (11)          lookup would be needed; MGnify did bin salterns samples)
  gtdb_r232 (the r232 species representatives, gtdb_taxonomy.tsv of the GTDB-Tk r232 package, RS_/GB_ stripped):
    novel_db provenance.tsv where it has a 0/1 row for the accession (exact, or its GCA/GCF pair of the same version),
    else 'unchecked' (no local lookup: a MAG's own BioSample is not the metagenome's, so the r232 reps' ncbi_biosample
    in reference_maps/raw cannot decide it; 0 of them is one of the 39 BioSamples).
No 'excluding self-derived' share should be headlined from it: most GTDB rows are unchecked.

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/greedy_stage/build_self_derived.py [--out reference_maps]

Read only on every input; writes only --out/clearinghouse_self_derived.{tsv.gz,json}. The json stamps every input
by role (file name, sha256, size) and the novel sylph database's sidecar sha256.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PRFBA = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
DOCS = os.path.expanduser("~/Documents")
DEFAULTS = dict(
    novel_names=os.path.join(DOCS, "prFBA-taxfold/mag_pipeline/analysis/novel_reps_sylph/novel_reps_names.txt"),
    provenance=os.path.join(DOCS, "prFBA/mag_pipeline/runs/novel_mag_db/provenance.tsv"),
    manifest=os.path.join(DOCS, "salterns/reassembly_2026/manifest.tsv"),
    spire_meta=os.path.join(DOCS, "MicrobiomeNotebooks/wetland/db_membership/cache/spire_v1_genome_metadata.tsv.gz"),
    gtdb_reps_taxonomy=os.path.join(DOCS, "gtdbtk_data/release232/taxonomy/gtdb_taxonomy.tsv"),
    novel_db_sidecar="/mnt/warm/clearinghouse_db/novel_reps_sylph/novel_reps_c200.syldb.sha256")
TABLE = "clearinghouse_self_derived.tsv.gz"
COLUMNS = ("genome_id", "db", "source", "self_derived", "salterns_sample", "how")
N_NOVEL, N_GTDB, N_SAMPLES = 78132, 199923, 39


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def novel_source(g):
    """Source of a novel representative from its id (the archive families of the clearinghouse's novel reps)."""
    if g.startswith("spire_mag_"):
        return "SPIRE"
    if re.match(r"^MGYG\d+$", g):
        return "MGnify"
    if re.match(r"^SAM[NED][A-Z]?\d+$", g):
        return "ATB"
    if re.match(r"^\d+\.\d+$", g):
        return "BV-BRC"
    raise ValueError(f"novel rep id of no known source: {g!r}")


def gca_gcf_pair(acc):
    """GCA_x.v <-> GCF_x.v (the GenBank / RefSeq pair of one assembly version), or None."""
    m = re.match(r"^(GC[AF])_(\d+\.\d+)$", acc)
    return None if not m else ("GCF_" if m.group(1) == "GCA" else "GCA_") + m.group(2)


def strip_gtdb_prefix(a):
    return a[3:] if a[:3] in ("RS_", "GB_") else a


def build(a):
    names = [x.strip() for x in open(a.novel_names) if x.strip()]
    if not (len(names) == len(set(names)) == N_NOVEL):
        raise SystemExit(f"{a.novel_names}: {len(names):,} names ({len(set(names)):,} unique), expected {N_NOVEL:,}")
    ours = {r["biosample"]: r["sample"] for r in csv.DictReader(open(a.manifest), delimiter="\t")}
    if len(ours) != N_SAMPLES:
        raise SystemExit(f"{a.manifest}: {len(ours)} BioSamples, expected {N_SAMPLES}")
    prov = {r["ref"]: r for r in csv.DictReader(open(a.provenance), delimiter="\t")}
    ns = set(names)
    spire = {}
    with gzip.open(a.spire_meta, "rt") as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        gi, si = cols.index("genome_id"), cols.index("derived_from_sample")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[gi] in ns:
                spire[f[gi]] = f[si]
    rows, agree = [], collections.Counter()
    for g in sorted(names):
        s = novel_source(g)
        p = prov.get(g)
        if s == "SPIRE":
            bs = spire[g]
            v, samp = ("1", ours[bs]) if bs in ours else ("0", "")
            how = f"spire derived_from_sample {bs}"
            if p:
                agree[(v, p["self_derived"])] += 1
        elif s == "ATB":
            v, samp, how = ("1", ours[g], "ATB biosample") if g in ours else ("0", "", "ATB biosample not one of the 39")
        elif p and p["self_derived"] in ("0", "1"):
            v, samp, how = p["self_derived"], p["matched"], f"provenance.tsv: {p['how']}"
        else:
            v, samp, how = "unchecked", "", "no local record (MGnify API / BioSample lookup needed)"
        rows.append((g, "novel_reps", s, v, samp, how))
    if any(k[0] != k[1] for k in agree):
        raise SystemExit(f"SPIRE metadata and provenance.tsv disagree: {dict(agree)}")
    reps = [strip_gtdb_prefix(line.split("\t", 1)[0]) for line in open(a.gtdb_reps_taxonomy) if line.strip()]
    if not (len(reps) == len(set(reps)) == N_GTDB):
        raise SystemExit(f"{a.gtdb_reps_taxonomy}: {len(reps):,} reps ({len(set(reps)):,} unique), expected {N_GTDB:,}")
    g_prov = collections.Counter()
    for g in sorted(reps):
        p = prov.get(g)
        via = "exact"
        if p is None and gca_gcf_pair(g) in prov:
            p, via = prov[gca_gcf_pair(g)], f"GCA/GCF pair {gca_gcf_pair(g)}"
        if p and p["self_derived"] in ("0", "1"):
            v, samp, how = p["self_derived"], p["matched"], f"provenance.tsv ({via}): {p['how']}"
            g_prov[(via == "exact", v)] += 1
        else:
            v, samp, how = "unchecked", "", "no local record (BioSample lookup needed)"
        rows.append((g, "gtdb_r232", "GTDB", v, samp, how))
    rows.sort(key=lambda r: (r[1], r[0]))
    counts = collections.Counter((r[1], r[2], r[3]) for r in rows)
    os.makedirs(a.out, exist_ok=True)
    tsv = os.path.join(a.out, TABLE)
    tmp = tsv + f".tmp.{os.getpid()}"
    with open(tmp, "wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:   # same bytes per rows
        gz.write(("\t".join(COLUMNS) + "\n").encode())
        for r in rows:
            gz.write(("\t".join(r) + "\n").encode())
    os.replace(tmp, tsv)
    side = open(a.novel_db_sidecar).read().split()
    roles = dict(novel_names="taxfold analysis/novel_reps_sylph/novel_reps_names.txt (the 78,132 genomes of the "
                             "novel sylph database)",
                 provenance="novel_db provenance.tsv (runs/novel_mag_db; network-looked-up provenance of qualifying hits)",
                 manifest="salterns reassembly_2026 manifest.tsv (the 39 samples and their BioSamples)",
                 spire_meta="SPIRE v1 genome metadata (derived_from_sample)",
                 gtdb_reps_taxonomy="GTDB-Tk r232 package taxonomy/gtdb_taxonomy.tsv (the 199,923 species reps)")
    stamp = dict(file=TABLE, sha256=sha256(tsv), rows=len(rows), columns=list(COLUMNS),
                 counts={f"{k[0]}:{k[1]}:{k[2]}": n for k, n in sorted(counts.items())},
                 spire_local_vs_provenance={f"{k[0]}/{k[1]}": n for k, n in sorted(agree.items())},
                 gtdb_provenance_rows={f"{'exact' if k[0] else 'pair'}:{k[1]}": n for k, n in sorted(g_prov.items())},
                 inputs={k: dict(file=os.path.basename(getattr(a, k)), sha256=sha256(getattr(a, k)),
                                 size=os.path.getsize(getattr(a, k)), what=w) for k, w in roles.items()},
                 novel_sylph_db=dict(file=os.path.basename(a.novel_db_sidecar)[:-len(".sha256")],
                                     sha256_from_sidecar=side[0] if side else None),
                 built=time.strftime("%Y-%m-%d %I:%M %p %Z"), script=os.path.relpath(os.path.abspath(__file__), PRFBA))
    with open(os.path.join(a.out, TABLE.replace(".tsv.gz", ".json")), "w") as fh:
        json.dump(stamp, fh, indent=1)
        fh.write("\n")
    return stamp


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    for k, v in DEFAULTS.items():
        ap.add_argument("--" + k.replace("_", "-"), dest=k, default=v)
    ap.add_argument("--out", default=os.path.join(PRFBA, "reference_maps"))
    stamp = build(ap.parse_args(argv))
    json.dump({k: stamp[k] for k in ("file", "sha256", "rows", "counts", "gtdb_provenance_rows")}, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
