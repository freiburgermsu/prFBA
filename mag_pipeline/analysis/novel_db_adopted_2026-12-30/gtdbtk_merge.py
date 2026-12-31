"""Q1 rebuild, PLAN.md "Taxonomy": the new folder's gtdbtk/gtdbtk.{bac120,ar53}.summary.tsv, which `novel-db build`
reads. A query already classified on 12-08 (runs/novel_mag_db/gtdbtk, read only) keeps that row: the genome name is
genome_id(sha256), so the same FASTA has the same row. The 128 new queries take their rows from gtdbtk_new/ (GTDB-Tk
2.8.0, r232, run on FM on 2026-12-31). Only queries of the 553 are written. Every member (class C or B-self) must have
exactly one row; a query with rows in both runs, or in both domains, stops the merge.
Writes runs/novel_mag_db_adopted/gtdbtk/ and gtdbtk/merge.json."""
import collections
import hashlib
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", ".."))
from mag_pipeline import common as C, novel_db as N  # noqa: E402

NEW = os.path.join(os.path.dirname(N.OUT), "novel_mag_db_adopted")
SRC = {"12-08": os.path.join(N.OUT, "gtdbtk"), "new": os.path.join(NEW, "gtdbtk_new")}
DST = os.path.join(NEW, "gtdbtk")
queries = {N.genome_id(r["sha256"]): r for r in C.read_tsv(os.path.join(NEW, "final", "queries.tsv"))}
members = {N.genome_id(r["sha256"]) for r in C.read_tsv(os.path.join(NEW, "final", "classes.tsv"))
           if r["class"] in ("C", "B-self")}
rows, header, seen = collections.defaultdict(list), {}, collections.defaultdict(list)
for src, d in SRC.items():
    for dom in ("bac120", "ar53"):
        p = os.path.join(d, f"gtdbtk.{dom}.summary.tsv")
        with open(p) as fh:
            h = fh.readline().rstrip("\n").split("\t")
        if header.setdefault(dom, h) != h:
            sys.exit(f"{p}: header differs from the other run's")
        for r in C.read_tsv(p):
            if r["user_genome"] in queries:
                rows[dom].append(r)
                seen[r["user_genome"]].append((src, dom))
twice = {g: v for g, v in seen.items() if len(v) > 1}
if twice:
    sys.exit(f"{len(twice)} genomes have more than one row (e.g. {list(twice.items())[:2]})")
missing = sorted(members - set(seen))
if missing:
    sys.exit(f"{len(missing)} members have no GTDB-Tk row (e.g. {missing[:3]})")
os.makedirs(DST, exist_ok=True)
out = {}
for dom in ("bac120", "ar53"):
    p = os.path.join(DST, f"gtdbtk.{dom}.summary.tsv")
    C.write_tsv(p, sorted(rows[dom], key=lambda r: r["user_genome"]), header[dom])
    out[dom] = dict(rows=len(rows[dom]), sha256=hashlib.sha256(open(p, "rb").read()).hexdigest())
src_count = collections.Counter(v[0][0] for v in seen.values())
mem_src = collections.Counter(seen[g][0][0] for g in members)
rec = dict(queries=len(queries), with_row=len(seen), members=len(members), members_by_source=dict(mem_src),
           rows_by_source=dict(src_count), files=out, sources=SRC,
           versions={k: json.load(open(os.path.join(d, "gtdbtk.json"))).get("version", "") if os.path.exists(
               os.path.join(d, "gtdbtk.json")) else "" for k, d in SRC.items()},
           unclassified_members=sum(1 for g in members if seen[g] and any(
               r["user_genome"] == g and r["classification"].startswith("Unclassified") for dom in rows for r in rows[dom])),
           created=C.now_ct())
C.write_json(os.path.join(DST, "merge.json"), rec)
print(json.dumps(rec, indent=1))
