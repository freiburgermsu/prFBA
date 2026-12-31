"""Q1 rebuild: the poplar full clearinghouse search of the 99 residual queries (PLAN.md, Search item 3) ->
the new folder. Usage: ingest_full.py <full copy dir> (holding out/{hits,done,failed,events.log},
archives.atb_last.tsv and bare_bp.tsv).

1. RULE.md amendment 2, item 4 (PLAN C6), as `analysis/novel_mags/full_checks.py` did on 12-06, for the 99:
   every archive done; genome totals by source (~5.7 M); every qualifying forward gtdb_r232 hit of the 99 reappears
   among the full-search rows of the same accession (ANI within 0.5, MAG AF within 2); the kbasemag.Salterns
   archives give hits.
2. `novel_db.ingest_full` and `novel_db.screen_bare_fasta` into a temporary folder (both overwrite their tables).
3. Merge into the new folder:
   - search_cache/clearinghouse_all/<sha>.tsv for the 99 (none of them may already have a file there: the 74 there
     are carried 12-08 files);
   - refs_archive.tsv: the 12-06 rows are kept; a new genome id is added; an id already there with another archive
     is listed, and stops the merge if either archive is a self archive (kbasemag.Salterns.);
   - refs_excluded.tsv: the 12-06 rows are kept; a new bare-FASTA genome is added; one already there must have the
     same bp and decision.
Writes runs/novel_mag_db_adopted/evidence/full_checks_q1/{checks.json,gtdb_misses.tsv,genomes_by_source.tsv}
and runs/novel_mag_db_adopted/ingest_clearinghouse_all.json."""
import collections
import glob
import hashlib
import json
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", ".."))
from mag_pipeline import common as C, novel_db as N  # noqa: E402

full_dir = os.path.abspath(sys.argv[1])
full = os.path.join(full_dir, "out")
NEW = os.path.join(os.path.dirname(N.OUT), "novel_mag_db_adopted")
FULLQ = os.path.join(NEW, "clearinghouse_full")
MANIFEST = os.path.join(FULLQ, "magdb_residual.manifest.tsv")
TMP = os.path.join(FULLQ, "ingest_tmp")
EV = os.path.join(NEW, "evidence", "full_checks_q1")
os.makedirs(EV, exist_ok=True)
man = C.read_tsv(MANIFEST)
shas = sorted({r["sha256"] for r in man})
assert len(shas) == len(man) == 99, (len(shas), len(man))

# 1. acceptance checks (item 4)
names = {r["object_id"]: r["name"] for r in C.read_tsv(os.path.join(full_dir, "archives.atb_last.tsv"))}
done = {}
for f in glob.glob(os.path.join(full, "done", "*.json")):
    d = json.load(open(f))
    done[d["object_id"]] = d
failed = sorted(os.path.basename(f) for f in glob.glob(os.path.join(full, "failed", "*")))
missing = sorted(set(names) - set(done))
extra_done = sorted(set(done) - set(names))
refused = [(d["name"], d["refused"]) for d in done.values() if d.get("refused")]
ev_log = open(os.path.join(full, "events.log")).read()
c1 = dict(archives=len(names), done=len(done), failed=failed, n_not_done=len(missing),
          not_done=[names[o] for o in missing][:50], done_not_listed=len(extra_done),
          archives_with_refused_files=len(refused), refused_examples=refused[:10],
          events_end=bool(re.search(r"\bEND\b", ev_log)),
          passed=not missing and not failed and not extra_done)

FAM = [("atb", r"^atb\."), ("gtdb", r"^gtdb\."), ("spire_novel", r"^spire_novel"), ("spire", r"^spire_"),
       ("mgnify_novel", r"^mgnify_novel"), ("mgnify", r"^mgnify_"), ("bvbrc", r"^bvbrc_"),
       ("novel_all_atbbvbrc", r"^novel_all_atbbvbrc"), ("kbasemag", r"^kbasemag\."), ("bare_fasta", r"^Ga\d+_contigs"),
       ("wetland", r"^wetland"), ("growmag", r"^growmag"), ("muccmag", r"^muccmag"), ("arch", r"^arch_")]


def fam(n):
    return next((k for k, p in FAM if re.match(p, n)), "other:" + re.split(r"[._]\d", n)[0])


by = collections.defaultdict(lambda: [0, 0, 0])
for d in done.values():
    b = by[fam(d["name"])]
    b[0] += 1
    b[1] += d["genomes"]
    b[2] += d["hit_rows"]
rows = [dict(source=k, archives=v[0], genomes=v[1], hit_rows=v[2]) for k, v in sorted(by.items(), key=lambda x: -x[1][1])]
C.write_tsv(os.path.join(EV, "genomes_by_source.tsv"), rows, ("source", "archives", "genomes", "hit_rows"))
tot = sum(r["genomes"] for r in rows)
c2 = dict(total_genomes=tot, by_source={r["source"]: r["genomes"] for r in rows}, passed=4.5e6 <= tot <= 7e6)

# 2. ingest into a temporary folder (ingest_full and screen_bare_fasta overwrite their tables)
if os.path.exists(TMP):
    shutil.rmtree(TMP)
os.makedirs(TMP)
ing = N.ingest_full(full, MANIFEST, out=TMP, name="clearinghouse_all")
bare = N.screen_bare_fasta(full, out=TMP, bp_tsv=os.path.join(full_dir, "bare_bp.tsv"))
tmp_cache = os.path.join(TMP, "search_cache", "clearinghouse_all")
assert sorted(f[:-4] for f in os.listdir(tmp_cache)) == shas

miss, n = [], 0
by_q = {r["sha256"]: r for r in man}
for s in shas:
    fwd = N.qualifying(N._hits(NEW, s, ("gtdb_r232",)))
    full_rows = {h[1]: h for h in N._hits(TMP, s, ("clearinghouse_all",))}
    for h in fwd:
        n += 1
        g = full_rows.get(h[1])
        why = ("no full-search row for this accession" if g is None else
               "" if abs(g[2] - h[2]) <= 0.5 and abs(g[3] - h[3]) <= 2 else
               f"ANI {g[2]:.2f} vs {h[2]:.2f}, MAG AF {g[3]:.2f} vs {h[3]:.2f}")
        if why:
            miss.append(dict(sample=by_q[s]["sample"], mag=by_q[s]["mag"], ref=h[1], ani=h[2], af_mag=h[3], why=why))
C.write_tsv(os.path.join(EV, "gtdb_misses.tsv"), miss, ("sample", "mag", "ref", "ani", "af_mag", "why"))
c3 = dict(queries=len(shas), forward_qualifying_hits=n, misses=len(miss),
          miss_reasons=dict(collections.Counter("no row" if m["why"].startswith("no") else "differs" for m in miss)),
          passed=not miss)

ks = [d for d in done.values() if d["name"].startswith("kbasemag.Salterns")]
c4 = dict(archives=len(ks), with_hits=sum(1 for d in ks if d["hit_rows"] > 0),
          hit_rows={d["name"]: d["hit_rows"] for d in ks}, passed=bool(ks) and all(d["hit_rows"] > 0 for d in ks))
checks = dict(check1_all_done=c1, check2_genomes_by_source=c2, check3_gtdb_reappear=c3, check4_positive_control=c4,
              created=C.now_ct())
C.write_json(os.path.join(EV, "checks.json"), checks)
if not all(c["passed"] for c in (c1, c2, c3, c4)):
    print(json.dumps(checks, indent=1, default=str)[:4000])
    sys.exit("acceptance checks failed: nothing merged (records in " + EV + ")")

# 3. merge
cache = os.path.join(NEW, "search_cache", "clearinghouse_all")
there = sorted(f[:-4] for f in os.listdir(cache) if f.endswith(".tsv"))
clash = sorted(set(there) & set(shas))
if clash:
    sys.exit(f"{len(clash)} of the 99 already have a clearinghouse_all file (e.g. {clash[:2]}): nothing merged")
old_arch = {r["ref"]: r["archive"] for r in C.read_tsv(os.path.join(NEW, "refs_archive.tsv"))}
new_arch = {r["ref"]: r["archive"] for r in C.read_tsv(os.path.join(TMP, "refs_archive.tsv"))}
conf = sorted((k, old_arch[k], v) for k, v in new_arch.items() if k in old_arch and old_arch[k] != v)
self_conf = [c for c in conf if c[1].startswith(N.SELF_ARCHIVES) or c[2].startswith(N.SELF_ARCHIVES)]
C.write_tsv(os.path.join(EV, "refs_archive_conflicts.tsv"),
            (dict(ref=k, archive_12_06=a, archive_12_31=b) for k, a, b in conf), ("ref", "archive_12_06", "archive_12_31"))
if self_conf:
    sys.exit(f"{len(self_conf)} archive conflicts involve a self archive (e.g. {self_conf[:2]}): nothing merged")
old_ex = {r["ref"]: r for r in C.read_tsv(os.path.join(NEW, "refs_excluded.tsv"))}
new_ex = {r["ref"]: r for r in C.read_tsv(os.path.join(TMP, "refs_excluded.tsv"))}
ex_bad = sorted(k for k, r in new_ex.items() if k in old_ex and (old_ex[k]["bp"], old_ex[k]["excluded"])
                != (r["bp"], r["excluded"]))
if ex_bad:
    sys.exit(f"{len(ex_bad)} bare-FASTA genomes disagree with 12-06 (e.g. {ex_bad[:2]}): nothing merged")


def sha_file(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


before = {p: sha_file(os.path.join(NEW, p)) for p in ("refs_archive.tsv", "refs_excluded.tsv")}
for s in shas:
    shutil.copy2(os.path.join(tmp_cache, f"{s}.tsv"), os.path.join(cache, f"{s}.tsv"))
arch = dict(old_arch)
added_arch = {k: v for k, v in new_arch.items() if k not in old_arch}
arch.update(added_arch)
C.write_tsv(os.path.join(NEW, "refs_archive.tsv"), ({"ref": k, "archive": v} for k, v in sorted(arch.items())),
            ("ref", "archive"))
ex_cols = ("ref", "archive", "kind", "bp", "excluded", "reason")
added_ex = [r for k, r in sorted(new_ex.items()) if k not in old_ex]
C.write_tsv(os.path.join(NEW, "refs_excluded.tsv"), list(old_ex.values()) + added_ex, ex_cols)
lst = os.path.join(FULLQ, "clearinghouse_all_queries.txt")
with C.atomic_open(lst) as fh:
    fh.write("".join(s + "\n" for s in shas))
rec = dict(full_copy=full_dir, ingest=ing, screen_bare=bare, checks=os.path.relpath(os.path.join(EV, "checks.json"), NEW),
           queries=len(shas), query_list=os.path.relpath(lst, NEW),
           carried_clearinghouse_all_files=len(there), clearinghouse_all_files_after=len(there) + len(shas),
           refs_archive=dict(rows_12_06=len(old_arch), added=len(added_arch), rows_after=len(arch),
                             conflicts_kept_12_06=len(conf), sha256_before=before["refs_archive.tsv"],
                             sha256_after=sha_file(os.path.join(NEW, "refs_archive.tsv"))),
           refs_excluded=dict(rows_12_06=len(old_ex), added=len(added_ex), rows_after=len(old_ex) + len(added_ex),
                              excluded_added=sum(r["excluded"] == "1" for r in added_ex),
                              sha256_before=before["refs_excluded.tsv"],
                              sha256_after=sha_file(os.path.join(NEW, "refs_excluded.tsv"))),
           created=C.now_ct())
C.write_json(os.path.join(NEW, "ingest_clearinghouse_all.json"), rec)
print(json.dumps(dict(checks={k: v["passed"] for k, v in checks.items() if isinstance(v, dict)},
                      c2_total=tot, c3=dict(hits=n, misses=len(miss)), c4=c4["hit_rows"], merge=rec), indent=1, default=str))
