"""Acceptance checks of the full clearinghouse search (RULE.md amendment 2, item 4), declared before the
results: 1 every archive done (or listed with its error); 2 genome totals by source (about 5.7 M);
3 every qualifying forward gtdb_r232 hit of the abstained iteration-0 MAGs reappears among the full-search
rows of the same accession (ANI within 0.5 points, MAG aligned fraction within 2); 4 the kbasemag.Salterns
archives give hits. Usage: full_checks.py <full_out copy> [archives.tsv]. Writes
runs/novel_mag_db/evidence/full_checks/{checks.json,gtdb_misses.tsv,genomes_by_source.tsv}."""
import collections, glob, json, os, re, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", ".."))
from mag_pipeline import novel_db as N, common as C  # noqa: E402

full = sys.argv[1]
arch_tsv = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(full.rstrip("/")), "archives.tsv")
OUT = os.path.join(N.OUT, "evidence", "full_checks")
os.makedirs(OUT, exist_ok=True)
names = {r["object_id"]: r["name"] for r in C.read_tsv(arch_tsv)}
done = {}
for f in glob.glob(os.path.join(full, "done", "*.json")):
    d = json.load(open(f)); done[d["object_id"]] = d
failed = sorted(os.path.basename(f) for f in glob.glob(os.path.join(full, "failed", "*")))
missing = sorted(set(names) - set(done))
refused = [(d["name"], d["refused"]) for d in done.values() if d.get("refused")]
c1 = dict(archives=len(names), done=len(done), failed=failed, not_done=[names[o] for o in missing][:50],
          n_not_done=len(missing), archives_with_refused_files=len(refused), refused_examples=refused[:10],
          passed=not missing and not failed)

FAM = [("atb", r"^atb\."), ("gtdb", r"^gtdb\."), ("spire_novel", r"^spire_novel"), ("spire", r"^spire_"),
       ("mgnify_novel", r"^mgnify_novel"), ("mgnify", r"^mgnify_"), ("bvbrc", r"^bvbrc_"),
       ("novel_all_atbbvbrc", r"^novel_all_atbbvbrc"), ("kbasemag", r"^kbasemag\."), ("bare_fasta", r"^Ga\d+_contigs"),
       ("wetland", r"^wetland"), ("growmag", r"^growmag"), ("muccmag", r"^muccmag"), ("arch", r"^arch_")]
fam = lambda n: next((k for k, p in FAM if re.match(p, n)), "other:" + re.split(r"[._]\d", n)[0])
by = collections.defaultdict(lambda: [0, 0, 0])
for d in done.values():
    b = by[fam(d["name"])]; b[0] += 1; b[1] += d["genomes"]; b[2] += d["hit_rows"]
rows = [dict(source=k, archives=v[0], genomes=v[1], hit_rows=v[2]) for k, v in sorted(by.items(), key=lambda x: -x[1][1])]
C.write_tsv(os.path.join(OUT, "genomes_by_source.tsv"), rows, ("source", "archives", "genomes", "hit_rows"))
tot = sum(r["genomes"] for r in rows)
c2 = dict(total_genomes=tot, by_source={r["source"]: r["genomes"] for r in rows}, passed=4.5e6 <= tot <= 7e6)

miss, n = [], 0
for q in C.read_tsv(N._p(N.OUT, "iter0", "queries.tsv")):
    fwd = [h for h in N.qualifying(N._hits(N.OUT, q["sha256"], ("gtdb_r232",)))]
    full_rows = {h[1]: h for h in N._hits(N.OUT, q["sha256"], ("clearinghouse_all",))}
    for h in fwd:
        n += 1
        g = full_rows.get(h[1])
        why = ("no full-search row for this accession" if g is None else
               "" if abs(g[2] - h[2]) <= 0.5 and abs(g[3] - h[3]) <= 2 else
               f"ANI {g[2]:.2f} vs {h[2]:.2f}, MAG AF {g[3]:.2f} vs {h[3]:.2f}")
        if why:
            miss.append(dict(sample=q["sample"], mag=q["mag"], ref=h[1], ani=h[2], af_mag=h[3], why=why))
C.write_tsv(os.path.join(OUT, "gtdb_misses.tsv"), miss, ("sample", "mag", "ref", "ani", "af_mag", "why"))
c3 = dict(forward_qualifying_hits=n, misses=len(miss),
          miss_reasons=dict(collections.Counter("no row" if m["why"].startswith("no") else "differs" for m in miss)),
          passed=not miss)

ks = [d for d in done.values() if d["name"].startswith("kbasemag.Salterns")]
c4 = dict(archives=len(ks), with_hits=sum(1 for d in ks if d["hit_rows"] > 0),
          hit_rows={d["name"]: d["hit_rows"] for d in ks}, passed=bool(ks) and all(d["hit_rows"] > 0 for d in ks))
res = dict(check1_all_done=c1, check2_genomes_by_source=c2, check3_gtdb_reappear=c3, check4_positive_control=c4,
           created=C.now_ct())
C.write_json(os.path.join(OUT, "checks.json"), res)
print(json.dumps({k: (v if not isinstance(v, dict) else {a: b for a, b in v.items()
                                                          if a not in ("by_source", "hit_rows", "refused_examples")})
                  for k, v in res.items()}, indent=1))
