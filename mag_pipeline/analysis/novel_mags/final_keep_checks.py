"""Checks of the final-stage kept-genome search (RULE.md amendment 2, item 3), run before any final class is read
(2026-12-08). K1: every bare-FASTA id among the kept-genome hits has its refs_excluded.tsv row (so a > 15 Mbp
metagenome assembly cannot count). K2 control: for the 83 final bins byte-identical to iteration-0 bins, every
qualifying clearinghouse_all hit (ANI >= 83, AF_query >= 15) reappears in clearinghouse_keep with ANI within 0.5 and
the MAG's AF within 2. K3 positive control: kbasemag.Salterns ids appear among the kept-genome hits. Writes
runs/novel_mag_db/evidence/final_keep_checks.json."""
import csv, json, os, sys
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "runs", "novel_mag_db")
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
cache = lambda name, sha: rd(os.path.join(OUT, "search_cache", name, f"{sha}.tsv"))
fin = rd(os.path.join(OUT, "final", "queries.tsv"))
i0 = {r["sha256"] for r in rd(os.path.join(OUT, "iter0", "queries.tsv"))}
excl = {r["ref"]: r for r in rd(os.path.join(OUT, "refs_excluded.tsv"))}
arch = {r["ref"]: r["archive"] for r in rd(os.path.join(OUT, "refs_archive.tsv"))}
keep_ids = set(); n_salterns = 0
for r in fin:
    for h in cache("clearinghouse_keep", r["sha256"]):
        keep_ids.add(h["Ref_file"])
bare = sorted(i for i in keep_ids if arch.get(i, "").startswith("Ga") and arch[i].endswith("_contigs.fna.gz"))
k1_missing = [i for i in bare if i not in excl]
ctrl = [r["sha256"] for r in fin if r["sha256"] in i0]
miss, bad = [], []
for s in ctrl:
    kp = {h["Ref_file"]: h for h in cache("clearinghouse_keep", s)}
    for h in cache("clearinghouse_all", s):
        if float(h["ANI"]) >= 83 and float(h["Align_fraction_query"]) >= 15:
            k = kp.get(h["Ref_file"])
            if k is None:
                miss.append((s[:12], h["Ref_file"]))
            elif abs(float(k["ANI"]) - float(h["ANI"])) > 0.5 or abs(float(k["Align_fraction_query"]) - float(h["Align_fraction_query"])) > 2:
                bad.append((s[:12], h["Ref_file"], h["ANI"], k["ANI"], h["Align_fraction_query"], k["Align_fraction_query"]))
n_q = sum(1 for s in ctrl for h in cache("clearinghouse_all", s) if float(h["ANI"]) >= 83 and float(h["Align_fraction_query"]) >= 15)
salt = sorted(i for i in keep_ids if arch.get(i, "").startswith("kbasemag.Salterns."))
res = dict(created_note="run before any final class was read",
           K1=dict(bare_fasta_ids_hit=len(bare), without_refs_excluded_row=k1_missing, ok=not k1_missing),
           K2=dict(control_bins=len(ctrl), qualifying_hits=n_q, missing=len(miss), outside_tolerance=len(bad),
                   examples_missing=miss[:10], examples_bad=bad[:10], ok=not miss and not bad),
           K3=dict(kbasemag_salterns_ids_hit=len(salt), ok=len(salt) > 0))
os.makedirs(os.path.join(OUT, "evidence"), exist_ok=True)
json.dump(res, open(os.path.join(OUT, "evidence", "final_keep_checks.json"), "w"), indent=1)
print(json.dumps(res, indent=1))
sys.exit(0 if all(res[k]["ok"] for k in ("K1", "K2", "K3")) else 1)
