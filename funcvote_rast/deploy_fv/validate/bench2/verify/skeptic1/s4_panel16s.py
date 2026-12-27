"""skeptic1 step 4a: whole-panel full-length 16S (union of the 5 folds' ref_db) keyed by genome; fold query amplicons."""
import json, os, re, time, gzip
from collections import defaultdict
BD = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
S = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2/verify/skeptic1")
plan = json.load(open(os.path.join(BD, "fold_plan.json")))
g2grp = plan["genome_group"]
g2fold = {}
for fo in plan["folds"]:
    for g in fo["test_genomes"]:
        g2fold[g] = fo["fold"]
seqs = {}; gid_seqs = defaultdict(set); gname = {}
for f in range(5):
    rd = json.load(open(os.path.join(BD, "prfba", f"f{f:02d}_d100", "ref_db.json")))
    ri = json.load(open(os.path.join(BD, "prfba", f"f{f:02d}_d100", "ref_id_db.json")))
    for md5, s in rd.items():
        seqs[md5] = s
        lab = ri[md5]
        mm = re.match(r"fig\|([0-9]+\.[0-9]+)\.rna\.[0-9]+\|.*\[(.*) \| ([0-9.]+)\]\s*$", lab)
        assert mm, lab
        gid_seqs[mm.group(1)].add(md5); gname[mm.group(1)] = mm.group(2)
print("unique ref seqs", len(seqs), "genomes", len(gid_seqs), "panel genomes", len(g2grp))
multi = {g: len(v) for g, v in gid_seqs.items() if len(v) > 1}
print("genomes with >1 ref seq", len(multi))
missing = sorted(set(g2grp) - set(gid_seqs))
print("panel genomes without a ref seq", len(missing), missing[:10])
# test genomes of fold f are absent from fold f's ref_db: check
for f in range(5):
    ri = json.load(open(os.path.join(BD, "prfba", f"f{f:02d}_d100", "ref_id_db.json")))
    gs = {re.match(r"fig\|([0-9]+\.[0-9]+)\.rna", v).group(1) for v in ri.values()}
    tg = {g for g, ff in g2fold.items() if ff == f}
    print("fold", f, "refs", len(gs), "test", len(tg), "overlap", len(gs & tg), "union", len(gs | tg))
# fold query amplicons
q = {}
for f in range(5):
    p = os.path.join(BD, "prfba", f"f{f:02d}_d100", "queries.fna")
    cur = None
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            cur = line[1:].split()[0]; q[cur] = []
        elif cur:
            q[cur].append(line)
q = {k: "".join(v) for k, v in q.items()}
print("query amplicons", len(q))
json.dump({"genome_seq": {g: sorted(v)[0] for g, v in gid_seqs.items()}, "genome_nseq": {g: len(v) for g, v in gid_seqs.items()},
           "seqs": seqs, "gname": gname, "g2grp": g2grp, "g2fold": g2fold, "queries": q}, gzip.open(os.path.join(S, "panel16s.json.gz"), "wt"))
