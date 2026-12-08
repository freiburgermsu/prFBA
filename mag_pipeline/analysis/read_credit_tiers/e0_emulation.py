"""E0 of analysis/read_credit_tiers/README.md: can the P tier be computed from the stored GPU calls?

For each salterns combined_031 run, emulate the species-leaf credit at t = 0.995 from reads_all.reads.tsv.gz alone
(best_identity >= t; best_genome and every tied genome on one leaf; that leaf a target MAG's leaf, i.e. the MAG's own
contigs or its grouped reference) and compare it pair for pair with recruit/read_assignments.parquet's RECRUITED rows
(mag included). Read-only. Usage: e0_emulation.py [SAMPLE ...] (default: every run with read assignments).
Output: one TSV line per run on stdout (agree, emulated-only, recruited-only, mag mismatches, and the reasons).
"""
import collections, concurrent.futures as cf, csv, glob, gzip, json, os, sys
import pyarrow.compute as pc, pyarrow.parquet as pq

ROOT = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all"
T = 0.995


def raw_path(s):
    for p in (f"/mnt/hot/magp_reads_gpu_fm/work/{s}/out/reads_all.reads.tsv.gz",
              f"/mnt/hot/magp_reads_gpu_poplar/work/{s}/reads_all.reads.tsv.gz"):
        if os.path.exists(p):
            return p


def one(s):
    run = f"{ROOT}/{s}.combined_031/recruit"
    g = list(csv.DictReader(open(f"{run}/db/genomes.tsv"), delimiter="\t"))
    leaf = {r["genome"]: r["leaf_taxid"] for r in g}
    # a target MAG leaf: the leaf of a target MAG (plan.json targets; IDENTITY_CONFLICT MAGs are decoys);
    # its grouped references share the leaf
    targets = set(json.load(open(f"{run}/plan.json"))["targets"])
    mag_of_leaf = {r["leaf_taxid"]: r["genome"] for r in g if r["kind"] == "mag" and r["genome"] in targets}
    t = pq.read_table(f"{run}/read_assignments.parquet", columns=["read_ordinal", "mag", "status"])
    rec = t.filter(pc.equal(t["status"], "RECRUITED"))
    recd = dict(zip(rec["read_ordinal"].to_pylist(), rec["mag"].to_pylist()))
    em, why = {}, collections.Counter()
    if raw_path(s) is None:
        return dict(sample=s, recruited=len(recd), emulated="no raw calls on FM")
    with gzip.open(raw_path(s), "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] != "C" or not f[4] or float(f[4]) < T:
                continue
            tied = [x for x in f[10].split(",") if x and x != "..."]
            if f[10].endswith(",..."):
                why["tied_truncated"] += 1
                continue
            leaves = {leaf.get(x) for x in tied + [f[14]]}
            if len(leaves) != 1:
                why["multi_leaf"] += 1
                continue
            lf = leaves.pop()
            if lf in mag_of_leaf:
                em[int(f[1])] = mag_of_leaf[lf]
    both = em.keys() & recd.keys()
    mism = sum(em[k] != recd[k] for k in both)
    # the stored mag name may carry a sample prefix; compare on the bare MAG id when names differ only by prefix
    return dict(sample=s, recruited=len(recd), emulated=len(em), agree=len(both) - mism, mag_mismatch=mism,
                emulated_only=len(em.keys() - recd.keys()), recruited_only=len(recd.keys() - em.keys()),
                **{f"skip_{k}": v for k, v in why.items()})


if __name__ == "__main__":
    ss = sys.argv[1:] or sorted(os.path.basename(p).split(".")[0] for p in glob.glob(f"{ROOT}/*.combined_031")
                                if os.path.exists(f"{p}/recruit/read_assignments.parquet"))
    hdr = None
    with cf.ProcessPoolExecutor(4) as ex:
      for r in ex.map(one, ss):
        if hdr is None:
            hdr = ["sample", "recruited", "emulated", "agree", "mag_mismatch", "emulated_only", "recruited_only",
                   "skip_multi_leaf", "skip_tied_truncated"]
            print("\t".join(hdr))
        print("\t".join(str(r.get(k, 0)) for k in hdr), flush=True)
