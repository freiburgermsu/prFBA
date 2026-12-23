"""Draw of five fresh salterns samples for the refine-first pilot (seed 20261222), one per group: R1_, R2_ (not
R2_restored), R2A_, R2_restored, SF2_. Excludes the five samples that analysis/rebin_multi already binned and any
sample without the inputs prep_fresh.py needs: assembly, per-library >= 1 kb depth, final membership, and the binner
tables plus DAS Tool protein/SCG calls, on FM (rollout/) or, for the samples binned on poplar, there (POPLAR_OK: a
read-only listing over the ControlMaster, one "sample dir" line per sample that has all eight files).
One random.Random(20261222) stream; groups in the order above; choice() from the sorted eligible names.
usage: fresh_draw.py POPLAR_OK OUT_JSON
"""
import glob, json, os, random, sys

SEED = 20261222
DOCS = os.path.expanduser("~/Documents")
RUNS = f"{DOCS}/prFBA/mag_pipeline/runs/salterns_all"
FM = f"{DOCS}/salterns_rollout_local/rollout"
FP = f"{DOCS}/salterns_rollout_local/rollout_poplar"
DONE = {"R2_C_D2", "R2A_B_H2O", "R2_restored_H2O", "R1_A_D1", "SF2_A_H2O"}
poplar = dict(l.split() for l in open(sys.argv[1]) if l.strip())


def group(s):
    for g in ("R2_restored", "R2A_", "R1_", "R2_", "SF2_"):
        if s.startswith(g):
            return g


def ok(p):
    return os.path.exists(p) and os.path.getsize(p) > 0


def eligible(s):
    run = f"{RUNS}/{s}.combined_031/final"
    if not (ok(f"{run}/membership.tsv") and ok(f"{run}/refine_summary.tsv")):
        return False, "no final membership"
    if os.path.isdir(f"{FM}/{s}/concoct"):
        r = f"{FM}/{s}"
        need = [f"{r}/concoct/contigs2bin.tsv", f"{r}/concoct/coverage_table.tsv", f"{r}/concoct/split_contigs.fa",
                f"{r}/maxbin2/contigs2bin.tsv", f"{r}/metabat2/contigs2bin.tsv"] + \
               [f"{r}/dastool/out/{s}_proteins.faa{e}" for e in ("", ".archaea.scg", ".bacteria.scg")]
        src = "FM"
    else:
        r = f"{FP}/{s}"
        if s not in poplar:
            return False, "binner tables not on FM or poplar"
        need, src = [], f"poplar:{poplar[s]}"
    need += [f"{r}/asm/contigs.fa", f"{r}/depth/abund_list.txt", f"{r}/depth/metabat_depth.txt",
             f"{r}/dastool/out/{s}_DASTool_contig2bin.tsv"]
    miss = [os.path.relpath(p, r) for p in need if not ok(p)]
    if not glob.glob(f"{r}/depth/*.d1000.txt"):
        miss.append("depth/*.d1000.txt")
    return (not miss), (src if not miss else "missing " + ",".join(miss))


samples = sorted(os.path.basename(d)[:-len(".combined_031")] for d in glob.glob(f"{RUNS}/*.combined_031")
                 if os.path.isdir(d))
rng = random.Random(SEED)
out = {"seed": SEED, "n_samples": len(samples), "excluded_already_binned": sorted(DONE), "groups": {}, "draw": {}}
for g in ("R1_", "R2_", "R2A_", "R2_restored", "SF2_"):
    cand, drop = {}, {}
    for s in samples:
        if group(s) == g and s not in DONE:
            y, why = eligible(s)
            (cand if y else drop)[s] = why
    pick = rng.choice(sorted(cand))
    out["groups"][g] = {"eligible": cand, "lacking_inputs": drop}
    out["draw"][g] = {"sample": pick, "source": cand[pick]}
    print(g, "->", pick, f"({cand[pick]}; {len(cand)} eligible, {len(drop)} lacking inputs)")
json.dump(out, open(sys.argv[2], "w"), indent=1)
