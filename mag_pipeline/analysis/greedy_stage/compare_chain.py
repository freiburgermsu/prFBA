"""Port parity of the greedy stage with taxfold's chain on one run (PLAN.md "Switch-over B", step 2). Read-only.
  compare_chain.py <sample> <out.json>   (stage: <run>/greedy; chain: _cpg_prod/<S> and _cpg_pool/<S>/shadow/clusters)
Must be run before the stage rebuilds the run under amendment 11 (a rebuild replaces greedy/build).
The chain is build version 1 (stop_tol None) and format version 1 (no no-hit rules): a run whose greedy/build/build.json
or greedy/summary.json is at another version (amendment 11's build 2, landing 2's format 2) is refused as not
comparable (exit 3, nothing written). MAGP_COMPARE_RUNS / MAGP_COMPARE_CHAIN move the run and chain roots (tests)."""
import gzip, hashlib, json, os, sys
import numpy as np
import pyarrow.parquet as pq
S, OUT = sys.argv[1], sys.argv[2]
RUNS = os.environ.get("MAGP_COMPARE_RUNS", "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all")
CHAIN = os.environ.get("MAGP_COMPARE_CHAIN", "/mnt/hot/prfba_taxfold_runs")
R = f"{RUNS}/{S}.combined_031"
G = os.path.realpath(f"{R}/greedy")
PROD = f"{CHAIN}/_cpg_prod/{S}"
SH = f"{CHAIN}/_cpg_pool/{S}/shadow/clusters"
B = f"{PROD}/build/amend1_G1m_all"
CHAIN_VERSIONS = {"build/build.json": 1, "summary.json": 1}      # the chain's: build tol None, format version 1


def version(rel):
    try:
        return json.load(open(f"{G}/{rel}")).get("version")
    except (OSError, ValueError, AttributeError):
        return None


got = {rel: version(rel) for rel in CHAIN_VERSIONS}
if got != CHAIN_VERSIONS:
    print(f"{S}: not comparable: the stage's greedy/ is at {got}, the chain at {CHAIN_VERSIONS} (a rebuild under "
          f"amendment 11 or a landing-2 format replaced it); nothing written to {OUT}", file=sys.stderr)
    sys.exit(3)


def sha(path, gz=False):
    h = hashlib.sha256()
    with (gzip.open(path) if gz else open(path, "rb")) as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest()


res = {}


def same(label, a, b, gz=False):
    res[label] = "identical" if sha(a, gz) == sha(b, gz) else "DIFFERS"


for n in ("mag_targets.fa", "mag_targets.json"):
    same(f"stage/{n}", f"{G}/stage/{n}", f"{PROD}/{n}")
for n in ("mags_contigs.paf.gz", "mags_reads.paf.gz"):
    same(f"stage/{n} (decompressed)", f"{G}/stage/{n}", f"{PROD}/{n}", gz=True)
with np.load(f"{G}/stage/hits.npz") as a, np.load(f"{PROD}/hits.npz") as b:
    bad = [k for k in sorted(set(a.files) | set(b.files))
           if k not in a.files or k not in b.files or a[k].dtype != b[k].dtype or not np.array_equal(a[k], b[k])]
    res["stage/hits.npz (arrays)"] = "equal" if not bad else f"DIFFERS {bad}"
for n in ("genomes.tsv", "fold_genus.tsv", "fold_check.tsv", "cover.tsv", "trajectory.tsv"):
    same(f"build/{n}", f"{G}/build/{n}", f"{B}/{n}")
res["build/assignment.parquet (table)"] = ("equal" if pq.read_table(f"{G}/build/assignment.parquet").equals(
    pq.read_table(f"{B}/assignment.parquet")) else "DIFFERS")
ma, mb = (json.load(open(f"{d}/metrics.json")) for d in (f"{G}/build", B))
sa, sb = ma.pop("seconds", None), mb.pop("seconds", None)
res["build/metrics.json (without seconds)"] = "equal" if ma == mb else \
    f"DIFFERS {sorted(k for k in set(ma) | set(mb) if ma.get(k) != mb.get(k))}"
res["build seconds (stage, chain)"] = [sa, sb]
for n in ("clusters.tsv", "greedy_map.tsv", "fragment_clusters.parquet"):
    same(n, f"{G}/{n}", f"{SH}/{n}")
man = json.load(open(f"{G}/synth/manifest.json"))
cal = {e.get("calibration") for e in man.values()}
res["synth/manifest.json (without calibration)"] = "equal" if {k: {f: v for f, v in e.items() if f != "calibration"}
                                                             for k, e in man.items()} == json.load(open(f"{SH}/synth/manifest.json")) else "DIFFERS"
res["manifest calibration labels"] = sorted(map(str, cal))
res["summary counts"] = "equal" if json.load(open(f"{G}/summary.json"))["counts"] == json.load(open(f"{SH}/summary.json"))["counts"] else "DIFFERS"
res["all_equal"] = all(v in ("identical", "equal") for k, v in res.items() if isinstance(v, str))
json.dump(res, open(OUT, "w"), indent=1)
print(json.dumps(res, indent=1))
