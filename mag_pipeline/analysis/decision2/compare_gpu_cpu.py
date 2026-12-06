"""Decision 2 gate: do mag_read_lca's GPU backend (gpusw.seedmap, poplar H100) and its CPU backend (minimap2, the
backend every step-6 read run so far used) give the pilot's unbinned read pairs the same step-6 status?

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/decision2/compare_gpu_cpu.py \
      --run mag_pipeline/runs/R2A_B_H2O.v2 --gpu <gpu reads_all.reads.tsv.gz> [--out decision2_gate.json]

Both call tables are turned into step-6 statuses by recruit.read_status with the run's own leaves
(recruit.load_leaves on recruit/plan.json and recruit/db; read-only). The CPU side is recomputed from
recruit/reads/reads_all.reads.tsv.gz and must reproduce recruit/summary.json's counts exactly.

Reported: the status confusion matrix, agreement on RECRUITED (same MAG), per-MAG credited pairs under each
backend, and the identity of the read sets (same ordinals).
"""
import argparse
import collections
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
from mag_pipeline import common as C  # noqa: E402
from mag_pipeline import recruit as R  # noqa: E402


def statuses(reads_tsv, genome_leaf, leaves):
    out = {}
    for call in R.iter_calls(reads_tsv):
        out[int(call["id"])] = R.read_status(call, genome_leaf, leaves)
    return out


def compare(cpu, gpu):
    common = cpu.keys() & gpu.keys()
    conf = collections.Counter((cpu[o][1], gpu[o][1]) for o in common)
    rec_c = {o for o in common if cpu[o][1] == "RECRUITED"}
    rec_g = {o for o in common if gpu[o][1] == "RECRUITED"}
    same_mag = sum(1 for o in rec_c & rec_g if cpu[o][0] == gpu[o][0])
    by_mag = collections.defaultdict(lambda: [0, 0])
    for o in rec_c:
        by_mag[cpu[o][0]][0] += 1
    for o in rec_g:
        by_mag[gpu[o][0]][1] += 1
    n = len(common)
    agree = sum(v for (a, b), v in conf.items() if a == b)
    return dict(
        pairs_cpu=len(cpu), pairs_gpu=len(gpu), pairs_common=n,
        only_cpu=len(cpu.keys() - gpu.keys()), only_gpu=len(gpu.keys() - cpu.keys()),
        status_agreement=agree / n if n else None,
        by_status_cpu=dict(collections.Counter(cpu[o][1] for o in common)),
        by_status_gpu=dict(collections.Counter(gpu[o][1] for o in common)),
        confusion={f"{a} -> {b}": v for (a, b), v in sorted(conf.items(), key=lambda kv: -kv[1])},
        recruited=dict(cpu=len(rec_c), gpu=len(rec_g), both=len(rec_c & rec_g), both_same_mag=same_mag,
                       only_cpu=len(rec_c - rec_g), only_gpu=len(rec_g - rec_c),
                       jaccard=len(rec_c & rec_g) / len(rec_c | rec_g) if rec_c | rec_g else None),
        recruited_by_mag={m: dict(cpu=v[0], gpu=v[1]) for m, v in sorted(by_mag.items(), key=lambda kv: -kv[1][0])})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True)
    ap.add_argument("--gpu", required=True, help="the GPU backend's reads_all.reads.tsv.gz")
    ap.add_argument("--gpu-summary", help="its reads_all.summary.json (recorded beside the result)")
    ap.add_argument("--out", default=os.path.join(HERE, "decision2_gate.json"))
    a = ap.parse_args(argv)
    run = os.path.abspath(a.run)
    rec = os.path.join(run, "recruit")
    plan = C.read_json(os.path.join(rec, "plan.json"))
    genome_leaf, leaves = R.load_leaves(os.path.join(rec, "db"), plan, set(plan["targets"]))
    cpu_tsv = os.path.join(rec, "reads", "reads_all.reads.tsv.gz")
    cpu = statuses(cpu_tsv, genome_leaf, leaves)
    want = C.read_json(os.path.join(rec, "summary.json"))["reads"]["by_status"]
    got = dict(collections.Counter(s for _, s in cpu.values()))
    assert got == want, ("CPU statuses do not reproduce recruit/summary.json", got, want)
    gpu = statuses(a.gpu, genome_leaf, leaves)
    res = compare(cpu, gpu)
    res.update(_meta=dict(created=C.now_ct(), run=run, cpu=C.file_stamp(cpu_tsv), gpu=C.file_stamp(a.gpu),
                          gpu_summary=(C.read_json(a.gpu_summary) if a.gpu_summary else None),
                          cpu_classify=C.read_json(os.path.join(rec, "reads", "reads_all.summary.json"))
                          if os.path.exists(os.path.join(rec, "reads", "reads_all.summary.json")) else None))
    C.write_json(a.out, res)
    r = res["recruited"]
    print(f"pairs {res['pairs_common']:,} common (cpu {res['pairs_cpu']:,}, gpu {res['pairs_gpu']:,}); status agreement "
          f"{res['status_agreement']:.4f}; RECRUITED cpu {r['cpu']:,} gpu {r['gpu']:,} both {r['both']:,} "
          f"(same MAG {r['both_same_mag']:,}), Jaccard {r['jaccard']:.4f}")
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
