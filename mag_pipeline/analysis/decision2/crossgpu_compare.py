"""Cross-GPU check (crossgpu_criterion.json, declared 2026-12-07 2:46 PM CST): compare the FM RTX 5070 Ti call table
with the H100's for the pilot's 19,253,881 pairs, by pair ordinal (read_id), every column.

  crossgpu_compare.py --fm <fm reads_all.reads.tsv.gz> --h100 <h100 reads_all.reads.tsv.gz> --run <pilot run> --out <json>

X1 same ordinals; X2 identical rows; X3 identical step-6 statuses (compare_gpu_cpu.statuses with the pilot's leaves).
The decision-2 gates G1-G4 of the FM output against CPU are run separately with compare_gpu_cpu.py."""
import argparse, collections, gzip, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
sys.path.insert(0, HERE)
from mag_pipeline import common as C, recruit as R  # noqa: E402
import compare_gpu_cpu as G  # noqa: E402


def rows(path):
    out = {}
    with gzip.open(path, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        i = head.index("read_id")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out[int(f[i])] = line
    return head, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fm", required=True); ap.add_argument("--h100", required=True)
    ap.add_argument("--run", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    hf, f = rows(a.fm); hh, h = rows(a.h100)
    kf, kh = set(f), set(h)
    diff = [k for k in kf & kh if f[k] != h[k]]
    cols = collections.Counter()
    for k in diff[:200000]:
        x, y = f[k].rstrip("\n").split("\t"), h[k].rstrip("\n").split("\t")
        cols.update(hh[j] for j in range(len(hh)) if j >= len(x) or x[j] != y[j])
    del f, h
    rec = os.path.join(a.run, "recruit")
    plan = json.load(open(os.path.join(rec, "plan.json")))
    genome_leaf, leaves = R.load_leaves(os.path.join(rec, "db"), plan, set(plan["targets"]))
    sf, sh = G.statuses(a.fm, genome_leaf, leaves), G.statuses(a.h100, genome_leaf, leaves)
    sd = collections.Counter((str(sh[k]), str(sf[k])) for k in set(sf) & set(sh) if sf[k] != sh[k])
    by_f = collections.Counter(str(v) for v in sf.values()); by_h = collections.Counter(str(v) for v in sh.values())
    res = dict(header_equal=hf == hh, n_fm=len(kf), n_h100=len(kh), only_fm=len(kf - kh), only_h100=len(kh - kf),
               rows_differing=len(diff), differing_columns=dict(cols.most_common()), statuses_differing=sum(sd.values()),
               status_transitions_h100_to_fm=sorted(([list(k), v] for k, v in sd.items()), key=lambda x: -x[1])[:20],
               by_status_fm=dict(by_f), by_status_h100=dict(by_h), expected_pairs=19253881)
    res["X1_same_pairs"] = res["n_fm"] == res["n_h100"] == 19253881 and not res["only_fm"] and not res["only_h100"]
    res["X2_identical_calls"] = res["header_equal"] and res["rows_differing"] == 0 and res["X1_same_pairs"]
    res["X3_statuses_identical"] = res["statuses_differing"] == 0 and res["X1_same_pairs"]
    res["created"] = C.now_ct()
    C.write_json(a.out, res)
    print(json.dumps({k: v for k, v in res.items() if k not in ("status_transitions_h100_to_fm",)}, indent=1))


if __name__ == "__main__":
    main()
