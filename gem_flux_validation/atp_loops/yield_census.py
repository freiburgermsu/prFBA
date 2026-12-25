#!/usr/bin/env python
"""ATP yield per mole of substrate in delivered models: ATPM maximised with 1 unit of one substrate
(+/- O2 at 1000), water and protons free, every product free to leave. Reads any model directory.
  python yield_census.py --units FILE --dir DIR --out OUT.jsonl"""
import argparse, json, os, sys, gzip
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
SUB = {"glc": "cpd00027", "pyr": "cpd00020", "ac": "cpd00029"}
W = {"cpd00001": (-1000.0, 1000.0), "cpd00067": (-1000.0, 1000.0)}


def one(job):
    uid, d = job
    import cobra, gf_core, phenotype_arm as pa  # noqa: F401
    from modelseedpy.core.msbuilder import MSBuilder
    try:
        with gzip.open(os.path.join(d, uid + ".json.gz"), "rt") as fh:
            m = cobra.io.model_from_dict(json.load(fh))
        m.solver = "gurobi"; m.solver.problem.Params.Threads = 1
        if "ATPM_c0" not in m.reactions: MSBuilder.add_atpm(m)
        pa.ensure_exchanges(m, {"cpd00007", *W, *SUB.values()})
        out = {"unit": uid, "empty": pa.sanity_gate(m)["empty_atp"]}
        m.objective = "ATPM_c0"
        for s, c in SUB.items():
            for o2 in (True, False):
                med = dict(W); med[c] = (-1.0, 1000.0)
                if o2: med["cpd00007"] = (-1000.0, 1000.0)
                pa.set_media_bounds(m, med, default_excretion=1000.0)
                v = m.slim_optimize(); out[s + ("_o2" if o2 else "")] = 0.0 if v != v else round(v, 4)
        return out
    except Exception as e:
        return {"unit": uid, "error": f"{type(e).__name__}: {e}"}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--units"); ap.add_argument("--dir"); ap.add_argument("--out"); ap.add_argument("--workers", type=int, default=8); a = ap.parse_args()
    done = {json.loads(l)["unit"] for l in open(a.out)} if os.path.exists(a.out) else set()
    us = [u for u in open(a.units).read().split() if u not in done and os.path.exists(os.path.join(a.dir, u + ".json.gz"))]
    import multiprocessing as mp
    with mp.get_context("spawn").Pool(a.workers, maxtasksperchild=50) as p, open(a.out, "a") as fh:
        for i, r in enumerate(p.imap_unordered(one, [(u, a.dir) for u in us]), 1):
            fh.write(json.dumps(r) + "\n"); fh.flush()
            if i % 200 == 0 or "error" in r: print(i, len(us), r.get("error", ""), flush=True)
