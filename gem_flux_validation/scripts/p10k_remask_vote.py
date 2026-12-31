#!/usr/bin/env python
"""The function-string vote on the neighbour lists with repaired genus and family masks (p10k_remask.sh), by
p10k_vote_strings.py unchanged, into data/panel10k_fix/vote_strings_mm; then the checks:
  every unmasked arm (source kept, source removed, MAG) has the selection, neighbours and voted set of the first vote, except
  the source-removed arm of a record that a repaired mask emptied: by the design's rule (p10k_deep.py) such a record is
  searched deeper for all three regimes, so that the masks stay nested in the exclusion;
  no neighbor of a masked arm belongs to the masked genus or family, merged ids resolved, by NCBI's name nor, with P10K_GTDB, by
  GTDB's.
  python p10k_remask_vote.py [NEW OLD NEW_VOTES OLD_VOTES]     folders in data/; default panel10k_mm panel10k vote_strings_mm vote_strings"""
import collections
import json
import os
import pickle
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p10k_vote_strings as VS  # noqa: E402

DATA = os.path.join(os.path.dirname(HERE), "data")
ARGS = sys.argv[1:] or ["panel10k_mm", "panel10k", "vote_strings_mm", "vote_strings"]
MM, OLD = (os.path.join(DATA, d) for d in ARGS[:2])
NEW_VOTES, OLD_VOTES = (os.path.join(DATA, "panel10k_fix", d) for d in ARGS[2:])


def main():
    P, Q = (json.load(open(os.path.join(d, "plan.json")))["organisms"] for d in (MM, OLD))
    H, K = (pickle.load(open(os.path.join(d, "vote", "hoods.pkl"), "rb")) for d in (MM, OLD))
    if not os.path.exists(os.path.join(NEW_VOTES, "arms.json")):
        with open(os.path.join(MM, "vote", "arms.json"), "w") as fh:      # p10k_vote_strings reads the unions' digests here
            json.dump({"organisms": {g: {a: {"union_digest": x["fn_digest"]} for a, x in o["arms"].items() if x.get("fn_digest")}
                                     for g, o in P.items()}}, fh)
        VS.VD, VS.OUT = os.path.join(MM, "vote"), NEW_VOTES
        # genomes that only the repaired masks bring in: their records are fetched here, and indexed in a copy of the index
        import shutil
        new, idx, make = os.path.join(MM, "function_records"), os.path.join(MM, "fv_index.sqlite"), VS.F.FunctionStore
        if not os.path.exists(idx):
            shutil.copy(VS.F.DEFAULT_INDEX, idx)
        gids = sorted({str(x) for v in H.values() for h in v.values() for x in [*h["reps"], *(g for g, _ in h["nb"])]})
        dirs = (*VS.F.DEFAULT_DIRS, *(d for d in (os.path.join(DATA, "panel10k_mm", "function_records"),) if d != new and os.path.isdir(d)))
        make(dirs=dirs, index=idx, fetch_dir=new).ensure(gids, fetch=True, workers=2, parse_workers=8, strict=True, snapshot=time.strftime("%F"))
        VS.F.FunctionStore = lambda **k: make(dirs=dirs, index=idx, fetch_dir=new, **k)

        class A:
            limit, workers = None, int(os.environ.get("P10K_WORKERS") or 24)
        VS.cmd_vote(A)
    N, V = (json.load(open(os.path.join(d, "arms.json")))["organisms"] for d in (NEW_VOTES, OLD_VOTES))
    c, bad = collections.Counter(), []
    for g in Q:
        for a in Q[g]["arms"]:
            if a == "truth":
                continue
            masked = a.endswith("mask")
            same = {"plan": P[g]["arms"][a] == Q[g]["arms"][a], "hood": (H.get(g) or {}).get(a) == (K.get(g) or {}).get(a),
                    "vote": ((N.get(g) or {}).get(a) or {}).get("digest") == ((V.get(g) or {}).get(a) or {}).get("digest")}
            for k, v in same.items():
                c[a if masked else "unmasked", k, "same" if v else "changed"] += 1
            deeper = a.endswith("_excl") and P[g]["arms"][a].get("depth") != Q[g]["arms"][a].get("depth")
            c["source removed, searched deeper now", "arms", ""] += deeper
            if not masked and not deeper and not all(same.values()):
                bad.append((g, a, same))
    import p10k_select as PS
    import plan as PL  # noqa: F401
    from _common import _norm, lineage_for
    leak = collections.Counter()
    for g, arms in H.items():
        for a, h in arms.items():
            if a.endswith("mask"):
                rk = "Genus" if a.endswith("gmask") else "Family"
                mine = _norm(P[g]["lineage"][rk.lower()])
                leak[a, "arms"] += 1
                leak[a, "leaking"] += any(_norm(lineage_for(int(x.split(".")[0])).get(rk) or PS.rank_name({"genome_id": x}, rk)) == mine
                                          or PS.same_gtdb_taxon(x, g, rk) for x, _ in h["nb"])
    for k, v in sorted(c.items()):
        print(*k, v)
    print("leaks:", dict(leak))
    print("unmasked arms that changed:", len(bad), bad[:3])
    st = collections.Counter((a, x["status"]) for o in P.values() for a, x in o["arms"].items() if a.endswith("mask"))
    so = collections.Counter((a, x["status"]) for o in Q.values() for a, x in o["arms"].items() if a.endswith("mask"))
    for k in sorted(set(st) | set(so), key=str):
        print("status", *k, so[k], "->", st[k])
    assert not bad and not any(v for (a, k), v in leak.items() if k == "leaking")


if __name__ == "__main__":
    main()
