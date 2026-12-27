"""Replay of review finding 6: revert the after-fields of 20 reps_changed queries to their before-values."""
import sys
sys.dont_write_bytecode = True
import gzip, orjson  # noqa: E401,E402
B = "/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/smoke/v2"
z = orjson.loads(gzip.open(f"{B}/targeted/sel/d100/f4.json.gz").read())
Q = z["queries"]
pick = sorted(m for m, q in Q.items() if q["reps_changed"])[:20]
for m in pick:
    q = Q[m]
    q["reps_after"], q["rep_domains_after"], q["abst_after"], q["nbw_after"] = q["reps_before"], q["rep_domains_before"], q["abst_before"], q["nbw_before"]
    q["rank1_dropped"] = False
with gzip.open(f"{B}/doctor6/sel/d100/f4.json.gz", "wb") as fh:
    fh.write(orjson.dumps(z))
print(len(pick), "queries doctored")
