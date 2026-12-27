"""Negative test of the 'without' injection: doctor reps_before of 3 unchanged answered queries (swap in another
query's reps) and add one md5 to nb_before_differs_from_fvbench_unchanged (another query's nb_after list)."""
import sys
sys.dont_write_bytecode = True
import gzip, json, orjson  # noqa: E401,E402
B = "/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/smoke/v2"
z = orjson.loads(gzip.open(f"{B}/targeted/sel/d100/f4.json.gz").read())
Q = z["queries"]
plain = sorted(m for m, q in Q.items() if not q["abst_before"] and not q["nb_changed"] and not q["reps_changed"])
donors = sorted(m for m, q in Q.items() if q["nb_changed"] and not q["abst_before"] and q["reps_before"])
print(len(plain), "plain answered queries,", len(donors), "donors")
doc = {"reps_before": {}, "nbdiff": None}
for m, d in zip(plain[:3], donors[:3]):
    doc["reps_before"][m] = {"was": Q[m]["reps_before"], "now": Q[d]["reps_before"]}
    Q[m]["reps_before"] = list(Q[d]["reps_before"])
m4 = plain[3]
z["meta"]["nb_before_differs_from_fvbench_unchanged"] = {m4: Q[donors[3]]["nb_after"]}
doc["nbdiff"] = {"md5": m4, "n": len(Q[donors[3]]["nb_after"]), "from": donors[3]}
with gzip.open(f"{B}/doctor2/sel/d100/f4.json.gz", "wb") as fh:
    fh.write(orjson.dumps(z))
json.dump(doc, open(f"{B}/doctor2/doctored.json", "w"), indent=1)
print(json.dumps(doc)[:600])
