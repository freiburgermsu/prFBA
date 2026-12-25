#!/usr/bin/env python
"""Lower/upper bounds of the BiGG counterparts of the nine follow-up reactions in every BiGG model that has them. -> data/bigg_bounds_nine.json"""
import json, time, urllib.request, collections
from concurrent.futures import ThreadPoolExecutor
API = "https://bigg.ucsd.edu/api/v2/"
RX = {"rxn05554": ["F6Pt6_2", "F6Pt6_2pp", "F6Pt6_i2"], "rxn05562": ["G1Pt6_2", "G1Pt6_2pp"], "rxn08879": ["MAN6Pt6_2", "MAN6Pt6_2pp"], "rxn08167": ["ASPO4", "ASPO4_1"], "rxn13760": ["ASPO7", "ASPO8"],
      "rxn13761": ["ASPO9"], "rxn08168": ["ASPO5", "ASPO5_1"], "rxn05227": ["ASPOcm", "ASPOcm_1", "ASPO1", "ASPO2", "ASPOX", "ASPO6"], "rxn00146": ["D_LACDm", "D_LACDcm", "D_LACDHm", "HMR_3859", "D__LACDm", "DLACDm", "LDHDm", "DLACDcm", "r0205"]}
def get(p):
    for k in range(4):
        try:
            return json.load(urllib.request.urlopen(urllib.request.Request(API + p, headers={"User-Agent": "python-urllib"}), timeout=60))
        except Exception as e:
            err = str(e); time.sleep(2 * (k + 1))
    return {"error": err}
out = {}
for r, ids in RX.items():
    for b in ids:
        u = get(f"universal/reactions/{b}")
        if "error" in u: out[b] = u; print(r, b, u); continue
        ms = [m["bigg_id"] for m in u["models_containing_reaction"]]
        with ThreadPoolExecutor(4) as ex: rs = list(ex.map(lambda m: get(f"models/{m}/reactions/{b}"), ms))
        bd = {m: [(x["lower_bound"], x["upper_bound"]) for x in q.get("results", [])] or q.get("error") for m, q in zip(ms, rs)}
        c = collections.Counter("error" if isinstance(v, str) or v is None else ("forward" if all(l >= 0 for l, _ in v) else "reversible") for v in bd.values())
        out[b] = {"rxn": r, "string": u.get("reaction_string"), "bounds": bd}
        print(r, b, dict(c), [m for m, v in bd.items() if isinstance(v, list) and any(l < 0 for l, _ in v)], u.get("reaction_string"), flush=True)
json.dump(out, open("data/bigg_bounds_nine.json", "w"), indent=1)
