#!/usr/bin/env python
"""ModelSEEDTemplates-loops25 = loops24 (the 14 + the nine + rxn00145) + rxn48586 forward-only. Same four fields, text replaced in place, everything else byte-identical."""
import json, os, re
S, D = (os.path.expanduser(f"~/Documents/ModelSEEDTemplates-{x}/templates/v7.0/") for x in ("loops24", "loops25")); NEW = {"direction": ">", "GapfillDirection": ">", "lower_bound": 0, "maxrevflux": 0.0}
for f in ("ArchaeaTemplateV6.json", "GramNegModelTemplateV7.json", "GramPosModelTemplateV7.json"):
    s = open(S + f).read(); a = json.loads(s); i = s.index('"rxn48586_c"'); assert s.count('"rxn48586_c"') == 1
    k = [r["id"] for r in a["reactions"]].index("rxn48586_c"); dec = json.JSONDecoder()
    b = s.rfind("{", 0, i)
    while True:
        try:
            o, e = dec.raw_decode(s, b)
            if o.get("id") == "rxn48586_c": break
        except ValueError: pass
        b = s.rfind("{", 0, b)
    t = s[b:e]
    for q, v in NEW.items(): t, n = re.subn(r'("%s":\s*)("="|-1000(?:\.0)?|1000(?:\.0)?)' % q, lambda m: m[1] + json.dumps(v), t); assert n == 1, (f, q, n)
    z = s[:b] + t + s[e:]; open(D + f, "w").write(z); c = json.loads(z); d = [(x["id"], [q for q in x if x[q] != y[q]]) for x, y in zip(a["reactions"], c["reactions"]) if x != y]
    assert len(d) == 1 and d[0][0] == "rxn48586_c" and set(d[0][1]) == set(NEW) and {q: v for q, v in a.items() if q != "reactions"} == {q: v for q, v in c.items() if q != "reactions"}; print(f, d)
