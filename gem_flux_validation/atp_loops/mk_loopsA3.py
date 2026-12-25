#!/usr/bin/env python
"""ModelSEEDTemplates-loopsA3 = loopsA0 (copy of the slideshow session's panel-all, December 23 1:22 PM CST: every open PR #9, #11-#22 + the nine) + rxn00145, rxn48583, rxn48586 forward-only."""
import json, os, re
S, D = (os.path.expanduser(f"~/Documents/ModelSEEDTemplates-{x}/templates/v7.0/") for x in ("loopsA0", "loopsA3")); IDS = ("rxn00145_c", "rxn48583_c", "rxn48586_c"); NEW = {"direction": ">", "GapfillDirection": ">", "lower_bound": 0, "maxrevflux": 0.0}
for f in ("ArchaeaTemplateV6.json", "GramNegModelTemplateV7.json", "GramPosModelTemplateV7.json"):
    s = open(S + f).read(); a = json.loads(s); z = s; dec = json.JSONDecoder()
    for ID in IDS:
        assert z.count(f'"id": "{ID}"') + z.count(f'"id":"{ID}"') == 1, (f, ID); i = z.index(f'"{ID}"'); b = z.rfind("{", 0, i)
        while True:
            try:
                o, e = dec.raw_decode(z, b)
                if o.get("id") == ID: break
            except ValueError: pass
            b = z.rfind("{", 0, b)
        t = z[b:e]
        for q, v in NEW.items(): t, n = re.subn(r'("%s":\s*)("="|-1000(?:\.0)?|1000(?:\.0)?)' % q, lambda m: m[1] + json.dumps(v), t); assert n == 1, (f, ID, q, n)
        z = z[:b] + t + z[e:]
    c = json.loads(z); d = {x["id"]: sorted(q for q in x if x[q] != y[q]) for x, y in zip(a["reactions"], c["reactions"]) if x != y}
    assert set(d) == set(IDS) and all(set(v) == set(NEW) for v in d.values()) and {q: v for q, v in a.items() if q != "reactions"} == {q: v for q, v in c.items() if q != "reactions"}; open(D + f, "w").write(z); print(f, d)
