"""Trial units for the sul00002 question: 40 random truth models that carry it, and the 6 with the rxn14414/rxn00145 loop."""
import gzip, json, random
U = json.load(open("data/panel10k_fix/units_rebuild.json")); T = sorted(u for u in U if U[u]["truth_of"])
random.Random(5).shuffle(T); have = set(open("data/panel10k_fix/tpl_trial_units.txt").read().split()); out = []
for u in T:
    if u in have or u == "grampos_246030a4401ebc7f":
        continue
    if '"sul00002_c0"' in gzip.open(f"data/panel10k_fix/models_split/{u}.json.gz", "rt").read():
        out.append(u)
    if len(out) == 40:
        break
six = "grampos_dde574833b5f1fd4 grampos_1aabede293f248c4 grampos_80eaf9292ab4dd10 grampos_7bc221c9b2aa8ea7 gramneg_38dcbb445ed61213 grampos_45472ee44ed3bca6".split()
open("data/panel10k_fix/tpl_trial_units2.txt", "w").write("\n".join(out + six) + "\n"); print(len(out), len(six))
