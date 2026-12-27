import json, os, sys, statistics as st; from collections import Counter, defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import common as C
SETS = json.load(open(os.path.expanduser("~/prfba_funcvote/borrow/out/sets.json"))); M = {}; bad = []
for l in open(C.O + "/out/models.jsonl"):
    x = json.loads(l); (M.__setitem__((x["target"], x["variant"]), x) if x["status"] == "ok" else bad.append((x["target"], x["variant"], x["status"])))
T = sorted({t for t, v in M if all((t, k) in M for k in ("whole", "split", "sa"))}); rng = np.random.default_rng(1729); I = rng.integers(0, len(T), (5000, len(T)))
grow = lambda x: {f"{k}|{m}" for k, v in x["biolog"].items() for m, y in v.items() if y > 1e-5}
gr = lambda x: {q[:-1] for q in x["draft"]["gene_rxns"]}
R = []
for t in T:
    w, s, a = (M[t, k] for k in ("whole", "split", "sa")); d = dict(t=t, mag=SETS[t]["mag"], tk=w["template"])
    for k, x in (("whole", w), ("split", s), ("sa", a)):
        d.update({f"gene_{k}": len(gr(x)), f"gf_{k}": x["gapfill"]["n_new_rxn"], f"final_{k}": len(x["final"]["rxns"]), f"glc_{k}": x["growth"]["glucose"], f"bio_{k}": len(grow(x)), f"gate_{k}": x["gate"][0], f"why_{k}": x["gate"][1], f"atpfree_{k}": x["gs_atp"].get("empty", 0) > 1e-6})
    G = set(w["gapfill"]["new_rxn"]); d["gf_whole_to_gene"] = len(G & gr(s)); d["gf_whole_to_gene_sa"] = len(G & gr(a)); d["gf_whole_still_gf"] = len(G & set(s["gapfill"]["new_rxn"])); d["gf_whole_gone"] = len(G - gr(s) - set(s["gapfill"]["new_rxn"])); d["gf_new_in_split"] = len(set(s["gapfill"]["new_rxn"]) - G)
    n = sum(len(v) for v in w["biolog"].values()); bw, bs, ba = grow(w), grow(s), grow(a); d["biolog_agree"] = 1 - len(bw ^ bs) / n; d["biolog_jac"] = len(bw & bs) / max(1, len(bw | bs)); d["bio_gained"], d["bio_lost"] = len(bs - bw), len(bw - bs); d["bio_sa_vs_split"] = len(bs ^ ba); d["n_media"] = n; fw, fs = set(w["final"]["rxns"]), set(s["final"]["rxns"]); d["final_jac"] = len(fw & fs) / len(fw | fs)
    d["gene_both"], d["gene_slash"] = len(gr(M[t, "both"])), len(gr(M[t, "slash"])); d["lost"] = len(gr(w) - gr(s)); R.append(d)
print("genomes", len(T), "failed", bad)
def show(k, rows): v = [float(r[k]) for r in rows]; return f"{st.median(v):.4g} (mean {st.mean(v):.4g}, {min(v):.4g} to {max(v):.4g})"
strata = {"all": R, "isolate": [r for r in R if not r["mag"]], "metagenome": [r for r in R if r["mag"]]}; out = dict(n=len(T), failed=bad, strata={})
for n, rows in strata.items():
    print("\n==", n, len(rows)); out["strata"][n] = {}
    for k in ("gene_whole", "gene_split", "gene_sa", "gene_slash", "gene_both", "lost", "gf_whole", "gf_split", "gf_sa", "gf_whole_to_gene", "gf_whole_to_gene_sa", "gf_whole_still_gf", "gf_whole_gone", "gf_new_in_split", "final_whole", "final_split", "final_jac", "glc_whole", "glc_split", "glc_sa", "bio_whole", "bio_split", "bio_sa", "bio_gained", "bio_lost", "biolog_agree", "biolog_jac", "bio_sa_vs_split", "gate_whole", "gate_split", "gate_sa", "atpfree_whole", "atpfree_split", "atpfree_sa"):
        print(f"{k:22s}", show(k, rows)); v = [float(r[k]) for r in rows]; out["strata"][n][k] = dict(median=st.median(v), mean=st.mean(v), min=min(v), max=max(v), sum=sum(v))
for a, b in (("gene_split", "gene_whole"), ("gene_split", "gene_sa"), ("gf_split", "gf_whole"), ("gf_split", "gf_sa"), ("bio_split", "bio_whole"), ("glc_split", "glc_whole")):
    d = np.array([r[a] - r[b] for r in R], float); ci = np.percentile(d[I].mean(1), [2.5, 97.5]); print(a, "-", b, "mean", round(d.mean(), 3), "CI", ci.round(3), "median", np.median(d), "up/down/same", (d > 1e-9).sum(), (d < -1e-9).sum(), (abs(d) <= 1e-9).sum()); out[f"{a}-{b}"] = dict(mean=d.mean(), ci=ci.tolist(), median=float(np.median(d)))
print(Counter((r["gate_whole"], r["gate_split"], r["gate_sa"]) for r in R)); print([(r["t"], r["why_whole"], r["why_split"], r["why_sa"]) for r in R if not (r["gate_whole"] and r["gate_split"] and r["gate_sa"])])
tot = Counter(); [tot.update(set(M[t, "whole"]["gapfill"]["new_rxn"]) & gr(M[t, "split"])) for t in T]; print(tot.most_common(20)); out["gapfilled_to_gene_top"] = tot.most_common(30)
print(sorted(R, key=lambda r: r["biolog_agree"])[:3]); json.dump(dict(summary=out, rows=R), open(C.O + "/out/models_summary.json", "w"), indent=1)
