"""What do '; ' strings add? Per string: reactions from its parts that the genome has from no other string (2,000 census genomes)."""
import json, sys, os, gzip, multiprocessing as mp; from collections import Counter, defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import common as C, census
M = census.role_map("gramneg"); gs = [r["g"] for r in json.load(open(C.O + "/out/census.json"))["genomes"]]
def one(g):
    F = set(json.load(gzip.open(f"{C.FV}/{g}.json.gz"))["fn"]); semi = [f for f in F if C.R_SC.search(f)]; base = census.rx(C.variant(F, "sa"), M); c = Counter(); alt = [0, 0, 0, 0]
    for f in semi:
        p = [census.rx(C.parts(x, C.R_SA), M) for x in C.parts(f, C.R_SC)]; new = set().union(*p) - base
        if new: c[f] = len(new)
        hit = [q for q in p if q]
        if len(hit) == 0: alt[0] += 1
        elif len(hit) == 1: alt[1] += 1                      # only one alternative is a model role
        elif all(q == hit[0] for q in hit): alt[2] += 1      # alternatives give the same reactions
        else: alt[3] += 1                                    # alternatives give different reactions: a real either/or
    return c, Counter(c.keys()), alt
if __name__ == "__main__":
    with mp.get_context("fork").Pool(8) as P: R = P.map(one, gs, chunksize=20)
    s, n = Counter(), Counter(); [s.update(a) or n.update(b) for a, b, _ in R]; alt = [sum(r[2][i] for r in R) for i in range(4)]; t = sum(s.values()); out = dict(total_rxn_added=t, alternatives=dict(zip(("no part is a model role", "one part is", "parts give same reactions", "parts give different reactions"), alt)), top=[dict(string=k, genomes=n[k], rxn_per_genome=round(v / n[k], 1), share=round(v / t, 3)) for k, v in s.most_common(25)])
    json.dump(out, open(C.O + "/out/semicolon.json", "w"), indent=1); print(json.dumps(out["alternatives"]), t); [print(x["share"], x["genomes"], x["rxn_per_genome"], x["string"][:170]) for x in out["top"]]
