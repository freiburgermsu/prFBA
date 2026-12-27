"""Distinct function strings of N fv1 genomes: multi-function share, by separator, template-role hits whole vs split, and gene-backed
template reactions reached, per split rule. Reaction rule = MSBuilder's (a reaction is in if any triggering role of any complex is matched
by normalize_role equality; incomplete complexes allowed). CPU, set arithmetic."""
import gzip, json, os, random, sys, statistics as st, multiprocessing as mp
from collections import Counter, defaultdict
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import common as C
TP = C.DOCS + "/ModelSEEDTemplates-c12run/templates/v7.0/"; TN = {"gramneg": "GramNegModelTemplateV7.json", "grampos": "GramPosModelTemplateV7.json", "archaea": "ArchaeaTemplateV6.json"}


def role_map(k):
    t = json.load(open(TP + TN[k])); nm = {r["id"]: C.norm(r["name"]) for r in t["roles"]}; cx = {c["id"]: [nm[x["templaterole_ref"].rsplit("/", 1)[-1]] for x in c["complexroles"] if x.get("triggering", 1)] for c in t["complexes"]}
    m = defaultdict(set)
    for r in t["reactions"]:
        for c in r.get("templatecomplex_refs") or []:
            for n in cx[c.rsplit("/", 1)[-1]]: m[n].add(r["id"])
    return dict(m)


def rx(terms, M): o = set(); [o.update(M[n]) for n in {C.norm(t) for t in terms} if n in M]; return o


def one(g):
    M = MAP; fn = json.load(gzip.open(f"{C.FV}/{g}.json.gz"))["fn"]; F = set(fn); r = dict(g=g, n=len(F)); mu = [f for f in F if C.seps(f) and len(C.parts(f)) > 1]; r["multi"] = len(mu)
    cl = Counter(C.seps(f) for f in mu); r["cls"] = dict(cl); r["ngenes_multi"] = sum(fn[f]["n"] for f in mu); r["ngenes"] = sum(v["n"] for v in fn.values()); r["comment"] = sum("#" in f for f in F)
    r["whole_hit"] = sum(C.norm(f) in M for f in mu); r["split_hit"] = sum(any(C.norm(p) in M for p in C.parts(f)) for f in mu)
    r["hit_by_cls"] = {c: sum(any(C.norm(p) in M for p in C.parts(f)) for f in mu if C.seps(f) == c) for c in cl}
    S = {v: rx(C.variant(F, v), M) for v in ("whole", "split", "both", "sa", "slash")}; r["rx"] = {k: len(v) for k, v in S.items()}; r["lost_by_split"] = len(S["whole"] - S["split"])
    r["gain"] = len(S["split"] - S["whole"]); one_ = {c: rx({p for f in F for p in C.parts(f, q)}, M) - S["whole"] for c, q in (("/", C.R_SL), ("@", C.R_AT), (";", C.R_SC))}; r["gain_alone"] = {c: len(v) for c, v in one_.items()}
    # each separator's own contribution: gained reactions whose roles come only from strings of that class
    src = defaultdict(set)
    for f in mu:
        for p in C.parts(f):
            for x in M.get(C.norm(p), ()): src[x].add("mixed" if len(C.seps(f)) > 1 else C.seps(f))
    gain = S["split"] - S["whole"]; r["gain_src"] = dict(Counter("+".join(sorted(src[x])) for x in gain)); r["semi_only"] = len(S["split"] - S["sa"])
    r["strings"] = mu; return r


def init(k): globals()["MAP"] = role_map(k)


if __name__ == "__main__":
    n = int(sys.argv[1]); L = sorted(x[:-8] for x in os.listdir(C.FV) if x.endswith(".json.gz")); random.Random(1729).shuffle(L); L = L[:n]
    # control: this map against MSBuilder's own drafts (models.jsonl)
    D = json.load(open(os.path.expanduser("~/prfba_funcvote/borrow/out/sets.json"))); eq = [0, 0]
    maps = {k: role_map(k) for k in TN}
    for l in open(C.O + "/out/models.jsonl"):
        x = json.loads(l)
        if x["status"] != "ok": continue
        a = {q[:-1] if q.endswith("_c0") or q[-1] == "0" else q for q in x["draft"]["gene_rxns"]}; b = {q for q in rx(C.variant(D[x["target"]]["own_fn"], x["variant"]), maps[x["template"]]) if q.startswith("rxn")}; eq[1] += 1; eq[0] += a == b
        if a != b and eq[1] - eq[0] < 3: print("differs", x["target"], x["variant"], len(a), len(b), sorted(a ^ b)[:6])
    print("control: map equals MSBuilder draft in", eq)
    with mp.get_context("fork").Pool(12, init, ("gramneg",)) as P: R = P.map(one, L, chunksize=20)
    cnt = Counter(s for r in R for s in r["strings"]); [r.pop("strings") for r in R]; med = lambda f: st.median(f(r) for r in R); q = lambda f: [round(x, 4) for x in st.quantiles([f(r) for r in R], n=4)]
    tot = lambda f: sum(f(r) for r in R); cl = Counter(); hc = Counter(); gs = Counter(); [cl.update(r["cls"]) or hc.update(r["hit_by_cls"]) or gs.update(r["gain_src"]) for r in R]
    out = dict(n_genomes=len(R), control=eq, distinct_strings_median=med(lambda r: r["n"]), multi_median=med(lambda r: r["multi"]), multi_share_strings=tot(lambda r: r["multi"]) / tot(lambda r: r["n"]), multi_share_genes=tot(lambda r: r["ngenes_multi"]) / tot(lambda r: r["ngenes"]),
               comment_strings_total=tot(lambda r: r["comment"]), whole_hit_share=tot(lambda r: r["whole_hit"]) / tot(lambda r: r["multi"]), split_hit_share=tot(lambda r: r["split_hit"]) / tot(lambda r: r["multi"]),
               class_strings=dict(cl), class_hit_share={k: hc[k] / cl[k] for k in cl}, rx_median={k: med(lambda r: r["rx"][k]) for k in R[0]["rx"]}, gain_quartiles=q(lambda r: r["gain"]), lost_by_split_max=max(r["lost_by_split"] for r in R), lost_by_split_mean=tot(lambda r: r["lost_by_split"]) / len(R),
               gain_alone_median={c: med(lambda r: r["gain_alone"][c]) for c in "/@;"}, gain_src_share={k: round(v / sum(gs.values()), 4) for k, v in gs.most_common()}, semicolon_only_median=med(lambda r: r["semi_only"]), semicolon_only_quartiles=q(lambda r: r["semi_only"]))
    json.dump(dict(summary=out, genomes=R), open(C.O + "/out/census.json", "w")); json.dump(cnt.most_common(6000), open(C.O + "/out/multi_strings.json", "w"), indent=0); print(json.dumps(out, indent=1))
    for c in ("/", "@", ";"): print(c, [(s[:150], k) for s, k in cnt.most_common() if C.seps(s) == c][:14])
