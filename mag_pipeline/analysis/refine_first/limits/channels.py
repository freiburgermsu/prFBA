"""Extra removal channels tested beside production's rule, and the variant table. Production's decide() applies every rule here (caps and guards
included); each channel only adds flags, never takes one of production's back.

Channels (all parameters start with x_; a channel is off when its parameter is absent):
  tax    GUNC contig taxonomy with other bars: x_tax_min genes, x_tax_frac (max share in the bin's clade), x_tax_alt (min share of the contig's own clade),
         x_tax_clade (the foreign clade must hold at least this many genes in the whole bin), x_tax_own (own_aln_frac below which a contig may go),
         x_tax_near (the contig must lie closer, in coverage and composition, to the bin's contigs of that foreign clade than to those of its own clade),
         x_tax_cont (also in bins that pass GUNC, when CheckM2 contamination is at least this)
  cc     composition + coverage outliers on contigs without own alignment: x_tnf and x_cov replace 3 / 3; x_prof = coverage profile alone; x_cc_min = min length
  far    contigs without own alignment far from the bin's centre in length-shrunk coverage + composition space (features()), robust z >= x_far
  idgap  contigs on the bin's own reference, but at own_identity <= median - x_idgap and a coverage outlier (|cov_z| or profile z >= x_idcov): a relative
  leaf   contigs whose single-copy markers (lim_why.py) are all duplicated elsewhere in the bin, farthest from the bin's centre first, at x_leaf or more robust z
  split  clusters of contigs, coherent in coverage profile and tetranucleotides, that are enriched in duplicated markers (split())
  x_only_failing: the extra channels act only on bins that do not pass the keep rule yet, so no passing bin is touched by them."""
import functools
import numpy as np
from scipy.cluster.hierarchy import linkage
from scipy.stats import binom
_A = None


def _audit():
    global _A
    if _A is None: from lim_common import audit; _A = audit()
    return _A


def domain_of(st, mag):
    from lim_why import kingdom
    return "Archaea" if "rchaea" in kingdom(st, mag) else "Bacteria"


def markers_of(names, ko, domain):
    """contigs (in the given order) x single-copy markers of the domain: 1 when the contig carries the marker. ko: DataFrame contig, ko."""
    from lim_why import mset
    M = sorted(mset()[domain]); j = {k: i for i, k in enumerate(M)}; ix = {c: i for i, c in enumerate(names)}; X = np.zeros((len(ix), len(M)), np.int16); k = ko[ko.ko.isin(j)]; X[[ix[c] for c in k.contig], [j[q] for q in k.ko]] = 1; return X


@functools.lru_cache(16)
def marker_matrix(st, mag):
    from sim import base
    b = base(st, mag); return markers_of(b["names"], b["o"]["ko"], domain_of(st, mag))


def features(b, ix, tnf=True, cov=True):
    """Coverage profile (log2 depth over the libraries where the bin has >= 1x) and tetranucleotide profile, centred on the bin's length-weighted
    median and shrunk by length (short contigs are noisy, so they move towards the centre). Each block has unit weighted variance."""
    L = b["L"][ix]; w = L / L.sum(); B = []; med = lambda X: np.array([_wmed(x, w) for x in X.T])
    if cov and b["D"].shape[1]:
        X = np.log2(b["D"][ix] + .1); X = np.where(np.isnan(X), np.nanmedian(X, axis=0), X); c = med(X); inf = 2 ** c >= 1
        if inf.any(): X = (X[:, inf] - c[inf]) * (L / (L + 1000))[:, None]; B.append(np.clip(X, -4, 4))
    if tnf:
        X = b["T"][ix]; X = np.where(np.isnan(X), 0, X); X = (X - med(X)) * (L / (L + 5000))[:, None]; u, s, _ = np.linalg.svd(X * np.sqrt(w)[:, None], full_matrices=False); q = min(12, len(s)); B.append(X @ _[:q].T)
    B = [x / max(1e-9, np.sqrt((w[:, None] * x ** 2).sum())) for x in B]; return np.hstack(B)


def _wmed(x, w):
    o = np.argsort(x); c = np.cumsum(w[o]); return x[o][np.searchsorted(c, .5 * c[-1])]


def split(b, ix, M, pmax, dmin, ratio, max_frac=.45, blocks=((True, True), (False, True), (True, False)), once=False):
    """Marker-guided split. Ward trees over the bin's contigs (combined, coverage only, composition only); a tree node S is a candidate when it holds
    <= max_frac of the bp, carries >= dmin markers that also occur outside S, those are >= ratio x the markers only S has, and its share of
    duplicated markers would arise in a random set with binomial p <= pmax. Best node by (duplicated - 2 x unique); repeated on the rest.
    -> list of (contig positions within ix, dup, uniq, p)"""
    out, left = [], np.arange(len(ix))
    while len(left) >= 10:
        jx = ix[left]; L = b["L"][jx]; m = M[jx]; tot = m.sum(0); D, N = int((tot > 1).sum()), int((tot > 0).sum())
        if D < dmin: break
        f0 = m[:, tot > 1].sum() / max(1, m.sum()); best = None
        for tn, cv in blocks:
            F = features(b, jx, tn, cv)
            if not F.size: continue
            Z = linkage(F * np.sqrt(L / L.mean()).clip(.3, 3)[:, None] ** 0, "ward"); n = len(jx); C = np.zeros((2 * n - 1, m.shape[1]), np.int32); C[:n] = m; W = np.zeros(2 * n - 1); W[:n] = L
            for t, (p, q, _, _) in enumerate(Z): C[n + t] = C[int(p)] + C[int(q)]; W[n + t] = W[int(p)] + W[int(q)]
            dup = ((C > 0) & (tot - C > 0)).sum(1); un = ((C > 0) & (tot - C == 0)).sum(1); ok = (W <= max_frac * L.sum()) & (dup >= dmin) & (dup >= ratio * un)
            if not ok.any(): continue
            pv = binom.sf(dup - 1, dup + un, f0); ok &= pv <= pmax; sc = np.where(ok, dup - 2.0 * un, -1e9); i = int(np.lexsort((-W, sc))[-1])
            if ok[i] and (best is None or sc[i] > best[0]): best = (sc[i], i, Z, n, int(dup[i]), int(un[i]), float(pv[i]))
        if best is None: break
        _, i, Z, n, d, u, pv = best; st, mem = [i], []
        while st:
            x = st.pop(); (mem.append(x) if x < n else st.extend((int(Z[x - n, 0]), int(Z[x - n, 1]))))
        S = np.zeros(len(left), bool); S[mem] = True; out.append((left[S], d, u, pv)); left = left[~S]
        if once: break
    return out


def extra(b, m, rs, p, sc):
    """Adds x_* fields to the evidence rows."""
    fail = not (sc or {}).get("keep", False); act = fail or not p.get("x_only_failing"); st, mag = b["o"]["set"], b["o"]["mag"]
    for r in rs: r["x_act"] = act; r["x_cont"] = (sc or {}).get("cont")
    if not act: return
    if p.get("x_tax_clade"):
        t = {}
        for r in rs:
            if r["gunc_n_genes"]: t[r["gunc_contig_clade"]] = t.get(r["gunc_contig_clade"], 0) + r["gunc_n_genes"] * r["gunc_frac_contig_clade"]
        for r in rs: r["x_clade"] = t.get(r["gunc_contig_clade"], 0)
    if p.get("x_tax_near") or p.get("x_far"):
        ix = np.array([r["i"] for r in rs]); X = features(b, ix); L = b["L"][ix]
        if p.get("x_far"): d = np.linalg.norm(X, axis=1); md = np.median(d); z = (d - md) / (np.median(np.abs(d - md)) * 1.4826 or 1e-9)
        if p.get("x_far"):
            for r, v in zip(rs, z): r["x_z"] = float(v)
        if p.get("x_tax_near"):
            g = np.array([r["gunc_n_genes"] or 0 for r in rs]); fm = np.array([r["gunc_frac_mag_clade"] if r["gunc_n_genes"] else np.nan for r in rs]); cl = np.array([r["gunc_contig_clade"] or "" for r in rs], dtype=object); main = (g >= 3) & (fm >= 2 / 3); cen = lambda k: (X[k] * L[k][:, None]).sum(0) / L[k].sum()
            if main.sum() >= 3:
                dm = np.linalg.norm(X - cen(main), axis=1)
                for q in set(cl[(g >= 2) & (fm <= 1 / 3)]):
                    k = (cl == q) & (g >= 2) & (fm <= 1 / 3)
                    if k.sum() < 3: continue
                    near = np.linalg.norm(X - cen(k), axis=1) < dm
                    for i in np.flatnonzero((cl == q) & near): rs[i]["x_near"] = 1
    if (sc or {}).get("cont", 0) < p.get("x_mk_cont", 0): return
    if p.get("x_split_p") or p.get("x_leaf") is not None:
        ix = np.array([r["i"] for r in rs]); M = b["M"] if "M" in b else marker_matrix(st, mag); gone = np.zeros(len(ix), bool)
        if p.get("x_split_p"):
            for S, d, u, pv in split(b, ix, M, p["x_split_p"], p.get("x_split_min", 3), p.get("x_split_ratio", 3), p.get("x_split_max", .45)):
                for q in S: rs[q]["x_split"] = f"cluster of {len(S)} contigs, {d} markers duplicated, {u} unique, p {pv:.1g}"
                gone[S] = True
        if p.get("x_leaf") is not None:
            k = ~gone; F = features(b, ix[k]); d = np.linalg.norm(F, axis=1); from_ = np.flatnonzero(k); mad = np.median(np.abs(d - np.median(d))) * 1.4826 or 1e-9; z = (d - np.median(d)) / mad; tot = M[ix[k]].sum(0)
            for q in np.argsort(-z):
                if z[q] < p["x_leaf"]: break
                mk = M[ix[from_[q]]] > 0
                if mk.any() and (tot[mk] > 1).all(): rs[from_[q]]["x_leaf"] = f"{int(mk.sum())} markers, all duplicated, distance z {z[q]:.1f}"; tot = tot - mk


def _x(r, p, ctx):
    A = _audit(); d, why = A._decide_combined(r, p, ctx)
    t = r.get("x_tabu")
    if t is not None and d.startswith("REMOVE"): d, why = "KEEP_AMBIGUOUS", "in a proposal the gate rejected: " + why
    if d.startswith("REMOVE") or d == "KEEP_SHORT" or not r.get("x_act"): return d, why
    if t is not None and t >= 1: p = {k: v for k, v in p.items() if k in p.get("x_new", ())}; r = {**r, "x_split": None, "x_leaf": None}      # rejected at stage 1: only the channels stage 2 adds
    own, oid, L = r.get("own_aln_frac") or 0.0, r.get("own_identity") or 0.0, r["length"]; med = ctx.get("median_own_identity"); strong = own >= .5 and med is not None and oid >= med - .01
    if r.get("x_split") and (p.get("x_split_own", 1) or not strong): return "REMOVE_COMP_COV", r["x_split"]
    if r.get("x_leaf") and (p.get("x_leaf_own", 0) or not strong): return "REMOVE_COMP_COV", r["x_leaf"]
    if p.get("x_tax_min") and own < p.get("x_tax_own", .10) and r["gunc_n_genes"] and (r["gunc_mag_pass"] is False or (p.get("x_tax_cont") is not None and (r.get("x_cont") or 0) >= p["x_tax_cont"])):
        if r["gunc_n_genes"] >= p["x_tax_min"] and r["gunc_frac_mag_clade"] <= p.get("x_tax_frac", 1 / 3) and r["gunc_frac_contig_clade"] >= p.get("x_tax_alt", .5) and r["gunc_contig_clade"] != r["gunc_mag_clade"] and r.get("x_clade", 1e9) >= p.get("x_tax_clade", 0) and (not p.get("x_tax_near") or r.get("x_near")): return "REMOVE_TAXONOMY", f"GUNC {r['gunc_contig_clade']}"
    tz, cz, pz = r["tnf_z"], r["cov_z"], r["cov_profile_z"]
    if own < .10 and p.get("x_far") and r.get("x_z") is not None and r["x_z"] >= p["x_far"]: return "REMOVE_COMP_COV", f"distance z {r['x_z']:.1f}"
    if own < .10:
        if p.get("x_tnf") and L >= 2500 and tz is not None and tz >= p["x_tnf"] and ((cz is not None and abs(cz) >= p["x_cov"]) or (pz is not None and pz >= p["x_cov"])): return "REMOVE_COMP_COV", "outlier"
        if p.get("x_prof") and pz is not None and pz >= p["x_prof"] and L >= p.get("x_cc_min", 1000): return "REMOVE_COMP_COV", "coverage profile"
    elif p.get("x_idgap") and med is not None and oid <= med - p["x_idgap"] and ((cz is not None and abs(cz) >= p["x_idcov"]) or (pz is not None and pz >= p["x_idcov"])): return "REMOVE_COMP_COV", "own identity gap"
    return d, why


RULES_X = {"x": _x}
F = {"x_only_failing": 1}
SP = {"x_split_p": 1e-3, "x_split_min": 3, "x_split_ratio": 3}
def V(gate=None, minority=False, staged=False, **p): return dict(rule="x", extra=True, p={**F, **p}, gate=gate, minority_as_none=minority, staged=staged)
T1N = {"x_tax_min": 1, "x_tax_clade": 10, "x_tax_near": 1}
def S2(*st): return dict(rule="x", extra=True, stages=[{**F, **s} for s in st], gate="keep", minority_as_none=True, staged=True)
T1, SL, P3 = {"x_tax_min": 1, "x_tax_clade": 10}, {"x_split_p": 1e-2, "x_split_min": 2, "x_split_ratio": 2}, {"x_prof": 3.0}
VARIANTS = {
    "prod": {},                                                                   # combined_031 as it runs today
    "gate": dict(gate="keep"),                                                    # the QC gate also accepts a proposal that makes a failing bin pass
    "minority": dict(minority_as_none=True),                                      # guarded bins are audited as bins without a reference
    "tax2": V(x_tax_min=2), "tax1": V(x_tax_min=1, x_tax_clade=10), "taxcont": V(x_tax_min=3, x_tax_cont=10), "taxown": V(x_tax_min=3, x_tax_own=.5),
    "cc25": V(x_tnf=2.5, x_cov=2.5), "cc20": V(x_tnf=2.0, x_cov=2.0), "cc15": V(x_tnf=1.5, x_cov=1.5), "prof3": V(x_prof=3.0),
    "idgap": V(x_idgap=.03, x_idcov=2.0), "leaf0": V(x_leaf=0.0), "leaf2": V(x_leaf=2.0), "split": V(**SP), "split_noown": V(**SP, x_split_own=0), "split_strict": V(x_split_p=1e-4, x_split_min=5, x_split_ratio=5),
    "split_loose": V(x_split_p=1e-2, x_split_min=2, x_split_ratio=2),
    "tax1c5": V(x_tax_min=1, x_tax_clade=5), "tax1c20": V(x_tax_min=1, x_tax_clade=20), "prof4": V(x_prof=4.0), "prof3m": V(x_prof=3.0, x_mk_cont=0), "split_mid": V(x_split_p=1e-3, x_split_min=2, x_split_ratio=3),
    # combinations; s_ = staged (production's rule first), g = gate that accepts a proposal turning a failing bin into a passing one, m = guarded bins audited without reference
    "ts": V(**T1, **SP), "ts_g": V(gate="keep", **T1, **SP), "ts_gm": V(gate="keep", minority=True, **T1, **SP), "tsp_gm": V(gate="keep", minority=True, **T1, **SP, **P3), "tsl_gm": V(gate="keep", minority=True, **T1, **SL), "tslp_gm": V(gate="keep", minority=True, **T1, **SL, **P3),
    "s_ts": V(staged=True, **T1, **SP), "s_ts_gm": V(gate="keep", minority=True, staged=True, **T1, **SP), "s_tsp_gm": V(gate="keep", minority=True, staged=True, **T1, **SP, **P3), "s_tsl_gm": V(gate="keep", minority=True, staged=True, **T1, **SL), "s_tslp_gm": V(gate="keep", minority=True, staged=True, **T1, **SL, **P3),
    # two extra stages: the more specific channels first, the broader ones only for bins that still fail
    "s2_p": S2({**T1, **SP}, {**T1, **SP, **P3, "x_new": ("x_prof",)}), "s2_p4": S2({**T1, **SP}, {**T1, **SP, "x_prof": 4.0, "x_new": ("x_prof",)}), "s2_pl": S2({**T1, **SP}, {**T1, **SL, **P3, "x_new": ("x_prof",)}), "s2_pleaf": S2({**T1, **SP}, {**T1, **SP, **P3, "x_leaf": 0.0, "x_new": ("x_prof",)}),
    "abs85": V(abstained_comp_id=.85, abstained_comp_frac=.3), "abs80": V(abstained_comp_id=.80, abstained_comp_frac=.3),
    "taxn": V(**T1, x_tax_near=1), "far3": V(x_far=3.0), "far4": V(x_far=4.0), "far6": V(x_far=6.0), "prof5": V(x_prof=5.0), "prof3L": V(x_prof=3.0, x_cc_min=2500),
    # T1N: single-gene taxonomy with the nearest-clade condition
    "s1n": S2({**T1N, **SP}), "s2n_p": S2({**T1N, **SP}, {**T1N, **SP, **P3, "x_new": ("x_prof",)}), "s2n_f": S2({**T1N, **SP}, {**T1N, **SP, "x_far": 3.0, "x_new": ("x_far",)}), "s2n_f4": S2({**T1N, **SP}, {**T1N, **SP, "x_far": 4.0, "x_new": ("x_far",)}),
    "s1n_ng": dict(S2({**T1N, **SP}), gate=None), "s1n_nm": dict(S2({**T1N, **SP}), minority_as_none=False),
    # one-audit forms of s1n (stage 1) and s2n_p (stage 2) for the planted benchmark
    "stage1": V(**T1N, **SP), "stage2": V(**T1N, **SP, **P3),
}
