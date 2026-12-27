#!/usr/bin/env python
"""Parts 1 and 3 of BORROW_PREDECLARE.md. Reads data/{sample.json,calls,proteins,hits}. CPU (table work only).
usage: evaluate.py calibrate | validate      validate refuses to run before out/gate.json exists."""
import gzip, json, os, re, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import match as M
B = os.path.expanduser("~/prfba_funcvote/borrow"); O = os.path.join(B, "out")
IDS = [30, 40, 50, 60, 70, 80, 90, 95, 98, 100]; COV = [50, 70, 80, 90, 95]
ARMS = {"all": ("species", "genus", "family"), "species": ("species",), "genus": ("genus",), "family": ("family",)}
SEED, BOOT = 1729, 2000
TPL = "/home/freiburger/Documents/ModelSEEDTemplates-c12run/templates/v7.0/"


def role_index():
    """normalised role -> template reactions, over the three templates (unsplit whole-string match, as MSBuilder)."""
    from modelseedpy.core.msgenome import normalize_role
    import glob
    out = {}
    for f in sorted(glob.glob(TPL + "*.json")):
        if "core" in os.path.basename(f).lower(): continue
        d = json.load(open(f))
        if not d.get("roles"): continue
        rid = {r["id"]: r["name"] for r in d["roles"]}
        cr = {c["id"]: [x["templaterole_ref"].split("/")[-1] for x in c.get("complexroles", []) if x.get("triggering", 1)] for c in d.get("complexes", [])}
        for r in d["reactions"]:
            for c in r.get("templatecomplex_refs", []):
                for ro in cr.get(c.split("/")[-1], []):
                    if ro in rid: out.setdefault(normalize_role(rid[ro]), set()).add(r["id"].rsplit("_", 1)[0])
    return out, normalize_role


def is_hypo(s): return (not s) or s.lower().endswith("hypothetical protein") or s.lower() in ("hypothetical protein",)


def load_target(r, RI, norm, cache={}):
    t = r["target"]
    rows = M.jl(os.path.join(B, "data", "proteins", f"{t}.proteins.json.gz"))["rows"]
    T = pd.DataFrame([dict(tid=x["patric_id"], contig=x["accession"], strand=x["strand"], stop=x["end"] if x["strand"] == "+" else x["start"],
                           t_pg=x.get("pgfam_id") or "", t_fn=(x.get("product") or "").strip(), t_len=x.get("aa_length") or 0, md5=x.get("aa_sequence_md5")) for x in rows])
    G = pd.DataFrame([dict(gene=g["id"], contig=g["contig"], strand=g["strand"], stop=g["end"] if g["strand"] == "+" else g["start"], partial=g["partial"], qlen=len(g["aa"]))
                      for g in M.calls(t, r["table"])["genes"]])
    J = G.merge(T.drop_duplicates(["contig", "strand", "stop"]), on=["contig", "strand", "stop"], how="left")
    J["target"] = t; T["target"] = t
    H = pd.read_parquet(os.path.join(B, "data", "hits", f"{t}.parquet")); H["target"] = t
    for D in (J, T): D["mag"], D["split"] = r["mag"], r["split"]
    def cl(f):
        if f not in cache: cache[f] = "hypothetical" if is_hypo(f) else ("metabolic" if norm(f) in RI else "other named")
        return cache[f]
    T["fclass"] = [cl(f) for f in T.t_fn]; J["fclass"] = [cl(f) if isinstance(f, str) else "" for f in J.t_fn]
    return T, J, H


def borrow(H, classes, I, C):
    h = H[H.cls.isin(classes) & H.rbh & (H.bits >= 50) & (H.ident >= I / 100 - 1e-12) & (H.cov_q >= C / 100 - 1e-12) & (H.cov_d >= C / 100 - 1e-12)]
    return h.sort_values(["ident", "score", "donor"], ascending=[False, False, True]).drop_duplicates(["target", "gene"])


def rates(X):
    """X: called genes joined to truth and to the borrowed row (b_pg NaN when nothing is borrowed)."""
    b = X[X.b_pg.notna() & X.tid.notna()]
    has = b.t_pg != ""
    return dict(n_borrowed=int(len(b)), n_den=int(has.sum()), n_same=int((has & (b.b_pg == b.t_pg)).sum()),
                n_wrong=int((has & (b.b_pg != "") & (b.b_pg != b.t_pg)).sum()), n_donor_blank=int((has & (b.b_pg == "")).sum()),
                n_extra=int((~has & (b.b_pg != "")).sum()), n_both_blank=int((~has & (b.b_pg == "")).sum()),
                n_fn_same=int((b.b_fn == b.t_fn).sum()), n_fn=int(len(b)),
                n_fn_named=int((~b.t_fn.map(is_hypo).astype(bool)).sum()), n_fn_named_same=int(((b.b_fn == b.t_fn) & ~b.t_fn.map(is_hypo).astype(bool)).sum()))


def join(J, h):
    return J.merge(h[["target", "gene", "donor", "cls", "donor_gene", "pgfam", "func", "ident", "cov_q", "cov_d", "score", "other"]]
                   .rename(columns={"pgfam": "b_pg", "func": "b_fn"}), on=["target", "gene"], how="left")


def boot(per, num, den, draws=BOOT):
    rng = np.random.default_rng(SEED); a, b = per[num].to_numpy(float), per[den].to_numpy(float)
    i = rng.integers(0, len(a), (draws, len(a))); d = b[i].sum(1); v = np.where(d > 0, a[i].sum(1) / np.maximum(d, 1), np.nan)
    lo, hi = np.nanpercentile(v, [2.5, 97.5]); return float(a.sum() / b.sum()) if b.sum() else float("nan"), float(lo), float(hi)


def summary(J, H, classes, I, C):
    X = join(J, borrow(H, classes, I, C)); per = pd.DataFrame({t: rates(g) for t, g in X.groupby("target")}).T
    e, lo, hi = boot(per, "n_same", "n_den"); per["strict_den"] = per.n_den + per.n_extra
    s = boot(per, "n_same", "strict_den"); per["cp_den"] = per.n_same + per.n_wrong; c = boot(per, "n_same", "cp_den")
    f = boot(per, "n_fn_same", "n_fn"); fn = boot(per, "n_fn_named_same", "n_fn_named"); tot = per.sum()
    return dict(I=I, C=C, borrowed=int(tot.n_borrowed), agree=e, lo=lo, hi=hi, strict=s[0], strict_lo=s[1], strict_hi=s[2], copied_only=c[0], copied_lo=c[1], copied_hi=c[2],
                wrong=int(tot.n_wrong), donor_blank=int(tot.n_donor_blank), extra=int(tot.n_extra), fn_same=f[0], fn_lo=f[1], fn_hi=f[2], fn_named_same=fn[0],
                same=int(tot.n_same), den=int(tot.n_den)), X, per


def load(split):
    RI, norm = role_index(); S = [r for r in json.load(open(os.path.join(B, "data", "sample.json"))) if r["split"] == split]
    L = [load_target(r, RI, norm) for r in S]
    return S, RI, norm, pd.concat([x[0] for x in L], ignore_index=True), pd.concat([x[1] for x in L], ignore_index=True), pd.concat([x[2] for x in L], ignore_index=True)


def main(which):
    os.makedirs(O, exist_ok=True); gp = os.path.join(O, "gate.json")
    if which == "calibrate":
        S, RI, norm, T, J, H = load("calibrate")
        rows = [dict(arm="all", **summary(J, H, ARMS["all"], I, C)[0]) for I in IDS for C in COV]
        G = pd.DataFrame(rows); G.to_csv(os.path.join(O, "grid_calibrate.tsv"), sep="\t", index=False)
        ok = G[G.lo >= 0.99]; pick = (ok.sort_values("borrowed", ascending=False) if len(ok) else G.sort_values("lo", ascending=False)).iloc[0]
        json.dump({"I": int(pick.I), "C": int(pick.C), "qualified": bool(len(ok)), "n_qualifying_gates": int(len(ok)), "row": {k: (v.item() if hasattr(v, "item") else v) for k, v in pick.items()},
                   "chosen_at": time.strftime("%F %T %Z"), "targets": [r["target"] for r in S]}, open(gp, "w"), indent=1)
        print(G[["I", "C", "borrowed", "agree", "lo", "hi", "strict", "copied_only", "fn_same", "wrong", "donor_blank", "extra"]].to_string(index=False)); print(open(gp).read()); return
    g = json.load(open(gp)); I, C = g["I"], g["C"]; S, RI, norm, T, J, H = load("validate"); res = {"gate": [I, C], "targets": len(S), "arms": {}}
    grid = pd.DataFrame([dict(arm=a, **summary(J, H, c, i, k)[0]) for a, c in ARMS.items() for i in IDS for k in COV]); grid.to_csv(os.path.join(O, "grid_validate.tsv"), sep="\t", index=False)
    allx = []
    for arm, cl in ARMS.items():
        s, X, per = summary(J, H, cl, I, C); per["agree"] = per.n_same / per.n_den; per.to_csv(os.path.join(O, f"per_target_{arm}.tsv"), sep="\t")
        s["verdict"] = "proven with margin" if s["lo"] >= .99 else "proven" if s["agree"] >= .99 else "not proven"
        s["targets_below_99"] = int((per.agree < .99).sum()); s["target_agree_median"], s["target_agree_min"] = float(per.agree.median()), float(per.agree.min())
        res["arms"][arm] = s; X["arm"] = arm; allx.append(outcomes(X, T, H[H.cls.isin(cl)], I, C, arm))
    Z = pd.concat(allx, ignore_index=True); Z.to_parquet(os.path.join(O, "outcomes.parquet"))
    x = H[(H.ident >= 1) & (H.cov_q >= 1) & (H.cov_d >= 1) & (H.bits >= 50)].merge(J[["target", "gene", "tid", "t_pg", "t_fn", "md5"]], on=["target", "gene"]); x = x[x.tid.notna()]
    b = (x.t_pg != "") & (x.pgfam != ""); any_ = (x.t_pg != "") | (x.pgfam != "")
    res["ceiling_identical_proteins"] = dict(pairs=int(len(x)), both=int(b.sum()), same=int((b & (x.t_pg == x.pgfam)).sum()), one_blank=int((any_ & ~b).sum()),
        primary=float(((x.t_pg != "") & (x.t_pg == x.pgfam)).sum() / (x.t_pg != "").sum()), strict=float(((x.t_pg != "") & (x.t_pg == x.pgfam)).sum() / any_.sum()), fn_same=float((x.t_fn == x.func).mean()))
    json.dump(res, open(os.path.join(O, "part1.json"), "w"), indent=1); print(json.dumps(res, indent=1))
    n = Z.groupby(["arm", "outcome"]).size().unstack(0); print((n / n.sum()).round(4).to_string()); print(n.to_string())


def outcomes(X, T, H, I, C, arm):
    """One outcome per BV-BRC gene of each target."""
    Y = T.merge(X[X.tid.notna()][["target", "tid", "gene", "b_pg", "b_fn", "ident", "cov_q", "cov_d", "score", "other", "donor", "cls", "partial"]], on=["target", "tid"], how="left")
    h = H.assign(ok50=H.bits >= 50); a = h[h.ok50]
    any50 = set(zip(a.target, a.gene)); r = a[a.rbh]; anyr = set(zip(r.target, r.gene)); ri = r[r.ident >= I / 100 - 1e-12]; anyi = set(zip(ri.target, ri.gene))
    def f(t, gene, bp, tp):
        if not isinstance(gene, str): return "not called"
        if isinstance(bp, str):
            if tp == "": return "extra" if bp else "right (both blank)"
            return "right" if bp == tp else ("donor blank" if bp == "" else "wrong")
        k = (t, gene)
        return "no match" if k not in any50 else "not reciprocal" if k not in anyr else "failed identity" if k not in anyi else "failed coverage"
    Y["outcome"] = [f(*v) for v in zip(Y.target, Y.gene, Y.b_pg, Y.t_pg)]; Y["arm"] = arm
    # relatedness: median identity of reciprocal best hits to the closest relative of the class
    aai = r.groupby(["target", "donor"]).ident.median().groupby("target").max(); Y["aai"] = Y.target.map(aai)
    return Y


if __name__ == "__main__": main(sys.argv[1])
