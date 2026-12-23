#!/usr/bin/env python
"""CheckM2 and GUNC scores of any contig subset of a stored bin (lim_store.py), from the stored per-gene results.

GUNC: its chim_score rewritten in numpy (the original takes ~1 s a bin) on the subset's DIAMOND rows; exact, since GUNC calls genes contig by
contig (prodigal -p meta). CheckM2: its own models and feature code on the subset's genes (cm2_from_features.py). In a
real refinement CheckM2 calls genes again on the pruned bin with a retrained prodigal, so real scores differ slightly; `rescore.py check`
measures both against the stored tables: iteration 0 in full, then every real proposal of the 39 production runs.
usage: rescore.py check [--procs 8 --threads 8]"""
import argparse, functools, pickle, shutil, subprocess, tempfile
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from lim_common import *
AAS = list("ACDEFGHIKLMNPQRSTVWY")
LEVELS = ["kingdom", "phylum", "class", "order", "family", "genus", "species"]


@functools.lru_cache(None)
def _tax():
    p = glob.glob(f"{GUNC_ENV}/lib/python3*/site-packages/gunc/data/genome2taxonomy_pg2.1ref.tsv")[0]
    return pd.read_csv(p, sep="\t", dtype=str).set_index("genome")[LEVELS]


@functools.lru_cache(None)
def _ktab(n):
    from scipy.special import gammaln
    k = np.arange(1, n); return k, gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1), k * np.log(k / n)


def _expected_entropy(p, n):
    """get_scores.expected_entropy_estimate, vectorised over taxa (p) in log space."""
    if n < 2: return 0.0
    k, lc, w = _ktab(n); q = np.log(p)[:, None] * k + np.log1p(-p)[:, None] * (n - k) + lc; return -float((np.exp(q) * w).sum()) / n


def _h(c):
    c = c[c > 0]; p = c / c.sum(); return float(-(p * np.log(p)).sum())


def gunc_prep(g):
    """Integer codes of one bin's GUNC rows: contig codes and clade codes per level (-1: genome not in GUNC's taxonomy)."""
    t = _tax(); k = g.genome.isin(t.index).values; cc, cn = pd.factorize(g.contig); lv = []
    for l in LEVELS:
        x = pd.Series(t[l].reindex(g.genome).values); c, n = pd.factorize(x); c[~k] = -1; lv.append((c, n))
    return dict(contig=cc, names=np.array(cn, dtype=object), ok=k, id=g.id.values.astype(float), lv=lv)


def gunc(x, keep, called):
    """GUNC 1.1.1's chim_score (get_scores.py) on a contig subset; vectorised, checked equal to GUNC's own tables by `rescore.py check`.
    x: gunc_prep; keep: set of contigs; called: genes GUNC called on them -> dict(gpass css level gcont rrs), {contig: {clade: genes}} at the maxCSS level."""
    m = np.isin(x["names"].astype(str), list(keep))[x["contig"]] if len(x["names"]) else np.zeros(0, bool); n = int(m.sum()); b = m & x["ok"]; cut = 0.02 * n; R = []
    for (c, names) in x["lv"]:
        cc, tt = x["contig"][b], c[b]; z = tt >= 0; cnt = np.bincount(tt[z], minlength=len(names)) if z.any() else np.zeros(0, int); big = cnt > cut; u = np.zeros(len(tt), bool); u[z] = big[tt[z]]
        if u.sum() < 11: R.append((np.nan, np.nan, np.nan, None)); continue
        ct, tx, ident = cc[u], tt[u], x["id"][b][u]; k = np.bincount(tx); k = k[k > 0].astype(float); N = k.sum(); port = 1 - k.max() / N; ht = _h(k); p = k / N
        sizes = np.bincount(ct); sizes = sizes[sizes > 0]; us, un = np.unique(sizes, return_counts=True); ex = 0.0 if len(k) == 1 else sum(a * w / N * (_expected_entropy(p, int(a)) if a <= 500 else ht) for a, w in zip(us, un))
        _, joint = np.unique(ct.astype(np.int64) * 100000 + tx, return_counts=True); hc = _h(joint.astype(float)) - _h(sizes.astype(float))
        css = 0.0 if port == 0 else (np.nan if ex == 0 else (1 - hc / ex if hc <= ex else 0.0)); gri = n / called * (N / n) if called else np.nan; css *= 1 if gri > 0.4 else 0
        R.append((css, port, gri * ident.mean() / 100, not css > 0.45))
    r2 = [np.nan if np.isnan(r[0]) else round(r[0], 2) for r in R]; i = 0 if np.all(np.isnan(r2)) else (0 if np.all(np.isnan(r2[:-1])) else int(np.nanargmax(r2[:-1])))
    css, port, rrs, ps = R[i]; c, names = x["lv"][i]; cl = {}; q = b & (c >= 0)
    if q.any():
        u, w = np.unique(x["contig"][q].astype(np.int64) * 100000 + c[q], return_counts=True)
        for a, k in zip(u, w): cl.setdefault(x["names"][a // 100000], {})[names[a % 100000]] = int(k)
    return dict(gpass=ps, css=r2[i], level=LEVELS[i], gcont=round(port, 2), rrs=round(rrs, 2)), cl


@functools.lru_cache(64)
def load(st, mag):
    if st.startswith("planted"):
        from planted import chimera
        return chimera(st, mag)
    return pickle.load(open(f"{OUT}/store/{st}/{mag}.pkl", "rb"))


@functools.lru_cache(64)
def prep(st, mag):
    return gunc_prep(load(st, mag)["gunc"])


def cm2(jobs, threads=8, chunk=4000):
    """jobs: [(name, contigs DataFrame of the subset, ko DataFrame of the subset)] -> DataFrame index name: comp_g comp_s cont model."""
    os.makedirs(f"{OUT}/tmp", exist_ok=True); jobs = list({j[0]: j for j in jobs}.values()); L = []; db = glob.glob(f"{HOME}/Documents/salterns_rollout_local/refdata/checkm2/**/*.dmnd", recursive=True)[0]
    for a in range(0, len(jobs), chunk):
        d = tempfile.mkdtemp(prefix="cm2_", dir=f"{OUT}/tmp"); os.makedirs(f"{d}/out/diamond_output"); os.makedirs(f"{d}/out/protein_files"); J = jobs[a:a + chunk]
        m = pd.DataFrame([[n, int(c.cds.sum()), int(c.aalen.sum()), *c[AAS].sum().astype(int)] for n, c, _ in J], columns=["Name", "CDS", "AALength", *AAS]); m.to_csv(f"{d}/meta.tsv", sep="\t", index=False)
        with open(f"{d}/out/diamond_output/DIAMOND_RESULTS.tsv", "w") as fh:
            for n, _, k in J: fh.writelines(f"{n}Ω{g}\tx~{o}\n" for g, o in zip(k.gene, k.ko))
        env = dict(os.environ, PATH=f"{CM2_ENV}/bin:{os.environ['PATH']}", CUDA_VISIBLE_DEVICES="-1", OMP_NUM_THREADS=str(threads), PYTHONDONTWRITEBYTECODE="1", TF_CPP_MIN_LOG_LEVEL="3", TF_NUM_INTRAOP_THREADS=str(threads), TF_NUM_INTEROP_THREADS="1")
        r = subprocess.run([f"{CM2_ENV}/bin/python", "-I", os.path.join(os.path.dirname(os.path.abspath(__file__)), "cm2_from_features.py"), d, str(threads), db], env=env, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        if r.returncode: raise RuntimeError(r.stderr.decode()[-3000:])
        q = pd.read_csv(f"{d}/out/quality_report.tsv", sep="\t", dtype={"Name": str}); q["model"] = np.where(q.Completeness_Model_Used.str.contains("Specific"), "specific", "general"); L.append(q.rename(columns={"Completeness_General": "comp_g", "Completeness_Specific": "comp_s", "Contamination": "cont"})[["Name", "comp_g", "comp_s", "cont", "model"]]); shutil.rmtree(d)
    return pd.concat(L).set_index("Name")


def subset(o, keep):
    """The three score inputs of a contig subset."""
    c = o["contigs"]; c = c[c.index.isin(keep)]; return c, o["ko"][o["ko"].contig.isin(keep)], o["gunc"][o["gunc"].contig.isin(keep)]


def _check_one(a):
    st, s, run = a; out = []
    for k in iters(run):
        q = qc(run, k)
        if q is None: continue
        for m in q.index:
            o = load(st, m); x = prep(st, m); p = next(x for x in (f"{run}/iter{k}/rejected/bins/{m}.fa", f"{run}/iter{k}/bins/{m}.fa") if os.path.exists(x)); keep = {l[1:].split()[0].split("|", 1)[-1] for l in open(p) if l[0] == ">"}
            c, ko, g = subset(o, keep); r, _ = gunc(x, keep, int(c.gcalled.sum())); z = q.loc[m]
            out.append(dict(set=st, mag=m, k=k, comp_g_t=z.checkm2_general_completeness, comp_s_t=z.checkm2_specific_completeness, cont_t=z.checkm2_contamination, model_t=z.checkm2_model, gpass_t=z.gunc_pass, css_t=z.gunc_css, level_t=z.gunc_level, **r, _c=c[["cds", "aalen", *AAS]], _k=ko[["gene", "ko"]]))
    return out


def check(a):
    with ProcessPoolExecutor(a.procs) as ex: R = [r for x in ex.map(_check_one, [r for r in run_dirs() if r[0] == "prod"]) for r in x]
    print("scored by GUNC", len(R), flush=True); q = cm2([(f"{r['mag']}@{r['k']}", r.pop("_c"), r.pop("_k")) for r in R], a.threads); d = pd.DataFrame(R); d.index = d.mag + "@" + d.k.astype(str); d = d.join(q); d.to_csv(f"{OUT}/rescore_check.tsv", sep="\t", index=False)
    for nm, x in (("iteration 0", d[d.k == 0]), ("later proposals", d[d.k > 0])):
        ok = lambda b, t: float((x[b] - x[t].astype(float)).abs().max()); e = (x.cont - x.cont_t).abs(); f = (x.comp_g - x.comp_g_t).abs()
        print(nm, len(x), "| max abs diff: comp_g", ok("comp_g", "comp_g_t"), "comp_s", ok("comp_s", "comp_s_t"), "cont", ok("cont", "cont_t"), "css", ok("css", "css_t"), "| model equal", (x.model == x.model_t).mean(), "| cont within 0.5:", (e <= .5).mean().round(3), "comp_g within 1:", (f <= 1).mean().round(3), "| GUNC pass equal", ((x.gpass == True) == (x.gpass_t.astype(float) == 1)).mean(), "level equal", (x.level == x.level_t).mean(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("what", choices=["check"]); p.add_argument("--procs", type=int, default=8); p.add_argument("--threads", type=int, default=8); a = p.parse_args(); os.makedirs(f"{OUT}/tmp", exist_ok=True); check(a)
