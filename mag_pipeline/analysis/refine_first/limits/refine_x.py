#!/usr/bin/env python
"""Real refinement runs of failing bins with a variant of channels.py: production's own loop from the pinned snapshot (step 1 with skani, CheckM2, GUNC, gate,
audit, pruning), started from production's stored iteration 0, with only contig_audit.decide and the gate wrapped in this process. No production file changes.
usage: refine_x.py run --variant V --samples S,S,... [--threads 8] [--bins all|FILE] [--set prod]   -> <OUT>/real/<V>/<S>/ and <OUT>/real/<V>/<S>.tsv
Each run dir holds a copy of the sample's iteration 0 (bins, selection, hits, QC tables); the sample's other MAGs stay in it unaudited, so the competitor panel is
production's. CheckM2 and GUNC run from shadow environments whose DIAMOND answers from a sequence cache primed with production's iteration-0 rows
(run prime_cache.py first). After the run the recorded build_synthetic_genomes.py and pfunc_estimator.py are asserted to be production's (4324ff411d20, 87d9bcdc56f3)."""
import argparse, copy, shutil
from sim import *
import channels
PIN = {"build_synthetic_genomes.py": "4324ff411d20", "pfunc_estimator.py": "87d9bcdc56f3"}


def cache():
    """Overlay of the shared reference caches: links to what exists, new fetches stay here."""
    C = f"{OUT}/cache"
    for k in ("genomes", "ref_contigs"):
        os.makedirs(f"{C}/{k}", exist_ok=True); have = set(os.listdir(f"{C}/{k}"))
        for src in (f"{HOME}/Documents/prFBA/mag_pipeline/cache/{k}", f"{PREDAS}/cache/{k}"):
            for f in os.listdir(src):
                if f not in have and os.path.exists(f"{src}/{f}"): os.symlink(os.path.realpath(f"{src}/{f}"), f"{C}/{k}/{f}"); have.add(f)
    return C


def stage(src, rd, bins):
    """Production's iteration 0, copied; the loop state starts at the audit of the chosen bins."""
    a, b = f"{src}/iter0", f"{rd}/iter0"; shutil.rmtree(rd, ignore_errors=True); os.makedirs(f"{b}/synth"); os.makedirs(f"{b}/qc/checkm2/out"); os.makedirs(f"{b}/qc/gunc")
    shutil.copy(f"{src}/run.json", rd); shutil.copytree(f"{a}/bins", f"{b}/bins")
    for f in ("selection.json", "hits_mapped.json", "membership.tsv", "step1.json", "synth/manifest.json", "qc/qc.tsv"): shutil.copy(f"{a}/{f}", f"{b}/{f}")
    shutil.copytree(f"{a}/qc/checkm2/out/diamond_output", f"{b}/qc/checkm2/out/diamond_output"); shutil.copytree(f"{a}/qc/gunc/gunc_output", f"{b}/qc/gunc/gunc_output")
    for f in glob.glob(f"{a}/qc/gunc/*maxCSS*"): shutil.copy(f, f"{b}/qc/gunc/")


class Live:
    """decide() and gate() for one run. x = {mag: {stage, tabu}}, as in sim.py."""
    def __init__(self, rd, v, st):
        from mag_pipeline import contig_audit as A, qc as Q, refine as RF, common as C
        self.v = v; self.rd, self.V, self.A, self.Q, self.RF, self.C, self.st = rd, VARIANTS[v], A, Q, RF, C, st; self.k = 0; self.x = {m: dict(stage=0 if self.V.get("staged") else 1, tabu={}) for m in st["active"]}; self.log = []
        self.o_decide, self.o_gate, self.o_pg, self.o_ai, self.o_lc, self.o_lm = A.decide, Q.gate, RF._phase_gate, A.audit_iteration, A.load_gunc_contigs, A.load_gunc_mags
        A.RULES.update(RULES_X); A.decide, Q.gate, RF._phase_gate, A.audit_iteration, A.load_gunc_contigs, A.load_gunc_mags = self.decide, self.gate, self.phase_gate, self.audit_iteration, self.gc, self.gm

    def audit_iteration(self, rd, k, **a): self.k = k; return self.o_ai(rd, k, **a)
    def sc(self, m): r = self.Q.read_qc(self.rd, self.st["accepted"][m])[m]; f = lambda q: float(r[q]); g = str(r["gunc_pass"]) in ("1", "True", "1.0"); return dict(comp=f("checkm2_completeness"), cont=f("checkm2_contamination"), gpass=g, keep=keeps(f("checkm2_completeness"), f("checkm2_contamination"), g))
    def redo(self): return [m for m, z in self.x.items() if self.k and self.st["accepted"].get(m) != self.k and m in self.st["active"]]

    def gc(self, d):
        """GUNC contig clades: for a bin whose proposal was rejected, those of its accepted version."""
        o = self.o_lc(d)
        for m in self.redo(): o.update({c: r for c, r in self.o_lc(f"{self.rd}/iter{self.st['accepted'][m]}/qc/gunc").items() if r["genome"] == m})
        return o
    def gm(self, d):
        o = self.o_lm(d)
        for m in self.redo(): o[m] = self.o_lm(f"{self.rd}/iter{self.st['accepted'][m]}/qc/gunc")[m]
        return o

    def gate(self, prev, new, gp=None):
        ok, d = self.o_gate(prev, new, gp); K = lambda r: str(r["keep"]) in ("1", "True", "1.0")
        if not ok and self.V.get("gate") == "keep" and not K(prev) and K(new): return True, dict(d, reason="now passes; " + d["reason"])
        return ok, d

    def phase_gate(self, rd, st, s, cache):
        self.o_pg(rd, st, s, cache); k = st["k"]
        if not k: return
        rm = tj(f"{rd}/iter{k - 1}/refine.json")["removed"]
        for m in [m for m in st["proposed"] if st["status"].get(m) == "FROZEN_QC" and m not in st["active"]]:
            z = self.x[m]
            if self.V.get("staged") and z["stage"] < last_stage(self.v) and not self.sc(m)["keep"]: z["tabu"].update({c: z["stage"] for c in rm[m]}); z["stage"] += 1; del st["status"][m]; st["active"] = sorted(st["active"] + [m])

    def bundle(self, m, rs):
        """The arrays channels.extra() reads, for the rows of one bin as the loop has it now."""
        from lim_store import fasta
        A = self.A; fa = dict(fasta(f"{self.rd}/iter{self.k}/bins/{m}.fa")); names = [r["contig"].split("|", 1)[1] for r in rs]; T = np.full((len(rs), 136), np.nan)
        for i, r in enumerate(rs):
            if len(fa[r["contig"]]) >= 1000: T[i] = A.tnf_clr(fa[r["contig"]])
        if not hasattr(self, "dep"): self.dep = A.load_depth(tj(f"{self.rd}/run.json")["inputs"]["depth_dir"])
        dep, libs = self.dep; D = np.array([[dep.get(c, {}).get(l, np.nan) for l in libs] for c in names]); L = np.array([float(r["length"]) for r in rs])
        ko = pd.concat([pd.read_csv(p, sep="\t", header=None, usecols=[0, 1], names=["h", "a"]) for p in glob.glob(f"{self.rd}/iter{self.st['accepted'][m]}/qc/checkm2/out/diamond_output/DIAMOND_RESULTS*")]); ko = ko[ko.h.str.startswith(m + "Ω")]
        k = pd.DataFrame(dict(contig=ko.h.str.split("Ω", n=1).str[1].str.rpartition("_")[0], ko=ko.a.str.split("~", n=1).str[1]))
        return dict(L=L, T=T, D=D, o=dict(set="live", mag=m), M=channels.markers_of(names, k, channels.domain_of("prod", m)))

    def decide(self, rows, rule="combined", par=None):
        by, S = {}, {}
        for r in rows: by.setdefault(r["mag"], []).append(r)
        for m, rs in by.items():
            z, sc, B = self.x[m], self.sc(m), None
            while True:
                c = [dict(r) for r in rs]; V, p = params(self.v, z["stage"]); rl = V.get("rule", "combined")
                if V.get("minority_as_none") and self.o_decide([dict(r) for r in rs], "combined", P031)[m]["status"] in ("MINORITY_ANCHOR", "IDENTITY_CONFLICT"):
                    for r in c: r["mag_status"] = "abstained"
                if V.get("extra"):
                    B = B or self.bundle(m, rs)
                    for i, r in enumerate(c): r["i"] = i
                    extra(B, None, c, p, sc)
                for r in c: r["x_tabu"] = z["tabu"].get(r["contig"])
                s = self.o_decide(c, rl, p)[m]; self.log.append((self.k, m, z["stage"], s["n_removed"], s["bp_removed"], s["status"]))
                if s["n_removed"] or sc["keep"] or z["stage"] >= last_stage(self.v): break
                z["stage"] += 1
            for r, q in zip(rs, c): r.update({k: q[k] for k in ("decision", "rule", "reason")})      # the frozen evidence columns stay as gathered
            S[m] = s
        return S


def run(a):
    os.environ.update(MAGP_CACHE=cache(), MAGP_CHECKM2_ENV=f"{OUT}/dmnd/checkm2/env", MAGP_GUNC_ENV=f"{OUT}/dmnd/gunc/env", MAGP_GENE_SEQS_STORE="", GIT_OPTIONAL_LOCKS="0", PYTHONDONTWRITEBYTECODE="1", MAGP_GTDB_SKANI_DB=f"{HOME}/Documents/prFBA/skani_db/skani_gtdb_r226-v0.3")
    A = audit(); from mag_pipeline import refine as RF, common as C, synth, qc as Q; orig = {(A, "decide"): A.decide, (Q, "gate"): Q.gate, (RF, "_phase_gate"): RF._phase_gate, (A, "audit_iteration"): A.audit_iteration, (A, "load_gunc_contigs"): A.load_gunc_contigs, (A, "load_gunc_mags"): A.load_gunc_mags}
    d = summary(); d = d[(d.set == a.set) & d.serious & ~d.keep_final]; pick = None if a.bins == "all" else set(open(a.bins).read().split())
    for s in a.samples.split(","):
        rd = f"{OUT}/real/{a.variant}/{s}"; f = d[d["sample"] == s]; f = f if pick is None else f[f.mag.isin(pick)]; out = f"{rd}.tsv"
        if os.path.exists(out) or not len(f): continue
        t = time.time(); stage(f.run.iloc[0], rd, list(f.mag)); mags = sorted(f.mag); os.chdir(SNAP)
        st = {"settings": RF._norm({"rule": "combined", "params": P031, "gate": {}, "max_iter": MAXIT, "gunc": True, "topk": 100, "knobs": {}}), "k": 0, "phase": "audit", "proposed": mags, "accepted": {m: 0 for m in mags}, "active": mags, "status": {}, "rounds": {m: 0 for m in mags}, "history": [], "stop_reason": None, "started": C.now_ct(), "code": C.code_provenance()}
        h = {os.path.basename(k): v["sha256"] for k, v in st["code"]["files"].items()}
        for k, x in PIN.items(): assert h[k].startswith(x), (k, h[k])
        for (m, n), fn in orig.items(): setattr(m, n, fn)
        L = Live(rd, a.variant, st); se = dict(st["settings"], threads=a.threads); ca = RF._Cache(rd)
        while st["phase"] != "done":                      # refine.refine()'s loop, on the state above, without finalize()
            ph = st["phase"]
            if ph == "step1": RF._phase_step1(rd, st, se); st["phase"] = "qc"
            elif ph == "qc": RF._phase_qc(rd, st, se); st["phase"] = "gate"
            elif ph == "gate": RF._phase_gate(rd, st, se, ca); st["phase"] = "audit"
            elif ph == "audit": A.audit_iteration(rd, st["k"], mags=st["active"], rule="combined", params=P031, threads=a.threads) if st["active"] else None; st["phase"] = "prune"
            else: st["phase"] = "step1" if RF._phase_prune(rd, st, se) else "done"
            RF._save(rd, st)
        for p in glob.glob(f"{rd}/iter*/step1.json"):
            if not p.endswith("iter0/step1.json"):
                h = {os.path.basename(k): v["sha256"] for k, v in tj(p)["code"]["files"].items()}
                for k, x in PIN.items(): assert h[k].startswith(x), (p, k)
        R = []
        for m in mags:
            j = st["accepted"][m]; r = Q.read_qc(rd, j)[m]; q0 = Q.read_qc(rd, 0)[m]; R.append(dict(variant=a.variant, sample=s, mag=m, iter=j, rounds=st["rounds"][m], status=st["status"].get(m), stage=L.x[m]["stage"], comp0=q0["checkm2_completeness"], cont0=q0["checkm2_contamination"], gunc0=q0["gunc_pass"], comp1=r["checkm2_completeness"], cont1=r["checkm2_contamination"], gunc1=r["gunc_pass"], css1=r["gunc_css"], keep1=r["keep"], bp0=q0["bp"], bp1=r["bp"], n1=r["n_contigs"], final=f"{rd}/iter{j}/bins/{m}.fa"))
        pd.DataFrame(R).to_csv(out, sep="\t", index=False); pd.DataFrame(L.log, columns=["k", "mag", "stage", "n", "bp", "status"]).to_csv(f"{rd}.log.tsv", sep="\t", index=False); print(time.strftime("%T"), s, f"{len(R)} bins, {sum(str(r['keep1']) in ('1', 'True') for r in R)} pass, {time.time() - t:.0f}s", flush=True)
    print("REAL DONE", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("what", choices=["run"]); p.add_argument("--variant", required=True); p.add_argument("--samples", required=True); p.add_argument("--threads", type=int, default=8); p.add_argument("--bins", default="all"); p.add_argument("--set", default="prod"); run(p.parse_args())
