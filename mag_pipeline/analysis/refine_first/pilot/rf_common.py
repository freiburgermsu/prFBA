"""Shared parts of the refine-first pilot: paths, FASTA and contig2bin readers, resource gate, timed commands, scoring.

Sample data are read from the re-binning folders (ROOTS, first match); everything is written under OUT/<sample>/.
Bins are identified by contig set: sha1 of the sorted contig names, first 16 hex (the key of rebin_multi).
Scores: CheckM2 runs with production's DIAMOND block size, 2.0. The re-binning test used 0.5, which moves completeness by up to ~5 points where
CheckM2 then picks its other model, so its CheckM2 scores only pre-screen here (Sample.prior) and its CheckM2 cache is not reused. GUNC stays at
0.5 and starts from the test's cache: 99.3% of the best hits are the same; in the bins compared, verdicts were equal and CSS differed by at most 0.01."""
import csv, fcntl, hashlib, json, os, shutil, subprocess, threading, time
import numpy as np
import pandas as pd
import psutil

HOME = os.path.expanduser("~")
BASE = f"{HOME}/magp_refine_first"
OUT = os.environ.get("RF_OUT", f"{BASE}/pilot")
SNAP = f"{BASE}/code_snapshot_pinned/prFBA"                     # production's code, pinned (read-only)
ROOTS = ["/mnt/hot/prfba_taxfold_runs/explore_ab/multi", f"{BASE}/multi"]
RUNS = f"{HOME}/Documents/prFBA/mag_pipeline/runs/salterns_all"  # production runs, read-only
PY = f"{HOME}/Documents/py_venv/bin/python"
LOCAL = f"{HOME}/Documents/salterns_rollout_local"
ENV = {"checkm2": f"{LOCAL}/envs/checkm2", "gunc": f"{LOCAL}/envs/bt_gunc"}
BLOCK = {"checkm2": "2.0", "gunc": "0.5"}                        # DIAMOND block size (production: 2.0 for both)
DB = {"checkm2": f"{LOCAL}/refdata/checkm2/CheckM2_database/uniref100.KO.1.dmnd",
      "gunc": f"{LOCAL}/refdata/gunc/gunc_db_progenomes2.1.dmnd"}
DMND = f"{HOME}/Documents/prFBA-taxfold/mag_pipeline/analysis/rebin_multi/scripts/dmnd_cache.py"
DAS_ENV = f"{HOME}/Documents/dastool_env/env/bin"
SKANI = f"{HOME}/Documents/prFBA/bin/skani"
CACHE = f"{OUT}/cache"                                           # overlay of the pipeline's genome and reference stores
PROD_SETS = ["mb2500_prod", "mx1000_prod", "cc2500_prod"]
Q_SETS = ["mb1500_Q", "mx1000_Q", "cc1000_Q"]                    # second round, seed 1
RAW_MIN_BP = 250_000                                             # as rebin_multi: smaller raw bins are not scored
CODE = {"build_synthetic_genomes.py": "4324ff411d20", "pfunc_estimator.py": "87d9bcdc56f3"}
START_FREE_GB, MAX_LOAD = float(os.environ.get("RF_FREE_GB", 70)), float(os.environ.get("RF_MAX_LOAD", 70))   # a heavy step waits for both; 70 = the 40 GB floor + two runs of up to 15 GB


def log(*a):
    print(time.strftime("%F %T %Z"), *a, flush=True)


def data_root(s):
    for r in ROOTS:
        if all(os.path.exists(f"{r}/{s}/c2b/{x}.tsv") for x in PROD_SETS + Q_SETS):
            return f"{r}/{s}"
    raise SystemExit(f"{s}: no folder with the six contig2bin sets under {ROOTS}")


def read_fa(path):
    d, n = {}, None
    with open(path) as fh:
        for l in fh:
            if l[0] == ">":
                n = l[1:].split()[0]; d[n] = []
            else:
                d[n].append(l.strip())
    return {k: "".join(v).upper() for k, v in d.items()}


def write_fa(path, seqs):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".part", "w") as o:
        for c, q in seqs:
            o.write(f">{c}\n"); o.writelines(q[i:i + 80] + "\n" for i in range(0, len(q), 80))
    os.replace(path + ".part", path)


def c2b(path):
    """{bin: frozenset(contigs)}; a contig may sit in one bin only."""
    if not os.path.exists(path) or not os.path.getsize(path):
        return {}
    t = pd.read_csv(path, sep="\t", header=None, names=["c", "b"], dtype=str)
    assert t.c.is_unique, f"{path}: contigs in more than one bin"
    return {b: frozenset(g.c) for b, g in t.groupby("b")}


def write_c2b(path, bins):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".part", "w") as o:
        for b in sorted(bins):
            o.writelines(f"{c}\t{b}\n" for c in sorted(bins[b]))
    os.replace(path + ".part", path)


def bhash(cs):
    return hashlib.sha1("\n".join(sorted(cs)).encode()).hexdigest()[:16]


def flag(v):
    s = str(v).strip().lower()
    return True if s in ("true", "1", "1.0") else False if s in ("false", "0", "0.0") else None


def keep_rule(comp, cont, gunc):
    return bool(comp >= 50 and cont < 10 and gunc is True)


def jread(p):
    with open(p) as fh:
        return json.load(fh)


def jwrite(p, x):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p + ".part", "w") as fh:
        json.dump(x, fh, indent=1, default=lambda o: o.item() if hasattr(o, "item") else sorted(o))
    os.replace(p + ".part", p)


def free_gb():
    return psutil.virtual_memory().available / 2**30


def gate():
    """Wait while the 1-minute load is above MAX_LOAD or less than START_FREE_GB is available."""
    said = False
    while os.getloadavg()[0] > MAX_LOAD or free_gb() < START_FREE_GB:
        if not said:
            log(f"waiting: load {os.getloadavg()[0]:.0f}, {free_gb():.0f} GB available"); said = True
        time.sleep(10)


def timed(s, step, name, cmd, *, env=None, cwd=None, logf=None, threads=0, heavy=True):
    """Run cmd; append one row to OUT/<s>/timing.tsv (wall, CPU, largest process, sum of the process tree's RSS sampled
    every 2 s). Returns the exit code. No child writes .pyc files (the tools' environments are production's)."""
    env = dict(env or os.environ, PYTHONDONTWRITEBYTECODE="1")
    if heavy:
        gate()
    t0, start = time.time(), time.strftime("%F %T %Z")
    fh = open(logf, "a") if logf else subprocess.DEVNULL
    p = subprocess.Popen(cmd, env=env, cwd=cwd, stdout=fh, stderr=fh)
    peak = [0]; stop = threading.Event()

    def watch():
        while not stop.wait(2):
            try:
                q = psutil.Process(p.pid); tot = 0
                for x in [q] + q.children(recursive=True):
                    try: tot += x.memory_info().rss
                    except psutil.Error: pass
                peak[0] = max(peak[0], tot)
            except psutil.Error:
                return
    th = threading.Thread(target=watch, daemon=True); th.start()
    _, st, ru = os.wait4(p.pid, 0); rc = os.waitstatus_to_exitcode(st); p.returncode = rc; stop.set(); th.join()
    if logf: fh.close()
    row = dict(sample=s, step=step, name=name, start=start, wall_s=round(time.time() - t0, 1), cpu_s=round(ru.ru_utime + ru.ru_stime, 1), threads=threads,
               max_process_gb=round(ru.ru_maxrss / 2**20, 2), max_tree_gb=round(max(peak[0] / 2**30, ru.ru_maxrss / 2**20), 2), rc=rc)
    f = f"{OUT}/{s}/timing.tsv"
    with open(f, "a") as o:
        fcntl.flock(o, fcntl.LOCK_EX)
        if o.tell() == 0: o.write("\t".join(row) + "\n")
        o.write("\t".join(map(str, row.values())) + "\n")
    return rc


def tool_env(s, tool):
    """The tool's environment with `diamond` answered from the sample's sequence cache (rebin_multi/scripts/dmnd_cache.py)."""
    d, e = f"{OUT}/{s}/env_{tool}/bin", ENV[tool]
    w = f"#!/usr/bin/env bash\nexport DMND_CACHE_DIR={OUT}/{s}/score/{tool} DMND_REAL={e}/bin/diamond DMND_BLOCK={BLOCK[tool]}\nexec {PY} -I {DMND} \"$@\"\n"
    if not (os.path.exists(f"{d}/diamond") and open(f"{d}/diamond").read() == w):
        shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
        for x in os.listdir(f"{e}/bin"):
            if x != "diamond": os.symlink(f"{e}/bin/{x}", f"{d}/{x}")
        with open(f"{d}/diamond", "w") as fh: fh.write(w)
        os.chmod(f"{d}/diamond", 0o755)
    return os.path.dirname(d)


class Sample:
    """One sample: contigs, contig2bin sets, production's MAGs, and the score store OUT/<S>/score."""

    def __init__(self, s):
        self.s, self.P, self.O = s, data_root(s), f"{OUT}/{s}"
        self.run = f"{RUNS}/{s}.combined_031"
        self._fa = self._pos = None
        self.prior, self.prior_gunc = self._read_scores(self.P)      # the re-binning test's (block size 0.5): pre-screening and F0's filter only
        self._load_scores()

    # ---- contigs
    @property
    def fa(self):
        if self._fa is None: self._fa = read_fa(f"{self.P}/sets/A.fa")
        return self._fa

    def seqs(self, cs):
        """[(contig, sequence)] in the assembly's order, as DAS Tool writes production's bins: gene calling, and so CheckM2, depends a little on it."""
        if self._pos is None: self._pos = {c: i for i, c in enumerate(self.fa)}
        return [(c, self.fa[c]) for c in sorted(cs, key=self._pos.__getitem__)]

    def bp(self, cs):
        return sum(len(self.fa[c]) for c in cs)

    def sets(self, name):
        return c2b(f"{self.P}/c2b/{name}.tsv")

    # ---- production
    def prod(self):
        """{mag: {contigs, comp, cont, gunc, css, keep, hq, keep0, ref0, ...}} from production's final/ (all MAGs)."""
        rs = pd.read_csv(f"{self.run}/final/refine_summary.tsv", sep="\t", dtype={"ref_0": str, "ref_final": str}).set_index("mag")
        acc, qc, out = jread(f"{self.run}/refine_state.json")["accepted"], {}, {}
        for m, r in rs.iterrows():
            k = acc[m]
            if k not in qc: qc[k] = pd.read_csv(f"{self.run}/iter{k}/qc/qc.tsv", sep="\t").set_index("mag")
            q = qc[k].loc[m]; cs = [l[1:].split()[0].split("|", 1)[1] for l in open(f"{self.run}/final/bins/{m}.fa") if l[0] == ">"]
            assert len(cs) == len(set(cs)) == r.n_contigs_final
            out[m] = dict(contigs=frozenset(cs), comp=float(q.checkm2_completeness), cont=float(q.checkm2_contamination), gunc=flag(q.gunc_pass), css=q.gunc_css,
                          keep=flag(r.keep_final) is True, hq=flag(r.hq_final) is True, keep0=flag(r.keep_0) is True, comp0=r.checkm2_completeness_0, cont0=r.checkm2_contamination_0, status=r.status, ref0=r.ref_0)
        return out

    # ---- scores
    def _read_scores(self, root):
        """({hash: (completeness, contamination, GUNC pass or None, css)}, hashes with a GUNC row) of one score store."""
        f, g = f"{root}/checkm2/all.tsv", f"{root}/gunc/all.tsv"; gu = {}
        if not os.path.exists(f): return {}, set()
        q = pd.read_csv(f, sep="\t", dtype={"Name": str}).drop_duplicates("Name")
        if os.path.exists(g):
            x = pd.read_csv(g, sep="\t", dtype={"genome": str}).drop_duplicates("genome")
            gu = {a: (flag(b), c) for a, b, c in zip(x.genome, x["pass.GUNC"], x.clade_separation_score)}
        return {n: (float(a), float(b)) + gu.get(n, (None, np.nan)) for n, a, b in zip(q.Name, q.Completeness, q.Contamination)}, set(gu)

    def _load_scores(self):
        self.scores, self.gunc_done = self._read_scores(f"{self.O}/score")

    def score(self, bins, threads, *, gunc=True, tag="score"):
        """Scores of the given contig sets ({name: contigs}) with production's settings: this pilot's store, else CheckM2 (and GUNC where completeness >= 50) now."""
        need = {bhash(c): c for c in bins.values()}
        for tool in ("checkm2",) + (("gunc",) if gunc else ()):
            todo = {h: c for h, c in need.items() if (h not in self.scores if tool == "checkm2" else h in self.scores and self.scores[h][0] >= 50 and h not in self.gunc_done)}
            if todo: self._run_tool(tool, todo, threads, tag); self._load_scores()
        miss = [h for h in need if h not in self.scores or (gunc and self.scores[h][0] >= 50 and self.scores[h][2] is None)]
        if miss: log(f"{self.s}: no {'GUNC verdict' if miss[0] in self.scores else 'CheckM2 score'} for {len(miss)} bins, e.g. {miss[0]}: they fail the keep rule")
        return {n: self.scores.get(bhash(c), (np.nan, np.nan, None, np.nan)) for n, c in bins.items()}

    def _run_tool(self, tool, todo, threads, tag):
        e, sd = tool_env(self.s, tool), f"{self.O}/score/{tool}"
        b = f"{sd}/batch_{time.strftime('%m%d_%H%M%S')}_{os.getpid()}"; os.makedirs(f"{b}/in")
        for h, c in todo.items(): write_fa(f"{b}/in/{h}.fa", self.seqs(c))
        tmp = f"{BASE}/t/{tool[0]}{os.getpid()}"; os.makedirs(tmp, exist_ok=True)     # short: CheckM2's socket paths must stay under 107 characters
        env = dict(os.environ, PATH=f"{e}/bin:{os.environ['PATH']}", TMPDIR=tmp, CUDA_VISIBLE_DEVICES="-1", OMP_NUM_THREADS=str(threads))
        if tool == "checkm2":
            cmd, rep = ["checkm2", "predict", "--input", f"{b}/in", "-x", "fa", "--output-directory", f"{b}/out", "--threads", str(threads), "--database_path", DB[tool], "--tmpdir", tmp], f"{b}/out/quality_report.tsv"
        else:
            os.makedirs(f"{b}/out"); os.makedirs(f"{b}/tmp")
            cmd, rep = ["gunc", "run", "--input_dir", f"{b}/in", "--file_suffix", ".fa", "--db_file", DB[tool], "--threads", str(threads), "--out_dir", f"{b}/out", "--temp_dir", f"{b}/tmp"], f"{b}/out/GUNC.progenomes_2.1.maxCSS_level.tsv"
        rc = timed(self.s, tag, f"{tool}:{len(todo)}", cmd, env=env, logf=f"{b}/{tool}.log", threads=threads)
        shutil.rmtree(tmp, ignore_errors=True)
        if rc or not os.path.exists(rep): raise SystemExit(f"{self.s}: {tool} failed ({rc}); see {b}/{tool}.log")
        n = pd.read_csv(rep, sep="\t", dtype={"Name": str, "genome": str}); f = f"{sd}/all.tsv"
        if os.path.exists(f): n = pd.concat([pd.read_csv(f, sep="\t", dtype={"Name": str, "genome": str}), n], ignore_index=True)
        n.to_csv(f + ".part", sep="\t", index=False); os.replace(f + ".part", f)
        shutil.rmtree(f"{b}/out", ignore_errors=True); shutil.rmtree(f"{b}/in", ignore_errors=True); shutil.rmtree(f"{b}/tmp", ignore_errors=True)


def table(path, rows, cols=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    d = pd.DataFrame(rows, columns=cols) if cols else pd.DataFrame(rows)
    d.to_csv(path + ".part", sep="\t", index=False, quoting=csv.QUOTE_MINIMAL); os.replace(path + ".part", path)
    return d
