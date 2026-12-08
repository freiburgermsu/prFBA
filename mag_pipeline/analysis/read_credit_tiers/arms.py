"""Calibration arms of the two read-credit tiers (analysis/read_credit_tiers/README.md §4, frozen in §7 at ~11:35 AM
CST 2026-12-08, before any arm output). FM only; work dirs under /mnt/hot/read_credit_tiers (never a run dir).

  arms.py sets                 per sample: test MAGs M (eligible ∩ grouped) and the leave-out sets A/B -> sets.json
  arms.py labels S             truth labels from <campaign>/<S>.assembly.mappings.parquet; held-out contigs and the
                               reduced bins (heldout/bins); capped pair lists -> <S>/labels.npz, labels.json
  arms.py extract S            one pass over the raw reads -> <S>/<arm>/reads_{1,2}.fq.gz (read id = raw ordinal)
  arms.py build S ARM          the arm's DB through recruit._prepare (refs read-only) + plan checks
  arms.py classify S ARM       production classify_args with --backend gpu (one GPU job at a time)
  arms.py null-check           R2_B_D2 null arm vs the stored production calls, pair for pair
  arms.py score                c(t), f(t), Q, N, t_P, t_L, bootstrap, support -> results/
ARM: heldout | leaveA | leaveB | null (null: R2_B_D2 only).
"""
import argparse, collections, csv, gzip, json, os, shutil, subprocess, sys, time, zlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/home/freiburger/Documents/prFBA")
sys.path.insert(0, HERE)
from mag_pipeline import common as C, recruit as RC, refs as R  # noqa: E402
from mag_pipeline.validation.recruit_holdout import holdout as H  # noqa: E402
import credit_rule as CR  # noqa: E402

ROOT = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all"
WORK = "/mnt/hot/read_credit_tiers"
RESULTS = os.path.join(HERE, "results")
SAMPLES = ["R1_A_D2", "R1_B_D1", "R2_B_D2", "R2_A_D1", "SF2_C_H2O", "SF2_A_H2O"]
NULL_SAMPLE = "R2_B_D2"
NULL_N = 200_000
GRID = [0.80, 0.85, 0.90, 0.92, 0.94, 0.95, 0.96, 0.97, 0.98, 0.985, 0.99, 0.995, 0.998]
CAP = 100_000
GATE_IDENT, GATE_COLS = 0.95, 100
SET_SEED = "read_credit_tiers"
SNAP = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/code_snapshots/reads_route_2026-12-05/prFBA"
MM2 = "/home/freiburger/Documents/EmilyKin/meta/mag_gene_ab/tools/minimap2-2.28_x64-linux/minimap2"
PY = "/home/freiburger/Documents/py_venv/bin/python"


def log(msg):
    print(f"[{C.now_ct()}] {msg}", flush=True)


def run_dir(S):
    return f"{ROOT}/{S}.combined_031"


def raw_reads(S):
    """The raw pairs production classified from (job.json reads1/reads2; for the poplar-route samples FM's copy under
    /mnt/hot/salterns_reads_poplar), checked byte-size equal to the production classify manifest's stamps."""
    import e0_emulation as E
    job = C.read_json(f"{run_dir(S)}/recruit/reads/job/job.json")
    man = C.read_json(os.path.join(os.path.dirname(E.raw_path(S)), "reads_all.manifest.json"))
    out = []
    for i in (1, 2):
        p = job[f"reads{i}"]
        if not os.path.exists(p):
            p = f"/mnt/hot/salterns_reads_poplar/{S}/map_{i}.fq.gz"
        want = man[f"reads{i}_stamp"]["size"]
        if os.path.getsize(p) != want:
            raise RuntimeError(f"{S}: {p} is {os.path.getsize(p)} bytes; production classified {want}")
        out.append(p)
    return tuple(out)


def splitmix64(x):
    x = (x.astype(np.uint64) + np.uint64(0x9E3779B97F4A7C15))
    with np.errstate(over="ignore"):
        x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return x ^ (x >> np.uint64(31))


# --------------------------------------------------------------------------- read-only references
_NO_DNA = set()


def _ro_ensure_ref_contigs(gids, *, workers=4):
    """recruit._prepare's reference lookup without fetching or writing anything in cache/ref_contigs."""
    out = {}
    for g in sorted(set(map(str, gids))):
        p = R.ref_contigs_path(g) if R.NUMERIC_GID.match(g) else None
        if p and os.path.exists(p):
            out[g] = p
        elif g in _NO_DNA:
            out[g] = None
        else:
            raise RuntimeError(f"reference {g}: no cached DNA and not a production no-DNA reference (read-only arm)")
    return out


R.ensure_ref_contigs = _ro_ensure_ref_contigs


# --------------------------------------------------------------------------- sets
def test_mags(S):
    F = RC.load_final(run_dir(S))
    pm = C.read_json(f"{run_dir(S)}/recruit/plan.json")["per_mag"]
    el = set(H.eligible_mags(F))
    return F, sorted(m for m in el if (pm.get(m) or {}).get("target") and pm[m].get("ref_class") == "grouped")


def all_runs():
    """Every salterns combined_031 run with read assignments (the §9 extension takes the 33 beyond SAMPLES)."""
    import glob
    return sorted(os.path.basename(p).split(".")[0] for p in glob.glob(f"{ROOT}/*.combined_031")
                  if os.path.exists(f"{p}/recruit/read_assignments.parquet"))


def cmd_sets(a):
    """Sets of the given samples (default SAMPLES), merged into sets.json (other samples' entries kept)."""
    p = os.path.join(WORK, "sets.json")
    out = C.read_json(p) if os.path.exists(p) else {}
    for S in (getattr(a, "samples", None) or SAMPLES):
        F, M = test_mags(S)
        d = os.path.join(WORK, S)
        os.makedirs(d, exist_ok=True)
        if len(M) < 2:
            out[S] = dict(M=M, A=M, B=[], relatives_ge90=[], edges=[], note="fewer than 2 test MAGs: no arms")
            log(f"{S}: M {len(M)}; no arms")
            continue
        lst = os.path.join(d, "test_mags.txt")
        with open(lst, "w") as fh:
            fh.write("".join(os.path.join(F["bins"], f"{m}.fa") + "\n" for m in M))
        tri = os.path.join(d, "test_mags.triangle.tsv")
        subprocess.run([C.SKANI, "triangle", "-l", lst, "-E", "-o", tri, "-t", "8"], check=True,
                       stderr=subprocess.DEVNULL)
        rel = collections.defaultdict(set)
        edges = []
        for r in csv.DictReader(open(tri), delimiter="\t"):
            a, b = (os.path.basename(r[k])[:-3] for k in ("Ref_file", "Query_file"))
            edges.append(dict(a=a, b=b, ani=float(r["ANI"]), af_ref=float(r["Align_fraction_ref"]),
                              af_query=float(r["Align_fraction_query"])))
            if float(r["ANI"]) >= 90:
                rel[a].add(b)
                rel[b].add(a)
        A, B = [], []
        for m in sorted(M, key=lambda m: (zlib.crc32(f"{SET_SEED}:{m}".encode()), m)):
            ra, rb = len(rel[m] & set(A)), len(rel[m] & set(B))
            if ra != rb:
                (A if ra < rb else B).append(m)
            else:
                (A if len(A) <= len(B) else B).append(m)
        out[S] = dict(M=M, A=sorted(A), B=sorted(B), relatives_ge90=sorted(
            [e["a"], e["b"], e["ani"]] for e in edges if e["ani"] >= 90), edges=edges)
        log(f"{S}: M {len(M)}; A {len(A)}; B {len(B)}; relative pairs (ANI >= 90) "
            f"{len(out[S]['relatives_ge90'])}")
    C.write_json(os.path.join(WORK, "sets.json"), out)
    C.write_json(os.path.join(RESULTS, "sets.json"), out)


def sets_of(S):
    return C.read_json(os.path.join(WORK, "sets.json"))[S]


# --------------------------------------------------------------------------- labels
def cmd_labels(a):
    import pyarrow.parquet as pq
    S = a.sample
    t0 = time.time()
    F = RC.load_final(run_dir(S))
    st = sets_of(S)
    M = st["M"]
    d = os.path.join(WORK, S)
    held = H.make_reduced_bins(F, M, os.path.join(d, "heldout", "bins"), 0.10, 0, 1000)
    held_ids = {C.split_contig_name(n)[1] for m in held for n, _ in held[m]}
    mags = list(F["mags"])
    mi = {m: i for i, m in enumerate(mags)}
    orig_mag = {}
    for m, recs in RC.mag_contigs(F["bins"]).items():
        for n, _ in recs:
            o = C.split_contig_name(n)[1]
            if o in orig_mag:
                raise RuntimeError(f"{S}: contig {o} in two final MAGs")
            orig_mag[o] = mi[m]
    cd = C.read_json(f"{run_dir(S)}/run.json")["inputs"]["campaign_dir"]
    meta = C.read_json(f"{cd}/{S}.assembly.mappings.meta.json")
    names = [c.split("::", 1)[-1] for c in meta["contigs"]]
    c_mag = np.array([orig_mag.get(n, -1) for n in names], np.int32)
    c_held = np.array([n in held_ids for n in names], bool)
    log(f"{S}: {len(names)} index contigs, {int((c_mag >= 0).sum())} in MAGs, {int(c_held.sum())} held out")
    pf = pq.ParquetFile(f"{cd}/{S}.assembly.mappings.parquet")
    cols = ["read_ordinal", "mate", "contig_id", "score", "matches", "columns"]
    T = pf.read(columns=cols)
    ro = T.column("read_ordinal").to_numpy()
    mate = T.column("mate").to_numpy().astype(np.int64)
    ci = T.column("contig_id").to_numpy()
    sc = T.column("score").to_numpy()
    mt = T.column("matches").to_numpy()
    co = T.column("columns").to_numpy()
    del T
    assert set(np.unique(mate).tolist()) <= {0, 1, 2}, np.unique(mate)
    key = ro * 4 + mate
    order = np.lexsort((ci, -co.astype(np.int64), -sc.astype(np.int64), key))
    key, ci, sc, mt, co = key[order], ci[order], sc[order], mt[order], co[order]
    start = np.flatnonzero(np.r_[True, key[1:] != key[:-1]])
    gid = np.repeat(np.arange(start.size), np.diff(np.r_[start, key.size]))
    bsc, bco, bmt = sc[start], co[start], mt[start]
    tie = (sc == bsc[gid]) & (co == bco[gid])
    BIG = np.int32(1 << 30)
    m_row = np.where(tie, c_mag[ci], BIG)
    mn = np.minimum.reduceat(m_row, start)
    m_row2 = np.where(tie, c_mag[ci], -BIG)
    mx = np.maximum.reduceat(m_row2, start)
    held_any = np.maximum.reduceat((tie & c_held[ci]).astype(np.int8), start).astype(bool)
    gate = (bco >= GATE_COLS) & (bmt >= GATE_IDENT * bco)
    lab = np.where(gate & (mn == mx) & (mn >= 0), mn, -2)          # -2: no label (gate, ambiguous, unbinned)
    gkey = key[start]
    rd = gkey // 4
    # pair label: every mate with rows carries the same label >= 0
    rstart = np.flatnonzero(np.r_[True, rd[1:] != rd[:-1]])
    lmin = np.minimum.reduceat(lab, rstart)
    lmax = np.maximum.reduceat(lab, rstart)
    pord = rd[rstart]
    plab = np.where((lmin == lmax) & (lmin >= 0), lmin, -1)
    pheld = np.maximum.reduceat(held_any.astype(np.int8), rstart).astype(bool)
    del key, ci, sc, mt, co, order, gid, tie, m_row, m_row2
    Mi = np.array([mi[m] for m in M], np.int32)
    inM = np.isin(plab, Mi)
    h = splitmix64(pord)
    res = {}
    stats = dict(pairs_with_rows=int(pord.size), labelled=int((plab >= 0).sum()), labelled_in_M=int(inM.sum()))
    for arm, sel in (("heldout", inM & pheld), ("leave", inM)):
        o_all, m_all, h_all = pord[sel], plab[sel], h[sel]
        keep = np.zeros(o_all.size, bool)
        per = {}
        for m in Mi:
            idx = np.flatnonzero(m_all == m)
            per[mags[m]] = int(idx.size)
            if idx.size > CAP:
                idx = idx[np.argsort(h_all[idx], kind="stable")[:CAP]]
            keep[idx] = True
        res[arm] = (o_all[keep], m_all[keep])
        stats[f"{arm}_pairs_before_cap"] = per
        stats[f"{arm}_pairs_after_cap"] = {mags[m]: int((m_all[keep] == m).sum()) for m in Mi}
    np.savez(os.path.join(d, "labels.npz"), mags=np.array(mags, dtype=object),
             held_ord=res["heldout"][0], held_mag=res["heldout"][1],
             leave_ord=res["leave"][0], leave_mag=res["leave"][1], allow_pickle=True)
    stats.update(sample=S, M=M, held_contigs={m: len(v) for m, v in held.items()},
                 gate=dict(identity=GATE_IDENT, columns=GATE_COLS), cap=CAP, seconds=round(time.time() - t0, 1),
                 created=C.now_ct())
    C.write_json(os.path.join(d, "labels.json"), stats)
    log(f"{S}: labels done: {stats['labelled_in_M']} pairs labelled to M; held-out kept "
        f"{res['heldout'][0].size}, leave-out kept {res['leave'][0].size} ({stats['seconds']} s)")


def load_labels(S):
    z = np.load(os.path.join(WORK, S, "labels.npz"), allow_pickle=True)
    mags = list(z["mags"])
    return (z["held_ord"], np.array([mags[i] for i in z["held_mag"]], dtype=object),
            z["leave_ord"], np.array([mags[i] for i in z["leave_mag"]], dtype=object))


# --------------------------------------------------------------------------- extract
def null_ordinals(S):
    j = C.read_json(f"{run_dir(S)}/recruit/reads/job/job.json")
    packed = np.load(f"{run_dir(S)}/recruit/reads/job/{j['mask_file']}")
    mask = np.unpackbits(packed)[:j["pairs"]].astype(bool)
    return np.flatnonzero(mask)[:NULL_N]


def cmd_extract(a):
    S = a.sample
    ho, hm, lo, lm = load_labels(S)
    st = sets_of(S)
    inA = np.isin(lm, st["A"])
    arms = {"heldout": ho, "leaveA": lo[inA], "leaveB": lo[~inA]}
    if S == NULL_SAMPLE:
        arms["null"] = null_ordinals(S)
    n = int(max(v.max() for v in arms.values() if v.size)) + 1
    bits = np.zeros(n, np.uint8)
    names = list(arms)
    for k, nm in enumerate(names):
        bits[arms[nm]] |= np.uint8(1 << k)
    r1, r2 = raw_reads(S)
    outs, tmps = {}, []
    for nm in names:
        od = os.path.join(WORK, S, nm)
        os.makedirs(od, exist_ok=True)
        p = [os.path.join(od, f"reads_{i}.fq.gz") for i in (1, 2)]
        t = [x + ".tmp" for x in p]
        tmps.append((t, p))
        outs[nm] = (RC._open_gz(t[0], "wb"), RC._open_gz(t[1], "wb"))
    cnt = collections.Counter()
    i = 0
    t0 = time.time()
    with RC._open_gz(r1, "rb") as f1, RC._open_gz(r2, "rb") as f2:
        while i < n:
            h1 = f1.readline()
            if not h1:
                break
            s1, _, q1 = f1.readline(), f1.readline(), f1.readline()
            h2 = f2.readline()
            s2, _, q2 = f2.readline(), f2.readline(), f2.readline()
            b = bits[i]
            if b:
                tag = b"@%d\n" % i
                for k, nm in enumerate(names):
                    if b >> k & 1:
                        outs[nm][0].write(tag + s1 + b"+\n" + q1)
                        outs[nm][1].write(tag + s2 + b"+\n" + q2)
                        cnt[nm] += 1
            i += 1
    for nm in names:
        outs[nm][0].close()
        outs[nm][1].close()
    for nm, (t, p) in zip(names, tmps):
        if cnt[nm] != arms[nm].size:
            raise RuntimeError(f"{S} {nm}: wrote {cnt[nm]} pairs, expected {arms[nm].size}")
        os.replace(t[0], p[0])
        os.replace(t[1], p[1])
    C.write_json(os.path.join(WORK, S, "extract.done.json"),
                 dict(sample=S, pairs=dict(cnt), raw=[r1, r2], seconds=round(time.time() - t0, 1), created=C.now_ct()))
    log(f"{S}: extracted {dict(cnt)} in {time.time() - t0:.0f} s")


# --------------------------------------------------------------------------- build
def cmd_build(a):
    S, arm = a.sample, a.arm
    F = RC.load_final(run_dir(S))
    prod = C.read_json(f"{run_dir(S)}/recruit/plan.json")
    _NO_DNA.clear()
    _NO_DNA.update(prod.get("refs_without_dna", []))
    st = sets_of(S)
    out = os.path.join(WORK, S, arm, "recruit")
    if arm == "heldout":
        ctx = RC._prepare(F, bins_dir=os.path.join(WORK, S, "heldout", "bins"), out_dir=out, threads=8, params=None)
    elif arm in ("leaveA", "leaveB"):
        ctx = RC._prepare(F, bins_dir=F["bins"], out_dir=out, threads=8, params=None, exclude_mags=st[arm[-1]])
    elif arm == "null":
        ctx = RC._prepare(F, bins_dir=F["bins"], out_dir=out, threads=8, params=None)
    else:
        raise SystemExit(f"unknown arm {arm}")
    plan = ctx["plan"]
    genomes = {r["genome"] for r in csv.DictReader(open(os.path.join(ctx["db"], "genomes.tsv")), delimiter="\t")}
    probs = []
    if not set(plan.get("refs_without_dna", [])) <= set(prod.get("refs_without_dna", [])):
        probs.append("a reference without DNA that production had")
    if arm in ("heldout", "null"):
        if plan["groups"] != prod["groups"] or sorted(plan["targets"]) != sorted(prod["targets"]):
            probs.append("groups or targets differ from production")
        miss = [m for m in st["M"] if m not in set(plan["groups"].values())]
        if miss:
            probs.append(f"test MAGs without a grouped reference in the arm DB: {miss}")
    if arm in ("leaveA", "leaveB"):
        gone = [g for g, m in prod["groups"].items() if m in st[arm[-1]]]
        left = [g for g in gone if g in genomes]
        if left:
            probs.append(f"grouped references of the left-out set still in the DB: {left}")
        mags_left = [m for m in st[arm[-1]] if m in genomes]
        if mags_left:
            probs.append(f"left-out MAGs still in the DB: {mags_left}")
    if arm == "null":
        k_arm = C.read_json(os.path.join(ctx["db"], "build_key.json"))["hash"]
        k_prod = C.read_json(f"{run_dir(S)}/recruit/db/build_key.json")["hash"]
        if k_arm != k_prod:
            probs.append(f"null DB key {k_arm[:12]} != production {k_prod[:12]}")
    C.write_json(os.path.join(WORK, S, arm, "build_check.json"),
                 dict(sample=S, arm=arm, problems=probs, n_genomes=len(genomes), targets=len(plan["targets"]),
                      groups=len(plan["groups"]), build_seconds=ctx["build_seconds"], created=C.now_ct()))
    if probs:
        raise SystemExit(f"{S} {arm}: plan check FAILED: {probs}")
    log(f"{S} {arm}: DB built ({len(genomes)} genomes, {len(plan['targets'])} targets, "
        f"{len(plan['groups'])} grouped refs, {ctx['build_seconds']} s); plan checks pass")


# --------------------------------------------------------------------------- classify
def gpu_busy():
    r = subprocess.run(["nvidia-smi", "--query-compute-apps=pid", "--format=csv,noheader"], capture_output=True,
                       text=True)
    return bool(r.stdout.strip())


def cmd_classify(a):
    S, arm = a.sample, a.arm
    d = os.path.join(WORK, S, arm)
    job = C.read_json(f"{run_dir(S)}/recruit/reads/job/job.json")
    prefix = os.path.join(d, "calls")
    if os.path.exists(prefix + ".cmd.json"):          # written only after a successful classify
        log(f"{S} {arm}: calls exist; skipping")
        return
    while gpu_busy():
        log(f"{S} {arm}: GPU busy; waiting 5 min")
        time.sleep(300)
    args = [x.format(DB=os.path.join(d, "recruit", "db"), R1=os.path.join(d, "reads_1.fq.gz"),
                     R2=os.path.join(d, "reads_2.fq.gz"), OUT=prefix, THREADS=2) for x in job["classify_args"]]
    args[args.index("--backend") + 1] = "gpu"
    cmd = ["nice", "-n", "10", PY, os.path.join(SNAP, "mag_read_lca.py"), "--minimap2", MM2] + args
    t0 = time.time()
    with open(prefix + ".classify.log", "w") as lg:
        rc = subprocess.run(cmd, stdout=lg, stderr=subprocess.STDOUT,
                            env=dict(os.environ, PYTHONPATH=SNAP, OMP_NUM_THREADS="2")).returncode
    if rc:
        raise SystemExit(f"{S} {arm}: classify failed ({rc}); see {prefix}.classify.log")
    C.write_json(prefix + ".cmd.json", dict(cmd=cmd, seconds=round(time.time() - t0, 1), created=C.now_ct()))
    log(f"{S} {arm}: classified in {time.time() - t0:.0f} s")


# --------------------------------------------------------------------------- null check
FIELDS = {"status": 0, "best_identity": 4, "tier": 12, "best_genome": 14}


def _rows(path, keep=None):
    out = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            o = int(f[1])
            if keep is None or o in keep:
                out[o] = tuple(f[i] for i in FIELDS.values())
    return out


def cmd_null_check(_a):
    import e0_emulation as E
    S = NULL_SAMPLE
    arm = _rows(os.path.join(WORK, S, "null", "calls.reads.tsv.gz"))
    prod = _rows(E.raw_path(S), keep=set(arm))
    diff = collections.Counter()
    ex = []
    for o, v in arm.items():
        w = prod.get(o)
        if w is None:
            diff["missing_in_production"] += 1
            continue
        for k, (x, y) in zip(FIELDS, zip(v, w)):
            if x != y:
                diff[k] += 1
                if len(ex) < 20:
                    ex.append(dict(read=o, field=k, arm=x, production=y))
    res = dict(sample=S, pairs=len(arm), expected=NULL_N, differences=dict(diff), examples=ex,
               passed=(len(arm) == NULL_N and not diff), created=C.now_ct())
    C.write_json(os.path.join(RESULTS, "null_check.json"), res)
    log(f"null check: {len(arm)} pairs; differences {dict(diff)}; {'PASSED' if res['passed'] else 'FAILED'}")
    if not res["passed"]:
        raise SystemExit(2)


# --------------------------------------------------------------------------- score
def arm_calls(S, arm):
    d = os.path.join(WORK, S, arm)
    leaf, mol = CR.leaf_maps(os.path.join(d, "recruit", "db"), os.path.join(d, "recruit", "plan.json"))
    o, i, m = CR.call_table(os.path.join(d, "calls.reads.tsv.gz"), leaf, mol)
    return dict(zip(o.tolist(), zip(i.tolist(), m.tolist())))


def closest_db_ani(S, arm, mags):
    """{mag: best skani ANI (AF >= 15 either way, skani's default) to any genome of the arm DB}."""
    d = os.path.join(WORK, S, arm)
    lst = os.path.join(d, "db_genomes.txt")
    paths = [r["path"] for r in csv.DictReader(open(os.path.join(d, "recruit", "db", "genomes.tsv")), delimiter="\t")]
    with open(lst, "w") as fh:
        fh.write("".join(p + "\n" for p in paths))
    F = RC.load_final(run_dir(S))
    q = os.path.join(d, "left_out.txt")
    with open(q, "w") as fh:
        fh.write("".join(os.path.join(F["bins"], f"{m}.fa") + "\n" for m in mags))
    o = os.path.join(d, "left_out_vs_db.tsv")
    subprocess.run([C.SKANI, "dist", "--ql", q, "--rl", lst, "-o", o, "-t", "8"], check=True, stderr=subprocess.DEVNULL)
    best = {m: 0.0 for m in mags}
    for r in csv.DictReader(open(o), delimiter="\t"):
        m = os.path.basename(r["Query_file"])[:-3]
        best[m] = max(best.get(m, 0.0), float(r["ANI"]))
    return best


def band(x):
    return ">=95" if x >= 95 else "90-95" if x >= 90 else "85-90" if x >= 85 else "80-85" if x >= 80 else "none"


def choose(c, f):
    """t_P, t_L by README §7 (ties to the higher t; no L tier when max N <= 0 or no t < t_P)."""
    G = GRID
    Q = [c[k] - 5 * f[k] for k in range(len(G))]
    kP = max(range(len(G)), key=lambda k: (round(Q[k], 12), G[k]))
    below = list(range(kP))
    N = {k: (c[k] - c[kP]) - (f[k] - f[kP]) for k in below}
    if not below or max(N.values()) <= 0:
        kL = kP
    else:
        kL = max(below, key=lambda k: (round(N[k], 12), G[k]))
    return kP, kL, Q, N


def cmd_score(_a):
    rows = []        # per (sample, mag)
    wrong = collections.Counter()
    support = []
    for S in SAMPLES:
        ho, hm, lo, lm = load_labels(S)
        st = sets_of(S)
        H_ = arm_calls(S, "heldout")
        cnt = {m: dict(n_own=0, own=np.zeros(len(GRID), int), wrong=np.zeros(len(GRID), int), n_leave=0,
                       false=np.zeros(len(GRID), int)) for m in st["M"]}
        for o, m in zip(ho.tolist(), hm.tolist()):
            r = cnt[m]
            r["n_own"] += 1
            v = H_.get(o)
            if v:
                ident, cm = v
                for k, t in enumerate(GRID):
                    if ident >= t:
                        if cm == m:
                            r["own"][k] += 1
                        else:
                            r["wrong"][k] += 1
        for arm in ("leaveA", "leaveB"):
            L_ = arm_calls(S, arm)
            setm = set(st[arm[-1]])
            for o, m in zip(lo.tolist(), lm.tolist()):
                if m not in setm:
                    continue
                r = cnt[m]
                r["n_leave"] += 1
                v = L_.get(o)
                if v:
                    for k, t in enumerate(GRID):
                        if v[0] >= t:
                            r["false"][k] += 1
            best = closest_db_ani(S, arm, sorted(setm))
            support += [dict(sample=S, mag=m, arm=arm, closest_db_ani=best[m], band=band(best[m])) for m in sorted(setm)]
        for m, r in cnt.items():
            rows.append(dict(sample=S, mag=m, **r))
    n_own = np.array([r["n_own"] for r in rows])
    n_leave = np.array([r["n_leave"] for r in rows])
    own = np.array([r["own"] for r in rows])
    fal = np.array([r["false"] for r in rows])
    wr = np.array([r["wrong"] for r in rows])

    def pooled(idx):
        c = own[idx].sum(0) / max(1, n_own[idx].sum())
        f = fal[idx].sum(0) / max(1, n_leave[idx].sum())
        return c, f
    allidx = np.arange(len(rows))
    c, f = pooled(allidx)
    kP, kL, Q, N = choose(c, f)
    ok = (n_own > 0) & (n_leave > 0)
    cm = (own[ok] / n_own[ok, None]).mean(0)
    fm = (fal[ok] / n_leave[ok, None]).mean(0)
    kPm, kLm, Qm, Nm = choose(cm, fm)
    rng = np.random.default_rng(0)
    bP, bL = collections.Counter(), collections.Counter()
    for _ in range(1000):
        idx = rng.integers(0, len(rows), len(rows))
        a, b = pooled(idx)
        p, l_, _, _ = choose(a, b)
        bP[GRID[p]] += 1
        bL[GRID[l_]] += 1
    near = {GRID[k] for k in (kP - 1, kP, kP + 1) if 0 <= k < len(GRID)}
    mass = sum(v for t, v in bP.items() if t in near) / 1000
    sup85 = sum(1 for s in support if s["closest_db_ani"] >= 85)
    guards = []
    if GRID[kP] in (GRID[0], GRID[-1]):
        guards.append(f"t_P at the grid edge ({GRID[kP]})")
    if sup85 < 10:
        guards.append(f"only {sup85} left-out MAGs have a DB genome at ANI >= 85")
    if mass < 0.5:
        guards.append(f"bootstrap mass on t_P and neighbours {mass:.2f} < 0.5")
    grid = [dict(t=t, c=round(float(c[k]), 6), f=round(float(f[k]), 6), Q=round(float(Q[k]), 6),
                 N=(round(float(N[k]), 6) if k in N else None), wrong_mag_heldout=int(wr[:, k].sum()),
                 c_mag_mean=round(float(cm[k]), 6), f_mag_mean=round(float(fm[k]), 6), Q_mag_mean=round(float(Qm[k]), 6))
            for k, t in enumerate(GRID)]
    res = dict(created=C.now_ct(), samples=SAMPLES, n_mags=len(rows), n_own_pairs=int(n_own.sum()),
               n_leave_pairs=int(n_leave.sum()), t_P=GRID[kP], t_L=(GRID[kL] if kL != kP else None),
               t_P_mag_mean=GRID[kPm], t_L_mag_mean=(GRID[kLm] if kLm != kPm else None),
               bootstrap=dict(t_P=dict(sorted(bP.items())), t_L=dict(sorted(bL.items())), mass_on_t_P_and_neighbours=mass),
               support=dict(by_band=dict(collections.Counter(s["band"] for s in support)), ge85=sup85),
               guards=guards, grid=grid)
    os.makedirs(RESULTS, exist_ok=True)
    C.write_json(os.path.join(RESULTS, "arms_result.json"), res)
    C.write_tsv(os.path.join(RESULTS, "by_mag.tsv"),
                [dict(sample=r["sample"], mag=r["mag"], n_own=r["n_own"], n_leave=r["n_leave"],
                      **{f"own@{t}": int(r["own"][k]) for k, t in enumerate(GRID)},
                      **{f"false@{t}": int(r["false"][k]) for k, t in enumerate(GRID)},
                      **{f"wrong@{t}": int(r["wrong"][k]) for k, t in enumerate(GRID)}) for r in rows],
                ["sample", "mag", "n_own", "n_leave"] + [f"{x}@{t}" for x in ("own", "false", "wrong") for t in GRID])
    C.write_tsv(os.path.join(RESULTS, "support.tsv"), support, ("sample", "mag", "arm", "closest_db_ani", "band"))
    log(f"score: t_P {res['t_P']}, t_L {res['t_L']}; guards {guards}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("sets")
    p.add_argument("samples", nargs="*", choices=all_runs() + [[]], default=None)
    p.set_defaults(fn=cmd_sets)
    for nm, fn in (("labels", cmd_labels), ("extract", cmd_extract)):
        p = sp.add_parser(nm)
        p.add_argument("sample", choices=all_runs())
        p.set_defaults(fn=fn)
    for nm, fn in (("build", cmd_build), ("classify", cmd_classify)):
        p = sp.add_parser(nm)
        p.add_argument("sample", choices=all_runs())
        p.add_argument("arm", choices=("heldout", "leaveA", "leaveB", "null"))
        p.set_defaults(fn=fn)
    sp.add_parser("null-check").set_defaults(fn=cmd_null_check)
    sp.add_parser("score").set_defaults(fn=cmd_score)
    a = ap.parse_args()
    os.makedirs(WORK, exist_ok=True)
    os.makedirs(RESULTS, exist_ok=True)
    a.fn(a)
