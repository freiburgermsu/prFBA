"""Held-out contig test of step 6 (recruit.py; DESIGN 7 validation).

For every final HQ/MQ MAG (refine_summary keep_final = 1) that is a recruitment target, 10% of its
contigs >= 1 kb (at least one) are held out: ranked by zlib.crc32('<seed>:<original id>') and the
lowest taken. The held-out contigs leave the MAG's FASTA in the DB (the reduced MAGs also give the
composition/coverage reference) and are classified as unbinned contigs
('<sample>__unbinned|<original id>') with the production code path (recruit.recruit_contigs with
bins_dir = the reduced bins and query = the held-out contigs; nothing else differs: same leaf plan,
references, thresholds).

  recall     held-out contigs RECRUITED back to their source MAG / held-out contigs (and bp)
  precision  RECRUITED to the source MAG / all RECRUITED held-out contigs (and bp)
reported overall, by length band, by the MAG's reference class (grouped = an own reference
credits it; own_decoy = its own reference is a decoy; no_reference = abstained), per MAG, and the
statuses of the contigs not recruited. CLUSTER_CREDIT rows that include the source MAG are counted
apart (credited jointly, never added to a FASTA).

Optional leave-MAG-out control (--absent MAG[,MAG..] or --absent all): one DB per listed MAG
without that MAG and its grouped references (exclude_mags); every contig >= 1 kb of the MAG is
queried; any RECRUITED row is a false recruitment (the true MAG is absent), CLUSTER_CREDIT too.

Run (from prFBA/):
  ~/Documents/py_venv/bin/python -m mag_pipeline.validation.recruit_holdout.holdout \
      --run-dir RUN --work WORK [--frac 0.10 --seed 0 --threads 4] [--absent all]
"""
import argparse
import collections
import json
import math
import os
import shutil
import time
import zlib

from mag_pipeline import common as C
from mag_pipeline import recruit as RC
from mag_pipeline import runs as RU

HERE = os.path.dirname(os.path.abspath(__file__))
BY_COLUMNS = ("group", "key", "n", "bp", "recruited_correct", "recruited_wrong",
              "cluster_with_source", "recall", "recall_bp", "precision", "precision_bp",
              "statuses")


def crc_rank(seed, name):
    return zlib.crc32(f"{seed}:{name}".encode())


def select_holdout(contigs, frac=0.10, seed=0, min_len=1000):
    """Names (pipeline names) of the held-out contigs of one MAG: frac * n of its contigs >=
    min_len, rounded half up (at least 1 when any is eligible), lowest crc_rank of the original
    id."""
    elig = [(n, s) for n, s in contigs if len(s) >= min_len]
    if not elig:
        return []
    k = max(1, int(math.floor(frac * len(elig) + 0.5)))
    elig.sort(key=lambda r: (crc_rank(seed, C.split_contig_name(r[0])[1]), r[0]))
    return [n for n, _ in elig[:k]]


def eligible_mags(F):
    return sorted(m for m in F["mags"] if F["status"].get(m) != "IDENTITY_CONFLICT"
                  and str((F["summary"].get(m) or {}).get("keep_final")) in ("1", "True"))


def make_reduced_bins(F, mags, bins_out, frac, seed, min_len=1000):
    """Reduced FASTAs of the eligible MAGs (held-out contigs removed) and links of the others.
    Returns {mag: [(pipeline name, seq)] held out}."""
    if os.path.isdir(bins_out):
        shutil.rmtree(bins_out)
    os.makedirs(bins_out)
    held = {}
    contigs = RC.mag_contigs(F["bins"])
    for m in F["mags"]:
        if m not in mags:
            RU.carry_forward(F["bins"], bins_out, [m])
            continue
        out = set(select_holdout(contigs[m], frac, seed, min_len))
        held[m] = [(n, s) for n, s in contigs[m] if n in out]
        C.write_fasta(os.path.join(bins_out, f"{m}.fa"),
                      [(n, s) for n, s in contigs[m] if n not in out])
    return held


def _ratio(a, b):
    return round(a / b, 4) if b else None


def score(rows, truth, ref_class):
    """Metrics of held-out rows. truth: {pipeline query name: source MAG}."""
    groups = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in rows:
        src = truth[r["contig"]]
        L = int(r["length"])
        for g, key in (("overall", "all"), ("length_band", RC.length_band(L)),
                       ("ref_class", ref_class[src]), ("mag", src)):
            groups[g][key].append((r, src, L))
    table = []
    for g in ("overall", "length_band", "ref_class", "mag"):
        for key in sorted(groups[g]):
            items = groups[g][key]
            ok = [(r, L) for r, src, L in items if r["status"] == "RECRUITED" and r["mag"] == src]
            bad = [(r, L) for r, src, L in items if r["status"] == "RECRUITED" and r["mag"] != src]
            cl = [r for r, src, _ in items if r["status"] == "CLUSTER_CREDIT"
                  and src in r["mag"].split(";")]
            n, bp = len(items), sum(L for _, _, L in items)
            okbp, badbp = sum(L for _, L in ok), sum(L for _, L in bad)
            table.append({"group": g, "key": key, "n": n, "bp": bp,
                          "recruited_correct": len(ok), "recruited_wrong": len(bad),
                          "cluster_with_source": len(cl),
                          "recall": _ratio(len(ok), n), "recall_bp": _ratio(okbp, bp),
                          "precision": _ratio(len(ok), len(ok) + len(bad)),
                          "precision_bp": _ratio(okbp, okbp + badbp),
                          "statuses": dict(collections.Counter(r["status"] for r, _, _ in items))})
    return table


def check_work(work, run_dir):
    """The work directory may neither lie inside the run directory nor contain it (work/bins is
    deleted and rebuilt). Returns work."""
    w, r = os.path.realpath(work), os.path.realpath(run_dir)
    if w == r or w.startswith(r + os.sep) or r.startswith(w + os.sep):
        raise ValueError(f"work directory {work} must lie outside the run directory {run_dir} "
                         f"(and not contain it)")
    return work


def run_holdout(run_dir, work, *, frac=0.10, seed=0, threads=4, params=None, keep_db=True):
    """The held-out arm (module docstring). Writes work/{bins/, heldout.tsv, recruit/,
    holdout_metrics.tsv, holdout.json}; a run without eligible MAGs writes holdout.json with
    n_eligible 0 (and builds no DB). Returns the holdout.json dict."""
    t0 = time.time()
    work = os.path.abspath(work)
    C.check_writable(os.path.join(work, "holdout.json"))
    check_work(work, run_dir)
    params = RC.check_params(params)
    F = RC.load_final(run_dir)
    mags = eligible_mags(F)
    if not mags:
        res = {"stage": "recruit held-out contig test", "created": C.now_ct(),
               "run_dir": os.path.abspath(run_dir), "sample": F["sample"], "frac": frac,
               "seed": seed, "eligible_mags": [], "n_eligible": 0,
               "held_out": {"n": 0, "bp": 0}, "overall": None, "by_length_band": [],
               "by_ref_class": [], "by_mag": [], "wrong_recruitments": [],
               "note": "no final target MAG with keep_final = 1: nothing to hold out",
               "params": {**RC.DEFAULT_PARAMS, **params},
               "timings": {"holdout_total_s": round(time.time() - t0, 1)},
               "code": C.code_provenance(extra=(os.path.abspath(__file__),))}
        C.write_json(os.path.join(work, "holdout.json"), res)
        C.log(f"held-out: {F['sample']} has no eligible MAG (keep_final = 1); nothing held out",
              "holdout")
        return res
    bins = os.path.join(work, "bins")
    held = make_reduced_bins(F, mags, bins, frac, seed, (params or {}).get("min_len", 1000))
    ub = C.mag_id(F["sample"], C.UNBINNED)
    query, truth = [], {}
    for m in sorted(held):
        for n, s in held[m]:
            q = C.contig_name(ub, C.split_contig_name(n)[1])
            query.append((q, s))
            truth[q] = m
    C.write_tsv(os.path.join(work, "heldout.tsv"),
                [{"mag": truth[q], "contig": q, "length": len(s)} for q, s in query],
                ("mag", "contig", "length"))
    out = os.path.join(work, "recruit")
    summ = RC.recruit_contigs(run_dir, bins_dir=bins, out_dir=out, threads=threads,
                              params=params, query=query, write_bins=False)
    rows = C.read_tsv(os.path.join(out, "contig_assignments.tsv"))
    if {r["contig"] for r in rows} != set(truth):
        raise RuntimeError("assignment rows do not match the held-out contigs")
    ref_class = {m: v["ref_class"] for m, v in summ["per_mag"].items()}
    table = score(rows, truth, ref_class)
    C.write_tsv(os.path.join(work, "holdout_metrics.tsv"),
                [dict(r, statuses=json.dumps(r["statuses"], sort_keys=True)) for r in table],
                BY_COLUMNS)
    wrong = [dict(r, source=truth[r["contig"]]) for r in rows
             if r["status"] == "RECRUITED" and r["mag"] != truth[r["contig"]]]
    res = {"stage": "recruit held-out contig test", "created": C.now_ct(),
           "run_dir": os.path.abspath(run_dir), "sample": F["sample"], "frac": frac, "seed": seed,
           "eligible_mags": mags, "n_eligible": len(mags),
           "held_out": {"n": len(query), "bp": sum(len(s) for _, s in query)},
           "overall": next((r for r in table if r["group"] == "overall"), None),
           "by_length_band": [r for r in table if r["group"] == "length_band"],
           "by_ref_class": [r for r in table if r["group"] == "ref_class"],
           "by_mag": [dict(r, ref_class=ref_class[r["key"]]) for r in table
                      if r["group"] == "mag"],
           "wrong_recruitments": wrong, "plan": summ["plan"], "params": summ["params"],
           "timings": dict(summ["timings"], holdout_total_s=round(time.time() - t0, 1)),
           "code": C.code_provenance(extra=(os.path.abspath(__file__),))}
    C.write_json(os.path.join(work, "holdout.json"), res)
    if not keep_db:
        _drop_db(out)
    o = res["overall"] or {"n": 0, "recall": None, "recall_bp": None, "precision": None,
                           "statuses": {}}
    C.log(f"held-out: {o['n']} contigs from {len(mags)} MAGs; recall {o['recall']} "
          f"(bp {o['recall_bp']}), precision {o['precision']}; {o['statuses']}", "holdout")
    return res


def _drop_db(out):
    """Remove a finished DB's sequence and index (the key file first, so a rerun rebuilds)."""
    db = os.path.join(out, "db")
    for f in ["build_key.json", "db.fna"] + [x for x in os.listdir(db) if x.endswith(".mmi")]:
        if os.path.exists(os.path.join(db, f)):
            os.remove(os.path.join(db, f))


def run_absent(run_dir, work, mags, *, threads=4, params=None, keep_db=False):
    """Leave-MAG-out control: per MAG, a DB without it (and its grouped references); all of its
    contigs >= min_len queried. Returns and writes work/absent.json."""
    t0 = time.time()
    work = os.path.abspath(work)
    C.check_writable(os.path.join(work, "absent.json"))
    check_work(work, run_dir)
    params = RC.check_params(params)
    F = RC.load_final(run_dir)
    if mags == ["all"]:
        mags = eligible_mags(F)
    unknown = sorted(set(mags) - set(F["mags"]))
    if unknown:
        raise KeyError(f"--absent: not final MAGs of {F['sample']}: {unknown[:5]}")
    ub = C.mag_id(F["sample"], C.UNBINNED)
    contigs = RC.mag_contigs(F["bins"])
    min_len = (params or {}).get("min_len", 1000)
    res, tot, eff = {}, collections.Counter(), None
    for m in mags:
        q = [(C.contig_name(ub, C.split_contig_name(n)[1]), s) for n, s in contigs[m]
             if len(s) >= min_len]
        out = os.path.join(work, "absent", m)
        eff = RC.recruit_contigs(run_dir, out_dir=out, threads=threads, params=params, query=q,
                                 exclude_mags=[m], write_bins=False)["params"]
        rows = C.read_tsv(os.path.join(out, "contig_assignments.tsv"))
        st = collections.Counter(r["status"] for r in rows)
        rec = collections.Counter(r["mag"] for r in rows if r["status"] == "RECRUITED")
        res[m] = {"n": len(rows), "bp": sum(int(r["length"]) for r in rows),
                  "statuses": dict(st), "recruited_to": dict(rec),
                  "false_recruited": st.get("RECRUITED", 0),
                  "false_recruited_bp": sum(int(r["length"]) for r in rows
                                            if r["status"] == "RECRUITED"),
                  "cluster_credit": st.get("CLUSTER_CREDIT", 0)}
        tot.update(st)
        if not keep_db:
            _drop_db(out)
    n = sum(v["n"] for v in res.values())
    summ = {"stage": "recruit leave-MAG-out control", "created": C.now_ct(),
            "run_dir": os.path.abspath(run_dir), "sample": F["sample"], "mags": res,
            "total": {"n": n, "statuses": dict(tot),
                      "false_recruited": tot.get("RECRUITED", 0),
                      "false_recruited_rate": _ratio(tot.get("RECRUITED", 0), n)},
            "params": eff if mags else dict(params or {}),
            "timings": {"total_s": round(time.time() - t0, 1)},
            "code": C.code_provenance(extra=(os.path.abspath(__file__),))}
    C.write_json(os.path.join(work, "absent.json"), summ)
    C.log(f"leave-MAG-out: {n} contigs of {len(res)} MAGs; false RECRUITED "
          f"{tot.get('RECRUITED', 0)}; {dict(tot)}", "holdout")
    return summ


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--work", default=os.path.join(HERE, "work", "holdout"))
    ap.add_argument("--frac", type=float, default=0.10)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--param", action="append", metavar="KEY=VALUE")
    ap.add_argument("--absent", help="leave-MAG-out control: 'all' (every eligible MAG) or "
                                     "a comma list of MAG ids")
    ap.add_argument("--no-holdout", action="store_true")
    ap.add_argument("--keep-db", action="store_true",
                    help="keep the held-out DB (db.fna + asm20 index, ~0.9 GB per sample)")
    ap.add_argument("--keep-absent-db", action="store_true",
                    help="keep every leave-MAG-out DB (~0.9 GB per MAG; deleted by default)")
    a = ap.parse_args(argv)
    try:
        params = RC.parse_params(a.param)       # unknown keys refused, as recruit --param
    except ValueError as exc:
        raise SystemExit(str(exc))
    if not a.no_holdout:
        run_holdout(a.run_dir, a.work, frac=a.frac, seed=a.seed, threads=a.threads,
                    params=params, keep_db=a.keep_db)
    if a.absent:
        run_absent(a.run_dir, a.work, a.absent.split(","), threads=a.threads, params=params,
                   keep_db=a.keep_absent_db)


if __name__ == "__main__":
    main()
