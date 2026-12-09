"""Re-import the salterns combined_031 runs' stored GPU read calls under the adopted read-credit tiers (README §11:
t_P 0.98, t_L 0.96; Andrew 2026-12-08 ~7:35 PM CST "yes adopt the .98/.96 threshold ratio"), one run at a time, and
check every acceptance condition of §11.

  reimport.py run S [S ...]     back up, gate-check, import from the code snapshot, gate-check, verify (stops at the
                                first run that fails)
  reimport.py verify S [S ...]  the checks alone, on a run already re-imported (its backup must exist)

Per run:
  * backup (never overwritten once made): recruit/read_assignments.parquet, summary.json, plan.json and
    reads/reads_all.done.json -> BACKUP/<S>/ (copy2: the done file's parquet stamp holds again after a restore);
  * the import is recruit.import_reads from the code snapshot SNAP, with refs.ensure_ref_contigs read-only (no fetch,
    no write in cache/ref_contigs; a reference without cached DNA must be one of plan.json's refs_without_dna);
  * pipeline.gate_check(run, 'cluster') must be ok / 'applied' before and after, and recruit/db/build_key.json's hash
    unchanged.
Checks (verify): row count and order; columns and parquet metadata; every old RECRUITED row P with the same MAG;
CLUSTER_CREDIT rows unchanged; mag_read_lca columns (identity, tier) unchanged; only LOW_IDENTITY -> RECRUITED
transitions, each to the MAG the old row already named; the credited rows equal credit_rule.call_table at t_L (and P
iff identity >= t_P); per-run counts equal results/ext/production_tiers.tsv; cluster.read_pool_ordinals = the old
pool minus the promoted pairs; plan.json and every summary.json section but 'reads' unchanged; the job's
mag_read_lca sha256 = the snapshot's.
"""
import argparse, csv, json, os, shutil, sys, time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SNAP = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/code_snapshots/read_tiers_2026-12-08/prFBA"
ROOT = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all"
BACKUP = "/mnt/hot/read_credit_tiers/reimport_backup"
OUT = os.path.join(HERE, "results", "reimport")
EXPECT = os.path.join(HERE, "results", "ext", "production_tiers.tsv")
RC_WANT = {"t_P": 0.98, "t_L": 0.96}
FILES = ("read_assignments.parquet", "summary.json", "plan.json", "reads/reads_all.done.json")

sys.path.insert(0, SNAP)
sys.path.insert(1, HERE)
from mag_pipeline import common as C, recruit as RC, refs as R, pipeline as PL, cluster as CL  # noqa: E402
import credit_rule as CR  # noqa: E402
import e0_emulation as E  # noqa: E402

for _m in (C, RC, R, PL, CL):
    assert os.path.realpath(_m.__file__).startswith(os.path.realpath(SNAP)) or \
        _m.__file__.startswith(SNAP), f"{_m.__name__} not from the snapshot: {_m.__file__}"
assert RC.DEFAULT_PARAMS["read_credit"] == RC_WANT, RC.DEFAULT_PARAMS["read_credit"]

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
            raise RuntimeError(f"reference {g}: no cached DNA and not one of plan.json's refs_without_dna")
    return out


R.ensure_ref_contigs = _ro_ensure_ref_contigs


def run_dir(S):
    return f"{ROOT}/{S}.combined_031"


def calls_prefix(S):
    p = E.raw_path(S)
    if not p:
        raise RuntimeError(f"{S}: no stored calls")
    return p[: -len(".reads.tsv.gz")]


def db_hash(S):
    return C.read_json(f"{run_dir(S)}/recruit/db/build_key.json")["hash"]


def gate(S):
    g = PL.gate_check(run_dir(S), "cluster")
    if not (g.get("ok") and g.get("state") == "applied"):
        raise RuntimeError(f"{S}: gate not applied: {g}")
    return g


def has_tiers(pq_path):
    import pyarrow.parquet as pq
    return "credit_tier" in pq.read_schema(pq_path).names


def backup(S):
    rec = f"{run_dir(S)}/recruit"
    bk = os.path.join(BACKUP, S)
    if os.path.exists(os.path.join(bk, "read_assignments.parquet")):
        if has_tiers(os.path.join(bk, "read_assignments.parquet")):
            raise RuntimeError(f"{bk}: the backup already has credit_tier (not the original)")
        return bk, False
    if has_tiers(os.path.join(rec, "read_assignments.parquet")):
        raise RuntimeError(f"{S}: no backup, but the run's table already has credit_tier")
    tmp = bk + ".tmp"
    shutil.rmtree(tmp, ignore_errors=True)
    for f in FILES:
        os.makedirs(os.path.dirname(os.path.join(tmp, f)), exist_ok=True)
        shutil.copy2(os.path.join(rec, f), os.path.join(tmp, f))
    os.replace(tmp, bk)
    return bk, True


def expected():
    with open(EXPECT) as fh:
        return {r["sample"]: r for r in csv.DictReader(fh, delimiter="\t")}


def verify(S, extra=None):
    import pyarrow.parquet as pq
    rec = f"{run_dir(S)}/recruit"
    bk = os.path.join(BACKUP, S)
    out, bad = {"sample": S, **(extra or {})}, []

    def chk(name, ok, detail=None):
        out.setdefault("checks", {})[name] = {"ok": bool(ok), **({"detail": detail} if detail is not None else {})}
        if not ok:
            bad.append(name)

    old = pq.read_table(os.path.join(bk, "read_assignments.parquet"))
    newp = os.path.join(rec, "read_assignments.parquet")
    new = pq.read_table(newp)
    chk("columns", tuple(new.column_names) == RC.READ_COLUMNS, new.column_names)
    meta = json.loads(pq.read_schema(newp).metadata[RC.PARQUET_META_KEY])
    chk("parquet_metadata_read_credit", meta.get("read_credit") == RC_WANT, meta.get("read_credit"))
    chk("row_count", old.num_rows == new.num_rows, [old.num_rows, new.num_rows])
    o_ord = old.column("read_ordinal").to_numpy()
    n_ord = new.column("read_ordinal").to_numpy()
    chk("row_order", np.array_equal(o_ord, n_ord))
    for c in ("identity", "tier"):
        chk(f"{c}_unchanged", old.column(c).equals(new.column(c)))
    o_st = np.asarray(old.column("status").to_pylist(), dtype=object)
    n_st = np.asarray(new.column("status").to_pylist(), dtype=object)
    o_mag = np.asarray(old.column("mag").to_pylist(), dtype=object)
    n_mag = np.asarray(new.column("mag").to_pylist(), dtype=object)
    n_ct = np.asarray(new.column("credit_tier").to_pylist(), dtype=object)
    ident = new.column("identity").to_numpy(zero_copy_only=False)

    was_rec = o_st == "RECRUITED"
    chk("old_recruited_are_P_same_mag", bool(np.all(n_st[was_rec] == "RECRUITED") and np.all(n_ct[was_rec] == "P")
                                              and np.all(n_mag[was_rec] == o_mag[was_rec])), int(was_rec.sum()))
    was_cc = o_st == "CLUSTER_CREDIT"
    chk("cluster_credit_unchanged", bool(np.all(n_st[was_cc] == "CLUSTER_CREDIT") and np.all(n_mag[was_cc] == o_mag[was_cc])
                                         and all(x is None for x in n_ct[was_cc])), int(was_cc.sum()))
    changed = o_st != n_st
    trans = {}
    for a, b in zip(o_st[changed], n_st[changed]):
        trans[f"{a}->{b}"] = trans.get(f"{a}->{b}", 0) + 1
    chk("only_low_identity_to_recruited", set(trans) <= {"LOW_IDENTITY->RECRUITED"}, trans)
    prom = changed
    chk("promoted_mag_is_old_best_leaf_mag", bool(np.all(n_mag[prom] == o_mag[prom])), int(prom.sum()))
    unchanged = ~changed
    chk("unchanged_rows_same_mag", bool(np.all(n_mag[unchanged] == o_mag[unchanged])))
    non_rec = n_st != "RECRUITED"
    chk("credit_tier_only_on_recruited", all(x is None for x in n_ct[non_rec]))

    # E0 rule at t_L, from the stored calls and the run's DB and plan
    leaf, mag_of_leaf = CR.leaf_maps(os.path.join(rec, "db"), os.path.join(rec, "plan.json"))
    co, ci, cm = CR.call_table(E.raw_path(S), leaf, mag_of_leaf)
    keep = ci >= RC_WANT["t_L"]
    want = dict(zip(co[keep].tolist(), zip(cm[keep].tolist(), np.where(ci[keep] >= RC_WANT["t_P"], "P", "L").tolist())))
    is_rec = n_st == "RECRUITED"
    got = dict(zip(n_ord[is_rec].tolist(), zip(n_mag[is_rec].tolist(), n_ct[is_rec].tolist())))
    diff = [o for o in set(want) | set(got) if want.get(o) != got.get(o)]
    chk("equals_credit_rule_call_table", not diff, {"n_rule": len(want), "n_table": len(got), "n_diff": len(diff),
                                                     "first_diff": sorted(diff)[:5]})
    isP, isL = is_rec & (n_ct == "P"), is_rec & (n_ct == "L")
    out["float32_identity_ranges"] = {"P_min": float(ident[isP].min()) if isP.any() else None,
                                      "L_min": float(ident[isL].min()) if isL.any() else None,
                                      "L_max": float(ident[isL].max()) if isL.any() else None}

    # per-run counts vs the analysis' production report
    ex = expected().get(S)
    nP, nL = int((n_ct == "P").sum()), int((n_ct == "L").sum())
    mP = len(set(n_mag[n_ct == "P"].tolist()))
    mL = len(set(n_mag[n_ct == "L"].tolist()))
    counts = {"P": nP, "L": nL, "p_mags": mP, "l_mags": mL, "recruited_0995": int(was_rec.sum())}
    chk("counts_equal_production_tiers_tsv", ex is not None and
        [int(ex["p_tier"]), int(ex["l_tier"]), int(ex["p_mags"]), int(ex["l_mags"]), int(ex["recruited_0995"])]
        == [nP, nL, mP, mL, counts["recruited_0995"]], {"table": counts, "expected": ex})
    out["counts"] = counts
    out["transitions"] = trans

    # step 8's pool
    oo, _, on, _ = CL.read_pool_ordinals(os.path.join(bk, "read_assignments.parquet"))
    no, ncounts, nn, ncred = CL.read_pool_ordinals(newp)
    want_pool = np.setdiff1d(oo, n_ord[prom])
    chk("pool_is_old_minus_promoted", np.array_equal(no, want_pool) and on == nn,
        {"old_pool": int(oo.size), "new_pool": int(no.size), "promoted": int(prom.sum())})
    out["pool"] = {"old": int(oo.size), "new": int(no.size), "credited": int(ncred)}

    # other files
    chk("plan_json_unchanged", C.read_json(os.path.join(bk, "plan.json")) == C.read_json(os.path.join(rec, "plan.json")))
    so, sn = C.read_json(os.path.join(bk, "summary.json")), C.read_json(os.path.join(rec, "summary.json"))
    chk("summary_other_sections_unchanged", {k: v for k, v in so.items() if k != "reads"} ==
        {k: v for k, v in sn.items() if k != "reads"}, sorted(set(so) ^ set(sn)))
    ct = sn["reads"].get("credit_tiers") or {}
    chk("summary_credit_tiers", ct.get("pairs") == {"P": nP, "L": nL} and ct.get("t_P") == 0.98 and
        ct.get("t_L") == 0.96, ct.get("pairs"))
    chk("summary_by_status_matches_table", sn["reads"]["by_status"] ==
        {k: int(v) for k, v in zip(*np.unique(n_st.astype(str), return_counts=True))}, sn["reads"]["by_status"])
    out["no_reference_mags"] = ct.get("no_reference_mags")
    done = C.read_json(os.path.join(rec, "reads", "reads_all.done.json"))
    chk("done_file_db_key", done["key"]["db"] == C.read_json(os.path.join(bk, "reads/reads_all.done.json"))["key"]["db"]
        and done["key"].get("read_credit") == RC_WANT)
    job = C.read_json(os.path.join(rec, "reads", "job", "job.json"))
    chk("mag_read_lca_sha256", job["mag_read_lca_sha256"] == C.sha256_file(RC.LCA_SCRIPT), job["mag_read_lca_sha256"])
    out["ok"] = not bad
    out["failed"] = bad
    return out


def write(S, res):
    os.makedirs(OUT, exist_ok=True)
    res["written"] = C.now_ct()
    with open(os.path.join(OUT, f"{S}.json"), "w") as fh:
        json.dump(res, fh, indent=1, sort_keys=True, default=str)


def run_one(S):
    t0 = time.time()
    rec = f"{run_dir(S)}/recruit"
    if has_tiers(os.path.join(rec, "read_assignments.parquet")):
        print(f"{S}: already re-imported; verifying only", flush=True)
        return verify(S, {"reimported": "earlier"})
    bk, made = backup(S)
    g0 = gate(S)
    h0 = db_hash(S)
    _NO_DNA.clear()
    _NO_DNA.update(C.read_json(os.path.join(rec, "plan.json")).get("refs_without_dna", []))
    calls = calls_prefix(S)
    print(f"{S}: backup {'made' if made else 'kept'} {bk}; gate {g0['state']}; db {h0[:12]}; import {calls}", flush=True)
    RC.import_reads(run_dir(S), calls)
    g1 = gate(S)
    h1 = db_hash(S)
    if h1 != h0:
        raise RuntimeError(f"{S}: DB hash changed {h0} -> {h1}")
    res = verify(S, {"calls": calls, "backup": bk, "gate_before": g0["state"], "gate_after": g1["state"],
                     "db_hash": h0, "import_seconds": round(time.time() - t0, 1)})
    return res


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "verify"])
    ap.add_argument("samples", nargs="+")
    a = ap.parse_args(argv)
    for S in a.samples:
        res = run_one(S) if a.cmd == "run" else verify(S, {"reimported": "verify only"})
        write(S, res)
        print(f"{S}: {'OK' if res['ok'] else 'FAILED ' + ','.join(res['failed'])} {res.get('counts')} "
              f"{res.get('transitions')} pool {res.get('pool')}", flush=True)
        if not res["ok"]:
            sys.exit(f"{S}: acceptance checks failed; stopping (backup in {BACKUP}/{S})")


if __name__ == "__main__":
    main()
