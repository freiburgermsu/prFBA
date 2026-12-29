"""Step 3 (and 4) of the read-tie plan (PLAN.md): apply the read-tie rule to finished runs, from a frozen code snapshot.

Per run (4 at a time; sylph query has no GPU path, so this is CPU: 8 threads, ~11 GB peak each):
  0. refuse unless read_taxonomy.tsv, summary.json, contig_calls.tsv and profile_*.tsv equal the final manifest's
     (refine_first_merge/final_manifests_2026-12-29/<S>.tsv.gz), so the starting state is the recorded one;
  1. copy read_taxonomy.tsv, summary.json and contig_calls.tsv into clearinghouse/reads/pre_tiefix/ (checksummed);
  2. clearinghouse reads-query, then summarize (the snapshot's code);
  3. E3: profile_*.tsv unchanged, the (profile, seq_abundance, ani) multiset unchanged, a row changes genome only
     when sylph_pick names sylph's genome, every move named (expected: a novel rep with an r232 twin, to that twin);
     E4 (fast part; the full re-hash is after_manifests.sh): contig_calls.tsv equal to the manifest, summary.json
     equal outside the reads block and its times, the GTDB-only reads keys unchanged; E5: share moved.
One JSON per run in runs/<S>.json; a failed check stops new starts (STOP file) and the run keeps its backup.

Run (from anywhere):  ~/Documents/py_venv/bin/python rerun_runs.py --code <snapshot>/prFBA [--jobs 4] [S ...]
"""
import argparse
import collections
import concurrent.futures as cf
import gzip
import json
import os
import shutil
import sys
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
MP = os.path.abspath(os.path.join(HERE, "..", ".."))
RUNS = os.path.join(MP, "runs", "salterns_rf")
MAN = os.path.join(MP, "analysis", "refine_first_merge", "final_manifests_2026-12-29")
OUT = os.path.join(HERE, "runs")
STOP = os.path.join(HERE, "STOP")
LIST = os.path.join(RUNS, "queue_2026-12-28", "list.tsv")
BACKUP = ("reads/read_taxonomy.tsv", "summary.json", "contig_calls.tsv")
PROFILES = ("reads/profile_gtdb_r232.tsv", "reads/profile_joint.tsv")
CH = C = None


def load(code):
    global CH, C
    sys.path.insert(0, code)
    from mag_pipeline import clearinghouse as ch, common as c
    assert os.path.realpath(ch.__file__).startswith(os.path.realpath(code)), ch.__file__
    CH, C = ch, c


def manifest(sample, run_rel):
    """{path below the run folder: sha256} of the final manifest."""
    out = {}
    with gzip.open(os.path.join(os.environ.get("TIEFIX_MANIFEST_DIR", MAN), f"{sample}.tsv.gz"), "rt") as fh:
        next(fh)
        for line in fh:
            p, _size, sha, *_ = line.rstrip("\n").split("\t")
            out[p] = sha
    return out


def strip_times(o):
    if isinstance(o, dict):
        return {k: strip_times(v) for k, v in o.items() if k not in ("created", "mtime_ns")}
    if isinstance(o, list):
        return [strip_times(v) for v in o]
    return o


def diff_keys(a, b, path=""):
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in sorted(set(a) | set(b)):
            out += diff_keys(a.get(k), b.get(k), f"{path}.{k}" if path else k)
        return out
    return [] if a == b else [path]


def check(run_dir, cur):
    """E3, E4 (fast part) and E5 of one run from its pre_tiefix/ backup and the files now in place. cur: the
    manifest's sha256 of BACKUP + PROFILES. Rows are compared as multisets (a move can re-sort rows of equal
    abundance: the first version compared positions and stopped SF2_B_H2O on that, 2026-12-29 1:15 PM CST)."""
    ch = os.path.realpath(os.path.join(run_dir, "clearinghouse"))
    rd = os.path.join(ch, "reads")
    bk = os.path.join(rd, "pre_tiefix")
    for f in BACKUP:
        assert C.sha256_file(os.path.join(bk, os.path.basename(f))) == cur[f], f"backup {f} is not the manifest's"
    pre_rt = C.read_tsv(os.path.join(bk, "read_taxonomy.tsv"))
    pre_s = C.read_json(os.path.join(bk, "summary.json"))
    s = C.read_json(os.path.join(ch, "summary.json"))
    post_rt = C.read_tsv(os.path.join(rd, "read_taxonomy.tsv"))
    ties = C.read_tsv(os.path.join(rd, "ties.tsv"))
    twins = {r["genome_id"]: r for r in C.read_tsv(CH.TWIN_TABLE)}
    moves = []
    for t in ties:
        if t["kind"] != "moved":
            continue
        tw = twins.get(t["genome"], {})
        expected = (t["db"] == "novel_reps" and tw.get("r232_twin_status") == "r232_twin" and t["to_db"] == "gtdb_r232"
                    and t["to_genome"] == tw.get("r232_twin_genome"))
        moves.append(dict(profile=t["profile"], sylph_pick=f"{t['db']}:{t['genome']}",
                          credited=f"{t['to_db']}:{t['to_genome']}", seq_abundance=float(t["seq_abundance"]),
                          expected_kind=expected, twin_status=tw.get("r232_twin_status"),
                          to_twin_species_rep=t["to_genome"] == tw.get("r232_twin_species_rep")))
    cols = [c for c in post_rt[0] if c != "sylph_pick"] if post_rt else []
    row = lambda r: tuple(r[c] for c in cols)                                       # noqa: E731
    picked = [r for r in post_rt if r["sylph_pick"]]
    picked_keys = collections.Counter((r["profile"], r["sylph_pick"], r["seq_abundance"], r["ani"]) for r in picked)
    pre_moved = [r for r in pre_rt if (r["profile"], r["genome"], r["seq_abundance"], r["ani"]) in picked_keys]
    unmoved_equal = (collections.Counter(row(r) for r in pre_rt if r not in pre_moved)
                     == collections.Counter(row(r) for r in post_rt if not r["sylph_pick"]))
    ms = lambda rows: collections.Counter((r["profile"], r["seq_abundance"], r["ani"]) for r in rows)  # noqa: E731
    share = collections.defaultdict(float)
    for m in moves:
        share[m["profile"]] += m["seq_abundance"]
    tr = s["reads"]["joint"]["tie_rule"]
    e3 = dict(profiles_unchanged=all(C.sha256_file(os.path.join(ch, f)) == cur[f] for f in PROFILES),
              rows=len(post_rt), rows_before=len(pre_rt), multiset_unchanged=ms(pre_rt) == ms(post_rt),
              rows_with_sylph_pick=len(picked), moved_events=len(moves),
              every_pick_was_a_row_before=len(pre_moved) == len(picked) == sum(picked_keys.values()),
              every_other_row_unchanged=unmoved_equal,
              moves=moves, other_kind_of_move=[m for m in moves if not m["expected_kind"]],
              ties_kinds={f"{k[0]}:{k[1]}": v for k, v in
                          sorted(collections.Counter((t["profile"], t["kind"]) for t in ties).items())})
    e4 = dict(contig_calls_equal=C.sha256_file(os.path.join(ch, "contig_calls.tsv")) == cur["contig_calls.tsv"],
              summary_outside_reads_differs_at=diff_keys(strip_times({k: v for k, v in pre_s.items() if k != "reads"}),
                                                         strip_times({k: v for k, v in s.items() if k != "reads"})),
              gtdb_reads_keys_changed=[k for k in pre_s["reads"] if k != "joint" and pre_s["reads"][k] != s["reads"].get(k)],
              joint_differs_at=sorted({k.split(".")[0] if k.split(".")[0] in ("tie_rule", "top") else k
                                       for k in diff_keys(strip_times(pre_s["reads"]["joint"]),
                                                          strip_times(s["reads"]["joint"]))}))
    e5 = dict(joint_share_moved_pct=tr.get("share_moved_pct"), joint_rows_moved=tr.get("rows_moved"),
              share_moved_pct_by_profile={k: round(v, 4) for k, v in share.items()},
              above_1pct=any(v > 1.0 for v in share.values()))
    ok = bool(e3["profiles_unchanged"] and e3["multiset_unchanged"] and e3["rows"] == e3["rows_before"]
              and e3["every_pick_was_a_row_before"] and e3["every_other_row_unchanged"]
              and e3["rows_with_sylph_pick"] == e3["moved_events"]
              and e4["contig_calls_equal"] and not e4["summary_outside_reads_differs_at"]
              and not e4["gtdb_reads_keys_changed"] and tr.get("applied") is True)
    return dict(e3=e3, e4=e4, e5=e5, tie_rule={k: v for k, v in tr.items() if k != "moved"},
                query=C.read_json(os.path.join(rd, "query_joint.json")).get("loaded"), ok=ok, checked=C.now_ct())


def one(sample, run_dir, code, man_name):
    load(code)
    res = dict(sample=sample, run=os.path.relpath(run_dir, MP), code=os.path.relpath(code, MP), started=C.now_ct(),
               ok=False)
    try:
        if os.path.exists(STOP):
            res["skipped"] = "STOP"
            return res
        ch = os.path.realpath(os.path.join(run_dir, "clearinghouse"))
        rd = os.path.join(ch, "reads")
        man = manifest(man_name, run_dir)
        cur = {f: C.sha256_file(os.path.join(ch, f)) for f in BACKUP + PROFILES}
        want = {f: man.get(f"clearinghouse/{f}") for f in cur}
        if cur != want:
            raise RuntimeError(f"not the manifest's state: {[f for f in cur if cur[f] != want[f]]}")
        bk = os.path.join(rd, "pre_tiefix")
        if os.path.exists(bk):
            raise RuntimeError(f"{bk} exists")
        os.makedirs(bk)
        for f in BACKUP:
            dst = os.path.join(bk, os.path.basename(f))
            shutil.copy2(os.path.join(ch, f), dst)
            assert C.sha256_file(dst) == cur[f], dst
        CH.reads_query(run_dir, threads=8)
        CH.summarize(run_dir)
        res.update(check(run_dir, cur))
    except Exception as exc:                                              # noqa: BLE001
        res["error"] = f"{type(exc).__name__}: {exc}"
        res["traceback"] = traceback.format_exc()
    finally:
        res["finished"] = C.now_ct()
        C.write_json(os.path.join(OUT, f"{sample}.json"), res)
        if not res["ok"] and "skipped" not in res:
            open(STOP, "a").write(f"{sample}: {res.get('error') or 'a check failed'}\n")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--code", required=True, help="the snapshot's prFBA folder")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--run-dir", help="one run folder (step 4, SF2_C_D1: production's run) instead of the 38")
    ap.add_argument("--manifest", help="with --run-dir: the manifest's sample name (in $TIEFIX_MANIFEST_DIR, default "
                                         "the final manifests)")
    ap.add_argument("--recheck", action="store_true", help="only check(): runs already done (pre_tiefix/ in place)")
    ap.add_argument("samples", nargs="*")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    load(a.code)
    if a.run_dir:
        jobs = [(a.manifest, os.path.abspath(a.run_dir), a.manifest)]
    else:
        names = a.samples or [l.split("\t")[0] for l in open(LIST) if l.strip() and not l.startswith("#")]
        jobs = [(s, os.path.join(RUNS, f"{s}.rf_merged"), s) for s in names]
    if a.recheck:
        for s_, r_, m_ in jobs:
            p = os.path.join(OUT, f"{s_}.json")
            if not os.path.isdir(os.path.join(os.path.realpath(os.path.join(r_, "clearinghouse")), "reads", "pre_tiefix")):
                continue
            man = manifest(m_, r_)
            cur = {f: man.get(f"clearinghouse/{f}") for f in BACKUP + PROFILES}
            old = C.read_json(p) if os.path.isfile(p) else {}
            old.pop("error", None), old.pop("traceback", None)
            old.update(check(r_, cur))
            old.setdefault("rechecks", []).append(dict(at=old["checked"], ok=old["ok"]))
            C.write_json(p, old)
            C.log(f"recheck {s_}: ok={old['ok']} moved={old['e5']['share_moved_pct_by_profile']}", "tiefix")
        return
    todo = [j for j in jobs if not (os.path.isfile(os.path.join(OUT, f"{j[0]}.json"))
                                    and C.read_json(os.path.join(OUT, f"{j[0]}.json")).get("ok"))]
    C.log(f"{len(todo)} of {len(jobs)} runs to do, {a.jobs} at a time, code {a.code}", "tiefix")
    with cf.ProcessPoolExecutor(a.jobs) as ex:
        futs = {ex.submit(one, s, r, a.code, m): s for s, r, m in todo}
        for f in cf.as_completed(futs):
            r = f.result()
            C.log(f"{futs[f]}: ok={r['ok']} moved={(r.get('e5') or {}).get('share_moved_pct_by_profile')} "
                  f"{r.get('error') or r.get('skipped') or ''}", "tiefix")
    done = [C.read_json(os.path.join(OUT, f"{s}.json")) for s, _, _ in jobs if os.path.isfile(os.path.join(OUT, f"{s}.json"))]
    print(json.dumps(dict(runs=len(jobs), ok=sum(1 for d in done if d.get("ok")),
                          failed=[d["sample"] for d in done if not d.get("ok")]), indent=1))


if __name__ == "__main__":
    main()
