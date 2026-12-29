"""Gate E1 + E2 of the read-tie plan (PLAN.md, amendment 1), on scratch copies: nothing in a run folder is written.

E1: R2_restored_D_shore.rf_merged and .rf_splitcheck, each copied to scratch, get `reads-query` and `summarize`; then
    read_taxonomy.tsv is equal on every column but sylph_pick, reads.joint is equal apart from times, paths and
    tie_rule, tie_rule has the same rule / applied / rows and the same tie groups with the same canonical genomes, and
    ties.tsv differs only in how those groups split between moved / kept_canonical / canonical_present.
E2: the four FM rerun profiles (gate_R2D/ff_split_check/sylph_tie_rerun_FM/, two per sketch) replace profile_joint.tsv
    in a copy of their sketch's gated copy; summarize; read_taxonomy.tsv (no sylph_pick) equals that copy's.
Also on the copies (E3, E4 there): profile_*.tsv, contig_calls.tsv and summary.json outside the reads block equal the
run's; the (profile, seq_abundance, ani) multiset is unchanged; each move is checked against the twin table.
The runs' clearinghouse folders are hashed before and after: they must be unchanged.

Run (from prFBA/): ~/Documents/py_venv/bin/python mag_pipeline/analysis/read_tie_2026-12-29/gate.py
"""
import collections
import gzip
import hashlib
import json
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MP = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.dirname(MP))
from mag_pipeline import clearinghouse as CH  # noqa: E402
from mag_pipeline import common as C  # noqa: E402

RUNS = os.path.join(MP, "runs", "salterns_rf")
PAIR = ("R2_restored_D_shore.rf_merged", "R2_restored_D_shore.rf_splitcheck")
RERUNS = os.path.join(MP, "analysis", "refine_first_merge", "gate_R2D", "ff_split_check", "sylph_tie_rerun_FM")
SCR = "/mnt/hot/magp_tiegate_2026-12-29"
OUT = os.path.join(HERE, "gate")
TIE_KINDS = ("moved", "kept_canonical", "canonical_present")


def tree_sha(root):
    out = {}
    for d, _, fs in os.walk(root):
        for f in sorted(fs):
            p = os.path.join(d, f)
            h = hashlib.sha256()
            with open(p, "rb") as fh:
                for b in iter(lambda: fh.read(1 << 22), b""):
                    h.update(b)
            out[os.path.relpath(p, root)] = h.hexdigest()
    return out


def sha(p):
    return C.sha256_file(p) if os.path.isfile(p) else None


def rt(run):
    return C.read_tsv(os.path.join(run, "clearinghouse", "reads", "read_taxonomy.tsv"))


def no_pick(rows):
    return [{k: v for k, v in r.items() if k != "sylph_pick"} for r in rows]


def ties_norm(run):
    """ties.tsv with the arbitrary part removed: a tie-group event keeps profile, group, canonical and abundance."""
    out = collections.Counter()
    for t in C.read_tsv(os.path.join(run, "clearinghouse", "reads", "ties.tsv")):
        if t["kind"] in TIE_KINDS:
            out[(t["profile"], "tie_group", t["group"], t["to_db"], t["to_genome"], t["seq_abundance"])] += 1
        else:
            out[tuple(t[c] for c in CH.TIES_COLUMNS)] += 1
    return out


def tie_groups(run):
    return sorted({(t["profile"], t["group"], t["to_db"], t["to_genome"])
                   for t in C.read_tsv(os.path.join(run, "clearinghouse", "reads", "ties.tsv")) if t["kind"] in TIE_KINDS})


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


def multiset(rows):
    return collections.Counter((r["profile"], r["seq_abundance"], r["ani"]) for r in rows)


def main():
    if os.path.exists(SCR):
        sys.exit(f"{SCR} exists: remove it first")
    os.makedirs(OUT, exist_ok=True)
    src = {n: os.path.realpath(os.path.join(RUNS, n, "clearinghouse")) for n in PAIR}
    before = {n: tree_sha(p) for n, p in src.items()}
    twins = {r["genome_id"]: r for r in C.read_tsv(CH.TWIN_TABLE)}
    res = dict(created=C.now_ct(), code=dict(clearinghouse_sha256=C.sha256_file(CH.__file__)),
               runs={}, e1={}, e2={}, checks={})
    copies = {}
    for n in PAIR:
        run = os.path.join(SCR, n)
        shutil.copytree(src[n], os.path.join(run, "clearinghouse"), symlinks=True)
        links = [d for d, ds, fs in os.walk(run) for x in ds + fs if os.path.islink(os.path.join(d, x))]
        assert not links, links
        pre_rt = rt(run)
        pre_summary = C.read_json(os.path.join(run, "clearinghouse", "summary.json"))
        q = CH.reads_query(run, threads=8)
        CH.summarize(run)
        post_rt = rt(run)
        s = C.read_json(os.path.join(run, "clearinghouse", "summary.json"))
        rd = os.path.join(run, "clearinghouse", "reads")
        moves = []
        for t in C.read_tsv(os.path.join(rd, "ties.tsv")):
            if t["kind"] == "moved":
                tw = twins.get(t["genome"], {})
                moves.append(dict(profile=t["profile"], sylph_pick=f"{t['db']}:{t['genome']}",
                                  credited=f"{t['to_db']}:{t['to_genome']}", seq_abundance=t["seq_abundance"],
                                  pick_r232_twin_status=tw.get("r232_twin_status"),
                                  credited_is_twin_genome=t["to_genome"] == tw.get("r232_twin_genome"),
                                  credited_is_twin_species_rep=t["to_genome"] == tw.get("r232_twin_species_rep")))
        kinds = collections.Counter((t["profile"], t["kind"]) for t in C.read_tsv(os.path.join(rd, "ties.tsv")))
        res["runs"][n] = dict(
            query=os.path.relpath(q, SCR), query_rows=sum(1 for _ in open(q)) - 1,
            query_json={k: v for k, v in C.read_json(os.path.join(rd, "query_joint.json")).items()
                        if k in ("databases", "loaded", "sylph", "threads")},
            tie_rule=s["reads"]["joint"]["tie_rule"], ties_kinds={f"{p}:{k}": v for (p, k), v in sorted(kinds.items())},
            moves=moves,
            e3_profiles_equal={f: sha(os.path.join(rd, f)) == sha(os.path.join(src[n], "reads", f))
                               for f in ("profile_gtdb_r232.tsv", "profile_joint.tsv")},
            e3_multiset_equal=multiset(pre_rt) == multiset(post_rt),
            e3_rows_changed=sum(1 for a, b in zip(pre_rt, post_rt) if (a["db"], a["genome"]) != (b["db"], b["genome"])),
            e3_rows=len(post_rt), e3_rows_before=len(pre_rt),
            e4_contig_calls_equal=sha(os.path.join(run, "clearinghouse", "contig_calls.tsv")) == sha(
                os.path.join(src[n], "contig_calls.tsv")),
            e4_summary_outside_reads=diff_keys(strip_times({k: v for k, v in pre_summary.items() if k != "reads"}),
                                               strip_times({k: v for k, v in s.items() if k != "reads"})),
            reads_gtdb_keys_changed=[k for k in pre_summary["reads"] if k not in ("joint",)
                                     and pre_summary["reads"][k] != s["reads"][k]],
            joint_keys_changed=diff_keys(strip_times(pre_summary["reads"]["joint"]), strip_times(s["reads"]["joint"])))
        copies[n] = dict(run=run, pre_rt=pre_rt, post_rt=post_rt, summary=s)
    a, b = (copies[n] for n in PAIR)
    ja, jb = a["summary"]["reads"]["joint"], b["summary"]["reads"]["joint"]
    pre_diff = sum(1 for x, y in zip(a["pre_rt"], b["pre_rt"]) if x != y) + abs(len(a["pre_rt"]) - len(b["pre_rt"]))
    e1 = dict(
        lane_read_taxonomy_rows_differing=pre_diff,
        read_taxonomy_equal_without_sylph_pick=no_pick(a["post_rt"]) == no_pick(b["post_rt"]),
        read_taxonomy_rows_differing_without_sylph_pick=sum(1 for x, y in zip(no_pick(a["post_rt"]), no_pick(b["post_rt"]))
                                                            if x != y),
        joint_differs_at=[k for k in diff_keys(strip_times(ja), strip_times(jb))],
        tie_rule_same_rule_applied_rows=all(ja["tie_rule"][k] == jb["tie_rule"][k] for k in ("rule", "applied", "rows")),
        tie_groups_equal=tie_groups(a["run"]) == tie_groups(b["run"]),
        tie_groups=[list(g) for g in tie_groups(a["run"])],
        ties_equal_but_the_split=ties_norm(a["run"]) == ties_norm(b["run"]))
    allowed = ("tie_rule", "profile_json")
    e1["joint_differs_outside_tie_rule_and_profile_json"] = [k for k in e1["joint_differs_at"]
                                                            if k.split(".")[0] not in allowed]
    e1["profile_json_differs_at"] = [k for k in e1["joint_differs_at"] if k.startswith("profile_json")]
    ex = {n: C.read_json(os.path.join(src[n], "export.json")) for n in PAIR}
    e1["same_no_hit_pairs"] = ex[PAIR[0]]["reads_sha256"] == ex[PAIR[1]]["reads_sha256"]
    e1["PASS"] = bool(e1["read_taxonomy_equal_without_sylph_pick"] and not e1["joint_differs_outside_tie_rule_and_profile_json"]
                      and all(k.startswith(("profile_json.sketch", "profile_json.created")) for k in e1["profile_json_differs_at"])
                      and e1["tie_rule_same_rule_applied_rows"] and e1["tie_groups_equal"] and e1["ties_equal_but_the_split"])
    res["e1"] = e1
    # E2
    e2 = {}
    for f in sorted(os.listdir(RERUNS)):
        if not f.endswith(".tsv.gz"):
            continue
        k = f[:-len(".tsv.gz")]
        base = copies[PAIR[0] if k.startswith("rf_merged") else PAIR[1]]
        run = os.path.join(SCR, f"e2_{k}")
        shutil.copytree(os.path.join(base["run"], "clearinghouse"), os.path.join(run, "clearinghouse"), symlinks=True,
                        ignore=shutil.ignore_patterns("nohit_*.fa.gz"))
        prof = os.path.join(run, "clearinghouse", "reads", "profile_joint.tsv")
        lane = C.read_tsv(prof)
        with gzip.open(os.path.join(RERUNS, f), "rt") as fh, open(prof, "w") as out:
            shutil.copyfileobj(fh, out)
        rer = C.read_tsv(prof)
        raw_diff = sorted(set(CH.sylph_genome(r["Genome_file"]) for r in rer) ^ set(CH.sylph_genome(r["Genome_file"])
                                                                                     for r in lane))
        CH.summarize(run)
        got = rt(run)
        e2[k] = dict(sketch_run=os.path.basename(base["run"]), raw_genomes_differing_from_lane=[list(x) for x in raw_diff],
                     canonical_equal=no_pick(got) == no_pick(base["post_rt"]),
                     rows_differing=sum(1 for x, y in zip(no_pick(got), no_pick(base["post_rt"])) if x != y),
                     tie_rule=C.read_json(os.path.join(run, "clearinghouse", "summary.json"))["reads"]["joint"]["tie_rule"])
    res["e2"] = dict(reruns=e2, PASS=bool(e2) and len(e2) == 4 and all(v["canonical_equal"] for v in e2.values()))
    after = {n: tree_sha(p) for n, p in src.items()}
    res["checks"]["runs_unchanged"] = after == before
    res["checks"]["files_hashed"] = {n: len(v) for n, v in before.items()}
    C.write_json(os.path.join(OUT, "gate.json"), res)
    print(json.dumps(dict(E1=e1["PASS"], E2=res["e2"]["PASS"], runs_unchanged=res["checks"]["runs_unchanged"]), indent=1))


if __name__ == "__main__":
    main()
