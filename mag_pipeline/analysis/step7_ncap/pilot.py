"""Pilot of step 7's E1 alignment at minimap2 -N 1000 instead of -N 50 (Andrew 2026-12-10 ~12:30 AM CST: "i think
the 1000 cap should go to step 7 alignments as well, but perform a pilot test there to be certain").

Read-only on the pilot run R2A_B_H2O.v2 (its fragments/ is the -N 50 reference; nothing there is written). Output
under OUT on /mnt/hot.
  pilot.py map       minimap2 -x map-ont -c -N 1000 -p 0.5 -I 4G of v2's fragments/queries_e1.fa against the same
                     12,424 targets (fragments/e1/targets.tsv), as step 7's E1 does at -N 50
  pilot.py compare   fragments.select_e1 (FRAGMENT_KNOBS, refdb.lineage read-only: no lineage fetch) on both PAFs;
                     per-fragment outcome changes (resolved, tier, selected reference set = genome key), how many
                     fragments reached the -N 50 cap, and cost (wall, CPU, peak RSS)
"""
import collections, json, os, resource, sys, time

sys.path.insert(0, "/home/freiburger/Documents/prFBA")
from mag_pipeline import common as C, fragments as FR, fragsearch as F, refdb as RD  # noqa: E402

RUN = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2"
FD = os.path.join(RUN, "fragments")
OUT = "/mnt/hot/step7_ncap_pilot"
HERE = os.path.dirname(os.path.abspath(__file__))
EXTRA_N1000 = ("-c", "-N", "1000", "-p", "0.5")
assert tuple(F.PRODUCTION_MM_EXTRA) == ("-c", "-N", "50", "-p", "0.5")


def cmd_map():
    os.makedirs(OUT, exist_ok=True)
    tg = [r["path"] for r in C.read_tsv(os.path.join(FD, "e1", "targets.tsv"))]
    t0 = time.time()
    s = F.map_fragments(os.path.join(FD, "queries_e1.fa"), tg, os.path.join(OUT, "hits_n1000.paf.gz"),
                        preset=FR.E1_PRESET, threads=8, split_index="4G", extra=EXTRA_N1000,
                        tmp_dir=os.path.join(OUT, "tmp"))
    s["wall_s"] = round(time.time() - t0, 1)
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    s["children_cpu_s"] = round(ru.ru_utime + ru.ru_stime, 1)
    s["children_maxrss_gb"] = round(ru.ru_maxrss / 1048576, 2)
    C.write_json(os.path.join(OUT, "map_n1000.json"), s)
    print(json.dumps({k: s.get(k) for k in ("paf_lines", "seconds", "wall_s", "children_cpu_s", "children_maxrss_gb",
                                            "peak_child_rss_gb")}, indent=1))


def _paf_stats(paf):
    """{query: secondary rows} and the set of hit genomes of a PAF (cluster.py's cap: secondary rows >= cap)."""
    sec, genomes = collections.Counter(), set()
    with C.open_text(paf) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            genomes.add(f[5].split("|", 1)[0])
            if "tp:A:S" in f[12:]:
                sec[f[0]] += 1
    return sec, genomes


def cmd_compare():
    frags = {r["fragment"]: int(r["length"]) for r in C.read_tsv(os.path.join(FD, "pool.tsv"))
             if r["sampled"] == "1" and r["band"] == "e1"}
    knobs = FR.settings_knobs()
    pafs = {"n50": os.path.join(FD, "e1", "hits.paf.gz"), "n1000": os.path.join(OUT, "hits_n1000.paf.gz")}
    res, stats = {}, {}
    for tag, paf in pafs.items():
        t0 = time.time()
        res[tag] = FR.select_e1(paf, frags, knobs, lineage_fn=RD.lineage)
        stats[tag] = _paf_stats(paf)
        print(tag, "select_e1", round(time.time() - t0, 1), "s", flush=True)
    table = RD._lineage_table()
    missing = {t: {g for g in st[1] if g not in table} for t, st in stats.items()}
    capped = {f for f in frags if stats["n50"][0][f] >= 50}
    a, b = res["n50"], res["n1000"]

    def key(o):
        return tuple(sorted(str(x) for x in (o.get("selected") or [])))

    def resolved(o):
        return int(o.get("n_selected") or 0) > 0

    def kind(oa, ob):
        ra, rb = resolved(oa), resolved(ob)
        if ra != rb:
            return "gained_resolution" if rb else "lost_resolution"
        if not ra:
            return "unresolved_both"
        if key(oa) == key(ob):
            return "same" if oa.get("tier") == ob.get("tier") else "same_set_other_tier"
        return "other_set"

    strata = {"capped": collections.Counter(), "uncapped": collections.Counter()}
    ex = collections.defaultdict(list)
    changed, changed_missing = 0, 0
    for f in sorted(frags):
        k = kind(a[f], b[f])
        st = "capped" if f in capped else "uncapped"
        strata[st][k] += 1
        if k not in ("same", "unresolved_both"):
            changed += 1
            gs = set(key(a[f])) | set(key(b[f])) | {x["genome_id"] for x in b[f].get("top") or []}
            if gs & (missing["n50"] | missing["n1000"]):
                changed_missing += 1
            if len(ex[(st, k)]) < 4:
                ex[(st, k)].append({"fragment": f, "length": frags[f], "secondary_rows_n50": stats["n50"][0][f],
                                    "n50": [a[f].get("tier"), key(a[f])], "n1000": [b[f].get("tier"), key(b[f])]})
    n = len(frags)
    unc = strata["uncapped"]
    n_unc = sum(unc.values())
    control_same = (unc["same"] + unc["unresolved_both"]) / n_unc if n_unc else None
    tot = strata["capped"] + strata["uncapped"]
    crit = {"control_same_fraction": control_same, "control_ok": control_same is not None and control_same >= 0.995,
            "changed": changed, "changed_with_missing_lineage": changed_missing,
            "missing_ok": changed == 0 or changed_missing <= 0.05 * changed,
            "lost_minus_gained": tot["lost_resolution"] - tot["gained_resolution"],
            "resolution_ok": tot["lost_resolution"] - tot["gained_resolution"] <= 0.01 * n}
    out = {"n_e1_fragments": n, "n_capped_at_50": len(capped), "knobs": knobs,
           "strata": {k: dict(v) for k, v in strata.items()}, "criterion": crit,
           "examples": {f"{s_}:{k}": v for (s_, k), v in ex.items()},
           "paf": {t: {"queries_with_rows": len(set(stats[t][0]) | set()), "hit_genomes": len(stats[t][1]),
                       "missing_lineage_genomes": len(missing[t]),
                       "queries_ge_50_secondary": sum(1 for v in stats[t][0].values() if v >= 50)}
                   for t in stats},
           "resolved": {t: sum(resolved(o) for o in r.values()) for t, r in res.items()},
           "tiers": {t: dict(collections.Counter(o.get("tier") for o in r.values() if resolved(o))) for t, r in res.items()},
           "genome_keys": {t: len({key(o) for o in r.values() if resolved(o)}) for t, r in res.items()},
           "codes": {t: dict(collections.Counter(str(o.get("code")) for o in r.values()).most_common(15))
                     for t, r in res.items()},
           "map_n1000": C.read_json(os.path.join(OUT, "map_n1000.json")),
           "map_n50": {k: C.read_json(os.path.join(FD, "e1", "map.json")).get(k)
                       for k in ("seconds", "peak_child_rss_gb", "paf_lines")},
           "written": C.now_ct()}
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", "pilot_compare.json"), "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    print(json.dumps({k: out[k] for k in ("n_capped_at_50", "strata", "criterion", "resolved", "tiers", "paf")},
                     indent=1, default=str))


if __name__ == "__main__":
    {"map": cmd_map, "compare": cmd_compare}[sys.argv[1]]()
