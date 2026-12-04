#!/usr/bin/env python
"""Before/after numbers for the species-group runs (species_groups_nt_lca.sh): prints markdown tables and writes
out/species_groups_compare.json.  usage: species_groups_compare.py W   (W = work/nt_lca)"""
import csv, json, os, sys

W = sys.argv[1]
O = os.path.join(W, "out")
TRIO = ["CAN_5_bin.106", "CAN_2_bin.85", "CAN_4_bin.192"]
WATCH = TRIO + ["coasm_bin.365", "CAN_1_bin.210"]
THR = (0.95, 0.975, 0.985)
res = {}


def J(name):
    p = os.path.join(O, name)
    return json.load(open(p)) if os.path.exists(p) else None


def pct(x):
    return "–" if x is None else f"{100 * x:.1f}%"


def row_at(cal, t):
    return next(r for r in cal["identity_gate"] if r["t_species"] == t)


def pool(r, key):
    p = r.get(key)
    if not p or not p.get("n"):
        return None
    return dict(wrong_leaf=p["wrong_leaf"], right_leaf=p["right_leaf"], right_clade=p["right_clade"],
                wrong_clade=p["wrong_clade"], unclassified=p["unclassified"], n=p["n"])


def fmt(p):
    return "–" if p is None else f"{pct(p['wrong_leaf'])} / {pct(p['right_leaf'])} (n {p['n']:,})"


# ---------------------------------------------------------------- A. leave-out pools
print("## A. Leave-out pools: wrong_leaf / right_leaf (n)\n")
res["pools"] = {}
for D in ("mag", "ext"):
    cals = [("legacy calibration_%s.json (all, ungrouped)" % D, J(f"calibration_{D}.json"), [("all", "loo_pooled")]),
            ("recheck: new code, ungrouped DB", J(f"calibration_{D}_recheck.json"),
             [("all", "loo_pooled"), ("absent", "loo_pooled_absent"), ("present", "loo_pooled_present")]),
            ("grouped A+B", J(f"calibration_grp_{D}.json"),
             [("all", "loo_pooled"), ("absent", "loo_pooled_absent"), ("present", "loo_pooled_present"),
              ("set A", "loo_A"), ("set B", "loo_B")]),
            ("grouped A+B+C", J(f"calibration_grp_{D}_abc.json"),
             [("absent", "loo_pooled_absent"), ("present", "loo_pooled_present"), ("set C alone", "loo_C")])]
    print(f"### lane {D}\n")
    print("| run | pool | " + " | ".join(f"t_species {t}" for t in THR) + " |")
    print("|---|---|" + "---|" * len(THR))
    res["pools"][D] = {}
    for label, cal, keys in cals:
        if cal is None:
            continue
        for pname, key in keys:
            vals = [pool(row_at(cal, t), key) for t in THR]
            res["pools"][D][f"{label}|{pname}"] = {str(t): v for t, v in zip(THR, vals)}
            print(f"| {label} | {pname} | " + " | ".join(fmt(v) for v in vals) + " |")
    print()

# ---------------------------------------------------------------- B. chosen thresholds
print("## B. Chosen thresholds\n")
print("| lane | run | gate pool | target | identity t_species | its wrong_leaf (gate pool) | own right_leaf | "
      "deficit t_deficit | its wrong_leaf |")
print("|---|---|---|---|---|---|---|---|---|")
res["chosen"] = {}
for D in ("mag", "ext"):
    for label, name in (("legacy", f"calibration_{D}.json"), ("recheck", f"calibration_{D}_recheck.json"),
                        ("grouped A+B", f"calibration_grp_{D}.json"), ("grouped A+B+C", f"calibration_grp_{D}_abc.json")):
        cal = J(name)
        if cal is None:
            continue
        gp = cal.get("gate_pool", "all")
        for tg, e in cal["chosen"].items():
            i, d = e.get("identity"), e.get("deficit")
            wk = "loo_absent_wrong_leaf" if gp == "absent" else "loo_wrong_leaf"
            res["chosen"][f"{D}|{label}|{tg}"] = e
            print(f"| {D} | {label} | {gp} | {tg} | {i['t_species'] if i else '–'} | {pct(i[wk]) if i else '–'} | "
                  f"{pct(i['own_right_leaf']) if i else '–'} | {d['t_deficit'] if d else '–'} | {pct(d[wk]) if d else '–'} |")
        if label == "grouped A+B":
            # the legacy-comparable pick: same rule on the blended pool (species-present successes included)
            for tg in (0.05, 0.10):
                ok = [r for r in cal["identity_gate"] if r["loo_pooled"]["wrong_leaf"] <= tg]
                r = min(ok, key=lambda r: r["t_species"]) if ok else None
                res["chosen"][f"{D}|grouped A+B, all-pool rule|{tg}"] = r and r["t_species"]
                print(f"| {D} | grouped A+B (rule applied to the all pool) | all | {tg} | "
                      f"{r['t_species'] if r else '–'} | {pct(r['loo_pooled']['wrong_leaf']) if r else '–'} | "
                      f"{pct(r['own']['right_leaf']) if r else '–'} | | |")
print()

# ---------------------------------------------------------------- C. own reads (circular) at the leaf
print("## C. Own reads kept at the leaf (self-inclusion; truth leaf = the --db leaf)\n")
print("| lane | run | " + " | ".join(f"{t}" for t in THR) + " |")
print("|---|---|" + "---|" * len(THR))
for D in ("mag", "ext"):
    for label, name in (("legacy", f"calibration_{D}.json"), ("grouped", f"calibration_grp_{D}.json")):
        cal = J(name)
        print(f"| {D} | {label} | " + " | ".join(
            f"{pct(row_at(cal, t)['own']['right_leaf'])} (prec {row_at(cal, t)['own']['leaf_precision']})"
            for t in THR) + " |")
print()


# ---------------------------------------------------------------- D. per-sample leaf %
def summ(prefix):
    p = os.path.join(O, prefix + ".summary.json")
    return json.load(open(p)) if os.path.exists(p) else None


print("## D. Per-sample leaf credit (default knobs)\n")
print("| sample | lane | leaf reads before | after | leaf % before | after | change (points) | classified % before | after |")
print("|---|---|---|---|---|---|---|---|---|")
res["per_sample"] = {}
for s in ("CAN_1", "CAN_2", "CAN_3", "CAN_4", "CAN_5"):
    for D in ("mag", "ext"):
        old = summ(f"{D}_full" if s == "CAN_2" else f"{D}_{s}")
        new = summ(f"grp_{D}_full" if s == "CAN_2" else f"grp_{D}_{s}")
        res["per_sample"][f"{s}|{D}"] = dict(before=old["leaf_reads"], after=new["leaf_reads"], reads=new["reads"],
                                            pct_before=old["pct"]["leaf"], pct_after=new["pct"]["leaf"])
        print(f"| {s} | {D} | {old['leaf_reads']:,} | {new['leaf_reads']:,} | {old['pct']['leaf']:.2f}% | "
              f"{new['pct']['leaf']:.2f}% | +{new['pct']['leaf'] - old['pct']['leaf']:.2f} | "
              f"{old['pct']['classified']:.2f}% | {new['pct']['classified']:.2f}% |")
print()


# ---------------------------------------------------------------- E. .mags.tsv rows and the sum check
def mags(prefix):
    with open(os.path.join(O, prefix + ".mags.tsv")) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


print("## E. Competibacter trio rows in .mags.tsv (CAN_2 full run)\n")
for D in ("mag", "ext"):
    for label, prefix in (("before", f"{D}_full"), ("after", f"grp_{D}_full")):
        rows = {r["mag"]: r for r in mags(prefix)}
        cols = ["mag", "leaf_taxid", "nt_leaf", "nt_leaf_own", "nt_leaf_ref", "pct_leaf", "genus_node_reads", "in_db"]
        extra = [c for c in ("species_rep", "species_group_size", "species_group_in_db") if c in next(iter(rows.values()))]
        print(f"{D} lane, {label} (`out/{prefix}.mags.tsv`)\n")
        print("| " + " | ".join(cols + extra) + " |")
        print("|" + "---|" * len(cols + extra))
        for m in TRIO:
            print("| " + " | ".join(rows[m][c] for c in cols + extra) + " |")
        print(f"\ntrio nt_leaf sum: {sum(int(rows[m]['nt_leaf']) for m in TRIO):,}\n")

print("## F. Sum check: sum(nt_leaf over .mags.tsv rows) vs summary leaf_reads\n")
print("| run | rows | rows with nt_leaf > 0 | shared-leaf rows (group size > 1) | sum nt_leaf | summary leaf_reads | equal |")
print("|---|---|---|---|---|---|---|")
res["sum_check"] = {}
runs = sorted(f[:-len(".summary.json")] for f in os.listdir(O) if f.startswith("grp_") and f.endswith(".summary.json"))
old_runs = [r[4:] for r in runs if os.path.exists(os.path.join(O, r[4:] + ".mags.tsv"))]
for prefix in runs + old_runs:
    rows, s = mags(prefix), summ(prefix)
    tot = sum(int(r["nt_leaf"]) for r in rows)
    shared = sum(int(r.get("species_group_size") or 1) > 1 for r in rows)
    ok = tot == s["leaf_reads"]
    res["sum_check"][prefix] = dict(sum_nt_leaf=tot, leaf_reads=s["leaf_reads"], equal=ok, shared_rows=shared)
    print(f"| {prefix} | {len(rows)} | {sum(int(r['nt_leaf']) > 0 for r in rows)} | {shared} | {tot:,} | "
          f"{s['leaf_reads']:,} | {'yes' if ok else 'NO'} |")
print()

# ---------------------------------------------------------------- G. per left-out MAG
print("## G. Per left-out MAG: wrong_leaf / right_leaf at 0.95 and 0.985\n")
print("| lane | run | set | MAG | state | reads | 0.95 wrong / right | 0.985 wrong / right | top wrong leaf | top wrong genome |")
print("|---|---|---|---|---|---|---|---|---|---|")
res["per_mag"] = {}
for D in ("mag", "ext"):
    for label, name in (("ungrouped (recheck)", f"calibration_{D}_recheck.json"),
                        ("grouped A+B", f"calibration_grp_{D}.json"),
                        ("grouped A+B+C", f"calibration_grp_{D}_abc.json")):
        cal = J(name)
        if cal is None or "loo_species" not in cal:
            continue
        for tag, d in cal["loo_species"].items():
            for m, sp in d["mags"].items():
                if m not in WATCH:
                    continue
                oc = sp["outcomes"]
                a, b = oc.get("0.95", {}), oc.get("0.985", {})
                res["per_mag"][f"{D}|{label}|{tag}|{m}"] = sp
                tw, tgn = sp.get("top_wrong_leaf"), sp.get("top_wrong_genome")
                print(f"| {D} | {label} | {tag} | {m} | {sp['state']} | {sp['n_reads']:,} | "
                      f"{pct(a.get('wrong_leaf'))} / {pct(a.get('right_leaf'))} | "
                      f"{pct(b.get('wrong_leaf')) if b else '–'} / {pct(b.get('right_leaf')) if b else '–'} | "
                      f"{tw['name'] + ' ' + pct(tw['share']) if tw else '–'} | "
                      f"{tgn['name'] + ' ' + pct(tgn['share']) if tgn else '–'} |")
print()
for D in ("mag", "ext"):
    for name in (f"calibration_grp_{D}.json", f"calibration_grp_{D}_abc.json"):
        cal = J(name)
        if cal:
            res[f"{name}|meta"] = dict(gate_pool=cal["gate_pool"], loo=cal["loo"],
                                       present_reads=cal.get("loo_pooled_present_reads"),
                                       present_mags=cal.get("loo_present_mags"),
                                       truth_not_in_db=cal.get("truth_not_in_db"))
            print(f"{name}: gate_pool {cal['gate_pool']}, loo {cal['loo']}, present reads "
                  f"{cal.get('loo_pooled_present_reads')}, present MAGs "
                  f"{[(p['tag'], p['mag'], p['n_reads'], p['tested_absent']) for p in cal.get('loo_present_mags', [])]}")
json.dump(res, open(os.path.join(O, "species_groups_compare.json"), "w"), indent=1)
