"""Five-sample step-1 table at 95% identity: MAG-only vs MAG + exclusive same-species references."""
import json
with_refs = set(json.load(open("mags_with_refs_excl.json")))
pairs = {"CAN_1": ("s5_magonly_CAN_1.json", "s5_refs_CAN_1.json"), "CAN_2": ("ra95_magonly.json", "rx95_refs.json"),
         "CAN_3": ("s5_magonly_CAN_3.json", "s5_refs_CAN_3.json"), "CAN_4": ("s5_magonly_CAN_4.json", "s5_refs_CAN_4.json"),
         "CAN_5": ("s5_magonly_CAN_5.json", "s5_refs_CAN_5.json")}
rows = []
for s, (a, b) in pairs.items():
    mo, rf = json.load(open(a)), json.load(open(b))
    S = next(iter(mo["samples"])); N = mo["samples"][S]["total_reads"]
    c0 = {r["genome"]: r["read_count"] for r in mo["abundances"]}
    c1 = {r["genome"]: r["read_count"] for r in rf["abundances"]}
    g1 = {g["group"]: g["read_count"] for g in rf["group_abundances"]}
    w0 = sum(c0.get(m, 0) for m in with_refs); w1 = sum(g1.get(m, 0) for m in with_refs)
    o0 = sum(v for m, v in c0.items() if m not in with_refs); o1 = sum(c1.get(m, 0) for m in c0 if m not in with_refs)
    allm = set(c0) | set(g1); z0 = sum(c0.values()); z1 = sum(g1.get(m, c1.get(m, 0)) for m in allm)
    l1 = sum(abs(c0.get(m, 0) / z0 - g1.get(m, c1.get(m, 0)) / z1) for m in allm)
    rows.append({"sample": s, "reads": N, "mag_only_assigned": round(mo["samples"][S]["fraction_assigned"], 4),
                 "with_refs_assigned": round(rf["samples"][S]["fraction_assigned"], 4),
                 "gain_points": round(100 * (rf["samples"][S]["fraction_assigned"] - mo["samples"][S]["fraction_assigned"]), 2),
                 "mags_with_refs_x": round(w1 / w0, 3) if w0 else None, "other_mags_change": o1 - o0,
                 "other_mags_change_pct": round(100 * (o1 - o0) / o0, 2) if o0 else None, "L1_shift": round(l1, 3)})
json.dump(rows, open("step1_five_samples_95.json", "w"), indent=1)
print(f"{'sample':6} {'MAG-only':>9} {'+refs':>7} {'gain':>6} {'75 MAGs':>8} {'others':>8} {'L1':>6}")
for r in rows:
    print(f"{r['sample']:6} {r['mag_only_assigned']:9.4f} {r['with_refs_assigned']:7.4f} {r['gain_points']:6.2f} {r['mags_with_refs_x']:8.3f} {r['other_mags_change_pct']:7.2f}% {r['L1_shift']:6.3f}")
