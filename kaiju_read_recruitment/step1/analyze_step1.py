"""Step 1 read-abundance comparison: MAG-only vs MAG + same-species references
(genome_groups) vs leave-out (MAGs with references removed, references kept),
at a given CoverM identity. Writes step1_summary_<tag>.json."""
import json, sys
tag = sys.argv[1]
mo = json.load(open(f"{tag}_magonly.json")); rf = json.load(open(f"{tag}_refs.json")); lo = json.load(open(f"{tag}_loo.json"))
with_refs = set(json.load(open("mags_with_refs.json")))
S = "CAN_2_sub100k"; N = mo["samples"][S]["total_reads"]
c_mo = {r["genome"]: r["read_count"] for r in mo["abundances"]}
c_rf = {r["genome"]: r["read_count"] for r in rf["abundances"]}
g_rf = {g["group"]: g["read_count"] for g in rf["group_abundances"]}
g_lo = {g["group"]: g["read_count"] for g in lo["group_abundances"]}
wo = [m for m in c_mo if m not in with_refs]
mo_w = sum(c_mo.get(m, 0) for m in with_refs)
out = {
  "identity": tag, "total_reads": N,
  "assigned_frac": {"mag_only": mo["samples"][S]["fraction_assigned"], "mag_plus_refs": rf["samples"][S]["fraction_assigned"],
                    "loo_refs_only": lo["samples"][S]["fraction_assigned"]},
  "mags_with_refs": len(with_refs),
  "with_refs_reads": {"mag_only": mo_w, "mag_plus_refs_group": sum(g_rf.get(m, 0) for m in with_refs),
                      "loo_refs_only_group": sum(g_lo.get(m, 0) for m in with_refs)},
  "without_refs_reads": {"n_mags": len(wo), "mag_only": sum(c_mo[m] for m in wo),
                         "mag_plus_refs": sum(c_rf.get(m, 0) for m in wo),
                         "loo": sum(g_lo.get(m, 0) for m in wo)},
}
w = out["with_refs_reads"]; o = out["without_refs_reads"]
out["with_refs_gain_x"] = w["mag_plus_refs_group"] / w["mag_only"]
out["loo_recovery_x"] = w["loo_refs_only_group"] / w["mag_only"]
out["without_refs_change_mag_plus_refs"] = o["mag_plus_refs"] - o["mag_only"]
out["without_refs_change_loo"] = o["loo"] - o["mag_only"]
per = []
for m in with_refs:
    a, b, c = c_mo.get(m, 0), g_rf.get(m, 0), g_lo.get(m, 0)
    per.append({"mag": m, "mag_only": a, "mag_plus_refs": b, "refs_only_loo": c})
per.sort(key=lambda r: -r["mag_only"]); out["per_mag"] = per
# renormalised MAG shares: L1 shift between MAG-only and MAG+refs (groups)
allm = set(c_mo) | set(g_rf)
z0 = sum(c_mo.values()); z1 = sum(g_rf.get(m, c_rf.get(m, 0)) for m in allm)
out["L1_shift_renormalised"] = sum(abs(c_mo.get(m, 0) / z0 - g_rf.get(m, c_rf.get(m, 0)) / z1) for m in allm)
json.dump(out, open(f"step1_summary_{tag}.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "per_mag"}, indent=1))
for r in per[:12]: print("  ", r)
