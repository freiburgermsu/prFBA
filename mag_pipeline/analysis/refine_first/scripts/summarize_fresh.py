"""Tables of the fresh samples once scored (run any time; samples without all three _Q sets are reported as partial).
Per sample: raw bins >= 250 kb and serious candidates (CheckM2 completeness >= 50, contamination < 50) of production's
three sets and of the three seed-1 _Q sets, how many already meet the keep rule (completeness >= 50, contamination < 10,
GUNC pass), our CheckM2/GUNC of production's DAS picks against production's iteration-0 values, and wall times.
Writes multi/fresh_bins.tsv (one row per raw bin and per DAS pick), multi/fresh_summary.tsv, multi/fresh_timing.tsv,
multi/<S>/eval/score_check.tsv.  usage: summarize_fresh.py S..."""
import json, os, re, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../rebin_multi/scripts"))
from scores import scored_index

M = os.path.expanduser("~/magp_refine_first/multi")
PROD, Q = ["mb2500_prod", "mx1000_prod", "cc2500_prod"], ["mb1500_Q", "mx1000_Q", "cc1000_Q"]
allb, rows, tim = [], [], []
for S in sys.argv[1:]:
    P = f"{M}/{S}"
    x = scored_index(P)
    x.insert(0, "sample", S)
    x["set"] = np.where(x.kind == "das", "das_prod", np.where(x.source.isin(PROD), "prod", "Q"))
    assert set(x.source[x.kind == "raw"]) <= set(PROD + Q), sorted(set(x.source))
    x["serious"] = (x.completeness >= 50) & (x.contamination < 50)
    allb.append(x)
    info = json.load(open(f"{P}/prep_info.json"))
    r = dict(sample=S, complete=set(Q) <= set(x.source), mags=info["mags"]["n"], mags_keep_final=info["mags"]["keep_final"],
             Q_contigs=info["Q"]["n"], Q_mbp=round(info["Q"]["bp"] / 1e6, 1))
    for s in ("prod", "Q"):
        d = x[x.set == s]
        r.update({f"{s}_bins": len(d), f"{s}_no_checkm2": int(d.completeness.isna().sum()),
                  f"{s}_no_gunc": int(d.gunc_pass.isna().sum()), f"{s}_serious": int(d.serious.sum()),
                  f"{s}_serious_no_gunc": int((d.serious & d.gunc_pass.isna()).sum()),
                  f"{s}_serious_cont_ge10": int((d.serious & (d.contamination >= 10)).sum()),
                  f"{s}_serious_gunc_fail": int((d.serious & (d.gunc_pass == False)).sum()),
                  f"{s}_keep_now": int(d.keep.sum())})
        r[f"{s}_serious_by_set"] = ",".join(f"{k}:{v}" for k, v in d[d.serious].source.value_counts().items())
    r["unique_serious_hashes"] = x[x.serious & (x.kind == "raw")].hash.nunique()
    # our scores of production's picks against production's own (iteration 0)
    r0 = pd.read_csv(f"{P}/frozen/refine_summary.tsv", sep="\t", dtype={"mag": str}).set_index("mag")
    b = x[x.set == "das_prod"][["bin", "hash", "completeness", "contamination", "gunc_pass", "keep"]].copy()
    b["mag"] = S + "__" + b.bin
    for a, c in (("prod_comp", "checkm2_completeness_0"), ("prod_cont", "checkm2_contamination_0"), ("prod_keep", "keep_0")):
        b[a] = b.mag.map(r0[c])
    b["d_comp"], b["d_cont"] = b.completeness - b.prod_comp, b.contamination - b.prod_cont
    b["keep_equal"] = b.keep.astype(bool) == b.prod_keep.fillna(0).astype(int).astype(bool)
    b.to_csv(f"{P}/eval/score_check.tsv", sep="\t", index=False)
    r.update(picks=len(b), picks_matched=int(b.prod_comp.notna().sum()), max_abs_d_comp=round(b.d_comp.abs().max(), 2),
             max_abs_d_cont=round(b.d_cont.abs().max(), 2), keep_mismatch=int((~b.keep_equal).sum()))
    r["das_gate1"] = json.load(open(f"{P}/eval/das_validation.json"))["identical"]
    rows.append(r)
    for k, a in (("metabat2_1500", "mb_Q"), ("maxbin2_1000", "mx_Q"), ("concoct_1000", "cc_Q")):
        f = f"{P}/logs/{a}.time"
        if os.path.exists(f):
            t = dict(re.findall(r"(\w+)=([\d.]+)", open(f).read().splitlines()[-1]))
            tim.append((S, k, round(float(t["wall_s"]) / 60, 1), round((float(t["user_s"]) + float(t["sys_s"])) / 3600, 2),
                        round(float(t["maxrss_kb"]) / 1048576, 2)))
for f in ("fresh_score1.log", "fresh_score2.log", "fresh_score3.log"):
    p = os.path.expanduser(f"~/magp_refine_first/logs/{f}")
    if os.path.exists(p):
        for m in re.finditer(r"(\S+) (CheckM2|GUNC) scored (\d+) bins in (\d+)s", open(p).read()):
            tim.append((m[1], f"{m[2]} {m[3]} bins", round(int(m[4]) / 60, 1), np.nan, np.nan))
pd.concat(allb).to_csv(f"{M}/fresh_bins.tsv", sep="\t", index=False)
R = pd.DataFrame(rows); R.to_csv(f"{M}/fresh_summary.tsv", sep="\t", index=False)
T = pd.DataFrame(tim, columns=["sample", "step", "wall_min", "cpu_h", "maxrss_gb"]); T.to_csv(f"{M}/fresh_timing.tsv", sep="\t", index=False)
print(R.T.to_string()); print(T.to_string(index=False))
