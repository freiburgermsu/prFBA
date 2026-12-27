"""skeptic1 step 1: archaeal delta, changed cells, classes, R3 decomposition from parquet + stage-1 files."""
import gzip, json, os, sys
from collections import Counter, defaultdict
import pandas as pd, numpy as np
B = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2")
OUT = os.path.join(B, "verify", "skeptic1")
df = pd.read_parquet(os.path.join(B, "out", "cells_joined_d100.parquet"))
sel = {}
md5fold = {}
for f in range(5):
    d = json.load(gzip.open(os.path.join(B, "sel", "d100", f"f{f}.json.gz")))
    for m, q in d["queries"].items():
        assert m not in md5fold, ("md5 in two folds", m)
        md5fold[m] = f
        sel[m] = q
print("stage1 queries", len(sel))
assert (df.md5.map(md5fold) == df.fold).all()
res = {}
# flags from stage-1 joined per cell
s = df.md5.map(sel)
df["s_abst_b"] = s.map(lambda q: q["abst_before"]); df["s_abst_a"] = s.map(lambda q: q["abst_after"])
df["s_r1drop"] = s.map(lambda q: q["rank1_dropped"]); df["s_dec"] = s.map(lambda q: f'{q["decision"]}:{q["domain"]}')
df["s_dom"] = s.map(lambda q: q["domain"]); df["s_r1gid"] = s.map(lambda q: q["rank1_gid"]); df["s_r1dom"] = s.map(lambda q: q["rank1_domain"])
df["s_reps_b"] = s.map(lambda q: tuple(q["reps_before"])); df["s_reps_a"] = s.map(lambda q: tuple(q["reps_after"]))
df["s_nbch"] = s.map(lambda q: q["nb_changed"]); df["s_sp"] = s.map(lambda q: f'{q["species_bacteria"]}/{q["species_archaea"]}')
df["s_bi_b"] = s.map(lambda q: q["bi_before"]); df["s_bi_a"] = s.map(lambda q: q["bi_after"])
df["s_tier_b"] = s.map(lambda q: q["tier_before"]); df["s_tier_a"] = s.map(lambda q: q["tier_after"])
df["s_hd"] = s.map(lambda q: q["hits_dropped"])
df["s_repdom_b"] = s.map(lambda q: tuple(q["rep_domains_before"])); df["s_repdom_a"] = s.map(lambda q: tuple(q["rep_domains_after"]))
flagchk = {
 "answered_w==not abst_before": int((df.answered_w == ~df.s_abst_b).sum()),
 "answered_f==not abst_after": int((df.answered_f == ~df.s_abst_a).sum()),
 "rank1_dropped": int((df.rank1_dropped == df.s_r1drop).sum()),
 "rank1_domain": int((df.rank1_domain == df.s_r1dom).sum()),
 "reps_changed": int((df.reps_changed == (df.s_reps_b != df.s_reps_a)).sum()),
 "nb_changed": int((df.nb_changed == df.s_nbch).sum()),
 "n": len(df)}
res["flag_agreement_cells"] = flagchk
print(flagchk)
arms = ["pgfam", "role", "cvmap"]
meas = [c[:-2] for c in df.columns if c.startswith("f1_") and c.endswith("_w")]
for mcol in meas:
    df["d_" + mcol[3:]] = df[mcol + "_f"] - df[mcol + "_w"]
A = df[df.domain == "Archaea"].copy()
N = len(A)
res["n_archaea_cells"] = N
res["archaea_pop_delta"] = {a: float(A[f"d_ecf_{a}"].sum() / N) for a in arms}
res["archaea_pop_delta_mean"] = {a: float(A[f"d_ecf_{a}"].mean()) for a in arms}
res["bacteria_pop_delta"] = {a: float(df[df.domain == "Bacteria"][f"d_ecf_{a}"].mean()) for a in arms}
res["all_pop_delta"] = {a: float(df[f"d_ecf_{a}"].mean()) for a in arms}
ch = A[A.changed]
res["archaea_changed_cells"] = int(len(ch))
# changed definition check
chk = (A.reps_changed | A.nb_changed | A.abst_changed)
res["changed_eq_reps_or_nb_or_abst"] = bool((chk == A.changed).all())
unch = A[~A.changed]
dcols = [c for c in df.columns if c.startswith("d_")]
res["unchanged_archaea_all_measures_zero"] = bool((unch[dcols].abs().max().max() == 0))
res["unchanged_archaea_max_abs"] = float(unch[dcols].abs().max().max())
fall2 = ch[(ch.d_ecf_pgfam < 0) | (ch.d_ecf_role < 0)]
fall3 = ch[(ch.d_ecf_pgfam < 0) | (ch.d_ecf_role < 0) | (ch.d_ecf_cvmap < 0)]
res["changed_falling_any_of_pgfam_role"] = int(len(fall2))
res["changed_falling_any_of_3"] = int(len(fall3))
res["changed_pgfam_up_down"] = [int((ch.d_ecf_pgfam > 0).sum()), int((ch.d_ecf_pgfam < 0).sum())]
res["changed_role_up_down"] = [int((ch.d_ecf_role > 0).sum()), int((ch.d_ecf_role < 0).sum())]
res["changed_cvmap_up_down"] = [int((ch.d_ecf_cvmap > 0).sum()), int((ch.d_ecf_cvmap < 0).sum())]
# classes
ci = ch[(ch.s_dom == "Archaea") & ch.s_r1drop & ~ch.s_abst_b & ch.s_abst_a]
cii = ch[(ch.s_dom == "Bacteria") & ch.s_r1drop & (ch.s_r1dom == "Archaea") & ~ch.s_abst_b & ~ch.s_abst_a]
ciii = ch.drop(ci.index).drop(cii.index)
res["class_sizes"] = {"i": len(ci), "ii": len(cii), "iii": len(ciii)}
res["iii_reps_equal_all"] = bool((ciii.s_reps_b == ciii.s_reps_a).all())
res["iii_abst_unchanged_all"] = bool((ciii.s_abst_b == ciii.s_abst_a).all())
res["iii_decisions"] = dict(Counter(ciii.s_dec))
res["iii_r1drop"] = int(ciii.s_r1drop.sum())
res["iii_answered_both"] = int((~ciii.s_abst_b & ~ciii.s_abst_a).sum())
res["iii_wrong_rep_w_f"] = [int(ciii.wrong_rep_w.sum()), int(ciii.wrong_rep_f.sum())]
for nm, c in (("i", ci), ("ii", cii), ("iii", ciii)):
    res[f"class_{nm}_contrib"] = {a: float(c[f"d_ecf_{a}"].sum() / N) for a in arms}
    res[f"class_{nm}_sum"] = {a: float(c[f"d_ecf_{a}"].sum()) for a in arms}
    res[f"class_{nm}_share_of_archaea_delta"] = {a: float(c[f"d_ecf_{a}"].sum() / A[f"d_ecf_{a}"].sum()) for a in arms}
    res[f"class_{nm}_n_queries"] = int(c.md5.nunique())
    res[f"class_{nm}_n_src"] = int(c.src.nunique())
res["classes_sum"] = {a: float((ci[f"d_ecf_{a}"].sum() + cii[f"d_ecf_{a}"].sum() + ciii[f"d_ecf_{a}"].sum()) / N) for a in arms}
cols = ["md5", "fold", "src", "region", "group_id", "s_dec", "s_sp", "s_hd", "s_r1gid", "s_r1dom", "rank1_identity", "s_bi_b", "s_bi_a", "s_tier_b", "s_tier_a",
        "s_reps_b", "s_reps_a", "s_repdom_b", "s_repdom_a", "f1_ecf_pgfam_w", "f1_ecf_pgfam_f", "d_ecf_pgfam", "d_ecf_role", "d_ecf_cvmap", "wrong_rep_w", "wrong_rep_f"]
def rows(c):
    out = []
    for _, r in c[cols].iterrows():
        out.append({k: (list(v) if isinstance(v, tuple) else (v.item() if hasattr(v, "item") else v)) for k, v in r.items()})
    return out
res["class_i_rows"] = rows(ci)
res["class_ii_rows"] = rows(cii)
res["class_iii_rows"] = rows(ciii)
# R3 archaea decomposition (cells)
res["wrong_rep_w_archaea"] = int(A.wrong_rep_w.sum()); res["wrong_rep_f_archaea"] = int(A.wrong_rep_f.sum())
wb = A[A.wrong_rep_w & A.wrong_rep_f]; wo = A[A.wrong_rep_w & ~A.wrong_rep_f]; wn = A[~A.wrong_rep_w & A.wrong_rep_f]
res["archaea_wrong_both"] = int(len(wb)); res["archaea_wrong_only_without"] = int(len(wo)); res["archaea_wrong_only_with"] = int(len(wn))
res["wrong_only_without_in_class_i"] = int(wo.index.isin(ci.index).sum()); res["wrong_only_with_in_class_ii"] = int(wn.index.isin(cii.index).sum())
res["wrong_only_without_answered_after"] = int(wo.answered_f.sum())
res["wrong_both_in_class_iii"] = int(wb.index.isin(ciii.index).sum())
res["wrong_both_n_queries"] = int(wb.md5.nunique()); res["wrong_both_n_src"] = int(wb.src.nunique())
res["wrong_both_decisions"] = dict(Counter(wb.s_dec))
sa = wb.md5.map(lambda m: sel[m]["species_archaea"])
res["wrong_both_species_archaea_mean_max"] = [float(sa.mean()), int(sa.max())]
res["wrong_both_mean_pgfam_w"] = float(wb.f1_ecf_pgfam_w.mean())
res["wrong_both_src_counts"] = dict(Counter(wb.src))
res["wrong_both_md5s"] = sorted(set(wb.md5))
# check also: wrong_rep defined as rep domain != truth domain
def wrong(repdoms, truth):
    return len(repdoms) > 0 and any(d != truth for d in repdoms)
def wrong_all(repdoms, truth):
    return len(repdoms) > 0 and all(d != truth for d in repdoms)
res["wrong_rep_w_eq_any"] = int(sum(wrong(r.s_repdom_b, r.domain) == r.wrong_rep_w for r in A.itertuples()))
res["wrong_rep_w_eq_all"] = int(sum(wrong_all(r.s_repdom_b, r.domain) == r.wrong_rep_w for r in A.itertuples()))
# corrections and harms, by rank1 gid; query unit (md5, truth domain) and cell unit
for dom in ("Archaea", "Bacteria"):
    D = df[df.domain == dom]
    cor = D[D.correction]; har = D[D.harm]
    qc = cor.drop_duplicates("md5"); qh = har.drop_duplicates("md5")
    res[f"{dom}_corrections_cells_queries"] = [int(len(cor)), int(len(qc))]
    res[f"{dom}_harms_cells_queries"] = [int(len(har)), int(len(qh))]
    if dom == "Archaea":
        res["A_corr_by_r1gid"] = dict(Counter(qc.s_r1gid)); res["A_harm_by_r1gid"] = dict(Counter(qh.s_r1gid))
        res["A_corr_states"] = dict(Counter(zip(qc.s_abst_b.map(lambda x: "abst" if x else "ans"), qc.s_abst_a.map(lambda x: "abst" if x else "ans"))).items()) and {f"{k[0]}->{k[1]}": v for k, v in Counter(zip(qc.s_abst_b.map(lambda x: "abst" if x else "ans"), qc.s_abst_a.map(lambda x: "abst" if x else "ans"))).items()}
        res["A_harm_states"] = {f"{k[0]}->{k[1]}": v for k, v in Counter(zip(qh.s_abst_b.map(lambda x: "abst" if x else "ans"), qh.s_abst_a.map(lambda x: "abst" if x else "ans"))).items()}
        res["A_corr_rows"] = rows(qc); res["A_harm_rows"] = rows(qh)
        # check definition: correction = rank1 dropped and rank1 domain != truth
        res["A_corr_def_check"] = int(((D.s_r1drop & (D.s_r1dom != dom)) == D.correction).sum()), int(len(D))
        res["A_harm_def_check"] = int(((D.s_r1drop & (D.s_r1dom == dom)) == D.harm).sum()), int(len(D))
B3 = df[(df.domain == "Bacteria") & df.wrong_rep_f]
res["bacteria_wrong_f_rows"] = rows(B3)
# newly abstained
na = df[df.answered_w & ~df.answered_f]
res["newly_abstained_cells"] = int(len(na)); res["newly_abstained_queries"] = int(na.md5.nunique()); res["newly_abstained_by_domain"] = dict(Counter(na.domain))
json.dump(res, open(os.path.join(OUT, "s1_classes.json"), "w"), indent=1, default=str)
for k, v in res.items():
    if not k.endswith("_rows") and k != "wrong_both_md5s":
        print(k, v)
