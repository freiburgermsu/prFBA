"""Decision 1 (refine rule for steps 2-5): the evidence for `competitive` and for `combined`, gathered from
the validation outputs into one JSON, plus the planted-benchmark figure for the brief.

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/decision1/decision1.py compute   # -> decision1.json
  ~/Documents/py_venv/bin/python mag_pipeline/analysis/decision1/decision1.py plot      # -> F_decision1_planted.png

Reads only (nothing is rerun):
* planted benchmark, real-chimera arm: validation/planted/work/panel/run/beside/pooled.tsv and criterion.json
  (pooled = dose > 0 chimeras, the four known relation classes, recipient's own dose-0 removals excluded);
* planted benchmark, panel arm: criterion.json panel_arm.by_grid (clean truth; no read depths);
* gate arm: validation/planted/work/gate/gate_summary.json (rule-independent);
* the pilot's two production runs: runs/R2A_B_H2O.v2 (competitive:003) and runs/R2A_B_H2O.v2.combined
  (combined:019), through tools/compare_runs.load (refine_summary.tsv, fixed-marker CheckM1);
* the step-6 held-out test: validation/recruit_holdout/work/prod_gate_2026-12-04/<run>/{holdout,absent}.json.

Grid points: competitive:003 and combined:019 are the defaults; combined:031 is the criterion's choice;
competitive:006 has combined:031's competitive-branch parameters, so 003 -> 019 and 006 -> 031 are the rule
effect at equal parameters, and 003 -> 006 and 019 -> 031 the tuning effect.
"""
import argparse
import csv
import datetime as dt
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MP = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(MP, "tools"))
import compare_runs  # noqa: E402

BESIDE = os.path.join(MP, "validation/planted/work/panel/run/beside")
GATE = os.path.join(MP, "validation/planted/work/gate/gate_summary.json")
HOLD = os.path.join(MP, "validation/recruit_holdout/work/prod_gate_2026-12-04")
RUNS = {"competitive": os.path.join(MP, "runs/R2A_B_H2O.v2"),
        "combined": os.path.join(MP, "runs/R2A_B_H2O.v2.combined")}
POINTS = ("competitive:003", "competitive:006", "combined:019", "combined:031")
REGIMES = ("all", "exclude.donor_absent", "exclude.donor_present", "include.donor_absent", "include.donor_present")
OUT_JSON = os.path.join(HERE, "decision1.json")
OUT_PNG = os.path.join(HERE, "F_decision1_planted.png")


def now():
    return dt.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %Z")


def compute(out=OUT_JSON):
    crit = json.load(open(os.path.join(BESIDE, "criterion.json")))
    pooled = {r["grid_id"]: r for r in csv.DictReader(open(os.path.join(BESIDE, "pooled.tsv")), delimiter="\t")}
    grid = {g["grid_id"]: g for g in crit["grid"]}
    by_grid = crit["panel_arm"]["by_grid"]
    ch = crit["decision"]["chosen"]
    assert ch["grid_id"] == "combined:031", ch["grid_id"]
    defaults = crit["panel_arm"]["defaults"]
    assert defaults["competitive"] == "competitive:003" and defaults["combined"] == "combined:019", defaults
    # competitive:006 must carry exactly combined:031's competitive-branch parameters
    p031 = grid["combined:031"]["params"]
    p006 = grid["competitive:006"]["params"]
    assert all(p031[k] == v for k, v in p006.items()), (p006, p031)
    p019 = grid["combined:019"]["params"]
    assert all(p019[k] == v for k, v in grid["competitive:003"]["params"].items())
    real, panel = {}, {}
    for g in POINTS:
        r = pooled[g]
        cl = json.loads(r["class_bp_precision"])
        real[g] = dict(bp_precision=float(r["bp_precision"]), bp_recall=float(r["bp_recall"]),
                       tp_bp=int(r["tp_bp"]), fp_bp=int(r["fp_bp"]), fn_bp=int(r["fn_bp"]),
                       planted_bp=int(r["planted_bp"]), n_chimeras=int(r["n_chimeras"]),
                       class_bp_precision=cl, min_class=min(cl, key=cl.get),
                       qualifies=r["qualifies"] in ("1", "True", "yes"))
        panel[g] = {k: {f: by_grid[g]["regimes"][k][f] for f in
                        ("n_units", "bp_precision", "bp_recall", "tp_bp", "fp_bp", "dose0_fp", "dose0_fp_bp",
                         "dose0_units")} for k in REGIMES}
    n_comp = sum(1 for g in grid.values() if g["rule"] == "competitive")
    best_comp_recall = max(float(pooled[g]["bp_recall"]) for g in pooled if g.startswith("competitive:"))
    # recipient bp over the dosed chimeras (genuine sequence at risk) from cells.tsv's all/all/all row
    rec_bp = None
    for r in csv.DictReader(open(os.path.join(BESIDE, "cells.tsv")), delimiter="\t"):
        if r["grid_id"] == "combined:031" and r["relation"] == "all_known" and r["dose"] == "all" and r["stratum"] == "all":
            rec_bp = int(r["recipient_bp"])
    assert rec_bp, "cells.tsv: no all_known/all/all row for combined:031"
    gate = json.load(open(GATE))
    # the pilot's two production runs
    pilot = {}
    for rule, rd in RUNS.items():
        R = compare_runs.load(rd)
        h = compare_runs.headline(rule, R)
        S = R["summ"]
        F = R["fixed"]["iter0set"]
        dd = {m: F[m]["vF"][1] - F[m]["v0"][1] for m in F if "v0" in F[m] and "vF" in F[m]}
        imp, wor = compare_runs.counts(list(dd.values()), -1)
        settings = json.load(open(os.path.join(rd, "final", "manifest.json")))["_meta"]["settings"]
        mags = {m.split("__", 1)[1]: dict(status=r["status"], bp_removed=int(r["bp_removed"] or 0),
                                          c2_cont_0=float(r["checkm2_contamination_0"]),
                                          c2_cont_f=float(r["checkm2_contamination_final"]),
                                          c2_comp_0=float(r["checkm2_completeness_0"]),
                                          c2_comp_f=float(r["checkm2_completeness_final"]),
                                          model_0=r["checkm2_model_0"],
                                          gunc_0=r["gunc_pass_0"], gunc_f=r["gunc_pass_final"],
                                          keep_0=int(r["keep_0"]), keep_f=int(r["keep_final"]),
                                          hq_0=int(r["hq_0"]), hq_f=int(r["hq_final"]))
                for m, r in S.items()}
        ho = json.load(open(os.path.join(HOLD, os.path.basename(rd), "holdout.json")))
        ab = json.load(open(os.path.join(HOLD, os.path.basename(rd), "absent.json")))
        ov = ho["overall"]
        pilot[rule] = dict(
            run=os.path.relpath(rd, MP), rule=settings["rule"], params=settings.get("params") or {},
            keep=h["keep"], hq=h["hq"], changed=h["changed"], contigs_removed=h["contigs"], mbp_removed=float(h["mbp"]),
            checkm1_fixed=dict(n=len(dd), median_d_contamination=compare_runs.med(list(dd.values())),
                               better=imp, worse=wor),
            mags=mags,
            holdout=dict(n=ov["n"], back=ov["recruited_correct"], wrong=ov["recruited_wrong"], recall=ov["recall"],
                         n_eligible=ho["n_eligible"]),
            absent=dict(n=ab["total"]["n"], false=ab["total"]["false_recruited"]))
    assert pilot["competitive"]["rule"] == "competitive" and pilot["combined"]["rule"] == "combined"
    # KEEP gained only under combined, and why (GUNC flip or CheckM2 model switch)
    gained = []
    mc, mb = pilot["competitive"]["mags"], pilot["combined"]["mags"]
    for m, b in sorted(mb.items()):
        a = mc.get(m)
        if b["keep_f"] and not (a and a["keep_f"]):
            why = []
            if a and a["gunc_f"] != b["gunc_f"]:
                why.append("GUNC fail -> pass" if b["gunc_f"] in ("1", "True") else "GUNC")
            if b["gunc_0"] != b["gunc_f"]:
                why.append(f"GUNC {b['gunc_0']} -> {b['gunc_f']} in its own run")
            gained.append(dict(mag=m, competitive=a, combined=b, why=why))
    res = dict(
        _meta=dict(stage="decision 1 evidence (refine rule)", created=now(),
                   inputs=[os.path.relpath(p, MP) for p in (BESIDE, GATE, HOLD, *RUNS.values())],
                   note="real = real-chimera arm pooled (dose > 0, baseline excluded); panel = clean-truth panel arm "
                        "(no read depths: REMOVE_COMP_COV cannot fire); pilot = one sample (R2A_B_H2O), "
                        "judged by CheckM/GUNC, not truth"),
        criterion=dict(crit["criterion"], chosen=ch["grid_id"], n_qualifying=crit["decision"]["n_qualifying"],
                       n_chimeras_all_doses=crit["n_chimeras"], samples=crit["samples"]),
        params={g: grid[g]["params"] for g in POINTS},
        real=real, real_recipient_bp=rec_bp, n_competitive_points=n_comp, best_competitive_recall=best_comp_recall,
        panel=panel, panel_n_units=crit["panel_arm"]["n_units"],
        gate=dict(n=gate["n"], accepted=gate["accepted"]),
        pilot=pilot, keep_gained_only_under_combined=gained)
    with open(out + ".tmp", "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(out + ".tmp", out)
    print(f"wrote {out}")
    return res


def plot(d, out=OUT_PNG):
    import glob
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    for f in glob.glob("/usr/share/fonts/truetype/crosextra/Carlito-*.ttf"):
        font_manager.fontManager.addfont(f)
    TEAL, ORANGE, DARK, MUTED, GRID, PAPER = "#028090", "#E8871A", "#10292E", "#5B7179", "#DDE6E8", "#FAFCFC"
    plt.rcParams.update({"font.family": "Carlito", "text.color": DARK, "figure.facecolor": PAPER,
                         "savefig.facecolor": PAPER, "axes.facecolor": PAPER, "axes.edgecolor": MUTED,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.labelcolor": DARK})
    real, panel = d["real"], d["panel"]
    arms = [
        ("Real chimeras", f"{real['combined:031']['n_chimeras']:,} dosed MAGs, {len(d['criterion']['samples'])} samples",
         {g: (real[g]["bp_recall"], real[g]["bp_precision"]) for g in POINTS}),
        ("Clean panel, all regimes", f"{panel['combined:031']['all']['n_units']:,} units",
         {g: (panel[g]["all"]["bp_recall"], panel[g]["all"]["bp_precision"]) for g in POINTS}),
        ("Clean panel, neither species in the references",
         f"{panel['combined:031']['exclude.donor_absent']['n_units']:,} units",
         {g: (panel[g]["exclude.donor_absent"]["bp_recall"], panel[g]["exclude.donor_absent"]["bp_precision"])
          for g in POINTS}),
    ]
    col = {"competitive": TEAL, "combined": ORANGE}
    fig, axes = plt.subplots(1, 3, figsize=(20.2, 7.4), sharey=True)
    for ax, (head, sub, pts) in zip(axes, arms):
        ax.set_xlim(0, 0.8)
        ax.set_ylim(0.85, 1.005)
        ax.grid(True, color=GRID, lw=1)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.axhline(d["criterion"]["pooled_min_bp_precision"], color=MUTED, lw=1.4, ls=(0, (4, 3)))
        # rule arrows (competitive -> combined at equal parameters)
        for a, b in (("competitive:003", "combined:019"), ("competitive:006", "combined:031")):
            ax.annotate("", xy=pts[b], xytext=pts[a],
                        arrowprops=dict(arrowstyle="-|>", color="#9AA6AB", lw=2, shrinkA=9, shrinkB=9))
        for g in POINTS:
            rule = g.split(":")[0]
            tuned = g in ("competitive:006", "combined:031")
            x, y = pts[g]
            ax.scatter([x], [y], s=230, color=col[rule] if tuned else PAPER, edgecolor=col[rule], lw=2.6, zorder=4)
        ax.set_title(head, loc="left", fontsize=22, fontweight="bold", color=DARK, pad=28)
        ax.text(0, 1.015, sub, transform=ax.transAxes, fontsize=17, color=MUTED, va="bottom")
        ax.set_xlabel("bp-recall (share of contaminant sequence removed)", fontsize=17)
        ax.tick_params(labelsize=15.5)
    axes[0].set_ylabel("bp-precision (share of removed sequence that was contaminant)", fontsize=16.5)
    axes[0].text(0.79, d["criterion"]["pooled_min_bp_precision"] - 0.004,
                 f"the criterion's bar (real chimeras): {d['criterion']['pooled_min_bp_precision']:.2f}",
                 ha="right", va="top", fontsize=15, color=MUTED)
    # legend: rule (colour) and parameters (fill)
    from matplotlib.lines import Line2D
    h = [Line2D([], [], marker="o", ls="", ms=13, mfc=PAPER, mec=TEAL, mew=2.6, label="competitive, default parameters"),
         Line2D([], [], marker="o", ls="", ms=13, mfc=TEAL, mec=TEAL, mew=2.6, label="competitive, tuned (006)"),
         Line2D([], [], marker="o", ls="", ms=13, mfc=PAPER, mec=ORANGE, mew=2.6, label="combined, default parameters"),
         Line2D([], [], marker="o", ls="", ms=13, mfc=ORANGE, mec=ORANGE, mew=2.6, label="combined, tuned (031, the criterion's pick)"),
         Line2D([], [], color="#9AA6AB", lw=2, label="arrow: same parameters, rule changed")]
    fig.legend(handles=h, loc="lower center", ncol=5, frameon=False, fontsize=16, bbox_to_anchor=(0.5, 0.0))
    fig.subplots_adjust(left=0.06, right=0.99, top=0.84, bottom=0.2, wspace=0.08)
    fig.savefig(out, dpi=120)
    print(f"wrote {out}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("compute", "plot", "all"))
    a = ap.parse_args(argv)
    if a.cmd in ("compute", "all"):
        d = compute()
    else:
        d = json.load(open(OUT_JSON))
    if a.cmd in ("plot", "all"):
        plot(d)


if __name__ == "__main__":
    main()
