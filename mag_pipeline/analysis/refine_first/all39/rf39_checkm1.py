#!/usr/bin/env python
"""CheckM1 on every genome F1_das adds in the 39 samples, and the keep rule Andrew set on 2026-12-24 (CheckM2 >= 50 / < 10, GUNC pass,
CheckM1 completeness >= 30, no CheckM1 contamination limit).

usage: rf39_checkm1.py run [--threads 16]     CheckM1 lineage_wf --reduced_tree, one pplacer thread (production's settings), on the genomes of the
                                              other 29 samples -> ~/magp_refine_first/all39/checkm1/qa.tsv. The ten pilot samples were done on 12-23
                                              (~/magp_refine_first/verify/checkm1/qa.tsv).
       rf39_checkm1.py table                  -> ../results/all39_keep.tsv (one row per added genome) and all39_keep_by_sample.tsv
Needs ../results/all39_gained.tsv (rf39_summary.py table)."""
import argparse, os, shutil, subprocess, sys, tempfile, time
import pandas as pd
H = os.path.expanduser("~"); B = f"{H}/magp_refine_first"; D = f"{B}/all39/checkm1"; E = f"{H}/Documents/salterns_rollout_local"
RES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results"); PILOT_QA = f"{B}/verify/checkm1/qa.tsv"
FLOOR = 30


def gained():
    g = pd.read_csv(f"{RES}/all39_gained.tsv", sep="\t"); g["name"] = g["sample"] + "__" + g.hash; assert g.name.is_unique; g["pilot"] = [os.path.isdir(f"{B}/pilot/{s}") for s in g["sample"]]
    assert g.groupby("sample").pilot.first().sum() == 10; return g


def room(gb=45):
    while int(next(l for l in open("/proc/meminfo") if l.startswith("MemAvailable")).split()[1]) / 1048576 < gb: time.sleep(20)


def run(threads):
    g = gained(); g = g[~g.pilot]; shutil.rmtree(D, ignore_errors=True); os.makedirs(f"{D}/in")
    for s, h, n in zip(g["sample"], g.hash, g.name):
        f = f"{B}/all39/out/{s}/eval/fa/{h}.fa"; assert os.path.getsize(f) > 0; os.symlink(f, f"{D}/in/{n}.fa")
    t = tempfile.mkdtemp(prefix="c1", dir=f"{B}/t"); env = dict(os.environ, CHECKM_DATA_PATH=f"{E}/refdata/checkm1", PATH=f"{E}/envs/bt_checkm1/bin:{os.environ['PATH']}", TMPDIR=t, OMP_NUM_THREADS="1", CUDA_VISIBLE_DEVICES="-1"); room(); t0 = time.time()
    with open(f"{D}/checkm1.log", "w") as fh:
        rc = subprocess.call(["checkm", "lineage_wf", "--reduced_tree", "-x", "fa", "-t", str(threads), "--pplacer_threads", "1", "--tab_table", "-f", f"{D}/qa.tsv", "--tmpdir", t, f"{D}/in", f"{D}/out"], env=env, stdout=fh, stderr=fh)
    shutil.rmtree(t, ignore_errors=True)
    if rc or set(pd.read_csv(f"{D}/qa.tsv", sep="\t")["Bin Id"]) != set(g.name): sys.exit(f"CheckM1 failed ({rc}); see {D}/checkm1.log")
    print(len(g), "genomes,", round((time.time() - t0) / 60, 1), "min")


def table():
    g = gained(); q = pd.concat([pd.read_csv(f, sep="\t") for f in (PILOT_QA, f"{D}/qa.tsv")]).drop_duplicates("Bin Id").set_index("Bin Id")
    g["checkm1_comp"], g["checkm1_cont"], g["checkm1_lineage"] = g.name.map(q.Completeness), g.name.map(q.Contamination), g.name.map(q["Marker lineage"]); assert g.checkm1_comp.notna().all()
    assert ((g.comp >= 50) & (g.cont < 10)).all() and g.pass_block20.notna().all()
    g["keep"] = g.pass_block20.astype(bool) & (g.checkm1_comp >= FLOOR); g["checkm1_50_10"] = (g.checkm1_comp >= 50) & (g.checkm1_cont < 10)
    g["why_not"] = [";".join(x for x, y in (("GUNC at block size 2.0", not p), ("CheckM1 completeness below 30", c < FLOOR)) if y) for p, c in zip(g.pass_block20.astype(bool), g.checkm1_comp)]
    g.drop(columns=["name"]).to_csv(f"{RES}/all39_keep.tsv", sep="\t", index=False); g["group"] = g.pilot.map({True: "pilot ten", False: "other 29"})
    f = lambda t: pd.Series(dict(added=len(t), gunc_fail=int((~t.pass_block20.astype(bool)).sum()), below_floor=int((t.checkm1_comp < FLOOR).sum()), keep=int(t.keep.sum()), keep_hq=int((t.keep & t.hq).sum()), keep_checkm1_50_10=int((t.keep & t.checkm1_50_10).sum()), keep_checkm1_cont_ge10=int((t.keep & (t.checkm1_cont >= 10)).sum()), comp_median=t.comp[t.keep].median(), cont_median=t.cont[t.keep].median(), checkm1_comp_median=t.checkm1_comp[t.keep].median(), mbp=round(t.bp[t.keep].sum() / 1e6, 1)))
    s = pd.concat([g.groupby("sample").apply(f, include_groups=False), g.groupby("group").apply(f, include_groups=False), f(g).to_frame("all 39").T]); s.index.name = "scope"; s.to_csv(f"{RES}/all39_keep_by_sample.tsv", sep="\t")
    pd.set_option("display.width", 220); print(s.tail(3).T.to_string()); print(g[~g.keep][["sample", "bin", "bp", "comp", "cont", "css_block20", "checkm1_comp", "checkm1_cont", "why_not"]].to_string())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument("what", choices=["run", "table"]); p.add_argument("--threads", type=int, default=16); a = p.parse_args()
    run(a.threads) if a.what == "run" else table()
