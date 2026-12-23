#!/usr/bin/env python
"""Check of the pilot's GUNC verdicts: every genome an arm gains (not a species of a kept production MAG) is run again through GUNC as
production runs it (its own DIAMOND, block size 2.0, no cache). The pilot itself uses block size 0.5 (rf_common).

usage: rf_gunc_check.py run [--threads 8]     genomes of the collected samples that have no result yet, as one GUNC call
       rf_gunc_check.py table                 -> ../results/pilot_gunc_check.tsv and the counts per arm

Only genomes that passed at 0.5 are checked, so a verdict can turn from pass to fail here but not the other way."""
import argparse, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rf_common import *
D = f"{BASE}/gunc_check"; RES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")


def gained():
    g = pd.read_csv(f"{OUT}/collected/genomes.tsv", sep="\t"); return g[g.cls != "existing"].assign(name=lambda t: t["sample"] + "__" + t.hash)


def done():
    f = f"{D}/all.tsv"; return pd.read_csv(f, sep="\t", dtype={"genome": str}) if os.path.exists(f) else pd.DataFrame(columns=["genome", "pass.GUNC", "clade_separation_score", "contamination_portion", "reference_representation_score"])


def run(threads):
    have = set(done().genome); todo = [(s, h, n) for s, h, n in gained()[["sample", "hash", "name"]].drop_duplicates().itertuples(index=False) if n not in have]
    if not todo: log("nothing to do"); return
    b = f"{D}/batch_{time.strftime('%m%d_%H%M%S')}"; [os.makedirs(f"{b}/{x}") for x in ("in", "out", "tmp")]
    for s, h, n in todo: os.symlink(f"{OUT}/{s}/eval/fa/{h}.fa", f"{b}/in/{n}.fa")
    env = dict(os.environ, PATH=f"{ENV['gunc']}/bin:{os.environ['PATH']}", TMPDIR=f"{b}/tmp", PYTHONDONTWRITEBYTECODE="1", CUDA_VISIBLE_DEVICES="-1", OMP_NUM_THREADS=str(threads)); gate(); t = time.time(); log("GUNC, block size 2.0:", len(todo), "genomes")
    with open(f"{b}/gunc.log", "w") as fh: rc = subprocess.call(["gunc", "run", "--input_dir", f"{b}/in", "--file_suffix", ".fa", "--db_file", DB["gunc"], "--threads", str(threads), "--out_dir", f"{b}/out", "--temp_dir", f"{b}/tmp"], env=env, stdout=fh, stderr=fh)
    rep = f"{b}/out/GUNC.progenomes_2.1.maxCSS_level.tsv"
    if rc or not os.path.exists(rep): raise SystemExit(f"GUNC failed ({rc}); see {b}/gunc.log")
    r = pd.read_csv(rep, sep="\t", dtype={"genome": str}); assert set(r.genome) == {n for _, _, n in todo}, "GUNC left genomes out"
    d = done(); table(f"{D}/all.tsv", (pd.concat([d, r], ignore_index=True) if len(d) else r).to_dict("records")); log(f"done in {(time.time() - t) / 60:.1f} min")


def report():
    g, r = gained(), done().set_index("genome"); g["css_block20"] = g.name.map(r.clade_separation_score); g["pass_block20"] = g.name.map(r["pass.GUNC"].map(flag)); miss = g[g.pass_block20.isna()]
    table(f"{RES}/pilot_gunc_check.tsv", g.drop_duplicates("name")[["sample", "hash", "bin", "bp", "comp", "cont", "css", "css_block20", "pass_block20", "cls"]].to_dict("records"))
    u = g.drop_duplicates("name"); log(len(u), "gained genomes,", len(miss.drop_duplicates("name")), "not checked,", int((u.pass_block20 == False).sum()), "fail at block size 2.0; CSS differs by at most", round((u.css - u.css_block20).abs().max(), 3))
    print(g.groupby("arm", sort=False).agg(gained=("name", "size"), checked=("pass_block20", "count"), fail_block20=("pass_block20", lambda v: int((v == False).sum()))).to_string()); print(u[u.pass_block20 == False][["sample", "bin", "comp", "cont", "css", "css_block20"]].to_string())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument("what", choices=["run", "table"]); p.add_argument("--threads", type=int, default=8); a = p.parse_args()
    run(a.threads) if a.what == "run" else report()
