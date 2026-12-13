"""Checks of one lane run before the rest of the lane goes (Andrew, 2026-12-10 ~11:10 PM CST: "One run first").

    python analysis/step78_launch/verify_run.py <sample> [--need-gb 67]

Read-only. Exit 0 when every check passes; the report is printed as JSON and written to
/mnt/hot/magp_s78/<sample>.verify.json. Checks:
  placement   fragments/ and clusters/ are symlinks into /mnt/hot/magp_runs/<sample>/, and the run directory's own
              bytes on the root disk (du -s -P) grew by less than 1 GB over the lane's record taken before the run
              (/mnt/hot/magp_s78/<sample>.root_bytes_before)
  gene_dna    analysis/gene_dna README checks 3 and 4 on every built entry of fragments/synth/manifest.json: every
              source in the store (no missing source, no fetch error) and every sequence the store's (md5 and location
              length included; rebuild.check_sequences). A genome with DNA on < 95% of its features is listed for
              review, not failed (check 4)
  flags       step 8's map.json and PAF logs carry cluster.CONTIG_MM_EXTRA / READ_MM_EXTRA of the snapshot, and
              step 7's E1 map.json fragments.E1_MM_EXTRA
  tophits     clusters/work/tophits.npz exists and its status counts are reported
  memory      sizing, not pass/fail: the peak RSS of each logged command (GNU time; minimap2's own map.json peaks),
              and the NEED_GB for the rest of the lane, max(--need-gb, ceil(peak) + 20)
"""
from __future__ import annotations

import argparse
import importlib.util
import glob
import json
import math
import os
import re
import subprocess
import sys

import numpy as np

PKG = "/home/freiburger/Documents/prFBA/mag_pipeline"
HOT = "/mnt/hot/magp_runs"
FLOOR_GB = 20
MIN_DNA_SHARE = 0.95


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sample")
    ap.add_argument("--need-gb", type=float, default=67.0)
    ap.add_argument("--snapshot", help="code snapshot tag whose flags the run must carry (default: the live tree)")
    a = ap.parse_args()
    root = (os.path.join(PKG, "runs/code_snapshots", a.snapshot, "prFBA") if a.snapshot
            else os.path.dirname(PKG))
    sys.path.insert(0, root)
    from mag_pipeline import cluster as CL, fragments as FR  # noqa: E402
    S = a.sample
    R = os.path.join(PKG, "runs/salterns_all", f"{S}.combined_031")
    rep, ok = {"sample": S, "code": root}, True

    # placement
    pl = {d: dict(link=os.path.islink(os.path.join(R, d)), target=os.path.realpath(os.path.join(R, d)))
          for d in ("fragments", "clusters")}
    own = int(subprocess.run(["du", "-s", "-B1", "-P", R], capture_output=True, text=True).stdout.split()[0])
    bf = f"/mnt/hot/magp_s78/{S}.root_bytes_before"
    before = int(open(bf).read().split()[0]) if os.path.isfile(bf) else None
    pl["run_dir_own_bytes"], pl["before"] = own, before
    pl["growth_bytes"] = own - before if before is not None else None
    pl["ok"] = all(v["link"] and v["target"].startswith(os.path.join(HOT, S) + "/") for k, v in pl.items()
                   if isinstance(v, dict)) and before is not None and own - before < 1e9
    rep["placement"], ok = pl, ok and pl["ok"]

    # gene DNA
    man = json.load(open(os.path.join(R, "fragments/synth/manifest.json")))
    built = {m: e for m, e in man.items() if m != "_meta" and isinstance(e, dict) and e.get("status") == FR.BUILT}
    spec = importlib.util.spec_from_file_location("gene_dna_rebuild", os.path.join(PKG, "analysis/gene_dna/rebuild.py"))
    rb = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rb)
    from mag_pipeline import common as C  # noqa: E402
    bad, review, n_seq = {}, {}, 0
    for m, e in built.items():
        gd = e.get("gene_dna") or {}
        cov = gd.get("coverage") or {}
        share = cov.get("dna", 0) / max(cov.get("features", 0), 1)
        prob = [p for p, c in (("no gene_dna", not gd), ("missing sources", gd.get("missing_sources")),
                               ("fetch errors", gd.get("fetch_errors"))) if c]
        if gd and not prob:
            rb.STORE = gd["store"]
            srcs = [str(g) for g in e.get("genomes") or []]
            with C.open_text(e["genome_object_path"]) as fh:
                obj = json.load(fh)
            n, sp = rb.check_sequences(obj, srcs, rb._patric_seqs(srcs))
            n_seq += n
            prob += sp[:3]
        if prob:
            bad[m] = prob
        if share < MIN_DNA_SHARE:
            review[m] = round(share, 4)
    rep["gene_dna"] = dict(built=len(built), entries=len(man) - ("_meta" in man), sequences_checked=n_seq,
                           problems=len(bad), examples=dict(list(bad.items())[:8]),
                           review_dna_share_below_95=dict(sorted(review.items(), key=lambda x: x[1])[:20]),
                           n_review=len(review), ok=bool(built) and not bad)
    ok = ok and rep["gene_dna"]["ok"]

    # flags
    def cmd_of(log):
        m = None
        for line in open(log, errors="replace"):
            if "[M::main] CMD:" in line:
                m = line.split("CMD:", 1)[1].split()
        return m or []

    def has(cmd, extra):
        s = " ".join(cmd)
        return " ".join(extra) in s

    W = os.path.join(R, "clusters/work")
    fl = {}
    for kind, preset, extra, log in (("contig", CL.CONTIG_PRESET, CL.CONTIG_MM_EXTRA, "contigs.paf.gz.log"),
                                     ("reads", CL.READ_PRESET, CL.READ_MM_EXTRA, "reads.paf.gz.log")):
        p = os.path.join(W, log)
        c = cmd_of(p) if os.path.isfile(p) else []
        fl[kind] = dict(want=[preset, *extra], logged=" ".join(c[1:]) if c else None,
                        ok=bool(c) and f"-x {preset}" in " ".join(c) and has(c, extra))
    e1 = json.load(open(os.path.join(R, "fragments/e1/map.json")))
    fl["e1"] = dict(want=[FR.E1_PRESET, *FR.E1_MM_EXTRA], logged=e1.get("extra"),
                    ok=tuple(e1.get("extra") or ()) == tuple(FR.E1_MM_EXTRA))
    fl["ok"] = all(v["ok"] for v in fl.values() if isinstance(v, dict))
    rep["flags"], ok = fl, ok and fl["ok"]

    # top hits
    th = os.path.join(W, "tophits.npz")
    if os.path.isfile(th):
        z = np.load(th, allow_pickle=False)
        st = np.bincount(z["status"], minlength=3)
        rep["tophits"] = dict({CL.FRAGMENT_STATUS[i]: int(st[i]) for i in range(3)}, ok=True)
    else:
        rep["tophits"], ok = dict(ok=False), False

    # memory: GNU time's peak RSS in the run's logs
    mem = {}
    # a run retried after a full disk (lane.sh) keeps its failed attempts' .err as <S>.enospc<k>.err
    for log, p in (("step 7 driver (lane .err)", f"/mnt/hot/magp_s78/{S}.err"),
                   *((f"lane .err of attempt {os.path.basename(q)}", q)
                     for q in sorted(glob.glob(f"/mnt/hot/magp_s78/{S}.enospc*.err"))),
                   ("step 8 to top hits", os.path.join(R, "logs", "cluster_tophits.log"))):
        if os.path.isfile(p):
            v = [int(x) for x in re.findall(r"Maximum resident set size \(kbytes\): (\d+)", open(p, errors="replace").read())]
            if v:
                mem[log] = round(max(v) / 1048576, 2)
    for name, p, key in (("E1 minimap2", os.path.join(R, "fragments/e1/map.json"), None),
                         ("step 8 minimap2", os.path.join(W, "map.json"), ("contigs", "reads"))):
        if os.path.isfile(p):
            j = json.load(open(p))
            for k in key or (None,):
                v = (j.get(k) or {}) if k else j
                if v.get("peak_child_rss_gb") is not None:
                    mem[f"{name} {k or ''}".strip()] = float(v["peak_child_rss_gb"])
    rep["memory"] = dict(peak_gb=mem, need_gb=a.need_gb, floor_gb=FLOOR_GB,
                         next_need_gb=max(int(a.need_gb), math.ceil(max(mem.values())) + FLOOR_GB) if mem else None)
    rep["ok"] = ok
    out = f"/mnt/hot/magp_s78/{S}.verify.json"
    json.dump(rep, open(out, "w"), indent=1, default=str)
    print(json.dumps(rep, indent=1, default=str))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
