#!/usr/bin/env python3
"""Wetland GPU worker: consumes runs the wetland re-assembly driver hands off (reasm1k_driver.sh with
UNASM_HANDOFF set) instead of deleting their reads.

A handed-off run is HANDOFF/<run>/ with the raw read pair (2 fastq.gz), <run>.min1000.fa.gz (its 1 kb
re-assembly) and READY. Per run (claimed by an atomic mkdir lock, so several workers may share the queue):
pass 0 on the GPU against the run's own assembly -> cascade tier 1 (MAGs binned from that run) -> tier 2
(the 6,198 species representatives), parquet calls, the unresolved pairs kept for tier 3 (--lean: as a
raw-pair mask, tier 3 re-reads them from ENA; see lean.py). Then the handoff reads are deleted. Runs with no
MAG of their own skip tier 1.

usage: wetland_handoff_worker.py --handoff DIR --dataset-db DB --mags-by-run JSON --out DIR
                                 [--gpu-share N] [--min-qcov Q --min-id I] [--once] [--lean] [--min-free-gb G]
"""
import argparse, glob, json, os, shutil, socket, sys, time, traceback
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import mag_read_lca as M  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lean as L  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--handoff", required=True)
ap.add_argument("--dataset-db", required=True)
ap.add_argument("--mags-by-run", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--gpu-share", type=int, default=1)
ap.add_argument("--min-qcov", type=float, default=0.5)
ap.add_argument("--min-id", type=float, default=0.9)
ap.add_argument("--once", action="store_true", help="exit when the queue is empty")
ap.add_argument("--lean", action="store_true", help="lean storage (lean.py)")
ap.add_argument("--min-free-gb", type=float, default=200, help="take no new run while the output disk has less free")
a = ap.parse_args()
from gpusw import seedmap  # noqa: E402
seedmap.share_gpu(a.gpu_share)
host = socket.gethostname()
os.makedirs(a.out, exist_ok=True)
by_run = json.load(open(a.mags_by_run))
info = json.load(open(os.path.join(a.dataset_db, "build_info.json")))
KN = ["--min-block", "50", "--cov-min", "0.8"]
LEAN = ["--store-min-columns", str(L.MIN_COLUMNS)] if a.lean else []


def ev(msg):
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S %Z')}] {host}: {msg}"
    print(line, flush=True)
    with open(os.path.join(a.out, "events.log"), "a") as fh:
        fh.write(line + "\n")


def mtime(f):
    """READY's mtime; a run that another worker finished meanwhile (its handoff dir removed) sorts last."""
    try:
        return os.path.getmtime(f)
    except FileNotFoundError:
        return float("inf")


ev(f"worker start (handoff {a.handoff})")
while not os.path.exists(os.path.join(a.out, "STOP")):
    ready = sorted(glob.glob(os.path.join(a.handoff, "*", "READY")), key=mtime)
    took = False
    if shutil.disk_usage(a.out).free < a.min_free_gb * 1e9:
        ev(f"waiting: under {a.min_free_gb:.0f} GB free on {a.out}")
        ready = []
    for rf in ready:
        h = os.path.dirname(rf)
        run = os.path.basename(h)
        try:
            os.mkdir(os.path.join(h, ".lock"))
        except (FileExistsError, FileNotFoundError):  # claimed, or finished and removed by another worker since the glob
            continue                                   # (FileNotFoundError killed poplar's w0 on 2026-12-03 with 4 workers)
        took = True
        D = os.path.join(a.out, "runs", run)
        os.makedirs(D, exist_ok=True)
        pre = os.path.join(D, run)
        t0 = time.time()
        try:
            fq = sorted(f for f in os.listdir(h) if ".fastq" in f or f.endswith(".fq.gz"))
            r1, r2 = os.path.join(h, fq[0]), os.path.join(h, fq[1])
            asm = os.path.join(h, f"{run}.min1000.fa.gz")
            ev(f"start {run} ({os.path.getsize(r1) + os.path.getsize(r2):,} bytes of reads)")
            if not os.path.exists(pre + ".unassembled.json"):
                M.main(["unassembled", "--backend", "gpu", "--assembly", asm, "--min-contig", "1000",
                        "--min-qcov", str(a.min_qcov), "--min-id", str(a.min_id), "--reads", r1, "--reads2", r2,
                        "--out", pre] + LEAN)
            tiers = []
            own = by_run.get(run, [])
            if own:
                od = os.path.join(D, "db_own")
                if not os.path.exists(os.path.join(od, "genomes.tsv")):
                    M.main(["build"] + info["argv"] + ["--include", ",".join(own), "--out", od, "--no-index"])
                tiers += ["--tier", f"own={od}"]
            tiers += ["--tier", f"dataset={a.dataset_db}"]
            M.main(["cascade"] + tiers + ["--reads", pre + ".unassembled_1.fq.gz", "--reads2", pre + ".unassembled_2.fq.gz",
                                          "--out", pre, "--backend", "gpu", "--resume", "--calls", "parquet"]
                   + ([] if a.lean else ["--keep-unresolved"]) + KN + LEAN)
            if a.lean:
                L.finalize(D, run)
            for f in (pre + ".unassembled_1.fq.gz", pre + ".unassembled_2.fq.gz",
                      pre + ".own.unresolved_1.fq.gz", pre + ".own.unresolved_2.fq.gz"):
                if os.path.exists(f):
                    os.remove(f)
            od = os.path.join(D, "db_own")
            for f in ("db.fna", "db.codes.npy"):
                if os.path.exists(os.path.join(od, f)):
                    os.remove(os.path.join(od, f))
            shutil.rmtree(os.path.join(od, "gpu_index_k19w10"), ignore_errors=True)
            u = json.load(open(pre + ".unassembled.json"))
            m = json.load(open(pre + ".manifest.json"))
            shutil.rmtree(h)                       # the reads: done with them
            ev(f"done {run} in {time.time() - t0:.0f} s: pairs {u['pairs']:,}, unassembled {u['unassembled_share']:.3f}, "
               f"mates aligned {u.get('mates_aligned_share')}, final {m['final']}")
        except Exception:
            ev(f"FAILED {run}: {traceback.format_exc().splitlines()[-1]}")
            open(os.path.join(D, "FAILED"), "a").write(traceback.format_exc())
            shutil.rmtree(os.path.join(h, ".lock"), ignore_errors=True)
            try:
                import cupy as _cp
                _cp.get_default_memory_pool().free_all_blocks()
            except Exception:  # noqa: BLE001
                pass
            time.sleep(60)
    if not took:
        if a.once:
            break
        time.sleep(600 if ready == [] and shutil.disk_usage(a.out).free < a.min_free_gb * 1e9 else 120)
ev("worker exit")
