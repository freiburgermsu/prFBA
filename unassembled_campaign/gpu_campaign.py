#!/usr/bin/env python3
"""GPU campaign worker for the unassembled-read cascade (one process per GPU; several hosts may share
one sample list: each sample is claimed with an atomic mkdir lock).

Per sample: pass 0 (gpu) against the sample's own assembly -> cascade tier 1 (the sample's own MAGs,
incl. co-assemblies that contain it) -> tier 2 (the project's MAG catalogue), all on the GPU
(mag_read_lca --backend gpu, gpusw.seedmap). Every tier keeps its full candidate record
(*.mappings.parquet + *.meta.json) and per-pair calls; the pairs no tier resolves are kept
(<sample>.dataset.unresolved_{1,2}.fq.gz) as the input of tier 3 (external genomes, later).
Intermediate FASTQs (pass-0 unassembled, tier-1 unresolved) are deleted once the cascade is done.

usage: gpu_campaign.py --samples TSV --dataset-db DB --out DIR [--min-qcov 0.9 --min-id 0.9] [--only S1,S2]
TSV columns (header): sample r1 r2 assembly own_mags   (own_mags: comma list or @file; r1/r2 may be
comma lists of a sample's runs, read in order as one stream)
"""
import argparse, json, os, re, shutil, socket, subprocess, sys, time, traceback
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import mag_read_lca as M  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lean as L  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--samples", required=True)
ap.add_argument("--dataset-db", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--min-qcov", type=float, default=0.9)
ap.add_argument("--min-id", type=float, default=0.9)
ap.add_argument("--min-contig", type=int, default=1000)
ap.add_argument("--only", default="")
ap.add_argument("--batch", type=int, default=0)
ap.add_argument("--gpu-share", type=int, default=1, help="workers sharing this GPU (caps each one's memory pool)")
ap.add_argument("--lean", action="store_true", help="lean storage (lean.py): candidates >= 50 columns + each mate's best, "
                "masks instead of unresolved FASTQs")
ap.add_argument("--min-free-gb", type=float, default=200, help="wait before a sample while the output disk has less free")
ap.add_argument("--stage", default="", help="copy each sample's reads + assembly to this local dir first (for hosts that "
                "see the inputs over a network mount, e.g. TF via sshfs); removed after the sample. Inputs written as "
                "HOST:/path are fetched with scp")
ap.add_argument("--local-out", default="", help="compute each sample in this local dir and copy the finished sample dir "
                "to --out (claims, events and results stay in --out); for hosts whose --out is a network mount")
a = ap.parse_args()
from gpusw import seedmap as _sm  # noqa: E402
_sm.share_gpu(a.gpu_share)
host = socket.gethostname()
os.makedirs(a.out, exist_ok=True)


def ev(msg):
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S %Z')}] {host}: {msg}"
    print(line, flush=True)
    with open(os.path.join(a.out, "events.log"), "a") as fh:
        fh.write(line + "\n")


rows = [l.rstrip("\n").split("\t") for l in open(a.samples)][1:]
rows = rows + rows          # second sweep: retry samples that failed (e.g. out of GPU memory) once
only = set(x for x in a.only.split(",") if x)
ds_info = json.load(open(os.path.join(a.dataset_db, "build_info.json")))
KN = ["--min-block", "50", "--cov-min", "0.8"]
LEAN = ["--store-min-columns", str(L.MIN_COLUMNS)] if a.lean else []
for S, r1, r2, asm, own in rows:
    if os.path.exists(os.path.join(a.out, "STOP")):
        ev("STOP file present: exiting before the next sample")
        break
    if only and S not in only:
        continue
    while shutil.disk_usage(a.out).free < a.min_free_gb * 1e9 and not os.path.exists(os.path.join(a.out, "STOP")):
        ev(f"waiting: under {a.min_free_gb:.0f} GB free on {a.out}")
        time.sleep(1800)
    D = os.path.join(a.out, S)
    os.makedirs(D, exist_ok=True)
    if os.path.exists(os.path.join(D, f"{S}.manifest.json")):
        continue
    lock = os.path.join(D, ".lock")
    try:
        os.mkdir(lock)
    except FileExistsError:
        continue
    try:
        open(os.path.join(lock, "owner"), "w").write(f"{host} {os.getpid()} {time.time()}\n")
        t0 = time.time()
        ev(f"start {S}")
        Dfinal, Dw = D, (os.path.join(a.local_out, S) if a.local_out else D)
        if a.local_out:
            os.makedirs(Dw, exist_ok=True)
            for f in os.listdir(Dfinal):                 # resume from what an earlier attempt finished
                src = os.path.join(Dfinal, f)
                if os.path.isfile(src) and not os.path.exists(os.path.join(Dw, f)):
                    shutil.copyfile(src, os.path.join(Dw, f))
        D = Dw
        pre = os.path.join(D, S)
        staged = None
        if a.stage and not os.path.exists(pre + ".unassembled.json"):
            staged = os.path.join(a.stage, S)
            os.makedirs(staged, exist_ok=True)
            t1 = time.time()
            loc = []
            for spec in (r1, r2, asm):                 # r1/r2 may be comma lists (a sample's runs)
                outs = []
                for f in spec.split(","):
                    dst = os.path.join(staged, os.path.basename(f) if spec != asm else "assembly.fa")
                    if re.match(r"^[\w.-]+:/", f):        # HOST:/path -> scp (SFTP: works with read-only sftp keys)
                        if not os.path.exists(dst + ".ok"):
                            subprocess.run(["scp", "-q", f, dst + ".part"], check=True)
                            os.replace(dst + ".part", dst)
                            open(dst + ".ok", "w").close()
                    elif not os.path.exists(dst) or os.path.getsize(dst) != os.path.getsize(f):
                        shutil.copyfile(f, dst + ".part")
                        os.replace(dst + ".part", dst)
                    outs.append(dst)
                loc.append(",".join(outs))
            r1, r2, asm = loc
            ev(f"staged {S} locally in {time.time() - t1:.0f} s")
        if not os.path.exists(pre + ".unassembled.json"):
            M.main(["unassembled", "--backend", "gpu", "--assembly", asm, "--min-contig", str(a.min_contig),
                    "--min-qcov", str(a.min_qcov), "--min-id", str(a.min_id), "--reads", r1, "--reads2", r2,
                    "--out", pre, "--gpu-reads-batch", str(a.batch)] + LEAN)
        own_db = os.path.join(D, "db_own")
        # a sample with no MAGs of its own (an empty own list: GROW NASQAN2011_031, NASQAN2011_451, NASQAN2016_159) skips
        # tier 1, as wetland_handoff_worker.py does; an empty db_own made `classify` fail ("need at least one array to
        # concatenate", NASQAN2016_159 on FM, 2026-12-04)
        own_names = ([x.strip() for x in open(own[1:]) if x.strip()] if own.startswith("@")
                     else [x for x in own.split(",") if x.strip()])
        tiers = []
        if own_names:
            if not os.path.exists(os.path.join(own_db, "genomes.tsv")):
                M.main(["build"] + ds_info["argv"] + ["--include", own, "--out", own_db, "--no-index"])
            tiers = ["--tier", f"own={own_db}"]
        else:
            ev(f"{S}: no MAGs of its own; tier own skipped")
        M.main(["cascade"] + tiers + ["--tier", f"dataset={a.dataset_db}",
                "--reads", pre + ".unassembled_1.fq.gz", "--reads2", pre + ".unassembled_2.fq.gz",
                "--out", pre, "--backend", "gpu", "--gpu-reads-batch", str(a.batch), "--resume",
                "--calls", "parquet"] + ([] if a.lean else ["--keep-unresolved"]) + KN + LEAN)
        for f in (pre + ".unassembled_1.fq.gz", pre + ".unassembled_2.fq.gz",
                  pre + ".own.unresolved_1.fq.gz", pre + ".own.unresolved_2.fq.gz"):
            if os.path.exists(f):
                os.remove(f)
        shutil.rmtree(os.path.join(own_db, "gpu_index_k19w10"), ignore_errors=True)
        for f in ("db.fna", "db.codes.npy"):
            p = os.path.join(own_db, f)
            if os.path.exists(p):
                os.remove(p)
        for f in (pre + ".own.unresolved.ordinals.npy",):
            pass                                   # kept: maps tier-2 reads back to the tier-1 input
        if a.lean:
            L.finalize(D, S)
        if staged:
            shutil.rmtree(staged, ignore_errors=True)
        m = json.load(open(pre + ".manifest.json"))
        u = json.load(open(pre + ".unassembled.json"))
        if a.local_out:                                  # copy back, the manifest (= done) last
            t1 = time.time()
            names = sorted(os.listdir(D), key=lambda x: x.endswith(".manifest.json"))
            for f in names:
                src = os.path.join(D, f)
                if os.path.isdir(src):
                    shutil.copytree(src, os.path.join(Dfinal, f), dirs_exist_ok=True)
                else:
                    shutil.copyfile(src, os.path.join(Dfinal, f + ".part"))
                    os.replace(os.path.join(Dfinal, f + ".part"), os.path.join(Dfinal, f))
            shutil.rmtree(D, ignore_errors=True)
            ev(f"copied {S} to {Dfinal} in {time.time() - t1:.0f} s")
            D = Dfinal
        ev(f"done {S} in {time.time() - t0:.0f} s: pairs {u['pairs']}, unassembled {u['unassembled_pairs']} "
           f"({100 * u['unassembled_share']:.1f}%), final {m['final']}")
    except Exception:
        ev(f"FAILED {S}: {traceback.format_exc().splitlines()[-1]}")
        open(os.path.join(a.out, S, "FAILED"), "a").write(traceback.format_exc())
        try:
            import cupy as _cp
            _cp.get_default_memory_pool().free_all_blocks()
        except Exception:  # noqa: BLE001
            pass
    finally:
        shutil.rmtree(lock, ignore_errors=True)
ev("worker finished")
