"""kb_handoff_feeder.py (runs ON poplar): queue wetland runs for wetland_handoff_worker.py with their reads taken from
KBase workspace 261700 instead of ENA (2026-12-03).

Why: ENA has refused most HTTPS connections from poplar, FM and TF since about 08:00 AM CST on 2026-12-03, so
redownload_handoff.sh starves the H100 wetland workers. poplar reaches KBase directly (Argonne), and every wetland run's
read library sits in ws 261700 as <run>_reads (KBaseFile.PairedEndLibrary, one interleaved fastq.gz in lib1, read_count
= 2 x ENA's pairs, mates in ENA's order).

Per run, exactly like a driver handoff: HANDOFF/<run>/ with <run>_1.fastq.gz, <run>_2.fastq.gz (de-interleaved, pair
order kept so the lean masks still index ENA's raw pairs), <run>.min1000.fa.gz, and READY last. The run is staged in
TMPD/<run> and moved in whole. Skipped when HANDOFF/<run>, HANDOFF/.stage/<run> or a manifest under OUT/runs/<run>/
exists. Waits while HANDOFF holds MAXQ or more READY runs or the disk has less than MIN_FREE_GB free.

LIST: TSV without header, run in column 1 and its 1 kb assembly path in column 7 (redownload_list.tsv,
fmtf_forward.tsv); a missing column 7 means ASM_DIR/<run>.min1000.fa.gz. Several lists may be given (done in order).
Token: ~/.kbase/token (never logged). Stop between runs: touch HANDOFF/STOP_KBFEED.
usage: python kb_handoff_feeder.py --handoff H --out OUT --tmpd T --reads-map meta/ws261700_reads.json LIST [LIST ...]
"""
import argparse, concurrent.futures as cf, hashlib, json, os, shutil, subprocess, threading, time, urllib.request

WS_URL = "https://kbase.us/services/ws"
ap = argparse.ArgumentParser()
ap.add_argument("lists", nargs="+")
ap.add_argument("--handoff", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--tmpd", required=True)
ap.add_argument("--reads-map", required=True, help="JSON {<run>_reads: 'ws/obj/ver'} of ws 261700")
ap.add_argument("--asm-dir", default=None)
ap.add_argument("--maxq", type=int, default=10)
ap.add_argument("--jobs", type=int, default=2)
ap.add_argument("--min-free-gb", type=float, default=1500)
ap.add_argument("--pigz-threads", type=int, default=3)
ap.add_argument("--only", default="", help="comma list: feed only these runs (testing)")
a = ap.parse_args()
H, LOG = a.handoff, os.path.join(a.handoff, "kbfeed.log")
STOP = os.path.join(H, "STOP_KBFEED")
os.makedirs(a.tmpd, exist_ok=True)
_lk, _qlk = threading.Lock(), threading.Lock()


def lg(msg):
    with _lk, open(LOG, "a") as fh:
        fh.write(f"[{time.strftime('%Y-%m-%d %H:%M:%S %Z')}] {msg}\n")


def token():
    return open(os.path.expanduser("~/.kbase/token")).read().strip()


def rpc(method, params):
    body = json.dumps({"version": "1.1", "id": "1", "method": method, "params": params}).encode()
    req = urllib.request.Request(WS_URL, data=body, headers={"Authorization": token(), "Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=300) as r:
        res = json.load(r)
    if res.get("error"):
        raise RuntimeError(f"{method}: {str(res['error'].get('message') or res['error'])[:300]}")
    return res["result"]


def download(url, node, dest, md5=None):
    url = f'{url.replace("https://services.kbase.us", "https://kbase.us")}/node/{node}?download_raw'
    for attempt in range(4):
        try:
            h, n = hashlib.md5(), 0
            req = urllib.request.Request(url, headers={"Authorization": "OAuth " + token()})
            with urllib.request.urlopen(req, timeout=900) as r, open(dest + ".part", "wb") as fh:
                while True:
                    b = r.read(1 << 22)
                    if not b:
                        break
                    fh.write(b); h.update(b); n += len(b)
            if md5 and h.hexdigest() != md5:
                raise IOError(f"md5 mismatch {h.hexdigest()} != {md5}")
            os.replace(dest + ".part", dest)
            return n
        except Exception:  # noqa: BLE001
            if attempt == 3:
                raise
            time.sleep(30 * (attempt + 1))


def deinterleave(src, r1, r2, threads):
    """pigz -dc | paste 8 lines | split mates; checks pair counts and that mate names agree on the first pair."""
    p = threads
    cmd = (f"set -o pipefail; pigz -dc '{src}' | paste - - - - - - - - | "
           f"tee >(cut -f1-4 | tr '\\t' '\\n' | pigz -p {p} -1 > '{r1}.part') | "
           f"cut -f5-8 | tr '\\t' '\\n' | pigz -p {p} -1 > '{r2}.part'")
    subprocess.run(["bash", "-c", cmd], check=True)
    time.sleep(2)                                   # let the tee'd branch finish writing
    n = [int(subprocess.run(["bash", "-c", f"pigz -dc '{f}.part' | wc -l"], capture_output=True, text=True,
                            check=True).stdout) for f in (r1, r2)]
    if n[0] != n[1] or n[0] % 4 or n[0] == 0:
        raise IOError(f"de-interleave gave {n[0]} / {n[1]} lines")
    heads = [subprocess.run(["bash", "-c", f"pigz -dc '{f}.part' | head -1"], capture_output=True, text=True).stdout
             for f in (r1, r2)]
    base = [h.split()[0].lstrip("@") if h.strip() else "" for h in heads]
    base = [b[:-2] if b[-2:] in ("/1", "/2") else b for b in base]
    if base[0] != base[1]:
        raise IOError(f"first mates differ: {heads[0].strip()!r} vs {heads[1].strip()!r}")
    os.replace(r1 + ".part", r1)
    os.replace(r2 + ".part", r2)
    return n[0] // 4


def wait_room():
    while not os.path.exists(STOP):
        q = sum(1 for d in os.listdir(H) if os.path.exists(os.path.join(H, d, "READY")))
        free = shutil.disk_usage(H).free / 1e9
        if q < a.maxq and free >= a.min_free_gb:
            return True
        time.sleep(120)
    return False


def one(run, asm, ref):
    if (os.path.exists(os.path.join(H, run)) or os.path.exists(os.path.join(H, ".stage", run))
            or os.path.exists(os.path.join(a.out, "runs", run, f"{run}.manifest.json"))):
        return
    if not os.path.exists(asm):
        lg(f"NO_ASSEMBLY {run} {asm}"); return
    with _qlk:                                       # one job at a time passes the queue gate
        if not wait_room():
            return
        s = os.path.join(a.tmpd, run)
        os.makedirs(s, exist_ok=True)
    t0 = time.time()
    try:
        lib = rpc("Workspace.get_objects2", [{"objects": [{"ref": ref}]}])[0]["data"][0]["data"]
        if lib.get("lib2"):
            raise RuntimeError("library has two files; this feeder handles interleaved libraries only")
        f = lib["lib1"]["file"]
        inter = os.path.join(s, "reads.inter.fastq.gz")
        if not os.path.exists(inter):
            nb = download(f["url"], f["id"], inter, f.get("remote_md5"))
        else:
            nb = os.path.getsize(inter)
        t1 = time.time()
        pairs = deinterleave(inter, os.path.join(s, f"{run}_1.fastq.gz"), os.path.join(s, f"{run}_2.fastq.gz"),
                             a.pigz_threads)
        rc = lib.get("read_count")
        if rc and rc != 2 * pairs:
            raise IOError(f"read_count {rc} != 2 x {pairs} pairs")
        os.remove(inter)
        shutil.copyfile(asm, os.path.join(s, ".asm.tmp"))
        os.replace(os.path.join(s, ".asm.tmp"), os.path.join(s, f"{run}.min1000.fa.gz"))
        os.rename(s, os.path.join(H, run))
        open(os.path.join(H, run, "READY"), "w").close()
        lg(f"QUEUED {run} {pairs:,} pairs, {nb:,} bytes from KBase in {t1 - t0:.0f} s, de-interleaved in "
           f"{time.time() - t1:.0f} s")
    except Exception as e:  # noqa: BLE001
        lg(f"FAIL {run}: {str(e)[:300]}")


rmap = json.load(open(a.reads_map))
only = set(x for x in a.only.split(",") if x)
todo, seen = [], set()
for lst in a.lists:
    for line in open(lst):
        c = line.rstrip("\n").split("\t")
        if not c[0] or c[0] in seen or (only and c[0] not in only):
            continue
        seen.add(c[0])
        asm = c[6] if len(c) > 6 and c[6] else os.path.join(a.asm_dir or os.path.join(os.path.dirname(H), "asm"),
                                                             f"{c[0]}.min1000.fa.gz")
        ref = rmap.get(c[0] + "_reads")
        if not ref:
            lg(f"NO_KBASE_READS {c[0]}"); continue
        todo.append((c[0], asm, ref))
lg(f"start: {len(todo)} runs from {', '.join(a.lists)} (jobs {a.jobs}, maxq {a.maxq})")
for pass_ in (1, 2):                                  # second pass retries failures once
    with cf.ThreadPoolExecutor(a.jobs) as ex:
        list(ex.map(lambda t: one(*t), todo))
    if os.path.exists(STOP):
        lg("STOP_KBFEED present: exiting"); break
lg("finished")
