#!/usr/bin/env python3
"""Download the 133 GROW per-sample MEGAHIT assemblies (KBase ws 276048) from Shock, using the
node ids and md5s the GROW pipeline recorded in assembly_binning_2026/work/dastool/<sample>/attempt*/fetch.json.
Writes <out>/<sample>.contigs.fa (md5-verified) and <out>/fetch_log.tsv. Network-bound; resumable."""
import glob, hashlib, json, os, sys, time
import requests

G = os.path.expanduser("~/Documents/MicrobiomeNotebooks/grow/assembly_binning_2026/work/dastool")
OUT = sys.argv[1]
tok = open(os.path.expanduser("~/.kbase/token")).read().strip()
H = {"Authorization": f"OAuth {tok}"}
log = open(os.path.join(OUT, "fetch_log.tsv"), "a")
for d in sorted(glob.glob(f"{G}/*")):
    s = os.path.basename(d)
    fj = sorted(glob.glob(f"{d}/attempt*/fetch.json"))
    if not fj:
        print("no fetch.json", s, flush=True); continue
    meta = json.load(open(fj[-1]))
    dst = os.path.join(OUT, f"{s}.contigs.fa")
    if os.path.exists(dst):
        continue
    t0 = time.time()
    for attempt in range(4):
        try:
            r = requests.get(f"{meta['handle_url'].replace('://services.kbase.us', '://kbase.us')}/node/{meta['node']}?download", headers=H, stream=True, timeout=300)
            r.raise_for_status()
            h = hashlib.md5()
            with open(dst + ".part", "wb") as fo:
                for chunk in r.iter_content(8 << 20):
                    fo.write(chunk); h.update(chunk)
            if h.hexdigest() != meta["node_md5"]:
                raise ValueError(f"md5 {h.hexdigest()} != {meta['node_md5']}")
            os.replace(dst + ".part", dst)
            break
        except Exception as e:  # noqa: BLE001
            print(f"{s} attempt {attempt}: {e}", flush=True); time.sleep(30 * (attempt + 1))
    else:
        log.write(f"{s}\tFAILED\n"); log.flush(); continue
    log.write(f"{s}\t{meta['ref']}\t{meta['node_size']}\t{time.time() - t0:.0f}\n"); log.flush()
    print("fetched", s, meta["node_size"], f"{time.time() - t0:.0f}s", flush=True)
print("all done", flush=True)
