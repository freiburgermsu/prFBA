#!/usr/bin/env python
"""Fetch targets (proteins + contigs) and relatives (proteins) for the borrowing test, read-only from BV-BRC
(PATRIC CDS rows whose patric_id starts with the genome's own fig|<id>.). At most 6 requests at once. The first 30
targets per half, in seeded order, that meet the plan's floors are kept; replacements are logged. -> data/sample.json"""
import gzip, json, os, sys, time
from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = [os.path.expanduser("~/prfba_funcvote/scripts"), os.path.expanduser("~/prfba_funcvote/venue_pilot/scripts")]
import fetch_fv1 as F
import bvbrc_proteins as P
B = os.path.expanduser("~/prfba_funcvote/borrow/data")
PR, CO = os.path.join(B, "proteins"), os.path.join(B, "contigs")
os.makedirs(PR, exist_ok=True); os.makedirs(CO, exist_ok=True)
F.FIELDS = P.FIELDS
API = "https://www.bv-brc.org/api/"
NEED, QUOTA = 15, {"species": 3, "genus": 3, "family": 2}
failed = {}


def prot(gid):
    p = os.path.join(PR, f"{gid}.proteins.json.gz")
    if not os.path.exists(p):
        P.main(gid, PR)
    r = json.load(gzip.open(p))
    n = len(r["rows"]); k = sum(1 for x in r["rows"] if x.get("pgfam_id"))
    return {"n_cds": n, "n_pgfam": k, "share": k / n if n else 0.0, "missing_seq": r["n_md5_missing_seq"]}


def contigs(gid):
    p = os.path.join(CO, f"{gid}.contigs.json.gz")
    if os.path.exists(p):
        return len(json.load(gzip.open(p))["contigs"])
    rows, start, tot = [], 0, None
    while tot is None or len(rows) < tot:
        q = (f"eq(genome_id,{gid})&select(accession,length,sequence)&sort(+sequence_id)&limit(200,{start})"
             "&http_accept=application/json")
        page, tot, _ = F.get(API + "genome_sequence/?" + q)
        if not page: break
        rows += page; start += len(page)
    if len(rows) != tot: raise RuntimeError(f"contigs {len(rows)} != {tot}")
    with gzip.open(p + ".tmp", "wt") as fh: json.dump({"genome_id": gid, "fetched_at": F.now(), "contigs": rows}, fh)
    os.replace(p + ".tmp", p)
    return len(rows)


def one(c):
    t, r = c["target"], {"target": c["target"], "mag": c["mag"], "acc": c["acc"], "lineage": c["lineage"], "table": c["table"], "donors": {}, "dropped": []}
    try:
        r["info"] = prot(t); r["n_contigs"] = contigs(t)
        if r["info"]["n_pgfam"] < 300: r["fail"] = f"target has {r['info']['n_pgfam']} PGFam genes"; return r
        for cls, n in QUOTA.items():
            keep = []
            for x in c[cls]:
                if len(keep) == n: break
                try:
                    i = prot(x)
                except Exception as e:
                    r["dropped"].append([cls, x, f"fetch {type(e).__name__}"]); continue
                if i["share"] < 0.5 or i["n_pgfam"] < 300:
                    r["dropped"].append([cls, x, f"PGFam {i['n_pgfam']}/{i['n_cds']}"]); continue
                keep.append(x)
            r["donors"][cls] = keep
        if len(r["donors"]["species"]) < 1 or len(r["donors"]["genus"]) < 2: r["fail"] = "too few relatives"
    except Exception as e:
        r["fail"] = f"{type(e).__name__}: {str(e)[:120]}"
    return r


cand = json.load(open(os.path.join(B, "candidates_vote.json")))
final, log = [], []
for mag in (True, False):
    C = [c for c in cand if c["mag"] == mag]; ok, i = [], 0
    while len(ok) < NEED and i < len(C):
        batch = C[i:i + max(6, NEED - len(ok))]; i += len(batch)
        with ThreadPoolExecutor(6) as ex:
            for r in ex.map(one, batch):
                log.append(r)
                print(F.now(), "MAG" if mag else "ISO", r["target"], r.get("fail", "ok"), {k: len(v) for k, v in r["donors"].items()}, "dropped", len(r["dropped"]), flush=True)
                if "fail" not in r: ok.append(r)
        json.dump(log, open(os.path.join(B, "fetch_log_vote.json"), "w"), indent=0)
    final += ok[:NEED]
    if mag: NEED = 30 - len(final)      # isolates fill what the metagenome half could not
    print("half done", mag, len(ok), flush=True)
import random
rng = random.Random(20261221)
for mag in (True, False):
    T = [r for r in final if r["mag"] == mag]; idx = list(range(len(T))); rng.shuffle(idx)
    for k, j in enumerate(idx): T[j]["split"] = "vote"
json.dump(final, open(os.path.join(B, "sample_vote.json"), "w"), indent=0)
print("DONE", len(final), F.now(), flush=True)
