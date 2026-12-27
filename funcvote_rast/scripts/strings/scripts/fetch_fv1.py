#!/usr/bin/env python
"""Fill the fv1 function store (FUNCVOTE_DESIGN.md section 3.2) from BV-BRC, read-only.

One request family per genome, the production one (prefetch_gene_families.patric_cds_query):
  genome_feature?eq(genome_id,G)&eq(feature_type,CDS)&eq(annotation,PATRIC)
                 &select(feature_id,<FAST_CDS_FIELDS>)&sort(+feature_id)&limit(25000,start)
with the production guards (Content-Range total present and constant, rows == total, unique
feature_id). BV-BRC PATRIC annotation only. One gzipped JSON record per genome, written only on
success (tmp -> os.replace); a failure writes no record (never a stored empty) and goes to
failures_<tag>.jsonl.

Record (schema fv1):
  genome_id, schema "fv1", snapshot, source "fetched", fetched_at (CST), n_rows, n_pages,
  raw_bytes, n_rows_not_own, n_rows_with_product, n_rows_with_pgfam,
  pgfams_all: sorted pgfam_id over ALL rows (as prefetch_gene_families.fetch_pgfams: no
              own-prefix or product filter),
  fn: {K1 string (product.strip(), non-empty; own 'fig|<gid>.' rows only, as bvbrc_only):
       {n, fid, fid_pg, pgfam, pgfams, figfam, plfam, gene}} in feature_id order; the alias
       fields are those of the source feature (fid_pg if set, else fid).

Writes OUT/records/<gid>.json.gz, OUT/index.tsv (appended per success), OUT/progress_<tag>.log,
OUT/failures_<tag>.jsonl, OUT/summary_<tag>.json. Stops cleanly when OUT/STOP exists.
No personal information is sent; the User-Agent is generic.
"""
import argparse, gzip, hashlib, json, os, threading, time, urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor

API = "https://www.bv-brc.org/api/genome_feature/"
UA = "Mozilla/5.0 (X11; Linux x86_64) research-client/1.0"
PAGE = 25000
FIELDS = ("feature_id", "patric_id", "product", "feature_type", "figfam_id", "pgfam_id",
          "plfam_id", "gene")
LOCK = threading.Lock()


class Incomplete(RuntimeError):
    pass


def now():
    return time.strftime("%Y-%m-%d %H:%M:%S %Z")


def get(url, timeout=120, retries=6):
    last = None
    for a in range(retries):
        try:
            rq = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(rq, timeout=timeout) as r:
                raw = r.read()
                cr = r.headers.get("Content-Range")
            tot = None
            if cr and "/" in cr and cr.rsplit("/", 1)[1].strip().isdigit():
                tot = int(cr.rsplit("/", 1)[1].strip())
            return json.loads(raw), tot, len(raw)
        except Exception as e:  # network, 429, 5xx: back off; 400/403/404: raise at once
            last = e
            if isinstance(e, urllib.error.HTTPError):
                code = e.code
                e.close()
                if code in (400, 403, 404):
                    raise
            time.sleep(min(60, 2 ** (a + 1)))
    raise last


def fetch_rows(gid):
    base = (f"eq(genome_id,{gid})&eq(feature_type,CDS)&eq(annotation,PATRIC)"
            f"&select({','.join(FIELDS)})&sort(+feature_id)")
    rows, start, total, nbytes, pages = [], 0, None, 0, 0
    while True:
        page, n, b = get(f"{API}?{base}&limit({PAGE},{start})&http_accept=application/json")
        pages += 1
        nbytes += b
        if not isinstance(page, list):
            raise Incomplete(f"{gid}: response not a list")
        if n is None:
            raise Incomplete(f"{gid}: no Content-Range total")
        if total is None:
            total = n
        elif n != total:
            raise Incomplete(f"{gid}: total changed {total}->{n}")
        if len(page) > PAGE:
            raise Incomplete(f"{gid}: page {len(page)} > {PAGE}")
        rows.extend(page)
        start += len(page)
        if len(page) < PAGE or start >= total:
            break
    if len(rows) != total:
        raise Incomplete(f"{gid}: {len(rows)} rows != total {total}")
    ids = [r.get("feature_id") for r in rows]
    if None in ids or len(set(ids)) != len(ids):
        raise Incomplete(f"{gid}: repeated or missing feature_id")
    return rows, pages, nbytes


def build(gid, rows, snapshot):
    pre = f"fig|{gid}."
    pgfams_all = sorted({r["pgfam_id"] for r in rows if r.get("pgfam_id")})
    fn, src = {}, {}
    n_notown = n_prod = n_pg = 0
    for r in rows:
        if r.get("pgfam_id"):
            n_pg += 1
        pid = r.get("patric_id") or ""
        if not pid.startswith(pre):
            n_notown += 1
            continue
        p = (r.get("product") or "").strip()
        if not p:
            continue
        n_prod += 1
        e = fn.get(p)
        if e is None:
            e = fn[p] = {"n": 0, "fid": pid, "fid_pg": None, "pgfam": None, "pgfams": set()}
            src[p] = r
        e["n"] += 1
        pg = r.get("pgfam_id")
        if pg:
            e["pgfams"].add(pg)
            if e["fid_pg"] is None:
                e["fid_pg"], e["pgfam"] = pid, pg
                src[p] = r
    for p, e in fn.items():
        e["pgfams"] = sorted(e["pgfams"])
        s = src[p]
        e["figfam"], e["plfam"], e["gene"] = s.get("figfam_id"), s.get("plfam_id"), s.get("gene")
    return {"genome_id": gid, "schema": "fv1", "snapshot": snapshot, "source": "fetched",
            "fetched_at": now(), "n_rows": len(rows), "n_rows_not_own": n_notown,
            "n_rows_with_product": n_prod, "n_rows_with_pgfam": n_pg,
            "pgfams_all": pgfams_all, "fn": fn}


def one(gid, out, snapshot, tag):
    t = time.time()
    if os.path.exists(os.path.join(out, "STOP")):
        return {"genome_id": gid, "ok": False, "stopped": True}
    try:
        rows, pages, nbytes = fetch_rows(gid)
        rec = build(gid, rows, snapshot)
        rec.update(n_pages=pages, raw_bytes=nbytes, seconds=round(time.time() - t, 3))
        p = os.path.join(out, "records", f"{gid}.json.gz")
        data = json.dumps(rec, separators=(",", ":"), sort_keys=True).encode()
        with gzip.open(p + ".tmp", "wb") as fh:
            fh.write(data)
        os.replace(p + ".tmp", p)
        sha = hashlib.sha256(open(p, "rb").read()).hexdigest()
        with LOCK, open(os.path.join(out, "index.tsv"), "a") as fh:
            fh.write(f"{gid}\t{rec['n_rows']}\t{len(rec['fn'])}\t{sha}\t{rec['fetched_at']}\t{tag}\n")
        return {"genome_id": gid, "ok": True, "seconds": rec["seconds"], "n_rows": rec["n_rows"],
                "n_functions": len(rec["fn"]), "n_pgfams": len(rec["pgfams_all"]),
                "raw_bytes": nbytes, "gz_bytes": os.path.getsize(p), "n_pages": pages}
    except Exception as e:
        return {"genome_id": gid, "ok": False, "seconds": round(time.time() - t, 3),
                "error": f"{type(e).__name__}: {str(e)[:300]}"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ids", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--snapshot", required=True)
    ap.add_argument("--concurrency", type=int, default=8)
    ap.add_argument("--tag", default="run")
    ap.add_argument("--skip-existing", action="store_true")
    a = ap.parse_args()
    assert 1 <= a.concurrency <= 8, "BV-BRC concurrency must stay <= 8"
    os.makedirs(os.path.join(a.out, "records"), exist_ok=True)
    ids = list(dict.fromkeys(x for x in open(a.ids).read().split() if x))
    if a.skip_existing:
        ids = [g for g in ids if not os.path.exists(os.path.join(a.out, "records", f"{g}.json.gz"))]
    prog = open(os.path.join(a.out, f"progress_{a.tag}.log"), "a", buffering=1)
    prog.write(f"{now()} start tag={a.tag} n={len(ids)} concurrency={a.concurrency} snapshot={a.snapshot}\n")
    t0 = time.time()
    res = []
    with ThreadPoolExecutor(a.concurrency) as ex, \
            open(os.path.join(a.out, f"failures_{a.tag}.jsonl"), "a", buffering=1) as ff:
        for r in ex.map(lambda g: one(g, a.out, a.snapshot, a.tag), ids):
            res.append(r)
            if not r["ok"] and not r.get("stopped"):
                ff.write(json.dumps(r) + "\n")
            if len(res) % 500 == 0 or len(res) == len(ids):
                okn = sum(x["ok"] for x in res)
                el = time.time() - t0
                prog.write(f"{now()} {len(res)}/{len(ids)} ok={okn} failed={len(res) - okn} "
                           f"elapsed={el / 3600:.2f}h rate={len(res) / el:.2f}/s\n")
    ok = [r for r in res if r["ok"]]
    stopped = sum(1 for r in res if r.get("stopped"))
    wall = time.time() - t0
    summ = {"tag": a.tag, "snapshot": a.snapshot, "concurrency": a.concurrency, "n": len(ids),
            "ok": len(ok), "failed": len(res) - len(ok) - stopped, "stopped": stopped,
            "wall_s": round(wall, 1), "genomes_per_s": round(len(ids) / wall, 3) if wall else None,
            "rows": sum(r["n_rows"] for r in ok), "raw_bytes": sum(r["raw_bytes"] for r in ok),
            "gz_bytes": sum(r["gz_bytes"] for r in ok),
            "started": time.strftime("%Y-%m-%d %H:%M:%S %Z", time.localtime(t0)), "ended": now()}
    json.dump(summ, open(os.path.join(a.out, f"summary_{a.tag}.json"), "w"), indent=1)
    prog.write(f"{now()} done {json.dumps(summ)}\n")
    print(json.dumps(summ))


if __name__ == "__main__":
    main()
