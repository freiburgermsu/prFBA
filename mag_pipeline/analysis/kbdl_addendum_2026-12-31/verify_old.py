#!/usr/bin/env python3
"""Check A2 of PLAN.md: the 15 KBDL archives of 12-08 are still there and unchanged (GET only, no writes to KBDL).

For each archive in runs/novel_mag_db/kbdl/ledger.json: GET /objects/{id} must answer 200 with a private GenomeArchive,
and GET /objects/{id}/files must list exactly the 12-08 plan's members with their sizes. The token is read from stdin and
never written anywhere. Object ids go only to the gitignored runs/ folder; the tracked summary carries archive names.
Usage: verify_old.py [--base http://localhost:18791] < ~/.kbase/token   (through a unit's StandardInput=file:)
"""
import argparse, csv, datetime, json, os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
MP = os.path.dirname(os.path.dirname(HERE))
OLD = os.path.join(MP, "runs", "novel_mag_db", "kbdl")
PRIVATE_OUT = os.path.join(MP, "runs", "novel_mag_db_adopted", "kbdl", "evidence", "a2_old_archives_with_ids.json")
PUBLIC_OUT = os.path.join(HERE, "evidence", "a2_old_archives.json")


def now():
    return datetime.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %Z")


def main(base):
    import requests
    token = sys.stdin.read().strip()
    if not token:
        raise SystemExit("no token on stdin")
    S = requests.Session()
    S.headers["Authorization"] = f"Bearer {token}"
    S.headers["User-Agent"] = "prFBA-research-client/1.0"

    def get(path):
        for i in range(6):
            try:
                r = S.get(base + path, timeout=120)
            except requests.RequestException as e:
                print(f"  WARN GET: {e!s:.120}; retry", flush=True)
                time.sleep(10 * 2 ** i)
                continue
            if r.status_code >= 500:
                time.sleep(10 * 2 ** i)
                continue
            return r
        raise SystemExit("GET: giving up")

    led = json.load(open(os.path.join(OLD, "ledger.json")))
    plan = {}
    for r in csv.DictReader(open(os.path.join(OLD, "archive_plan.tsv")), delimiter="\t"):
        plan.setdefault(r["archive_name"], {})[r["member_name"]] = int(r["size_bytes"])
    rows = []
    for name in sorted(led["archives"]):
        oid = led["archives"][name]["object_id"]
        o = get(f"/objects/{oid}")
        ok_obj = o.status_code == 200
        j = o.json() if ok_obj else {}
        typ, vis = j.get("object_type"), j.get("visibility")
        files = {f["name"]: f.get("size_bytes") for f in get(f"/objects/{oid}/files").json()} if ok_obj else {}
        same = files == plan[name]
        rows.append(dict(archive=name, object_id=oid, status=o.status_code, object_type=typ, visibility=vis,
                         n_files=len(files), n_plan=len(plan[name]), files_equal=same,
                         ok=ok_obj and typ == "GenomeArchive" and vis == "private" and same))
        print(f"[{now()}] {name}: {o.status_code} {typ}/{vis} files {len(files)}/{len(plan[name])} equal={same}",
              flush=True)
    summary = dict(checked=now(), n=len(rows), n_ok=sum(r["ok"] for r in rows),
                   result="PASS" if rows and all(r["ok"] for r in rows) and len(rows) == 15 else "FAIL")
    os.makedirs(os.path.dirname(PRIVATE_OUT), exist_ok=True)
    json.dump(dict(summary, rows=rows), open(PRIVATE_OUT, "w"), indent=1)
    os.makedirs(os.path.dirname(PUBLIC_OUT), exist_ok=True)
    json.dump(dict(summary, rows=[{k: v for k, v in r.items() if k != "object_id"} for r in rows]),
              open(PUBLIC_OUT, "w"), indent=1)
    print(f"[{now()}] A2 remote: {summary['n_ok']}/{summary['n']} ok -> {summary['result']}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="http://localhost:18791")
    main(ap.parse_args().base)
