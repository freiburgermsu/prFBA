"""Audit the step-6 read sections of the 39 salterns combined_031 runs after the GPU batches (prFBA mag_pipeline,
2026-12-07): backend gpu; classified_pairs == the job's unbinned_pairs; pipeline gate-check exits 0 with state
'applied'; the DB hash equals the job's db_key (the hash at job time). Writes audit_reads.tsv beside this file."""
import json, os, re, subprocess, sys
ROOT = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all"
SNAP = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/code_snapshots/reads_route_2026-12-05/prFBA"
PY = "/home/freiburger/Documents/py_venv/bin/python"
man = [l.split("\t")[0] for l in open("/home/freiburger/Documents/salterns/reassembly_2026/manifest.tsv").read().splitlines()[1:]]
rows, bad = [], 0
for s in man:
    run = f"{ROOT}/{s}.combined_031"
    st = f"{ROOT}/status/{s}.refine.combined_031"
    lane = open(st).read().split()[0] if os.path.exists(st) else "QUEUED"
    if lane != "DONE" or not os.path.exists(f"{run}/recruit/summary.json"):
        rows.append([s, "", "", "", "", "", "", f"PENDING (lane {lane})"])
        continue
    r = (json.load(open(f"{run}/recruit/summary.json")).get("reads") or {})
    jp = f"{run}/recruit/reads/job/job.json"
    job = json.load(open(jp)) if os.path.exists(jp) else {}
    dbh = json.load(open(f"{run}/recruit/db/build_key.json"))["hash"]
    g = subprocess.run([PY, "-m", "mag_pipeline", "pipeline", "gate-check", "--run-dir", run], cwd=SNAP,
                       capture_output=True, text=True)
    m = re.search(r'"state": *"([^"]+)"', g.stdout + g.stderr)
    be, n = (r.get("classify") or {}).get("backend"), r.get("classified_pairs")
    ok = be == "gpu" and n == job.get("unbinned_pairs") and g.returncode == 0 and m and m.group(1) == "applied" \
        and dbh == job.get("db_key")
    bad += not ok
    rows.append([s, str(be), str(n), str(job.get("unbinned_pairs")), str(g.returncode), m.group(1) if m else "?",
                 str(dbh == job.get("db_key")), "OK" if ok else "BAD"])
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "audit_reads.tsv")
with open(out, "w") as fh:
    fh.write("sample\tbackend\tclassified_pairs\tjob_unbinned_pairs\tgate_rc\tgate_state\tdb_key_same\tverdict\n")
    fh.writelines("\t".join(r) + "\n" for r in rows)
pend = sum(r[-1].startswith("PENDING") for r in rows)
print(f"{len(rows) - bad - pend} OK, {bad} BAD, {pend} PENDING -> {out}")
for r in rows:
    print("\t".join(r))
