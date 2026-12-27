#!/usr/bin/env python
"""Layer B1: SEED tutorial server full default workflow (rast-get-default-workflow, fetched
2026-12-20) on a genome's BV-BRC contigs (read-only fetch, genome_sequence). Writes
inputs/<gid>.contigs.json.gz and out/B1/<gid>.json.gz {features: [{id, type, location, function,
protein_md5, family_assignments}], ...}. Public BV-BRC genomes only."""
import gzip, hashlib, json, os, sys, time
sys.path.insert(0, os.path.expanduser("~/prfba_funcvote/scripts"))
import fetch_fv1 as F
from modelseedpy.core.rpcclient import RPCClient
URL = "https://tutorial.theseed.org/services/genome_annotation"
B = os.path.expanduser("~/prfba_funcvote/venue_pilot")
WF = os.path.join(B, "inputs/seed_default_workflow_2026-12-20.json")

def contigs(gid):
    p = os.path.join(B, "inputs", f"{gid}.contigs.json.gz")
    if os.path.exists(p): return json.load(gzip.open(p))
    rows, start = [], 0
    while True:
        q = f"eq(genome_id,{gid})&select(accession,sequence,length)&sort(+accession)&limit(500,{start})&http_accept=application/json"
        page, tot, _ = F.get("https://www.bv-brc.org/api/genome_sequence/?" + q)
        rows += page; start += len(page)
        if len(page) < 500 or (tot is not None and start >= tot): break
    rec = {"genome_id": gid, "fetched_at": F.now(), "contigs": rows}
    with gzip.open(p + ".tmp", "wt") as fh: json.dump(rec, fh)
    os.replace(p + ".tmp", p)
    return rec

def run(gid, sci="pilot genome", domain="Bacteria", timeout=7200, gc=11):
    outd = os.path.join(B, "out", "B1"); os.makedirs(outd, exist_ok=True)
    p = os.path.join(outd, f"{gid}.json.gz")
    if os.path.exists(p): return p
    c = contigs(gid)
    wf = json.load(open(WF))
    genome = {"id": gid, "scientific_name": sci, "domain": domain, "genetic_code": gc,
              "contigs": [{"id": r["accession"], "dna": r["sequence"].lower()} for r in c["contigs"]],
              "features": []}
    cli = RPCClient(URL); cli.timeout = timeout
    t = time.time()
    res = cli.call("GenomeAnnotation.run_pipeline", [genome, wf])
    sec = round(time.time() - t, 1)
    g = res[0] if isinstance(res, list) else res
    feats = []
    for f in g.get("features", []):
        aa = f.get("protein_translation") or ""
        feats.append({"id": f.get("id"), "type": f.get("type"), "location": f.get("location"),
                      "function": f.get("function"),
                      "protein_md5": hashlib.md5(aa.upper().rstrip("*").encode()).hexdigest() if aa else None,
                      "family_assignments": f.get("family_assignments")})
    rec = {"genome_id": gid, "route": "B1", "url": URL, "called_at": F.now(), "seconds": sec,
           "n_contigs": len(c["contigs"]), "genetic_code": gc, "features": feats,
           "analysis_events": [{k: e.get(k) for k in ("tool_name", "execute_time", "hostname")} for e in g.get("analysis_events") or []]}
    with gzip.open(p + ".tmp", "wt") as fh: json.dump(rec, fh)
    os.replace(p + ".tmp", p)
    return p

if __name__ == "__main__":
    for gid in sys.argv[1].split(","):
        t = time.time()
        try:
            r = json.load(gzip.open(run(gid)))
            cds = [f for f in r["features"] if f["type"] in ("CDS", "peg")]
            print(gid, "features", len(r["features"]), "cds", len(cds), "with_fam", sum(1 for f in cds if f["family_assignments"]), f"{r['seconds']}s", flush=True)
        except Exception as e:
            print(gid, "ERROR", type(e).__name__, str(e)[:500], flush=True)
