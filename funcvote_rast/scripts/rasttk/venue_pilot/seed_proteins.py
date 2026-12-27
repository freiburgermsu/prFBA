#!/usr/bin/env python
"""SEED tutorial server (tutorial.theseed.org genome_annotation, GenomeAnnotation.run_pipeline) on a
genome's OWN BV-BRC proteins (one feature per PATRIC CDS, id = patric_id), unsplit function strings.
Routes (stage lists):
  A1 = RastClient's route (kmer_v2; similarity annotate_hypothetical_only) = ModelSEEDpy
  A2 = BV-BRC's protein stages in BV-BRC order (kmer_v2; phage null-only; similarity null-only;
       annotate_special_proteins; annotate_families_patric; annotate_null_to_hypothetical)
Writes out/<route>/<gid>.json.gz {gid, route, stages, called_at, seconds, features:[{id, function,
family_assignments?}], analysis_events}. Public BV-BRC proteins only."""
import gzip, json, os, sys, time
from modelseedpy.core.rpcclient import RPCClient
URL = "https://tutorial.theseed.org/services/genome_annotation"
ROUTES = {
 "A1": [{"name": "annotate_proteins_kmer_v2", "kmer_v2_parameters": {}},
        {"name": "annotate_proteins_similarity", "similarity_parameters": {"annotate_hypothetical_only": 1}}],
 "A2": [{"name": "annotate_proteins_kmer_v2", "kmer_v2_parameters": {}},
        {"name": "annotate_proteins_phage", "phage_parameters": {"annotate_null_only": 1}},
        {"name": "annotate_proteins_similarity", "similarity_parameters": {"annotate_null_only": 1}},
        {"name": "annotate_special_proteins"},
        {"name": "annotate_families_patric"},
        {"name": "annotate_null_to_hypothetical"}],
}
BASE = os.path.expanduser("~/prfba_funcvote/venue_pilot")

def run(gid, route, timeout=3600):
    outd = os.path.join(BASE, "out", route); os.makedirs(outd, exist_ok=True)
    p = os.path.join(outd, f"{gid}.json.gz")
    if os.path.exists(p):
        return p
    inp = json.load(gzip.open(os.path.join(BASE, "inputs", f"{gid}.proteins.json.gz")))
    feats = [{"id": r["patric_id"], "type": "CDS", "protein_translation": inp["seq"][r["aa_sequence_md5"]]}
             for r in inp["rows"] if r.get("aa_sequence_md5") in inp["seq"]]
    genome = {"id": gid, "scientific_name": "pilot genome", "domain": "Bacteria", "genetic_code": 11,
              "features": feats}
    cli = RPCClient(URL); cli.timeout = timeout
    t = time.time()
    res = cli.call("GenomeAnnotation.run_pipeline", [genome, {"stages": ROUTES[route]}])
    sec = round(time.time() - t, 1)
    g = res[0] if isinstance(res, list) else res
    keep = []
    for f in g.get("features", []):
        d = {"id": f.get("id"), "function": f.get("function")}
        if f.get("family_assignments"): d["family_assignments"] = f["family_assignments"]
        keep.append(d)
    rec = {"genome_id": gid, "route": route, "stages": ROUTES[route], "url": URL,
           "called_at": time.strftime("%Y-%m-%d %H:%M:%S %Z"), "seconds": sec, "n_sent": len(feats),
           "features": keep, "analysis_events": g.get("analysis_events")}
    with gzip.open(p + ".tmp", "wt") as fh: json.dump(rec, fh)
    os.replace(p + ".tmp", p)
    return p

if __name__ == "__main__":
    for gid in sys.argv[1].split(","):
        for route in sys.argv[2].split(","):
            try:
                p = run(gid, route); r = json.load(gzip.open(p))
                nf = sum(1 for f in r["features"] if f.get("function"))
                nfam = sum(1 for f in r["features"] if f.get("family_assignments"))
                print(gid, route, "sent", r["n_sent"], "with_function", nf, "with_family", nfam, f"{r['seconds']}s", flush=True)
            except Exception as e:
                print(gid, route, "ERROR", type(e).__name__, str(e)[:400], flush=True)
