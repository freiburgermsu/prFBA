"""Scorer definitions of the venue pilot (score_venues.py) plus the loaders used here."""
import collections, gzip, json, os
O=os.path.expanduser("~/prfba_funcvote/fvwf/fast_vs_full"); V=os.path.expanduser("~/prfba_funcvote/venue_pilot")
src=open(V+"/scripts/score_venues.py").read(); exec(src[:src.index("ids = [l.split")])
IDS=[l.split("\t")[0] for l in open(V+"/inputs/sample.tsv").read().splitlines()[1:]]
NM=json.load(open(V+"/local_rasttk/names.json"))
def gz(p): return json.load(gzip.open(p))
def bvrows(g): return gz(f"{V}/inputs/{g}.proteins.json.gz")["rows"]
def route(r,g): return gz(f"{V}/out/{r}/{g}.json.gz")
def b1(g): return [f for f in route("B1",g)["features"] if f["type"] in ("CDS","peg")]
def simdb(j): return [x[0] for e in j["analysis_events"] if e["tool_name"]=="annotate_proteins_similarity" and "phage" not in json.dumps(e["parameters"]) for x in e["parameters"]]
