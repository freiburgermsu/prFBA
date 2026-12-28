"""Option C of the refine-first merge (taxfold, 2026-12-27): keep a step-7 genome's gene content and correct only
the header fields the converter's taxonomy rule sets, without building the genome again. A measurement tool, not a
pipeline stage.

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/refine_first_merge/header_redo.py RUN OUT [--write]
        [--keys N] [--compare REBUILT_RUN] [--json OUT.json]

For every built key of RUN's step 7 (fragments/synth/progress.json), in the build's source order (provenance
'genomes'): the source genomes are read from the genome cache (build_synthetic_genomes.load_source_genome, read only;
a missing cache file is reported, never fetched), the converter of this process (bvbrc_to_kbase_genome, imported as
build_synthetic_genomes does) aggregates their taxonomy into OUT/taxonomies/<key>.json, and the genome copy
(<key>.json) and genome_objects/<key>.json get the header fields that create_synthetic_genome sets from it:
taxonomy (the consensus string), scientific_name (the taxonomy record's, else the key), domain (the consensus
domain, else 'Unknown') and warnings (the template's first warning, then the taxonomy warning when there is one, then
the file's later warnings). Nothing else of the file is touched, and it is written back with the formatting it was
read with (checked: the old bytes must round-trip). With --write the files go to OUT (OUT/<key>.json,
OUT/genome_objects/<key>.json); without it they are serialized only, to time the work without the disk. With
--compare REBUILT_RUN each corrected file is compared by sha256 with the same key's file in a run that built the
genome again with this converter (the gate's control). Reads RUN and the genome cache only; writes only under OUT.
"""
import argparse
import hashlib
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PRFBA = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, PRFBA)

import build_synthetic_genomes as BSG  # noqa: E402  (imports the converter as KB, patches nothing yet)
from mag_pipeline import common as C  # noqa: E402

HEADER = ("taxonomy", "scientific_name", "domain", "warnings")
FORMATS = ({}, {"indent": 2}, {"indent": 4})


def _sha(b):
    return hashlib.sha256(b).hexdigest()


def _fmt(text):
    """The json.dumps keyword set that writes text back byte for byte, or None."""
    obj = json.loads(text)
    for kw in FORMATS:
        if json.dumps(obj, **kw) == text:
            return obj, kw
    return obj, None


def new_header(conv, key, sources, tax_dir):
    """The header fields create_synthetic_genome sets from aggregate_taxonomies (taxonomy=None)."""
    consensus_str, d = conv.aggregate_taxonomies(genomes=sources, asv_id=key, output_dir=tax_dir)
    cons = (d or {}).get("consensus") or {}
    return {"taxonomy": consensus_str, "scientific_name": (d or {}).get("scientific_name") or key,
            "domain": cons.get("domain") or "Unknown", "warning": (d or {}).get("warning")}


def apply_header(obj, h):
    out = dict(obj)                       # same key order: the template's
    out["taxonomy"], out["scientific_name"], out["domain"] = h["taxonomy"], h["scientific_name"], h["domain"]
    w = list(obj.get("warnings") or [])
    out["warnings"] = w[:1] + ([h["warning"]] if h["warning"] else []) + w[1:]
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("out")
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--keys", type=int, help="only the first N keys (sorted)")
    ap.add_argument("--compare", metavar="REBUILT_RUN")
    ap.add_argument("--json")
    a = ap.parse_args(argv)
    if a.compare and not os.path.isdir(a.compare):   # e.g. a gate test run deleted on 2026-12-28
        raise SystemExit(f"header_redo: --compare {a.compare} is not a folder")
    BSG._patch_taxonomy_viz()            # as synth.build: no per-key PNG
    conv = BSG.KB.LocalGenomeConverter()
    synth = os.path.join(os.path.abspath(a.run), "fragments", "synth")
    out = os.path.abspath(a.out)
    if os.path.realpath(out).startswith(os.path.realpath(synth)):
        raise SystemExit("OUT must not be inside RUN's synth/")
    for d in ("taxonomies", "genome_objects"):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    entries = C.read_json(os.path.join(synth, "progress.json"))["entries"]
    keys = sorted(k for k, e in entries.items() if (e or {}).get("status") == "built")
    if a.keys:
        keys = keys[:a.keys]
    reb = os.path.join(os.path.abspath(a.compare), "fragments", "synth") if a.compare else None
    t = {"sources": 0.0, "aggregate": 0.0, "rewrite": 0.0, "write": 0.0, "compare": 0.0}
    n = {"keys": len(keys), "done": 0, "missing_source": 0, "no_roundtrip": 0, "bytes_written": 0,
         "sources_loaded": 0}
    cmp = {"equal": 0, "differ": 0, "missing": 0, "examples_differ": []}
    cache = {}
    t0 = time.time()
    for i, k in enumerate(keys):
        s0 = time.time()
        gids = C.read_json(os.path.join(synth, "provenance", f"{k}.json"))["genomes"]
        srcs, miss = [], False
        for g in gids:
            if g not in cache:
                p = os.path.join(C.GENOME_CACHE, f"{g}.json")
                if not os.path.isfile(p):
                    miss = True
                    break
                full = BSG.load_source_genome(p)
                # aggregate_taxonomies reads only the lineage fields: keep those, not the features
                cache[g] = {x: full.get(x) for x in ("id", "taxonomy", "taxon_id", "taxid", "ncbi_taxid", "taxon_lineage_names",
                                                       "taxon_lineage_ranks", "scientific_name") if x in full}
                n["sources_loaded"] += 1
            srcs.append(cache[g])
        t["sources"] += time.time() - s0
        if miss:
            n["missing_source"] += 1
            continue
        s0 = time.time()
        h = new_header(conv, k, srcs, os.path.join(out, "taxonomies"))
        t["aggregate"] += time.time() - s0
        files = {}
        for rel in (f"{k}.json", f"genome_objects/{k}.json"):
            s0 = time.time()
            with open(os.path.join(synth, rel)) as fh:
                text = fh.read()
            obj, kw = _fmt(text)
            if kw is None:
                n["no_roundtrip"] += 1
                kw = {}
            b = json.dumps(apply_header(obj, h), **kw).encode()
            t["rewrite"] += time.time() - s0
            files[rel] = b
            if a.write:
                s0 = time.time()
                p = os.path.join(out, rel)
                with open(p + ".tmp", "wb") as fh:
                    fh.write(b)
                os.replace(p + ".tmp", p)
                n["bytes_written"] += len(b)
                t["write"] += time.time() - s0
        if reb:
            s0 = time.time()
            files["taxonomies/" + f"{k}.json"] = open(os.path.join(out, "taxonomies", f"{k}.json"), "rb").read()
            ok = True
            for rel, b in files.items():
                q = os.path.join(reb, rel)
                if not os.path.isfile(q):
                    cmp["missing"] += 1
                    ok = None
                    break
                if _sha(open(q, "rb").read()) != _sha(b):
                    ok = False
            if ok:
                cmp["equal"] += 1
            elif ok is False:
                cmp["differ"] += 1
                if len(cmp["examples_differ"]) < 5:
                    cmp["examples_differ"].append(k)
            t["compare"] += time.time() - s0
        n["done"] += 1
        if (i + 1) % 200 == 0:
            print(f"{i + 1}/{len(keys)} keys, {time.time() - t0:.0f} s", flush=True)
    res = {"run": os.path.abspath(a.run), "out": out, "write": a.write, "wall_s": round(time.time() - t0, 1),
           "seconds": {x: round(v, 1) for x, v in t.items()}, "counts": n,
           "compare": cmp if reb else None, "rebuilt_run": os.path.abspath(a.compare) if a.compare else None,
           "converter": {"path": BSG.KB.__file__, "sha256": C.sha256_file(BSG.KB.__file__)},
           "max_rss_kb": __import__("resource").getrusage(__import__("resource").RUSAGE_SELF).ru_maxrss,
           "recorded": C.now_ct()}
    print(json.dumps(res, indent=1))
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(res, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
