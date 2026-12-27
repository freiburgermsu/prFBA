#!/usr/bin/env python
"""The upload gates of upload_kbase_genomes.py on a STAGED build, offline (2026-12-24, PrGR).

Runs main()'s steps up to the token read, in the same order and with the same calls:
require_declared_sources (the stamp gate), pricing_meta, require_own_patric_ids (the feature
gate), require_committed_vote_build in dry-run mode (it only warns), then builds the KBase
object data, workspace metadata and provenance of a sample of genomes, and the GenomeSet
description, and writes them to --out for reading. Nothing is uploaded: the token file can not be
opened (open() of it raises) and no socket can be made (socket.socket raises), so a code path
that tried would fail here instead of reaching KBase.

    python offline_gate.py --genome-dir SYN --out GATE.json [--sample 12]
"""
import argparse
import builtins
import json
import os
import socket
import sys

TREE = "/home/freiburger/Documents/prFBA-fvdom"
sys.path.insert(0, TREE)
os.chdir(TREE)
import upload_kbase_genomes as U   # noqa: E402

assert os.path.dirname(os.path.abspath(U.__file__)) == TREE, U.__file__

_open = builtins.open


def _guarded_open(f, *a, **k):
    if os.path.abspath(str(f)) == os.path.abspath(os.path.expanduser(U.TOKEN_FILE)):
        raise RuntimeError("offline_gate: the KBase token file must not be read")
    return _open(f, *a, **k)


class _NoSocket(socket.socket):
    def __init__(self, *a, **k):
        raise RuntimeError("offline_gate: no network")


builtins.open = _guarded_open
socket.socket = _NoSocket


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--sample", type=int, default=12)
    ap.add_argument("--gate-workers", type=int, default=4)
    a = ap.parse_args()
    gdir = os.path.abspath(a.genome_dir)
    manifest = json.load(open(os.path.join(gdir, "synthetic_genome_manifest.json")))
    man_meta = manifest.get("_meta", {})
    annotation, content = man_meta.get("annotation"), man_meta.get("content")
    sources = U.require_declared_sources(man_meta, gdir)
    pfunc_meta = U.pricing_meta(man_meta)
    gene_data = man_meta.get("gene_data") or "not recorded in the manifest"
    gate = U.require_own_patric_ids(gdir, manifest, workers=a.gate_workers, return_digests=True)
    relatives = gate.get("relatives") or {}
    sel_path = os.path.abspath(man_meta["selection"])
    sel = json.load(open(sel_path)); sel_meta = sel.pop("_meta", {})
    hits_path = sel_meta.get("generated_from")
    prov_path = os.path.join(gdir, "mapping_provenance.json")
    prov = json.load(open(prov_path)) if os.path.exists(prov_path) else {}
    commit = ((prov.get("pipeline") or {}).get("git") or {}).get("commit") or "unknown"
    committed = {"ok": True}
    try:
        U.require_committed_vote_build(content, prov, gdir, dry_run=True)
    except SystemExit as e:
        committed = {"ok": False, "message": str(e)}
    built = [x for x in manifest if not x.startswith("_") and manifest[x].get("status") == "built"]

    # sample: the most abundant built genomes, then built ones the filter changed
    by_ab = sorted(built, key=lambda x: -(sel.get(x, {}).get("rel_ab") or 0))
    filt = [x for x in by_ab if (sel.get(x, {}).get("domain_filter") or {}).get("hits_dropped")]
    pick = list(dict.fromkeys(by_ab[: a.sample // 2] + filt[: a.sample - a.sample // 2]))
    objs, missing_text = {}, []
    for asv in pick:
        raw = json.load(open(os.path.join(gdir, f"{asv}.json")))
        s, m = sel.get(asv, {}), manifest[asv]
        data = U.to_kbase_genome(raw, asv=asv, sel=s, man=m, commit=commit, keep_extra_keys=True,
                                 pfunc_meta=pfunc_meta, annotation=annotation, dataset=None,
                                 content=content)
        meta = U.ws_meta(asv, s, m, commit, s.get("rel_ab"), pfunc_meta=pfunc_meta,
                         annotation=annotation, content=content, relatives=relatives.get(asv),
                         gene_data=gene_data)
        provn = U.ws_provenance(asv, s, prov, commit, hits_path, sel_path, gdir,
                                pfunc_meta=pfunc_meta, annotation=annotation, content=content,
                                entry_content=m.get("content"),
                                donor_genomes=U._donor_genomes(gdir, asv, content, m),
                                relatives=relatives.get(asv), gene_data=gene_data)
        if "domain_filter" not in json.dumps(meta) or "domain-filter" not in json.dumps(provn):
            missing_text.append(asv)
        objs[asv] = {"name": U.object_name(asv), "meta": meta, "provenance": provn,
                     "n_features": len(data.get("features") or []),
                     "taxonomy": data.get("taxonomy"), "scientific_name": data.get("scientific_name")}
    desc = U.genomeset_description(man_meta, len(built), commit, gdir)
    out = {"genome_dir": gdir, "sources": sorted(sources) if sources else sources,
           "stamp_gate": "passed", "feature_gate": {k: v for k, v in gate.items()
                                                     if k not in ("digests", "relatives")},
           "n_digests": len(gate.get("digests") or {}), "committed_gate": committed,
           "commit_in_provenance": commit, "n_built": len(built),
           "genomeset_description": desc, "sample": objs,
           "sample_without_filter_text": missing_text}
    json.dump(out, open(a.out, "w"), indent=1, default=str)
    print(json.dumps({k: v for k, v in out.items() if k not in ("sample",)}, indent=1, default=str))
    if missing_text or "domain filter" not in desc:
        raise SystemExit("offline_gate: a sample genome or the GenomeSet text does not name the filter")


if __name__ == "__main__":
    main()
