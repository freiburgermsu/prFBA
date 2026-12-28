"""Step-7 header pass, independent test: after `step7_headers apply`, are production's step-7 files the files a full
pipeline rebuild of the same sample writes?

The header check (step7_headers check) compares each corrected file with a rebuild that step7_headers itself makes.
This script compares instead with a run whose step 7 the pipeline built from scratch, with no reuse
(R2_restored_D_shore.rf_control, 12-27: same build code as the header check). For every key that is built in
both runs it compares, byte for byte, the genome file, the genome object and the taxonomy record; the provenance
record as JSON (its bytes are not compared: synth writes a dict whose key order follows Python's hash seed, so two
builds of the same key give the same JSON in another order; the genome, object and taxonomy bytes do not depend on
it, tested with PYTHONHASHSEED 1, 2, 3 on 2026-12-28); and the progress.json and manifest.json entries (header
copies, and the sha256 stamps of the genome and object files; the provenance stamp only when the JSON differs).

    ~/Documents/py_venv/bin/python mag_pipeline/analysis/refine_first_merge/header_vs_rebuild.py \
        --prod mag_pipeline/runs/salterns_all/R2_restored_D_shore.combined_031 \
        --ref mag_pipeline/runs/salterns_rf/R2_restored_D_shore.rf_control --out OUT.json

Read only. Exit 0 when every shared key is equal in every compared part.
"""
import argparse
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
from mag_pipeline import common as C  # noqa: E402
from mag_pipeline import fragments as FR  # noqa: E402
from mag_pipeline import step7_headers as H  # noqa: E402


def _sha(b):
    return hashlib.sha256(b).hexdigest() if b is not None else None


def _read(p):
    if not os.path.isfile(p):
        return None
    with open(p, "rb") as fh:
        return fh.read()


def side(run):
    P = FR.paths(os.path.abspath(run))
    prog = C.read_json(P["progress"])
    man = C.read_json(P["manifest"])
    return {"synth": P["synth"], "entries": prog.get("entries") or {}, "manifest": man}


def code_of(run):
    s = C.read_json(os.path.join(os.path.abspath(run), "fragments", "summary.json"))
    return FR._build_code(s.get("code") or {})


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--prod", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    A, B = side(a.prod), side(a.ref)
    built = lambda S: {k for k, e in S["entries"].items() if (e or {}).get("status") == FR.BUILT}  # noqa: E731
    ka, kb = built(A), built(B)
    shared = sorted(ka & kb)
    counts, bad, prov_bytes = {}, [], 0
    for key in shared:
        ea, eb = A["entries"][key], B["entries"][key]
        diffs = []
        for role in ("genome", "genome_object", "taxonomy"):
            ra, rb = H.key_rels(key, ea)[role], H.key_rels(key, eb)[role]
            if _read(os.path.join(A["synth"], ra)) != _read(os.path.join(B["synth"], rb)):
                diffs.append(f"{role} bytes")
        pa = os.path.join(A["synth"], ea.get("provenance_file") or os.path.join("provenance", f"{key}.json"))
        pb = os.path.join(B["synth"], eb.get("provenance_file") or os.path.join("provenance", f"{key}.json"))
        prov_same = (C.read_json(pa) if os.path.isfile(pa) else None) == (C.read_json(pb) if os.path.isfile(pb) else None)
        if not prov_same:
            diffs.append("provenance JSON")
        elif _read(pa) != _read(pb):
            prov_bytes += 1           # same JSON, other key order: the build's dict order follows the hash seed
        ed = H.entry_diff(ea, eb)
        if ed:
            diffs.append("progress entry: " + ",".join(ed))
        for where, xa, xb in (("progress", ea, eb), ("manifest", A["manifest"].get(key), B["manifest"].get(key))):
            for k in H.ENTRY_COPIES:
                if (xa or {}).get(k) != (xb or {}).get(k):
                    diffs.append(f"{where} {k}")
            for role in ("genome", "genome_object", "provenance"):
                if role == "provenance" and prov_same:
                    continue          # its stamp is the sha256 of the file's bytes (key order, see above)
                sa = (((xa or {}).get("files") or {}).get(role) or {})
                sb = (((xb or {}).get("files") or {}).get(role) or {})
                if (sa.get("sha256"), sa.get("size")) != (sb.get("sha256"), sb.get("size")):
                    diffs.append(f"{where} stamp {role}")
        st = "equal" if not diffs else "differs"
        counts[st] = counts.get(st, 0) + 1
        if diffs:
            bad.append({"key": key, "diffs": diffs})
    ca, cb = code_of(a.prod), code_of(a.ref)
    rec = {"prod": os.path.abspath(a.prod), "ref": os.path.abspath(a.ref),
           "built_prod": len(ka), "built_ref": len(kb), "shared": len(shared),
           "only_prod": sorted(ka - kb), "only_ref": sorted(kb - ka),
           "status_of_only_prod_in_ref": {k: (B["entries"].get(k) or {}).get("status") for k in sorted(ka - kb)},
           "status_of_only_ref_in_prod": {k: (A["entries"].get(k) or {}).get("status") for k in sorted(kb - ka)},
           "counts": counts, "differs": bad[:200], "n_differs": len(bad),
           "provenance_same_json_other_bytes": prov_bytes,
           "build_code_prod_summary": ca, "build_code_ref_summary": cb, "build_code_now": H.build_code(),
           "header_fix_prod": (A["manifest"].get("_meta") or {}).get("header_fix"),
           "recorded": C.now_ct()}
    with open(a.out, "w") as fh:
        json.dump(rec, fh, indent=1)
    print(json.dumps({k: rec[k] for k in ("built_prod", "built_ref", "shared", "counts", "n_differs",
                                          "provenance_same_json_other_bytes")}))
    print("only in prod:", rec["status_of_only_prod_in_ref"])
    print("only in ref:", rec["status_of_only_ref_in_prod"])
    for x in bad[:10]:
        print("DIFF", x["key"], x["diffs"])
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
