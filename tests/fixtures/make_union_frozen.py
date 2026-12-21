"""Freeze the PRE-PORT (prFBA 19ea8ac) union outputs the vote tests compare against
(tests/fixtures/union_frozen_19ea8ac.json):
  texts   upload_kbase_genomes.to_kbase_genome / ws_meta / ws_provenance,
          pfunc_estimator.probability_description and write_mapping_provenance.build_method_text
          for 18 union cases (estimator none/kn/e3 x annotation none/BV-BRC x entry pfunc
          none/applied/not applied), with min_n pinned at 2: the texts the SHIPPED builds'
          manifests (_meta.pfunc.min_n = 2) must keep whatever the default becomes;
  builds  sha256 of every per-ASV build file (root and genome_objects as written;
          provenance as sorted-key JSON, since its function_prevalence key order follows the
          string hash seed, as it always has) and of the manifest entries of the vote tests' synthetic world built by the 19ea8ac serial and
          parallel builders (no --content), tmp path normalised to <TMP>:
            kn_{ser,par}    --pfunc kn
            e3_{ser,par}    --pfunc e3 --pfunc-min-n 2  (the pre-2026-12-17 released default)
            e3n1_{ser,par}  --pfunc e3 --pfunc-min-n 1  (what the new default must reproduce:
                            E3 at every selection size, Andrew 2026-12-17 -- frozen from the OLD
                            code run with the flag, so the new default's n = 1 values are not
                            compared against themselves)
The 19ea8ac modules are read with `git show` (read-only) into a temporary directory and run
in a subprocess; the world (SOURCES, PGFAM_CACHE, AUDIT ...) is taken from
tests/test_consensus_vote.py, so the fixture follows that file.

Usage: ~/Documents/py_venv/bin/python tests/fixtures/make_union_frozen.py [TMPDIR]"""
import copy, hashlib, json, os, subprocess, sys, tempfile, time

COMMIT = "19ea8ac"
FILES = ("upload_kbase_genomes.py", "write_mapping_provenance.py", "pfunc_estimator.py",
         "build_synthetic_genomes.py", "build_synthetic_genomes_parallel.py",
         "select_references.py", "prefetch_gene_families.py")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT_FIXTURE = os.path.join(HERE, "union_frozen_19ea8ac.json")


def dump_world(path):
    sys.path.insert(0, os.path.join(ROOT, "tests"))
    sys.path.insert(0, ROOT)
    import test_consensus_vote as T
    P = T.P
    # min_n is pinned at 2 (the released value up to 2026-12-17): these are the texts the
    # SHIPPED manifests (_meta.pfunc.min_n = 2) must keep for ever, whatever the default is.
    e3 = {**P.estimator_metadata(min_n=2), "min_n": 2}
    kn = {**P.estimator_metadata(mode="kn", min_n=2), "min_n": 2}
    cases = []
    for pm in (None, kn, e3):
        for ann in (None, P.ANNOTATION_STAMP):
            for mp in (None, {"applied": True}, {"applied": False, "reason": "n_built 1 < min_n 2"}):
                cases.append({"pfunc_meta": pm, "annotation": ann, "entry_pfunc": mp})
    w = {"SOURCES": T.SOURCES, "PGFAM_CACHE": T.PGFAM_CACHE, "AUDIT": T.AUDIT, "BUILT": list(T.BUILT),
         "CATALOGUE_GENOMES": T.CATALOGUE,
         "text_cases": cases,
         "sel": {"selected": [{"genome_id": "1.1", "organism": "o", "identity": 0.99, "role": "anchor",
                               "taxon_id": 1}], "tier": "species", "best_identity": 0.99, "flags": [],
                 "asv_len": 400},
         "prov": {"pipeline": {"git": {"commit": "c"}}},
         "g0": {"features": [{"id": "f1", "functions": ["x"], "probability": 0.5, "aliases": []}], "cdss": []}}
    json.dump(w, open(path, "w"), indent=1)


def old_run(OLD, WORLD, OUT):
    sys.path.insert(0, OLD)
    import pfunc_estimator as P
    import upload_kbase_genomes as U
    import write_mapping_provenance as W
    import build_synthetic_genomes as BSG
    import build_synthetic_genomes_parallel as BSGP
    for m in (P, U, W, BSG, BSGP):
        assert os.path.dirname(os.path.abspath(m.__file__)) == os.path.abspath(OLD), m.__file__
    BSG._patch_taxonomy_viz()
    w = json.load(open(WORLD))
    res = {"generated_from": "prFBA 19ea8ac (pre-port), tests/fixtures/make_union_frozen.py", "texts": [], "builds": {}}
    # ---- (a) texts
    U.now_kbase = lambda: "2026-01-01T00:00:00+0000"
    sys.argv = ["upload_kbase_genomes.py", "--frozen"]
    for case in w["text_cases"]:
        pm, ann, mp = case["pfunc_meta"], case["annotation"], case["entry_pfunc"]
        man = {"n_features": 1, "n_equivalent_genomes": 0, **({"pfunc": mp} if mp else {})}
        s, prov = w["sel"], w["prov"]
        out = {"to_kbase_genome": U.to_kbase_genome(copy.deepcopy(w["g0"]), asv="a", sel=s, man=man, commit="c",
                                                    pfunc_meta=pm, annotation=ann),
               "ws_meta": U.ws_meta("a", s, man, "c", 0.1, pfunc_meta=pm, annotation=ann),
               "ws_provenance": U.ws_provenance("a", s, prov, "c", "h", "s", "/g", pfunc_meta=pm, annotation=ann),
               "probability_description": P.probability_description(pm, mp),
               "build_method_text": W.build_method_text({"pfunc": pm, "annotation": ann})}
        res["texts"].append({"case": case, "out": out})
    # ---- (b) builds
    tmp = tempfile.mkdtemp(prefix="old19_world_", dir=os.path.dirname(os.path.abspath(OUT)))
    cache = os.path.join(tmp, "genome_cache"); os.makedirs(cache)
    for g, s_ in w["SOURCES"].items():
        open(os.path.join(cache, f"{g}.json"), "w").write(json.dumps(s_))
    pg = os.path.join(tmp, "pgfam_cache.json"); open(pg, "w").write(json.dumps(w["PGFAM_CACHE"]))
    st = os.stat(pg)
    cat = os.path.join(tmp, "catalogue.json")
    open(cat, "w").write(json.dumps({"_meta": {"source_cache_size": st.st_size,
        "source_cache_mtime": time.strftime("%Y-%m-%dT%H:%M:%S%z", time.localtime(st.st_mtime))},
        "genomes": w["CATALOGUE_GENOMES"], "taxa": {}}))
    selp = os.path.join(tmp, "selection.json")
    open(selp, "w").write(json.dumps({"_meta": {"gene_data": "bvbrc"}, **w["AUDIT"]}))
    for key, pf, extra in (("e3", "e3", ["--pfunc-min-n", "2"]), ("kn", "kn", []),
                           ("e3n1", "e3", ["--pfunc-min-n", "1"])):
        for par in (False, True):
            out = os.path.join(tmp, f"{key}_{'par' if par else 'ser'}")
            common = ["--selection", selp, "--out-dir", out, "--genome-cache-dir", cache, "--pfunc", pf,
                      "--pfunc-pgfam-cache", pg, "--pfunc-catalogue", cat, "--pfunc-no-fetch", *extra,
                      "--content", "union"]     # explicit since the default became vote (2026-12-20)
            sys.argv = (["build_synthetic_genomes_parallel.py", *common, "--procs", "2", "--io-workers", "2"]
                        if par else ["build_synthetic_genomes.py", *common])
            os.chdir(tmp)
            (BSGP.main if par else BSG.main)()
            d = {}
            for asv in w["BUILT"]:
                for k in ("root", "genome_objects", "provenance"):
                    p = os.path.join(out, *([] if k == "root" else [k]), f"{asv}.json")
                    b = open(p, "rb").read().replace(tmp.encode(), b"<TMP>")
                    if k == "provenance":   # function_prevalence's key order follows set
                        b = json.dumps(json.loads(b), sort_keys=True).encode()  # iteration (hash seed)
                    d[f"{asv}/{k}"] = hashlib.sha256(b).hexdigest()
            man = json.load(open(os.path.join(out, "synthetic_genome_manifest.json")))
            man = {a: e for a, e in man.items() if a != "_meta"}
            d["manifest_entries"] = hashlib.sha256(
                json.dumps(man, sort_keys=True).replace(tmp, "<TMP>").encode()).hexdigest()
            res["builds"][f"{key}_{'par' if par else 'ser'}"] = d
    json.dump(res, open(OUT, "w"), indent=1, sort_keys=True)
    print("tmp", tmp)


def main():
    base = sys.argv[1] if len(sys.argv) > 1 else None
    tmp = tempfile.mkdtemp(prefix="union_frozen_", dir=base)
    old = os.path.join(tmp, "old")
    os.makedirs(old)
    for f in FILES:
        src = subprocess.run(["git", "-C", ROOT, "show", f"{COMMIT}:{f}"], check=True,
                             capture_output=True).stdout
        open(os.path.join(old, f), "wb").write(src)
    world = os.path.join(tmp, "world.json")
    dump_world(world)
    out = os.path.join(tmp, "frozen.json")
    subprocess.run([sys.executable, os.path.abspath(__file__), "--old-run", old, world, out],
                   check=True, cwd=tmp)
    res = json.load(open(out))
    res["generated_from"] = (f"prFBA {COMMIT} (pre-port) via tests/fixtures/make_union_frozen.py, "
                             f"{time.strftime('%Y-%m-%d')}")
    json.dump(res, open(OUT_FIXTURE, "w"), indent=1, sort_keys=True)
    print(f"wrote {OUT_FIXTURE} ({len(res['texts'])} text cases, {len(res['builds'])} builds); "
          f"scratch {tmp}")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--old-run":
        old_run(*sys.argv[2:5])
    else:
        main()
