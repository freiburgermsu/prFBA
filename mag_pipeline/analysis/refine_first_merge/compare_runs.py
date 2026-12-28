"""Compare two runs of one sample stage by stage (the refine-first merge gate, 2026-12-26).

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/refine_first_merge/compare_runs.py A B [--out OUT.json]

A is the reference (production, or the control), B the run checked against it. For every table both runs have,
the rows are compared as multisets after dropping columns that name paths, times or run directories (VOLATILE);
gzipped PAFs and TSVs are compared the same way, line by line; step 7's genome files by sha256, key by key.
A key whose files are not byte-equal is compared again with the converter's header fields masked (HEADER: the
genome and genome_objects copies without their top-level taxonomy, scientific_name, domain and warnings; the
provenance copy whole; taxonomies/<key>.json counted on its own, since the converter alone writes it). Masking
exists because the converter's taxonomy rule changed on 2026-12-16 (codiffusion d4a2463 / 849e0c8 / d1d167c),
after the salterns production step-7 build: "masked equal" = only those header fields differ, "content differs"
= features, probabilities or provenance differ, which would make a linked genome unlike a rebuilt one.
Prints one line per table (equal / differ, with counts) and writes OUT.json with the details. Reads only.
"""
import argparse
import collections
import gzip
import hashlib
import json
import os
import re
import sys

VOLATILE = re.compile(r"(path|created|time|finished|run_dir|seconds|recorded|updated|attempted|checked|"
                      r"sample_file|^file$|_file$|log)", re.I)
TABLES = [
    "recruit/contig_assignments.pregate.tsv", "recruit/contig_assignments.tsv", "recruit/membership_gated.tsv",
    "recruit/call_evidence.tsv", "recruit/read_assignments.parquet",
    "fragments/pool.tsv", "fragments/e1/hits.paf.gz", "fragments/e2/hits.tsv.gz", "fragments/routing.tsv",
    "clusters/work/contigs.paf.gz", "clusters/work/targets.tsv",
    "greedy/mag_credit.tsv", "greedy/clusters.tsv", "greedy/greedy_map.tsv", "greedy/fragment_clusters.parquet",
    "greedy/a1_fragments.parquet", "greedy/b1_fragments.parquet",
    "pool/cluster_qc.tsv", "pool/greedy_fold.tsv",
    "clearinghouse/contig_calls.tsv",
    # added 2026-12-28 (the manuscript session's review): the read profile, where production and the pinned control
    # differ in one row (two equally scoring references in two sylph databases)
    "clearinghouse/reads/profile_joint.tsv", "clearinghouse/reads/read_taxonomy.tsv",
]
BIG = ["clusters/work/reads.paf.gz"]
HEADER = ("taxonomy", "scientific_name", "domain", "warnings")


def _open(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def _sha_lines(lines):
    return collections.Counter(hashlib.sha1(x.encode()).digest() for x in lines)


def _tsv_rows(p, paf=False):
    with _open(p) as fh:
        if paf:
            # minimap2 PAF: 12 fixed columns, then tags; the tags kept are sorted so their order does not matter
            for line in fh:
                f = line.rstrip("\n").split("\t")
                yield "\t".join(f[:12] + sorted(f[12:]))
            return
        head = fh.readline().rstrip("\n").split("\t")
        keep = [i for i, c in enumerate(head) if not VOLATILE.search(c)]
        yield "\t".join(head[i] for i in keep)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            yield "\t".join(f[i] if i < len(f) else "" for i in keep)


def _parquet_rows(p):
    import pandas as pd
    df = pd.read_parquet(p)
    cols = [c for c in df.columns if not VOLATILE.search(str(c))]
    df = df[cols]
    yield "\t".join(map(str, cols))
    for t in df.itertuples(index=False):
        yield "\t".join(map(str, t))


def compare_table(a, b, rel):
    pa, pb = os.path.join(a, rel), os.path.join(b, rel)
    if not (os.path.exists(pa) and os.path.exists(pb)):
        return {"table": rel, "status": "missing", "in_a": os.path.exists(pa), "in_b": os.path.exists(pb)}
    rows = (_parquet_rows if rel.endswith(".parquet") else
            (lambda p: _tsv_rows(p, paf=".paf" in rel)))
    ra, rb = list(rows(pa)), list(rows(pb))
    hdr_a, hdr_b = (ra[0], rb[0]) if ".paf" not in rel else ("", "")
    ca, cb = _sha_lines(ra[1:] if hdr_a else ra), _sha_lines(rb[1:] if hdr_b else rb)
    only_a, only_b = sum((ca - cb).values()), sum((cb - ca).values())
    out = {"table": rel, "status": "equal" if (not only_a and not only_b and hdr_a == hdr_b) else "differ",
           "n_a": sum(ca.values()), "n_b": sum(cb.values()), "only_a": only_a, "only_b": only_b,
           "header_equal": hdr_a == hdr_b}
    if out["status"] == "differ":
        sa = {hashlib.sha1(x.encode()).digest(): x for x in (ra[1:] if hdr_a else ra)}
        sb = {hashlib.sha1(x.encode()).digest(): x for x in (rb[1:] if hdr_b else rb)}
        out["examples_only_a"] = [sa[k][:300] for k in list((ca - cb))[:3]]
        out["examples_only_b"] = [sb[k][:300] for k in list((cb - ca))[:3]]
        if not out["header_equal"]:
            out["header_a"], out["header_b"] = hdr_a, hdr_b
    return out


def _sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def compare_genomes(a, b):
    """Step 7's genome keys: which keys each run has, and for keys in both whether every KEY_FILES file has the same
    sha256 (a linked file is the same inode: equal without reading)."""
    def entries(r):
        p = os.path.join(r, "fragments", "synth", "progress.json")
        return json.load(open(p))["entries"] if os.path.isfile(p) else None
    ea, eb = entries(a), entries(b)
    if ea is None or eb is None:
        return {"table": "fragments/synth genomes", "status": "missing"}
    both = sorted(set(ea) & set(eb))
    same, diff, linked = 0, [], 0
    for k in both:
        ok = True
        for rel in (f"{k}.json", f"provenance/{k}.json", f"genome_objects/{k}.json", f"taxonomies/{k}.json"):
            fa, fb = (os.path.join(r, "fragments", "synth", rel) for r in (a, b))
            if os.path.isfile(fa) != os.path.isfile(fb):
                ok = False
                break
            if not os.path.isfile(fa):
                continue
            if os.path.samefile(fa, fb):
                linked += 1
                continue
            if os.path.getsize(fa) != os.path.getsize(fb) or _sha(fa) != _sha(fb):
                ok = False
                break
        same += ok
        if not ok:
            diff.append(k)
    masked = _masked(a, b, diff)
    st = {k: e.get("status") for k, e in eb.items()}
    return {"table": "fragments/synth genomes", "status": "equal" if not diff and set(ea) == set(eb) else "differ",
            "n_a": len(ea), "n_b": len(eb), "only_a": len(set(ea) - set(eb)), "only_b": len(set(eb) - set(ea)),
            "both": len(both), "both_files_equal": same, "both_differ": len(diff), "examples_differ": diff[:5],
            "files_linked": linked, "b_reused": sum(1 for e in eb.values() if e.get("reused_from")),
            "b_status": dict(collections.Counter(st.values())), "masked": masked}


def _load(p):
    with open(p) as fh:
        return json.load(fh)


def _canon(o):
    return json.dumps(o, sort_keys=True)


def _masked(a, b, keys):
    """For keys whose files differ: masked_equal (only HEADER fields and the taxonomies copy differ) vs
    content_differ, with the header changes tallied (domain pairs, scientific_name / taxonomy changes)."""
    out = {"n": len(keys), "masked_equal": 0, "content_differ": 0, "taxonomies_differ": 0,
           "domain_changes": collections.Counter(), "scientific_name_changed": 0, "taxonomy_changed": 0,
           "examples_content_differ": [], "content_differ_files": collections.Counter()}
    for k in keys:
        ok = True
        for rel in (f"{k}.json", f"genome_objects/{k}.json", f"provenance/{k}.json"):
            fa, fb = (os.path.join(r, "fragments", "synth", rel) for r in (a, b))
            if not (os.path.isfile(fa) and os.path.isfile(fb)):
                ok = ok and os.path.isfile(fa) == os.path.isfile(fb)
                continue
            ja, jb = _load(fa), _load(fb)
            if not rel.startswith("provenance/"):
                if rel == f"{k}.json":
                    da, db = ja.get("domain"), jb.get("domain")
                    if da != db:
                        out["domain_changes"][f"{da} -> {db}"] += 1
                    out["scientific_name_changed"] += ja.get("scientific_name") != jb.get("scientific_name")
                    out["taxonomy_changed"] += ja.get("taxonomy") != jb.get("taxonomy")
                ja = {x: v for x, v in ja.items() if x not in HEADER}
                jb = {x: v for x, v in jb.items() if x not in HEADER}
            if _canon(ja) != _canon(jb):
                ok = False
                out["content_differ_files"][rel.split("/")[0] if "/" in rel else "genome"] += 1
        ta, tb = (os.path.join(r, "fragments", "synth", "taxonomies", f"{k}.json") for r in (a, b))
        if os.path.isfile(ta) and os.path.isfile(tb) and _canon(_load(ta)) != _canon(_load(tb)):
            out["taxonomies_differ"] += 1
        if ok:
            out["masked_equal"] += 1
        else:
            out["content_differ"] += 1
            if len(out["examples_content_differ"]) < 5:
                out["examples_content_differ"].append(k)
    out["domain_changes"] = dict(out["domain_changes"])
    out["content_differ_files"] = dict(out["content_differ_files"])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--out")
    ap.add_argument("--big", action="store_true", help="also compare the step-8 read PAF (GBs)")
    x = ap.parse_args(argv)
    for d in (x.a, x.b):          # the gate test runs were deleted on 2026-12-28: a missing run must not overwrite a record
        if not os.path.isdir(d):
            raise SystemExit(f"compare_runs: {d} is not a folder; nothing written")
    res = []
    for rel in TABLES + (BIG if x.big else []):
        r = compare_table(x.a, x.b, rel)
        res.append(r)
        print(f"{r['status']:8s} {rel}  " + (f"A {r['n_a']:,} B {r['n_b']:,} only A {r['only_a']:,} only B "
                                              f"{r['only_b']:,}" if "n_a" in r else ""), flush=True)
    g = compare_genomes(x.a, x.b)
    res.append(g)
    print(f"{g['status']:8s} {g['table']}  " + (f"A {g['n_a']} B {g['n_b']} both {g['both']} equal "
                                               f"{g['both_files_equal']} linked files {g['files_linked']} "
                                               f"B reused {g['b_reused']}" if "n_a" in g else ""))
    if g.get("masked", {}).get("n"):
        m = g["masked"]
        print(f"         of the {m['n']} keys whose files differ: masked equal {m['masked_equal']}, content differs "
              f"{m['content_differ']} {m['content_differ_files']}; domain changes {m['domain_changes']}; "
              f"scientific_name changed {m['scientific_name_changed']}, taxonomy changed {m['taxonomy_changed']}, "
              f"taxonomies copy differs {m['taxonomies_differ']}")
    if x.out:
        with open(x.out, "w") as fh:
            json.dump({"a": os.path.abspath(x.a), "b": os.path.abspath(x.b), "results": res}, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
