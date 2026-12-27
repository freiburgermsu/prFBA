"""Compare two runs of one sample stage by stage (the refine-first merge gate, 2026-12-26).

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/refine_first_merge/compare_runs.py A B [--out OUT.json]

A is the reference (production, or the control), B the run checked against it. For every table both runs have,
the rows are compared as multisets after dropping columns that name paths, times or run directories (VOLATILE);
gzipped PAFs and TSVs are compared the same way, line by line; step 7's genome files by sha256, key by key.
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
]
BIG = ["clusters/work/reads.paf.gz"]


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
    st = {k: e.get("status") for k, e in eb.items()}
    return {"table": "fragments/synth genomes", "status": "equal" if not diff and set(ea) == set(eb) else "differ",
            "n_a": len(ea), "n_b": len(eb), "only_a": len(set(ea) - set(eb)), "only_b": len(set(eb) - set(ea)),
            "both": len(both), "both_files_equal": same, "both_differ": len(diff), "examples_differ": diff[:5],
            "files_linked": linked, "b_reused": sum(1 for e in eb.values() if e.get("reused_from")),
            "b_status": dict(collections.Counter(st.values()))}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--out")
    ap.add_argument("--big", action="store_true", help="also compare the step-8 read PAF (GBs)")
    x = ap.parse_args(argv)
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
    if x.out:
        with open(x.out, "w") as fh:
            json.dump({"a": os.path.abspath(x.a), "b": os.path.abspath(x.b), "results": res}, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
