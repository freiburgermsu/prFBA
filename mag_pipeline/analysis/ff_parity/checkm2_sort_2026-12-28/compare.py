"""Compare the arms of the CheckM2 parity test (VALIDATION_CRITERIA.md in this folder) and write result.{json,txt}.

  ~/Documents/py_venv/bin/python compare.py ARMS.json OUT_PREFIX

ARMS.json maps an arm name to its CheckM2 output folder (the folder holding quality_report.tsv and diamond_output/).
For every pair asked by the criteria it reports byte equality of quality_report.tsv, the rows that differ (keyed by
Name), the largest |difference| per numeric column, pool-threshold crossings (KEEP: completeness >= 50 and
contamination < 10; HQ: >= 90 and < 5; completeness = the model CheckM2 used), and per DIAMOND chunk the set of
genomes and the sha256 of the chunk file. Reads only.
"""
import csv
import hashlib
import json
import os
import re
import sys

SEP = "\u03a9"  # checkm2 DefaultValues.DIAMOND_HEADER_SEPARATOR
NUM = ["Completeness_General", "Contamination", "Completeness_Specific", "Coding_Density", "Contig_N50",
       "Average_Gene_Length", "Genome_Size", "GC_Content", "Total_Coding_Sequences"]


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


def report(folder):
    with open(os.path.join(folder, "quality_report.tsv")) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return {r["Name"]: r for r in rows}


def used(r):
    spec = r["Completeness_Model_Used"].startswith("Neural Network")
    return float(r["Completeness_Specific" if spec else "Completeness_General"])


def status(r):
    c, k = used(r), float(r["Contamination"])
    return "HQ" if c >= 90 and k < 5 else "KEEP" if c >= 50 and k < 10 else "fail"


def chunks(folder):
    d = os.path.join(folder, "diamond_output")
    out = {}
    for f in os.listdir(d):
        m = re.fullmatch(r"DIAMOND_RESULTS(?:_(\d+))?\.tsv", f)
        if not m:
            continue
        p = os.path.join(d, f)
        genomes = set()
        with open(p, encoding="utf-8") as fh:
            for line in fh:
                genomes.add(line.split("\t", 1)[0].split(SEP, 1)[0])
        out[int(m.group(1) or 0)] = dict(sha256=sha(p), genomes=sorted(genomes))
    return dict(sorted(out.items()))


def compare(a, b, A, B):
    qa, qb = os.path.join(A, "quality_report.tsv"), os.path.join(B, "quality_report.tsv")
    ra, rb = report(A), report(B)
    lines = [sorted(open(q).read().splitlines()) for q in (qa, qb)]
    res = dict(a=a, b=b, bytes_equal=sha(qa) == sha(qb), content_equal=lines[0] == lines[1], n_a=len(ra), n_b=len(rb),
               only_a=sorted(set(ra) - set(rb)), only_b=sorted(set(rb) - set(ra)))
    diff_rows, maxd, model_changed, cross = 0, {c: 0.0 for c in NUM + ["completeness_used"]}, 0, []
    examples = []
    for n in sorted(set(ra) & set(rb)):
        x, y = ra[n], rb[n]
        if x == y:
            continue
        diff_rows += 1
        if x["Completeness_Model_Used"] != y["Completeness_Model_Used"]:
            model_changed += 1
        for c in NUM:
            try:
                d = abs(float(x[c]) - float(y[c]))
            except ValueError:
                d = 0.0 if x[c] == y[c] else float("nan")
            maxd[c] = max(maxd[c], d)
        maxd["completeness_used"] = max(maxd["completeness_used"], abs(used(x) - used(y)))
        if status(x) != status(y):
            cross.append(dict(name=n, a=status(x), b=status(y), a_compl=used(x), b_compl=used(y),
                              a_contam=float(x["Contamination"]), b_contam=float(y["Contamination"])))
        if len(examples) < 5:
            examples.append({"name": n, **{c: [x[c], y[c]] for c in ("Completeness_General", "Completeness_Specific",
                                                                       "Contamination", "Completeness_Model_Used")
                                            if x[c] != y[c]}})
    res.update(rows_differ=diff_rows, model_changed=model_changed, max_abs_diff=maxd,
               threshold_crossings=cross, examples=examples)
    ca, cb = chunks(A), chunks(B)
    res["chunks"] = dict(n_a=len(ca), n_b=len(cb),
                         genome_sets_equal=[ca.get(i, {}).get("genomes") == cb.get(i, {}).get("genomes")
                                            for i in sorted(set(ca) | set(cb))],
                         files_equal=[ca.get(i, {}).get("sha256") == cb.get(i, {}).get("sha256")
                                      for i in sorted(set(ca) | set(cb))])
    return res


def main():
    arms = json.load(open(sys.argv[1]))
    pre = sys.argv[2]
    missing = [a for a, f in arms.items() if not os.path.isfile(os.path.join(f, "quality_report.tsv"))]
    if missing:
        sys.exit(f"no quality_report.tsv for {missing}: nothing written")
    pairs = [("A1", "A2", "criterion 1 (L): listing order fixed"),
             ("A0", "FM_stock", "criterion 1 positive control (descriptive)"),
             ("B2", "A3", "criterion 2 (C): machine-independent with the recipe"),
             ("A3", "A1", "criterion 3 (P): the switches leave FM unchanged"),
             ("B1", "A1", "descriptive: CPU path with the listing sorted only"),
             ("FF_stock", "FM_stock", "descriptive: the known difference"),
             ("A1", "FM_stock", "for Andrew: sorted against production's numbers")]
    out = dict(arms=arms, pairs=[])
    for a, b, what in pairs:
        r = compare(a, b, arms[a], arms[b])
        r["what"] = what
        out["pairs"].append(r)
    sorted_arms = ["A1", "A2", "A3", "B1", "B2"]
    sets = {a: [c["genomes"] for c in chunks(arms[a]).values()] for a in sorted_arms + ["FM_stock"]}
    out["criterion4"] = dict(sorted_arms_same_chunks=all(sets[a] == sets["A1"] for a in sorted_arms),
                             differs_from_fm_stock=sets["A1"] != sets["FM_stock"],
                             chunks_differing_from_fm_stock=sum(1 for x, y in zip(sets["A1"], sets["FM_stock"])
                                                                 if x != y))
    p = {(r["a"], r["b"]): r for r in out["pairs"]}
    out["criteria"] = {
        "1_L": p[("A1", "A2")]["bytes_equal"] and all(p[("A1", "A2")]["chunks"]["files_equal"]),
        "2_C": p[("B2", "A3")]["bytes_equal"],
        "3_P": p[("A3", "A1")]["bytes_equal"],
        "4_patch": out["criterion4"]["sorted_arms_same_chunks"] and out["criterion4"]["differs_from_fm_stock"],
    }
    out["machine_independent"] = all(out["criteria"].values())
    # descriptive, beside the declared byte criteria: the same rows in any order (CheckM2's row order follows its
    # worker queues, so it differs even between two stock runs on FM; the pipeline reads reports by Name)
    out["content_only"] = {"1_L": p[("A1", "A2")]["content_equal"] and all(p[("A1", "A2")]["chunks"]["files_equal"]),
                           "2_C": p[("B2", "A3")]["content_equal"], "3_P": p[("A3", "A1")]["content_equal"]}
    json.dump(out, open(pre + ".json", "w"), indent=1)
    with open(pre + ".txt", "w") as fh:
        for k, v in out["criteria"].items():
            fh.write(f"criterion {k}: {'PASS' if v else 'FAIL'}\n")
        fh.write(f"machine-independent with the recipe (as declared, byte-equal): {out['machine_independent']}\n")
        fh.write("descriptive, same rows in any order: " + ", ".join(f"{k} {'yes' if v else 'no'}" for k, v in out["content_only"].items()) + "\n")
        c4 = out["criterion4"]
        fh.write(f"chunks: sorted arms share chunks {c4['sorted_arms_same_chunks']}; "
                 f"{c4['chunks_differing_from_fm_stock']} chunks differ from FM stock\n")
        for r in out["pairs"]:
            fh.write(f"\n{r['a']} vs {r['b']} ({r['what']}): bytes equal {r['bytes_equal']}; same rows in any order {r['content_equal']}; rows {r['n_a']}/{r['n_b']}; "
                     f"rows differing {r['rows_differ']}; model changed {r['model_changed']}; "
                     f"chunk files equal {sum(r['chunks']['files_equal'])}/{len(r['chunks']['files_equal'])}, "
                     f"chunk genome sets equal {sum(r['chunks']['genome_sets_equal'])}/{len(r['chunks']['genome_sets_equal'])}\n")
            m = r["max_abs_diff"]
            fh.write("  max |diff|: " + ", ".join(f"{k} {v:g}" for k, v in m.items() if v) + "\n")
            fh.write(f"  threshold crossings: {len(r['threshold_crossings'])}"
                     + "".join(f"\n    {c['name']}: {c['a']} -> {c['b']} (compl {c['a_compl']} -> {c['b_compl']}, "
                               f"contam {c['a_contam']} -> {c['b_contam']})" for c in r["threshold_crossings"]) + "\n")
    print(open(pre + ".txt").read())


if __name__ == "__main__":
    main()
