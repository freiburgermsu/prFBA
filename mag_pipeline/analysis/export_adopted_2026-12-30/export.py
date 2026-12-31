"""Export the 1,316 adopted pool MAGs (PLAN.md here): copies of final/bins/<mag>.fa, an md5 list and a manifest.

  ~/Documents/py_venv/bin/python export.py [--dest D]

Refuses if `adopted verify` fails, if the destination exists, or if the counts are not 1,316 / 514. Writes only under the
destination and result.json here."""
import argparse
import csv
import hashlib
import json
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PRFBA = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, PRFBA)
from mag_pipeline import adopted, common as C  # noqa: E402

DEST = "/mnt/hot/magp_exports/salterns_adopted_mags_2026-12-30"
WANT = (1316, 514)


def digests(p):
    m, s = hashlib.md5(), hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            m.update(b)
            s.update(b)
    return m.hexdigest(), s.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dest", default=DEST)
    a = ap.parse_args()
    rows = adopted.ADOPTED
    adopted.verify(os.path.join(PRFBA, "mag_pipeline"), rows, adopted.TOTALS)
    if os.path.exists(a.dest):
        raise SystemExit(f"{a.dest} exists: nothing written")
    mags = []
    for r in rows:
        run = adopted.run_dir(r["sample"])
        man = C.read_json(os.path.join(run, "pool", "manifest.json"))
        for k, e in sorted(man.items()):
            if k == "_meta" or e.get("source") != "mag":
                continue
            src = e["evidence_fasta"]
            want = os.path.join(run, "final", "bins", f"{k}.fa")
            if os.path.realpath(src) != os.path.realpath(want):
                raise SystemExit(f"{k}: evidence_fasta {src} is not {want}")
            mags.append(dict(mag=k, sample=r["sample"], run=os.path.relpath(run, PRFBA), hq=int(bool(e.get("hq"))),
                             src=src, n_contigs=e.get("n_contigs"),
                             checkm2_completeness_stock=e.get("checkm2_completeness"),
                             checkm2_contamination_stock=e.get("checkm2_contamination")))
    names = [m["mag"] for m in mags]
    n, hq = len(mags), sum(m["hq"] for m in mags)
    if (n, hq) != WANT or len(set(names)) != n:
        raise SystemExit(f"{n} MAGs, {hq} HQ, {len(set(names))} unique names: not {WANT}; nothing written")
    os.makedirs(os.path.join(a.dest, "fasta"))
    for m in mags:
        dst = os.path.join(a.dest, "fasta", f"{m['mag']}.fa")
        shutil.copyfile(m["src"], dst)
        s_md5, s_sha = digests(m["src"])
        d_md5, d_sha = digests(dst)
        if (s_md5, s_sha) != (d_md5, d_sha):
            raise SystemExit(f"{m['mag']}: the copy differs from its source")
        lens = list(C.fasta_lengths(dst).values())
        m.update(md5=d_md5, sha256=d_sha, bp=sum(lens), n_contigs=len(lens))
    with open(os.path.join(a.dest, "md5sums.txt"), "w") as fh:
        for m in mags:
            fh.write(f"{m['md5']}  fasta/{m['mag']}.fa\n")
    cols = ("mag", "sample", "run", "hq", "n_contigs", "bp", "md5", "sha256", "checkm2_completeness_stock",
            "checkm2_contamination_stock")
    with open(os.path.join(a.dest, "manifest.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(mags)
    res = dict(dest=a.dest, mags=n, hq=hq, samples=len({m["sample"] for m in mags}),
               bp=sum(m["bp"] for m in mags), created=C.now_ct())
    json.dump(res, open(os.path.join(HERE, "result.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
