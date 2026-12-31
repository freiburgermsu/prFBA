"""PLAN.md, Search item 3: for each query of runs/novel_mag_db_adopted/final/queries.tsv, the bp of its contigs found in
none of the 1,394 iteration-0 bins the 12-06 full search saw (runs/novel_mag_db/clearinghouse_full/
magdb_iter0_all.manifest.tsv). A contig matches by the sha256 of its sequence (upper case), never by name alone.
Each iteration-0 FASTA is checked against the manifest's sha256 first. Writes residual.tsv and residual.json here."""
import csv
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.dirname(PKG))
from mag_pipeline import common as C  # noqa: E402

MAN = os.path.join(PKG, "runs", "novel_mag_db", "clearinghouse_full", "magdb_iter0_all.manifest.tsv")
Q = os.path.join(PKG, "runs", "novel_mag_db_adopted", "final", "queries.tsv")


def seq_hashes(fa):
    return [(n, len(s), hashlib.sha256(s.upper().encode()).hexdigest()) for n, _, s in C.read_fasta(fa)]


seen = set()
man = list(csv.DictReader(open(MAN), delimiter="\t"))
for r in man:
    if C.sha256_file(r["ref_file"]) != r["sha256"]:
        sys.exit(f"{r['ref_file']}: not the FASTA the full search saw (sha256 differs)")
    seen.update(h for _, _, h in seq_hashes(r["ref_file"]))
rows = []
for q in csv.DictReader(open(Q), delimiter="\t"):
    cs = seq_hashes(q["fasta"])
    out = [(n, ln) for n, ln, h in cs if h not in seen]
    rows.append(dict(sample=q["sample"], mag=q["mag"], sha256=q["sha256"], bp=sum(ln for _, ln, _ in cs),
                     n_contigs=len(cs), residual_bp=sum(ln for _, ln in out), residual_contigs=len(out),
                     keep=q["keep"], hq=q["hq"]))
old = {r["sha256"] for r in csv.DictReader(open(os.path.join(PKG, "runs", "novel_mag_db", "final", "queries.tsv")),
                                           delimiter="\t")}
for r in rows:
    r["carried"] = int(r["sha256"] in old)
C.write_tsv(os.path.join(HERE, "residual.tsv"), rows, list(rows[0]))
pos = [r for r in rows if r["residual_bp"] > 0]
summ = dict(iter0_bins=len(man), iter0_contig_sequences=len(seen), queries=len(rows),
            residual_positive=len(pos), residual_positive_carried=sum(r["carried"] for r in pos),
            residual_positive_new=sum(1 - r["carried"] for r in pos),
            residual_positive_keep=sum(r["keep"] in ("1", "True") for r in pos),
            residual_bp_total=sum(r["residual_bp"] for r in rows),
            residual_frac_max=max((r["residual_bp"] / r["bp"] for r in rows), default=0),
            created=C.now_ct())
C.write_json(os.path.join(HERE, "residual.json"), summ)
print(json.dumps(summ, indent=1))
