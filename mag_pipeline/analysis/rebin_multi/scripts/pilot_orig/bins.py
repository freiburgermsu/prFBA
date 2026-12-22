"""Bin store of the re-binning pilot: every DAS Tool bin of every cell (PILOT/das/<cell>/) and every raw binner bin
>= 250 kb (PILOT/c2b/<set>.tsv), deduplicated by contig set (sha1 of the sorted contig names). Writes
PILOT/bins/index.tsv (kind, source, bin, hash, n_contigs, bp) and PILOT/bins/fa/<hash>.fa for new hashes, and
PILOT/bins/todo.txt (hashes with no CheckM2 row yet in PILOT/checkm2/all.tsv). usage: bins.py S
"""
import glob, hashlib, os, sys
import pandas as pd

S = sys.argv[1]
P = f"/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/{S}"
RAW_MIN_BP = 250_000
os.makedirs(f"{P}/bins/fa", exist_ok=True)


def read_fa(path, want=None):
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None and (want is None or name in want):
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None and (want is None or name in want):
        seqs[name] = "".join(buf)
    return seqs


rows = []
for d in sorted(glob.glob(f"{P}/das/*/")):
    cell = os.path.basename(d.rstrip("/"))
    f = f"{d}/{S}_DASTool_contig2bin.tsv"
    if not os.path.exists(f) or os.path.getsize(f) == 0:
        continue
    t = pd.read_csv(f, sep="\t", header=None, names=["c", "b"])
    for b, g in t.groupby("b"):
        rows.append(("das", cell, b, tuple(sorted(g.c))))
for f in sorted(glob.glob(f"{P}/c2b/*.tsv")):
    if os.path.getsize(f) == 0:
        continue
    st = os.path.basename(f)[:-4]
    t = pd.read_csv(f, sep="\t", header=None, names=["c", "b"])
    for b, g in t.groupby("b"):
        rows.append(("raw", st, b, tuple(sorted(g.c))))

need = set(c for r in rows for c in r[3])
lens = {}
seqs = {}
for fa in (f"{P}/sets/F.fa", f"{P}/map/short.fa"):
    if os.path.exists(fa):
        s = read_fa(fa, need)
        seqs.update(s)
missing = need - set(seqs)
assert not missing, f"{len(missing)} contigs without sequence, e.g. {next(iter(missing))}"
out = []
for kind, src, b, cs in rows:
    bp = sum(len(seqs[c]) for c in cs)
    if kind == "raw" and bp < RAW_MIN_BP:
        continue
    h = hashlib.sha1("\n".join(cs).encode()).hexdigest()[:16]
    out.append((kind, src, b, h, len(cs), bp))
    fp = f"{P}/bins/fa/{h}.fa"
    if not os.path.exists(fp):
        with open(fp + ".part", "w") as o:
            for c in cs:
                s = seqs[c]
                o.write(f">{c}\n")
                for i in range(0, len(s), 80):
                    o.write(s[i:i + 80] + "\n")
        os.replace(fp + ".part", fp)
idx = pd.DataFrame(out, columns=["kind", "source", "bin", "hash", "n_contigs", "bp"])
idx.to_csv(f"{P}/bins/index.tsv", sep="\t", index=False)
done = set()
if os.path.exists(f"{P}/checkm2/all.tsv"):
    done = set(pd.read_csv(f"{P}/checkm2/all.tsv", sep="\t")["Name"])
todo = sorted(set(idx.hash) - done)
with open(f"{P}/bins/todo.txt", "w") as fh:
    fh.write("\n".join(todo) + ("\n" if todo else ""))
print(f"{len(idx)} bins ({(idx.kind == 'das').sum()} DAS, {(idx.kind == 'raw').sum()} raw >= {RAW_MIN_BP} bp), "
      f"{idx.hash.nunique()} unique, {len(todo)} to score")
