"""Bin store of a fresh sample (copy of rebin_multi/scripts/bins_multi.py, root changed; the only das/ run here is B_D5, production's own picks): every DAS Tool bin of every run (multi/S/das/*/),
every raw binner bin >= 250 kb (multi/S/c2b/*.tsv) and every CG bin after trimming (multi/S/cg/*/c2b.tsv),
deduplicated by contig set (sha1 of the sorted contig names, first 16 hex; the pilot's key).
Writes bins/index.tsv (kind, source, bin, hash, n_contigs, bp), bins/fa/<hash>.fa for new hashes,
bins/todo.txt (hashes without a CheckM2 row in checkm2/all.tsv) and sets/<F>.lengths.tsv once.
usage: bins_fresh.py S   (contigs from sets/A.fa, or sets/M.fa for the re-assembly sample)
"""
import glob, hashlib, os, sys
import pandas as pd

S = sys.argv[1]
P = f"/home/freiburger/magp_refine_first/multi/{S}"
RAW_MIN_BP = 250_000
FA = f"{P}/sets/A.fa" if os.path.exists(f"{P}/sets/A.fa") else f"{P}/sets/M.fa"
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


def bin_hash(contigs):
    return hashlib.sha1("\n".join(sorted(contigs)).encode()).hexdigest()[:16]


def c2b_rows(path, kind, src):
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return []
    t = pd.read_csv(path, sep="\t", header=None, names=["c", "b"], dtype=str)
    return [(kind, src, b, tuple(sorted(g.c))) for b, g in t.groupby("b")]


rows = []
for d in sorted(glob.glob(f"{P}/das/*/")):
    name = os.path.basename(d.rstrip("/"))
    rows += c2b_rows(f"{d}/{S}_DASTool_contig2bin.tsv", "das", name)
for f in sorted(glob.glob(f"{P}/c2b/*.tsv")):
    rows += c2b_rows(f, "raw", os.path.basename(f)[:-4])
for f in sorted(glob.glob(f"{P}/cg/*/c2b.tsv")):
    rows += c2b_rows(f, "cg", os.path.basename(os.path.dirname(f)))

lenf = f"{FA[:-3]}.lengths.tsv"
if not os.path.exists(lenf):
    s = read_fa(FA)
    pd.DataFrame({"contig": list(s), "length": [len(x) for x in s.values()]}).to_csv(lenf + ".part", sep="\t",
                                                                                      index=False)
    os.replace(lenf + ".part", lenf)
ln = pd.read_csv(lenf, sep="\t", dtype={"contig": str}).set_index("contig")["length"].to_dict()
need = set(c for r in rows for c in r[3])
missing = need - set(ln)
assert not missing, f"{len(missing)} binned contigs not in {FA}, e.g. {next(iter(missing))}"

out, write = [], {}
for kind, src, b, cs in rows:
    bp = sum(ln[c] for c in cs)
    if kind == "raw" and bp < RAW_MIN_BP:
        continue
    h = bin_hash(cs)
    out.append((kind, src, b, h, len(cs), bp))
    if not os.path.exists(f"{P}/bins/fa/{h}.fa"):
        write[h] = cs
if write:
    seqs = read_fa(FA, set(c for cs in write.values() for c in cs))
    for h, cs in write.items():
        fp = f"{P}/bins/fa/{h}.fa"
        with open(fp + ".part", "w") as o:
            for c in cs:
                s = seqs[c]
                o.write(f">{c}\n")
                for i in range(0, len(s), 80):
                    o.write(s[i:i + 80] + "\n")
        os.replace(fp + ".part", fp)
idx = pd.DataFrame(out, columns=["kind", "source", "bin", "hash", "n_contigs", "bp"])
idx.to_csv(f"{P}/bins/index.tsv.part", sep="\t", index=False)
os.replace(f"{P}/bins/index.tsv.part", f"{P}/bins/index.tsv")
done = set()
if os.path.exists(f"{P}/checkm2/all.tsv"):
    done = set(pd.read_csv(f"{P}/checkm2/all.tsv", sep="\t", usecols=["Name"], dtype=str)["Name"])
todo = sorted(set(idx.hash) - done)
with open(f"{P}/bins/todo.txt", "w") as fh:
    fh.write("\n".join(todo) + ("\n" if todo else ""))
print(f"{S}: {len(idx)} bins ({(idx.kind == 'das').sum()} DAS, {(idx.kind == 'raw').sum()} raw >= {RAW_MIN_BP} bp, "
      f"{(idx.kind == 'cg').sum()} CG), {idx.hash.nunique()} unique, {len(write)} new FASTA, {len(todo)} to score")
