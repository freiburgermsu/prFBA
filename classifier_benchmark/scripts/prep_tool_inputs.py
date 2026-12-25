#!/usr/bin/env python
"""prep_tool_inputs.py: reference and query files in each official tool's own format.

All tools get the same 459,301 references and the same 7-rank labels (with placeholders,
bench_common.full_path). Writes into OUT/:
  rdp/train.fasta, rdp/taxonomy.txt      RDP Classifier train (lineage + taxid*name*parent*depth*rank)
  sintax/db.fasta                        >md5;tax=k:..,p:..,c:..,o:..,f:..,g:..,s:..
  sintax/names.tsv                       sanitized name -> original name, per rank code
  idtaxa/train.fasta                     >Root;name1;...;name7   (DECIPHER LearnTaxa)
  kraken/library.fasta                   >md5|kraken:taxid|<taxon_id>
  emu/seq2tax.tsv                        md5 <tab> taxon_id
  queries/unique.fasta                   distinct query sequences over all panels (>seq_md5)
  queries/fl_<panel>.fasta               FullLength16S queries of a panel (>key), for Emu
Usage: prep_tool_inputs.py INPUTS OUT
"""
import os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as BC  # noqa: E402

inputs, out = sys.argv[1], sys.argv[2]
R = BC.Refs(inputs)
ids, seqs = BC.read_fasta(os.path.join(inputs, "refs.fasta"))
assert ids == R.md5
paths = [R.leaf_path[l] for l in R.leaf_of_ref]
for d in ("rdp", "sintax", "idtaxa", "kraken", "emu", "queries"):
    os.makedirs(os.path.join(out, d), exist_ok=True)

# ---- RDP: one taxid per path node; names must be unique within their parent (they are)
RANKN = ["domain", "phylum", "class", "order", "family", "genus", "species"]
node_id = {(): 0}
tax_lines = ["0*Root*-1*0*rootrank"]
for p in sorted(set(paths)):
    for r in range(7):
        key = p[: r + 1]
        if key not in node_id:
            node_id[key] = len(node_id)
            # names may hold '*' or ';' (RDP delimiters), so RDP sees node ids "t<id>";
            # rdp/nodes.tsv maps them back to the rank and the original name
            tax_lines.append(f"{node_id[key]}*t{node_id[key]}*{node_id[key[:-1]]}*{r + 1}*{RANKN[r]}")
with open(os.path.join(out, "rdp", "taxonomy.txt"), "w") as fh:
    fh.write("\n".join(tax_lines) + "\n")
with open(os.path.join(out, "rdp", "nodes.tsv"), "w") as fh:
    for key, i in node_id.items():
        if key:
            fh.write(f"t{i}\t{len(key)}\t{key[-1]}\n")
with open(os.path.join(out, "rdp", "train.fasta"), "w") as fh:
    for m, s, p in zip(ids, seqs, paths):
        fh.write(f">{m}\tRoot;{';'.join('t%d' % node_id[p[: r + 1]] for r in range(7))}\n{s}\n")
if os.environ.get("ONLY_RDP"):
    sys.exit(0)

# ---- SINTAX: ',' ':' ';' are separators in the header
san = lambda x: re.sub(r"[,:;\s]", "_", x)  # noqa: E731
names = {}
with open(os.path.join(out, "sintax", "db.fasta"), "w") as fh:
    for m, s, p in zip(ids, seqs, paths):
        parts = []
        for c, n in zip(BC.CODES, p):
            sn = san(n)
            names.setdefault((c, sn), n)
            parts.append(f"{c}:{sn}")
        fh.write(f">{m};tax={','.join(parts)};\n{s}\n")
with open(os.path.join(out, "sintax", "names.tsv"), "w") as fh:
    for (c, sn), n in names.items():
        fh.write(f"{c}\t{sn}\t{n}\n")

# ---- IDTAXA
with open(os.path.join(out, "idtaxa", "train.fasta"), "w") as fh:
    for m, s, p in zip(ids, seqs, paths):
        fh.write(f">Root;{';'.join(n.replace(';', '_') for n in p)}\n{s}\n")

# ---- Kraken 2 and Emu: NCBI taxid of the representative genome (prFBA's own label)
with open(os.path.join(out, "kraken", "library.fasta"), "w") as fh, \
        open(os.path.join(out, "emu", "seq2tax.tsv"), "w") as fe:
    for m, s, t in zip(ids, seqs, R.taxon):
        fh.write(f">{m}|kraken:taxid|{t}\n{s}\n")
        fe.write(f"{m}\t{t}\n")

# ---- queries
uniq = {}
for panel in ("original", "kmeans", "random"):
    Q = BC.Queries(inputs, panel)
    with open(os.path.join(out, "queries", f"fl_{panel}.fasta"), "w") as fh:
        for k, s, m, reg in zip(Q.key, Q.seq, Q.seq_md5, Q.region):
            uniq.setdefault(m, s)
            if reg == "FullLength16S":
                fh.write(f">{k}\n{s}\n")
with open(os.path.join(out, "queries", "unique.fasta"), "w") as fh:
    for m, s in uniq.items():
        fh.write(f">{m}\n{s}\n")
print("refs", R.n, "leaves", R.L, "rdp nodes", len(node_id), "unique queries", len(uniq))
