"""Build a DIAMOND query exactly as CheckM2 1.x does for one chunk (checkm2/diamond.py, __concatenate_proteins),
from a folder of Prodigal protein files, in a given file order. Run with CheckM2's own Python:

    <checkm2 env>/bin/python build_query.py PROTEIN_DIR ORDER OUT.faa [N]

ORDER is `listdir` (the folder's os.listdir order on this file system, as stock CheckM2 lists it) or `sorted`
(the recipe's order). Prints the file order's first and last names and the query's sha256.
"""
import hashlib
import os
import sys
from functools import reduce

from checkm2 import sequenceClasses
from checkm2.defaultValues import DefaultValues

pdir, order, out = sys.argv[1:4]
names = [n for n in os.listdir(pdir)                     # fileManager.verify_prodigal_output keeps
         if n.endswith(".faa") and os.path.getsize(os.path.join(pdir, n)) > 0]   # non-empty .faa files
if order == "sorted":
    names = sorted(names)
elif order != "listdir":
    sys.exit("ORDER must be listdir or sorted")
if len(sys.argv) > 4:                                     # optional N: the first N files (one CheckM2 chunk is 250)
    names = names[:int(sys.argv[4])]
files = [os.path.join(pdir, n) for n in names]
sep = DefaultValues.DIAMOND_HEADER_SEPARATOR
seq_list = []
for faa in files:
    base = os.path.splitext(os.path.basename(faa))[0]
    parsed = sequenceClasses.SeqReader().read_nucleotide_sequences(faa)
    seq_list.append({f"{base}{sep}{k}": v for k, v in parsed.items()})
merged = reduce(lambda a, b: {**a, **b}, seq_list)
sequenceClasses.SeqReader().write_fasta(merged, out)
h = hashlib.sha256(open(out, "rb").read()).hexdigest()
print(f"{order}\t{len(files)} files\t{names[0]} .. {names[-1]}\t{len(merged)} proteins\tsha256 {h}")
