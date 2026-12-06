"""Write the pilot's U read pairs (no call against the 1,455-MAG catalogue; mask from FM, packbits big-endian over
all raw pairs) out of the raw map_{1,2}.fq.gz into U_{1,2}.fq.gz. Checks the pair count against the mask."""
import sys, numpy as np
from isal import igzip
mask_path, r1, r2, o1, o2, n = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], int(sys.argv[6])
m = np.unpackbits(np.load(mask_path), count=n).astype(bool)
k = w = 0
with igzip.open(r1, "rb") as f1, igzip.open(r2, "rb") as f2, igzip.open(o1 + ".part", "wb", compresslevel=1) as g1, \
        igzip.open(o2 + ".part", "wb", compresslevel=1) as g2:
    while True:
        a = [f1.readline() for _ in range(4)]
        b = [f2.readline() for _ in range(4)]
        if not a[0]:
            assert not b[0], "reads2 longer than reads1"
            break
        assert a[0].split()[0].split(b"/")[0] == b[0].split()[0].split(b"/")[0], (k, a[0], b[0])
        if m[k]:
            g1.write(b"".join(a)); g2.write(b"".join(b)); w += 1
        k += 1
assert k == n, (k, n)
assert w == int(m.sum()), (w, int(m.sum()))
import os
os.replace(o1 + ".part", o1); os.replace(o2 + ".part", o2)
print(f"pairs {k}, U written {w}")
