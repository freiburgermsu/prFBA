import sys, numpy as np, collections
inp, pilot = sys.argv[1], sys.argv[2]
md5idx = {}
for line in open(f"{inp}/ref_meta.tsv"):
    f = line.split("\t", 2)
    if f[0] != "idx": md5idx[f[1]] = int(f[0])
k2m = {}
for line in open(f"{inp}/queries_original.tsv"):
    f = line.split("\t")
    if f[0] != "key": k2m[f[0]] = (f[5], f[3])
pil = set(l[1:].strip() for l in open(f"{pilot}/uq400.fasta") if l.startswith(">"))
z = np.load(f"{inp}/prfba_hits_original.npz")
keys, off = z["keys"], z["offsets"]
need = collections.defaultdict(dict)   # md5 -> ref -> prfba identity
reg = {}
for i, k in enumerate(keys):
    m, r = k2m[str(k)]
    if m not in pil: continue
    reg[m] = r
    s, e = off[i], off[i+1]
    for ri, idn in zip(z["ref_idx"][s:e], z["identity"][s:e]):
        need[m][int(ri)] = max(need[m].get(int(ri), 0), float(idn))
for R in sys.argv[3:]:
    cand = collections.defaultdict(dict)
    for line in open(f"{pilot}/cand_R{R}.tsv"):
        q, t, idn = line.split("\t")[:3]
        cand[q][md5idx[t]] = float(idn) / 100
    for tau in (0.987, 0.995):
        tot = hit = 0; byreg = collections.Counter(); miss = collections.Counter(); misslist=[]
        for m, d in need.items():
            for ri, idn in d.items():
                if idn >= tau:
                    tot += 1; byreg[reg[m]] += 1
                    if ri in cand[m]: hit += 1
                    else:
                        miss[reg[m]] += 1; misslist.append(idn)
        nv = sum(1 for m in cand for ri, v in cand[m].items() if v >= tau)
        print(f"R={R} tau={tau}: prFBA>=tau hits {tot}, found {hit} ({hit/max(tot,1):.4f}); vsearch>=tau cands {nv}; misses by region {dict(miss)}")
# identity agreement on shared pairs
R = sys.argv[-1]
cand = collections.defaultdict(dict)
for line in open(f"{pilot}/cand_R{R}.tsv"):
    q, t, idn = line.split("\t")[:3]; cand[q][md5idx[t]] = float(idn)/100
d = np.array([(need[m][ri], cand[m][ri]) for m in need for ri in need[m] if ri in cand[m]])
diff = d[:,0]-d[:,1]
print("pairs", len(d), "prfba-vsearch id diff pct:", np.percentile(diff,[0.1,1,5,50,95,99,99.9]).round(4))
for tau in (0.987,0.995):
    a, b = d[:,0]>=tau, d[:,1]>=tau
    print(tau, "both", (a&b).sum(), "prfba only", (a&~b).sum(), "vsearch only", (~a&b).sum())
