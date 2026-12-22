"""L0.5 mapping inputs: PILOT/map/short.fa (SPAdes scaffolds 500-999 bp, length with N's as rolib asm-stats),
ge500.fa (asm/contigs.fa + short.fa, the bowtie2 target), short.bed (one CONCOCT part per short scaffold).
usage: map_prep.py S"""
import os, sys
S = sys.argv[1]
P = f"/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/{S}/map"
ROLL = os.path.expanduser(f"~/Documents/salterns_rollout_local/rollout/{S}")
os.makedirs(P, exist_ok=True)
ge1k = {l[1:].split()[0] for l in open(f"{ROLL}/asm/contigs.fa") if l.startswith(">")}
recs, name, seq = [], None, []
def flush():
    if name is not None:
        recs.append((name, "".join(seq)))
with open(f"{ROLL}/asm/spades/scaffolds.fasta") as f:
    for line in f:
        if line.startswith(">"):
            flush(); name = line[1:].split()[0]; seq = []
        else:
            seq.append(line.strip())
flush()
n_short = bp_short = n_ge1k = 0
with open(f"{P}/short.fa", "w") as o, open(f"{P}/short.bed", "w") as b:
    for n, s in recs:
        L = len(s)
        if L >= 1000:
            assert n in ge1k, n; n_ge1k += 1
        elif L >= 500:
            o.write(f">{n}\n")
            for i in range(0, L, 80):
                o.write(s[i:i + 80] + "\n")
            b.write(f"{n}\t0\t{L}\t{n}.concoct_part_0\n")
            n_short += 1; bp_short += L
assert n_ge1k == len(ge1k)
os.system(f"cat {ROLL}/asm/contigs.fa {P}/short.fa > {P}/ge500.fa")
print(f"short scaffolds 500-999 bp: {n_short} / {bp_short} bp; >= 1 kb {n_ge1k}; < 500 bp {len(recs) - n_short - n_ge1k}")
