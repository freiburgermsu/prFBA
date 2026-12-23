#!/usr/bin/env python
"""Speeds up refine_x.py: shadow CheckM2 and GUNC environments whose `diamond` answers from a sequence cache (rebin_multi/scripts/dmnd_cache.py), primed with
production's own iteration-0 DIAMOND rows for the chosen samples. A pruned bin's proteins are almost all unchanged, so only new gene calls are searched, with the
tool's own flags.   usage: prime_cache.py S[,S...]   -> <OUT>/dmnd/{checkm2,gunc}/{dmnd_cache.tsv,env/bin}"""
import hashlib
from lim_common import *
from lim_store import fasta
SH = f"{HOME}/Documents/prFBA-taxfold/mag_pipeline/analysis/rebin_multi/scripts/dmnd_cache.py"


def main(samples):
    for tool, env in (("checkm2", CM2_ENV), ("gunc", GUNC_ENV)):
        d = f"{OUT}/dmnd/{tool}"; os.makedirs(f"{d}/env/bin", exist_ok=True)
        for f in os.listdir(f"{env}/bin"):
            if f != "diamond" and not os.path.lexists(f"{d}/env/bin/{f}"): os.symlink(f"{env}/bin/{f}", f"{d}/env/bin/{f}")
        open(f"{d}/env/bin/diamond", "w").write(f"#!/usr/bin/env bash\nexport DMND_CACHE_DIR={d} DMND_REAL={env}/bin/diamond\nexec {HOME}/Documents/py_venv/bin/python -I {SH} \"$@\"\n"); os.chmod(f"{d}/env/bin/diamond", 0o755)
    seen = {t: set() for t in ("checkm2", "gunc")}
    for t in seen:
        p = f"{OUT}/dmnd/{t}/dmnd_cache.tsv"
        if os.path.exists(p): seen[t] = {l.split("\t", 1)[0] for l in open(p)}
    for st, s, run in run_dirs():
        if st != "prod" or s not in samples: continue
        q = f"{run}/iter0/qc"
        for t in seen:
            H = {}
            if t == "checkm2":
                for p in glob.glob(f"{q}/checkm2/out/diamond_output/DIAMOND_RESULTS*"):
                    for l in open(p): k, r = l.rstrip("\n").split("\t", 1); H.setdefault(k, []).append(r)
                it = ((f"{os.path.basename(p)[:-4]}Ω{n}", a) for p in sorted(glob.glob(f"{q}/checkm2/out/protein_files/*.faa")) for n, a in fasta(p))
            else:
                for p in glob.glob(f"{q}/gunc/diamond_output/*.out"):
                    m = os.path.basename(p).split(".diamond.")[0]
                    for l in open(p): k, r = l.rstrip("\n").split("\t", 1); H.setdefault(f"{m}Ω{k}", []).append(r)
                it = ((f"{os.path.basename(p)[:-len('.genecalls.faa')]}Ω{n}", a) for p in sorted(glob.glob(f"{q}/gunc/gene_calls/*.genecalls.faa")) for n, a in fasta(p))
            with open(f"{OUT}/dmnd/{t}/dmnd_cache.tsv", "a") as fh:
                n = 0
                for k, a in it:
                    h = hashlib.md5(a.encode()).hexdigest()
                    if h in seen[t]: continue
                    seen[t].add(h); n += 1; fh.writelines(f"{h}\t{r}\n" for r in H.get(k, ["NOHIT"]))
            print(s, t, n, "sequences", flush=True)


if __name__ == "__main__": main(set(sys.argv[1].split(",")))
