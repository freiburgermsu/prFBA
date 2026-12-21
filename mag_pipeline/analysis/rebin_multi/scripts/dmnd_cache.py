"""Sequence-level DIAMOND cache (copied from the pilot; DMND_CACHE_DIR is now required) for CheckM2 and GUNC runs. The pilot's ~840 bins are overlapping subsets of the same
contigs, so CheckM2's per-bin proteins are ~6x redundant (1.97 M proteins, 345 k unique sequences in the first 762 bins).
DIAMOND (CheckM2's flags, unchanged) runs once per unique sequence; hits are copied to every protein with that sequence.

Two modes:
  wrapper:  installed as `diamond` first on PATH (shim/diamond). `diamond blastp --query Q -o O ...` (CheckM2's call)
            answers from the cache and runs the real DIAMOND, with the same flags, only on sequences not yet cached.
            Any other subcommand (`diamond help`) goes straight to the real binary.
  resume:   dmnd_cache.py --resume-batch BATCH_DIR THREADS: builds CheckM2's query (header genome + 'Ω' + protein id)
            from BATCH_DIR/out/protein_files/*.faa and writes BATCH_DIR/out/diamond_output/DIAMOND_RESULTS.tsv, for
            `checkm2 predict --resume`.
Cache: PILOT/checkm2/dmnd_cache.tsv (md5 of the protein sequence <TAB> DIAMOND row columns 2..12, or NOHIT).
"""
import fcntl, glob, hashlib, os, subprocess, sys, tempfile

REAL = os.environ.get("DMND_REAL", "/home/freiburger/Documents/salterns_rollout_local/envs/checkm2/bin/diamond")
# GUNC: DMND_REAL=<bt_gunc diamond 2.1.24>, DMND_CACHE_DIR=PILOT/gunc (one cache per database/flag set)
DB = "/home/freiburger/Documents/salterns_rollout_local/refdata/checkm2/CheckM2_database/uniref100.KO.1.dmnd"
CACHE_DIR = os.environ["DMND_CACHE_DIR"]   # per sample: multi/<S>/checkm2 or multi/<S>/gunc
CACHE = f"{CACHE_DIR}/dmnd_cache.tsv"
LOCK = f"{CACHE_DIR}/dmnd_cache.lock"
SEP = "Ω"


def read_fa(path):
    name, buf = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def load_cache():
    c = {}
    if os.path.exists(CACHE):
        with open(CACHE) as f:
            for line in f:
                k, v = line.rstrip("\n").split("\t", 1)
                c.setdefault(k, []).append(v)          # all rows of a query (several HSPs are kept, as CheckM2 does)
    return c


def annotate(records, args_wo_io, threads, log=sys.stderr):
    """records: list of (header, seq). Returns list of output rows (header + DIAMOND columns 2..12)."""
    md5 = [hashlib.md5(s.encode()).hexdigest() for _, s in records]
    with open(LOCK, "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_SH)
        cache = load_cache()
    new = {}
    for (h, s), k in zip(records, md5):
        if k not in cache and k not in new:
            new[k] = s
    print(f"dmnd_cache: {len(records)} proteins, {len(set(md5))} unique, {len(new)} not cached", file=log, flush=True)
    if new:
        with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR", "/tmp")) as td:
            q, o = f"{td}/q.faa", f"{td}/o.tsv"
            with open(q, "w") as fh:
                for k, s in new.items():
                    fh.write(f">{k}\n{s}\n")
            cmd = [REAL, "blastp", "--query", q, "-o", o] + args_wo_io
            if "--threads" not in args_wo_io:
                cmd += ["--threads", str(threads)]
            if os.environ.get("DMND_BLOCK") and "--block-size" not in cmd:
                cmd += ["--block-size", os.environ["DMND_BLOCK"]]
            if os.environ.get("DMND_BLOCK") and "--block-size" in cmd:
                # FM memory floor: CheckM2's --lowmem block size (0.5). On a 300-protein test the KO of every hit
                # was the same as at 2.0 (5/90 hits named a different UniRef100 member of the same KO).
                cmd[cmd.index("--block-size") + 1] = os.environ["DMND_BLOCK"]
            if "--tmpdir" in args_wo_io:            # CheckM2's own tmpdir is removed after its call; use ours
                i = cmd.index("--tmpdir")
                cmd[i + 1] = td
            subprocess.check_call(cmd)
            hits = {}
            with open(o) as f:
                for line in f:
                    k, rest = line.rstrip("\n").split("\t", 1)
                    hits.setdefault(k, []).append(rest)
        with open(LOCK, "w") as lk:
            fcntl.flock(lk, fcntl.LOCK_EX)
            cur = load_cache()
            with open(CACHE, "a") as fh:
                for k in new:
                    if k not in cur:
                        for v in hits.get(k, ["NOHIT"]):
                            fh.write(f"{k}\t{v}\n")
            fcntl.flock(lk, fcntl.LOCK_UN)
        cache.update({k: hits.get(k, ["NOHIT"]) for k in new})
    rows = []
    for (h, _), k in zip(records, md5):
        for v in cache[k]:
            if v != "NOHIT":
                rows.append(f"{h}\t{v}\n")
    return rows


def checkm2_args(threads):
    # CheckM2 1.1.0 DiamondRunner flags (defaultValues + blocksize 2 without --lowmem)
    return ["--outfmt", "6", "--max-target-seqs", "1", "--threads", str(threads), "--db", DB, "--query-cover", "80",
            "--subject-cover", "80", "--id", "30", "--evalue", "1e-05", "--block-size", "2.0", "--quiet"]


def main():
    a = sys.argv[1:]
    if a and a[0] == "--resume-batch":
        B, th = a[1], int(a[2])
        recs = []
        for faa in sorted(glob.glob(f"{B}/out/protein_files/*.faa")):
            g = os.path.splitext(os.path.basename(faa))[0]
            recs += [(f"{g}{SEP}{n}", s) for n, s in read_fa(faa)]
        rows = annotate(recs, checkm2_args(th), th)
        od = f"{B}/out/diamond_output"
        os.makedirs(od, exist_ok=True)
        for f in glob.glob(f"{od}/DIAMOND_RESULTS*"):
            os.remove(f)
        with open(f"{od}/DIAMOND_RESULTS.tsv.part", "w") as fh:
            fh.writelines(rows)
        os.replace(f"{od}/DIAMOND_RESULTS.tsv.part", f"{od}/DIAMOND_RESULTS.tsv")
        print(f"dmnd_cache: wrote {len(rows)} hit rows for {len(recs)} proteins", flush=True)
        return
    if not a or a[0] != "blastp":
        os.execv(REAL, [REAL] + a)
    a = a[1:]
    q = o = None
    rest = []
    i, th = 0, 1
    while i < len(a):
        if a[i] in ("--query", "-q"):
            q = a[i + 1]; i += 2; continue
        if a[i] in ("-o", "--out"):
            o = a[i + 1]; i += 2; continue
        if a[i] in ("--threads", "-p"):
            th = int(a[i + 1])
        rest.append(a[i]); i += 1
    recs = list(read_fa(q))
    rows = annotate(recs, rest, th)
    with open(o, "w") as fh:
        fh.writelines(rows)


if __name__ == "__main__":
    main()
