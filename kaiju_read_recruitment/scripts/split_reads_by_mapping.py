#!/usr/bin/env python3
"""Split reads into nucleotide-RECOVERED vs LEFTOVER from minimap2 PAF, with each recovered
read's best MAG (the truth label for calibrating protein-level recruitment).

Same rule as EmilyKin/leftover_reads_analysis/parse_paf_16s.py: a read is recovered if any
alignment to a MAG contig (target 'MAG_name::contig', not 'fig|...') has gap-compressed
identity 1-de >= --min-id (0.80) and alignment block length >= --min-aln (200).
Best MAG = the passing MAG alignment with the highest AS (ties: more matches).

Reads come from the FASTQ (so reads with no alignment at all are counted as leftover).
MAG names in the index use '_' for '.' (CAN_1_bin_107); --mag-dir maps them back to the
dereplicated_genomes names (CAN_1_bin.107).

usage: minimap2 -c -x map-ont -N 5 ... | split_reads_by_mapping.py --fastq R.fastq --mag-dir D --out reads.tsv
"""
import argparse, glob, os, sys


def fastq_lengths(path):
    with open(path) as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline(); fh.readline(); fh.readline()
            yield h[1:].split()[0], len(s.rstrip("\n"))


def tag(fields, key):
    for t in fields[12:]:
        if t.startswith(key):
            return t[len(key):]
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fastq", required=True)
    ap.add_argument("--mag-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-id", type=float, default=0.80)
    ap.add_argument("--min-aln", type=int, default=200)
    a = ap.parse_args()
    mags = [os.path.basename(p)[:-3] for p in glob.glob(os.path.join(a.mag_dir, "*.fa"))]
    idx2mag = {m.replace(".", "_"): m for m in mags}

    best = {}   # read -> dict
    sub = {}    # read -> (AS, mag, identity, block) of best failing MAG alignment
    for line in sys.stdin:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        t = f[5]
        if "::" not in t or t.startswith("fig|"):
            continue
        mag = idx2mag.get(t.split("::", 1)[0])
        if mag is None:
            continue
        nmatch, blen = int(f[9]), int(f[10])
        if blen <= 0:
            continue
        de = tag(f, "de:f:")
        ident = 1.0 - float(de) if de is not None else nmatch / blen
        AS = int(tag(f, "AS:i:") or 0)
        r = f[0]
        if ident < a.min_id or blen < a.min_aln:
            # remember the best sub-threshold MAG alignment (reported for leftover reads only)
            c = (AS, mag, ident, blen)
            if r not in sub or c[0] > sub[r][0]:
                sub[r] = c
            continue
        rec = best.get(r)
        if rec is None:
            best[r] = rec = {"mags": {}, "best": None}
        prev = rec["mags"].get(mag)
        if prev is None or AS > prev:
            rec["mags"][mag] = AS
        cand = (AS, nmatch, mag, ident, blen, int(f[3]) - int(f[2]))
        if rec["best"] is None or cand[:2] > rec["best"][:2]:
            rec["best"] = cand

    n = nrec = 0
    with open(a.out, "w") as fo:
        fo.write("read_id\tread_len\tstatus\tbest_mag\tidentity\taln_block\tq_span\tAS\tn_mags\tsecond_mag\tsecond_AS\tsub_mag\tsub_identity\tsub_block\n")
        for rid, rlen in fastq_lengths(a.fastq):
            n += 1
            rec = best.get(rid)
            if rec is None:
                sb = sub.get(rid)
                sbs = f"{sb[1]}\t{sb[2]:.4f}\t{sb[3]}" if sb else "\t\t"
                fo.write(f"{rid}\t{rlen}\tleftover\t\t\t\t\t\t0\t\t\t{sbs}\n")
                continue
            nrec += 1
            AS, nm, mag, ident, blen, qspan = rec["best"]
            others = sorted(((s, m) for m, s in rec["mags"].items() if m != mag), reverse=True)
            sm, sAS = (others[0][1], others[0][0]) if others else ("", "")
            fo.write(f"{rid}\t{rlen}\trecovered\t{mag}\t{ident:.4f}\t{blen}\t{qspan}\t{AS}\t{len(rec['mags'])}\t{sm}\t{sAS}\t\t\t\n")
    print(f"reads {n}, recovered {nrec} ({100*nrec/max(n,1):.2f}%), leftover {n-nrec}", file=sys.stderr)


if __name__ == "__main__":
    main()
