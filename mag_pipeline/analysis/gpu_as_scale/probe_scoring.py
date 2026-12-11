"""Probe minimap2 2.28's effective scoring (AS) for the step-8 read preset (-x sr, production flags) and the contig
preset (-x map-ont), with synthetic reads of known edits, and score the same (read, window) pairs with gpusw's warp
kernel under its default scheme and under a minimap2-emulating scheme. Tiny: seconds of CPU, < 100 MB of GPU.
Output: results/probe_scoring.json. Design: README.md."""
import json, os, random, subprocess, sys, tempfile

MM2 = "/home/freiburger/Documents/EmilyKin/meta/mag_gene_ab/tools/minimap2-2.28_x64-linux/minimap2"
HERE = os.path.dirname(os.path.abspath(__file__))
rng = random.Random(20261210)
REF = "".join(rng.choice("ACGT") for _ in range(20000))
COMP = str.maketrans("ACGT", "TGCA")


def mutate(s, pos, kind, L=1):
    if kind == "sub":
        b = s[pos]
        return s[:pos] + rng.choice([c for c in "ACGT" if c != b]) + s[pos + 1:]
    if kind == "ins":
        return s[:pos] + "".join(rng.choice("ACGT") for _ in range(L)) + s[pos:]
    if kind == "del":
        return s[:pos] + s[pos + L:]


def cases(rlen):
    out = []
    start = 5000
    base = REF[start:start + rlen]
    out.append(("exact", 0, base, start))
    for k in (1, 2, 4, 8):
        s = base
        for p in sorted(rng.sample(range(30, rlen - 30), k)):
            s = mutate(s, p, "sub")
        out.append((f"sub{k}", k, s, start))
    for p in (0, 1, 3, 10):
        out.append((f"end_sub@{p}", p, mutate(base, p, "sub"), start))
    for L in (1, 2, 3, 5, 10, 15, 20, 25, 30, 40):
        if L < rlen // 3:
            out.append((f"ins{L}", L, mutate(base, rlen // 2, "ins", L), start))
            out.append((f"del{L}", L, mutate(base, rlen // 2, "del", L), start))
    return out


def run_mm2(preset, extra, reads):
    with tempfile.TemporaryDirectory() as d:
        open(f"{d}/ref.fa", "w").write(">ref\n" + REF + "\n")
        with open(f"{d}/q.fa", "w") as fh:
            for i, (name, _, s, _) in enumerate(reads):
                fh.write(f">q{i}\n{s}\n")
        p = subprocess.run([MM2, "-x", preset, *extra, f"{d}/ref.fa", f"{d}/q.fa"], capture_output=True,
                           text=True, check=True)
    best = {}
    for line in p.stdout.splitlines():
        f = line.split("\t")
        tags = {t[:2]: t[5:] for t in f[12:]}
        if tags.get("tp") != "P":
            continue
        i = int(f[0][1:])
        best[i] = dict(AS=int(tags["AS"]), NM=int(tags["NM"]), qs=int(f[2]), qe=int(f[3]), cg=tags.get("cg"),
                       matches=int(f[9]), blen=int(f[10]), s1=int(tags.get("s1", 0)))
    return best


def gpu_scores(reads, schemes):
    try:
        from gpusw.warp import score_pairs
    except Exception as e:  # noqa: BLE001
        return {"error": repr(e)}
    q = [s for _, _, s, _ in reads]
    r = [REF[st - 50:st + len(s) + 50] for _, _, s, st in reads]
    out = {}
    for name, sc in schemes.items():
        res = score_pairs(q, r, sc)
        out[name] = dict(score=res["score"].tolist(), matches=res["matches"].tolist(),
                         columns=res["columns"].tolist())
    return out


SCHEMES = {"gpusw_default": dict(match=2, mismatch=-4, gap_open=-6, gap_extend=-2),
           # minimap2 charges q + L*e for a gap of length L; gpusw charges open + (L-1)*extend
           "emulate_sr_short_gaps": dict(match=2, mismatch=-8, gap_open=-14, gap_extend=-2),
           "emulate_ont_short_gaps": dict(match=2, mismatch=-4, gap_open=-6, gap_extend=-2)}

res = {}
for preset, extra, rlen in (("sr", ["-c", "-N", "1000", "-p", "0.5", "--secondary=yes", "--frag=no"], 150),
                            ("map-ont", ["-c", "-N", "1000", "-p", "0.5"], 1500)):
    reads = cases(rlen)
    mm = run_mm2(preset, extra, reads)
    g = gpu_scores(reads, SCHEMES)
    rows = []
    for i, (name, k, s, _) in enumerate(reads):
        row = dict(case=name, k=k, len=len(s), mm2=mm.get(i))
        if "error" not in g:
            row.update({sn: g[sn]["score"][i] for sn in SCHEMES})
        rows.append(row)
    res[preset] = dict(read_len=rlen, flags=extra, rows=rows, gpu_error=g.get("error"))
os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
json.dump(res, open(os.path.join(HERE, "results", "probe_scoring.json"), "w"), indent=1)
for preset, v in res.items():
    print(f"== {preset} (read {v['read_len']} bp)  gpu_error={v['gpu_error']}")
    print(f"{'case':14s} {'AS':>5s} {'NM':>3s} {'qs-qe':>9s} {'cigar':22s} " + " ".join(f"{s[:18]:>18s}" for s in SCHEMES))
    for r in v["rows"]:
        m = r["mm2"] or {}
        print(f"{r['case']:14s} {m.get('AS', '-')!s:>5s} {m.get('NM', '-')!s:>3s} "
              f"{str(m.get('qs', '-')) + '-' + str(m.get('qe', '-')):>9s} {str(m.get('cg', '-'))[:22]:22s} "
              + " ".join(f"{r.get(s, '-')!s:>18s}" for s in SCHEMES))
