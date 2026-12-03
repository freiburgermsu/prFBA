#!/usr/bin/env python3
"""GROW inputs for the unassembled-read cascade: the 2,206 MAGs (CheckM >= 50 / < 10) of the 133 GROW samples,
their GTDB R232 lineages, 95% ANI species groups (skani), per-sample own-MAG lists and the sample sheet.

Writes into <out>/meta: genomes/ (symlinks), lineages.tsv, skani_triangle.tsv, species_groups.json,
own_<sample>.txt, samples.tsv (sample, r1, r2 [comma lists over the sample's runs], assembly, @own list).

Species groups: greedy centroids in decreasing CheckM quality (completeness - 5 x contamination); a MAG joins
the first representative at ANI >= 95 with an aligned fraction >= 50% of either genome (an incomplete MAG
covers only part of its representative), else it becomes a representative.
usage: grow_build_meta.py OUT [--threads 8]
"""
import csv, glob, json, os, subprocess, sys, collections

OUT = sys.argv[1]
THREADS = sys.argv[sys.argv.index("--threads") + 1] if "--threads" in sys.argv else "8"
G = os.path.expanduser("~/Documents/MicrobiomeNotebooks/grow")
AB = f"{G}/assembly_binning_2026"
RAW = "/mnt/cold/Documents/GROW_raw_metagenomes"
SKANI = os.path.expanduser("~/Documents/prFBA/bin/skani")
M = os.path.join(OUT, "meta")
os.makedirs(f"{M}/genomes", exist_ok=True)

# MAGs and quality (selected_<sample>.tsv rows with pass_50_10 == 1)
mags, qual = {}, {}
for sel in sorted(glob.glob(f"{AB}/work/checkm/*/selected_*.tsv")):
    d = os.path.dirname(sel)
    for r in csv.DictReader(open(sel), delimiter="\t"):
        if r.get("pass_50_10", "1") != "1":
            continue
        fa = os.path.join(d, "fasta", r["assembly_name"] + ".fna")
        if os.path.exists(fa):
            mags[r["assembly_name"]] = fa
            qual[r["assembly_name"]] = float(r["completeness"]) - 5 * float(r["contamination"])
lin = {}
for f in glob.glob(f"{AB}/gtdbtk/gtdbtk.*.summary.tsv") + glob.glob(f"{AB}/gtdbtk_belowfloor/gtdbtk.*.summary.tsv"):
    for r in csv.DictReader(open(f), delimiter="\t"):
        lin[r["user_genome"]] = r["classification"]
missing_tax = sorted(set(mags) - set(lin))
missing_fa = sorted(set(lin) - set(mags))
print(f"MAGs with FASTA {len(mags)}, with lineage {len(lin)}; no lineage {len(missing_tax)}, no FASTA {len(missing_fa)}")
keep = sorted(set(mags) & set(lin))
for n in keep:
    dst = f"{M}/genomes/{n}.fna"
    if not os.path.lexists(dst):
        os.symlink(mags[n], dst)
with open(f"{M}/lineages.tsv", "w") as fo:
    fo.write("accession\ttaxonomy\n")
    for n in keep:
        fo.write(f"{n}\t{lin[n]}\n")

# skani all-vs-all (sparse: only pairs it can estimate, ~>= 80% ANI)
tri = f"{M}/skani_triangle.tsv"
if not os.path.exists(tri):
    lst = f"{M}/skani_list.txt"
    open(lst, "w").write("".join(f"{M}/genomes/{n}.fna\n" for n in keep))
    subprocess.run(["nice", "-n", "15", SKANI, "triangle", "-l", lst, "-t", THREADS, "--sparse", "-o", tri + ".part"], check=True)
    os.replace(tri + ".part", tri)
nb = collections.defaultdict(dict)
for r in csv.DictReader(open(tri), delimiter="\t"):
    a = os.path.basename(r["Ref_file"])[:-4]
    b = os.path.basename(r["Query_file"])[:-4]
    if float(r["ANI"]) >= 95 and max(float(r["Align_fraction_ref"]), float(r["Align_fraction_query"])) >= 50:
        nb[a][b] = nb[b][a] = float(r["ANI"])
reps, groups = [], {}
for n in sorted(keep, key=lambda x: -qual[x]):
    hit = next((r for r in reps if r in nb[n]), None)
    if hit is None:
        reps.append(n)
    else:
        groups[n] = hit
json.dump(groups, open(f"{M}/species_groups.json", "w"), indent=0)
print(f"species groups: {len(reps)} representatives, {len(groups)} MAGs grouped")

# per-sample own MAGs + sample sheet
by_sample = collections.defaultdict(list)
for n in keep:
    by_sample[n.split("__", 1)[1]].append(n)
runs = collections.defaultdict(list)
for r in csv.DictReader(open(f"{G}/raw_metagenomes_sra/runs.tsv"), delimiter="\t"):
    runs[r["sample"]].append(r["Run"])
rows, problems = [], []
for s in sorted(runs):
    r1 = [f"{RAW}/{s}/{x}_1.fastq.gz" for x in runs[s]]
    r2 = [f"{RAW}/{s}/{x}_2.fastq.gz" for x in runs[s]]
    asm = os.path.join(OUT, "assemblies", f"{s}.contigs.fa")
    miss = [p for p in r1 + r2 if not os.path.exists(p)]
    if miss:
        problems.append(f"{s}: missing {len(miss)} read files")
        continue
    own = f"{M}/own_{s}.txt"
    open(own, "w").write("\n".join(by_sample.get(s, [])) + "\n")
    rows.append([s, ",".join(r1), ",".join(r2), asm, "@" + own])
# largest samples last so the first results arrive early
size = {r[0]: sum(os.path.getsize(p) for p in r[1].split(",")) for r in rows}
rows.sort(key=lambda r: size[r[0]])
with open(f"{M}/samples.tsv", "w") as fo:
    fo.write("sample\tr1\tr2\tassembly\town_mags\n")
    for r in rows:
        fo.write("\t".join(r) + "\n")
print(f"samples {len(rows)}; samples without MAGs {sum(1 for r in rows if not by_sample.get(r[0]))}; problems {problems}")
