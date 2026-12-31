"""Q1 rebuild, PLAN.md "Reported to the paper": the self-annotated database's statistics, computed the way the paper's
current numbers were (paragraphs "Self-annotated genomes" and "Novel-organism database"; definitions from
funcvote_rast/scripts/rasttk/mag335/compare.py and build_input.py of 2026-12-24):
- function kinds per gene: blank; hypothetical = exactly 'hypothetical protein', 'hypothetical' or 'uncharacterized
  protein' (case ignored); named = the rest; a named string with 'hypothetical' in it is uninformative. The paper's
  "function not labeled hypothetical" = named minus uninformative; its "labeled hypothetical" = hypothetical plus
  uninformative;
- genes named only by kmer_v1: the build manifest's n_function_kmer_v1;
- genetic code of a genome: GTDB-Tk's translation table (identify/), or for a genome its ANI screen placed (no row),
  table 4 if Prodigal's single-genome training with table 4 raises the coding density by more than 5 points to over
  70%, else 11; a contig is read with another code when Prodigal's meta model for it used another table;
- species clusters: count, with a QC-passing member, with members from two or more runs, joining a C and a B-self member;
- GTDB-Tk: domain and deepest named rank of each member.
Control: the 12-08 folder must give the paper's numbers. Usage: db_stats.py; writes
runs/novel_mag_db_adopted/evidence/db_stats/{db_stats.json,genomes_old.tsv,genomes_new.tsv}."""
import collections
import json
import multiprocessing as mp
import os
import re
import statistics
import sys

import pyrodigal

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", ".."))
from mag_pipeline import common as C, novel_db as N  # noqa: E402

OLD = N.OUT
NEW = os.path.join(os.path.dirname(OLD), "novel_mag_db_adopted")
EV = os.path.join(NEW, "evidence", "db_stats")
HYP = {"hypothetical protein", "hypothetical", "uncharacterized protein"}
RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")


def kind(s):
    s = re.sub(r"\s+", " ", s or "").strip()
    if not s:
        return "blank"
    if s.lower() in HYP:
        return "hypothetical"
    return "uninformative" if "hypothetical" in s.lower() else "informative"


def density(S, code):
    g = pyrodigal.GeneFinder(meta=False)
    g.train(*S, translation_table=code)
    return sum(x.end - x.begin + 1 for s in S for x in g.find_genes(s)) / sum(map(len, S))


def code_of(job):
    root, sha, code = job
    tab, c = {}, None
    for line in open(os.path.join(root, "annot", sha, "genes.gff")):
        if line.startswith("# Sequence Data"):
            c = re.search('seqhdr="([^" ]*)', line).group(1)
        elif line.startswith("# Model Data"):
            tab[c] = int(re.search(r"transl_table=(\d+)", line).group(1))
    contigs = [(n, s) for n, _, s in C.read_fasta(os.path.join(root, "query_fasta", f"{sha}.fa"))]
    src = "gtdbtk"
    if code is None:
        S = [s.encode() for _, s in contigs]
        a, b = density(S, 11), density(S, 4)
        code, src = (4 if b - a > .05 and b > .7 else 11), "ani_screen"
    genes_other = 0
    for n, _ in N.proteins(os.path.join(root, "annot", sha, "genes.faa")):
        genes_other += tab[n.rsplit("_", 1)[0]] != code
    return sha, dict(code=code, code_source=src, contigs=len(contigs),
                     contigs_other_code=sum(1 for n, _ in contigs if n in tab and tab[n] != code), genes_other_code=genes_other)


def stats(root, tt_files):
    man = C.read_tsv(os.path.join(root, "db", "manifest.tsv"))
    cls = {r["sha256"]: r["class"] for r in C.read_tsv(os.path.join(root, "final", "classes.tsv"))}
    rast = N.read_rast_cache(os.path.join(root, "rast_functions.tsv"))
    tt = {}
    for p in tt_files:
        tt.update({k: int(v) for k, v in (line.rstrip("\n").split("\t") for line in open(p))})
    with mp.Pool(16) as pool:
        codes = dict(pool.map(code_of, [(root, m["sha256"], tt.get(m["genome_id"])) for m in man], chunksize=1))
    rows, kinds_all = [], collections.Counter()
    for m in man:
        k = collections.Counter(kind(rast.get(N.md5(s), "")) for _, s in N.proteins(os.path.join(root, "annot", m["sha256"], "genes.faa")))
        kinds_all.update(k)
        lin = [t.split("__", 1)[-1] for t in m["gtdbtk_r232"].split(";")]
        deep = max((i for i, t in enumerate(lin) if t), default=-1)
        rows.append(dict(genome_id=m["genome_id"], sample=m["sample"], cls=cls[m["sha256"]], keep=m["keep"], hq=m["hq"],
                         completeness=float(m["checkm2_completeness"]), bp=int(m["bp"]), cluster=m["species_cluster"],
                         genes=sum(k.values()), informative=k["informative"], hypothetical=k["hypothetical"],
                         uninformative=k["uninformative"], blank=k["blank"], kmer_v1=int(m["n_function_kmer_v1"]),
                         gtdb_domain=lin[0] if lin and lin[0] else "", gtdb_rank=RANKS[deep] if deep >= 0 else "none",
                         gtdb_species=lin[6] if len(lin) > 6 else "", **codes[m["sha256"]]))
    n = sum(r["genes"] for r in rows)
    by_cl = collections.defaultdict(list)
    for r in rows:
        by_cl[r["cluster"]].append(r)
    med = lambda v: round(statistics.median(v), 1) if v else None  # noqa: E731
    sub = lambda c: [r for r in rows if r["cls"] == c]  # noqa: E731
    code4 = [r for r in rows if r["code"] == 4]
    code11 = [r for r in rows if r["code"] == 11]
    sp = [r for r in rows if r["gtdb_rank"] == "species"]
    out = dict(
        genomes=len(rows), runs=len({r["sample"] for r in rows}), keep=sum(r["keep"] == "1" for r in rows),
        hq=sum(r["hq"] == "1" for r in rows), median_completeness=med([r["completeness"] for r in rows]),
        mbp=round(sum(r["bp"] for r in rows) / 1e6), by_class={c: dict(n=len(sub(c)), median_completeness=med([r["completeness"] for r in sub(c)]),
                                                                       mbp=round(sum(r["bp"] for r in sub(c)) / 1e6),
                                                                       keep=sum(r["keep"] == "1" for r in sub(c)),
                                                                       hq=sum(r["hq"] == "1" for r in sub(c))) for c in ("C", "B-self")},
        species_clusters=len(by_cl), clusters_with_keep=sum(any(r["keep"] == "1" for r in v) for v in by_cl.values()),
        clusters_two_or_more_runs=sum(len({r["sample"] for r in v}) >= 2 for v in by_cl.values()),
        clusters_joining_c_and_bself=sum(len({r["cls"] for r in v}) > 1 for v in by_cl.values()),
        genes=n, kinds=dict(kinds_all),
        share_not_hypothetical=round(100 * kinds_all["informative"] / n, 1),
        share_labeled_hypothetical=round(100 * (kinds_all["hypothetical"] + kinds_all["uninformative"]) / n, 1),
        share_no_function=round(100 * kinds_all["blank"] / n, 1),
        median_genome_not_hypothetical=round(100 * statistics.median(r["informative"] / r["genes"] for r in rows), 1),
        kmer_v1_genes=sum(r["kmer_v1"] for r in rows), kmer_v1_share=round(100 * sum(r["kmer_v1"] for r in rows) / n, 1),
        gtdbtk=dict(classified=sum(r["gtdb_rank"] != "none" for r in rows),
                    domains=dict(collections.Counter(r["gtdb_domain"] for r in rows)),
                    deepest_rank=dict(collections.Counter(r["gtdb_rank"] for r in rows)),
                    species_calls_by_class=dict(collections.Counter(r["cls"] for r in sp)),
                    distinct_species=len({r["gtdb_species"] for r in sp}),
                    class_c_deepest_rank=dict(collections.Counter(r["gtdb_rank"] for r in sub("C")))),
        genetic_code=dict(genomes_code4=len(code4), genomes_code11=len(code11),
                          code_source=dict(collections.Counter(r["code_source"] for r in rows)),
                          code11_genomes_with_contigs_read_code4=sum(r["contigs_other_code"] > 0 for r in code11),
                          code11_contigs_read_code4=sum(r["contigs_other_code"] for r in code11),
                          code4_genomes=[dict(genome_id=r["genome_id"], contigs=r["contigs"], contigs_read_code11=r["contigs_other_code"])
                                         for r in code4],
                          genes_on_contigs_read_with_other_code=sum(r["genes_other_code"] for r in rows)))
    return rows, out


if __name__ == "__main__":
    os.makedirs(EV, exist_ok=True)
    tt_old = [os.path.join(OLD, "gtdbtk", "identify", "gtdbtk.translation_table_summary.tsv")]
    rows_o, old = stats(OLD, tt_old)
    old["paper_numbers"] = dict(genomes=335, runs=37, keep=261, hq=120, median_completeness=83.8, mbp=888,
                                c=dict(n=77, median_completeness=66.0, mbp=184), bself=dict(n=258, median_completeness=90.1),
                                species_clusters=210, clusters_with_keep=155, clusters_two_or_more_runs=51,
                                clusters_joining_c_and_bself=0, genes=929755, share_not_hypothetical=47.5,
                                share_labeled_hypothetical=20.2, share_no_function=32.3, median_genome_not_hypothetical=45.8,
                                kmer_v1_genes=36030, kmer_v1_share=3.9, gtdb_bacterial=304, gtdb_archaeal=31,
                                ranks=dict(species=128, genus=144, family=41, order=18, **{"class": 4}), distinct_species=38,
                                class_c=dict(genus=55, family=9, order=9, **{"class": 4}),
                                code11_contigs_read_code4=1051, code11_genomes=89, code4_contigs=107, code4_read_code11=34,
                                genes_other_code=5151)
    tt_new = tt_old + [os.path.join(NEW, "gtdbtk_new", "identify", "gtdbtk.translation_table_summary.tsv")]
    rows_n, new = stats(NEW, tt_new)
    for name, rows in (("old", rows_o), ("new", rows_n)):
        C.write_tsv(os.path.join(EV, f"genomes_{name}.tsv"), rows, list(rows[0]))
    rec = dict(old_12_08=old, adopted=new, created=C.now_ct())
    C.write_json(os.path.join(EV, "db_stats.json"), rec)
    print(json.dumps(rec, indent=1, default=str))
