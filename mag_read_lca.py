#!/usr/bin/env python
"""
mag_read_lca.py — Kaiju-style read classification against GENOMES (nucleotide), built on
prFBA's MAG logic.

Kaiju (Menzel, Ng & Krogh, Nat Commun 7:11257, 2016) classifies a read by its best-scoring
match in a protein database: every database sequence that ties at the best score is kept, and
the read goes to the lowest common ancestor (LCA) of their taxa. This module does the same thing
with genomic DNA instead of proteins, and adds prFBA's rules for MAGs (`mag_skani_hits.py`,
`select_references.py`):

| Kaiju (protein)                              | here (nucleotide)                                        |
|----------------------------------------------|----------------------------------------------------------|
| six-frame peptides, best single fragment     | the read itself, both strands; its best local alignment  |
| FM-index seeds + greedy extension, score>=65 | minimap2 seed-chain-extend (`-c`), alignment score AS    |
| all best-score proteins -> LCA (max 20)      | all genomes tied at the best AS -> LCA (`tie_as`, exact) |
| nodes.dmp of NCBI taxa                       | synthetic GTDB tree; each MAG is a species leaf          |
| no notion of distance (score cut-off only)   | identity TIERS cap the depth (prFBA tiered abstention)   |
| kaiju2table read counts per taxon            | per-node and per-MAG read counts, leaf and clade kept apart |

Decisions, made explicitly:
* **Ties on AS, tiers on identity.** AS is Kaiju's tie rule and minimap2's own primary/secondary
  basis; read identity (gap-compressed, 1 - `de`) is prFBA's tier rule, the analog of 16S
  identity for an ASV and of skani ANI for a MAG.
* **One alignment per genome** (the genome_id dedup stage of `select_references.py`): repeats
  inside one genome are not ties.
* **Genome groups: a genome shares the leaf of the genome it is grouped to** (`--genome-groups`,
  JSON {genome: target genome}). A reference of the same species as one MAG (the step-1 skani
  search: ANI >= 95%, AF >= 50%, same species as exactly one MAG) carries that MAG's leaf taxid,
  so a read that matches only the reference is still a leaf call for that MAG. A MAG grouped to
  another MAG (a species split across catalogue MAGs, e.g. the campaigns' MAG -> representative
  species_groups.json) shares the representative's leaf the same way. Chains resolve to their
  root (A -> B -> C puts A and B on C's leaf, whatever the key order); a cycle is an error. Any
  other reference becomes its own leaf under its GTDB lineage (one leaf per GTDB species:
  species dedup by taxonomy), which lets the LCA climb for reads of unbinned relatives.
  - A grouped MAG still gets its own path and leaf node, unused (`--member-leaves keep`, the
    default), so taxids stay identical to an ungrouped build of the same genomes and across
    leave-out and per-sample DBs (the campaigns replay build_info argv and merge taxids across
    tier DBs). `--member-leaves drop` removes those unused nodes after numbering: the surviving
    taxids keep their numbers (gaps, not renumbering), and the flag is recorded in argv. Code
    from before this flag cannot replay that argv ("unrecognized arguments"): build no drop
    dataset DB while a campaign worker that replays it (gpu_campaign.py, wetland_handoff_worker.py,
    run_project.sh) still runs the older module.
  - The shared leaf keeps the representative's name even in a DB that leaves the representative
    out (`--exclude`, `--include`): the tree never depends on which genomes are in db.fna, so
    reads.tsv's node_name can name a genome that is not in that DB.
  - `.mags.tsv` puts a shared leaf's reads on ONE row (`species_rep`), never under every member:
    the representative when it is in the DB, else the included member with the longest assembly
    (then fewest contigs, then id), else the representative (reads that only grouped references
    could give). The other members show 0 leaf reads; `species_group_size` and
    `species_group_in_db` say how many MAG rows share the leaf and how many are in the DB.
    Reading it:
    - the credited row depends on which members a DB holds (an own-tier DB built with --include
      and the dataset DB of the same sample can credit different rows), so join .mags.tsv across
      tiers or samples on `leaf_taxid` (identical in every DB of a genome set), never on `mag` or
      `species_rep`;
    - do not filter on `in_db` before summing `nt_leaf`: a credited row can have in_db 0 when no
      member is in the DB, and its reads are then reference-only;
    - on the credited row `nt_leaf_own` counts reads tied to ANY MAG's contigs on the shared leaf,
      not only that row's MAG.
* **Tiers:** a read keeps a leaf call only if its best identity >= `t_species`; below that it is
  capped at its genus node, below `t_genus` at its family node, and below `t_family` it is
  unclassified (prFBA abstains below the family floor). The per-read thresholds are NOT the
  genome-ANI `ANI_KNOBS`: sequencing error lowers a read's identity to its own genome, and local
  identity scatters around ANI. 0.95 for species credit is backed by step 1 (80% moves reads
  across species). `t_genus` defaults to 0.95 too, from `calibrate` on CAN_2 nanopore reads
  (kaiju_read_recruitment/NUCLEOTIDE_LCA.md): a 0.85-0.95 genus band put 19% of the reads of an
  absent single-MAG genus on ANOTHER genus's node, so a read below species identity goes to its
  family node unless an LCA tie already climbed to a genus. The `calibrate` subcommand measures
  all thresholds against self-inclusion and leave-one-MAG-out truth; recalibrate per platform.
* **Leaf credit and clade mass are reported apart, never summed**, as read counts (no genome
  length normalization), like kaiju2table.
* **Hardware: GPU backend (`--backend auto`, the default, picks it when present).** minimap2 does
  seeding and chaining on the CPU (no `-c`); each candidate (read, genome window) pair is then
  scored on the GPU by `gpusw.warp` (gpuSW branch `warp-cooperative-kernel`): one pair per
  32-thread warp, the read split across lanes in registers, an anti-diagonal wavefront passed by
  register shuffles, long reads in 256-column strips, a diagonal band from the chain
  (half-width max(500, 5% of the read)), and the matches / gap-compressed columns carried along
  the optimal path, so identity = minimap2's 1 - de. CAN_2 (100,087 nanopore reads, RTX 5070
  Ti, 6 CPU threads): 42.5 s end to end against 61 s for `--backend cpu` (minimap2 -c, cached
  index); GPU scoring 5.6 s for 170,733 pairs (up to 115 kb), chaining 21.5 s. 98.6% of reads
  get the identical call; leave-one-MAG-out false credit 18.6% vs 18.5% at 0.95, 4.4% vs 4.3% at
  0.985. The earlier one-pair-per-thread `gpusw` kernel was slower than the CPU (17.6 GCUPS,
  6 kb cap). `build` also writes the minimap2 index; both backends reuse it.

Subcommands
-----------
  build      genome FASTA dirs + lineages + genome groups -> DB dir
             (db.fna with contigs renamed '<genome>::<contig>', genomes.tsv, nodes.dmp,
             names.dmp, taxa.tsv, build_info.json). --exclude drops genomes from db.fna only;
             the taxonomy always holds every genome, so taxids agree across leave-out DBs.
             --exclude-groups also drops the genomes grouped (directly or through a chain) to an
             excluded one; --exclude-species also drops every genome on an excluded genome's
             leaf (the species absent, not just the MAG).
  classify   reads -> minimap2 -> slim PAF (PREFIX.paf.gz) -> per-read Kaiju-format output
             (PREFIX.reads.tsv; columns 1-3 are Kaiju's C/U, read, taxid) + PREFIX.nodes.tsv,
             PREFIX.mags.tsv, PREFIX.rank_genus.tsv, PREFIX.rank_family.tsv, PREFIX.summary.json.
             --paf reuses a saved PAF; --index uses a prebuilt minimap2 index (incl. the legacy
             EmilyKin combined_full_ont.mmi: 'CAN_1_bin_107::contig' names resolve to
             CAN_1_bin.107, 'fig|' 16S targets are skipped).
  calibrate  truth labels (a recovered/leftover split) + a full-DB classification + leave-one-
             MAG-out classifications -> threshold curves and the thresholds that hold false
             leaf credit at a target rate. With genome groups, a left-out MAG whose leaf keeps
             another genome in the leave-out DB is a species-PRESENT test (recruitment to the
             shared leaf), else species-ABSENT (false credit); the two pools are reported apart
             (loo_pooled_present / loo_pooled_absent) beside the legacy pooled numbers. A --db
             where MAGs share a leaf needs an explicit --gate-pool (the legacy 'all' blends
             species-present successes into the pool that picks thresholds). An absent pool from
             leave-out sets that hold out only part of a split species tests that species only
             as present (loo_present_mags lists them): it is not a whole-species absence test.
             Hold the whole group out (build --exclude ... --exclude-species, passed as LOO_DB)
             before choosing thresholds from the absent pool.

Usage
-----
  python mag_read_lca.py build --genomes ~/Documents/EmilyKin/dereplicated_genomes \
      --genomes refs/ --taxonomy mag_taxonomy.json --taxonomy manifest.tsv \
      --genome-groups genome_groups_exclusive.json --out DB [--exclude @loo_A.txt]
  python mag_read_lca.py classify --db DB --reads R.fastq --out OUT/CAN_2 --threads 8
  python mag_read_lca.py calibrate --db DB --split reads_split.tsv --full OUT/CAN_2 \
      --loo A:OUT/loo_A:@loo_A.txt --loo B:OUT/loo_B:@loo_B.txt --out OUT/calibration.json
      (--loo TAG:PREFIX:MAGS:LOO_DB names the leave-out DB, whose included flags decide which
      left-out MAGs still have a conspecific in the DB; --gate-pool absent picks thresholds on
      the species-absent reads only)

Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import argparse
import csv
import glob
import gzip
import json
import os
import re
import subprocess
import sys
import time
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from mag_skani_hits import ACC_RE, RANKS, split_lineage, stem  # noqa: E402

MINIMAP2_DEFAULT = os.path.expanduser(
    "~/Documents/EmilyKin/meta/mag_gene_ab/tools/minimap2-2.28_x64-linux/minimap2")

# node ranks written to nodes.dmp (Kaiju/NCBI vocabulary); RANKS[0] 'domain' -> 'superkingdom'
DMP_RANK = dict(zip(RANKS, ["superkingdom", "phylum", "class", "order", "family", "genus", "species"]))
PFX = dict(zip(RANKS, ["d__", "p__", "c__", "o__", "f__", "g__", "s__"]))
TREE_RANKS = RANKS[:-1]          # domain .. genus are internal nodes; the leaf is species rank

DEFAULT_READ_KNOBS = dict(
    min_block=200,     # alignment block length floor (the recovered rule, leftover_reads_analysis)
    id_floor=0.80,     # a hit below this identity does not count at all (the recovered rule)
    cov_min=0.0,       # aligned fraction of the read (q_span/read_len); 0 = off (AF analog)
    tie_as=0,          # genomes with AS >= best_AS - tie_as tie (Kaiju: exact ties, 0)
    tie_frac=0.0,      # ... or AS >= (1 - tie_frac) * best_AS: a relative tie band (prFBA identity
                       #   band analog; ~0.03 of AS is ~1 point of identity with map-ont scoring)
    t_species=0.95,    # best identity >= this keeps a leaf (species) call   [step 1: 95% identity]
    t_genus=0.95,      # >= this: at most the genus node  [calibrated, CAN_2 ONT: 0.85 -> 19% wrong genus]
    t_family=0.80,     # >= this: at most the family node; below: unclassified (= id_floor)
    species_gate="identity",  # 'identity' or 'deficit' (expected identity from Phred - identity)
    t_deficit=0.02,    # deficit gate: leaf call only if exp_identity - identity <= this
    max_ties=20,       # Kaiju's max_matches_SI: tie lists longer than this are flagged
)
TIER_RANK = {"species": "species", "genus": "genus", "family": "family"}


def log(msg):
    print(f"[mag_read_lca] {msg}", file=sys.stderr, flush=True)


def _open(path, mode="rt"):
    """Open plain or gzip text by content (gzip magic bytes), not by file name; writes go by name."""
    if "r" in mode:
        with open(path, "rb") as fh:
            gz = fh.read(2) == b"\x1f\x8b"
    else:
        gz = path.endswith(".gz")
    return gzip.open(path, mode) if gz else open(path, mode)


def _id_list(arg):
    """'a,b,c' or '@file' (comma/whitespace separated) -> set of ids."""
    if not arg:
        return set()
    if arg.startswith("@"):
        arg = open(arg[1:]).read()
    return {x for x in re.split(r"[,\s]+", arg) if x}


# =========================================================================== taxonomy
class Taxonomy:
    """parent/rank/name maps over integer taxids (1 = root), with LCA and rank ancestors."""

    def __init__(self, parent, rank, name):
        self.parent, self.rank, self.name = parent, rank, name
        self._depth = {}

    @classmethod
    def from_dmp(cls, db):
        parent, rank, name = {}, {}, {}
        with open(os.path.join(db, "nodes.dmp")) as fh:
            for line in fh:
                f = [x.strip() for x in line.split("|")]
                parent[int(f[0])], rank[int(f[0])] = int(f[1]), f[2]
        with open(os.path.join(db, "names.dmp")) as fh:
            for line in fh:
                f = [x.strip() for x in line.split("|")]
                name[int(f[0])] = f[1]
        return cls(parent, rank, name)

    def depth(self, t):
        d = self._depth.get(t)
        if d is None:
            d = 0 if t == 1 else self.depth(self.parent[t]) + 1
            self._depth[t] = d
        return d

    def lineage(self, t):
        out = [t]
        while t != 1:
            t = self.parent[t]
            out.append(t)
        return out          # leaf .. root

    def lca(self, taxids):
        taxids = list(taxids)
        if not taxids:
            return None
        a = taxids[0]
        for b in taxids[1:]:
            da, db_ = self.depth(a), self.depth(b)
            while da > db_:
                a, da = self.parent[a], da - 1
            while db_ > da:
                b, db_ = self.parent[b], db_ - 1
            while a != b:
                a, b = self.parent[a], self.parent[b]
        return a

    def ancestor_at_rank(self, t, rank):
        for x in self.lineage(t):
            if self.rank.get(x) == rank:
                return x
        return None

    def cap(self, t, rank):
        """t, or its ancestor at `rank` when t lies below that rank."""
        anc = self.ancestor_at_rank(t, rank)
        return anc if anc is not None else t

    def is_ancestor_or_self(self, a, t):
        return a in self.lineage(t)


def resolve_groups(groups, genome_set=None):
    """Genome group map {genome: target genome} -> {genome: root}: each key is followed through the
    map until a genome that is not itself a key. A self-map (A: A) is dropped; a cycle is an error.
    The result does not depend on key order, and a star-shaped map (no target is also a key, as in
    the campaigns' MAG -> representative maps) comes back unchanged. genome_set (optional) only
    makes the cycle error name the genomes in the cycle that are outside the build's genome set."""
    roots = {}
    for k in groups:
        x, seen = k, [k]
        while x in groups and groups[x] != x:
            x = groups[x]
            if x in seen:
                msg = "genome group cycle: " + " -> ".join(seen + [x])
                outside = sorted(set(seen) - set(genome_set)) if genome_set is not None else []
                if outside:
                    msg += (f" ({outside[:10]} not in this genome set: chains resolve over the whole "
                            f"--genome-groups map)")
                raise SystemExit(msg)
            seen.append(x)
        if x != k:
            roots[k] = x
    return roots


def build_tree(lineages, mags, groups, member_leaves="keep"):
    """Synthetic GTDB tree with MAG leaves (the build_kaiju_mag_db.py construction, generalized).

    lineages : genome -> {domain..species} (split_lineage dict; '' where unknown)
    mags     : set of MAG ids (each is its own species-rank leaf, named by the MAG id)
    groups   : genome -> target genome (the genome shares the target's leaf; chains resolve to
               their root, see resolve_groups)
    member_leaves : 'keep' (default) or 'drop' the nodes no genome's leaf uses after grouping

    Nodes are path-keyed (a name under two different parents stays two nodes). A blank rank gets
    a placeholder unique to that genome, so two genomes with no genus name never share a genus.
    An ungrouped reference becomes a leaf per GTDB species ('s__<species>'), or its own leaf when
    the species is blank. A grouped MAG still gets its own path and leaf, so numbering is the same
    as without groups; 'drop' deletes the unused nodes AFTER numbering (gaps, never renumbering),
    so the surviving taxids still agree with 'keep' DBs. Returns (parent, rank, name, genome2leaf)."""
    groups = resolve_groups(groups)
    parent, rank, name = {1: 1}, {1: "no rank"}, {1: "root"}
    key2id = {}

    def node(key, par, rk, label):
        if key not in key2id:
            t = len(parent) + 1
            key2id[key] = t
            parent[t], rank[t], name[t] = par, rk, label
        return key2id[key]

    def path_node(genome, lin):
        par, path = 1, []
        for r in TREE_RANKS:
            nm = (lin.get(r) or "").strip()
            if r == "domain" and not nm:
                nm = "Bacteria"
            label = PFX[r] + nm if nm else f"{PFX[r]}unnamed[{genome}]"
            path.append(label)
            par = node(tuple(path), par, DMP_RANK[r], label)
        return par, path

    genome2leaf = {}
    for g in sorted(mags):
        par, path = path_node(g, lineages.get(g, {}))
        genome2leaf[g] = node(("MAG", g), par, "species", g)
    for g in sorted(set(lineages) - set(mags)):
        if g in groups:
            continue
        lin = lineages[g]
        par, path = path_node(g, lin)
        sp = (lin.get("species") or "").strip()
        key = tuple(path) + (("s__" + sp),) if sp else ("REF", g)
        genome2leaf[g] = node(key, par, "species", "s__" + sp if sp else g)
    for k, root in sorted(groups.items()):
        if root not in genome2leaf:
            raise SystemExit(f"genome group {k} -> {root}: target not in the genome set")
        genome2leaf[k] = genome2leaf[root]
    if member_leaves == "drop":
        # keep only root and the lineages of leaves some genome uses (genome2leaf covers every
        # genome, excluded ones too, so the pruned tree does not depend on --exclude/--include)
        keep = {1}
        for t in set(genome2leaf.values()):
            while t not in keep:
                keep.add(t)
                t = parent[t]
        for t in [t for t in parent if t not in keep]:
            del parent[t], rank[t], name[t]
    return parent, rank, name, genome2leaf


def load_lineages(paths):
    """genome -> split_lineage dict, from any mix of:
    * JSON {genome: {phylum, class, ..., genus[, species]}} (EmilyKin mag_taxonomy.json);
    * GTDB-Tk summary TSV (user_genome, classification);
    * a manifest TSV with 'accession' and 'taxonomy' columns (KBDL GTDB load manifests);
    * a GTDB taxonomy TSV (no header: 'RS_GCF_x.1<TAB>d__..;s__..')."""
    out = {}
    for path in paths or []:
        if path.endswith(".json"):
            for g, ranks in json.load(open(path)).items():
                lin = {r: "" for r in RANKS}
                for r in RANKS:
                    v = ranks.get(r) or ranks.get(r.capitalize()) or ""
                    if r == "domain" and not v:
                        v = ranks.get("superkingdom") or ranks.get("Kingdom") or ""
                    lin[r] = re.sub(r"^[dpcofgs]__", "", str(v))
                out[g] = lin
            continue
        with _open(path) as fh:
            first = fh.readline().rstrip("\n").split("\t")
            if "user_genome" in first and "classification" in first:
                iu, ic = first.index("user_genome"), first.index("classification")
            elif "accession" in first and "taxonomy" in first:
                iu, ic = first.index("accession"), first.index("taxonomy")
            else:
                iu, ic = 0, 1
                out[re.sub(r"^(GB|RS)_", "", first[0])] = split_lineage(first[1])
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) > max(iu, ic):
                    out[re.sub(r"^(GB|RS)_", "", f[iu])] = split_lineage(f[ic])
    return out


# =========================================================================== build
def genome_files(dirs):
    """genome id -> FASTA path. id = GCA/GCF accession when the file name has one, else the stem."""
    files = {}
    for d in dirs:
        paths = sorted(sum((glob.glob(os.path.join(d, e)) for e in
                            ("*.fa", "*.fna", "*.fasta", "*.fa.gz", "*.fna.gz", "*.fasta.gz")), []))
        if not paths:
            raise SystemExit(f"no FASTA files under {d}")
        for p in paths:
            m = ACC_RE.search(os.path.basename(p))
            g = m.group(1) if m else stem(p)
            if g in files:
                raise SystemExit(f"duplicate genome id {g}: {files[g]} and {p}")
            files[g] = p
    return files


def cmd_build(a):
    files = genome_files(a.genomes)
    lineages = load_lineages(a.taxonomy)
    raw = json.load(open(a.genome_groups)) if a.genome_groups else {}
    # chains resolve on the whole map, before the genome-set filter, so a chain whose middle genome
    # is not in this genome set still reaches its root
    roots = resolve_groups(raw, files)
    groups = {r: m for r, m in raw.items() if r in files and r in roots}   # direct targets (genomes.tsv 'group')
    tree_groups = {r: roots[r] for r in groups}
    member_leaves = getattr(a, "member_leaves", None) or "keep"
    mag_dirs = set(a.mags or [a.genomes[0]])
    mags = {g for g, p in files.items() if os.path.dirname(os.path.abspath(p)) in
            {os.path.abspath(d) for d in mag_dirs}}
    missing = sorted(g for g in files if g not in lineages)
    if missing and not a.allow_missing_lineage:
        raise SystemExit(f"{len(missing)} genomes have no lineage (e.g. {missing[:5]}); "
                         f"add --taxonomy or pass --allow-missing-lineage")
    for g in files:
        lineages.setdefault(g, {r: "" for r in RANKS})
    lineages = {g: lineages[g] for g in files}
    exclude = _id_list(a.exclude)
    if getattr(a, "include", None):
        inc = _id_list(a.include)
        missing_inc = inc - set(files)
        if missing_inc:
            raise SystemExit(f"--include ids not in the genome set: {sorted(missing_inc)[:10]}")
        exclude |= set(files) - inc
    unknown = exclude - set(files)
    if unknown:
        raise SystemExit(f"--exclude ids not in the genome set: {sorted(unknown)}")

    # the tree is pure (it never depends on --exclude/--include); the closures below need its leaves
    parent, rank, name, genome2leaf = build_tree(lineages, mags, tree_groups, member_leaves)
    if a.exclude_groups:     # also drop genomes grouped to an excluded one, through chains too
        drop = set(exclude)
        while True:
            more = {k for k, m in raw.items() if m in drop} - drop
            if not more:
                break
            drop |= more
        exclude |= drop & set(files)
    if getattr(a, "exclude_species", False):
        # the species absent, not just the MAG: every genome on an explicitly excluded genome's leaf.
        # Only explicit --exclude ids: closing over the --include complement would drop a sample's own
        # member MAG whenever its representative is outside the sample.
        leaves = {genome2leaf[g] for g in _id_list(a.exclude)}
        exclude |= {g for g in files if genome2leaf[g] in leaves}
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "nodes.dmp"), "w") as fn, \
         open(os.path.join(a.out, "names.dmp"), "w") as fm, \
         open(os.path.join(a.out, "taxa.tsv"), "w") as ft:
        ft.write("taxid\tparent\trank\tname\n")
        for t in sorted(parent):
            fn.write(f"{t}\t|\t{parent[t]}\t|\t{rank[t]}\t|\n")
            fm.write(f"{t}\t|\t{name[t]}\t|\t\t|\tscientific name\t|\n")
            ft.write(f"{t}\t{parent[t]}\t{rank[t]}\t{name[t]}\n")

    t0 = time.time()
    rows, n_contigs_total, bases_total = [], 0, 0
    with open(os.path.join(a.out, "db.fna"), "w") as fo:
        for g in sorted(files):
            inc = g not in exclude
            n, L = 0, 0
            with _open(files[g]) as fh:
                for line in fh:
                    if line.startswith(">"):
                        n += 1
                        if inc:
                            fo.write(f">{g}::{line[1:].split()[0]}\n")
                    else:
                        L += len(line.strip())
                        if inc:
                            fo.write(line)
            if inc:
                n_contigs_total += n
                bases_total += L
            rows.append(dict(genome=g, kind="mag" if g in mags else "ref", included=int(inc),
                             leaf_taxid=genome2leaf[g], leaf_name=name[genome2leaf[g]],
                             group=groups.get(g, ""), n_contigs=n, length=L, path=files[g]))
    with open(os.path.join(a.out, "genomes.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    src = sum((["--genomes", d] for d in a.genomes), []) + sum((["--mags", d] for d in (a.mags or [])), []) + \
        sum((["--taxonomy", t] for t in (a.taxonomy or [])), []) + \
        (["--genome-groups", a.genome_groups] if a.genome_groups else []) + \
        (["--allow-missing-lineage"] if a.allow_missing_lineage else []) + \
        (["--member-leaves", member_leaves] if member_leaves != "keep" else [])
    # argv holds only what shapes the taxonomy (replayed by the campaigns into per-sample DBs);
    # the selection flags (--exclude, --include, --exclude-groups, --exclude-species) stay out of it
    info = dict(argv=src, genomes=len(files), mags=len(mags), refs=len(files) - len(mags),
                refs_grouped=len(groups), excluded=sorted(exclude),
                db_contigs=n_contigs_total, db_bases=bases_total, taxonomy_nodes=len(parent),
                missing_lineage=missing, taxonomy_sources=a.taxonomy,
                genome_groups=a.genome_groups, write_seconds=round(time.time() - t0, 1),
                member_leaves=member_leaves, mags_grouped=sum(g in mags for g in groups),
                group_chains={k: tree_groups[k] for k in sorted(groups) if tree_groups[k] != groups[k]},
                exclude_groups=bool(a.exclude_groups),
                exclude_species=bool(getattr(a, "exclude_species", False)))
    if a.index:
        mm = a.minimap2 or MINIMAP2_DEFAULT
        cmd = [mm, "-x", a.preset, "-I", "64G", "-t", str(a.threads), "-d",
               os.path.join(a.out, f"db.{a.preset}.mmi"), os.path.join(a.out, "db.fna")]
        log("indexing: " + " ".join(cmd))
        subprocess.run(cmd, check=True)
        info["index"] = cmd
    json.dump(info, open(os.path.join(a.out, "build_info.json"), "w"), indent=1)
    log(json.dumps({k: v for k, v in info.items() if k != "excluded"}))


class GenomeTable:
    def __init__(self, db):
        self.rows = {}
        with open(os.path.join(db, "genomes.tsv")) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                r["leaf_taxid"] = int(r["leaf_taxid"])
                self.rows[r["genome"]] = r
        # legacy combined-index names ('CAN_1_bin_107' for CAN_1_bin.107)
        self.alias = {g.replace(".", "_"): g for g in self.rows}

    def resolve(self, target):
        """PAF target name -> genome id, or None for a target outside the DB (e.g. 'fig|' 16S)."""
        if "::" not in target or target.startswith("fig|"):
            return None
        g = target.split("::", 1)[0]
        if g in self.rows:
            return g
        return self.alias.get(g)


def mag_leaf_credit(gt):
    """Which MAG row of .mags.tsv carries each leaf's reads -> (credit, size, in_db), keyed by leaf
    taxid: the credited genome, the number of MAG rows on the leaf, and how many of them are in the DB.

    Groups are read from shared leaf_taxid, not from the 'group' column, so DBs built before chains
    and member-leaf credit existed (the campaigns' MAG -> representative DBs) work unchanged. The
    nominal representative (the leaf's one ungrouped MAG, or the MAG the leaf is named after) carries
    the reads when it is in the DB. Otherwise the included member with the longest assembly, then
    fewest contigs, then id: the DB has no CheckM2 score, members are conspecific so length mostly
    tracks completeness, and the key comes from genomes.tsv alone, so a given subset of members
    credits the same row in every sample. With no member in the DB the nominal row keeps the reads
    (they can only come from grouped references), so none are lost."""
    by_leaf = defaultdict(list)
    for r in gt.rows.values():
        if r["kind"] == "mag":
            by_leaf[r["leaf_taxid"]].append(r)
    credit, size, in_db = {}, {}, {}
    for t, rows in by_leaf.items():
        inc = [r for r in rows if str(r["included"]) == "1"]
        roots = [r for r in rows if not r["group"]]
        nominal = roots[0] if len(roots) == 1 else next((r for r in rows if r["genome"] == r["leaf_name"]), None)
        if nominal is not None and str(nominal["included"]) == "1":
            pick = nominal
        elif inc:
            pick = min(inc, key=lambda r: (-int(r["length"]), int(r["n_contigs"]), r["genome"]))
        else:
            pick = nominal or min(rows, key=lambda r: r["genome"])
        credit[t], size[t], in_db[t] = pick["genome"], len(rows), len(inc)
    return credit, size, in_db


# =========================================================================== reads + PAF
_PHRED_ERR = None


def expected_identity(qual):
    """Mean per-base accuracy implied by the Phred string (1 - mean error probability)."""
    global _PHRED_ERR
    import numpy as np
    if _PHRED_ERR is None:
        _PHRED_ERR = 10.0 ** (-(np.arange(256) - 33).clip(0, 93) / 10.0)
    q = np.frombuffer(qual.encode() if isinstance(qual, str) else qual, dtype=np.uint8)
    return float(1.0 - _PHRED_ERR[q].mean()) if len(q) else None


_MATE = re.compile(r"/[12]$")


def norm_id(name):
    """Read/pair id as minimap2 reports it: first word, a trailing /1 or /2 dropped."""
    return _MATE.sub("", name)


def read_pairs(path1, path2=None):
    """Yield (id, length, expected_identity) per read, or per PAIR when path2 is given: the pair is
    the unit (id without /1 /2; length and Phred identity from mate 1)."""
    if path2 is None:
        for rid, n, e in read_fastx(path1):
            yield norm_id(rid), n, e
        return
    for (r1, n1, e1), (r2, _, _) in zip(read_fastx(path1), read_fastx(path2)):
        a, b = norm_id(r1), norm_id(r2)
        if a != b:
            raise SystemExit(f"mate files out of step: {r1} vs {r2}")
        yield a, n1, e1


def read_fastx(path):
    """Yield (read_id, length, expected_identity or None) from FASTQ or FASTA (plain or .gz)."""
    with _open(path) as fh:
        line = fh.readline()
        if line.startswith(">"):
            rid, n = line[1:].split()[0], 0
            for line in fh:
                if line.startswith(">"):
                    yield rid, n, None
                    rid, n = line[1:].split()[0], 0
                else:
                    n += len(line.strip())
            yield rid, n, None
            return
        while line:
            seq = fh.readline().rstrip("\n")
            fh.readline()
            qual = fh.readline().rstrip("\n")
            yield line[1:].split()[0], len(seq), expected_identity(qual)
            line = fh.readline()


def _tag(fields, key):
    for t in fields[12:]:
        if t.startswith(key):
            return t[len(key):]
    return None


def parse_paf_line(f):
    """PAF fields -> (read, read_len, target, AS, nmatch, identity, block, q_span)."""
    nmatch, blen = int(f[9]), int(f[10])
    de = _tag(f, "de:f:")
    ident = 1.0 - float(de) if de is not None else (nmatch / blen if blen else 0.0)
    AS = _tag(f, "AS:i:")
    AS = int(AS) if AS is not None else nmatch
    return f[0], int(f[1]), f[5], AS, nmatch, ident, blen, int(f[3]) - int(f[2])


def collect_hits(lines, gt, knobs, slim_out=None):
    """PAF lines -> read -> {genome: (AS, nmatch, identity, block, q_span)} (best alignment per
    genome, reliability-gated), plus the set of reads with any in-DB alignment at all."""
    k = {**DEFAULT_READ_KNOBS, **(knobs or {})}
    hits, any_aln, skipped = defaultdict(dict), set(), Counter()
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        if slim_out is not None:
            keep = [t for t in f[12:] if t[:5] in ("tp:A:", "de:f:", "AS:i:", "NM:i:")]
            slim_out.write("\t".join(f[:12] + keep) + "\n")
        g = gt.resolve(f[5])
        if g is None:
            skipped["target_outside_db"] += 1
            continue
        rid, rlen, _, AS, nm, ident, blen, qspan = parse_paf_line(f)
        if blen <= 0:
            continue
        any_aln.add(rid)
        if blen < k["min_block"] or ident < k["id_floor"] or (rlen and qspan / rlen < k["cov_min"]):
            continue
        prev = hits[rid].get(g)
        if prev is None or (AS, nm) > prev[:2]:
            hits[rid][g] = (AS, nm, ident, blen, qspan)
    return hits, any_aln, skipped


def paf_groups(lines, gt, knobs, slim_out=None, skipped=None):
    """Consecutive PAF lines of one read (minimap2 keeps input order) -> (id, hits, any_aln), with
    the same per-genome best alignment and reliability gate as collect_hits, in O(1) memory."""
    k = {**DEFAULT_READ_KNOBS, **(knobs or {})}
    cur, hits, anyal = None, {}, False
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        if slim_out is not None:
            keep = [t for t in f[12:] if t[:5] in ("tp:A:", "de:f:", "AS:i:", "NM:i:")]
            slim_out.write("\t".join(f[:12] + keep) + "\n")
        q = norm_id(f[0])
        if q != cur:
            if cur is not None:
                yield cur, hits, anyal
            cur, hits, anyal = q, {}, False
        g = gt.resolve(f[5])
        if g is None:
            if skipped is not None:
                skipped["target_outside_db"] += 1
            continue
        _, rlen, _, AS, nm, ident, blen, qspan = parse_paf_line(f)
        if blen <= 0:
            continue
        anyal = True
        if blen < k["min_block"] or ident < k["id_floor"] or (rlen and qspan / rlen < k["cov_min"]):
            continue
        prev = hits.get(g)
        if prev is None or (AS, nm) > prev[:2]:
            hits[g] = (AS, nm, ident, blen, qspan)
    if cur is not None:
        yield cur, hits, anyal


def stream_records(groups, reads):
    """Merge PAF groups (in read order) with the read stream -> (id, len, exp_identity, hits, any_aln).
    Fails if the PAF holds a read the read stream never reaches (order mismatch)."""
    g = next(groups, None)
    for rid, rlen, expid in reads:
        if g is not None and g[0] == rid:
            yield rid, rlen, expid, g[1], g[2]
            g = next(groups, None)
        else:
            yield rid, rlen, expid, {}, False
    if g is not None:
        raise SystemExit(f"PAF read {g[0]} is not in the read file at that position: PAF and reads out of order")


def dict_records(reads, hits, any_aln):
    for rid, rlen, expid in reads:
        yield rid, rlen, expid, hits.get(rid, {}), rid in any_aln


# =========================================================================== decision
def resolve_read(read_hits, gt, tax, knobs):
    """Tier-independent part of the decision: the tie set and its LCA (Kaiju's rule).

    read_hits : {genome: (AS, nmatch, identity, block, q_span)} after the reliability gate
    Returns None when nothing passed, else a dict with best_AS, best_identity, best genome,
    the tied genomes and leaves, the LCA taxid, and the runner-up leaf's AS/identity."""
    if not read_hits:
        return None
    k = {**DEFAULT_READ_KNOBS, **(knobs or {})}
    order = sorted(read_hits.items(), key=lambda kv: (-kv[1][0], -kv[1][1], kv[0]))
    best_g, best = order[0]
    cut = min(best[0] - k["tie_as"], best[0] * (1.0 - k["tie_frac"]))
    tied = [g for g, h in order if h[0] >= cut]
    leaves = sorted({gt.rows[g]["leaf_taxid"] for g in tied})
    lca = tax.lca(leaves)
    best_id = max(read_hits[g][2] for g in tied)
    # runner-up: the best alignment to a leaf outside the tie set (margin diagnostics)
    second = next(((g, h) for g, h in order if gt.rows[g]["leaf_taxid"] not in leaves), None)
    return dict(best_genome=best_g, best_AS=best[0], best_identity=best_id, block=best[3],
                q_span=best[4], tied=tied, leaves=leaves, lca=lca,
                second_genome=second[0] if second else "",
                second_AS=second[1][0] if second else None,
                second_identity=second[1][2] if second else None)


def tier_of(identity, knobs):
    if identity >= knobs["t_species"]:
        return "species"
    if identity >= knobs["t_genus"]:
        return "genus"
    if identity >= knobs["t_family"]:
        return "family"
    return "below"


def apply_tiers(pre, tax, knobs, exp_identity=None):
    """Tier cap on top of the LCA -> (C/U, taxid, tier, reason).

    The final node is the LCA, or its ancestor at the tier's rank when the LCA is deeper than
    the read's identity supports (prFBA's tiered abstention). With species_gate='deficit' the
    species tier needs (expected identity from Phred - identity) <= t_deficit instead of
    identity >= t_species, so a low-quality read of the MAG's own population is not demoted for
    its sequencing error alone."""
    k = {**DEFAULT_READ_KNOBS, **(knobs or {})}
    if pre is None:
        return "U", 0, "none", "no_hit"
    ident = pre["best_identity"]
    tier = tier_of(ident, k)
    if k["species_gate"] == "deficit" and tier != "below" and exp_identity is not None:
        tier = "species" if (exp_identity - ident) <= k["t_deficit"] else (
            "genus" if ident >= k["t_genus"] else "family")
    if tier == "below":
        return "U", 0, tier, "below_family_floor"
    node = tax.cap(pre["lca"], TIER_RANK[tier])
    lca_is_leaf = tax.rank.get(pre["lca"]) == "species"
    if node == pre["lca"]:
        reason = "leaf" if lca_is_leaf else "lca"
    else:
        reason = "tier_cap" if lca_is_leaf else "lca+tier_cap"
    return "C", node, tier, reason


# =========================================================================== classify
def run_minimap2(a, target, base_level=True):
    mm = a.minimap2 or MINIMAP2_DEFAULT
    cmd = [mm] + (["-c"] if base_level else []) + ["-x", a.preset, "--secondary=yes", "-t", str(a.threads)] + \
        a.mm_args.split() + [target, a.reads] + ([a.reads2] if getattr(a, "reads2", None) else [])
    log("running: " + " ".join(cmd))
    errf = open(a.out + ".minimap2.log", "w")
    return subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=errf, text=True, bufsize=1 << 20), cmd


# ---------------------------------------------------------------- GPU backend (gpusw.warp)
GPU_SCHEME = dict(match=2, mismatch=-4, gap_open=-6, gap_extend=-2)   # minimap2 map-ont-like, one-piece gaps


def gpu_available():
    try:
        from gpusw import warp  # noqa: PLC0415
        return warp.warp_available()
    except Exception:  # noqa: BLE001
        return False


def choose_backend(requested):
    """'cpu' -> minimap2 -c; 'cuda' -> minimap2 chaining + gpusw.warp scoring; 'auto' -> cuda when
    gpusw.warp and a CUDA device are present, else cpu."""
    if requested == "cpu":
        return "cpu"
    ok = gpu_available()
    if requested == "cuda" and not ok:
        raise SystemExit("--backend cuda: gpusw.warp (gpuSW branch warp-cooperative-kernel) or a CUDA GPU is missing")
    return "cuda" if ok else "cpu"


def genome_codes(db):
    """DB contigs as one uint8 code array (A0 C1 G2 T3, other 4) + {contig: (offset, length)},
    cached beside db.fna as db.codes.npy / db.contigs.tsv and memory-mapped. Built by streaming db.fna
    into a disk-backed array (memory stays flat for multi-Gbp databases)."""
    import numpy as np  # noqa: PLC0415
    fna, npy, tsv = (os.path.join(db, x) for x in ("db.fna", "db.codes.npy", "db.contigs.tsv"))
    if not (os.path.exists(npy) and os.path.exists(tsv) and os.path.getmtime(npy) >= os.path.getmtime(fna)):
        from gpusw.warp import _LUT  # noqa: PLC0415
        log("caching genome codes for the GPU backend")
        total = json.load(open(os.path.join(db, "build_info.json")))["db_bases"]
        mm = np.lib.format.open_memmap(npy + ".tmp.npy", mode="w+", dtype=np.uint8, shape=(int(total),))
        off, rows, name, start = 0, [], None, 0
        with open(fna, "rb") as fh:
            for line in fh:
                if line.startswith(b">"):
                    if name is not None:
                        rows.append(f"{name}\t{start}\t{off - start}\n")
                    name, start = line[1:].strip().decode(), off
                else:
                    seq = line.rstrip(b"\r\n")
                    mm[off:off + len(seq)] = _LUT[np.frombuffer(seq, dtype=np.uint8)]
                    off += len(seq)
            if name is not None:
                rows.append(f"{name}\t{start}\t{off - start}\n")
        mm.flush()
        del mm
        if off != total:
            raise SystemExit(f"genome_codes: {off} bases read, build_info says {total}")
        os.replace(npy + ".tmp.npy", npy)
        with open(tsv, "w") as fo:
            fo.writelines(rows)
    codes = np.load(npy, mmap_mode="r")
    contigs = {}
    with open(tsv) as fh:
        for line in fh:
            n, o, l_ = line.rstrip("\n").split("\t")
            contigs[n] = (int(o), int(l_))
    return codes, contigs


def read_seqs(path):
    """Yield (read_id, sequence) from FASTQ or FASTA (plain or .gz)."""
    with _open(path) as fh:
        line = fh.readline()
        if line.startswith(">"):
            rid, buf = line[1:].split()[0], []
            for line in fh:
                if line.startswith(">"):
                    yield rid, "".join(buf)
                    rid, buf = line[1:].split()[0], []
                else:
                    buf.append(line.strip())
            yield rid, "".join(buf)
            return
        while line:
            seq = fh.readline().rstrip("\n")
            fh.readline()
            fh.readline()
            yield line[1:].split()[0], seq
            line = fh.readline()


def gpu_hits(a, gt, knobs, target, slim):
    """minimap2 chaining (no base-level alignment) -> per (read, genome) best chain -> oriented read
    and genome window (chain span + the read's overhangs + pad) -> banded warp-kernel score and
    gap-compressed identity on the GPU. Returns (hits, any_aln, skipped, stats) like collect_hits;
    writes the slim PAF with the GPU's AS / de so calibrate and --paf reruns work unchanged."""
    import numpy as np  # noqa: PLC0415
    from gpusw import warp  # noqa: PLC0415
    k = knobs
    t0 = time.time()
    codes, contigs = genome_codes(a.db)
    t_codes = time.time() - t0
    proc, cmd = run_minimap2(a, target, base_level=False)
    cand, any_aln, skipped = defaultdict(dict), set(), Counter()
    for line in proc.stdout:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        g = gt.resolve(f[5])
        if g is None:
            skipped["target_outside_db"] += 1
            continue
        any_aln.add(f[0])
        s1 = _tag(f, "s1:i:")
        s1 = int(s1) if s1 is not None else int(f[9])
        prev = cand[f[0]].get(g)
        if prev is None or s1 > prev[0]:
            cand[f[0]][g] = (s1, int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]))
    if proc.wait() != 0:
        raise SystemExit(f"minimap2 failed, see {a.out}.minimap2.log")
    t_chain = time.time() - t0 - t_codes
    hits = defaultdict(dict)
    batch = []
    st = Counter()

    def run_batch():
        Q = [b[2] for b in batch]
        bands = np.maximum(a.gpu_band_min, (a.gpu_band_frac * np.fromiter((len(q) for q in Q), float, len(Q))).astype(np.int64))
        tg = time.time()
        o = warp.score_pairs(Q, [b[3] for b in batch], GPU_SCHEME, diag=[b[4] for b in batch], band=bands)
        st["gpu_seconds"] += time.time() - tg
        st["pairs"] += len(batch)
        st["cells_computed"] += int(o["cells"])
        for (rid, g, _, _, _, c), sc, m, col, idn in zip(batch, o["score"], o["matches"], o["columns"], o["identity"]):
            sc, m, col, idn = int(sc), int(m), int(col), float(idn)
            _, qlen, qs, qe, strand, tname, ts, te = c
            slim.write(f"{rid}\t{qlen}\t{qs}\t{qe}\t{strand}\t{tname}\t{contigs[tname][1]}\t{ts}\t{te}\t"
                       f"{m}\t{col}\t255\ttp:A:P\tde:f:{(1.0 - idn) if col else 1.0:.6f}\tAS:i:{sc}\n")
            if col <= 0 or col < k["min_block"] or idn < k["id_floor"] or (qlen and (qe - qs) / qlen < k["cov_min"]):
                continue
            prev = hits[rid].get(g)
            if prev is None or (sc, m) > prev[:2]:
                hits[rid][g] = (sc, m, idn, col, qe - qs)
        batch.clear()

    for rid, seq in read_seqs(a.reads):
        cs = cand.get(rid)
        if not cs:
            continue
        fwd = warp.encode_dna(seq)
        rev = None
        for g, c in cs.items():
            _, qlen, qs, qe, strand, tname, ts, te = c
            coff, clen = contigs[tname]
            if strand == "+":
                start, q = ts - qs, fwd
                lo, hi = start - a.gpu_pad, te + (qlen - qe) + a.gpu_pad
            else:
                rev = warp.revcomp_codes(fwd) if rev is None else rev
                start, q = ts - (qlen - qe), rev
                lo, hi = start - a.gpu_pad, te + qs + a.gpu_pad
            lo, hi = max(lo, 0), min(hi, clen)
            batch.append((rid, g, q, np.asarray(codes[coff + lo:coff + hi]), start - lo, c))
        if len(batch) >= a.gpu_batch:
            run_batch()
    if batch:
        run_batch()
    stats = dict(backend="cuda", minimap2=cmd, codes_seconds=round(t_codes, 1), chain_seconds=round(t_chain, 1),
                 gpu_seconds=round(st["gpu_seconds"], 1), pairs=st["pairs"], cells_computed=st["cells_computed"],
                 gpu_scheme=GPU_SCHEME, band_min=a.gpu_band_min, band_frac=a.gpu_band_frac, pad=a.gpu_pad)
    return hits, any_aln, skipped, stats


# ---------------------------------------------------------------- GPU-native backend (gpusw.seedmap)
def gpu_seed_available():
    try:
        from gpusw import seedmap  # noqa: F401,PLC0415
        return gpu_available()
    except Exception:  # noqa: BLE001
        return False


def gpu_seed_index(db, part_bp=400_000_000):
    """DB_DIR/gpu_index_k19w10: minimizer index parts (<= 400 Mbp each, sized for an 8 GB card)."""
    from gpusw import seedmap  # noqa: PLC0415
    d = os.path.join(db, "gpu_index_k19w10")
    if not os.path.exists(os.path.join(d, "index.json")):
        codes, contigs = genome_codes(db)
        clist = sorted(((n, o, l_) for n, (o, l_) in contigs.items()), key=lambda x: x[1])
        seedmap.build_index(codes, clist, d, part_bp=part_bp, log=log)
    return d


_SEED_CACHE: dict = {}


def cached_seed_index(idx_dir):
    """One SeedIndex per index directory per process (a worker reuses it across samples)."""
    from gpusw import seedmap  # noqa: PLC0415
    key = os.path.abspath(idx_dir)
    for k_, v_ in _SEED_CACHE.items():          # at most one index resident on the GPU per process
        if k_ != key:
            v_.release()
    if key not in _SEED_CACHE:
        if len(_SEED_CACHE) >= 2:                  # keep host RAM bounded: the dataset index + one more
            _SEED_CACHE.pop(next(k for k in _SEED_CACHE if k != key))
        _SEED_CACHE[key] = seedmap.SeedIndex(idx_dir, keep_on_gpu=_keep_index_on_gpu(idx_dir))
    return _SEED_CACHE[key]


def _keep_index_on_gpu(idx_dir, frac=0.5):
    """Keep every part resident when the index takes < frac of the card's free memory."""
    from gpusw.seedmap import avail_bytes  # noqa: PLC0415
    need = sum(os.path.getsize(os.path.join(idx_dir, f)) for f in os.listdir(idx_dir) if f.endswith(".npz"))
    return need < frac * avail_bytes()


def lean_keep_mask(read_ordinal, mate, score, columns, min_columns):
    """Lean candidate store: keep rows aligning >= min_columns columns, plus each (read, mate)'s best row
    (highest score, then most columns, then first). All rows of a read must be in the arrays given."""
    import numpy as np  # noqa: PLC0415
    keep = columns >= min_columns
    if read_ordinal.size:
        key = read_ordinal.astype(np.int64) * 2 + (mate.astype(np.int64) - 1)
        o = np.lexsort((-columns.astype(np.int64), -score.astype(np.int64), key))
        k = key[o]
        first = np.r_[True, k[1:] != k[:-1]]
        keep[o[first]] = True
    return keep


class MappingStore:
    """Every scored GPU candidate, appended to a zstd parquet file (one row group per batch), all
    numeric: read_ordinal (0-based position of the read/pair in the input FASTQ), mate (1/2), gid
    (genome id), contig_id (global contig id), strand, ref_end, query_end, score, matches, columns
    (gap-compressed), identity, seeds (votes). Genome and contig names go once into
    PREFIX.meta.json (genomes; contigs per part with their global id offsets): the complete mapping
    record, re-decidable without recomputation."""

    def __init__(self, path, min_columns=0):
        # min_columns > 0 = lean store: keep a candidate only if it aligns >= min_columns columns or is its
        # mate's best (highest score, then most columns); identity (= matches / columns) is not stored
        self.path, self.w, self.rows, self.base, self.min_columns = path, None, 0, 0, int(min_columns or 0)
        self.rows_scored = 0

    def _meta(self, index):
        offs, o = [], 0
        for p in index.parts:
            offs.append(o)
            o += int(p["contig"].size)
        self.part_off = offs
        meta = dict(index_dir=os.path.abspath(index.dir), k=index.k, w=index.w, genomes=index.genomes.tolist(),
                    contig_part_offsets=offs, contigs=[c for p in index.parts for c in p["contig"].tolist()],
                    columns=["read_ordinal", "mate", "gid", "contig_id", "strand", "ref_end", "query_end", "score",
                             "matches", "columns"] + ([] if self.min_columns else ["identity"]) + ["seeds"],
                    stored=("every scored candidate" if not self.min_columns else
                            f"candidates aligning >= {self.min_columns} columns, plus each mate's best candidate "
                            "(highest score, then most columns); identity = matches / columns"))
        json.dump(meta, open(self.path.replace(".parquet", "") + ".meta.json", "w"))

    def write(self, b, res, index):
        import numpy as np  # noqa: PLC0415
        import pyarrow as pa  # noqa: PLC0415
        import pyarrow.parquet as pq  # noqa: PLC0415
        if self.w is None and not hasattr(self, "part_off"):
            self._meta(index)
        n = b["n"]
        if res["read"].size:
            r = res["read"].astype(np.int64)
            unit = r % n if b["paired"] else r
            cid = np.asarray(self.part_off, np.int64)[res["part"].astype(np.int64)] + res["contig"].astype(np.int64)
            cols = {
                "read_ordinal": unit + self.base,
                "mate": ((r >= n).astype(np.int8) + 1) if b["paired"] else np.ones(r.size, np.int8),
                "gid": res["gid"].astype(np.int32), "contig_id": cid.astype(np.int32),
                "strand": res["strand"].astype(np.int8), "ref_end": (res["wstart"] + res["end_ref"]).astype(np.int64),
                "query_end": res["end_query"].astype(np.int32), "score": res["score"].astype(np.int32),
                "matches": res["matches"].astype(np.int32), "columns": res["columns"].astype(np.int32),
                "identity": res["identity"].astype(np.float32), "seeds": res["seeds"].astype(np.int32)}
            self.rows_scored += r.size
            if self.min_columns:
                keep = lean_keep_mask(cols["read_ordinal"], cols["mate"], cols["score"], cols["columns"], self.min_columns)
                cols = {k: v[keep] for k, v in cols.items() if k != "identity"}
            t = pa.table(cols)
            if self.w is None:
                self.w = pq.ParquetWriter(self.path, t.schema, compression="zstd")
            self.w.write_table(t)
            self.rows += t.num_rows
        self.base += n

    def close(self):
        if self.w is not None:
            self.w.close()


def gpu_records(stream, knobs, store, index, decisions=None, unresolved=None):
    """Batches from seedmap.map_stream -> (id, len, exp_identity, hits, any_aln) records in read
    order for write_outputs, with the reliability gate applied to each unit's best per genome.
    With ``unresolved`` = (writer1, writer2|None) and ``decisions`` (the list write_outputs appends
    each read's is-leaf decision to), the original FASTQ records of every read without a leaf call
    are written as each batch completes (no second pass over the reads)."""
    import numpy as np  # noqa: PLC0415
    from gpusw import seedmap  # noqa: PLC0415
    k = knobs
    prev = None

    def flush(pb):
        if pb is None or unresolved is None:
            return
        n_ = pb["n"]
        dec = np.asarray(decisions[-n_:], dtype=bool) if n_ else np.zeros(0, bool)
        un = np.flatnonzero(~dec)
        recs = seedmap.raw_records(pb, un)
        unresolved[0].write(recs[0])
        if unresolved[1] is not None and len(recs) > 1:
            unresolved[1].write(recs[1])
        unresolved_count[0] += un.size
    unresolved_count = [0]
    gpu_records.unresolved_count = unresolved_count
    for b, res, best in stream:
        flush(prev)
        prev = b
        store.write(b, res, index)
        n = b["n"]
        u, sc, col, idn = best["unit"], best["score"], best["columns"], best["identity"]
        L = b["lens"][best["read"].astype(np.int64)]
        anyal = np.zeros(n, bool)
        anyal[u[sc > 0]] = True
        ok = (sc > 0) & (col >= k["min_block"]) & (idn >= k["id_floor"]) & (col >= k["cov_min"] * np.maximum(L, 1))
        u2, g2, s2, m2, i2, c2 = u[ok], index.genomes[best["gid"][ok].astype(np.int64)], sc[ok], best["matches"][ok], idn[ok], col[ok]
        st = np.searchsorted(u2, np.arange(n), "left")
        en = np.searchsorted(u2, np.arange(n), "right")
        err = b["err"]
        lens1 = b["lens"][:n]
        for i in range(n):
            s0, s1 = int(st[i]), int(en[i])
            hits = {str(g2[j]): (int(s2[j]), int(m2[j]), float(i2[j]), int(c2[j]), int(c2[j]))
                    for j in range(s0, s1)} if s1 > s0 else {}
            yield b["ids"][i], int(lens1[i]), (1.0 - float(err[i]) if err is not None else None), hits, bool(anyal[i])
    flush(prev)


RANKS7 = ["superkingdom", "phylum", "class", "order", "family", "genus", "species"]


class _VecTax:
    """numpy views of the taxonomy: anc[t, r] = ancestor of t at rank r (0 if none), depth[t] = rank
    index of t (-1 for root / unranked)."""

    def __init__(self, tax):
        import numpy as np  # noqa: PLC0415
        m = max(tax.parent) + 1
        self.anc = np.zeros((m, 7), np.int64)
        self.depth = np.full(m, -1, np.int64)
        for t in tax.parent:
            r = tax.rank.get(t)
            if r in RANKS7:
                self.depth[t] = RANKS7.index(r)
            for x in tax.lineage(t):
                rx = tax.rank.get(x)
                if rx in RANKS7:
                    self.anc[t, RANKS7.index(rx)] = x
        self.names = np.array([tax.name.get(t, "") for t in range(m)], dtype=object)
        self.ranks = np.array([tax.rank.get(t, "") for t in range(m)], dtype=object)


REASONS = ["no_hit", "subthreshold", "below_family_floor", "leaf", "lca", "tier_cap", "lca+tier_cap"]
TIERS = ["", "family", "genus", "species", "below"]


def _decide_batch(b, best, k, vt, leaf_of, is_mag):
    """Vectorized resolve_read + apply_tiers for one GPU batch. Returns per-unit numpy arrays (length n)."""
    import numpy as np  # noqa: PLC0415
    nb = b["n"]
    expid = (1.0 - b["err"].astype(np.float64)) if b.get("err") is not None else None
    u, sc, col, idn, gid = (best["unit"].astype(np.int64), best["score"].astype(np.int64),
                            best["columns"].astype(np.int64), best["identity"].astype(np.float64),
                            best["gid"].astype(np.int64))
    mt = best["matches"].astype(np.int64)
    L = b["lens"][best["read"].astype(np.int64)].astype(np.int64)
    anyal = np.zeros(nb, bool)
    anyal[u[sc > 0]] = True
    ok = (sc > 0) & (col >= k["min_block"]) & (idn >= k["id_floor"]) & (col >= k["cov_min"] * np.maximum(L, 1))
    u, sc, col, idn, gid, mt = u[ok], sc[ok], col[ok], idn[ok], gid[ok], mt[ok]
    o = np.lexsort((gid, -mt, -sc, u))
    u, sc, col, idn, gid, mt = u[o], sc[o], col[o], idn[o], gid[o], mt[o]
    R = dict(n=nb, expid=expid, anyal=anyal)
    uu, st = np.unique(u, return_index=True)
    R["uu"] = uu
    if uu.size == 0:
        return R
    bestsc = sc[st]
    cut = np.minimum(bestsc - k["tie_as"], bestsc * (1.0 - k["tie_frac"]))
    grp = np.repeat(np.arange(uu.size), np.diff(np.append(st, u.size)))
    tied = sc >= cut[grp]
    leaf = leaf_of[gid]
    tg = grp[tied]
    tst = np.flatnonzero(np.r_[True, tg[1:] != tg[:-1]])
    ntied = np.diff(np.append(tst, tg.size))
    tleaf = leaf[tied]
    lca = np.ones(uu.size, np.int64)
    done = np.zeros(uu.size, bool)
    for r in range(6, -1, -1):
        a_ = vt.anc[tleaf, r]
        mn, mx = np.minimum.reduceat(a_, tst), np.maximum.reduceat(a_, tst)
        sh = (mn == mx) & (mn != 0) & ~done
        lca[sh] = mn[sh]
        done |= sh
    bident = np.maximum.reduceat(idn[tied], tst)
    sgid = np.full(uu.size, -1, np.int64)
    sas = np.full(uu.size, -1, np.int64)
    sid = np.full(uu.size, np.nan)
    nt = np.flatnonzero(~tied)
    if nt.size:
        base = int(leaf.max()) + 1
        key_t = np.unique(tg * base + tleaf)
        cand = nt[~np.isin(grp[nt] * base + leaf[nt], key_t)]
        if cand.size:
            g1, f1 = np.unique(grp[cand], return_index=True)
            rows = cand[f1]
            sgid[g1], sas[g1], sid[g1] = gid[rows], sc[rows], idn[rows]
    tier = np.where(bident >= k["t_species"], 3, np.where(bident >= k["t_genus"], 2,
                                                          np.where(bident >= k["t_family"], 1, 4)))
    if k["species_gate"] == "deficit" and expid is not None:
        ex = expid[uu]
        nb_ = tier != 4
        tier = np.where(nb_ & ((ex - bident) <= k["t_deficit"]), 3,
                        np.where(nb_ & (bident >= k["t_genus"]), 2, np.where(nb_, 1, 4)))
    capr = np.choose(np.minimum(tier, 3), [6, 4, 5, 6])          # family->4, genus->5, species/none->6
    dl = vt.depth[lca]
    node = np.where(dl > capr, vt.anc[lca, np.minimum(capr, 6)], lca)
    lca_leaf = dl == 6
    reason = np.where(node == lca, np.where(lca_leaf, 3, 4), np.where(lca_leaf, 5, 6))
    below = tier == 4
    reason[below] = 2
    node[below] = 0
    isleaf = (~below) & (vt.depth[node] == 6)
    own_rows = is_mag[gid[tied]] & (leaf[tied] == node[tg])
    own = np.maximum.reduceat(own_rows.astype(np.int8), tst).astype(bool)
    R.update(st=st, bestsc=bestsc, bident=bident, col_best=col[st], gid_best=gid[st], ntied=ntied, tst=tst,
             tgid=gid[tied], lca=lca, tier=tier, node=node, reason=reason, below=below, isleaf=isleaf, own=own,
             sgid=sgid, sas=sas, sid=sid)
    return R


def gpu_write_outputs(out, stream, gt, tax, knobs, store, index, unresolved=None, gz=True, extra=None,
                      calls="parquet", ordinals_in=None):
    """Vectorized decisions for the GPU backend (the rules of resolve_read/apply_tiers, computed per batch
    with numpy). calls="text" writes PREFIX.reads.tsv[.gz] byte-identical to write_outputs(gpu_records(...));
    calls="parquet" writes PREFIX.calls.parquet (numeric columns + PREFIX.calls.meta.json), no per-row
    formatting. Unresolved pairs (no leaf call) go to the ``unresolved`` writers with their original-read
    ordinals in PREFIX's unresolved ordinals file (``ordinals_in`` maps this tier's reads to the originals)."""
    import numpy as np  # noqa: PLC0415
    import pyarrow as pa  # noqa: PLC0415
    import pyarrow.parquet as pq  # noqa: PLC0415
    from gpusw import seedmap  # noqa: PLC0415
    k = {**DEFAULT_READ_KNOBS, **(knobs or {})}
    vt = _VecTax(tax)
    names = index.genomes
    leaf_of = np.array([gt.rows[str(g)]["leaf_taxid"] if str(g) in gt.rows else 0 for g in names], np.int64)
    is_mag = np.array([gt.rows[str(g)]["kind"] == "mag" if str(g) in gt.rows else False for g in names], bool)
    status, by_tier, direct, leaf_own, leaf_ref = Counter(), Counter(), Counter(), Counter(), Counter()
    n = n_any = n_hit = 0
    unres_ord = []
    pw = sink = None
    if calls == "text":
        import pyarrow.csv as pcsv  # noqa: PLC0415
        path = out + ".reads.tsv" + (".gz" if gz else "")
        sink = pa.CompressedOutputStream(path, "gzip") if gz else pa.OSFile(path, "wb")
        sink.write(("#status\tread_id\ttaxid\tbest_AS\tbest_identity\tblock\tq_cov\tread_len\texp_identity\t"
                    "n_tied\ttied_genomes\tlca_taxid\ttier\treason\tbest_genome\tsecond_genome\tsecond_AS\t"
                    "second_identity\tnode_name\tnode_rank\n").encode())
        wopts = pcsv.WriteOptions(include_header=False, delimiter="\t", quoting_style="none")
    else:
        json.dump(dict(genomes=names.tolist(), reasons=REASONS, tiers=TIERS, db=extra.get("db") if extra else None,
                       columns=dict(read_ordinal="0-based position of the read (pair) in this tier's input",
                                    original_ordinal="position in the cascade's first-tier input",
                                    status="1 classified, 0 unclassified", taxid="final node (0 = unclassified)",
                                    best_gid="index into genomes", tied_gids="all genomes tied at the best AS")),
                  open(out + ".calls.meta.json", "w"))

    def fmt(a, f):
        return np.char.mod(f, a).astype(object) if a.size else np.zeros(0, object)

    base = 0
    for b, res, best in stream:
        if store is not None:
            store.write(b, res, index)
        R = _decide_batch(b, best, k, vt, leaf_of, is_mag)
        nb, uu = R["n"], R["uu"]
        lens1 = b["lens"][:nb]
        n += nb
        n_any += int(R["anyal"].sum())
        n_hit += int(uu.size)
        status_c = np.zeros(nb, np.int8)
        node_all = np.zeros(nb, np.int64)
        reason_all = np.where(R["anyal"], 1, 0).astype(np.int8)
        leafunit = np.zeros(nb, bool)
        if uu.size:
            status_c[uu] = np.where(R["below"], 0, 1)
            node_all[uu] = R["node"]
            reason_all[uu] = R["reason"]
            leafunit[uu[R["isleaf"]]] = True
        ords = np.arange(base, base + nb, dtype=np.int64)
        orig = ordinals_in[ords] if ordinals_in is not None else ords
        base += nb
        if calls == "text":
            cols = ["cu", "rid", "node", "bas", "bid", "blk", "qcov", "rlen", "expid", "ntied", "tied", "lca", "tier",
                    "reason", "bgen", "sgen", "sas", "sid", "nname", "nrank"]
            C = {c: np.full(nb, "", object) for c in cols}
            C["rid"] = np.asarray(b["ids"], object)
            C["rlen"] = lens1.astype(str).astype(object)
            C["expid"] = fmt(R["expid"], "%.4f") if R["expid"] is not None else np.full(nb, "", object)
            C["cu"] = np.where(status_c == 1, "C", "U").astype(object)
            C["node"] = node_all.astype(str).astype(object)
            C["ntied"][:] = "0"
            C["nname"][:] = "unclassified"
            C["reason"] = np.asarray(REASONS, object)[reason_all]
            if uu.size:
                tst, ntied, tnames = R["tst"], R["ntied"], names[R["tgid"]].astype(object)
                tied_str = np.empty(uu.size, object)
                single = ntied == 1
                tied_str[single] = tnames[tst[single]]
                for j in np.flatnonzero(~single):
                    lst = list(tnames[tst[j]:tst[j] + ntied[j]])
                    tied_str[j] = ",".join(lst[:k["max_ties"]]) + (",..." if len(lst) > k["max_ties"] else "")
                C["bas"][uu] = R["bestsc"].astype(str)
                C["bid"][uu] = fmt(R["bident"], "%.4f")
                C["blk"][uu] = R["col_best"].astype(str)
                C["qcov"][uu] = np.where(lens1[uu] > 0, fmt(R["col_best"] / np.maximum(lens1[uu], 1), "%.3f"), "")
                C["ntied"][uu] = ntied.astype(str)
                C["tied"][uu] = tied_str
                C["lca"][uu] = R["lca"].astype(str)
                C["tier"][uu] = np.where(R["below"], "", np.asarray(TIERS, object)[R["tier"]])
                C["bgen"][uu] = names[R["gid_best"]].astype(object)
                hs = R["sgid"] >= 0
                sg = np.full(uu.size, "", object)
                sg[hs] = names[R["sgid"][hs]]
                C["sgen"][uu] = sg
                sa = np.full(uu.size, "", object)
                sa[hs] = R["sas"][hs].astype(str)
                C["sas"][uu] = sa
                si = np.full(uu.size, "", object)
                si[hs] = fmt(R["sid"][hs], "%.4f")
                C["sid"][uu] = si
                C["nname"][uu] = np.where(R["below"], "unclassified", vt.names[R["node"]])
                C["nrank"][uu] = np.where(R["below"], "", vt.ranks[R["node"]])
            pcsv.write_csv(pa.table({c: pa.array(C[c], pa.string()) for c in cols}), sink, write_options=wopts)
        else:
            def full(v, fill, dt, idx=uu):
                a_ = np.full(nb, fill, dt)
                if idx.size:
                    a_[idx] = v
                return a_
            tier_all = full(R.get("tier", np.zeros(0)), 0, np.int8)
            if uu.size:
                tier_all[uu[R["below"]]] = 4
            offs = np.zeros(nb + 1, np.int32)
            if uu.size:
                cnt = np.zeros(nb, np.int32)
                cnt[uu] = R["ntied"]
                np.cumsum(cnt, out=offs[1:])
            tied_vals = R["tgid"].astype(np.int32) if uu.size else np.zeros(0, np.int32)
            t = pa.table({
                "read_ordinal": ords, "original_ordinal": orig, "read_id": pa.array(b["ids"], pa.string()),
                "status": status_c, "taxid": node_all.astype(np.int32),
                "node_depth": np.where(status_c == 1, vt.depth[node_all] + 1, 0).astype(np.int8),
                "lca": full(R.get("lca", np.zeros(0)), 0, np.int32), "tier": tier_all, "reason": reason_all,
                "best_gid": full(R.get("gid_best", np.zeros(0)), -1, np.int32),
                "best_AS": full(R.get("bestsc", np.zeros(0)), -1, np.int32),
                "best_identity": full(R.get("bident", np.zeros(0)), np.nan, np.float32),
                "block": full(R.get("col_best", np.zeros(0)), -1, np.int32),
                "n_tied": full(R.get("ntied", np.zeros(0)), 0, np.int16),
                "tied_gids": pa.ListArray.from_arrays(pa.array(offs), pa.array(tied_vals)),
                "second_gid": full(R.get("sgid", np.zeros(0)), -1, np.int32),
                "second_AS": full(R.get("sas", np.zeros(0)), -1, np.int32),
                "second_identity": full(R.get("sid", np.zeros(0)), np.nan, np.float32),
                "read_len": lens1.astype(np.int32),
                "exp_identity": (R["expid"].astype(np.float32) if R["expid"] is not None else np.full(nb, np.nan, np.float32))})
            if pw is None:
                pw = pq.ParquetWriter(out + ".calls.parquet", t.schema, compression="zstd")
            pw.write_table(t)
        # counters
        for rc, cnt in zip(*np.unique(reason_all, return_counts=True)):
            status[REASONS[int(rc)]] += int(cnt)
        by_tier["U"] += int((status_c == 0).sum())
        if uu.size:
            keep = ~R["below"]
            for t_, cnt in zip(*np.unique(R["tier"][keep], return_counts=True)):
                by_tier[TIERS[int(t_)]] += int(cnt)
            for t_, cnt in zip(*np.unique(R["node"][keep], return_counts=True)):
                direct[int(t_)] += int(cnt)
            for t_, cnt in zip(*np.unique(R["node"][R["isleaf"] & R["own"]], return_counts=True)):
                leaf_own[int(t_)] += int(cnt)
            for t_, cnt in zip(*np.unique(R["node"][R["isleaf"] & ~R["own"]], return_counts=True)):
                leaf_ref[int(t_)] += int(cnt)
        if unresolved is not None:
            un = np.flatnonzero(~leafunit)
            recs = seedmap.raw_records(b, un)
            unresolved[0].write(recs[0])
            if unresolved[1] is not None and len(recs) > 1:
                unresolved[1].write(recs[1])
            unres_ord.append(orig[un])
    if sink is not None:
        sink.close()
    if pw is not None:
        pw.close()
    ex = dict(extra or {})
    if unresolved is not None:
        uo = np.concatenate(unres_ord) if unres_ord else np.zeros(0, np.int64)
        ex["unresolved_written"] = int(uo.size)
        ex["unresolved_ordinals"] = uo
    ex["calls_format"] = calls
    return _write_tables(out, n, status, by_tier, direct, leaf_own, leaf_ref, n_any, n_hit, gt, tax, k,
                         {kk: v for kk, v in ex.items() if kk != "unresolved_ordinals"}) | (
        {"_unresolved_ordinals": ex["unresolved_ordinals"]} if "unresolved_ordinals" in ex else {})


def classify(a):
    db = a.db
    gt, tax = GenomeTable(db), Taxonomy.from_dmp(db)
    knobs = {**DEFAULT_READ_KNOBS, **(json.load(open(a.knobs_json)) if a.knobs_json else {})}
    for kk in DEFAULT_READ_KNOBS:
        v = getattr(a, kk, None)
        if v is not None:
            knobs[kk] = v
    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    t0 = time.time()
    mm_cmd, extra = None, {}
    reads = lambda: read_pairs(a.reads, getattr(a, "reads2", None))  # noqa: E731
    skipped = Counter()
    if a.paf:
        with _open(a.paf) as fh:
            summ = write_outputs(a.out, stream_records(paf_groups(fh, gt, knobs, skipped=skipped), reads()),
                                 gt, tax, knobs, gz=a.gz, extra=dict(backend="paf", paf=a.paf, db=os.path.abspath(db)))
        return summ
    target = a.index or (os.path.join(db, f"db.{a.preset}.mmi")
                         if os.path.exists(os.path.join(db, f"db.{a.preset}.mmi"))
                         else os.path.join(db, "db.fna"))
    if a.backend == "gpu" or (a.backend == "auto" and getattr(a, "reads2", None) and gpu_seed_available()):
        from gpusw import seedmap  # noqa: PLC0415
        idx_dir = gpu_seed_index(db)
        idx = cached_seed_index(idx_dir)
        stream = seedmap.map_stream(idx, a.reads, getattr(a, "reads2", None), GPU_SCHEME, batch=a.gpu_reads_batch,
                                    want_err=knobs.get("species_gate") == "deficit")
        store = MappingStore(a.out + ".mappings.parquet", getattr(a, "store_min_columns", 0))
        decisions, unres = [], None
        upre = getattr(a, "unresolved_prefix", None)
        if upre:
            try:
                from isal import igzip as _gz  # noqa: PLC0415
            except ImportError:
                _gz = gzip
            unres = (_gz.open(upre + "_1.fq.gz", "wb", compresslevel=1),
                     _gz.open(upre + "_2.fq.gz", "wb", compresslevel=1) if getattr(a, "reads2", None) else None)
        ex = dict(backend="gpu", db=os.path.abspath(db), gpu_index=idx_dir, gpu_scheme=GPU_SCHEME,
                  seed=dict(k=idx.k, w=idx.w))
        try:
            if os.environ.get("MAG_READ_LCA_LOOP"):       # the per-read Python path (reference for checks)
                summ = write_outputs(a.out, gpu_records(stream, knobs, store, idx, decisions, unres), gt, tax, knobs,
                                     gz=a.gz, on_decision=decisions.append, extra=ex)
            else:
                import numpy as np  # noqa: PLC0415
                oin = getattr(a, "ordinals_in", None)
                summ = gpu_write_outputs(a.out, stream, gt, tax, knobs, store, idx, unresolved=unres, gz=a.gz, extra=ex,
                                         calls=getattr(a, "calls", "text") or "text",
                                         ordinals_in=np.load(oin) if oin else None)
                uo = summ.pop("_unresolved_ordinals", None)
                if upre and uo is not None:
                    np.save(upre + ".ordinals.npy", uo)
        finally:
            store.close()
            for h in (unres or ()):
                if h is not None:
                    h.close()
        if upre and "unresolved_written" not in summ:
            summ["unresolved_written"] = int(gpu_records.unresolved_count[0])
        summ.update(mapping_rows=store.rows, mapping_rows_scored=store.rows_scored, store_min_columns=store.min_columns,
                    wall_seconds=round(time.time() - t0, 1),
                    mapping_note=("every scored candidate is in PREFIX.mappings.parquet (no text PAF on this backend)"
                                  if not store.min_columns else
                                  f"PREFIX.mappings.parquet holds candidates aligning >= {store.min_columns} columns plus "
                                  "each mate's best (lean store; no text PAF on this backend)"))
        json.dump(summ, open(a.out + ".summary.json", "w"), indent=1)
        return summ
    backend = choose_backend(a.backend)
    if backend == "cuda" and getattr(a, "reads2", None):
        log("paired reads: using the CPU backend (GPU scoring of short reads is negligible next to chaining)")
        backend = "cpu"
    if backend == "cuda":
        with gzip.open(a.out + ".paf.gz", "wt", compresslevel=1) as slim:
            hits, any_aln, skipped, extra = gpu_hits(a, gt, knobs, target, slim)
        mm_cmd = extra.pop("minimap2")
        records = dict_records(reads(), hits, any_aln)
        extra["map_seconds"] = round(time.time() - t0, 1)
        return write_outputs(a.out, records, gt, tax, knobs, gz=a.gz,
                             extra=dict(minimap2=mm_cmd, index=a.index, db=os.path.abspath(db),
                                        targets_skipped=dict(skipped), **extra))
    proc, mm_cmd = run_minimap2(a, target)
    with gzip.open(a.out + ".paf.gz", "wt", compresslevel=1) as slim:
        summ = write_outputs(a.out, stream_records(paf_groups(proc.stdout, gt, knobs, slim_out=slim,
                                                              skipped=skipped), reads()),
                             gt, tax, knobs, gz=a.gz,
                             extra=dict(backend="cpu", minimap2=mm_cmd, index=a.index, db=os.path.abspath(db)))
    if proc.wait() != 0:
        raise SystemExit(f"minimap2 failed, see {a.out}.minimap2.log")
    summ.update(targets_skipped=dict(skipped), wall_seconds=round(time.time() - t0, 1))
    json.dump(summ, open(a.out + ".summary.json", "w"), indent=1)
    return summ


def write_outputs(out, records, gt, tax, knobs, extra=None, gz=False, on_decision=None):
    """Decide each record (id, len, exp_identity, hits, any_aln) and write PREFIX.reads.tsv[.gz] plus the
    per-node / per-MAG / per-rank tables and PREFIX.summary.json. Streams: memory does not grow with reads."""
    n = n_any = n_hit = 0
    status = Counter()
    by_tier = Counter()
    direct = Counter()
    leaf_own, leaf_ref = Counter(), Counter()
    with (gzip.open(out + ".reads.tsv.gz", "wt", compresslevel=3) if gz else open(out + ".reads.tsv", "w")) as fo:
        fo.write("#status\tread_id\ttaxid\tbest_AS\tbest_identity\tblock\tq_cov\tread_len\t"
                 "exp_identity\tn_tied\ttied_genomes\tlca_taxid\ttier\treason\tbest_genome\t"
                 "second_genome\tsecond_AS\tsecond_identity\tnode_name\tnode_rank\n")
        for rid, rlen, expid, rhits, ranyal in records:
            n += 1
            n_any += bool(ranyal)
            n_hit += bool(rhits)
            pre = resolve_read(rhits or None, gt, tax, knobs)
            cu, node, tier, reason = apply_tiers(pre, tax, knobs, expid)
            if pre is None and ranyal:
                reason = "subthreshold"
            status[reason] += 1
            by_tier[tier if cu == "C" else "U"] += 1
            if on_decision is not None:
                on_decision(cu == "C" and tax.rank.get(node) == "species")
            if cu == "C":
                direct[node] += 1
                if tax.rank.get(node) == "species":
                    own = any(gt.rows[g]["kind"] == "mag" and gt.rows[g]["leaf_taxid"] == node
                              for g in pre["tied"])
                    (leaf_own if own else leaf_ref)[node] += 1
            tied = pre["tied"] if pre else []
            fo.write("\t".join(str(x) for x in (
                cu, rid, node,
                pre["best_AS"] if pre else "", f"{pre['best_identity']:.4f}" if pre else "",
                pre["block"] if pre else "",
                f"{pre['q_span'] / rlen:.3f}" if pre and rlen else "", rlen,
                f"{expid:.4f}" if expid is not None else "",
                len(tied), ",".join(tied[:knobs["max_ties"]]) + (",..." if len(tied) > knobs["max_ties"] else ""),
                pre["lca"] if pre else "", tier if cu == "C" else "", reason,
                pre["best_genome"] if pre else "",
                pre["second_genome"] if pre else "",
                pre["second_AS"] if pre and pre["second_AS"] is not None else "",
                f"{pre['second_identity']:.4f}" if pre and pre["second_identity"] is not None else "",
                tax.name.get(node, "unclassified") if cu == "C" else "unclassified",
                tax.rank.get(node, "") if cu == "C" else "")) + "\n")

    return _write_tables(out, n, status, by_tier, direct, leaf_own, leaf_ref, n_any, n_hit, gt, tax, knobs, extra)


def _write_tables(out, n, status, by_tier, direct, leaf_own, leaf_ref, n_any, n_hit, gt, tax, knobs, extra):
    """Per-node, per-MAG and per-rank tables plus PREFIX.summary.json from the decision counters."""
    # per-node table (kaiju2table-like, plus cumulative clade counts)
    clade = Counter()
    for t, c in direct.items():
        for x in tax.lineage(t):
            clade[x] += c
    with open(out + ".nodes.tsv", "w") as fh:
        fh.write("taxid\trank\tname\treads_direct\treads_clade\tpct_direct\tpct_clade\tlineage\n")
        for t in sorted(clade, key=lambda x: (-clade[x], x)):
            lin = ";".join(tax.name[x] for x in reversed(tax.lineage(t)) if x != 1)
            fh.write(f"{t}\t{tax.rank[t]}\t{tax.name[t]}\t{direct[t]}\t{clade[t]}\t"
                     f"{100 * direct[t] / max(n, 1):.4f}\t{100 * clade[t] / max(n, 1):.4f}\t{lin}\n")
    # per-MAG table: leaf credit (own contigs vs grouped references) kept apart from clade mass.
    # A leaf shared by grouped MAGs is credited on ONE row (species_rep); the other members show 0,
    # so nt_leaf sums over rows without double counting. genus/family_node_reads are node counts,
    # repeated on every row under that node (never to be summed across rows).
    mag_rows = [r for r in gt.rows.values() if r["kind"] == "mag"]
    credit, gsize, gin = mag_leaf_credit(gt)
    nt_leaf_sum = credited = 0
    with open(out + ".mags.tsv", "w") as fh:
        fh.write("mag\tleaf_taxid\tgenus\tfamily\tnt_leaf\tnt_leaf_own\tnt_leaf_ref\tpct_leaf\t"
                 "genus_node_reads\tfamily_node_reads\tin_db\t"
                 "species_rep\tspecies_group_size\tspecies_group_in_db\n")
        for r in sorted(mag_rows, key=lambda r: (-direct[r["leaf_taxid"]], credit[r["leaf_taxid"]],
                                                 r["genome"] != credit[r["leaf_taxid"]], r["genome"])):
            t = r["leaf_taxid"]
            mine = r["genome"] == credit[t]
            nl, no, nr = (direct[t], leaf_own[t], leaf_ref[t]) if mine else (0, 0, 0)
            nt_leaf_sum += nl
            credited += mine
            gn, fn = tax.ancestor_at_rank(t, "genus"), tax.ancestor_at_rank(t, "family")
            fh.write(f"{r['genome']}\t{t}\t{tax.name.get(gn, '')}\t{tax.name.get(fn, '')}\t"
                     f"{nl}\t{no}\t{nr}\t{100 * nl / max(n, 1):.4f}\t"
                     f"{direct.get(gn, 0)}\t{direct.get(fn, 0)}\t{r['included']}\t"
                     f"{credit[t]}\t{gsize[t]}\t{gin[t]}\n")
    # kaiju2table analog at genus and family: reads at or below a node of that rank, summed to it
    rank_tables = {}
    for rk in ("genus", "family"):
        cnt, above = Counter(), 0
        for t, c in direct.items():
            anc = tax.ancestor_at_rank(t, rk)
            if anc is None:
                above += c
            else:
                cnt[anc] += c
        unc = n - sum(direct.values())
        with open(out + f".rank_{rk}.tsv", "w") as fh:
            fh.write("taxon_name\ttaxid\treads\tpercent\n")
            for t, c in cnt.most_common():
                fh.write(f"{tax.name[t]}\t{t}\t{c}\t{100 * c / max(n, 1):.4f}\n")
            fh.write(f"cannot be assigned to a {rk}\tNA\t{above}\t{100 * above / max(n, 1):.4f}\n")
            fh.write(f"unclassified\tNA\t{unc}\t{100 * unc / max(n, 1):.4f}\n")
        rank_tables[rk] = dict(assigned=sum(cnt.values()), cannot_be_assigned=above, unclassified=unc)
    summary = dict(
        reads=n, classified=n - status["no_hit"] - status["subthreshold"] - status["below_family_floor"],
        by_reason=dict(status), by_tier=dict(by_tier),
        leaf_reads=sum(leaf_own.values()) + sum(leaf_ref.values()),
        leaf_reads_own=sum(leaf_own.values()), leaf_reads_ref_only=sum(leaf_ref.values()),
        any_db_alignment=n_any, reliable_hit=n_hit,
        rank_tables=rank_tables, knobs=knobs, **(extra or {}))
    # .mags.tsv totals: leaf_reads here can be below summary leaf_reads (reads on an ungrouped
    # reference-species leaf have no MAG row), never above it
    summary["mags_table"] = dict(rows=len(mag_rows), credited_rows=credited, leaf_reads=nt_leaf_sum)
    summary["pct"] = {kk: round(100 * v / max(n, 1), 3) for kk, v in
                      (("classified", summary["classified"]), ("leaf", summary["leaf_reads"]),
                       ("leaf_ref_only", summary["leaf_reads_ref_only"]),
                       ("reliable_hit", summary["reliable_hit"]),
                       ("any_db_alignment", summary["any_db_alignment"]))}
    json.dump(summary, open(out + ".summary.json", "w"), indent=1)
    log(f"reads {n}: reliable hit {summary['pct']['reliable_hit']}%, classified "
        f"{summary['pct']['classified']}%, leaf {summary['pct']['leaf']}% "
        f"(ref-only {summary['pct']['leaf_ref_only']}%); tiers {dict(by_tier)}")
    return summary


# =========================================================================== calibrate
def _count_targets(lines, gt, counter):
    """Pass PAF lines through, counting each line's target genome (before any gate) into counter."""
    for line in lines:
        f = line.split("\t", 12)
        if len(f) >= 12:
            g = gt.resolve(f[5])
            if g is not None:
                counter[g] += 1
        yield line


def _load_pre(prefix, gt, tax, knobs, targets=None):
    """A classify run (PREFIX.paf.gz + PREFIX.reads.tsv) -> read -> (pre, read_len, exp_identity,
    read_hits); read_hits lets a sweep re-resolve ties under other knobs. targets (a Counter, optional)
    receives every PAF alignment's target genome, so a leave-out run can be checked against its DB."""
    with _open(prefix + ".paf.gz") as fh:
        hits, _, _ = collect_hits(fh if targets is None else _count_targets(fh, gt, targets), gt, knobs)
    out = {}
    rp = prefix + ".reads.tsv" if os.path.exists(prefix + ".reads.tsv") else prefix + ".reads.tsv.gz"
    with _open(rp) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            h = hits.get(f[1])
            out[f[1]] = (resolve_read(h, gt, tax, knobs), int(f[7]), float(f[8]) if f[8] else None, h)
    return out


def _strata(rlen, edges):
    for lo, hi in zip(edges[:-1], edges[1:]):
        if lo <= rlen < hi:
            return f"{lo}-{hi if hi < 10**9 else 'inf'}"
    return "other"


OUTCOMES = ("right_leaf", "wrong_leaf", "right_clade", "wrong_clade", "unclassified")


def _shares(c):
    """Outcome counts -> shares and n; an empty pool is only {'n': 0} (never a 0/1 rate)."""
    tot = sum(c.values())
    if not tot:
        return {"n": 0}
    out = {o: round(c[o] / tot, 4) for o in OUTCOMES}
    out["n"] = tot
    return out


def _loo_spec(spec, gt):
    """--loo TAG:PREFIX:MAGS[:LOO_DB] -> (tag, prefix, MAG set, LOO_DB or None, genomes in the leave-out DB).

    With LOO_DB, its included flags say which genomes the leave-out run could hit (only the flags: its
    leaves are never used, so an ungrouped leave-out DB works against a grouped --db). Without it,
    every --db genome but MAGS (the implicit assumption of the original two-field spec)."""
    parts = spec.split(":", 3)        # paths containing ':' are not supported
    if len(parts) < 3:
        raise SystemExit(f"--loo {spec}: expected TAG:PREFIX:MAGS[:LOO_DB]")
    tag, prefix, mags = parts[:3]
    loo_db = parts[3] if len(parts) > 3 and parts[3] else None
    ex = _id_list(mags)
    unknown = sorted(ex - set(gt.rows))
    if unknown:
        raise SystemExit(f"--loo {tag}: MAGs not in the --db genomes.tsv: {unknown[:10]}")
    if loo_db:
        lt = GenomeTable(loo_db)
        if set(lt.rows) != set(gt.rows):
            raise SystemExit(f"--loo {tag}: {loo_db} holds another genome set than --db")
        still = sorted(m for m in ex if str(lt.rows[m]["included"]) == "1")
        if still:
            raise SystemExit(f"--loo {tag}: {still[:10]} are included in {loo_db}; not a leave-out DB for them")
        in_db = {g for g, r in lt.rows.items() if str(r["included"]) == "1"}
    else:
        in_db = set(gt.rows) - ex
    return tag, prefix, ex, loo_db, in_db


def cmd_calibrate(a):
    gt, tax = GenomeTable(a.db), Taxonomy.from_dmp(a.db)
    base = {**DEFAULT_READ_KNOBS, **(json.load(open(a.knobs_json)) if a.knobs_json else {})}
    leaf_of = {g: r["leaf_taxid"] for g, r in gt.rows.items()}
    mag_shared = sum(c > 1 for c in mag_leaf_credit(gt)[1].values())              # leaves shared by 2+ MAGs
    gate_pool = getattr(a, "gate_pool", None)
    if gate_pool is None:
        # the legacy default 'all' stays for DBs whose MAGs have their own leaves (db_mag, db_ext); with MAGs
        # grouped onto one leaf it would fit thresholds on species-present successes too, so ask
        if a.loo and mag_shared:
            raise SystemExit(f"--db {a.db}: {mag_shared} leaves are shared by two or more MAGs, so the leave-out "
                             "pool mixes species-present and species-absent reads; pass --gate-pool absent "
                             "(thresholds from species-absent reads only) or --gate-pool all (the legacy blend)")
        gate_pool = "all"
    truth, status, not_in_db = {}, {}, Counter()
    with open(a.split) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            status[r["read_id"]] = r["status"]
            if r["status"] == "recovered":
                if r["best_mag"] in gt.rows:
                    truth[r["read_id"]] = r["best_mag"]
                else:      # no leaf in --db to score against (outcome would fail on lineage(None))
                    not_in_db[r["best_mag"]] += 1
    log(f"truth: {len(truth)} recovered, {sum(v == 'leftover' for v in status.values())} leftover"
        + (f"; {sum(not_in_db.values())} recovered reads of {len(not_in_db)} MAGs not in --db dropped"
           if not_in_db else ""))
    # species state of each left-out MAG in its leave-out DB: PRESENT when another genome on its --db leaf
    # (a conspecific MAG or a grouped reference) is still in that DB, so its reads test recruitment to the
    # shared leaf; ABSENT otherwise, so its reads test false leaf credit. Validated before any PAF is read.
    specs, loo_meta = [], {}
    by_leaf = defaultdict(set)
    for spec in a.loo or []:
        tag, prefix, ex, loo_db, in_db = _loo_spec(spec, gt)
        if tag in loo_meta:
            raise SystemExit(f"--loo tag {tag} given twice")
        by_leaf.clear()
        for g in in_db:
            by_leaf[leaf_of[g]].add(g)
        mates = {m: sorted(by_leaf[leaf_of[m]] - {m}) for m in ex}
        state = {m: "present" if mates[m] else "absent" for m in ex}
        assumed_present = [] if loo_db else sorted(m for m in ex if state[m] == "present")
        if assumed_present:
            # without LOO_DB the states assume the leave-out DB dropped only MAGS: an assumed 'absent' is always
            # right, an assumed 'present' is wrong if that DB also dropped the conspecific
            log(f"WARNING: --loo {tag} has no LOO_DB: species states assume its leave-out DB dropped only its MAGS; "
                f"{len(assumed_present)} MAGs assumed species-present ({', '.join(assumed_present[:5])}), wrong if "
                "that DB also dropped their conspecifics (--exclude-groups / --exclude-species)")
        if assumed_present and gate_pool == "absent":
            raise SystemExit(f"--gate-pool absent: --loo {tag} has no LOO_DB, so {assumed_present[:10]} would only be "
                             "assumed species-present; give the leave-out DB as the 4th field (TAG:PREFIX:MAGS:LOO_DB)")
        loo_meta[tag] = dict(db=loo_db, state_source="loo_db" if loo_db else "assumed", in_db=in_db, mags=ex,
                             mates=mates, state=state)
        specs.append((tag, prefix, ex))
    full = _load_pre(a.full, gt, tax, base)
    loos = []
    for tag, prefix, ex in specs:
        meta, targets = loo_meta[tag], Counter()
        pre = _load_pre(prefix, gt, tax, base, targets)
        # the run must not align to a genome its leave-out DB lacks (else the states above describe another DB)
        outside = {g: c for g, c in targets.items() if g not in meta["in_db"]}
        if outside:
            eg = sorted(outside, key=lambda g: (-outside[g], g))[:5]
            raise SystemExit(f"--loo {tag}: {prefix}.paf.gz aligns {sum(outside.values())} times to {len(outside)} "
                             f"genomes {'its LOO_DB excludes' if meta['db'] else 'among its MAGS'} (e.g. {eg}); "
                             "wrong LOO_DB or MAGS for this run")
        loos.append((tag, {r: v for r, v in pre.items() if truth.get(r) in ex}))
        st = meta["state"]
        # how many of each left-out MAG's reads reach a conspecific still in the DB (gated hits): a
        # species-present MAG whose reads never do suggests the run's DB lacked the conspecific after all
        n_m, n_hit = Counter(), Counter()
        for r, v in loos[-1][1].items():
            m = truth[r]
            n_m[m] += 1
            n_hit[m] += bool(v[3] and not set(meta["mates"][m]).isdisjoint(v[3]))
        meta["n_reads"], meta["reads_hitting_conspecific"] = n_m, n_hit
        for m in sorted(m for m in ex if st[m] == "present" and n_m[m] and not n_hit[m]):
            log(f"WARNING: --loo {tag}: {m} is species-present ({meta['state_source']}) but none of its {n_m[m]} "
                f"reads hits a conspecific ({', '.join(meta['mates'][m][:5])}); its leave-out DB may have dropped "
                "them: check LOO_DB")
        log(f"LOO {tag}: {len(loos[-1][1])} reads of {len(ex)} excluded MAGs "
            f"({sum(s == 'present' for s in st.values())} with a conspecific still in the DB)")
    pool_of = {tg: {r: loo_meta[tg]["state"][truth[r]] for r in rs} for tg, rs in loos}
    if loos and gate_pool == "absent" and not any(p == "absent" for d in pool_of.values() for p in d.values()):
        raise SystemExit("--gate-pool absent: no leave-out read belongs to a species absent from its leave-out DB")
    own_reads = {r: full[r] for r in truth if r in full}
    edges = [0, 500, 1000, 3000, 10**9]

    def outcome(rid, v, knobs):
        pre, rlen, expid = v[:3]
        cu, node, tier, reason = apply_tiers(pre, tax, knobs, expid)
        tl = leaf_of.get(truth.get(rid))
        if cu == "U":
            return "unclassified"
        if node == tl:
            return "right_leaf"
        if tax.rank.get(node) == "species":
            return "wrong_leaf"
        return "right_clade" if tax.is_ancestor_or_self(node, tl) else "wrong_clade"

    def id_knobs(t, gate="identity", key="t_species"):
        kn = {**base, "species_gate": gate, key: t}
        if gate == "identity":
            kn["t_genus"] = min(kn["t_genus"], t)
            kn["t_family"] = min(kn["t_family"], kn["t_genus"])
        return kn

    def add_pools(row, per_read):
        """per_read: (tag, read, outcome) over every leave-out read -> species-absent / -present pools."""
        pools = {"absent": Counter(), "present": Counter()}
        for tg, r, o in per_read:
            pools[pool_of[tg][r]][o] += 1
        if pools["absent"]["right_leaf"]:      # impossible when every genome on the leaf was out of the run's DB
            raise SystemExit(f"{pools['absent']['right_leaf']} species-absent leave-out reads were called at their "
                             f"own leaf (at {'='.join(map(str, next(iter(row.items()))))}): a --loo spec's MAGS or "
                             "LOO_DB do not match its run")
        row["loo_pooled_absent"] = _shares(pools["absent"])
        row["loo_pooled_present"] = _shares(pools["present"])

    def sweep(gate, grid, key):
        rows = []
        for t in grid:
            kn = id_knobs(t, gate, key)
            row = {key: round(t, 4)}
            c = Counter(outcome(r, v, kn) for r, v in own_reads.items())
            tot = max(sum(c.values()), 1)
            row["own"] = {o: round(c[o] / tot, 4) for o in OUTCOMES}
            row["own"]["n"] = sum(c.values())
            leaf_calls = c["right_leaf"] + c["wrong_leaf"]
            row["own"]["leaf_precision"] = round(c["right_leaf"] / leaf_calls, 4) if leaf_calls else None
            pooled, per_read = Counter(), []
            for tg, rs in loos:
                oc = {r: outcome(r, v, kn) for r, v in rs.items()}
                c = Counter(oc.values())
                tot = max(sum(c.values()), 1)
                row[f"loo_{tg}"] = {o: round(c[o] / tot, 4) for o in OUTCOMES}
                row[f"loo_{tg}"]["n"] = sum(c.values())
                pooled.update(c)
                per_read += [(tg, r, o) for r, o in oc.items()]
            if loos:
                tot = max(sum(pooled.values()), 1)
                row["loo_pooled"] = {o: round(pooled[o] / tot, 4) for o in OUTCOMES}
                row["loo_pooled"]["n"] = tot
                add_pools(row, per_read)
            rows.append(row)
        return rows

    id_grid = [round(0.80 + 0.005 * i, 3) for i in range(41)]
    res = dict(knobs=base, n_truth=len(truth), loo={tg: len(rs) for tg, rs in loos})
    res["gate_pool"] = gate_pool
    res["truth_not_in_db"] = sum(not_in_db.values())
    res["truth_not_in_db_mags"] = sorted(not_in_db)
    res["identity_gate"] = sweep("identity", id_grid, "t_species")
    # relative tie band (Kaiju's LCA over near-equal hits): re-resolve every read per band value
    if loos:
        res["tie_band"] = []
        for tf in (0.0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.08):
            kn = {**base, "tie_frac": tf}
            row = {"tie_frac": tf}
            per_read = []
            for nm, reads in [("own", own_reads)] + [(f"loo_{tg}", rs) for tg, rs in loos]:
                oc = {r: outcome(r, (resolve_read(v[3], gt, tax, kn),) + tuple(v[1:3]), kn) for r, v in reads.items()}
                c = Counter(oc.values())
                tot = max(sum(c.values()), 1)
                row[nm] = {o: round(c[o] / tot, 4) for o in OUTCOMES}
                if nm != "own":
                    per_read += [(nm[4:], r, o) for r, o in oc.items()]
            n_loo = sum(len(rs) for _, rs in loos)
            # legacy: a read-weighted mean of the rounded per-set shares (kept as is); the pools are counts
            row["loo_pooled"] = {o: round(sum(row[f"loo_{tg}"][o] * len(rs) for tg, rs in loos) / max(n_loo, 1), 4)
                                 for o in OUTCOMES}
            add_pools(row, per_read)
            res["tie_band"].append(row)
            log(f"tie_frac {tf}: own right_leaf {row['own']['right_leaf']}, LOO pooled wrong_leaf "
                f"{row['loo_pooled']['wrong_leaf']}, right_leaf {row['loo_pooled']['right_leaf']}")
    have_q = any(v[2] is not None for v in full.values())
    if have_q:
        def_grid = [round(-0.02 + 0.0025 * i, 4) for i in range(41)]
        res["deficit_gate"] = sweep("deficit", def_grid, "t_deficit")
    targets = [float(x) for x in a.targets.split(",")]
    if loos:
        # thresholds are fitted on the gate pool: every leave-out read (legacy) or only reads of species
        # absent from their leave-out DB (a present species' reads landing on its shared leaf are right)
        pk = "loo_pooled" if gate_pool == "all" else "loo_pooled_absent"

        def picked(pick, key):
            return None if not pick else {
                key: pick[key], "own_right_leaf": pick["own"]["right_leaf"],
                "own_leaf_precision": pick["own"]["leaf_precision"],
                "loo_wrong_leaf": pick["loo_pooled"]["wrong_leaf"],
                "loo_right_leaf": pick["loo_pooled"]["right_leaf"], "gate_pool": gate_pool,
                "loo_absent_wrong_leaf": pick["loo_pooled_absent"].get("wrong_leaf"),
                "loo_absent_right_leaf": pick["loo_pooled_absent"].get("right_leaf"),
                "loo_present_wrong_leaf": pick["loo_pooled_present"].get("wrong_leaf"),
                "loo_present_right_leaf": pick["loo_pooled_present"].get("right_leaf")}
        res["chosen"] = {}
        for tg in targets:
            # identity gate: lowest t_species that holds the gate pool's wrong-leaf share <= target
            ok = [r for r in res["identity_gate"] if r[pk]["wrong_leaf"] <= tg]
            entry = {"identity": picked(min(ok, key=lambda r: r["t_species"]) if ok else None, "t_species")}
            if have_q:
                ok = [r for r in res["deficit_gate"] if r[pk]["wrong_leaf"] <= tg]
                entry["deficit"] = picked(max(ok, key=lambda r: r["t_deficit"]) if ok else None, "t_deficit")
            res["chosen"][str(tg)] = entry
        # genus/family tiers: at each species threshold (default + chosen), grid over
        # (t_genus, t_family) and keep the pair that classifies the most leave-out reads (of the gate
        # pool) to the RIGHT clade/leaf while holding pooled wrong-clade calls (another lineage's genus
        # or family node) <= target.
        gate_reads = [(r, v) for tg_, rs in loos for r, v in rs.items()
                      if gate_pool == "all" or pool_of[tg_][r] == "absent"]
        res["clade_tiers"] = {}
        sp_values = sorted({base["t_species"]} | {e["identity"]["t_species"] for e in res["chosen"].values()
                                                  if e["identity"]})
        for tsp in sp_values:
            grid_rows = []
            for i in range(int(round((tsp - 0.80) / 0.01)) + 1):
                tg_ = round(min(0.80 + 0.01 * i, tsp), 3)
                for j in range(int(round((tg_ - 0.80) / 0.01)) + 1):
                    tf_ = round(0.80 + 0.01 * j, 3)
                    kn = {**base, "t_species": tsp, "t_genus": tg_, "t_family": tf_}
                    pooled = Counter(outcome(r, v, kn) for r, v in gate_reads)
                    tot = max(sum(pooled.values()), 1)
                    # an own read is unclassified only when its best identity is below t_family
                    own_u = sum(v[0] is None or v[0]["best_identity"] < tf_ for v in own_reads.values())
                    grid_rows.append(dict(t_genus=tg_, t_family=tf_,
                                          loo={o: round(c / tot, 4) for o, c in pooled.items()},
                                          own_unclassified=round(own_u / max(len(own_reads), 1), 4)))
            picks = {}
            for tg in targets:
                ok = [g for g in grid_rows if g["loo"].get("wrong_clade", 0) <= tg]
                if ok:
                    picks[str(tg)] = max(ok, key=lambda g: (g["loo"].get("right_clade", 0)
                                                            + g["loo"].get("right_leaf", 0),
                                                            -g["t_genus"], -g["t_family"]))
            res["clade_tiers"][str(tsp)] = dict(grid=grid_rows, chosen=picks)
        # per read-length stratum at the default and chosen identity thresholds
        strata = {}
        for t in sp_values:
            kn = {**base, "t_species": t}
            per = defaultdict(Counter)
            for tg_, rs in loos:
                for r, v in rs.items():
                    o, s_ = outcome(r, v, kn), _strata(v[1], edges)
                    per[("loo", s_)][o] += 1
                    per[("loo_" + pool_of[tg_][r], s_)][o] += 1
            for r in truth:
                if r in full:
                    per[("own", _strata(full[r][1], edges))][outcome(r, full[r], kn)] += 1
            strata[str(t)] = {f"{s}|{st}": dict(c, n=sum(c.values())) for (s, st), c in sorted(per.items())}
        res["length_strata"] = strata
        # per left-out MAG: its species state, outcomes at the default and chosen t_species, and where its
        # false leaf calls go (the 'main recipient' of NUCLEOTIDE_LCA.md section 3)
        res["loo_species"] = {}
        for tag, rs in loos:
            meta, by_mag = loo_meta[tag], defaultdict(dict)
            for r, v in rs.items():
                by_mag[truth[r]][r] = v
            mags_out = {}
            for m in sorted(meta["mags"]):
                rm = by_mag.get(m, {})
                wrong_reads = [v for r, v in rm.items() if outcome(r, v, base) == "wrong_leaf"]
                top = Counter(apply_tiers(v[0], tax, base, v[2])[1] for v in wrong_reads).most_common(1)
                # top_wrong_leaf names the leaf (a shared leaf carries the representative's name); the genome
                # that took the reads is the best hit (highest AS) of those reads
                top_g = Counter(v[0]["best_genome"] for v in wrong_reads).most_common(1)
                mags_out[m] = dict(
                    leaf_taxid=leaf_of[m], leaf_name=tax.name.get(leaf_of[m], ""), state=meta["state"][m],
                    conspecifics_in_db=meta["mates"][m], n_reads=len(rm),
                    reads_hitting_conspecific=meta["reads_hitting_conspecific"][m],
                    outcomes={str(t): _shares(Counter(outcome(r, v, id_knobs(t)) for r, v in rm.items()))
                              for t in sp_values},
                    top_wrong_leaf=dict(name=tax.name.get(top[0][0], ""), share=round(top[0][1] / len(rm), 4))
                    if top else None,
                    top_wrong_genome=dict(name=top_g[0][0], share=round(top_g[0][1] / len(rm), 4))
                    if top_g else None)
            res["loo_species"][tag] = dict(db=meta["db"], state_source=meta["state_source"], mags=mags_out)
        # species-present tests, apart: their reads are in loo_pooled (and chosen.*.loo_wrong_leaf) but not in
        # loo_pooled_absent. tested_absent: some leave-out set holds that whole species out (a MAG on the same
        # --db leaf is species-absent there); without one, the absent pool has no near-conspecific stress case
        absent_leaves = {leaf_of[m] for meta in loo_meta.values() for m, s in meta["state"].items() if s == "absent"}
        res["loo_present_mags"] = [
            dict(tag=tag, mag=m, n_reads=sp["n_reads"], leaf_name=sp["leaf_name"],
                 conspecifics_in_db=sp["conspecifics_in_db"], tested_absent=sp["leaf_taxid"] in absent_leaves)
            for tag, d in res["loo_species"].items() for m, sp in d["mags"].items() if sp["state"] == "present"]
        res["loo_pooled_present_reads"] = sum(p == "present" for d in pool_of.values() for p in d.values())
    # what the leftover becomes (reads the strict nucleotide rule did not recover)
    left = [r for r, s in status.items() if s == "leftover" and r in full]
    lc = Counter()
    for r in left:
        pre, rlen, expid = full[r][:3]
        cu, node, tier, reason = apply_tiers(pre, tax, base, expid)
        lc["U:" + reason if cu == "U" else ("leaf" if tax.rank.get(node) == "species" else "clade:" + tax.rank.get(node, ""))] += 1
    res["leftover_at_default_knobs"] = dict(n=len(left), outcomes=dict(lc))
    json.dump(res, open(a.out, "w"), indent=1)
    log(f"wrote {a.out}")
    if loos:
        row = next((r for r in res["identity_gate"] if r["t_species"] == round(base["t_species"], 4)), None)
        if row:
            log(f"t_species {base['t_species']}: LOO wrong_leaf all {row['loo_pooled']['wrong_leaf']} "
                f"(n {row['loo_pooled']['n']}), species absent {row['loo_pooled_absent'].get('wrong_leaf')} "
                f"(n {row['loo_pooled_absent']['n']}), species present right_leaf "
                f"{row['loo_pooled_present'].get('right_leaf')} (n {row['loo_pooled_present']['n']}); "
                f"{res['loo_pooled_present_reads']} of {row['loo_pooled']['n']} leave-out reads "
                f"({100 * res['loo_pooled_present_reads'] / max(row['loo_pooled']['n'], 1):.1f}%) are species-present "
                "tests, outside the absent pool")
        if res["loo_pooled_present_reads"]:
            log(f"WARNING: loo_pooled and chosen.*.loo_wrong_leaf include {res['loo_pooled_present_reads']} "
                "species-present reads (a left-out MAG's conspecific stayed in the DB); species-absent false leaf "
                "credit is loo_pooled_absent")
        untested = sorted({(p["leaf_name"], p["mag"]) for p in res["loo_present_mags"] if not p["tested_absent"]})
        if untested:
            log(f"WARNING: {len(untested)} left-out MAGs are tested only as species-present (no leave-out set holds "
                f"their whole species out): {', '.join(f'{m} (leaf {s})' for s, m in untested[:10])}; the absent pool "
                "has no near-conspecific stress case for them")
        for tg, e in res["chosen"].items():
            log(f"target wrong-leaf <= {tg} (gate pool {gate_pool}): {json.dumps(e)}")
        for tsp, ct in res["clade_tiers"].items():
            for tg, g in ct["chosen"].items():
                log(f"t_species {tsp}, target wrong-clade <= {tg}: {json.dumps(g)}")


# =========================================================================== pass 0: unassembled pairs
def cmd_unassembled(a):
    """Pass 0: map read pairs to the sample's own assembly (minimap2 -x sr, contigs >= --min-contig) and
    write the pairs with NO mate aligned (the salterns pilot's 'unassembled' rule) to PREFIX.unassembled_
    {1,2}.fq.gz. The own-assembly alignments are kept as PREFIX.assembly.paf.gz (the mapping of every
    assembled pair), with a summary JSON. Streams in read order; O(1) memory."""
    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    if a.backend == "gpu" or (a.backend == "auto" and gpu_seed_available()):
        return _unassembled_gpu(a)
    mm = a.minimap2 or MINIMAP2_DEFAULT
    target = a.assembly
    if a.min_contig > 0:                       # contigs >= min_contig only
        flt = a.out + ".asm_ge%d.fa" % a.min_contig
        if not os.path.exists(flt):
            with _open(a.assembly) as fi, open(flt + ".tmp", "w") as fo:
                name, buf = None, []
                for line in list(fi) + [">"]:
                    if line.startswith(">"):
                        if name is not None and sum(len(x) for x in buf) >= a.min_contig:
                            fo.write(name + "".join(x + "\n" for x in buf))
                        name, buf = line, []
                    else:
                        buf.append(line.strip())
            os.replace(flt + ".tmp", flt)
        target = flt
    cmd = [mm, "-x", "sr", "--secondary=no", "-t", str(a.threads), target, a.reads, a.reads2]
    log("pass 0: " + " ".join(cmd))
    t0 = time.time()
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=open(a.out + ".assembly.minimap2.log", "w"),
                            text=True, bufsize=1 << 20)

    def groups():
        """Pair ids with at least one mate aligned over >= min_qcov of its length (chain span)."""
        cur, ok = None, False
        with gzip.open(a.out + ".assembly.paf.gz", "wt", compresslevel=1) as slim:
            for line in proc.stdout:
                f = line.split("\t", 12)
                if len(f) < 12:
                    continue
                slim.write("\t".join(f[:12]) + "\n")
                q = norm_id(f[0])
                if q != cur:
                    if cur is not None and ok:
                        yield cur
                    cur, ok = q, False
                if int(f[1]) and (int(f[3]) - int(f[2])) / int(f[1]) >= a.min_qcov:
                    ok = True
            if cur is not None and ok:
                yield cur
    n = n_un = 0
    f1, f2 = _open(a.reads), _open(a.reads2)
    o1 = gzip.open(a.out + ".unassembled_1.fq.gz", "wt", compresslevel=1)
    o2 = gzip.open(a.out + ".unassembled_2.fq.gz", "wt", compresslevel=1)
    g = groups()
    nxt = next(g, None)
    while True:
        r1 = _fq_record(f1)
        if r1 is None:
            break
        r2 = _fq_record(f2)
        n += 1
        rid = norm_id(r1[1:].split(None, 1)[0])
        if nxt == rid:
            nxt = next(g, None)
        else:
            o1.write(r1)
            o2.write(r2)
            n_un += 1
    for h in (f1, f2, o1, o2):
        h.close()
    if nxt is not None:
        raise SystemExit(f"pass 0: PAF read {nxt} not found in read order")
    if proc.wait() != 0:
        raise SystemExit(f"minimap2 failed, see {a.out}.assembly.minimap2.log")
    summ = dict(reads=a.reads, reads2=a.reads2, assembly=os.path.abspath(a.assembly), min_contig=a.min_contig,
                minimap2=cmd, pairs=n, unassembled_pairs=n_un, unassembled_share=round(n_un / max(n, 1), 5),
                min_qcov=a.min_qcov,
                rule=("unassembled = neither mate has a minimap2 -x sr alignment (chain span >= min_qcov of the mate) "
                      "to a contig >= min_contig; calibrated against the salterns pilot's Bowtie2 end-to-end rule"),
                seconds=round(time.time() - t0, 1))
    json.dump(summ, open(a.out + ".unassembled.json", "w"), indent=1)
    log(f"pass 0: {n_un}/{n} pairs unassembled ({100 * n_un / max(n, 1):.2f}%)")
    return summ


def _unassembled_gpu(a):
    """GPU pass 0: index the assembly (contigs >= min_contig), map pairs with gpusw.seedmap, call a
    pair assembled when a mate has a candidate covering >= qcov of the mate at >= min_id identity;
    write the other pairs' original FASTQ records; keep every candidate in assembly.mappings.parquet."""
    import shutil  # noqa: PLC0415
    import numpy as np  # noqa: PLC0415
    from gpusw import seedmap  # noqa: PLC0415
    t0 = time.time()
    idx_dir = a.out + ".asm_gpu_index"
    if not os.path.exists(os.path.join(idx_dir, "index.json")):
        seedmap.build_index_from_fasta([a.assembly], idx_dir, genome_of_path=lambda p: "assembly",
                                       min_len=a.min_contig, part_bp=400_000_000, log=log)
    idx = seedmap.SeedIndex(idx_dir, keep_on_gpu=_keep_index_on_gpu(idx_dir))
    try:
        from isal import igzip as _gz  # noqa: PLC0415
    except ImportError:
        _gz = gzip
    o1 = _gz.open(a.out + ".unassembled_1.fq.gz", "wb", compresslevel=1)
    o2 = _gz.open(a.out + ".unassembled_2.fq.gz", "wb", compresslevel=1)
    store = MappingStore(a.out + ".assembly.mappings.parquet", getattr(a, "store_min_columns", 0))
    n = n_un = mates_aligned = 0
    un_flags = []                                   # per raw pair: True = unassembled (goes on to the cascade)
    for b, res, _ in seedmap.map_stream(idx, a.reads, a.reads2, GPU_SCHEME, batch=a.gpu_reads_batch):
        store.write(b, res, idx)
        nb = b["n"]
        assembled = np.zeros(nb, bool)
        if res["read"].size:
            L = b["lens"][res["read"].astype(np.int64)]
            ok = (res["columns"] >= a.min_qcov * L) & (res["identity"] >= a.min_id) & (res["score"] > 0)
            assembled[(res["read"][ok].astype(np.int64)) % nb] = True
            mates_aligned += int(np.unique(res["read"][ok]).size)
        un = np.flatnonzero(~assembled)
        un_flags.append(~assembled)
        w1, w2 = seedmap.raw_records(b, un)
        o1.write(w1)
        o2.write(w2)
        n += nb
        n_un += un.size
    for h in (o1, o2):
        h.close()
    store.close()
    # which raw pairs went on: bit i (np.packbits, big bit order) = pair i of the input is unassembled; the
    # cascade's original_ordinal j is the j-th set bit, so any later tier maps back to the raw reads
    np.save(a.out + ".unassembled.mask.npy", np.packbits(np.concatenate(un_flags) if un_flags else np.zeros(0, bool)))
    idx.release()
    del idx
    shutil.rmtree(idx_dir, ignore_errors=True)
    summ = dict(reads=a.reads, reads2=a.reads2, assembly=os.path.abspath(a.assembly), min_contig=a.min_contig,
                backend="gpu", min_qcov=a.min_qcov, min_id=a.min_id, pairs=n, unassembled_pairs=n_un,
                unassembled_share=round(n_un / max(n, 1), 5), mapping_rows=store.rows,
                mates_aligned=mates_aligned, mates_aligned_share=round(mates_aligned / max(2 * n, 1), 5),
                unassembled_mask=os.path.basename(a.out) + ".unassembled.mask.npy",
                mapping_rows_scored=store.rows_scored, store_min_columns=store.min_columns,
                rule=("unassembled = no mate has a gpusw.seedmap candidate covering >= min_qcov of the mate at "
                      ">= min_id gap-compressed identity on a contig >= min_contig"),
                seconds=round(time.time() - t0, 1))
    json.dump(summ, open(a.out + ".unassembled.json", "w"), indent=1)
    log(f"pass 0 (gpu): {n_un}/{n} pairs unassembled ({100 * n_un / max(n, 1):.2f}%)")
    return summ


# =========================================================================== cascade
_RANK_DEPTH = {"species": 7, "genus": 6, "family": 5, "order": 4, "class": 3, "phylum": 2, "superkingdom": 1}


def _reads_rows(prefix):
    rp = prefix + ".reads.tsv.gz" if os.path.exists(prefix + ".reads.tsv.gz") else prefix + ".reads.tsv"
    with _open(rp) as fh:
        for line in fh:
            if not line.startswith("#"):
                yield line.rstrip("\n").split("\t")


def _fq_record(fh):
    h = fh.readline()
    return None if not h else h + fh.readline() + fh.readline() + fh.readline()


def _write_unresolved(prefix, reads1, reads2, out1, out2):
    """Stream this tier's per-read calls and its input FASTQ(s) in lockstep (same order) and copy the
    reads (pairs) without a leaf call into the next tier's FASTQ(s). O(1) memory."""
    n = 0
    f1, f2 = _open(reads1), (_open(reads2) if reads2 else None)
    o1 = gzip.open(out1, "wt", compresslevel=1)
    o2 = gzip.open(out2, "wt", compresslevel=1) if reads2 else None
    try:
        for f in _reads_rows(prefix):
            r1 = _fq_record(f1)
            r2 = _fq_record(f2) if f2 else None
            if r1 is None or norm_id(r1[1:].split(None, 1)[0]) != f[1]:
                raise SystemExit(f"{prefix}: per-read calls and {reads1} are out of step at {f[1]}")
            if not (f[0] == "C" and f[19] == "species"):
                o1.write(r1)
                if o2:
                    o2.write(r2)
                n += 1
    finally:
        for h in (f1, f2, o1, o2):
            if h:
                h.close()
    return n


def _merge_parquet_calls(out, names):
    """Vectorized cascade merge over original reads: the first tier with a leaf (species) call wins, else
    the deepest clade call (earlier tier on equal depth), else unclassified. Writes PREFIX.final.parquet."""
    import numpy as np  # noqa: PLC0415
    import pyarrow as pa  # noqa: PLC0415
    import pyarrow.parquet as pq  # noqa: PLC0415
    cols = ["original_ordinal", "read_id", "status", "taxid", "node_depth", "best_gid", "best_identity", "best_AS"]
    T = [pq.read_table(f"{out}.{nm}.calls.parquet", columns=cols) for nm in names]
    N = T[0].num_rows
    ids = T[0].column("read_id")
    pick_tier = np.full(N, -1, np.int8)
    pick_depth = np.zeros(N, np.int8)
    fields = {c: np.zeros(N, np.int64) for c in ("taxid", "best_gid", "best_AS")}
    fields["best_identity"] = np.full(N, np.nan)
    for ti, t in enumerate(T):
        o = t.column("original_ordinal").to_numpy()
        stc = t.column("status").to_numpy() == 1
        d = np.where(stc, t.column("node_depth").to_numpy(), 0).astype(np.int8)   # 7 species ... 1 superkingdom
        cur = pick_depth[o]
        better = stc & (((d == 7) & (cur != 7)) | ((cur != 7) & (d > cur)))
        sel = o[better]
        pick_tier[sel] = ti
        pick_depth[sel] = d[better]
        for c in ("taxid", "best_gid", "best_AS"):
            fields[c][sel] = t.column(c).to_numpy()[better]
        fields["best_identity"][sel] = t.column("best_identity").to_numpy()[better]
    final = Counter()
    for ti, nm in enumerate(names):
        m = pick_tier == ti
        final[f"{nm}:leaf"] += int((m & (pick_depth == 7)).sum())
        final[f"{nm}:clade"] += int((m & (pick_depth != 7)).sum())
    final["U"] += int((pick_tier < 0).sum())
    pq.write_table(pa.table({"original_ordinal": np.arange(N, dtype=np.int64), "read_id": ids,
                             "final_tier": pick_tier, "final_tier_name_index": pick_tier,
                             "taxid": fields["taxid"].astype(np.int32), "best_gid": fields["best_gid"].astype(np.int32),
                             "best_AS": fields["best_AS"].astype(np.int32),
                             "best_identity": fields["best_identity"].astype(np.float32),
                             "depth": pick_depth}), out + ".final.parquet", compression="zstd")
    json.dump(dict(tiers=names, depth="7 species leaf, 6 genus, 5 family, 1 higher, 0 unclassified",
                   final_tier="index into tiers (-1 = unclassified)", taxid="node in that tier's DB taxonomy",
                   best_gid="index into that tier's calls.meta.json genomes"), open(out + ".final.meta.json", "w"))
    return final


def cmd_cascade(a):
    """Staggered classification: tier 1 (e.g. the sample's own MAGs) -> tier 2 (the dataset's other
    MAGs) -> tier 3 (external genomes). A read (pair) stops at the first tier that gives it a leaf
    (species-level MAG/genome) call; the rest go on. Every tier keeps its full slim PAF (all candidate
    alignments) and per-read calls, so thresholds and tier rules can be re-decided without remapping.
    The final call per read: the first tier with a leaf, else the deepest clade call (earlier tier on
    equal depth), else unclassified."""
    tiers = []
    for spec in a.tier:
        name, db = spec.split("=", 1)
        tiers.append((name, db))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    r1, r2 = a.reads, a.reads2
    ords_in = None
    manifest = dict(reads=a.reads, reads2=a.reads2, tiers=[], started=time.strftime("%Y-%m-%d %H:%M:%S %Z"))
    t0 = time.time()
    for i, (name, db) in enumerate(tiers):
        pref = f"{a.out}.{name}"
        want_unres = i + 1 < len(tiers) or getattr(a, "keep_unresolved", False)
        ns = argparse.Namespace(**{**vars(a), "db": db, "reads": r1, "reads2": r2, "out": pref, "paf": None,
                                   "index": None, "gz": True,
                                   "unresolved_prefix": f"{a.out}.{name}.unresolved" if want_unres else None,
                                   "ordinals_in": ords_in})
        prev = json.load(open(pref + ".summary.json")) if (a.resume and os.path.exists(pref + ".summary.json")) else None
        want = getattr(a, "calls", "text") or "text"
        reusable = prev is not None and prev.get("calls_format", "text") == want and (
            want != "parquet" or os.path.exists(pref + ".calls.parquet"))
        if reusable and want_unres:
            reusable = os.path.exists(f"{a.out}.{name}.unresolved_1.fq.gz") and (
                want != "parquet" or os.path.exists(f"{a.out}.{name}.unresolved.ordinals.npy"))
        if reusable:
            summ = prev
            log(f"tier {name}: reusing {pref}.summary.json")
        else:
            summ = classify(ns)
        entry = dict(name=name, db=os.path.abspath(db), reads_in=summ["reads"],
                     leaf=summ["leaf_reads"], classified=summ["classified"],
                     build_info=json.load(open(os.path.join(db, "build_info.json"))))
        if want_unres:
            n1, n2 = f"{a.out}.{name}.unresolved_1.fq.gz", (f"{a.out}.{name}.unresolved_2.fq.gz" if r2 else None)
            if "unresolved_written" in summ and os.path.exists(n1):
                entry["passed_on"] = summ["unresolved_written"]          # written inline by the GPU pass
            else:
                entry["passed_on"] = _write_unresolved(pref, r1, r2, n1, n2)
            r1, r2 = n1, n2
            on = f"{a.out}.{name}.unresolved.ordinals.npy"
            ords_in = on if os.path.exists(on) else None
        manifest["tiers"].append(entry)
        log(f"tier {name}: {entry['reads_in']} in, {entry['leaf']} leaf, {entry.get('passed_on', 0)} passed on")
    if all(os.path.exists(f"{a.out}.{name}.calls.parquet") for name, _ in tiers):
        final = _merge_parquet_calls(a.out, [name for name, _ in tiers])
        manifest.update(final=dict(final), seconds=round(time.time() - t0, 1),
                        knobs={k: v for k, v in vars(a).items() if k in DEFAULT_READ_KNOBS and v is not None},
                        note=("Per tier: PREFIX.<tier>.mappings.parquet (+ .meta.json) holds every scored candidate, "
                              "PREFIX.<tier>.calls.parquet (+ .meta.json) the per-read call; PREFIX.final.parquet the "
                              "merged call per original read (original_ordinal = position in the first tier's input). "
                              "Thresholds and tier rules can be re-decided from the mappings without remapping."))
        json.dump(manifest, open(a.out + ".manifest.json", "w"), indent=1)
        log(f"cascade done: {dict(final)}")
        return manifest
    # merge: stream every tier's reads in order (each later tier holds a subset, in order)
    streams = [_reads_rows(f"{a.out}.{name}") for name, _ in tiers]
    heads = [next(s_, None) for s_ in streams]
    final = Counter()
    with gzip.open(a.out + ".final.tsv.gz", "wt", compresslevel=3) as fo:
        fo.write("#read_id\tfinal_tier\tstatus\tnode_name\tnode_rank\ttaxid\tbest_genome\tbest_identity\t"
                 "best_AS\treason\t" + "\t".join(f"{n}_call" for n, _ in tiers) + "\n")
        while heads[0] is not None:
            rid = heads[0][1]
            rows = []
            for k in range(len(tiers)):
                if heads[k] is not None and heads[k][1] == rid:
                    rows.append(heads[k])
                    heads[k] = next(streams[k], None)
                else:
                    rows.append(None)
            pick, best_depth = None, 0
            for k, f in enumerate(rows):
                if f is None or f[0] != "C":
                    continue
                d = _RANK_DEPTH.get(f[19], 0)
                if d == 7:
                    pick = k
                    break
                if d > best_depth:
                    pick, best_depth = k, d
            calls = [("-" if f is None else (f"{f[18]}|{f[19]}" if f[0] == "C" else "U:" + f[13])) for f in rows]
            if pick is None:
                fo.write(f"{rid}\t\tU\tunclassified\t\t0\t\t\t\t{rows[0][13]}\t" + "\t".join(calls) + "\n")
                final["U"] += 1
            else:
                f = rows[pick]
                fo.write(f"{rid}\t{tiers[pick][0]}\tC\t{f[18]}\t{f[19]}\t{f[2]}\t{f[14]}\t{f[4]}\t{f[3]}\t{f[13]}\t"
                         + "\t".join(calls) + "\n")
                final[f"{tiers[pick][0]}:{'leaf' if f[19] == 'species' else 'clade'}"] += 1
    manifest.update(final=dict(final), seconds=round(time.time() - t0, 1),
                    knobs={k: v for k, v in vars(a).items() if k in DEFAULT_READ_KNOBS and v is not None},
                    note=("Per tier: PREFIX.<tier>.paf.gz holds every candidate alignment (before the reliability "
                          "gate and the identity tiers), PREFIX.<tier>.reads.tsv.gz the per-read call. Re-decide "
                          "with `classify --paf PREFIX.<tier>.paf.gz --reads <that tier's input>` under other knobs; "
                          "no remapping needed."))
    json.dump(manifest, open(a.out + ".manifest.json", "w"), indent=1)
    log(f"cascade done: {dict(final)}")
    return manifest


# =========================================================================== main
def _add_knob_args(s):
    s.add_argument("--knobs-json", help="JSON of DEFAULT_READ_KNOBS overrides")
    for kk, v in DEFAULT_READ_KNOBS.items():
        s.add_argument("--" + kk.replace("_", "-"), dest=kk, default=None,
                       type=type(v) if not isinstance(v, bool) else int)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--minimap2", help=f"minimap2 binary (default {MINIMAP2_DEFAULT})")
    sub = ap.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("build", help="genomes + lineages + genome groups -> DB dir")
    s.add_argument("--genomes", action="append", required=True, help="FASTA dir (repeatable)")
    s.add_argument("--mags", action="append",
                   help="which --genomes dir(s) hold MAGs (default: the first --genomes)")
    s.add_argument("--taxonomy", action="append", help="lineage source (repeatable; see load_lineages)")
    s.add_argument("--genome-groups", help="JSON {genome: target genome}: the genome shares the target's leaf "
                   "(same-species references -> their MAG; MAG -> representative MAG); chains resolve to their root")
    s.add_argument("--member-leaves", choices=["keep", "drop"], default="keep",
                   help="keep (default) or drop the leaf and path nodes a grouped MAG no longer uses; drop leaves "
                        "gaps in the taxids (no renumbering) and is recorded in build_info argv, which code from before "
                        "this flag cannot replay: build no drop dataset DB while a campaign worker that replays its argv "
                        "(gpu_campaign.py, wetland_handoff_worker.py, run_project.sh) runs the older module")
    s.add_argument("--exclude", help="genome ids to leave out of db.fna: 'a,b' or @file")
    s.add_argument("--include", help="ONLY these genome ids go into db.fna ('a,b' or @file); the taxonomy still "
                   "covers every genome, so taxids agree across tier DBs built from the same genome set")
    s.add_argument("--exclude-groups", action="store_true",
                   help="also leave out genomes grouped to an excluded genome (directly or through a chain)")
    s.add_argument("--exclude-species", action="store_true",
                   help="also leave out every genome that shares an --exclude genome's leaf (the species absent); "
                        "closes over explicit --exclude ids only, never the --include complement")
    s.add_argument("--allow-missing-lineage", action="store_true")
    s.add_argument("--no-index", dest="index", action="store_false",
                   help="skip writing the minimap2 index (classify then indexes db.fna on every run)")
    s.add_argument("--preset", default="map-ont")
    s.add_argument("--threads", type=int, default=4)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_build)

    s = sub.add_parser("classify", help="reads -> Kaiju-format calls + tables")
    s.add_argument("--db", required=True)
    s.add_argument("--reads", required=True, help="FASTQ/FASTA (.gz ok); defines the read set")
    s.add_argument("--reads2", help="mate-2 FASTQ: reads are pairs (minimap2 paired mode); the pair is the unit")
    s.add_argument("--gz", action="store_true", help="write PREFIX.reads.tsv.gz")
    s.add_argument("--calls", choices=["text", "parquet"], default="text",
                   help="gpu backend: per-read calls as PREFIX.reads.tsv[.gz] (text) or PREFIX.calls.parquet")
    s.add_argument("--out", required=True, help="output prefix")
    s.add_argument("--paf", help="reuse this PAF instead of running minimap2")
    s.add_argument("--index", help="minimap2 target to use instead of DB/db.fna")
    s.add_argument("--preset", default="map-ont", help="minimap2 -x preset (sr for Illumina)")
    s.add_argument("--backend", choices=["auto", "cpu", "cuda", "gpu"], default="auto",
                   help="cpu: minimap2 -c; cuda: minimap2 chaining + banded gpusw.warp scoring; gpu: all mapping on "
                        "the GPU (gpusw.seedmap); auto: gpu for paired reads, cuda for single reads, when available")
    s.add_argument("--gpu-reads-batch", type=int, default=0, help="gpu: reads (pairs) per GPU batch (0 = size from free GPU memory)")
    s.add_argument("--store-min-columns", type=int, default=0, help="gpu: lean mapping store: keep candidates aligning >= N columns plus each mate's best (0 = keep every scored candidate)")
    s.add_argument("--gpu-band-min", type=int, default=500, help="cuda: band half-width floor (bases)")
    s.add_argument("--gpu-band-frac", type=float, default=0.05, help="cuda: band half-width as a fraction of read length")
    s.add_argument("--gpu-pad", type=int, default=50, help="cuda: bases added to each side of the genome window")
    s.add_argument("--gpu-batch", type=int, default=200000, help="cuda: read/window pairs per GPU call")
    s.add_argument("--mm-args", default="-N 50 -p 0.5",
                   help="extra minimap2 args; -N must be large enough to keep every tie")
    s.add_argument("--threads", type=int, default=4)
    _add_knob_args(s)
    s.set_defaults(fn=classify)

    s = sub.add_parser("unassembled", help="pass 0: read pairs with no mate on the sample's own assembly")
    s.add_argument("--assembly", required=True, help="the sample's assembly contigs FASTA")
    s.add_argument("--min-contig", type=int, default=1000, help="only contigs >= this length count (0 = all)")
    s.add_argument("--backend", choices=["auto", "cpu", "gpu"], default="auto")
    s.add_argument("--gpu-reads-batch", type=int, default=0)
    s.add_argument("--store-min-columns", type=int, default=0, help="gpu: lean mapping store: keep candidates aligning >= N columns plus each mate's best (0 = keep every scored candidate)")
    s.add_argument("--min-id", type=float, default=0.9, help="gpu: identity a mate's alignment needs to count")
    s.add_argument("--min-qcov", type=float, default=0.5,
                   help="a mate counts as assembled if its chain spans >= this fraction of it (0.5 reproduces "
                        "Bowtie2 end-to-end on the salterns pilot: 50.2%% vs 49.8%% unassembled, Jaccard 0.955)")
    s.add_argument("--reads", required=True)
    s.add_argument("--reads2", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--threads", type=int, default=8)
    s.set_defaults(fn=cmd_unassembled)

    s = sub.add_parser("cascade", help="staggered tiers: own-sample MAGs -> dataset MAGs -> external genomes")
    s.add_argument("--tier", action="append", required=True, help="NAME=DB_DIR, in priority order (repeatable)")
    s.add_argument("--reads", required=True)
    s.add_argument("--reads2")
    s.add_argument("--out", required=True, help="output prefix")
    s.add_argument("--resume", action="store_true", help="reuse finished tiers")
    s.add_argument("--calls", choices=["text", "parquet"], default="text",
                   help="gpu backend: per-read calls as text or parquet (parquet: vectorized merge, far less CPU)")
    s.add_argument("--keep-unresolved", action="store_true",
                   help="also write the last tier's unresolved reads (the input of a later tier)")
    s.add_argument("--preset", default="sr")
    s.add_argument("--backend", choices=["auto", "cpu", "cuda", "gpu"], default="auto")
    s.add_argument("--gpu-reads-batch", type=int, default=0)
    s.add_argument("--store-min-columns", type=int, default=0, help="gpu: lean mapping store: keep candidates aligning >= N columns plus each mate's best (0 = keep every scored candidate)")
    s.add_argument("--gpu-band-min", type=int, default=500)
    s.add_argument("--gpu-band-frac", type=float, default=0.05)
    s.add_argument("--gpu-pad", type=int, default=50)
    s.add_argument("--gpu-batch", type=int, default=200000)
    s.add_argument("--mm-args", default="-N 50 -p 0.5")
    s.add_argument("--threads", type=int, default=8)
    _add_knob_args(s)
    s.set_defaults(fn=cmd_cascade)

    s = sub.add_parser("calibrate", help="threshold curves from self-inclusion + leave-one-MAG-out")
    s.add_argument("--db", required=True, help="full DB (taxonomy and genomes.tsv)")
    s.add_argument("--split", required=True, help="truth TSV: read_id, status, best_mag")
    s.add_argument("--full", required=True, help="classify prefix of the full-DB run")
    s.add_argument("--loo", action="append",
                   help="TAG:PREFIX:MAGS[:LOO_DB] (MAGS 'a,b' or @file; LOO_DB = the leave-out run's DB, whose "
                        "included flags decide species present/absent; without it, every --db genome but MAGS)")
    s.add_argument("--targets", default="0.05,0.10", help="pooled LOO wrong-leaf targets")
    s.add_argument("--gate-pool", choices=["all", "absent"], default=None,
                   help="leave-out reads the chosen thresholds and the clade-tier grid are fitted on: all (legacy) or "
                        "only reads of MAGs whose species is absent from the leave-out DB. Default all, except that a "
                        "--db where two or more MAGs share a leaf requires an explicit choice")
    s.add_argument("--knobs-json")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_calibrate)

    a = ap.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
