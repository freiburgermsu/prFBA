"""mag_pipeline.refs: everything about reference genomes.

  * translate_hits(): skani hits against GTDB r226 carry GCA/GCF accessions; the synthetic-genome
    builder needs numeric BV-BRC genome ids. Each hit is translated through
    reference_maps/gtdb_r226_acc_to_bvbrc.tsv.gz (taxon_id from gtdb_ncbi_taxid). A hit whose
    accession has no usable BV-BRC id is dropped from the candidate list and recorded under the
    record's 'unmapped_hits' (DESIGN.md section 3.2).
  * ensure_genomes(): the pipeline-owned genome cache (cache/genomes/{gid}.json). A genome
    already in prFBA's shared bvbrc_cache is linked (that cache is read-only here); any other
    is fetched with the fast builder (BV-BRC PATRIC annotation only) and written atomically.
  * ensure_ref_contigs(): the reference DNA store (cache/ref_contigs/{gid}.fna, contigs named
    '<gid>|<accession>'), fetched from BV-BRC genome_sequence with completeness checks; with
    MAGP_REF_CONTIGS_FETCH set, genomes the store lacks are read from and fetched into that
    directory instead (common.REF_CONTIGS_FETCH; not a REFDB source). The
    synthetic genomes hold no DNA, so these contigs are the nucleotide stand-in for "the
    synthetic genome" in every alignment step (DESIGN.md section 4.1).
  * gtdb_lineage(): GTDB r226 lineage of any accession (for competitor taxonomy).
"""
from __future__ import annotations

import concurrent.futures as cf
import functools
import os
import re

from . import common as C

import mag_skani_hits as MSH  # noqa: E402  (prFBA root is on sys.path via common)

NUMERIC_GID = re.compile(r"^\d+\.\d+$")
AF_SELECT_MIN = 15.0          # mag_skani_hits --min-af-select default (AF_query %, best-hit gate)
TIE_BAND = 0.005              # ANI tie band of the best_hit_unmapped flag (DESIGN.md 3.2)
RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")


# -------------------------------------------------------------------- hit translation
@functools.lru_cache(maxsize=2)
def acc_map(path=C.ACC_MAP):
    C.log(f"loading GTDB->BV-BRC map {path}", "refs")
    return MSH.load_acc_map(path)


def _best_identity(top, af_min=AF_SELECT_MIN):
    """mag_skani_hits' AF-aware best identity over the given hits: the highest identity among
    hits with AF_query >= af_min, or None when no hit passes (the selector then abstains)."""
    good = [h["identity"] for h in top if (h.get("af_query") or 0) >= af_min]
    return round(max(good), 4) if good else None


def translate_record(rec, amap, *, af_min=AF_SELECT_MIN):
    """One mag_skani_hits record -> the same record with every hit's genome_id a BV-BRC id.

    Kept hits gain gtdb_accession, taxon_id (int gtdb_ncbi_taxid or None), bvbrc_match_type;
    ranks are renumbered 1..n over the kept hits. best_identity is recomputed over the kept
    hits (the AF-aware rule of mag_skani_hits.best_hit) so the selector's tier matches the
    references it can actually build; the search's own value is kept as
    best_identity_search. Dropped hits go to 'unmapped_hits' with the map's match_type
    ('not_in_map' when the accession is absent); 'translation_flags' gets 'best_hit_unmapped'
    when the search's best identity exceeds the kept best by more than TIE_BAND (0.005, an ANI
    tie band; identities are 4-decimal values, so a gap of exactly 0.005 is inside it)."""
    out = dict(rec)
    top, dropped = [], []
    for h in rec.get("top20") or []:
        acc = h["genome_id"]
        row = amap.get(acc) or {}
        gid = (row.get("bvbrc_genome_id") or "").strip()
        if not NUMERIC_GID.match(gid):
            mt = row.get("match_type") or "not_in_map"
            # 'reason' is the key's former name, kept with the same value until its reader
            # (fragments.translate_skani) reads match_type
            dropped.append({"gtdb_accession": acc, "identity": h.get("identity"),
                            "af_query": h.get("af_query"), "organism": h.get("organism"),
                            "match_type": mt, "reason": mt})
            continue
        tid = (row.get("gtdb_ncbi_taxid") or "").strip()
        top.append(dict(h, gtdb_accession=acc, genome_id=gid,
                        taxon_id=int(tid) if tid.isdigit() else None,
                        bvbrc_match_type=row.get("match_type")))
    for i, h in enumerate(top, 1):
        h["rank"] = i
    out["top20"] = top
    out["unmapped_hits"] = dropped
    out["best_identity_search"] = rec.get("best_identity")
    out["best_identity"] = _best_identity(top, af_min)
    flags = []
    bs, bk = rec.get("best_identity"), out["best_identity"]
    # the gap is rounded to 6 decimals: in floats 0.9583 - 0.9533 = 0.0050000000000000044
    if bs is not None and (bk is None or round(bs - bk, 6) > TIE_BAND):
        flags.append("best_hit_unmapped")
    out["translation_flags"] = flags
    return out


def translate_hits(hits, amap=None):
    """{mag: record} -> ({mag: translated record}, stats)."""
    amap = amap if amap is not None else acc_map()
    out, n_kept, n_drop, flagged = {}, 0, 0, []
    for mag, rec in hits.items():
        t = translate_record(rec, amap)
        out[mag] = t
        n_kept += len(t["top20"])
        n_drop += len(t["unmapped_hits"])
        if t["translation_flags"]:
            flagged.append(mag)
    stats = {"hits_kept": n_kept, "hits_unmapped": n_drop, "mags_best_hit_unmapped": flagged,
             "acc_map": C.ACC_MAP}
    return out, stats


# --------------------------------------------------------------------- GTDB lineage
@functools.lru_cache(maxsize=1)
def _gtdb_tax():
    C.log("loading GTDB r226 taxonomy", "refs")
    return MSH.load_taxonomy_tsv(C.GTDB_TAXONOMY)


def gtdb_lineage(accession):
    """{'domain': ..., ..., 'species': ...} (GTDB names, '' when blank) for a GTDB accession,
    or {} when unknown."""
    lin = _gtdb_tax().get(accession)
    return dict(MSH.split_lineage(lin)) if lin else {}


def shared_rank(lin_a, lin_b):
    """The deepest rank at which two GTDB lineages agree ('species' ... 'domain'), or None."""
    deepest = None
    for r in RANKS:
        a, b = (lin_a or {}).get(r), (lin_b or {}).get(r)
        if a and b and a == b:
            deepest = r
        else:
            break
    return deepest


# ------------------------------------------------------------------------ genome cache
def genome_path(gid):
    return os.path.join(C.GENOME_CACHE, f"{gid}.json")


def ensure_genome(gid, builder="fast"):
    """Path of the source genome dict for gid in the pipeline cache, linking the shared cache
    file or fetching (BV-BRC PATRIC annotation only) when absent. Returns (path, source)."""
    if not NUMERIC_GID.match(str(gid)):
        raise ValueError(f"not a BV-BRC genome id: {gid!r}")
    own = genome_path(gid)
    if os.path.exists(own):
        return own, "cache"
    C.check_writable(own)                 # before the cache directory is created
    os.makedirs(C.GENOME_CACHE, exist_ok=True)
    shared = os.path.join(C.SHARED_GENOME_CACHE, f"{gid}.json")
    if os.path.isfile(shared):
        tmp = f"{own}.lnk.{os.getpid()}"
        os.symlink(shared, tmp)
        os.replace(tmp, own)
        return own, "shared_link"
    import build_synthetic_genomes as BSG   # heavy import, only when a fetch is needed
    g = BSG.fetch_source_genome(str(gid), builder)
    C.write_json(own, g, indent=None)
    return own, "fetched"


def ensure_genomes(gids, *, builder="fast", workers=4):
    """{gid: {'path', 'source'} or {'error'}} for every gid (failures do not raise)."""
    out = {}

    def one(g):
        try:
            p, s = ensure_genome(g, builder)
            return g, {"path": p, "source": s}
        except Exception as exc:
            return g, {"error": f"{type(exc).__name__}: {str(exc)[:300]}"}
    with cf.ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        for g, r in ex.map(one, sorted(set(map(str, gids)))):
            out[g] = r
            if "error" in r:
                C.log(f"genome {g}: {r['error']}", "refs")
    return out


# ------------------------------------------------------------------ reference DNA store
def ref_contigs_path(gid):
    """cache/ref_contigs/{gid}.fna; when C.REF_CONTIGS_FETCH is set and the shared store has no copy but that store
    has one, that copy. A gid neither store has gets the path a fetch writes (fetch_dir)."""
    p = os.path.join(C.REF_CONTIGS, f"{gid}.fna")
    if C.REF_CONTIGS_FETCH and not os.path.exists(p):
        return os.path.join(C.REF_CONTIGS_FETCH, f"{gid}.fna")
    return p


def ref_contigs_side(gid):
    """The {gid}.json sidecar beside ref_contigs_path(gid) (n_contigs, bp, sha256, fetched)."""
    return ref_contigs_path(gid)[:-len(".fna")] + ".json"


def fetch_dir():
    """Where ensure_ref_contig writes a genome no store has: C.REF_CONTIGS_FETCH when set, else C.REF_CONTIGS."""
    return C.REF_CONTIGS_FETCH or C.REF_CONTIGS


def ensure_ref_contig(gid):
    """Path of cache/ref_contigs/{gid}.fna (contigs '<gid>|<accession>'), fetched when absent.
    A sidecar {gid}.json records n_contigs, bp, sha256 and the fetch time. With C.REF_CONTIGS_FETCH set, a genome
    the shared store lacks is read from, or fetched into, that store instead (common.REF_CONTIGS_FETCH)."""
    if not NUMERIC_GID.match(str(gid)):
        raise ValueError(f"not a BV-BRC genome id: {gid!r}")
    p = ref_contigs_path(gid)
    side = ref_contigs_side(gid)
    if os.path.exists(p):
        if not os.path.exists(side):       # file written before sidecars existed
            lens = C.fasta_lengths(p)
            C.write_json(side, {"genome_id": str(gid), "n_contigs": len(lens),
                                "bp": sum(lens.values()), "sha256": C.sha256_file(p),
                                "fetched": None, "source": "BV-BRC genome_sequence"})
        return p
    import prefetch_gene_families as PF
    rows = PF.fetch_genome_sequence_rows(str(gid))
    if not rows:
        raise RuntimeError(f"BV-BRC returned no genome_sequence rows for {gid}")
    recs = [(f"{gid}{C.SEP}{r.get('accession') or r['sequence_id']}", r["sequence"].upper())
            for r in rows]
    os.makedirs(os.path.dirname(p), exist_ok=True)
    C.write_fasta(p, recs)
    C.write_json(side,
                 {"genome_id": str(gid), "n_contigs": len(recs),
                  "bp": sum(len(s) for _, s in recs), "sha256": C.sha256_file(p),
                  "fetched": C.now_ct(), "source": "BV-BRC genome_sequence"})
    return p


def ensure_ref_contigs(gids, *, workers=4):
    """{gid: path or None}; failures are logged and returned as None."""
    out = {}

    def one(g):
        try:
            return g, ensure_ref_contig(g)
        except Exception as exc:
            C.log(f"contigs {g}: {type(exc).__name__}: {str(exc)[:300]}", "refs")
            return g, None
    with cf.ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        for g, p in ex.map(one, sorted(set(map(str, gids)))):
            out[g] = p
    return out
