#!/usr/bin/env python
"""
tieset_gene_cache.py -- write a SMALL, NEW PGFam gene cache holding exactly the genomes an
exact-tie union selection can consult, streamed (read-only) out of the shared multi-GB
cache, so the deployment build neither loads ~5 GB of JSON (~28 GB of Python lists, ~40 GB
on the provider's set path, measured by scaling a 500 MB prefix) nor rewrites the shared
file another session may be using.

WHY THIS IS EXACT. Under the shipped exact-tie union (select_references DEFAULT_KNOBS,
select_all=True, window 0.0) the gene cache enters selection ONLY through
gene_count_fn(genome_id) -- the P3 species-dedup tie-break (select_references.py
_gc_tiebreak) and est_genes / gene_set_empty of selected members. The gene_provider itself
is never called on that path (it is used only by the legacy reducer). gene_count_fn is
queried only for the genomes in each ASV's exact-tie pool after the reliability gate and
genome_id dedup -- i.e. the members a provider-free audit marks `selected` or
`species_dedup`. That pool does not depend on gene counts (P3 changes which member of a
species is the representative, never the pool). So a cache restricted to that "tie set",
with each genome's entry copied verbatim, returns the same count (or the same None for a
genome the shared cache lacks) for every query the build makes, and the selection is
identical to one made against the full shared cache. build_d100.py --tieset re-checks this
at run time: it counts gene_count_fn queries outside the tie set and aborts if any occur.

    python deployment_d100/tieset_gene_cache.py \
        --hits  <d100 hits dir>/asv_top20_alignment_hits.json \
        --source-cache bvbrc_cache/genome_gene_families.json \
        --out   <d100 hits dir>/gene_families_tieset.json
    # writes OUT and OUT.tieset.json (the tie-set genome ids + source-cache identity + the
    # lineage repair's report)

Then prefetch_gene_families.py --cache OUT fetches the selected genomes the shared cache
lacked (exactly what it would have fetched into the shared cache).

RETIRED NCBI TAXON IDS (the merged.dmp fix, 2026-12-28). The build selects from hits whose stored
lineages were repaired in memory (build_synthetic_genomes.repair_hit_lineages ->
ncbi_taxdump.LineageRepair: a hit under a taxon id NCBI retired, stored with an empty lineage, gets
its current id's lineage; the species-dedup key then maps retired ids through the same merged.dmp).
main() runs the same repair on the hits right after reading them, before tie_set(), so the tie set
is computed from the lineages the build selects from, and writes the repair's report into
OUT.tieset.json as `lineage_repair`. Under the shipped exact-tie union the pool (and so the tie
set) does not depend on lineages; the repair changes which pool member represents a species. The
dump is ncbi_taxdump.taxdump_paths() of this script's tree (PRGR_TAXDUMP_DIR when set, else the
tree's root, which d100_pipeline.sh's taxdump_guard fills, else the live prFBA tree), the dump the
build's repair reads; no dump, or one without merged.dmp, stops the run before the hits are read
and before anything is written. taxopy (several GB) is loaded only if a hit needs a repair, and
released before the source cache is streamed. tie_set() itself repairs nothing (its other caller,
compare_d20_d100.py, passes hits as stored).

Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time

# this script's own tree, so a git worktree runs its own code (as build_d100.py does); in the
# live tree this is /home/freiburger/Documents/prFBA, as before
PRFBA = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))
sys.path.insert(0, PRFBA)
import ncbi_taxdump as NT  # noqa: E402
import select_references as S  # noqa: E402

_ENTRY = re.compile(rb'"([^"]+)": \[([^\]]*)\]')


def tie_set(hits, knobs=None):
    """Genome ids gene_count_fn can be asked about under the exact-tie union."""
    audit, summary = S.build_audit(hits, knobs=knobs)
    ids = set()
    for r in audit.values():
        for d in r["decisions"]:
            if d["disposition"] == "selected" or d["stage"] == "species_dedup":
                ids.add(str(d["genome_id"]))
    return ids, summary


def stream_extract(path, want, chunk=256 << 20):
    """Copy the entries for `want` out of a single-line {gid: [..], ..} JSON, streaming."""
    out, n_seen = {}, 0
    carry = b""
    with open(path, "rb") as f:
        if f.read(1) != b"{":
            raise SystemExit(f"[abort] {path}: not a JSON object")
        while True:
            buf = f.read(chunk)
            data = carry + buf
            last = 0
            for m in _ENTRY.finditer(data):
                n_seen += 1
                gid = m.group(1).decode()
                if gid in want:
                    out.update(json.loads(b"{" + m.group(0) + b"}"))
                last = m.end()
            carry = data[last:]
            if not buf:
                break
    if carry.strip() not in (b"}", b""):
        raise SystemExit(f"[abort] {path}: {len(carry)} trailing bytes did not parse as entries")
    return out, n_seen


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hits", required=True)
    ap.add_argument("--source-cache", default="/home/freiburger/Documents/prFBA/bvbrc_cache/genome_gene_families.json")
    ap.add_argument("--out", required=True)
    ap.add_argument("--force", action="store_true", help="overwrite --out if it exists")
    args = ap.parse_args()
    if os.path.exists(args.out) and not args.force:
        sys.exit(f"[abort] {args.out} exists (a prefetch may already have added to it); "
                 f"pass --force to rebuild it from the source cache")
    try:                      # the dump of the lineage repair: refuse now, before the hits are read
        taxdump = NT.taxdump_paths()
    except (NT.TaxdumpNotFound, NT.MergedDmpMissing) as exc:
        sys.exit(f"[abort] the hit lineages of {os.path.abspath(args.hits)} cannot be checked for "
                 f"retired NCBI taxon ids: {str(exc).rstrip('.')}. Nothing was written.")
    t0 = time.perf_counter()
    hits = json.load(open(args.hits))
    # the build's lineage repair (retired taxon ids), so the tie set is computed from the
    # lineages the build selects from; the species-dedup key reads the same merged.dmp
    rep = NT.LineageRepair(paths=taxdump)
    hits = rep.repair(hits)
    S._dedup_merged_from(taxdump[2])
    lineage_repair = rep.report()
    loaded = bool(rep.retired_taxids)             # a repair was needed: taxopy was loaded
    del rep
    if loaded:
        NT.release_taxdb()                        # its several GB, before the cache is streamed
    want, summary = tie_set(hits)
    del hits
    print(f"[tieset] {len(want)} genomes in the exact-tie pools of {summary['n_asvs']} ASVs "
          f"(abstain={summary['abstained']}) ({time.perf_counter()-t0:.0f}s)", flush=True)
    st = os.stat(args.source_cache)
    t1 = time.perf_counter()
    sub, n_seen = stream_extract(args.source_cache, want)
    print(f"[tieset] streamed {n_seen} entries ({st.st_size/1e9:.2f} GB) from {args.source_cache}: "
          f"{len(sub)}/{len(want)} tie-set genomes present ({time.perf_counter()-t1:.0f}s)", flush=True)
    tmp = args.out + ".tmp"
    with open(tmp, "w") as f:
        json.dump(sub, f)
    os.replace(tmp, args.out)
    side = {"hits": os.path.abspath(args.hits), "source_cache": os.path.abspath(args.source_cache),
            "source_cache_size": st.st_size, "source_cache_mtime": st.st_mtime,
            "source_cache_entries": n_seen, "n_tieset": len(want),
            "n_present_in_source": len(sub), "tieset": sorted(want),
            "lineage_repair": lineage_repair}
    with open(args.out + ".tieset.json", "w") as f:
        json.dump(side, f)
    print(f"[tieset] wrote {args.out} ({os.path.getsize(args.out)/1e6:.1f} MB) + .tieset.json "
          f"({time.perf_counter()-t0:.0f}s total)", flush=True)


if __name__ == "__main__":
    main()
