"""Gene sequences (DNA and protein) for the source genomes of probabilistic genomes, so a built
probabilistic genome carries its genes' DNA (Andrew, 2026-12-08: "have the genomes carry their gene
DNA, so that the probabilistic genomes are actual genomes too").

The genome caches hold fast-built source genomes: BV-BRC PATRIC CDS functions and aliases, no
sequences. This module adds the sequences without changing anything else:

  fetch   per source genome, every PATRIC CDS row (prefetch_gene_families.fetch_patric_cds_rows,
          which never returns a partial set) with its na/aa sequence md5s, then the sequences from
          BV-BRC feature_sequence by md5 (POST, batches of BATCH). Every returned sequence must
          hash to the md5 it was asked for. Stored as <store>/<gid>.json.gz =
          {"gid", "created", "n_rows", "seqs": {patric_id: [DNA (upper case), protein]}};
          a genome whose fetch fails is not stored (rerun fetches it again).
  attach  fill dna_sequence / protein_translation (+ lengths) of a source genome dict's features
          from the store, by PATRIC_id alias. The feature list, functions and aliases are not
          touched, so the merge's gene set and k/n probabilities are unchanged; the merge
          (bvbrc_to_kbase_genome.create_synthetic_genome) copies each function's sequence from
          the first source genome (selection order) that carries the function.
  patch   context manager: build_synthetic_genomes.build_genome attaches from the store while
          active (the builders load sources through it).

The stores are private build inputs: nothing here writes the shared genome caches.

  python -m mag_pipeline.gene_seqs fetch --gids-file F --store DIR [--workers 6]
"""
import argparse
import concurrent.futures as cf
import contextlib
import gzip
import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.request

from . import common as C

STAGE = "gene_seqs"
BATCH = 2500
API = "https://www.bv-brc.org/api/feature_sequence/"
FIELDS = ["patric_id", "na_sequence_md5", "aa_sequence_md5"]


def _md5(s):
    return hashlib.md5(s.encode()).hexdigest()


def _post(md5s, timeout=180, retries=4):
    import prefetch_gene_families as PF
    body = (f"in(md5,({','.join(md5s)}))&select(md5,sequence_type,sequence)"
            f"&limit({len(md5s) + 10})").encode()
    last = None
    for attempt in range(retries):
        try:
            rq = urllib.request.Request(API, data=body, method="POST", headers={
                "User-Agent": PF.USER_AGENT, "Accept": "application/json",
                "Content-Type": "application/rqlquery+x-www-form-urlencoded"})
            with urllib.request.urlopen(rq, timeout=timeout) as r:
                return json.load(r)
        except Exception as exc:
            last = exc
            if isinstance(exc, urllib.error.HTTPError):
                exc.close()
            time.sleep(2.0 * (attempt + 1))
    raise last


def fetch_genome(gid):
    """{patric_id: [DNA, protein]} for every PATRIC CDS of gid, plus counts. Raises when a
    batch fails or a sequence does not hash to its md5."""
    import prefetch_gene_families as PF
    rows = PF.fetch_patric_cds_rows(str(gid), FIELDS)
    want = sorted({r[k] for r in rows for k in ("na_sequence_md5", "aa_sequence_md5") if r.get(k)})
    got = {}
    for i in range(0, len(want), BATCH):
        for d in _post(want[i:i + BATCH]):
            m, s = d.get("md5"), d.get("sequence") or ""
            if m and s:
                got[m] = s
    bad = [m for m, s in got.items() if _md5(s) != m]
    if bad:
        raise ValueError(f"{len(bad)} sequences do not match their md5 (e.g. {bad[0]})")
    seqs, n_dna, n_prot = {}, 0, 0
    for r in rows:
        pid = r.get("patric_id")
        if not pid:
            continue
        dna = got.get(r.get("na_sequence_md5") or "", "")
        prot = got.get(r.get("aa_sequence_md5") or "", "")
        n_dna += bool(dna)
        n_prot += bool(prot)
        seqs[pid] = [dna.upper(), prot]
    return seqs, dict(n_rows=len(rows), n_md5=len(want), n_got=len(got), n_dna=n_dna,
                      n_protein=n_prot)


def store_path(store, gid):
    return os.path.join(store, f"{gid}.json.gz")


def fetch_one(gid, store):
    p = store_path(store, gid)
    if os.path.exists(p):
        return dict(gid=gid, status="exists")
    t0 = time.time()
    try:
        seqs, n = fetch_genome(gid)
        tmp = f"{p}.tmp.{os.getpid()}"
        with gzip.open(tmp, "wt") as fh:
            json.dump({"gid": gid, "created": C.now_ct(), **n, "seqs": seqs}, fh)
        os.replace(tmp, p)
        return dict(gid=gid, status="fetched", seconds=round(time.time() - t0, 1), **n)
    except Exception as exc:
        return dict(gid=gid, status="error", seconds=round(time.time() - t0, 1),
                    error=f"{type(exc).__name__}: {str(exc)[:300]}")


_CACHE = {}


def load(store, gid):
    key = (store, str(gid))
    if key not in _CACHE:
        p = store_path(store, gid)
        if not os.path.exists(p):
            _CACHE[key] = None
        else:
            with gzip.open(p, "rt") as fh:
                _CACHE[key] = json.load(fh)["seqs"]
        if len(_CACHE) > 64:                      # builds read a few genomes at a time
            _CACHE.pop(next(iter(_CACHE)))
    return _CACHE[key]


def patric_id(feature):
    for a in feature.get("aliases") or []:
        if len(a) >= 2 and a[0] == "PATRIC_id":
            return a[1]
    return None


def attach(genome, store, gid=None):
    """Fill the features' sequences in place from the store; returns counts. A genome missing
    from the store, or a feature without a stored sequence, keeps its empty sequence."""
    gid = str(gid or genome.get("id"))
    seqs = load(store, gid)
    n = dict(features=len(genome.get("features", [])), dna=0, protein=0, in_store=seqs is not None)
    if seqs is None:
        return n
    for f in genome.get("features", []):
        dna, prot = seqs.get(patric_id(f) or "", ("", ""))
        if dna:
            f["dna_sequence"], f["dna_sequence_length"] = dna, len(dna)
            n["dna"] += 1
        if prot:
            f["protein_translation"], f["protein_translation_length"] = prot, len(prot)
            n["protein"] += 1
    return n


@contextlib.contextmanager
def patch(store, record=None):
    """While active, build_synthetic_genomes.build_genome returns source genomes with their
    sequences attached; record (a dict) receives {gid: attach counts}."""
    import build_synthetic_genomes as BSG
    orig = BSG.build_genome

    def build_genome(gid, cache_dir, builder):
        g = orig(gid, cache_dir, builder)
        n = attach(g, store, gid)
        if record is not None:
            record[str(gid)] = n
        return g
    BSG.build_genome = build_genome
    try:
        yield
    finally:
        BSG.build_genome = orig


def ensure(store, gids, *, workers=6):
    """Fetch every gid not yet in the store (one retry for a failure; a BV-BRC hiccup); returns
    {gid: error} of those still missing. Each attempt is one line of <store>/fetch_log.jsonl."""
    os.makedirs(store, exist_ok=True)
    todo = sorted({str(g) for g in gids if not os.path.exists(store_path(store, g))})
    errors = {}
    for attempt in (1, 2):
        if not todo:
            break
        with open(os.path.join(store, "fetch_log.jsonl"), "a") as lf, \
                cf.ThreadPoolExecutor(max_workers=workers) as ex:
            for r in ex.map(lambda g: fetch_one(g, store), todo):
                r.update(t=C.now_ct(), attempt=attempt)
                lf.write(json.dumps(r) + "\n")
                if r["status"] == "error":
                    errors[r["gid"]] = r["error"]
                else:
                    errors.pop(r["gid"], None)
        todo = sorted(errors)
    if errors:
        C.log(f"gene DNA: {len(errors)} source genome(s) not fetched after a retry "
              f"({', '.join(sorted(errors)[:5])}); their genes stay without DNA", STAGE)
    return errors


def object_coverage(path):
    """{features, dna, protein} counts of a built genome object (features and cdss with a
    non-empty sequence); None when the file is absent."""
    if not path or not os.path.isfile(path):
        return None
    with C.open_text(path) as fh:
        g = json.load(fh)
    feats = list(g.get("features") or [])
    return dict(features=len(feats), dna=sum(1 for f in feats if f.get("dna_sequence")),
                protein=sum(1 for f in feats if f.get("protein_translation")))


def entry_summary(store, record, object_path):
    """The manifest entry's gene_dna field: the store, per-source attach counts and the built
    object's coverage; missing_sources lists the sources the store did not hold."""
    return dict(store=store, sources=record,
                missing_sources=sorted(g for g, n in record.items() if not n.get("in_store")),
                coverage=object_coverage(object_path))


def resolve_rebuilt(sample, mag, genome_object_path, root=None):
    """(genome_path, genome_object_path) of the verified DNA version of a genome built before
    gene DNA (analysis/gene_dna: <root>/<sample>/manifest.json), or None. Only an 'accepted'
    entry whose original object path is the one asked for (the final/ entry it was rebuilt
    from) resolves, so a genome rebuilt since then is never swapped for a stale copy."""
    root = root or C.GENE_DNA_REBUILDS
    p = os.path.join(root, sample, "manifest.json") if root and sample else None
    if not p or not os.path.isfile(p):
        return None
    man = _REBUILT.get(p)
    if man is None:
        man = _REBUILT[p] = C.read_json(p)
    e = man.get(mag) or {}
    if e.get("status") != "accepted" or not genome_object_path:
        return None
    orig = (e.get("original") or {}).get("genome_object_path")
    if not orig or os.path.realpath(orig) != os.path.realpath(genome_object_path):
        return None
    if not (os.path.isfile(e.get("genome_path") or "") and
            os.path.isfile(e.get("genome_object_path") or "")):
        return None
    return e["genome_path"], e["genome_object_path"]


_REBUILT = {}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fetch")
    f.add_argument("--gids-file", required=True)
    f.add_argument("--store", required=True)
    f.add_argument("--workers", type=int, default=6)
    a = ap.parse_args(argv)
    os.makedirs(a.store, exist_ok=True)
    gids = [l.strip() for l in open(a.gids_file) if l.strip()]
    log = os.path.join(a.store, "fetch_log.jsonl")
    done = 0
    with open(log, "a") as lf, cf.ThreadPoolExecutor(max_workers=a.workers) as ex:
        for r in ex.map(lambda g: fetch_one(g, a.store), gids):
            done += 1
            r["t"] = C.now_ct()
            lf.write(json.dumps(r) + "\n")
            lf.flush()
            print(done, len(gids), r["gid"], r["status"], r.get("n_rows", ""), r.get("n_dna", ""),
                  flush=True)


if __name__ == "__main__":
    sys.exit(main())
