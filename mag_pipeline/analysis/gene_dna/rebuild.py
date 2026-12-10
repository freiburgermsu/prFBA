"""Gene DNA for the MAG genomes: rebuild each built MAG genome with gene_seqs.patch into a new directory and accept
it only under README.md's pre-declared checks (written before any rebuild output).

  rebuild.py normcheck            check 2's normalizer on the taxfold session's 2,234 _c before/after pairs
                                  (read-only)
  rebuild.py run <sample> [...]   rebuild the run's built MAG genomes into OUT/<sample>/ and check them

Reads final/manifest.json, the building iteration's selection.json, the shared genome cache (through a private
directory of symlinks, never written) and the store. Writes only under OUT.
"""
import collections, contextlib, copy, glob, gzip, hashlib, json, os, sys, time

sys.path.insert(0, "/home/freiburger/Documents/prFBA")
from mag_pipeline import common as C, gene_seqs as G, synth as SY  # noqa: E402

ROOT = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all"
STORE = "/mnt/hot/mag_gene_seqs"
OUT = "/mnt/hot/mag_genomes_dna"
HERE = os.path.dirname(os.path.abspath(__file__))
PEER = "/mnt/hot/prfba_taxfold_runs/_cluster_pgenome"
FEATURE_LISTS = ("features", "cdss", "mrnas", "non_coding_features")
SEQ_FIELDS = ("dna_sequence", "dna_sequence_length", "protein_translation", "protein_translation_length", "md5",
              "protein_md5")
GENOME_FIELDS = ("contig_lengths", "dna_size", "md5")
MIN_DNA_SHARE = 0.95


def _md5(s):
    return hashlib.md5(s.encode()).hexdigest()


def normalized(new, old):
    """new with README check 2's fields set to old's values; None when the structure differs (lists of other
    lengths, a location of another shape)."""
    out = copy.deepcopy(new)
    for k in GENOME_FIELDS:
        if k in old:
            out[k] = copy.deepcopy(old[k])
        else:
            out.pop(k, None)
    for lst in FEATURE_LISTS:
        a, b = old.get(lst), out.get(lst)
        if a is None or b is None:
            continue
        if len(a) != len(b):
            return None
        for fa, fb in zip(a, b):
            for k in SEQ_FIELDS:
                if k in fa:
                    fb[k] = fa[k]
                else:
                    fb.pop(k, None)
            la, lb = fa.get("location"), fb.get("location")
            if la is not None and lb is not None:
                if len(la) != len(lb) or any(len(x) != len(y) for x, y in zip(la, lb)):
                    return None
                for x, y in zip(la, lb):
                    y[3] = x[3]
    return out


def first_diff(a, b, path=""):
    """A short description of the first difference between two JSON values."""
    if type(a) is not type(b):
        return f"{path}: type {type(a).__name__} vs {type(b).__name__}"
    if isinstance(a, dict):
        if set(a) != set(b):
            return f"{path}: keys -{sorted(set(a) - set(b))[:5]} +{sorted(set(b) - set(a))[:5]}"
        for k in a:
            d = first_diff(a[k], b[k], f"{path}.{k}")
            if d:
                return d
        return None
    if isinstance(a, list):
        if len(a) != len(b):
            return f"{path}: length {len(a)} vs {len(b)}"
        for i, (x, y) in enumerate(zip(a, b)):
            d = first_diff(x, y, f"{path}[{i}]")
            if d:
                return d
        return None
    return None if a == b else f"{path}: {str(a)[:60]!r} vs {str(b)[:60]!r}"


def check_equal(new, old):
    """(ok, reason) for README check 2."""
    n = normalized(new, old)
    if n is None:
        return False, "structure differs (feature list or location shape)"
    if n == old:
        return True, None
    return False, first_diff(old, n)


def seq_counts(obj):
    f = obj.get("features") or []
    return dict(features=len(f), dna=sum(1 for x in f if x.get("dna_sequence")),
                protein=sum(1 for x in f if x.get("protein_translation")),
                cdss=len(obj.get("cdss") or []), bytes=None)


# ------------------------------------------------------------------------------------------------- normcheck
def cmd_normcheck():
    a_dir = f"{PEER}/pilot_R2A_B_H2O_v2_nonpoolfold"
    b_dir = f"{PEER}/pilot_R2A_B_H2O_v2_nonpoolfold_dna"
    res = collections.Counter()
    bad = []
    for sub in ("genome_objects", ""):
        names = sorted(os.path.basename(p) for p in glob.glob(os.path.join(a_dir, sub, "*__cpg.*.json")))
        for nm in names:
            pa, pb = os.path.join(a_dir, sub, nm), os.path.join(b_dir, sub, nm)
            if not os.path.exists(pb):
                res[f"{sub or 'top'}:missing_after"] += 1
                continue
            old, new = json.load(open(pa)), json.load(open(pb))
            ok, why = check_equal(new, old)
            res[f"{sub or 'top'}:{'ok' if ok else 'rejected'}"] += 1
            if not ok and len(bad) < 20:
                bad.append({"file": os.path.join(sub, nm), "why": why})
    out = {"written": C.now_ct(), "pairs": dict(res), "rejected_examples": bad}
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    C.write_json(os.path.join(HERE, "results", "normcheck.json"), out)
    print(json.dumps(out, indent=1))


# ------------------------------------------------------------------------------------------------- run
def _cache_state(d):
    st = {}
    with os.scandir(d) as it:
        for e in it:
            try:
                st[e.name] = e.stat(follow_symlinks=False).st_mtime_ns
            except FileNotFoundError:
                pass
    return st


def _patric_seqs(gids):
    out = {}
    for g in gids:
        with gzip.open(G.store_path(STORE, g), "rt") as fh:
            out[g] = json.load(fh)["seqs"]
    return out


def check_sequences(obj, sources, seqs):
    """README check 3: (n_checked, problems)."""
    probs, n = [], 0
    for lst in ("features", "cdss"):
        for f in obj.get(lst) or []:
            dna, prot = f.get("dna_sequence") or "", f.get("protein_translation") or ""
            if not dna and not prot:
                continue
            n += 1
            pid = G.patric_id(f)
            # the source is whichever selected source's store entry holds this PATRIC id (ids are not all
            # fig|<gid>.peg.<n>: e.g. fig|117209.4.pegsc.1)
            want = next((seqs[g][pid] for g in sorted(sources) if pid in (seqs.get(g) or {})), None)
            if want is None:
                probs.append(f"{f.get('id')}: PATRIC id {pid} not in a source's store entry")
            elif [dna, prot] != [want[0], want[1]]:
                probs.append(f"{f.get('id')}: sequence differs from the store's {pid}")
            if f.get("md5") != _md5(dna):
                probs.append(f"{f.get('id')}: md5 is not the DNA's")
            if any(loc[3] != len(dna) for loc in f.get("location") or []):
                probs.append(f"{f.get('id')}: location length is not the DNA length")
            if len(probs) >= 20:
                return n, probs
    return n, probs


def cmd_run(samples):
    import build_synthetic_genomes as BSG
    for S in samples:
        R = f"{ROOT}/{S}.combined_031"
        man = C.read_json(f"{R}/final/manifest.json")
        built = {m: e for m, e in man.items() if m != "_meta" and e.get("status") == "built"}
        od = os.path.join(OUT, S)
        if os.path.exists(os.path.join(od, "manifest.json")):
            print(f"{S}: {od}/manifest.json exists; skipped")
            continue
        links = os.path.join(od, ".source_links")
        for d in ("genome_objects", "taxonomies", "provenance", ".source_links"):
            os.makedirs(os.path.join(od, d), exist_ok=True)
        # inputs, checked before anything is built
        plan, need = {}, set()
        sel_cache = {}
        for m, e in sorted(built.items()):
            it = os.path.dirname(os.path.dirname(os.path.dirname(e["genome_object_path"])))   # iter<k>
            if it not in sel_cache:
                sel_cache[it] = C.read_json(os.path.join(it, "selection.json"))
            rec = sel_cache[it][m]
            lost = set((e.get("fetch_errors") or {}).keys())
            keep = [s for s in rec["selected"] if str(s["genome_id"]) not in lost]
            plan[m] = (rec, keep, it)
            need |= {str(s["genome_id"]) for s in keep}
        no_cache = sorted(g for g in need if not os.path.exists(os.path.join(C.GENOME_CACHE, f"{g}.json")))
        no_store = sorted(g for g in need if not os.path.exists(G.store_path(STORE, g)))
        if no_cache or no_store:
            raise SystemExit(f"{S}: sources without a cache file {no_cache[:5]} ({len(no_cache)}) or a store "
                             f"entry {no_store[:5]} ({len(no_store)}); nothing built")
        for g in sorted(need):
            dst = os.path.join(links, f"{g}.json")
            if not os.path.lexists(dst):
                os.symlink(os.path.join(C.GENOME_CACHE, f"{g}.json"), dst)
        cache_before = _cache_state(C.GENOME_CACHE)
        seqs = _patric_seqs(need)
        entries, t0 = {}, time.time()
        orig_digests = {}
        with SY._cwd(od):
            BSG._patch_taxonomy_viz()
            for m in sorted(plan):
                rec, keep, it = plan[m]
                if not orig_digests.get(it):
                    p = os.path.join(it, "synth", "pfunc", "source_digests.json")
                    orig_digests[it] = C.read_json(p) if os.path.exists(p) else None
                src_counts, dig = {}, {}
                with G.patch(STORE, src_counts):
                    e = BSG.build_for_asv(m, dict(rec, selected=keep), genome_cache_dir=links, builder="fast",
                                          pfunc=None, digests=dig)
                orig = built[m]
                chk = {}
                chk["same_sources"] = [str(x) for x in e.get("genomes") or []] == [str(x) for x in orig["genomes"]]
                od_ = orig_digests.get(it)
                od_map = od_ if isinstance(od_, dict) else None          # {gid: digest}
                chk["digests"] = ("not recorded" if not od_map else
                                  bool(dig) and all(g in od_map and str(od_map[g]) == str(dig[g]) for g in dig))
                chk["digests_compared"] = len(dig)
                chk["in_store"] = all(n["in_store"] for n in src_counts.values()) and bool(src_counts)
                files = {"genome": (os.path.join(od, e.get("genome_file") or f"{m}.json"), orig["genome_path"]),
                         "genome_object": (os.path.join(od, "genome_objects", f"{m}.json"),
                                           orig["genome_object_path"])}
                eq, why = {}, {}
                n_chk, probs = 0, ["genome object not built"]
                sc = dict(features=0, dna=0, protein=0, cdss=0, bytes=0, bytes_before=0)
                for k, (pn, po) in files.items():
                    if e.get("status") != "built" or not os.path.exists(pn):
                        eq[k], why[k] = False, "not built"
                        continue
                    new, old = json.load(open(pn)), json.load(open(po))
                    eq[k], why[k] = check_equal(new, old)
                    if k == "genome_object":
                        n_chk, probs = check_sequences(new, {str(s["genome_id"]) for s in keep}, seqs)
                        sc = seq_counts(new)
                        sc["bytes"], sc["bytes_before"] = os.path.getsize(pn), os.path.getsize(po)
                chk["equal"] = eq
                chk["sequences_checked"], chk["sequence_problems"] = n_chk, probs
                ok = (chk["same_sources"] and chk["digests"] in (True, "not recorded") and chk["in_store"]
                      and all(eq.values()) and not probs)
                share = sc["dna"] / max(sc["features"], 1)
                entries[m] = {"status": "accepted" if ok else "rejected", "checks": chk,
                              "why": {k: v for k, v in why.items() if v}, "counts": sc,
                              "dna_share": round(share, 4), "review_low_dna": share < MIN_DNA_SHARE,
                              "sources": src_counts, "original": {k: orig[k] for k in
                                                                  ("genome_path", "genome_object_path")},
                              "genome_path": files["genome"][0], "genome_object_path": files["genome_object"][0]}
                print(m, entries[m]["status"], f"dna {sc['dna']}/{sc['features']}", flush=True)
        cache_after = _cache_state(C.GENOME_CACHE)
        cache_ok = all(cache_after.get(k) == v for k, v in cache_before.items())
        tally = collections.Counter(v["status"] for v in entries.values())
        meta = {"written": C.now_ct(), "sample": S, "store": STORE, "seconds": round(time.time() - t0, 1),
                "readme": os.path.join(HERE, "README.md"), "code": C.code_provenance(),
                "genome_cache_unchanged": cache_ok, "genome_cache_new_files": len(set(cache_after) - set(cache_before)),
                "tally": dict(tally), "low_dna": sorted(m for m, v in entries.items() if v["review_low_dna"]),
                "bytes": sum(v["counts"]["bytes"] for v in entries.values()),
                "bytes_before": sum(v["counts"]["bytes_before"] for v in entries.values())}
        C.write_json(os.path.join(od, "manifest.json"), {"_meta": meta, **entries})
        print(json.dumps({k: meta[k] for k in ("tally", "genome_cache_unchanged", "genome_cache_new_files",
                                                "low_dna", "bytes", "bytes_before", "seconds")}, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "normcheck":
        cmd_normcheck()
    elif sys.argv[1] == "run":
        cmd_run(sys.argv[2:])
