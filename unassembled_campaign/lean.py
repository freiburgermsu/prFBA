#!/usr/bin/env python3
"""Lean per-sample storage for the unassembled-read cascade (user decision 2026-12-02, 11:10 PM CST).

Kept per sample: every call (per tier and final), the candidate alignments that align >= 50 columns plus
each mate's best candidate (identity = matches / columns is not stored), and bit masks that map every
tier back to the raw reads. Not kept: FASTQs of unresolved reads (tier 3 re-reads them from the raw reads:
local for salterns and GROW, ENA for wetlands).

Masks (np.packbits, big bit order; unpack and cut to the stated length):
  <S>.unassembled.mask.npy        over the raw pairs: 1 = unassembled (the cascade's input, in order)
  <S>.<tier>.unresolved.mask.npy  over the cascade input: 1 = passed on by that tier
  <S>.tier3_input.mask.npy        over the raw pairs: 1 = no leaf call in any tier (tier 3's input)

finalize(D, S, raw_r1=None): run after the cascade. New runs (pass 0 wrote the unassembled mask, mappings
were pruned as they were written) only convert ordinals to masks and delete FASTQs. Older runs are also
pruned here and their unassembled mask is rebuilt by walking the raw read ids (raw_r1 needed).

usage: lean.py --samples TSV --out DIR [--only S1,S2]   (post hoc, for finished samples)
"""
import argparse, glob, json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MIN_COLUMNS = 50


def _save_mask(path, flags):
    np.save(path + ".tmp.npy", np.packbits(flags))
    os.replace(path + ".tmp.npy", path)


def load_mask(path, n):
    return np.unpackbits(np.load(path))[:n].astype(bool)


def prune_parquet(path, min_columns=MIN_COLUMNS):
    """Rewrite a full mappings parquet as a lean one (rows of one GPU batch are pruned together; a batch
    is a run of row groups whose read ordinals do not start past the run's maximum)."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    from mag_read_lca import lean_keep_mask
    meta_p = path.replace(".parquet", "") + ".meta.json"
    meta = json.load(open(meta_p)) if os.path.exists(meta_p) else {}
    if meta.get("stored", "").startswith("candidates aligning"):
        return None
    f = pq.ParquetFile(path)
    tmp = path + ".lean.tmp"
    w, rows_in, rows_out, acc, hi = None, 0, 0, [], -1

    def flush(tabs):
        nonlocal w, rows_out
        if not tabs:
            return
        t = pa.concat_tables(tabs)
        keep = lean_keep_mask(t["read_ordinal"].to_numpy(), t["mate"].to_numpy(), t["score"].to_numpy(),
                              t["columns"].to_numpy(), min_columns)
        t = t.filter(pa.array(keep))
        if "identity" in t.column_names:
            t = t.drop(["identity"])
        if w is None:
            w = pq.ParquetWriter(tmp, t.schema, compression="zstd")
        w.write_table(t)
        rows_out += t.num_rows

    for g in range(f.metadata.num_row_groups):
        t = f.read_row_group(g)
        rows_in += t.num_rows
        ro = t["read_ordinal"].to_numpy()
        if ro.size and acc and ro.min() > hi:
            flush(acc)
            acc, hi = [], -1
        acc.append(t)
        if ro.size:
            hi = max(hi, int(ro.max()))
    flush(acc)
    if w is not None:
        w.close()
        os.replace(tmp, path)
    if meta:
        meta["columns"] = [c for c in meta.get("columns", []) if c != "identity"]
        meta["stored"] = (f"candidates aligning >= {min_columns} columns, plus each mate's best candidate (highest "
                          "score, then most columns); identity = matches / columns (pruned post hoc)")
        meta["rows_scored"] = rows_in
        json.dump(meta, open(meta_p, "w"))
    return rows_in, rows_out


def _raw_ids(r1):
    from gpusw.seedmap import FastqReader, _strip_mate
    rd = FastqReader(r1)
    try:
        while True:
            ids = rd.take(500_000)[0]
            if not len(ids):
                return
            yield [x.split()[0] for x in _strip_mate(list(ids))]
    finally:
        rd.close()


def unassembled_mask_by_ids(final_ids, r1):
    """Raw-pair mask of the cascade input (an ordered subsequence of the raw reads), by read id."""
    flags, j, n = [], 0, len(final_ids)
    for ids in _raw_ids(r1):
        f = np.zeros(len(ids), bool)
        for i, x in enumerate(ids):
            if j < n and x == final_ids[j]:
                f[i] = True
                j += 1
        flags.append(f)
    if j != n:
        raise RuntimeError(f"only {j}/{n} cascade reads found in order in {r1}")
    return np.concatenate(flags)


def finalize(D, S, raw_r1=None, min_columns=MIN_COLUMNS):
    import pyarrow.parquet as pq
    pre = os.path.join(D, S)
    info = dict(policy=f"lean: candidates >= {min_columns} columns + each mate's best; no unresolved FASTQs",
                when=time.strftime("%Y-%m-%d %H:%M:%S %Z"), pruned={})
    for p in sorted(glob.glob(pre + ".*mappings.parquet")):
        r = prune_parquet(p, min_columns)
        if r:
            info["pruned"][os.path.basename(p)] = dict(rows_in=r[0], rows_out=r[1])
    fin = pq.read_table(pre + ".final.parquet", columns=["original_ordinal", "read_id", "depth"])
    N = fin.num_rows
    assert np.array_equal(fin["original_ordinal"].to_numpy(), np.arange(N))
    u = json.load(open(pre + ".unassembled.json"))
    n_raw = int(u["pairs"])
    um = pre + ".unassembled.mask.npy"
    if os.path.exists(um):
        unas = load_mask(um, n_raw)
    else:
        if not raw_r1:
            raise RuntimeError(f"{S}: no unassembled mask and no raw reads to rebuild it")
        unas = unassembled_mask_by_ids(fin["read_id"].to_pylist(), raw_r1)
        assert unas.size == n_raw, (unas.size, n_raw)
        _save_mask(um, unas)
        info["unassembled_mask"] = "rebuilt from raw read ids"
    assert int(unas.sum()) == N, (int(unas.sum()), N)
    for on in sorted(glob.glob(pre + ".*.unresolved.ordinals.npy")):
        o = np.load(on)
        f = np.zeros(N, bool)
        f[o] = True
        _save_mask(on.replace(".ordinals.npy", ".mask.npy"), f)
        os.remove(on)
    passed = fin["depth"].to_numpy() < 7                 # no leaf call in any tier
    t3 = np.zeros(n_raw, bool)
    t3[np.flatnonzero(unas)[passed]] = True
    _save_mask(pre + ".tier3_input.mask.npy", t3)
    removed = 0
    for fq in glob.glob(pre + ".*unresolved_[12].fq.gz") + glob.glob(pre + ".unassembled_[12].fq.gz"):
        removed += os.path.getsize(fq)
        os.remove(fq)
    info.update(raw_pairs=n_raw, cascade_pairs=N, tier3_pairs=int(t3.sum()), fastq_bytes_removed=removed)
    json.dump(info, open(pre + ".lean.json", "w"), indent=1)
    return info


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    only = set(x for x in a.only.split(",") if x)
    for S, r1, *_ in [l.rstrip("\n").split("\t") for l in open(a.samples)][1:]:
        D = os.path.join(a.out, S)
        if (only and S not in only) or not os.path.exists(os.path.join(D, f"{S}.manifest.json")):
            continue
        if os.path.exists(os.path.join(D, f"{S}.lean.json")) or os.path.isdir(os.path.join(D, ".lock")):
            continue
        t = time.time()
        print(S, finalize(D, S, raw_r1=r1), f"{time.time() - t:.0f} s", flush=True)
