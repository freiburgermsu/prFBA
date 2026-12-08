"""For each salterns combined_031 run: LOW_IDENTITY pairs called to a MAG (read_assignments.parquet), split by the
raw GPU call's best_genome kind (genomes.tsv: 'mag' = a MAG's own contigs, 'ref' = a reference) and whether that
reference's group is the called MAG (its own reference, i.e. its probabilistic genome's DNA). Read-only."""
import csv, glob, os, sys, concurrent.futures as cf
import numpy as np, pyarrow as pa, pyarrow.compute as pc, pyarrow.csv as pv, pyarrow.parquet as pq
ROOT = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all"
COLS = ["status","read_id","taxid","best_AS","best_identity","block","q_cov","read_len","exp_identity","n_tied",
        "tied_genomes","lca_taxid","tier","reason","best_genome","second_genome","second_AS","second_identity",
        "node_name","node_rank"]
def raw_path(s):
    for p in (f"/mnt/hot/magp_reads_gpu_fm/work/{s}/out/reads_all.reads.tsv.gz",
              f"/mnt/hot/magp_reads_gpu_poplar/work/{s}/reads_all.reads.tsv.gz"):
        if os.path.exists(p):
            return p
def one(s):
    run = f"{ROOT}/{s}.combined_031"
    raw = raw_path(s)
    if raw is None:
        return s, None
    gk = {r["genome"]: (r["kind"], r["group"]) for r in csv.DictReader(open(f"{run}/recruit/db/genomes.tsv"), delimiter="\t")}
    t = pq.read_table(f"{run}/recruit/read_assignments.parquet", columns=["read_ordinal","mag","identity","status"])
    rec = pc.sum(pc.equal(t["status"], "RECRUITED")).as_py()
    li = t.filter(pc.and_(pc.equal(t["status"], "LOW_IDENTITY"), pc.is_valid(t["mag"])))
    r = pv.read_csv(raw, parse_options=pv.ParseOptions(delimiter="\t"),
                    read_options=pv.ReadOptions(skip_rows=1, column_names=COLS),
                    convert_options=pv.ConvertOptions(include_columns=["read_id","best_genome"],
                                                      column_types={"read_id": pa.int64(), "best_genome": pa.string()}))
    d = pc.dictionary_encode(r["best_genome"]).combine_chunks()
    codes = np.full(int(pc.max(r["read_id"]).as_py()) + 1, -1, np.int32)
    codes[r["read_id"].to_numpy()] = d.indices.to_numpy(zero_copy_only=False).astype(np.int32, copy=False) if d.null_count == 0 else \
        pc.fill_null(d.indices, -1).to_numpy()
    names = d.dictionary.to_pylist()
    ids = li["read_ordinal"].to_numpy(); idn = li["identity"].to_numpy(); mg = np.array(li["mag"].to_pylist(), dtype=object)
    c = codes[ids]
    kind = np.empty(len(ids), dtype=object); grp = np.empty(len(ids), dtype=object)
    lut_k = np.array([gk.get(n, ("missing", ""))[0] for n in names] + ["missing"], dtype=object)
    lut_g = np.array([gk.get(n, ("missing", ""))[1] for n in names] + [""], dtype=object)
    kind = lut_k[c]; grp = lut_g[c]
    own_ref = (kind == "ref") & (grp == mg)
    out = {"RECRUITED": rec}
    for thr in (0.95, 0.98):
        sel = idn >= thr
        out[f"mag_contigs_ge{thr}"] = int(((kind == "mag") & sel).sum())
        out[f"own_ref_ge{thr}"] = int((own_ref & sel).sum())
        out[f"other_ge{thr}"] = int((~(kind == "mag") & ~own_ref & sel).sum())
    return s, out
if __name__ == "__main__":
    man = [l.split("\t")[0] for l in open("/home/freiburger/Documents/salterns/reassembly_2026/manifest.tsv").read().splitlines()[1:]]
    done = [s for s in man if os.path.exists(f"{ROOT}/{s}.combined_031/recruit/read_assignments.parquet")]
    keys = ["RECRUITED","own_ref_ge0.95","mag_contigs_ge0.95","other_ge0.95","own_ref_ge0.98","mag_contigs_ge0.98","other_ge0.98"]
    print("sample\t" + "\t".join(keys))
    T = dict.fromkeys(keys, 0); n = 0
    with cf.ProcessPoolExecutor(4) as ex:
        for s, o in ex.map(one, done):
            if o is None:
                print(f"{s}\tno raw calls"); continue
            n += 1
            print(s + "\t" + "\t".join(str(o[k]) for k in keys), flush=True)
            for k in keys: T[k] += o[k]
    print(f"TOTAL({n})\t" + "\t".join(str(T[k]) for k in keys))
