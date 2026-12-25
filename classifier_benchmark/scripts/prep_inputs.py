#!/usr/bin/env python
"""prep_inputs.py: shared reference and query tables for the 16S classifier benchmark.

Reference = exactly what prFBA aligns against: every unique BV-BRC 16S sequence
(codiffusion_bioreactor/model_inputs/16S_md5_seq.json) of length >= 200 after
uppercasing (edlib_biopython_hits.load_references, min_ref_len 200), labelled
with the lineage of its representative genome (16S_md5_ID.json header ->
genome_id -> taxon_id = int(genome_id.split('.')[0]) -> _common.lineage_for).
These are the same labels prFBA's hit records carry, so every classifier is
trained on prFBA's reference with prFBA's labels.

Queries = each panel's combined_amplicons.fasta (key = <genome_id>__<region>),
with truth from that panel's benchmark_truth.json.

Writes (OUT = classifier_benchmark/inputs):
  refs.fasta            >md5  (459,301 sequences)
  ref_meta.tsv          idx md5 genome_id taxon_id len Kingdom..Species
  queries_<panel>.tsv   key src_genome_id src_taxon_id region domain seq_md5 Kingdom..Species(truth)
  queries_<panel>.fasta >key
  manifest.json         counts + sha256 of every output
"""
import hashlib, json, os, re, sys

sys.path.insert(0, "/home/freiburger/Documents/prFBA/region_validation_d100/scripts")
import _common as C  # noqa: E402

MI = "/home/freiburger/Documents/codiffusion_bioreactor/model_inputs"
R = "/home/freiburger/Documents/prFBA"
OUT = os.path.join(R, "classifier_benchmark", "inputs")
PANELS = {
    "original": os.path.join(R, "region_validation_d100"),
    "kmeans": os.path.join(R, "region_validation_kmeans_d100"),
    "random": os.path.join(R, "region_validation_random_d100"),
}
RANKS = ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"]
HDR = re.compile(r"\[(.+?)\s*\|\s*([0-9]+\.[0-9]+)\]\s*$")


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    os.makedirs(OUT, exist_ok=True)
    md5_seq = json.load(open(os.path.join(MI, "16S_md5_seq.json")))
    md5_id = json.load(open(os.path.join(MI, "16S_md5_ID.json")))
    n_ref = n_nogenome = 0
    with open(os.path.join(OUT, "refs.fasta"), "w") as fa, open(os.path.join(OUT, "ref_meta.tsv"), "w") as mt:
        mt.write("\t".join(["idx", "md5", "genome_id", "taxon_id", "len"] + RANKS) + "\n")
        for md5, seq in md5_seq.items():
            s = seq.upper().encode("ascii", "ignore").decode()
            if len(seq) < 200:          # load_references filters on the raw length
                continue
            m = HDR.search(md5_id.get(md5, ""))
            gid = m.group(2) if m else ""
            tid = int(gid.split(".")[0]) if gid else None
            if tid is None:
                n_nogenome += 1
            lin = C.lineage_for(tid)
            fa.write(f">{md5}\n{s}\n")
            mt.write("\t".join([str(n_ref), md5, gid, str(tid or ""), str(len(s))]
                               + [lin.get(r) or "" for r in RANKS]) + "\n")
            n_ref += 1
    man = {"n_ref": n_ref, "n_ref_no_genome": n_nogenome, "panels": {}}
    for panel, base in PANELS.items():
        truth = json.load(open(os.path.join(base, "data", "benchmark_truth.json")))
        seqs, cur = {}, None
        for line in open(os.path.join(base, "data", "combined_amplicons.fasta")):
            line = line.strip()
            if line.startswith(">"):
                cur = line[1:].split()[0]
                seqs[cur] = []
            elif cur:
                seqs[cur].append(line)
        n = 0
        with open(os.path.join(OUT, f"queries_{panel}.tsv"), "w") as qt, \
                open(os.path.join(OUT, f"queries_{panel}.fasta"), "w") as qf:
            qt.write("\t".join(["key", "src_genome_id", "src_taxon_id", "region", "domain", "seq_md5"] + RANKS) + "\n")
            for key, parts in seqs.items():
                t = truth.get(key)
                if t is None:
                    continue
                s = "".join(parts).upper()
                lin = t.get("truth_lineage") or {}
                qt.write("\t".join([key, str(t["src_genome_id"]), str(t.get("src_taxon_id") or ""),
                                    t["region"], str(t.get("domain") or ""),
                                    hashlib.md5(s.encode()).hexdigest()]
                                   + [lin.get(r) or "" for r in RANKS]) + "\n")
                qf.write(f">{key}\n{s}\n")
                n += 1
        man["panels"][panel] = {"n_queries": n, "n_truth": len(truth), "n_fasta": len(seqs)}
    man["sha256"] = {f: sha(os.path.join(OUT, f)) for f in sorted(os.listdir(OUT)) if f != "manifest.json"}
    json.dump(man, open(os.path.join(OUT, "manifest.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in man.items() if k != "sha256"}, indent=1))


if __name__ == "__main__":
    main()
