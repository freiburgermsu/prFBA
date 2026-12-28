"""build_input.py: input for a local RASTtk run of the near-empty BV-BRC genomes (list.tsv, n_rows > 0) plus 8 control genomes of the 40-genome pilot
(controls.txt). FM only, reads files, no network. Writes beside the scripts folder:
  genes.tsv   role (target|control), genome_id, patric_id, feature_id, aa_sequence_md5, protein_sha256, aa_length, bvbrc_product, pgfam_id: one row per own CDS
  checks.json md5 of every sequence against its BV-BRC key, own rows against the store record's n_rows, residues
  in/         a RUN folder for ~/prfba_funcvote/scale_plan/run (pack.py, annotate.sh, collect.py): one pseudo-genome 'pool' with every distinct protein once,
              feature ids = protein sha256, packs in sha256 order."""
import csv, gzip, hashlib, json, os, re, subprocess, sys, collections
import pandas as pd, pyarrow as pa, pyarrow.parquet as pq
W = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); DRV = os.path.expanduser("~/prfba_funcvote/scale_plan/run"); PIL = os.path.expanduser("~/prfba_funcvote/venue_pilot/inputs")
sys.path.insert(0, os.path.expanduser("~/Documents/prFBA-fv")); sys.dont_write_bytecode = True
from function_strings import protein_sha256
L = {r["genome_id"]: int(r["n_rows"]) for r in csv.DictReader(open(f"{W}/list.tsv"), delimiter="\t") if int(r["n_rows"]) > 0}
C = [l.strip() for l in open(f"{W}/controls.txt") if l.strip()]
rows, seq, chk = [], {}, collections.Counter(); per = {}
for role, gids, d in (("target", sorted(L), f"{W}/inputs"), ("control", C, PIL)):
    for g in gids:
        r = json.load(gzip.open(f"{d}/{g}.proteins.json.gz")); own = [x for x in r["rows"] if (x.get("patric_id") or "").startswith(f"fig|{g}.")]
        bad_md5 = [m for m, s in r["seq"].items() if hashlib.md5(s.encode()).hexdigest() != m]; chk["md5_mismatch"] += len(bad_md5)
        n_noseq = 0
        for x in own:
            m = x.get("aa_sequence_md5"); s = r["seq"].get(m) if m else None
            if not s: n_noseq += 1; sha = None
            else:
                s2 = s.strip().upper().rstrip("*") if s.strip().endswith("*") else s.strip().upper(); sha = protein_sha256(s); seq[sha] = s2
                chk["nonstandard_residue_proteins"] += bool(re.search(r"[^ACDEFGHIKLMNPQRSTVWYX]", s2))
            rows.append(dict(role=role, genome_id=g, patric_id=x["patric_id"], feature_id=x.get("feature_id"), aa_sequence_md5=m, protein_sha256=sha,
                             aa_length=x.get("aa_length"), bvbrc_product=x.get("product"), pgfam_id=x.get("pgfam_id")))
        per[g] = dict(role=role, own_rows=len(own), store_n_rows=L.get(g), no_sequence=n_noseq, md5_mismatch=len(bad_md5))
        chk[f"{role}_genomes"] += 1; chk[f"{role}_rows"] += len(own); chk["rows_without_sequence"] += n_noseq
        if role == "target" and len(own) != L[g]: chk["targets_rows_differ_from_store"] += 1
G = pd.DataFrame(rows); G.to_csv(f"{W}/genes.tsv", sep="\t", index=False)
assert not G.duplicated(["genome_id", "patric_id"]).any()
json.dump(dict(counts=dict(chk), distinct_proteins=len(seq), per_genome=per), open(f"{W}/checks.json", "w"), indent=1); print(dict(chk), "distinct proteins", len(seq))
ids = sorted(seq); raw = [bytes.fromhex(h) for h in ids]; n = len(ids); r = f"{W}/in"
for x in ("prot", "cds", "gen"): os.makedirs(f"{r}/{x}", exist_ok=True)
pq.write_table(pa.table({"sha256": pa.array(raw, pa.binary(32)), "seq": pa.array([seq[h] for h in ids])}), r + "/prot/pool.parquet", compression="zstd", use_dictionary=False)
pq.write_table(pa.table({"genome_id": pa.array(["pool"] * n), "sha256": pa.array(raw, pa.binary(32))}), r + "/cds/pool.parquet", compression="zstd", use_dictionary=["genome_id"])
row = dict(genome_id="pool", source="pool", code=11, calls="present"); pd.DataFrame([dict(row, n_cds=n, error="")]).to_csv(r + "/gen/pool.tsv", sep="\t", index=False)
pd.DataFrame([dict(row, archive_oid="pool")]).to_parquet(r + "/jobs.parquet", index=False); open(r + "/jobs.parquet.count", "w").write("1")
sys.exit(subprocess.run([sys.executable, "-B", DRV + "/pack.py", r, "8"]).returncode)
