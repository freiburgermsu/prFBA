"""CheckM2 1.1.0 on contig subsets without gene calling or DIAMOND. Run by CheckM2's own interpreter (as validation/planted/gunc_rescore.py is by
GUNC's), driven by rescore.py from py_venv:   <checkm2 env>/bin/python -I cm2_from_features.py <dir> <threads>
<dir>/meta.tsv = Name CDS AALength + 20 amino-acid counts; <dir>/out/diamond_output/DIAMOND_RESULTS.tsv = '<name>Ω<gene>' tab 'x~<KO>'.
It calls CheckM2's own prediction_wf(resume=True, mode 'both' = --allmodels); only the step that counts CDS and amino acids in protein files is
replaced by meta.tsv, which holds the same counts summed over the subset's contigs. Writes <dir>/out/quality_report.tsv."""
import os, sys
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "-1"); os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
import pandas as pd
from checkm2 import predictQuality as P


def main(d, threads, db):
    m = pd.read_csv(f"{d}/meta.tsv", sep="\t", dtype={"Name": str}); os.makedirs(f"{d}/in", exist_ok=True); open(f"{d}/in/dummy.fa", "w").write(">a\nA\n")
    P.Predictor._Predictor__calculate_metadata = lambda self, files: {"all": m}
    P.Predictor(f"{d}/in", f"{d}/out", ".fa", threads, False, db).prediction_wf(genes_supplied=False, mode="both", resume=True)


if __name__ == "__main__": main(sys.argv[1], int(sys.argv[2]), sys.argv[3])
