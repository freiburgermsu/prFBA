"""The read-tie rerun of 2026-12-29 applied to the cold-link trial's check run only (PLAN.md, "Read tie").

It runs analysis/read_tie_2026-12-29/rerun_runs.py's own one() and check() from the same frozen snapshot
(tiefix_2026-12-29) on runs/salterns_rf/R2_C_D2.rf_coldcheck, with three differences that keep it off the 39 runs'
records:
  - its result goes to tiefix/R2_C_D2.rf_coldcheck.json here, not to read_tie_2026-12-29/runs/ (whose R2_C_D2.json is
    .rf_merged's record), and its STOP file is tiefix/STOP here;
  - step 0's manifest is the check run's own state just before the rerun (tiefix/manifest/), since the final manifests
    of 2026-12-29 describe the 39 runs, not this copy.
  - it refuses any run folder but R2_C_D2.rf_coldcheck.
Then criterion 2 compares the check run with R2_C_D2.rf_merged, both after the read-tie rule.

  ~/Documents/py_venv/bin/python tiefix_check_run.py
"""
import gzip
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MP = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
NAME = "R2_C_D2.rf_coldcheck"
RUN = os.path.join(MP, "runs", "salterns_rf", NAME)
CODE = os.path.join(MP, "runs", "code_snapshots", "tiefix_2026-12-29", "prFBA")
OUT = os.path.join(HERE, "tiefix")
MAN = os.path.join(OUT, "manifest")

sys.path.insert(0, os.path.join(MP, "analysis", "read_tie_2026-12-29"))
import rerun_runs as T  # noqa: E402


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    assert os.path.basename(RUN) == NAME and os.path.isdir(RUN), RUN
    assert os.path.realpath(RUN) != os.path.realpath(os.path.join(MP, "runs", "salterns_rf", "R2_C_D2.rf_merged"))
    os.makedirs(MAN, exist_ok=True)
    T.OUT, T.STOP = OUT, os.path.join(OUT, "STOP")
    os.environ["TIEFIX_MANIFEST_DIR"] = MAN
    ch = os.path.realpath(os.path.join(RUN, "clearinghouse"))
    mp = os.path.join(MAN, f"{NAME}.tsv.gz")
    if not os.path.exists(mp):           # the state just before the rerun (written once)
        with gzip.open(mp, "wt") as fh:
            fh.write("path\tsize\tsha256\n")
            for f in T.BACKUP + T.PROFILES:
                p = os.path.join(ch, f)
                fh.write(f"clearinghouse/{f}\t{os.path.getsize(p)}\t{sha(p)}\n")
    res = T.one(NAME, RUN, CODE, NAME)
    print(json.dumps({k: res.get(k) for k in ("ok", "error", "e5", "tie_rule")}, indent=1, default=str))
    return 0 if res.get("ok") else 1


if __name__ == "__main__":
    sys.exit(main())
