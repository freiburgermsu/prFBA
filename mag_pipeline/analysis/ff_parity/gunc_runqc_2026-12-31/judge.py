"""judge.py: PLAN.md's P1-P3 from evidence/R1_fm.json, evidence/R2_ff.json (run_arm.py) and 12-30's G3
(../gunc_order_2026-12-30/evidence/G3_fm_sorted.json.gz). Writes result.json beside itself.

P3 compares the recorded wrapper's sha256 with tools/gunc_sorted.py at commit 5e47360. The recorded path is
reported too: FF's arm ran a git-archive copy of the committed package, so its path is that copy's tools/gunc_sorted.py."""
import gzip
import hashlib
import json
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
G3 = json.load(gzip.open(os.path.join(HERE, "..", "gunc_order_2026-12-30", "evidence", "G3_fm_sorted.json.gz")))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
WRAP = subprocess.run(["git", "-C", REPO, "show", "5e47360:mag_pipeline/tools/gunc_sorted.py"],
                      capture_output=True, check=True).stdout
WRAP_SHA = hashlib.sha256(WRAP).hexdigest()


def diff(a, b):
    fa, fb = a["files"], b["files"]
    keys = sorted(set(fa) | set(fb))
    d = [k for k in keys if fa.get(k) != fb.get(k)]
    return {"files": len(keys), "differing": d, "gene_counts_equal": a["gene_counts"] == b["gene_counts"],
            "maxcss_equal": a["maxcss"] == b["maxcss"], "equal": not d and a["gene_counts"] == b["gene_counts"]}


res = {"wrapper_sha256_5e47360": WRAP_SHA}
arms = {}
for arm, crit in (("R1_fm", "P1"), ("R2_ff", "P2")):
    p = os.path.join(HERE, "evidence", f"{arm}.json")
    if not os.path.exists(p):
        res[crit] = {"status": "not run"}
        continue
    a = json.load(open(p))
    arms[arm] = a
    res[crit] = dict(diff(a, G3), input_hash=a["input_hash"], start=a["start"], end=a["end"])
    res[f"P3_{arm}"] = {"recipe": a["recipe"]["recipe"], "wrapper_path": a["recipe"]["wrapper"]["path"],
                        "wrapper_sha256": a["recipe"]["wrapper"]["sha256"],
                        "pass": a["recipe"]["recipe"] == 1 and a["recipe"]["wrapper"]["sha256"] == WRAP_SHA
                        and a["recipe"]["wrapper"]["path"].endswith("mag_pipeline/tools/gunc_sorted.py")}
if len(arms) == 2:
    res["R1_vs_R2"] = diff(arms["R1_fm"], arms["R2_ff"])
ok = [res.get("P1", {}).get("equal"), res.get("P2", {}).get("equal"),
      res.get("P3_R1_fm", {}).get("pass"), res.get("P3_R2_ff", {}).get("pass")]
res["verdict"] = "PASS" if all(x is True for x in ok) else ("INCOMPLETE" if None in ok else "FAIL")
json.dump(res, open(os.path.join(HERE, "result.json"), "w"), indent=1)
print(json.dumps({k: (v if k in ("verdict",) else {x: y for x, y in v.items() if x != "differing"} if isinstance(v, dict)
                      else v) for k, v in res.items()}, indent=1))
