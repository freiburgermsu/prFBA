"""Per-sample summary of the step-7 label correction (mag_pipeline.step7_headers check / apply / verify).

For every production run it reads:
  CHECK/<run>.check.json          the check's counts (equal / skipped / differs) and whether the build code held;
  CHECK/<run>.check.jsonl.gz      per key: old and new header fields (domain, scientific_name, taxonomy);
  <fragments>/synth/header_fix.json  the apply record (written / refused / linked_elsewhere), when applied;
  APPLY/logs/<run>.verify.json    the verify result, when verified.

It counts, per sample, the keys whose domain, scientific name or lineage changes, and how the name moves: same;
descendant (the old name is an ancestor in the new lineage); placeholder (the old name was "None" or an unranked NCBI
node such as "environmental samples"); ancestor (the new name is in the old lineage); unknown (mixed-domain rule);
other (a different branch: NCBI reclassification, or an old unranked suborder).  Writes a TSV and a markdown table, prints the totals as JSON.

With --out-labels, also a gzipped table of every key's old and new labels (the record of the old labels that
Andrew's decision of 2026-12-28 asks for; the journals on /mnt/hot also keep the old bytes).

  header_pass_report.py [--check DIR] [--apply DIR] [--runs-glob GLOB] --out-tsv T --out-md M [--out-labels L]
"""
import argparse
import glob
import gzip
import json
import os
import re
import sys
from collections import Counter


# Old names that name no taxon: the old converter's "None", and NCBI's unranked placeholder nodes.
PLACEHOLDER = re.compile(r"^(None|environmental samples|unclassified .*|.* incertae sedis|.* group|.*candidate phyla)$")


def tokens(lineage):
    return [p.strip() for p in (lineage or "").split(";") if p.strip()]


def name_move(old, new):
    """How the scientific name moved: same / descendant / placeholder / unknown / ancestor / other."""
    on, nn = old.get("scientific_name"), new.get("scientific_name")
    if on == nn:
        return "same"
    if nn == "Unknown":
        return "unknown"
    if on in tokens(new.get("taxonomy")):
        return "descendant"  # the old name is an ancestor of the new one
    if PLACEHOLDER.match(on or "None"):
        return "placeholder"
    if nn in tokens(old.get("taxonomy")):
        return "ancestor"  # the new name is in the old lineage
    return "other"


def sample_rows(run, check_dir, apply_dir, labels=None):
    name = os.path.basename(run.rstrip("/"))
    row = {"run": name, "sample": name.split(".")[0]}
    cj = os.path.join(check_dir, name + ".check.json")
    if not os.path.exists(cj):
        row["state"] = "no check"
        return row, Counter()
    c = json.load(open(cj))
    counts = c.get("counts", {})
    row.update(built=c.get("n_built"), equal=counts.get("equal", 0), skipped=counts.get("skipped", 0),
               other=sum(v for k, v in counts.items() if k not in ("equal", "skipped")),
               code_same=bool(c.get("build_code_same_at_end", False)))
    reasons = Counter()
    dom = Counter()
    n_name = n_lin = n_dom = 0
    moves = Counter()
    with gzip.open(os.path.join(check_dir, name + ".check.jsonl.gz"), "rt") as fh:
        for line in fh:
            r = json.loads(line)
            if r.get("status") != "equal":
                reasons[r.get("reason", r.get("status"))] += 1
                if labels is not None:
                    labels.write("\t".join([r["key"], row["sample"], r.get("status", "")] + [""] * 7) + "\n")
                continue
            g = r["files"]["genome"]
            ho, hn = g["header_old"], g["header_new"]
            if labels is not None:
                labels.write("\t".join([r["key"], row["sample"], "equal", ho.get("domain") or "",
                                        hn.get("domain") or "", ho.get("scientific_name") or "",
                                        hn.get("scientific_name") or "", name_move(ho, hn),
                                        ho.get("taxonomy") or "", hn.get("taxonomy") or ""]) + "\n")
            if ho.get("domain") != hn.get("domain"):
                n_dom += 1
                said = hn.get("domain") in tokens(ho.get("taxonomy"))
                dom[(ho.get("domain"), hn.get("domain"), said)] += 1
            if ho.get("scientific_name") != hn.get("scientific_name"):
                n_name += 1
            if ho.get("taxonomy") != hn.get("taxonomy"):
                n_lin += 1
            moves[name_move(ho, hn)] += 1
    row.update(domain_changed=n_dom, name_changed=n_name, lineage_changed=n_lin,
               **{"name_" + k: moves.get(k, 0) for k in MOVES},
               skip_reasons="; ".join(f"{k} ({v})" for k, v in reasons.items()))
    synth = os.path.join(os.path.realpath(os.path.join(run, "fragments")), "synth")
    hf = os.path.join(synth, "header_fix.json")
    if os.path.exists(hf):
        h = json.load(open(hf))
        row["pass"] = h.get("pass")
        hc = h.get("counts", {})
        row.update(written=hc.get("written"), refused=hc.get("refused"),
                   linked_elsewhere=hc.get("linked_elsewhere"), applied_at=h.get("applied"))
    vj = os.path.join(apply_dir, "logs", name + ".verify.json")
    if os.path.exists(vj):
        try:
            v = json.load(open(vj))
        except ValueError:  # the verify is still writing it
            v = None
        if v is not None:
            row["verify_ok"] = bool(v.get("ok"))
            row["verify_problems"] = v.get("n_problems")
    row["state"] = ("applied+verified" if row.get("pass") == "apply" and row.get("verify_ok")
                    else "applied" if row.get("pass") == "apply" else "checked")
    return row, dom


MOVES = ["same", "descendant", "placeholder", "other", "ancestor", "unknown"]
COLS = (["sample", "state", "built", "equal", "skipped", "other", "code_same", "domain_changed", "name_changed",
         "lineage_changed"] + ["name_" + k for k in MOVES] +
        ["written", "refused", "linked_elsewhere", "verify_ok", "skip_reasons"])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", default="/mnt/hot/magp_rf/step7_headers/check")
    ap.add_argument("--apply", default="/mnt/hot/magp_rf/step7_headers/apply")
    ap.add_argument("--runs-glob", default=os.path.expanduser(
        "~/Documents/prFBA/mag_pipeline/runs/salterns_all/*.combined_031"))
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-md", required=True)
    ap.add_argument("--out-labels", help="gzipped TSV: every key's old and new domain, name and lineage")
    a = ap.parse_args(argv)
    rows, doms = [], Counter()
    labels = None
    if a.out_labels:
        labels = gzip.open(a.out_labels, "wt")
        labels.write("key\tsample\tcheck\told_domain\tnew_domain\told_name\tnew_name\tname_move\t"
                     "old_taxonomy\tnew_taxonomy\n")
    for run in sorted(glob.glob(a.runs_glob)):
        r, d = sample_rows(run, a.check, a.apply, labels)
        rows.append(r)
        doms.update(d)
    if labels is not None:
        labels.close()
    with open(a.out_tsv, "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(c) is None else str(r.get(c)) for c in COLS) + "\n")
    num = (["built", "equal", "skipped", "other", "domain_changed", "name_changed", "lineage_changed"] +
           ["name_" + k for k in MOVES] + ["written", "refused", "linked_elsewhere"])
    tot = {c: sum((r.get(c) or 0) for r in rows) for c in num}
    tot["samples"] = len(rows)
    tot["states"] = dict(Counter(r["state"] for r in rows))
    tot["code_same_all"] = all(r.get("code_same") for r in rows if "code_same" in r)
    tot["verify_ok_all"] = all(r.get("verify_ok") for r in rows if "verify_ok" in r)
    tot["domain_moves"] = {f"{o} -> {n}" + (" (the old lineage already named it)" if said else ""): k
                           for (o, n, said), k in doms.most_common()}
    md_cols = ["sample", "state", "built", "equal", "skipped", "domain_changed", "name_same", "name_descendant",
               "name_placeholder", "name_other", "written", "refused", "verify_ok"]
    head = ["Sample", "State", "Keys built", "Equal to rebuild", "Skipped", "Domain changed", "Name same",
            "New name below old", "Old name a placeholder", "Other rename", "Written", "Refused", "Verified"]
    with open(a.out_md, "w") as fh:
        fh.write("| " + " | ".join(head) + " |\n|" + "---|" * len(head) + "\n")
        for r in rows:
            fh.write("| " + " | ".join("" if r.get(c) is None else str(r.get(c)) for c in md_cols) + " |\n")
        fh.write("| **Total** | | " + " | ".join(str(tot.get(c, "")) for c in md_cols[2:11]) + " | | |\n")
    json.dump(tot, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
