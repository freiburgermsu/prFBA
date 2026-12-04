"""Frozen stand-in of a finished refine run for step-6 pilots (never writes into the source run).

  1. refine.clone_run(src, dst): run.json + iteration 0 as hard links (the `clone-run` command);
  2. iterations 1..k of src hard-linked into dst (finished iterations are never modified in
     place), plus the iteration-0 files clone_run leaves out (refine.json, audit decisions);
  3. src/refine_state.json copied (a new file) when its phase is 'done'; otherwise a state is
     written from the last finished iteration (status MAX_ITER for MAGs still in flight);
  4. refine.finalize(dst) writes dst/final/ exactly as the loop does;
  5. compare(): dst/final against src/final when src has finished (selection, statuses,
     removed contigs, FASTA bytes). The selection is compared as stored (selection_equal_raw)
     and without what refine.finalize adds, since the Batch B merge (2026-12-03, 10:26 PM CST),
     to the entries of MINORITY_ANCHOR and IDENTITY_CONFLICT MAGs (selection_equal;
     selection_without_audit_status), so a source final/ written before that merge can be
     checked against a stand-in written after it.

Run (from prFBA/): ~/Documents/py_venv/bin/python -m mag_pipeline.validation.recruit_holdout.standin
    --src mag_pipeline/runs/R2A_B_H2O --dst mag_pipeline/validation/recruit_holdout/work/standin
"""
import argparse
import json
import os
import shutil

from mag_pipeline import common as C
from mag_pipeline import refine as RF
from mag_pipeline import runs as RU

HERE = os.path.dirname(os.path.abspath(__file__))
SKIP = ("skani", "rejected", "*.log", "input", "tmp")
# what refine.finalize adds to the final/selection.json and final/manifest.json entries of the
# MAGs whose final status is in refine.FLAGGED_STATUSES (DESIGN 4.3, 5.5; since the Batch B
# merge, 2026-12-03 10:26 PM CST)
AUDIT_STATUS_KEY = "audit_status"          # entry['audit_status'] = <status>
AUDIT_STATUS_FLAG = "audit_status:"        # entry['flags'] gains 'audit_status:<status>'


def _link_tree(src, dst):
    shutil.copytree(src, dst, copy_function=os.link, ignore=shutil.ignore_patterns(*SKIP),
                    dirs_exist_ok=True)


def _iterations(run_dir):
    return sorted(int(d[4:]) for d in os.listdir(run_dir) if d.startswith("iter") and
                  d[4:].isdigit())


def build(src, dst):
    src, dst = os.path.abspath(src), os.path.abspath(dst)
    C.check_writable(os.path.join(dst, "x"))
    if os.path.realpath(dst).startswith(os.path.realpath(src) + os.sep):
        raise ValueError("the stand-in may not live inside the source run")
    st = C.read_json(os.path.join(src, RF.STATE))
    RF.clone_run(src, dst)
    it0s, it0d = RU.iter_dir(src, 0), RU.iter_dir(dst, 0)
    for rel in ("refine.json", os.path.join("audit", "contig_evidence.tsv"),
                os.path.join("audit", "mag_summary.tsv"), os.path.join("audit", "audit.json")):
        if os.path.exists(os.path.join(it0s, rel)):
            os.link(os.path.join(it0s, rel), os.path.join(it0d, rel))
    if st.get("phase") == "done":
        last = st["k"]
        new = json.loads(json.dumps(st))
    else:                                  # loop still running: freeze at the last full iteration
        last = st["k"] - 1
        new = json.loads(json.dumps(st))
        new.update(phase="done", k=last, stop_reason="standin_snapshot", proposed=[], active=[])
        new["history"] = [h for h in st.get("history", []) if h["iteration"] <= last]
        for m in RU.list_mags(RU.bins_dir(src, 0)):
            new["accepted"][m] = min(new["accepted"][m], last)
            new["status"].setdefault(m, "MAX_ITER")
    for k in range(1, last + 1):
        _link_tree(RU.iter_dir(src, k), RU.iter_dir(dst, k))
    new["standin"] = {"source": src, "source_phase": st.get("phase"), "source_k": st.get("k"),
                      "source_updated": st.get("updated"), "created": C.now_ct()}
    C.write_json(os.path.join(dst, RF.STATE), new)
    RF.finalize(dst, new)
    C.log(f"stand-in {dst}: iterations 0..{last}, final/ written by refine.finalize", "standin")
    return dst


def _is_audit_flag(flag):
    return isinstance(flag, str) and flag.startswith(AUDIT_STATUS_FLAG)


def _without_audit_status(entry, other):
    """One final/selection.json entry without refine.finalize's two additions: the key
    'audit_status' and every flag that starts with 'audit_status:'. `other` is the raw entry of
    the same MAG on the other side (None when that side lacks the MAG).

    finalize builds the new list from `entry.get('flags') or []`, so the flag also turns an
    absent or null 'flags' into a list. When the strip empties a list that held such flags, the
    list is therefore dropped if the other side's entry has no 'flags' key, set back to None if
    the other side's is null, and kept (empty) otherwise. A list that was empty before the strip
    and a 'flags' value that is not a list are left as they are, and other keys and the order of
    the remaining flags are untouched. Returns a new dict; `entry` is not modified."""
    if not isinstance(entry, dict):
        return entry
    out = {k: v for k, v in entry.items() if k != AUDIT_STATUS_KEY}
    flags = out.get("flags")
    if isinstance(flags, list):
        kept = [f for f in flags if not _is_audit_flag(f)]
        out["flags"] = kept
        if flags and not kept:                    # emptied by the strip
            o = other if isinstance(other, dict) else {}
            if "flags" not in o:
                del out["flags"]
            elif o["flags"] is None:
                out["flags"] = None
    return out


def selection_without_audit_status(ss, sd):
    """(ss, sd), two final/selection.json dicts, without refine.finalize's audit_status
    additions on either side (_without_audit_status; each entry is judged against the raw entry
    of the same MAG on the other side). New dicts; the inputs are not modified. The additions
    are dropped whatever status they name: two sides flagged with different statuses compare
    equal here, and status_equal and selection_equal_raw report that difference."""
    if not (isinstance(ss, dict) and isinstance(sd, dict)):
        return ss, sd
    return ({m: _without_audit_status(e, sd.get(m)) for m, e in ss.items()},
            {m: _without_audit_status(e, ss.get(m)) for m, e in sd.items()})


def compare(src, dst):
    """Agreement of dst/final with src/final (None when src has no final/).

    selection_equal compares final/selection.json without refine.finalize's audit_status
    additions (selection_without_audit_status), selection_equal_raw as stored, and
    selection_audit_status_only lists the MAGs whose entries differ as stored but agree without
    them (a source final/ written before the Batch B merge, 2026-12-03 10:26 PM CST, against a
    stand-in written after it: its MINORITY_ANCHOR and IDENTITY_CONFLICT MAGs)."""
    fs, fd = os.path.join(src, "final"), os.path.join(dst, "final")
    if not os.path.exists(os.path.join(fs, "selection.json")):
        return None
    out = {}
    ss, sd = C.read_json(os.path.join(fs, "selection.json")), \
        C.read_json(os.path.join(fd, "selection.json"))
    ns, nd = selection_without_audit_status(ss, sd)
    out["selection_equal"] = ns == nd
    out["selection_equal_raw"] = ss == sd
    out["selection_audit_status_only"] = (
        sorted(m for m in set(ss) & set(sd) if ss[m] != sd[m] and ns[m] == nd[m])
        if isinstance(ss, dict) and isinstance(sd, dict) else [])
    st_s = {r["mag"]: r["status"] for r in C.read_tsv(os.path.join(fs, "refine_summary.tsv"))}
    st_d = {r["mag"]: r["status"] for r in C.read_tsv(os.path.join(fd, "refine_summary.tsv"))}
    out["status_equal"] = st_s == st_d
    rs = sorted((r["mag"], r["contig"]) for r in C.read_tsv(os.path.join(fs,
                                                                         "removed_contigs.tsv")))
    rd = sorted((r["mag"], r["contig"]) for r in C.read_tsv(os.path.join(fd,
                                                                         "removed_contigs.tsv")))
    out["removed_equal"] = rs == rd
    out["n_removed"] = len(rd)
    diff = [m for m in RU.list_mags(os.path.join(fs, "bins"))
            if C.sha256_file(os.path.join(fs, "bins", f"{m}.fa")) !=
            C.sha256_file(os.path.join(fd, "bins", f"{m}.fa"))]
    out["fasta_differences"] = diff
    out["n_mags"] = len(RU.list_mags(os.path.join(fd, "bins")))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--src", required=True)
    ap.add_argument("--dst", default=os.path.join(HERE, "work", "standin"))
    a = ap.parse_args(argv)
    if not os.path.exists(os.path.join(a.dst, "final", "selection.json")):
        build(a.src, a.dst)
    cmp_ = compare(os.path.abspath(a.src), os.path.abspath(a.dst))
    C.write_json(os.path.join(a.dst, "standin_check.json"), {"compare_with_source": cmp_,
                                                              "checked": C.now_ct()})
    print(json.dumps(cmp_, indent=1))


if __name__ == "__main__":
    main()
