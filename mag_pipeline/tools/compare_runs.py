"""Compare finished refine runs of one sample side by side (e.g. pre-fix vs the 2026-12-03 fixes).

Usage (from ~/Documents/prFBA):
  ~/Documents/py_venv/bin/python mag_pipeline/tools/compare_runs.py \
      prefix-competitive=mag_pipeline/runs/R2A_B_H2O v2-competitive=mag_pipeline/runs/R2A_B_H2O.v2 \
      [...] [--out mag_pipeline/runs/COMPARE.md]

Reads only final/ outputs: refine_summary.tsv, removed_contigs.tsv, unapplied_removals.tsv and the
fixed-marker CheckM1 tables (final/qc/checkm1_fixed/{iter0set,finalset}/qa.tsv, bins <mag>.v0 and
<mag>.vF). Writes nothing else.
"""
import argparse
import csv
import os
import statistics as stt
import sys
from collections import Counter

WITHIN = 2.0
CAP_EXEMPT = "cap exemption"


def read_tsv(path):
    if not os.path.exists(path):
        return None
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def load(run_dir):
    fin = os.path.join(run_dir, "final")
    summ = read_tsv(os.path.join(fin, "refine_summary.tsv"))
    if summ is None:
        raise SystemExit(f"{run_dir}: final/refine_summary.tsv missing (run not finished?)")
    rem = read_tsv(os.path.join(fin, "removed_contigs.tsv")) or []
    una = read_tsv(os.path.join(fin, "unapplied_removals.tsv")) or []
    fixed = {}
    for s in ("iter0set", "finalset"):
        qa = read_tsv(os.path.join(fin, "qc", "checkm1_fixed", s, "qa.tsv"))
        if qa is None:
            fixed[s] = None
            continue
        d = {}
        for r in qa:
            b = r["Bin Id"]
            mag, ver = b.rsplit(".", 1)
            d.setdefault(mag, {})[ver] = (fnum(r["Completeness"]), fnum(r["Contamination"]))
        fixed[s] = d
    return dict(summ={r["mag"]: r for r in summ}, removed=rem, unapplied=una, fixed=fixed)


def med(xs):
    return stt.median(xs) if xs else None


def fmt(x, nd=2, sign=True):
    if x is None:
        return "–"
    return f"{x:+.{nd}f}" if sign else f"{x:.{nd}f}"


def counts(d, better):
    imp = sum(1 for x in d if better * x >= WITHIN)
    wor = sum(1 for x in d if better * x <= -WITHIN)
    return imp, wor


def headline(lab, R):
    S = R["summ"]
    k0 = sum(int(r["keep_0"]) for r in S.values())
    kf = sum(int(r["keep_final"]) for r in S.values())
    h0 = sum(int(r["hq_0"]) for r in S.values())
    hf = sum(int(r["hq_final"]) for r in S.values())
    changed = [m for m, r in S.items() if int(r["n_removed"] or 0) > 0]
    mbp = sum(int(r["bp_removed"] or 0) for r in S.values()) / 1e6
    st = Counter(r["status"] for r in S.values())
    why = Counter(r.get("why", "") for r in R["unapplied"])
    exempt = [r for r in R["removed"] if (r.get("reason") or "").startswith(CAP_EXEMPT)]
    # CheckM2 deltas over changed MAGs
    dcont = [fnum(S[m]["checkm2_contamination_final"]) - fnum(S[m]["checkm2_contamination_0"])
             for m in changed]
    dcomp = [fnum(S[m]["checkm2_completeness_final"]) - fnum(S[m]["checkm2_completeness_0"])
             for m in changed]
    dq = [a - 5 * b for a, b in zip(dcomp, dcont)]
    row = dict(label=lab, keep=f"{k0} → {kf}", hq=f"{h0} → {hf}", changed=len(changed),
               contigs=len(R["removed"]), mbp=f"{mbp:.2f}",
               status=", ".join(f"{k} {v}" for k, v in sorted(st.items())),
               unapplied=", ".join(f"{k or '?'} {v}" for k, v in sorted(why.items())) or "none",
               exempt=len(exempt), c2_cont=fmt(med(dcont)), c2_comp=fmt(med(dcomp)),
               c2_q=fmt(med(dq)), c2_cont_iw="%d/%d" % counts(dcont, -1))
    for s in ("iter0set", "finalset"):
        F = R["fixed"][s]
        if not F:
            row[s] = "not run"
            continue
        dd = [F[m]["vF"][1] - F[m]["v0"][1] for m in F if "v0" in F[m] and "vF" in F[m]]
        dc = [F[m]["vF"][0] - F[m]["v0"][0] for m in F if "v0" in F[m] and "vF" in F[m]]
        dqq = [a - 5 * b for a, b in zip(dc, dd)]
        imp, wor = counts(dd, -1)
        row[s] = (f"n {len(dd)}; contamination {fmt(med(dd))} ({imp} better, {wor} worse); "
                  f"completeness {fmt(med(dc))}; Q {fmt(med(dqq))}")
    return row


def per_mag(labels, runs):
    mags = sorted(set().union(*[set(R["summ"]) for R in runs]))
    lines = ["| MAG | " + " | ".join(
        f"{l}: status, Mbp removed, CheckM2 cont 0 → final, CheckM1 cont Δ (iter0 set), KEEP/HQ final"
        for l in labels) + " |", "|---|" + "---|" * len(labels)]
    for m in mags:
        cells, sig = [], set()
        for R in runs:
            r = R["summ"].get(m)
            if r is None:
                cells.append("–")
                continue
            F = (R["fixed"].get("iter0set") or {}).get(m, {})
            c1 = (F["vF"][1] - F["v0"][1]) if "v0" in F and "vF" in F else None
            kq = f"{'K' if r['keep_final'] == '1' else '-'}{'H' if r['hq_final'] == '1' else '-'}"
            cell = (f"{r['status']}, {int(r['bp_removed'] or 0) / 1e6:.2f}, "
                    f"{fnum(r['checkm2_contamination_0']):.1f} → "
                    f"{fnum(r['checkm2_contamination_final']):.1f}, {fmt(c1, 1)}, {kq}")
            cells.append(cell)
            sig.add((r["status"], r["bp_removed"], kq))
        if len(sig) > 1:            # only MAGs whose outcome differs between runs
            lines.append(f"| {m.split('__', 1)[-1]} | " + " | ".join(cells) + " |")
    return lines


def contig_diff(la, A, lb, B):
    ka = {(r["mag"], r["contig"]): r for r in A["removed"]}
    kb = {(r["mag"], r["contig"]): r for r in B["removed"]}
    out = []
    for name, x, y, src in ((f"removed only in {lb}", kb, ka, kb),
                            (f"removed only in {la}", ka, kb, ka)):
        keys = sorted(set(x) - set(y))
        bp = sum(int(src[k]["length"]) for k in keys)
        out.append(f"* {name}: {len(keys)} contigs, {bp / 1e6:.3f} Mbp")
        by = Counter(k[0].split("__", 1)[-1] for k in keys)
        if by:
            out.append("  * by MAG: " + ", ".join(f"{m} {n}" for m, n in by.most_common()))
        dec = Counter(src[k]["decision"] for k in keys)
        if dec:
            out.append("  * decisions: " + ", ".join(f"{d} {n}" for d, n in dec.most_common()))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+", help="label=run_dir")
    ap.add_argument("--out")
    a = ap.parse_args(argv)
    labels, runs = [], []
    for s in a.runs:
        lab, d = s.split("=", 1)
        labels.append(lab)
        runs.append(load(d))
    L = ["# Refine runs compared", ""]
    L += ["| run | KEEP | HQ | MAGs changed | contigs removed | Mbp removed | statuses | "
          "flagged but kept (why) | cap exemptions | CheckM2 Δcont median (better/worse) | "
          "CheckM2 Δcomp | CheckM2 ΔQ | CheckM1 fixed, iteration-0 set | CheckM1 fixed, final set |",
          "|---" * 14 + "|"]
    for lab, R in zip(labels, runs):
        h = headline(lab, R)
        L.append(f"| {h['label']} | {h['keep']} | {h['hq']} | {h['changed']} | {h['contigs']} | "
                 f"{h['mbp']} | {h['status']} | {h['unapplied']} | {h['exempt']} | "
                 f"{h['c2_cont']} ({h['c2_cont_iw']}) | {h['c2_comp']} | {h['c2_q']} | "
                 f"{h['iter0set']} | {h['finalset']} |")
    L += ["", "MAGs whose status, removed bp or final KEEP/HQ differ between the runs "
          "(K = KEEP, H = HQ):", ""] + per_mag(labels, runs)
    L += ["", "## Contig-level differences (pairs in the order given)", ""]
    for i in range(0, len(runs) - 1, 2):
        L.append(f"### {labels[i]} vs {labels[i + 1]}")
        L += contig_diff(labels[i], runs[i], labels[i + 1], runs[i + 1]) + [""]
    text = "\n".join(L) + "\n"
    if a.out:
        with open(a.out, "w") as fh:
            fh.write(text)
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
