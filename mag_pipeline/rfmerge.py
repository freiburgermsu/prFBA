"""mag_pipeline.rfmerge: add the refine-first genomes to a production run in a new run directory.

Andrew, 2026-12-26 10:44 PM CST (taxfold transcript 3952e96b): yes to adding the 265 genomes that the
refine-first round keeps (refine before DAS Tool, taxfold's all39_keep.tsv) to production, and to swapping
the one mixed genome (R2_restored_D_shore: mx1000_Q.Bin.046 in place of mb1500_Q.bin.11_sub). The production
run (runs/salterns_all/<S>.combined_031) is read and never written: every step below writes a new directory.

Per sample, three steps:

  plan   which genomes are added (keep table rows with keep True, the swap applied), from which FASTA, and
         what they share with the production bins. Added genome ids are '<sample>__rf.<bin>' (RF_PREFIX):
         one refine-first bin name equals a production bin's (R1_A_D1 maxbin2.Bin.075_sub) and ids are
         permanent downstream. Every production bin that shares a contig with an added genome gets an action
         (actions.tsv): 'withdraw' (the bin leaves; its contigs no added genome holds become unbinned) or
         'trim' (the bin keeps its other contigs and is re-evaluated in the prep run). Given --actions, the
         TSV must name exactly those bins; otherwise the plan proposes withdraw when the added genomes hold
         >= WITHDRAW_MIN_FRAC of the bin's bp, else trim. A bin production keeps (keep_final 1) is never
         touched: an added genome sharing a contig with one is refused. No contig is ever in two final bins.
  prep   one refine pass over exactly the added FASTAs, in a run of their own (<S>.rfprep): `refine
         --max-iter 0` with production's rule and parameters (no removal is applied, so the final FASTA is
         the added FASTA), then checkm1-final (checkm1-fixed is not run: it scores only MAGs whose contigs
         changed between iteration 0 and the final bins, none can with --max-iter 0, and the prep run has no
         iteration-0 CheckM1 to compare with; build checks both). The refine-first runs' per-iteration hits and
         synthetic genomes were deleted when taxfold cleaned them (rf39_stage.clean: synth, skani, bins,
         hits_mapped.json), and 31 of the genomes are DAS Tool subsets of the refined MAG their records
         describe; this pass gives every added genome step 1 (skani, references, synthetic genome), audit,
         CheckM2 + GUNC and CheckM1 records of its own final FASTA, made by today's code. A genome the audit
         would still prune finishes as MAX_ITER (unapplied_removals.tsv), and the keep rule is the production
         one (CheckM2 + GUNC, CheckM1 floor); both are reported next to taxfold's table.
  build  the merged run (<S>.rf): production's final MAGs minus the withdrawn ones plus the prep run's,
         each MAG keeping its own records. Production iteration k's records are copied to iter<k> and the
         prep run's iteration 0 to iter<PREP_ITER> (100), with the added MAGs' accepted_iteration set to it,
         so step 6 (recruit.load_final: hits_mapped.json, qc/qc.tsv, audit/panel.tsv at a MAG's accepted
         iteration) reads every MAG's own records. Copied per iteration: RECORD_FILES and the accepted MAGs'
         genomes in synth/ (iteration bins, skani and audit PAFs are not read after the loop and stay out).
         final/: bins, selection.json, manifest.json, refine_summary.tsv (production rows under the CheckM1
         floor, qc.checkm1_floor, unless --no-floor), membership.tsv, removed_contigs.tsv (production's rows
         of the kept MAGs; for an added genome, the removals of the refine-first arm MAG it came from, renamed,
         so step 6 does not recruit back what refinement took out; contigs DAS Tool trimmed after refinement
         are not listed: they are unbinned, as production's own DAS Tool trims are), trajectory.tsv,
         unapplied_removals.tsv, qc/checkm1/qa.tsv, REPORT.md. pipeline.json records refine, checkm1-final
         and checkm1-fixed as done by the merge (never `--adopt`: checkm1-fixed has no outputs to adopt and
         would re-finalize), so `pipeline run` starts at recruit. merge.json holds every input's stamp, the
         per-MAG source and the checks (contig-disjoint final bins, every added FASTA's contigs equal to the
         prep run's final bin, names unique).

A control build (--control) merges nothing: production's final MAGs and records only, no floor. Run from recruit
with today's code, it must give production's end tables back; whatever differs is code drift since production,
and the merged run is compared with the control, not with production.
"""
import collections
import glob
import hashlib
import json
import os
import shutil

from . import common as C
from . import runs as RU

STAGE = "rfmerge"
RF_PREFIX = "rf."
PREP_ITER = 100
HOME = os.path.expanduser("~")
PROD_ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs", "salterns_all")
PROD_SUFFIX = ".combined_031"
OUT_ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs", "salterns_rf")
RF_ROOT = os.path.join(HOME, "magp_refine_first")
RF_BASES = (os.path.join(RF_ROOT, "all39", "out"), os.path.join(RF_ROOT, "pilot"))
KEEP_TABLE = os.path.join(HOME, "Documents", "prFBA-taxfold", "mag_pipeline", "analysis", "refine_first",
                          "results", "all39_keep.tsv")
# Andrew 2026-12-26: the one mixed genome is replaced by its refined maxbin2 counterpart (taxfold's request;
# CheckM2 90.48 / 1.28, GUNC 0.10, CheckM1 84.75 / 1.19)
SWAPS = {"R2_restored_D_shore": {"out": "mb1500_Q.bin.11_sub", "in": "mx1000_Q.Bin.046",
                                 "fasta": os.path.join(RF_ROOT, "all39", "out", "R2_restored_D_shore", "run",
                                                       "F1.mx1000_Q", "final", "bins",
                                                       "R2_restored_D_shore__mx1000_Q.Bin.046.fa")}}
# per production iteration: what the stages after the loop read (recruit.load_final, fragments.pool_inputs)
# plus the iteration's own small records
RECORD_FILES = ("hits_mapped.json", "selection.json", "step1.json", "refine.json", "gate.json",
                "membership.tsv", "qc/qc.tsv", "audit/panel.tsv", "audit/mag_summary.tsv", "audit/audit.json")
FINAL_TABLES = ("refine_summary.tsv", "membership.tsv", "removed_contigs.tsv", "trajectory.tsv",
                "unapplied_removals.tsv")
MERGE_VERSION = 1
WITHDRAW_MIN_FRAC = 0.5
# the withdraw / trim rule above, and production's reference set kept (new fetches in a separate folder): Andrew
# 2026-12-28 1:15 AM CST, "3) sure yes" to taxfold's three refine-first decisions (transcript 3952e96b)
ACTIONS_APPROVAL = ("Andrew 2026-12-28 1:15 AM CST via taxfold (transcript 3952e96b): withdraw when the added "
                    f"genomes hold >= {WITHDRAW_MIN_FRAC} of the bin's bp, else trim")
NO_WRITE = (PROD_ROOT, RF_ROOT, os.path.join(HOME, "Documents", "prFBA-taxfold"))


# ------------------------------------------------------------------------------ helpers
def _guard(path):
    """Refuse a write under a production run, the refine-first area or taxfold's tree (and C's roots)."""
    C.check_writable(path)
    real = os.path.realpath(os.path.dirname(os.path.abspath(path)) or ".")
    for root in NO_WRITE:
        r = os.path.realpath(root)
        if real == r or real.startswith(r + os.sep):
            raise PermissionError(f"rfmerge never writes under {root}: {path}")
    return path


def _sha_set(names):
    return hashlib.sha256("\n".join(sorted(names)).encode()).hexdigest()


def _contigs(path):
    """{original contig id: length} of a FASTA (a '<mag>|' prefix is dropped)."""
    out = {}
    for name, _, seq in C.read_fasta(path):
        orig = C.split_contig_name(name)[1] if C.SEP in name else name
        if orig in out:
            raise ValueError(f"{path}: duplicate contig {orig}")
        out[orig] = len(seq)
    return out


def _stamp(path):
    st = os.stat(path)
    return {"path": os.path.abspath(path), "size": st.st_size, "mtime_ns": st.st_mtime_ns,
            "sha256": C.sha256_file(path)}


def prod_run(sample):
    return os.path.join(PROD_ROOT, sample + PROD_SUFFIX)


def _keep_rows(sample, table=KEEP_TABLE):
    return [r for r in C.read_tsv(table) if r["sample"] == sample and r["keep"] == "True"]


def _added_fasta(sample, row):
    for base in RF_BASES:
        p = os.path.join(base, sample, "eval", "fa", f"{row['hash']}.fa")
        if os.path.isfile(p):
            return p
    raise FileNotFoundError(f"{sample} {row['bin']}: no eval/fa/{row['hash']}.fa under {RF_BASES}")


def arm_source(sample, contigs, name=None):
    """The refine-first arm MAG an added genome came from: (run dir, mag, 'identical'|'das_subset') for the arm
    final bin with exactly its contigs, else the one holding all of them (DAS Tool trimmed the refined MAG). When
    several arm bins hold all of them, the one DAS Tool named it after: name (the keep table's bin) without its
    '_sub' suffix, which DAS Tool adds to a bin it trimmed. R2_A_H2O, 2026-12-28: maxbin2.Bin.035_sub (125 contigs)
    is in maxbin2.Bin.035 (126 contigs, arm F1.mx1000_prod) and in mx1000_Q.Bin.017 (445, arm F1.mx1000_Q); in the
    other 37 samples' plans every added genome's arm bin already had its keep-table name."""
    want = set(contigs)
    sub = []
    for base in RF_BASES:
        for f in sorted(glob.glob(os.path.join(base, sample, "run", "F1.*", "final", "bins", f"{sample}__*.fa"))):
            if "__ctx." in os.path.basename(f):
                continue
            have = set(_contigs(f))
            run = os.path.dirname(os.path.dirname(os.path.dirname(f)))
            if have == want:
                return run, C.fasta_stem(f), "identical"
            if want <= have:
                sub.append((len(have), run, C.fasta_stem(f)))
    if len(sub) == 1:
        return sub[0][1], sub[0][2], "das_subset"
    if name and len(sub) > 1:
        base = name[:-len("_sub")] if name.endswith("_sub") else name
        named = [x for x in sub if x[2] == C.mag_id(sample, base)]
        if len(named) == 1:
            return named[0][1], named[0][2], "das_subset"
    raise LookupError(f"{sample}: {len(sub)} arm bins hold the genome's {len(want)} contigs (want exactly one"
                      + (f", or one named after {name}" if name and len(sub) > 1 else "") + ")")


# ------------------------------------------------------------------------------ plan
def plan(sample, out_dir, *, table=KEEP_TABLE, actions=None):
    """plan.json, actions.tsv and bins_src/ under out_dir (a new directory): the added FASTAs as 'rf.<bin>.fa' and
    the trimmed production bins under their own names, original contig ids. actions: TSV (sample, mag, action
    'withdraw' or 'trim') naming exactly the production bins an added genome shares contigs with; without it the
    plan proposes withdraw at >= WITHDRAW_MIN_FRAC of the bin's bp held, else trim (recorded as proposed). A
    shared bin that production keeps is refused. Read-only towards production and the refine-first area."""
    out_dir = os.path.abspath(out_dir)
    _guard(os.path.join(out_dir, "plan.json"))
    if os.path.exists(os.path.join(out_dir, "plan.json")):
        raise FileExistsError(f"{out_dir}/plan.json exists: plans are not rewritten (use a new directory)")
    prun = prod_run(sample)
    pfin = os.path.join(prun, "final")
    summ = {r["mag"]: r for r in C.read_tsv(os.path.join(pfin, "refine_summary.tsv"))}
    prod = {C.fasta_stem(f): _contigs(f) for f in C.list_fastas(os.path.join(pfin, "bins"))}
    iter0 = {r["mag"] for r in C.read_tsv(os.path.join(RU.iter_dir(prun, 0), "membership.tsv"))}
    owner = collections.defaultdict(list)
    for m, cs in prod.items():
        for c in cs:
            owner[c].append(m)
    dup = sorted(c for c, ms in owner.items() if len(ms) > 1)
    if dup:
        raise ValueError(f"{sample}: production final bins share {len(dup)} contigs (e.g. {dup[:3]})")
    swap = SWAPS.get(sample)
    added, seen_contig = {}, {}
    for r in _keep_rows(sample, table):
        b, fa, swapped = r["bin"], _added_fasta(sample, r), None
        if swap and b == swap["out"]:
            b, fa, swapped = swap["in"], swap["fasta"], swap["out"]
        mag = C.mag_id(sample, RF_PREFIX + b)
        if mag in prod or mag in iter0 or mag in added:
            raise ValueError(f"{sample}: added id {mag} is taken")
        cs = _contigs(fa)
        for c in cs:
            if c in seen_contig:
                raise ValueError(f"{sample}: contig {c} in two added genomes ({seen_contig[c]}, {mag})")
            seen_contig[c] = mag
        run, arm_mag, how = arm_source(sample, cs, name=b)
        shared = collections.Counter(m for c in cs for m in owner.get(c, ()))
        added[mag] = {"bin": b, "swapped_from": swapped, "fasta": _stamp(fa), "n_contigs": len(cs),
                      "bp": sum(cs.values()), "contig_set_sha256": _sha_set(cs), "keep_row": r,
                      "arm_run": run, "arm_mag": arm_mag, "arm_relation": how,
                      "shares_with_production": {m: {"n": n, "bp": sum(cs[c] for c in cs if m in owner.get(c, ())),
                                                     "prod_n": len(prod[m]), "prod_bp": sum(prod[m].values()),
                                                     "prod_keep_final": summ.get(m, {}).get("keep_final")}
                                                 for m, n in sorted(shared.items())}}
    touched = collections.defaultdict(list)
    for mag, a in added.items():
        for m in a["shares_with_production"]:
            touched[m].append(mag)
    given = None
    if actions:
        given = {r["mag"]: r["action"] for r in C.read_tsv(actions) if r.get("sample", sample) == sample}
        bad = sorted(set(given) ^ set(touched))
        if bad:
            raise ValueError(f"{actions}: actions must name exactly the touched production bins; differ: {bad}")
    rows = []
    for m in sorted(touched):
        k = summ.get(m, {}).get("keep_final")
        if k in ("1", "True"):
            raise ValueError(f"{sample}: added genome(s) {touched[m]} share contigs with {m}, which production "
                             "keeps: not merged (send to taxfold for Andrew)")
        held = sum(added[a]["shares_with_production"][m]["bp"] for a in touched[m])
        frac = held / max(1, sum(prod[m].values()))
        act = (given or {}).get(m) or ("withdraw" if frac >= WITHDRAW_MIN_FRAC else "trim")
        if act not in ("withdraw", "trim"):
            raise ValueError(f"{m}: action {act!r} (withdraw or trim)")
        rest = sorted(set(prod[m]) - set(seen_contig))
        rows.append({"sample": sample, "mag": m, "action": act, "keep_final": k, "prod_n": len(prod[m]),
                     "prod_bp": sum(prod[m].values()), "shared_bp": held, "shared_frac_bp": round(frac, 4),
                     "added": ",".join(touched[m]), "unshared_contigs": len(rest),
                     "unshared_bp": sum(prod[m][c] for c in rest), "source": "given" if given else "proposed"})
    os.makedirs(os.path.join(out_dir, "bins_src"), exist_ok=False)
    c2b, trimmed = [], {}
    for mag, a in sorted(added.items()):
        recs = [(n, s) for n, _, s in C.read_fasta(a["fasta"]["path"])]
        recs = [(C.split_contig_name(n)[1] if C.SEP in n else n, s) for n, s in recs]
        name = RF_PREFIX + a["bin"]
        C.write_fasta(_guard(os.path.join(out_dir, "bins_src", f"{name}.fa")), recs)
        c2b += [(n, name) for n, _ in recs]
    for r in rows:
        if r["action"] != "trim":
            continue
        m = r["mag"]
        recs = [(C.split_contig_name(n)[1], s) for n, _, s in C.read_fasta(os.path.join(pfin, "bins", f"{m}.fa"))]
        recs = [(n, s) for n, s in recs if n not in seen_contig]
        name = m.split(C.MAG_SEP, 1)[1]
        C.write_fasta(_guard(os.path.join(out_dir, "bins_src", f"{name}.fa")), recs)
        c2b += [(n, name) for n, _ in recs]
        trimmed[m] = {"n_contigs": len(recs), "contig_set_sha256": _sha_set(n for n, _ in recs),
                      "removed": sorted(set(prod[m]) & set(seen_contig))}
    with C.atomic_open(_guard(os.path.join(out_dir, "contig2bin.tsv"))) as fh:
        for n, b in c2b:
            fh.write(f"{n}\t{b}\n")
    C.write_tsv(_guard(os.path.join(out_dir, "actions.tsv")), rows,
                ("sample", "mag", "action", "keep_final", "prod_n", "prod_bp", "shared_bp", "shared_frac_bp",
                 "added", "unshared_contigs", "unshared_bp", "source"))
    rec = {"version": MERGE_VERSION, "created": C.now_ct(), "sample": sample, "production_run": prun,
           "keep_table": _stamp(table), "rf_prefix": RF_PREFIX, "swap": swap, "added": added,
           "actions": {r["mag"]: r["action"] for r in rows}, "actions_source": actions or
           f"proposed: withdraw when added genomes hold >= {WITHDRAW_MIN_FRAC} of the bin's bp, else trim",
           "actions_approval": None if actions else ACTIONS_APPROVAL,
           "trimmed": trimmed, "code": C.code_provenance()}
    C.write_json(_guard(os.path.join(out_dir, "plan.json")), rec)
    C.log(f"{sample}: {len(added)} added; production bins sharing contigs: "
          f"{sum(r['action'] == 'withdraw' for r in rows)} to withdraw, {len(trimmed)} to trim", STAGE)
    return rec


# ------------------------------------------------------------------------------ prep
def prep(plan_dir, prep_run, *, run=False):
    """init the prep run (<S>.rfprep) from plan_dir/bins_src with production's other inputs (not its baseline QC,
    which is keyed by production's bin names). Returns the pipeline command that finishes it; run: also run it
    (python -m mag_pipeline <command>; a prep run already initialized is not initialized again, and `pipeline run`
    skips its finished stages) and raise if it fails."""
    p = C.read_json(os.path.join(plan_dir, "plan.json"))
    prun = p["production_run"]
    if not (run and os.path.isfile(os.path.join(prep_run, "run.json"))):
        pj = RU.load_run(prun)
        inputs = dict(pj["inputs"])
        for k in ("baseline_bins_tsv", "baseline_qc_dir"):
            inputs.pop(k, None)
        inputs.update(bins_src=os.path.join(os.path.abspath(plan_dir), "bins_src"),
                      contig2bin=os.path.join(os.path.abspath(plan_dir), "contig2bin.tsv"))
        _guard(os.path.join(prep_run, "run.json"))
        RU.init_run(prep_run, inputs)
    cmd = prep_command(prun, prep_run)
    if run:
        import subprocess
        import sys
        rc = subprocess.call([sys.executable, "-m", "mag_pipeline"] + cmd)
        if rc:
            raise RuntimeError(f"prep run {prep_run}: pipeline exited {rc}")
    return cmd


def prep_command(prun, prep_run):
    """The pipeline command that finishes a prep run: production's refine rule and parameters, --max-iter 0."""
    st = C.read_json(os.path.join(prun, "pipeline.json"))
    argv = st["stages"]["refine"]["argv"]
    rule = argv[argv.index("--rule") + 1]
    params = [argv[i + 1] for i, x in enumerate(argv) if x == "--param"]
    args = " ".join(f"--param {x}" for x in params) + " --max-iter 0"
    return ["pipeline", "run", "--run-dir", os.path.abspath(prep_run), "--rule", rule,
            "--args", f"refine={args}", "--until", "checkm1-final", "--no-reads"]


# ------------------------------------------------------------------------------ build
def _final(run):
    fin = os.path.join(run, "final")
    out = {"selection": C.read_json(os.path.join(fin, "selection.json")),
           "manifest": C.read_json(os.path.join(fin, "manifest.json")),
           "bins": {C.fasta_stem(f): f for f in C.list_fastas(os.path.join(fin, "bins"))},
           "qa": os.path.join(fin, "qc", "checkm1", "qa.tsv")}
    for t in FINAL_TABLES:
        p = os.path.join(fin, t)
        out[t] = (C.read_tsv(p), _header(p)) if os.path.isfile(p) else ([], None)
    return out


def _header(path):
    with open(path) as fh:
        return fh.readline().rstrip("\n").split("\t")


def _iters(run):
    return sorted(int(d[4:]) for d in os.listdir(run) if d.startswith("iter") and d[4:].isdigit())


def _copy_iteration(src, dst, mags):
    """RECORD_FILES of one iteration and the synth/ files of `mags` (the MAGs whose accepted genome it built)."""
    copied = []
    for rel in RECORD_FILES:
        s = os.path.join(src, rel)
        if os.path.isfile(s):
            d = _guard(os.path.join(dst, rel))
            os.makedirs(os.path.dirname(d), exist_ok=True)
            shutil.copy2(s, d)
            copied.append(rel)
    syn = os.path.join(src, "synth")
    n_syn = 0
    if os.path.isdir(syn) and mags:
        for root, _, files in os.walk(syn):
            for f in files:
                if _file_mag(f) in mags:
                    s = os.path.join(root, f)
                    d = _guard(os.path.join(dst, os.path.relpath(s, src)))
                    os.makedirs(os.path.dirname(d), exist_ok=True)
                    shutil.copy2(s, d)
                    n_syn += 1
    C.write_json(_guard(os.path.join(dst, "MERGED_FROM.json")),
                 {"source": os.path.abspath(src), "files": copied, "synth_files": n_syn,
                  "note": "records only: the iteration's bins, skani and audit PAFs are not copied"})
    return copied, n_syn


def _file_mag(name):
    """The MAG id a synth/ file belongs to: its name without the record extensions ('<mag>.json', ...)."""
    while True:
        stem, ext = os.path.splitext(name)
        if ext not in (".json", ".gz", ".tsv", ".fa", ".faa", ".fna", ".txt"):
            return name
        name = stem


def _qa_rows(path, mags):
    if not os.path.isfile(path):
        return None, []
    with open(path) as fh:
        head = fh.readline()
        rows = [l for l in fh if l.split("\t", 1)[0] in mags]
    return head, rows


def _arm_removals(added, new_mag):
    """removed_contigs.tsv rows of the refine-first arm MAG an added genome came from, renamed to the new id."""
    a = added[new_mag]
    p = os.path.join(a["arm_run"], "final", "removed_contigs.tsv")
    out = []
    if os.path.isfile(p):
        for r in C.read_tsv(p):
            if r["mag"] != a["arm_mag"]:
                continue
            orig = C.split_contig_name(r["contig"])[1]
            out.append(dict(r, mag=new_mag, contig=C.contig_name(new_mag, orig),
                            reason=f"refine-first arm {os.path.basename(a['arm_run'])} ({a['arm_mag']}): "
                                   f"{r.get('reason', '')}"))
    return out


def build(plan_dir, prep_run, out_run, *, floor=True, control=False):
    """The merged run (module docstring), with the plan's actions (withdraw / trim). control: merge nothing (the
    plan is read only for the sample and production run; nothing is added, withdrawn or trimmed, no floor)."""
    from . import qc as Q
    p = C.read_json(os.path.join(plan_dir, "plan.json"))
    sample, prun = p["sample"], p["production_run"]
    out_run = os.path.abspath(out_run)
    _guard(os.path.join(out_run, "run.json"))
    if os.path.exists(out_run):
        raise FileExistsError(f"{out_run} exists: the merge writes a new run directory only")
    acts = {} if control else dict(p["actions"])
    wd = {m for m, x in acts.items() if x == "withdraw"}
    trim = {m for m, x in acts.items() if x == "trim"}
    added = {} if control else p["added"]
    if control:
        floor = False
    P = _final(prun)
    summ_p = {r["mag"]: r for r in P["refine_summary.tsv"][0]}
    bad = sorted(m for m in acts if m not in P["bins"])
    if bad:
        raise ValueError(f"actions on MAGs that are not production final MAGs: {bad}")
    kept = sorted(m for m in acts if (summ_p.get(m) or {}).get("keep_final") in ("1", "True"))
    if kept:
        raise ValueError(f"refusing to withdraw or trim MAGs production keeps: {kept}")
    need = sorted({pm for a in added.values() for pm in a["shares_with_production"]} - set(acts))
    if need:
        raise ValueError(f"added genomes share contigs with production bins the plan has no action for: {need}")
    R, prep_stages = None, None
    from_prep = sorted(added) + sorted(trim)
    if from_prep:
        R = _final(prep_run)
        if set(R["bins"]) != set(from_prep):
            raise ValueError(f"prep run final MAGs {sorted(R['bins'])} != plan {from_prep}")
        pst = C.read_json(os.path.join(prep_run, "pipeline.json")).get("stages") or {}
        prep_stages = {s: (pst.get(s) or {}).get("status") for s in ("refine", "checkm1-final", "checkm1-fixed")}
        if prep_stages["refine"] != "done" or prep_stages["checkm1-final"] != "done":
            raise ValueError(f"prep run {prep_run}: refine and checkm1-final must be done: {prep_stages}")
        want = {m: a["contig_set_sha256"] for m, a in added.items()}
        want.update({m: t["contig_set_sha256"] for m, t in p["trimmed"].items()})
        for m in from_prep:
            if _sha_set(_contigs(R["bins"][m])) != want[m]:
                raise ValueError(f"{m}: the prep run's final contigs differ from the plan's FASTA (refine removed "
                                 "contigs although --max-iter 0?)")
        b0 = RU.bins_dir(prep_run, 0)
        moved = sorted(m for m in from_prep if set(_contigs(os.path.join(b0, f"{m}.fa")))
                       != set(_contigs(R["bins"][m])))
        if moved:
            raise ValueError(f"prep run: {moved} changed between iteration 0 and the final bins (--max-iter 0?)")
    keep_p = sorted(m for m in P["bins"] if m not in acts)
    final_mags = keep_p + from_prep
    owner, owner_len = {}, {}
    for m in final_mags:
        f = P["bins"][m] if m in keep_p else R["bins"][m]
        for c, L in _contigs(f).items():
            if c in owner:
                raise ValueError(f"contig {c} in {owner[c]} and {m}")
            owner[c], owner_len[c] = m, L
    tmp = out_run + f".tmp.{os.getpid()}"
    _guard(os.path.join(tmp, "x"))
    os.makedirs(tmp)
    try:
        _write_merged(tmp, out_run, p, prun, prep_run, P, R, keep_p, added, trim, wd, floor, control, Q,
                      owner, owner_len, prep_stages=prep_stages)
        os.replace(tmp, out_run)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    C.log(f"{sample}: merged run {out_run}: {len(keep_p)} production MAGs as they were, {len(trim)} trimmed, "
          f"{len(wd)} withdrawn, {len(added)} added", STAGE)
    return C.read_json(os.path.join(out_run, "merge.json"))


def _write_merged(tmp, out_run, p, prun, prep_run, P, R, keep_p, added, trim, wd, floor, control, Q, owner,
                  owner_len, prep_stages=None):
    fin = os.path.join(tmp, "final")
    os.makedirs(os.path.join(fin, "bins"))
    from_prep = sorted(added) + sorted(trim)
    acc_p = {m: int(P["selection"][m].get("accepted_iteration", 0) or 0) for m in keep_p}
    iters = {}
    for k in _iters(prun):
        iters[f"iter{k}"] = _copy_iteration(RU.iter_dir(prun, k), os.path.join(tmp, f"iter{k}"),
                                            {m for m in keep_p if acc_p[m] == k})
    if from_prep:
        if PREP_ITER in _iters(prun):
            raise ValueError(f"{prun} has an iter{PREP_ITER}")
        if _iters(prep_run) != [0]:
            raise ValueError(f"{prep_run}: iterations {_iters(prep_run)}, want [0] (--max-iter 0)")
        iters[f"iter{PREP_ITER}"] = _copy_iteration(RU.iter_dir(prep_run, 0),
                                                    os.path.join(tmp, f"iter{PREP_ITER}"), set(from_prep))
    for m in keep_p:
        shutil.copy2(P["bins"][m], os.path.join(fin, "bins", f"{m}.fa"))
    for m in from_prep:
        shutil.copy2(R["bins"][m], os.path.join(fin, "bins", f"{m}.fa"))
    meta = _merge_meta(p, prep_run, wd, trim, floor, control)
    sel = {m: P["selection"][m] for m in keep_p}
    man = {"_meta": dict(P["manifest"].get("_meta") or {}, merged=meta)}
    man.update({m: P["manifest"][m] for m in keep_p if m in P["manifest"]})
    for m in from_prep:
        sel[m] = dict(R["selection"][m], accepted_iteration=PREP_ITER, merged_from=prep_run)
        if m in R["manifest"]:
            man[m] = dict(R["manifest"][m], accepted_iteration=PREP_ITER)
    C.write_json(os.path.join(fin, "selection.json"), sel)
    C.write_json(os.path.join(fin, "manifest.json"), man)
    floored, keep_set, prep_set = [], set(keep_p), set(from_prep)
    for t in FINAL_TABLES:
        rows_p, head = P[t]
        rows_r, head_r = R[t] if R else ([], None)
        if head is None and head_r is None:
            continue
        head = list(head or head_r) + [c for c in (head_r or []) if c not in (head or [])]
        # production rows of the MAGs kept as they were; a trimmed MAG keeps production's refine removals
        keep_rows_of = keep_set | (set(trim) if t == "removed_contigs.tsv" else set())
        rows = [r for r in rows_p if r.get("mag") in keep_rows_of]
        if "iteration" in head and t != "refine_summary.tsv":
            rows_r = [dict(r, iteration=str(PREP_ITER)) for r in rows_r]
        if t == "refine_summary.tsv" and floor:
            rows = [_floor_row(r, Q, floored) for r in rows]
        if t == "removed_contigs.tsv":
            for m in added:
                rows_r = rows_r + _arm_removals(added, m)
        rows += [r for r in rows_r if r.get("mag") in prep_set]
        C.write_tsv(os.path.join(fin, t), rows, head)
    head, qrows = _qa_rows(P["qa"], keep_set)
    if R:
        hr, rr = _qa_rows(R["qa"], prep_set)
        head = head or hr
        qrows += rr
    if head:
        os.makedirs(os.path.join(fin, "qc", "checkm1"))
        with open(os.path.join(fin, "qc", "checkm1", "qa.tsv"), "w") as fh:
            fh.write(head + "".join(qrows))
    rj = RU.load_run(prun)
    mags = {}
    for c, m in owner.items():
        d = mags.setdefault(m, {"n_contigs": 0, "bp": 0})
        d["n_contigs"] += 1
        d["bp"] += owner_len[c]
    rj.update(run_id=os.path.basename(out_run), created=C.now_ct(), n_mags=len(mags),
              mags={m: mags[m] for m in sorted(mags)}, merged=meta)
    C.write_json(os.path.join(tmp, "run.json"), rj)
    # log: the merge record stands in for the stage log (pipeline.write_report needs a path)
    rec = {"status": "done", "merged": C.now_ct(), "argv": None, "exit": None,
           "log": os.path.join(out_run, "merge.json"),
           "note": "made by rfmerge.build (merge.json), not by the stage"}
    C.write_json(os.path.join(tmp, "pipeline.json"),
                 {"run_dir": out_run, "created": C.now_ct(), "updated": C.now_ct(), "attempts": [], "runs": [],
                  "stages": {s: dict(rec) for s in ("refine", "checkm1-final", "checkm1-fixed")}})
    summ_p = {r["mag"]: r for r in P["refine_summary.tsv"][0]}
    report = [f"# Merged run {os.path.basename(out_run)}", "",
              f"Made by mag_pipeline.rfmerge.build on {C.now_ct()} from {prun}"
              + (f" and {prep_run}" if from_prep else "") + (" (control: nothing merged)" if control else "") + ".",
              "", f"- production MAGs as they were: {len(keep_p)}; trimmed: {len(trim)}; withdrawn: {len(wd)}; "
              f"added: {len(added)}",
              f"- CheckM1 floor on production rows: {bool(floor)}; MAGs it takes out of keep: "
              f"{', '.join(floored) or 'none'}", ""]
    for m in sorted(added):
        a = added[m]
        report.append(f"- added {m}: {a['n_contigs']} contigs, {a['bp']} bp, from {a['arm_mag']} "
                      f"({a['arm_relation']})" + (f", in place of {a['swapped_from']}" if a["swapped_from"] else ""))
    for m in sorted(trim):
        report.append(f"- trimmed {m}: {len(p['trimmed'][m]['removed'])} contigs to added genomes "
                      f"(keep_final {summ_p.get(m, {}).get('keep_final')}; re-evaluated in the prep run)")
    for m in sorted(wd):
        report.append(f"- withdrawn {m} (keep_final {summ_p.get(m, {}).get('keep_final')})")
    with open(os.path.join(fin, "REPORT.md"), "w") as fh:
        fh.write("\n".join(report) + "\n")
    C.write_json(os.path.join(tmp, "merge.json"), {
        **meta, "out_run": out_run, "iterations": iters,
        "final_mags": {m: ("production" if m in keep_set else ("trimmed" if m in trim else "added"))
                       for m in sorted(owner_len and set(owner.values()))},
        "floored": floored,
        "checks": {"contig_disjoint": True, "n_final_contigs": len(owner),
                   "prep_contigs_equal_plan": bool(from_prep), "names_unique": True},
        "prep_stages": prep_stages,
        "prep_checkm1_fixed": (None if prep_stages is None else
                               "not needed: checkm1-fixed scores only MAGs whose contigs changed between iteration "
                               "0 and the final bins; none did in the prep run (--max-iter 0, checked)"),
        "code": C.code_provenance()})


def _floor_row(r, Q, floored):
    def flag(v):
        return True if v in ("1", "True") else (False if v in ("0", "False") else None)
    out = dict(r)
    for sfx in ("0", "final"):
        k, hq = flag(r.get(f"keep_{sfx}")), flag(r.get(f"hq_{sfx}"))
        k2, hq2 = Q.checkm1_floor(k, hq, r.get(f"checkm1_completeness_{sfx}"))
        if (k2, hq2) != (k, hq):
            out[f"keep_{sfx}"] = "" if k2 is None else str(int(k2))
            out[f"hq_{sfx}"] = "" if hq2 is None else str(int(hq2))
            if sfx == "final":
                floored.append(r["mag"])
    return out


def _merge_meta(p, prep_run, wd, trim, floor, control):
    return {"version": MERGE_VERSION, "sample": p["sample"], "production_run": p["production_run"],
            "prep_run": None if control else os.path.abspath(prep_run), "control": control,
            "plan": p.get("created"), "rf_prefix": RF_PREFIX, "prep_iteration": PREP_ITER,
            "withdrawn": sorted(wd), "trimmed": sorted(trim), "actions_source": p.get("actions_source"),
            "checkm1_floor": bool(floor),
            "approval": "Andrew 2026-12-26 10:44 PM CST via taxfold (transcript 3952e96b)",
            "actions_approval": p.get("actions_approval")}


# ------------------------------------------------------------------------------ CLI
def add_cli(sub):
    p = sub.add_parser("rf-merge", help="add the refine-first genomes to a production run (new run dirs)")
    s = p.add_subparsers(dest="rf_cmd", required=True)
    a = s.add_parser("plan")
    a.add_argument("--sample", required=True)
    a.add_argument("--out", required=True, help="new plan directory")
    a.add_argument("--table", default=KEEP_TABLE)
    a.add_argument("--actions", help="TSV (sample, mag, action withdraw|trim) for the shared production bins")
    a.set_defaults(fn=lambda x: print(json.dumps({k: v for k, v in plan(x.sample, x.out, table=x.table,
                                                                        actions=x.actions).items()
                                                  if k in ("sample", "actions", "actions_source")}, indent=1)))
    b = s.add_parser("prep")
    b.add_argument("--plan", required=True)
    b.add_argument("--run-dir", required=True)
    b.add_argument("--run", action="store_true", help="also run the pipeline command (exit nonzero if it fails)")
    b.set_defaults(fn=lambda x: print(json.dumps(prep(x.plan, x.run_dir, run=x.run))))
    c = s.add_parser("build")
    c.add_argument("--plan", required=True)
    c.add_argument("--prep-run", required=True)
    c.add_argument("--run-dir", required=True)
    c.add_argument("--no-floor", action="store_true")
    c.add_argument("--control", action="store_true", help="merge nothing (code-drift control)")
    c.set_defaults(fn=lambda x: print(json.dumps(build(x.plan, x.prep_run, x.run_dir, floor=not x.no_floor,
                                                       control=x.control)["checks"])))
