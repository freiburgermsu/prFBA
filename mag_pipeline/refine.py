"""Steps 4-5 (DESIGN section 5): prune, rebuild, re-QC and re-audit until no contig is flagged.

Iteration k runs five phases, each leaving a marker so an interrupted run resumes where it
stopped (state in <run_dir>/refine_state.json):

  step1  synth.run_step1 for the MAGs proposed in k (every MAG at k = 0); the rest are carried
  qc     qc.run_qc (CheckM2 --allmodels, GUNC) for the same MAGs
  gate   k > 0: qc.gate of each proposal against the MAG's accepted version. A rejected proposal
         is reverted in place (iter<k> keeps the accepted version; the proposal moves to
         iter<k>/rejected/) and the MAG is frozen (FROZEN_QC), so iter<k> is always a consistent
         snapshot of the accepted MAGs
  audit  contig_audit.audit_iteration of the active MAGs: every MAG at k = 0, afterwards the
         proposals accepted at k
  prune  iter<k+1>/bins = active MAGs without their REMOVE_* contigs + hard links of the rest;
         stops when nothing is removed or k = max_iter

A contig removed from a MAG never returns to it (each iteration is built from the accepted
versions), so the loop terminates. finalize() writes final/ (DESIGN 5.5) and REPORT.md.
"""
import collections
import json
import math
import os
import shutil

from . import common as C
from . import runs as RU

STATE = RU.RUN_STATE        # 'refine_state.json', named once in runs (loop_state, init_run)
PHASES = ("step1", "qc", "gate", "audit", "prune")
FINAL_STATUSES = ("CONVERGED", "FROZEN_QC", "IDENTITY_CONFLICT", "MINORITY_ANCHOR", "FLOOR",
                  "MAX_ITER", "ABSTAINED_NO_CHANGE")
# statuses whose genome is flagged in final/manifest.json and final/selection.json
# ('audit_status' plus the flag 'audit_status:<status>'): the reference evidence cannot say
# which organism the MAG is (DESIGN 4.3, 4.5)
FLAGGED_STATUSES = ("MINORITY_ANCHOR", "IDENTITY_CONFLICT")
REMOVED_COLUMNS = ("mag", "contig", "length", "iteration", "decision", "rule", "reason")
UNAPPLIED_COLUMNS = REMOVED_COLUMNS + ("why",)
SUMMARY_COLUMNS = (
    "mag", "status", "iterations", "n_contigs_0", "bp_0", "n_contigs_final", "bp_final",
    "n_removed", "bp_removed", "ref_0", "ref_final", "tier_0", "tier_final",
    "checkm2_model_0",
    "checkm2_completeness_0", "checkm2_contamination_0",
    "checkm2_completeness_final", "checkm2_contamination_final",
    "gunc_pass_0", "gunc_pass_final", "gunc_css_0", "gunc_css_final",
    "checkm1_completeness_0", "checkm1_contamination_0",
    "checkm1_completeness_final", "checkm1_contamination_final",
    "keep_0", "keep_final", "hq_0", "hq_final",
)
TRAJECTORY_COLUMNS = (
    "mag", "iteration", "version", "accepted", "n_contigs", "bp", "ref", "tier",
    "checkm2_model", "checkm2_completeness", "checkm2_contamination", "q",
    "gunc_pass", "gunc_css", "gate_reason", "audit_status", "n_flagged", "n_removed",
    "bp_removed",
)
WITHIN_ERROR = 2.0          # CheckM2 MAE is about 1-3 points: smaller deltas are not resolved


# ----------------------------------------------------------------------------- helpers
def _num(v):
    if v is None or v == "":
        return None
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return None if x != x else x


def _bool(v):
    if v in (True, 1, "1", "True", "true"):
        return True
    if v in (False, 0, "0", "False", "false"):
        return False
    return None


def _norm(obj):
    """JSON round trip, so tuples and lists (and int/float keys) compare equal."""
    return json.loads(json.dumps(obj, sort_keys=True, default=str))


def _anchor(sel_rec):
    s = (sel_rec or {}).get("selected") or []
    return str(s[0]["genome_id"]) if s else None


def _fasta_stats(path):
    n = bp = 0
    for _, _, seq in C.read_fasta(path):
        n += 1
        bp += len(seq)
    return n, bp


def _q(completeness, contamination, w=5.0):
    if completeness is None or contamination is None:
        return None
    return completeness - w * contamination


def state_path(run_dir):
    return os.path.join(run_dir, STATE)


def load_state(run_dir):
    p = state_path(run_dir)
    return C.read_json(p) if os.path.exists(p) else None


def _save(run_dir, st):
    st["updated"] = C.now_ct()
    C.write_json(state_path(run_dir), st)


class _Cache:
    """Per-iteration JSON/QC readers (the loop re-reads the same files many times)."""

    def __init__(self, run_dir):
        self.run_dir, self._j, self._qc = run_dir, {}, {}

    def json(self, k, rel):
        key = (k, rel)
        if key not in self._j:
            self._j[key] = C.read_json(os.path.join(RU.iter_dir(self.run_dir, k), rel))
        return self._j[key]

    def qc(self, k):
        if k not in self._qc:
            from . import qc as Q
            self._qc[k] = Q.read_qc(self.run_dir, k)
        return self._qc[k]

    def drop(self, k):
        self._j = {key: v for key, v in self._j.items() if key[0] != k}
        self._qc.pop(k, None)


# ----------------------------------------------------------------------------- phases
def _phase_step1(run_dir, st, s):
    from . import synth as S
    k, proposed = st["k"], st["proposed"]
    it = RU.iter_dir(run_dir, k)
    marker = os.path.join(it, "step1.json")
    man = os.path.join(it, "synth", "manifest.json")
    if os.path.exists(marker) and os.path.exists(man):
        searched = C.read_json(man)["_meta"].get("searched")
        if sorted(searched) != sorted(proposed):
            raise RuntimeError(f"iter{k}/step1.json searched {len(searched)} MAGs, the loop "
                               f"proposes {len(proposed)}: the run dir does not match its state")
        C.log(f"iter{k}: step 1 already done ({len(proposed)} MAGs)", "refine")
        return
    for partial in ("skani", "synth"):           # a crash before step1.json: start step 1 over
        d = os.path.join(it, partial)
        if os.path.isdir(d):
            C.log(f"iter{k}: removing partial step-1 output {d}", "refine")
            shutil.rmtree(d)
    S.run_step1(run_dir, k, mags=None if k == 0 else proposed, topk=s["topk"],
                threads=s["threads"], knobs=s["knobs"] or None)


def _phase_qc(run_dir, st, s):
    from . import qc as Q
    Q.run_qc(run_dir, st["k"], mags=st["proposed"], threads=s["threads"], gunc=s["gunc"])


def _revert(run_dir, k, mag, j):
    """Put MAG `mag`'s accepted version (iteration j) back into iteration k: the proposal's
    FASTA and step-1 records move to iter<k>/rejected/. Idempotent."""
    it = RU.iter_dir(run_dir, k)
    rej = os.path.join(it, "rejected")
    os.makedirs(os.path.join(rej, "bins"), exist_ok=True)
    cur = os.path.join(RU.bins_dir(run_dir, k), f"{mag}.fa")
    moved = os.path.join(rej, "bins", f"{mag}.fa")
    if not os.path.exists(moved):
        C.check_writable(moved)
        os.replace(cur, moved)
    if os.path.exists(cur):
        os.remove(cur)
    RU.carry_forward(RU.bins_dir(run_dir, j), RU.bins_dir(run_dir, k), [mag])
    for rel in ("selection.json", "hits_mapped.json", os.path.join("synth", "manifest.json")):
        cur_p = os.path.join(it, rel)
        acc = C.read_json(os.path.join(RU.iter_dir(run_dir, j), rel))
        now = C.read_json(cur_p)
        rp = os.path.join(rej, os.path.basename(rel))
        saved = C.read_json(rp) if os.path.exists(rp) else {}
        if mag not in saved:
            saved[mag] = now[mag]
            C.write_json(rp, saved)
        rec = dict(acc[mag])
        if rel != "hits_mapped.json":
            rec["carried_from"] = acc[mag].get("carried_from") or f"iter{j}"
        rec["reverted_from"] = f"iter{k}"
        now[mag] = rec
        C.write_json(cur_p, now)


def _phase_gate(run_dir, st, s, cache):
    from . import qc as Q
    k, proposed = st["k"], st["proposed"]
    it = RU.iter_dir(run_dir, k)
    if k == 0:
        for m in proposed:
            st["accepted"][m] = 0
        st["active"] = sorted(proposed)
        return
    gp = os.path.join(it, "gate.json")
    if os.path.exists(gp):
        g = C.read_json(gp)
        res = g["gate"]
    else:
        new = cache.qc(k)
        res = {}
        for m in proposed:
            j = st["accepted"][m]
            prev = cache.qc(j).get(m)
            if prev is None or m not in new:
                res[m] = {"accepted": False, "against_iteration": j,
                          "reason": "missing QC row"}
                continue
            ok, detail = Q.gate(prev, new[m], s["gate"] or None)
            res[m] = {"accepted": ok, "against_iteration": j, **detail}
    for m in proposed:
        if not res[m]["accepted"]:
            _revert(run_dir, k, m, res[m]["against_iteration"])
    cache.drop(k)
    if not os.path.exists(gp):
        RU.write_membership(RU.bins_dir(run_dir, k), os.path.join(it, "membership.tsv"))
        C.write_json(gp, {"iteration": k, "created": C.now_ct(), "gate_params": s["gate"],
                          "gate": res})
    acc = sorted(m for m in proposed if res[m]["accepted"])
    rej = sorted(m for m in proposed if not res[m]["accepted"])
    for m in acc:
        st["accepted"][m] = k
    for m in rej:
        st["status"][m] = "FROZEN_QC"
    st["active"] = acc
    C.log(f"iter{k}: gate accepted {len(acc)}, rejected {len(rej)}"
          + (f" ({', '.join(rej)})" if rej else ""), "refine")


def _phase_audit(run_dir, st, s):
    from . import contig_audit as A
    k, active = st["k"], st["active"]
    if not active:
        return
    aj = os.path.join(RU.iter_dir(run_dir, k), "audit", "audit.json")
    # the settings' overrides (the CLI's contig_audit.parse_params output, recorded in
    # refine_state.json) merged as audit_iteration merges them into audit.json['params']
    want = _norm({**A.DEFAULT_PARAMS, **(s["params"] or {})})
    if os.path.exists(aj):
        prev = C.read_json(aj)
        if sorted(prev.get("audited", [])) == sorted(active) and prev.get("rule") == s["rule"] \
                and _norm(prev.get("params")) == want \
                and prev.get("audit_version") == A.AUDIT_VERSION:
            C.log(f"iter{k}: audit already done ({len(active)} MAGs)", "refine")
            return
    A.audit_iteration(run_dir, k, mags=active, rule=s["rule"], params=s["params"] or None,
                      threads=s["threads"])


def _terminal_status(summary, rounds):
    guard = summary.get("guard") or ""
    if guard in ("IDENTITY_CONFLICT", "MINORITY_ANCHOR", "FLOOR"):
        return guard
    if summary.get("mag_status") == "abstained" and rounds == 0:
        return "ABSTAINED_NO_CHANGE"
    return "CONVERGED"


def _phase_prune(run_dir, st, s):
    k, active = st["k"], st["active"]
    it = RU.iter_dir(run_dir, k)
    removals, summaries = collections.defaultdict(list), {}
    if active:
        summaries = {r["mag"]: r for r in C.read_tsv(os.path.join(it, "audit",
                                                                   "mag_summary.tsv"))}
        capped = set()
        for r in C.read_tsv(os.path.join(it, "audit", "contig_evidence.tsv")):
            if r["mag"] in active and r["decision"].startswith("REMOVE"):
                removals[r["mag"]].append(r)
            elif r["mag"] in active and r["decision"] == "KEEP_CAPPED":
                capped.add(r["mag"])
        # the cap holds contigs back only after a removal in the same MAG (contig_audit.decide),
        # so a MAG never finishes with capped contigs pending
        bad = sorted(capped - set(removals))
        if bad:
            raise RuntimeError(f"iter{k}: KEEP_CAPPED without any removal in {', '.join(bad)}: "
                               f"the audit table predates the prefix cap (2026-12-03); "
                               f"delete iter{k}/audit/{{contig_evidence,mag_summary}}.tsv and "
                               f"audit.json, keep the PAFs, and resume")
    to_prune, finished = [], {}
    for m in active:
        if removals.get(m):
            if k < s["max_iter"]:
                to_prune.append(m)
            else:
                finished[m] = "MAX_ITER"
        else:
            finished[m] = _terminal_status(summaries.get(m, {}), st["rounds"].get(m, 0))
    st["status"].update(finished)
    stop = None
    if not to_prune:
        stop = "max_iter" if any(v == "MAX_ITER" for v in finished.values()) else "converged"
    gate = C.read_json(os.path.join(it, "gate.json"))["gate"] \
        if os.path.exists(os.path.join(it, "gate.json")) else {}
    # the record's statuses: every MAG that finished in k, the gate's rejections (FROZEN_QC,
    # set by _phase_gate) included (DESIGN 5.1, 5.4)
    frozen = {m: "FROZEN_QC" for m, g in gate.items() if not g.get("accepted")}
    record = {
        "iteration": k, "created": C.now_ct(), "audited": active,
        "removed": {m: [r["contig"] for r in removals[m]] for m in to_prune},
        "bp_removed": {m: int(sum(_num(r["length"]) for r in removals[m])) for m in to_prune},
        "gate": gate, "statuses": {**frozen, **finished}, "stop_reason": stop,
    }
    if to_prune:
        nxt = RU.iter_dir(run_dir, k + 1)
        if os.path.exists(os.path.join(nxt, "step1.json")):
            raise RuntimeError(f"iter{k + 1} already has step-1 output but the state says "
                               f"iter{k} was not pruned yet: refusing to overwrite")
        nb = RU.bins_dir(run_dir, k + 1)
        if os.path.isdir(nb):
            shutil.rmtree(nb)                      # partial from an interrupted prune
        os.makedirs(nb)
        cur = RU.bins_dir(run_dir, k)
        for m in RU.list_mags(cur):
            if m in to_prune:
                RU.write_pruned(cur, nb, m, [r["contig"] for r in removals[m]])
            else:
                RU.carry_forward(cur, nb, [m])
        RU.write_membership(nb, os.path.join(nxt, "membership.tsv"))
    C.write_json(os.path.join(it, "refine.json"), record)
    st["history"].append({
        "iteration": k, "proposed": len(st["proposed"]), "accepted": len(active),
        "rejected": sorted(m for m, g in gate.items() if not g.get("accepted")),
        "audited": len(active), "pruned": len(to_prune),
        "contigs_removed": sum(len(removals[m]) for m in to_prune),
        "bp_removed": sum(record["bp_removed"].values()),
    })
    if to_prune:
        for m in to_prune:
            st["rounds"][m] = st["rounds"].get(m, 0) + 1
        st["k"], st["proposed"], st["active"] = k + 1, sorted(to_prune), []
        C.log(f"iter{k}: pruned {len(to_prune)} MAGs "
              f"({sum(record['bp_removed'].values()) / 1e6:.2f} Mbp); next iter{k + 1}",
              "refine")
    else:
        st["stop_reason"] = stop
        C.log(f"iter{k}: nothing more to remove; stop ({stop})", "refine")
    return bool(to_prune)


# ----------------------------------------------------------------------------- driver
def refine(run_dir, *, max_iter=5, rule=None, params=None, gate_params=None, threads=16,
           gunc=True, topk=100, knobs=None):
    """Run (or resume) the loop on run_dir, then finalize(). Returns the state."""
    from . import contig_audit as A
    run_dir = os.path.abspath(run_dir)
    settings = _norm({"rule": rule or A.DEFAULT_RULE, "params": params or {},
                      "gate": gate_params or {}, "max_iter": max_iter, "gunc": gunc,
                      "topk": topk, "knobs": knobs or {}})
    st = load_state(run_dir)
    if st is None:
        mags = RU.list_mags(RU.bins_dir(run_dir, 0))
        if not mags:
            raise FileNotFoundError(f"no MAGs in {RU.bins_dir(run_dir, 0)}")
        st = {"settings": settings, "k": 0, "phase": "step1", "proposed": sorted(mags),
              "accepted": {}, "active": [], "status": {}, "rounds": {m: 0 for m in mags},
              "history": [], "stop_reason": None, "started": C.now_ct(),
              "code": C.code_provenance()}
        _save(run_dir, st)
    elif _norm({kk: v for kk, v in st["settings"].items() if kk != "threads"}) != settings:
        raise ValueError(f"{state_path(run_dir)} was started with other settings "
                         f"({st['settings']}); use a new run dir (clone-run) to change them")
    s = dict(settings, threads=threads)
    cache = _Cache(run_dir)
    while st["phase"] != "done":
        ph = st["phase"]
        C.log(f"iter{st['k']}: phase {ph}", "refine")
        if ph == "step1":
            _phase_step1(run_dir, st, s)
            st["phase"] = "qc"
        elif ph == "qc":
            _phase_qc(run_dir, st, s)
            st["phase"] = "gate"
        elif ph == "gate":
            _phase_gate(run_dir, st, s, cache)
            st["phase"] = "audit"
        elif ph == "audit":
            _phase_audit(run_dir, st, s)
            st["phase"] = "prune"
        elif ph == "prune":
            more = _phase_prune(run_dir, st, s)
            st["phase"] = "step1" if more else "done"
        else:
            raise ValueError(f"unknown phase {ph}")
        _save(run_dir, st)
    finalize(run_dir, st)
    return st


# ----------------------------------------------------------------------------- final
def _bootstrap_median(xs, n=10000, seed=0):
    import numpy as np
    a = np.asarray(xs, dtype=float)
    if len(a) < 2:
        return None, None
    rng = np.random.default_rng(seed)
    meds = np.median(a[rng.integers(0, len(a), size=(n, len(a)))], axis=1)
    return float(np.percentile(meds, 2.5)), float(np.percentile(meds, 97.5))


def _wilcoxon(xs):
    """Two-sided paired Wilcoxon signed-rank p on the deltas (zeros dropped); None if < 6."""
    nz = [x for x in xs if abs(x) > 1e-12]
    if len(nz) < 6:
        return None
    try:
        from scipy.stats import wilcoxon
    except ImportError:
        return None
    return float(wilcoxon(nz).pvalue)


def finalize(run_dir, st=None):
    """final/ outputs (DESIGN 5.5) from the state and the iteration directories."""
    from . import qc as Q
    run_dir = os.path.abspath(run_dir)
    st = st or load_state(run_dir)
    if st is None or st.get("phase") != "done":
        raise RuntimeError("the refine loop has not finished; run `refine` first")
    cache = _Cache(run_dir)
    fin = os.path.join(run_dir, "final")
    fbins = os.path.join(fin, "bins")
    if os.path.isdir(fbins):
        shutil.rmtree(fbins)
    os.makedirs(fbins)
    mags = RU.list_mags(RU.bins_dir(run_dir, 0))
    acc = st["accepted"]
    last_k = st["k"]

    # accepted versions: FASTA, selection, manifest
    sel_f, man_f = {}, {}
    for m in mags:
        j = acc[m]
        RU.carry_forward(RU.bins_dir(run_dir, j), fbins, [m])
        sel_f[m] = dict(cache.json(j, "selection.json")[m], accepted_iteration=j)
        man_f[m] = dict(cache.json(j, os.path.join("synth", "manifest.json"))[m],
                        accepted_iteration=j)
        status = st["status"].get(m)
        if status in FLAGGED_STATUSES:     # DESIGN 4.3: reported, genome flagged, not pruned
            flag = f"audit_status:{status}"
            for e in (sel_f[m], man_f[m]):            # new lists: the cached records stay as read
                e["audit_status"] = status
                e["flags"] = [f for f in e.get("flags") or [] if f != flag] + [flag]
    C.write_json(os.path.join(fin, "selection.json"), sel_f)
    C.write_json(os.path.join(fin, "manifest.json"), {
        "_meta": {"stage": "mag_pipeline refine final", "created": C.now_ct(),
                  "settings": st["settings"], "iterations": last_k + 1,
                  "stop_reason": st["stop_reason"],
                  # which keep rule wrote refine_summary.tsv (a record only: nothing reruns on it)
                  "keep_rule": {"checkm1_min_completeness": Q.KEEP_MIN_CHECKM1_COMPLETENESS},
                  "note": "each entry points into the iteration that built the genome; "
                          "accepted_iteration is the iteration of the MAG's accepted FASTA",
                  "code": C.code_provenance()},          # the code that wrote final/ (DESIGN 2)
        **man_f})
    RU.write_membership(fbins, os.path.join(fin, "membership.tsv"))

    # removals: applied (the next proposal passed the gate), reverted, or pending at max_iter;
    # flagged contigs the removal cap held back in a MAG's last audit are pending too (capped)
    applied, unapplied = [], []
    per_iter, ev_cache = {}, {}

    def _evidence(k):
        if k not in ev_cache:
            ep = os.path.join(RU.iter_dir(run_dir, k), "audit", "contig_evidence.tsv")
            ev_cache[k] = C.read_tsv(ep) if os.path.exists(ep) else []
        return ev_cache[k]
    for k in range(last_k + 1):
        rp = os.path.join(RU.iter_dir(run_dir, k), "refine.json")
        if not os.path.exists(rp):
            continue
        rec = C.read_json(rp)
        per_iter[k] = rec
        flagged = set(rec["removed"])
        if not flagged and not any(v == "MAX_ITER" for v in rec["statuses"].values()):
            continue
        ev = _evidence(k)
        for r in ev:
            m = r["mag"]
            if not r["decision"].startswith("REMOVE"):
                continue
            row = {c: r.get(c) for c in REMOVED_COLUMNS}
            if m in flagged:
                if acc[m] >= k + 1:
                    applied.append(row)
                else:
                    unapplied.append(dict(row, why="gate_rejected"))
            elif rec["statuses"].get(m) == "MAX_ITER":
                unapplied.append(dict(row, why="max_iter"))
    # a MAG's last audit is at its accepted iteration (a pruned MAG is re-audited once its
    # proposal is accepted); capped rows of earlier audits were re-decided there
    for m in mags:
        for r in _evidence(acc[m]):
            if r["mag"] == m and r["decision"] == "KEEP_CAPPED":
                unapplied.append(dict({c: r.get(c) for c in REMOVED_COLUMNS}, why="capped"))
    C.write_tsv(os.path.join(fin, "removed_contigs.tsv"), applied, REMOVED_COLUMNS)
    C.write_tsv(os.path.join(fin, "unapplied_removals.tsv"), unapplied, UNAPPLIED_COLUMNS)

    # summary rows (final CheckM1 from final/qc/checkm1 when checkm1_final() has run)
    qc0 = cache.qc(0)
    qa = os.path.join(fin, "qc", "checkm1", "qa.tsv")
    c1f = Q.parse_checkm1(qa) if os.path.exists(qa) else {}
    rm_by = collections.defaultdict(lambda: [0, 0])
    for r in applied:
        rm_by[r["mag"]][0] += 1
        rm_by[r["mag"]][1] += int(_num(r["length"]) or 0)
    rows, undecided, floored, unfloored_0 = [], [], [], []
    for m in mags:
        j = acc[m]
        q0, qf = qc0.get(m, {}), cache.qc(j).get(m, {})
        model0 = q0.get("checkm2_model") or None
        n0, bp0 = _fasta_stats(os.path.join(RU.bins_dir(run_dir, 0), f"{m}.fa"))
        nf, bpf = _fasta_stats(os.path.join(fbins, f"{m}.fa"))
        s0 = cache.json(0, "selection.json").get(m, {})
        # the keep rule: qc_rows' CheckM2 + GUNC flags, then the CheckM1 floor (qc.checkm1_floor; Andrew 2026-12-24)
        c1_0 = _num(q0.get("checkm1_completeness"))
        c1_f = c1f[m]["completeness"] if m in c1f else _num(qf.get("checkm1_completeness"))
        keep_0, hq_0 = Q.checkm1_floor(_bool(q0.get("keep")), _bool(q0.get("hq")), c1_0)
        if keep_0 is None and _bool(q0.get("keep")) is True:
            # no iteration-0 CheckM1 (nothing fills it later): the CheckM2 + GUNC flags, reported, so the KEEP
            # crossings 0 -> final stay comparable
            keep_0, hq_0 = True, _bool(q0.get("hq"))
            unfloored_0.append(m)
        keep_f, hq_f = Q.checkm1_floor(_bool(qf.get("keep")), _bool(qf.get("hq")), c1_f)
        rows.append({
            "mag": m, "status": st["status"].get(m, ""), "iterations": st["rounds"].get(m, 0),
            "n_contigs_0": n0, "bp_0": bp0, "n_contigs_final": nf, "bp_final": bpf,
            "n_removed": rm_by[m][0], "bp_removed": rm_by[m][1],
            "ref_0": _anchor(s0), "ref_final": _anchor(sel_f[m]),
            "tier_0": s0.get("tier"), "tier_final": sel_f[m].get("tier"),
            "checkm2_model_0": model0,
            "checkm2_completeness_0": Q._model_completeness(q0, model0) if q0 else None,
            "checkm2_contamination_0": _num(q0.get("checkm2_contamination")),
            "checkm2_completeness_final": Q._model_completeness(qf, model0) if qf else None,
            "checkm2_contamination_final": _num(qf.get("checkm2_contamination")),
            "gunc_pass_0": _bool(q0.get("gunc_pass")), "gunc_pass_final": _bool(qf.get("gunc_pass")),
            "gunc_css_0": _num(q0.get("gunc_css")), "gunc_css_final": _num(qf.get("gunc_css")),
            "checkm1_completeness_0": c1_0,
            "checkm1_contamination_0": _num(q0.get("checkm1_contamination")),
            "checkm1_completeness_final": c1_f,
            "checkm1_contamination_final": (c1f[m]["contamination"] if m in c1f
                                            else _num(qf.get("checkm1_contamination"))),
            "keep_0": keep_0, "keep_final": keep_f, "hq_0": hq_0, "hq_final": hq_f,
        })
        if _bool(qf.get("keep")) is True and keep_f is not True:
            (undecided if keep_f is None else floored).append(m)
    C.write_tsv(os.path.join(fin, "refine_summary.tsv"), rows, SUMMARY_COLUMNS)
    if undecided:
        C.log(f"keep_final undecided (empty) for {len(undecided)} MAGs that pass CheckM2 + GUNC but have no CheckM1 "
              f"completeness (the CheckM1 floor, {Q.KEEP_MIN_CHECKM1_COMPLETENESS:g}%): run `refine checkm1-final "
              f"--run-dir {run_dir}`; until then they are not kept ({', '.join(undecided[:5])}"
              f"{', ...' if len(undecided) > 5 else ''})", "refine")

    traj = _trajectory(run_dir, st, mags, cache, last_k)
    C.write_tsv(os.path.join(fin, "trajectory.tsv"), traj, TRAJECTORY_COLUMNS)
    shf = _strain_het(qa)
    sh = {m: (v, shf.get(m)) for m, v in _strain_het_0(run_dir, mags).items()}
    qa0, _, key0 = _iter0_checkm1_files(run_dir)
    l0, lf = _marker_lineage(qa0), _marker_lineage(qa)
    lineages = {m: (l0.get(key0(m)), lf.get(m)) for m in mags}
    fixed = {}
    for name in FIXED_SETS:
        fq = os.path.join(fin, "qc", "checkm1_fixed", name, "qa.tsv")
        if os.path.exists(fq):
            fixed[name] = Q.parse_checkm1(fq)
    report = _report(run_dir, st, rows, traj, per_iter, c1f=c1f, sh=sh, fixed=fixed, floored=floored, undecided=undecided, unfloored_0=unfloored_0,
                     applied=applied, unapplied=unapplied,
                     lineages=lineages)
    with C.atomic_open(os.path.join(fin, "REPORT.md")) as fh:
        fh.write(report)
    C.log(f"final: {len(mags)} MAGs, {len(applied)} contigs removed "
          f"({sum(int(_num(r['length']) or 0) for r in applied) / 1e6:.2f} Mbp); "
          f"report {os.path.join(fin, 'REPORT.md')}", "refine")
    return rows


def _trajectory(run_dir, st, mags, cache, last_k):
    """One row per (MAG, version QC'd): iteration 0 and every proposal, accepted or not."""
    from . import qc as Q
    rows = []
    for k in range(last_k + 1):
        it = RU.iter_dir(run_dir, k)
        qk = cache.qc(k)
        gate = C.read_json(os.path.join(it, "gate.json"))["gate"] \
            if os.path.exists(os.path.join(it, "gate.json")) else {}
        summ = {r["mag"]: r for r in C.read_tsv(os.path.join(it, "audit", "mag_summary.tsv"))} \
            if os.path.exists(os.path.join(it, "audit", "mag_summary.tsv")) else {}
        audited = set()
        aj = os.path.join(it, "audit", "audit.json")
        if os.path.exists(aj):
            audited = set(C.read_json(aj).get("audited", []))
        rej_sel = os.path.join(it, "rejected", "selection.json")
        rej_sel = C.read_json(rej_sel) if os.path.exists(rej_sel) else {}
        sel = cache.json(k, "selection.json")
        for m in sorted(qk):
            q = qk[m]
            accepted = True if k == 0 else bool(gate.get(m, {}).get("accepted"))
            srec = rej_sel.get(m) if not accepted else sel.get(m)
            comp = _num(q.get("checkm2_completeness"))
            cont = _num(q.get("checkm2_contamination"))
            sm = summ.get(m, {}) if m in audited else {}
            rows.append({
                "mag": m, "iteration": k, "version": "iter0" if k == 0 else "proposal",
                "accepted": accepted, "n_contigs": q.get("n_contigs"), "bp": q.get("bp"),
                "ref": _anchor(srec), "tier": (srec or {}).get("tier"),
                "checkm2_model": q.get("checkm2_model"), "checkm2_completeness": comp,
                "checkm2_contamination": cont, "q": _q(comp, cont),
                "gunc_pass": _bool(q.get("gunc_pass")), "gunc_css": _num(q.get("gunc_css")),
                "gate_reason": gate.get(m, {}).get("reason") if k else None,
                "audit_status": sm.get("status"), "n_flagged": sm.get("n_flagged"),
                "n_removed": sm.get("n_removed"), "bp_removed": sm.get("bp_removed"),
            })
    return rows


def _fmt(x, nd=2):
    if x is None:
        return "–"
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, (int, float)):
        return f"{x:.{nd}f}"
    return str(x)


def _strain_het(qa):
    """{Bin Id: CheckM1 strain heterogeneity} from a --tab_table qa.tsv ({} if absent)."""
    if not qa or not os.path.exists(qa):
        return {}
    return {r["Bin Id"]: _num(r.get("Strain heterogeneity"))
            for r in C.read_tsv(qa) if "Bin Id" in r}


def _marker_lineage(qa):
    """{Bin Id: CheckM1 marker lineage} from a --tab_table qa.tsv ({} if absent)."""
    if not qa or not os.path.exists(qa):
        return {}
    return {r["Bin Id"]: r.get("Marker lineage") for r in C.read_tsv(qa) if "Bin Id" in r}


def _strain_het_0(run_dir, mags):
    """Iteration-0 CheckM1 strain heterogeneity per MAG: our own iteration-0 CheckM1 if it ran,
    else the rollout's baseline (the iteration-0 bins are the rollout's bins)."""
    own = os.path.join(RU.iter_dir(run_dir, 0), "qc", "checkm1", "qa.tsv")
    if os.path.exists(own):
        sh = _strain_het(own)
        return {m: sh.get(m) for m in mags}
    inp = RU.load_run(run_dir).get("inputs") or {}
    if not inp.get("baseline_qc_dir"):
        return {m: None for m in mags}        # no baseline (never a qa.tsv relative to the cwd)
    sh = _strain_het(os.path.join(inp["baseline_qc_dir"], "checkm1", "qa.tsv"))
    return {m: sh.get(m.split(C.MAG_SEP, 1)[-1]) for m in mags}


def _delta_table(pairs, label):
    """Markdown rows (median Δ, bootstrap CI, Wilcoxon, counts) for completeness,
    contamination and Q from [(c0, cf, k0, kf)]."""
    import statistics as stt
    dcomp = [cf - c0 for c0, cf, _, _ in pairs]
    dcont = [kf - k0 for _, _, k0, kf in pairs]
    dq = [a - 5 * b for a, b in zip(dcomp, dcont)]
    out = [f"| {label} metric | median Δ | 95% CI | Wilcoxon p | n improved | n worse | "
           f"n within ±{WITHIN_ERROR:.0f} |", "|---|---|---|---|---|---|---|"]
    for name, d, better in (("completeness", dcomp, 1), ("contamination", dcont, -1),
                            ("Q", dq, 1)):
        lo, hi = _bootstrap_median(d)
        p = _wilcoxon(d)
        imp = sum(1 for x in d if better * x >= WITHIN_ERROR)
        wor = sum(1 for x in d if better * x <= -WITHIN_ERROR)
        win = sum(1 for x in d if abs(x) < WITHIN_ERROR)
        out.append(f"| {name} | {stt.median(d):+.2f} | "
                   f"{'–' if lo is None else f'[{lo:+.2f}, {hi:+.2f}]'} | "
                   f"{'–' if p is None else f'{p:.3g}'} | {imp} | {wor} | {win} |")
    return out


def _checkm1_section(rows, c1f, sh=None, fixed=None, lineages=None):
    """CheckM1 on the final bins against the rollout's baseline CheckM1 (iteration 0): first
    whether the MAGs that lost nothing reproduce their baseline, then the changed MAGs."""
    lines = ["## CheckM1 (outside the loop)", ""]
    if not c1f:
        return lines + ["CheckM1 has not been run on the final bins yet (`python -m mag_pipeline "
                        "checkm1-final --run-dir <run>`). Iteration-0 CheckM1 comes from the "
                        "rollout's baseline QC.", ""]
    keys = ("checkm1_completeness_0", "checkm1_completeness_final",
            "checkm1_contamination_0", "checkm1_contamination_final")
    have = [r for r in rows if r["mag"] in c1f and None not in (r[k] for k in keys)]
    same = [r for r in have if not r["n_removed"]]
    off = [(r["mag"], r["checkm1_completeness_final"] - r["checkm1_completeness_0"],
            r["checkm1_contamination_final"] - r["checkm1_contamination_0"]) for r in same]
    off = [o for o in off if abs(o[1]) > 0.005 or abs(o[2]) > 0.005]
    lines += ["Final bins: CheckM1 `lineage_wf --reduced_tree` (the rollout's settings); "
              "iteration 0: the rollout's baseline CheckM1 of the same contigs. CheckM1 plays no "
              "part in the gate.", ""]
    if not same:
        lines += ["No MAG was left unchanged, so the baseline cannot be checked for "
                  "reproducibility.", ""]
    elif not off:
        lines += [f"Reproducibility: the {len(same)} MAGs that lost nothing get exactly their "
                  "baseline values, so iteration 0 and final are like with like.", ""]
    else:
        lines += [f"Reproducibility: {len(off)} of the {len(same)} MAGs that lost nothing do not "
                  f"reproduce their baseline (largest |Δ| completeness "
                  f"{max(abs(o[1]) for o in off):.2f}, contamination "
                  f"{max(abs(o[2]) for o in off):.2f}): read the deltas below against that "
                  f"spread. Differing: "
                  + ", ".join(f"{o[0].split(C.MAG_SEP, 1)[-1]} ({o[1]:+.2f}/{o[2]:+.2f})"
                              for o in off) + ".", ""]
    ch = [r for r in have if r["n_removed"]]
    if not ch:
        return lines + ["No MAG lost contigs.", ""]
    lines += [f"{len(ch)} MAGs lost contigs; Q = completeness − 5 × contamination; same "
              f"statistics as the CheckM2 table.", ""]
    lines += _delta_table([(r["checkm1_completeness_0"], r["checkm1_completeness_final"],
                            r["checkm1_contamination_0"], r["checkm1_contamination_final"])
                           for r in ch], "CheckM1")
    both = [r for r in ch if None not in (r["checkm2_contamination_0"],
                                          r["checkm2_contamination_final"])]
    fell2 = [r for r in both
             if r["checkm2_contamination_final"] - r["checkm2_contamination_0"] <= -WITHIN_ERROR]
    fell1 = [r for r in fell2
             if r["checkm1_contamination_final"] - r["checkm1_contamination_0"] <= -WITHIN_ERROR]
    rose1 = [r for r in both
             if r["checkm1_contamination_final"] - r["checkm1_contamination_0"] >= WITHIN_ERROR]
    lines += ["", f"Agreement: CheckM1 contamination fell by ≥ {WITHIN_ERROR:.0f} points in "
              f"{len(fell1)} of the {len(fell2)} MAGs whose CheckM2 contamination fell by that "
              f"much, and rose by ≥ {WITHIN_ERROR:.0f} points in {len(rose1)} changed MAGs"
              + (" (" + ", ".join(r["mag"].split(C.MAG_SEP, 1)[-1] for r in rose1) + ")"
                 if rose1 else "") + ".", "",
              ]
    sh = sh or {}
    het = [r for r in both if (sh.get(r["mag"]) or (None,))[0] is not None]
    if het:
        import statistics as stt

        def med(rs, key):
            ds = [r[f"{key}_final"] - r[f"{key}_0"] for r in rs]
            return f"{stt.median(ds):+.1f}" if ds else "–"
        lo_ = [r for r in het if sh[r["mag"]][0] < 50]
        hi_ = [r for r in het if sh[r["mag"]][0] >= 50]
        lines += [f"By iteration-0 CheckM1 strain heterogeneity (the share of the duplicated "
                  f"markers that come from close relatives, AAI ≥ 90%): {len(lo_)} changed MAGs "
                  f"below 50 have median contamination Δ {med(lo_, 'checkm2_contamination')} "
                  f"(CheckM2) and {med(lo_, 'checkm1_contamination')} (CheckM1); {len(hi_)} at "
                  f"or above 50 have {med(hi_, 'checkm2_contamination')} and "
                  f"{med(hi_, 'checkm1_contamination')}.", ""]
    lines += ["| MAG | CheckM1 completeness 0 → final | CheckM1 contamination 0 → final | "
              "CheckM1 Q Δ | CheckM2 contamination Δ | strain het. 0 → final |",
              "|---|---|---|---|---|---|"]
    for r in sorted(ch, key=lambda r: r["mag"]):
        dc = r["checkm1_completeness_final"] - r["checkm1_completeness_0"]
        dk = r["checkm1_contamination_final"] - r["checkm1_contamination_0"]
        d2 = (None if None in (r["checkm2_contamination_0"], r["checkm2_contamination_final"])
              else r["checkm2_contamination_final"] - r["checkm2_contamination_0"])
        lines.append(f"| {r['mag'].split(C.MAG_SEP, 1)[-1]} | "
                     f"{r['checkm1_completeness_0']:.1f} → {r['checkm1_completeness_final']:.1f} "
                     f"({dc:+.1f}) | {r['checkm1_contamination_0']:.1f} → "
                     f"{r['checkm1_contamination_final']:.1f} ({dk:+.1f}) | {dc - 5 * dk:+.1f} | "
                     f"{'–' if d2 is None else f'{d2:+.1f}'} | "
                     f"{_fmt((sh.get(r['mag']) or (None, None))[0], 1)} → "
                     f"{_fmt((sh.get(r['mag']) or (None, None))[1], 1)} |")
    lines.append("")
    return lines + _fixed_section(ch, fixed or {}, lineages or {})


def _fixed_section(ch, fixed, lineages):
    """CheckM1 of both versions of each changed MAG under one marker set (checkm1_fixed)."""
    lines = ["### Same marker set for both versions", ""]
    moved = [r for r in ch if None not in lineages.get(r["mag"], (None, None))
             and lineages[r["mag"]][0] != lineages[r["mag"]][1]]
    lines += ["lineage_wf picks each version's marker set from that version's own tree placement. "
              f"{len(moved)} of the {len(ch)} changed MAGs moved to another set"
              + (": " + "; ".join(f"{r['mag'].split(C.MAG_SEP, 1)[-1]} "
                                  f"{lineages[r['mag']][0]} → {lineages[r['mag']][1]}"
                                  for r in moved) if moved else "")
              + ". Here both versions are scored with one set, the iteration-0 version's and then "
                "the final version's (CheckM1 `analyze` + `qa` with copies of the two lineage.ms "
                "lines).", ""]
    if not fixed:
        return lines + ["Not run yet (`python -m mag_pipeline checkm1-fixed --run-dir <run>`).", ""]
    names = {"iter0set": "iteration-0 set", "finalset": "final set"}

    def val(name, m, v):
        x = (fixed.get(name) or {}).get(f"{m}.{v}")
        return (x["completeness"], x["contamination"]) if x else (None, None)
    # sanity: each set reproduces the lineage_wf values of the version it came from
    chk = []
    for name, v, kc, kk in (("iter0set", "v0", "checkm1_completeness_0", "checkm1_contamination_0"),
                            ("finalset", "vF", "checkm1_completeness_final",
                             "checkm1_contamination_final")):
        got = [(r, val(name, r["mag"], v)) for r in ch if val(name, r["mag"], v)[0] is not None]
        ok = sum(1 for r, (c, k) in got if r[kc] is not None and abs(c - r[kc]) < 0.005
                 and abs(k - r[kk]) < 0.005)
        chk.append(f"under the {names[name]} the {'iteration-0' if v == 'v0' else 'final'} "
                   f"versions reproduce their lineage_wf values for {ok} of {len(got)}")
    lines += ["Check: " + "; ".join(chk) + ".", ""]
    for name in FIXED_SETS:
        pairs = []
        for r in ch:
            (c0, k0), (cf, kf) = val(name, r["mag"], "v0"), val(name, r["mag"], "vF")
            if None not in (c0, k0, cf, kf):
                pairs.append((c0, cf, k0, kf))
        if pairs:
            lines += [f"Under the {names[name]} ({len(pairs)} MAGs):", ""]
            lines += _delta_table(pairs, f"CheckM1, {names[name]},") + [""]
    lines += ["| MAG | completeness 0 → final, iteration-0 set | contamination 0 → final, "
              "iteration-0 set | completeness 0 → final, final set | contamination 0 → final, "
              "final set |", "|---|---|---|---|---|"]

    def cell(a, b):
        return "–" if None in (a, b) else f"{a:.1f} → {b:.1f} ({b - a:+.1f})"
    for r in sorted(ch, key=lambda r: r["mag"]):
        m = r["mag"]
        (a0, k0), (af, kf) = val("iter0set", m, "v0"), val("iter0set", m, "vF")
        (b0, j0), (bf, jf) = val("finalset", m, "v0"), val("finalset", m, "vF")
        lines.append(f"| {m.split(C.MAG_SEP, 1)[-1]}{' *' if r in moved else ''} | "
                     f"{cell(a0, af)} | {cell(k0, kf)} | {cell(b0, bf)} | {cell(j0, jf)} |")
    if moved:
        lines += ["", "\\* marker set moved between iteration 0 and final."]
    return lines + [""]


def _report(run_dir, st, rows, traj, per_iter, c1f=None, sh=None, fixed=None,
            lineages=None, applied=None, unapplied=None, floored=(), undecided=(), unfloored_0=()):
    from . import qc as Q
    run = RU.load_run(run_dir)
    s = st["settings"]
    lines = [f"# MAG refinement report: {run.get('sample', os.path.basename(run_dir))}", ""]
    lines += [f"Run directory: `{run_dir}`  ",
              f"Written {C.now_ct()}; loop started {st.get('started')}, "
              f"stopped ({st['stop_reason']}) after {st['k'] + 1} iteration(s).  ",
              f"Audit rule `{s['rule']}`; parameter overrides {s['params'] or 'none'}; "
              f"gate overrides {s['gate'] or 'none'}; max iterations {s['max_iter']}; "
              f"GUNC {'on' if s['gunc'] else 'off'}.", ""]
    # per-iteration
    lines += ["## Iterations", "",
              "| iter | proposed | accepted | rejected by gate | pruned | contigs removed | "
              "Mbp removed |", "|---|---|---|---|---|---|---|"]
    for h in st["history"]:
        lines.append(f"| {h['iteration']} | {h['proposed']} | {h['accepted']} | "
                     f"{len(h['rejected'])} | {h['pruned']} | {h['contigs_removed']} | "
                     f"{h['bp_removed'] / 1e6:.2f} |")
    lines.append("")
    # statuses
    cnt = collections.Counter(r["status"] for r in rows)
    lines += ["## Final status", "", ", ".join(f"{k}: {cnt[k]}" for k in FINAL_STATUSES if cnt[k])
              + f" (of {len(rows)} MAGs)", ""]
    if unapplied is not None:
        from . import contig_audit as A
        why = collections.Counter(r["why"] for r in unapplied)
        nex = sum(1 for r in applied or [] if str(r.get("reason") or "").startswith(A.CAP_EXEMPT))
        lines += [f"Flagged contigs still in the final MAGs (`unapplied_removals.tsv`): "
                  + (", ".join(f"{w} {why[w]}" for w in ("gate_rejected", "max_iter", "capped")
                               if why[w]) or "none")
                  + f". Removals above the per-iteration cap (a MAG's first removal of an "
                    f"audit, DESIGN 4.5): {nex}.", ""]
    # crossings
    def cross(key):
        g = sum(1 for r in rows if r[f"{key}_final"] and not r[f"{key}_0"])
        lo = sum(1 for r in rows if r[f"{key}_0"] and not r[f"{key}_final"])
        n0 = sum(1 for r in rows if r[f"{key}_0"])
        nf = sum(1 for r in rows if r[f"{key}_final"])
        return n0, nf, g, lo
    k0, kf, kg, kl = cross("keep")
    h0, hf, hg, hl = cross("hq")
    lines += ["## KEEP / HQ", "",
              "KEEP = CheckM2 completeness ≥ 50, contamination < 10, GUNC pass and CheckM1 completeness ≥ "
              f"{Q.KEEP_MIN_CHECKM1_COMPLETENESS:g} (the CheckM1 floor, from 2026-12-24); HQ = KEEP with CheckM2 "
              "completeness ≥ 90 and contamination < 5.", "",
              f"* KEEP: {k0} → {kf} (gained {kg}, lost {kl})",
              f"* HQ: {h0} → {hf} (gained {hg}, lost {hl})"]
    if floored:
        lines += [f"* KEEP lost to the CheckM1 floor (CheckM2 + GUNC pass, CheckM1 completeness < "
                  f"{Q.KEEP_MIN_CHECKM1_COMPLETENESS:g}), final: {len(floored)} ({', '.join(floored)})"]
    if undecided:
        lines += [f"* KEEP undecided for {len(undecided)} MAGs: CheckM2 + GUNC pass, no CheckM1 completeness yet "
                  "(run `checkm1-final`)."]
    if unfloored_0:
        lines += [f"* KEEP at iteration 0 without the CheckM1 floor for {len(unfloored_0)} MAGs: no iteration-0 "
                  "CheckM1 completeness (their keep_0 is the CheckM2 + GUNC flag)."]
    lines += [""]
    # deltas over changed MAGs
    ch = [r for r in rows if r["n_removed"] and r["checkm2_completeness_final"] is not None
          and r["checkm2_completeness_0"] is not None]
    lines += ["## Quality change in the MAGs that lost contigs", ""]
    if ch:
        lines += [f"{len(ch)} MAGs changed. Completeness is compared under the CheckM2 model chosen "
                  f"for the iteration-0 version on both sides; Q = completeness − 5 × "
                  f"contamination. Median with a bootstrap 95% CI (10,000 resamples); two-sided "
                  f"paired Wilcoxon signed-rank test (zero deltas dropped; needs ≥ 6 non-zero).",
                  ""]
        lines += _delta_table([(r["checkm2_completeness_0"], r["checkm2_completeness_final"],
                                r["checkm2_contamination_0"], r["checkm2_contamination_final"])
                               for r in ch], "CheckM2")
        lines.append("")
    else:
        lines += ["No MAG lost contigs.", ""]
    # per MAG table
    lines += ["## Per MAG", "",
              f"Δ values below {WITHIN_ERROR:.0f} points are within CheckM2's error and marked "
              "with ~. Completeness under the iteration-0 CheckM2 model.", "",
              "| MAG | status | rounds | Mbp 0 → final | completeness 0 → final | "
              "contamination 0 → final | Q Δ | GUNC 0 → final | KEEP | HQ | anchor 0 → final |",
              "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in sorted(rows, key=lambda r: (r["status"], r["mag"])):
        c0, cf = r["checkm2_completeness_0"], r["checkm2_completeness_final"]
        k0_, kf_ = r["checkm2_contamination_0"], r["checkm2_contamination_final"]
        dc = None if None in (c0, cf) else cf - c0
        dk = None if None in (k0_, kf_) else kf_ - k0_
        dq = None if None in (dc, dk) else dc - 5 * dk

        def d(x):
            if x is None:
                return ""
            return f" ({x:+.1f}{'~' if abs(x) < WITHIN_ERROR else ''})"
        anc = r["ref_0"] if r["ref_0"] == r["ref_final"] else f"{r['ref_0']} → {r['ref_final']}"
        lines.append(
            f"| {r['mag'].split(C.MAG_SEP, 1)[-1]} | {r['status']} | {r['iterations']} | "
            f"{r['bp_0'] / 1e6:.2f} → {r['bp_final'] / 1e6:.2f} | "
            f"{_fmt(c0, 1)} → {_fmt(cf, 1)}{d(dc)} | {_fmt(k0_, 1)} → {_fmt(kf_, 1)}{d(dk)} | "
            f"{'' if dq is None else f'{dq:+.1f}'} | "
            f"{_fmt(r['gunc_pass_0'])} → {_fmt(r['gunc_pass_final'])} | "
            f"{_fmt(r['keep_0'])} → {_fmt(r['keep_final'])} | "
            f"{_fmt(r['hq_0'])} → {_fmt(r['hq_final'])} | {anc or '–'} |")
    lines.append("")
    # trajectories of changed MAGs
    changed = sorted({t["mag"] for t in traj if t["iteration"] > 0})
    if changed:
        lines += ["## Trajectories (every QC'd version)", "",
                  "| MAG | iter | accepted | Mbp | completeness | contamination | Q | GUNC | "
                  "audit | removed next | gate |", "|---|---|---|---|---|---|---|---|---|---|---|"]
        for m in changed:
            for t in (t for t in traj if t["mag"] == m):
                lines.append(
                    f"| {m.split(C.MAG_SEP, 1)[-1]} | {t['iteration']} | {_fmt(t['accepted'])} | "
                    f"{(_num(t['bp']) or 0) / 1e6:.2f} | {_fmt(t['checkm2_completeness'], 1)} | "
                    f"{_fmt(t['checkm2_contamination'], 1)} | {_fmt(t['q'], 1)} | "
                    f"{_fmt(t['gunc_pass'])} | {t['audit_status'] or ''} | "
                    f"{t['n_removed'] or ''} | {t['gate_reason'] or ''} |")
        lines.append("")
    lines += _checkm1_section(rows, c1f or {}, sh or {}, fixed or {}, lineages or {})
    lines += ["## Caveats", "",
              "* CheckM2 and GUNC drive the gate, so their improvement is partly by construction; "
              "CheckM1 (iteration 0 and final, outside the loop) and the planted benchmark "
              "(DESIGN section 6) are the independent checks.",
              "* CheckM2's mean absolute error is about 1–3 points: deltas under 2 points are "
              "reported but not resolved.",
              "* MINORITY_ANCHOR and IDENTITY_CONFLICT MAGs were not pruned: their reference "
              "evidence cannot say which organism the MAG is.", ""]
    return "\n".join(lines)


# ----------------------------------------------------------------------------- CheckM1
def checkm1_final(run_dir, threads=16, pplacer_threads=1):
    """CheckM1 (the rollout's settings) on final/bins, outside the loop, then finalize() again
    so refine_summary.tsv and REPORT.md carry it. Iteration-0 CheckM1 comes from the rollout's
    baseline QC (qc.baseline_checkm1)."""
    from . import qc as Q
    run_dir = os.path.abspath(run_dir)
    fin = os.path.join(run_dir, "final")
    mags = RU.list_mags(os.path.join(fin, "bins"))
    inp = os.path.join(fin, "qc", "input")
    if os.path.isdir(inp):
        shutil.rmtree(inp)
    Q.stage_input(os.path.join(fin, "bins"), inp, mags)
    Q.run_checkm1(inp, os.path.join(fin, "qc", "checkm1"), threads=threads,
                  pplacer_threads=pplacer_threads)
    return finalize(run_dir)


def _contig_names(path):
    return {n for n, _, _ in C.read_fasta(path)}


def _iter0_checkm1_files(run_dir):
    """(qa.tsv, lineage.ms, key function) of the iteration-0 CheckM1: our own if iteration 0
    ran it, else the rollout's baseline (keyed by bin name without the sample prefix); both
    paths None when iteration 0 has no CheckM1 and run.json names no baseline_qc_dir."""
    own = os.path.join(RU.iter_dir(run_dir, 0), "qc", "checkm1")
    if os.path.exists(os.path.join(own, "qa.tsv")):
        return (os.path.join(own, "qa.tsv"), os.path.join(own, "out", "lineage.ms"),
                lambda m: m)
    inp = RU.load_run(run_dir).get("inputs") or {}
    key = lambda m: m.split(C.MAG_SEP, 1)[-1]                    # noqa: E731
    if not inp.get("baseline_qc_dir"):
        return None, None, key        # no baseline (never a path relative to the cwd)
    base = os.path.join(inp["baseline_qc_dir"], "checkm1")
    return (os.path.join(base, "qa.tsv"), os.path.join(base, "out", "lineage.ms"), key)


FIXED_SETS = ("iter0set", "finalset")


def checkm1_fixed(run_dir, threads=16):
    """Like-for-like CheckM1 for the MAGs whose final contigs differ from iteration 0: both
    versions scored with one marker set, first the iteration-0 version's lineage-specific set,
    then the final version's (CheckM1 `analyze` + `qa` on copies of the two lineage.ms lines).
    lineage_wf picks each version's set from that version's own tree placement, so without this
    a MAG whose placement moved is compared across different marker sets. Writes
    final/qc/checkm1_fixed/{bins,lineage.<set>.ms,<set>/qa.tsv}, then finalize()."""
    from . import qc as Q
    run_dir = os.path.abspath(run_dir)
    fin = os.path.join(run_dir, "final")
    ms_final = os.path.join(fin, "qc", "checkm1", "out", "lineage.ms")
    _, ms_0, key0 = _iter0_checkm1_files(run_dir)
    if not (ms_0 and os.path.exists(ms_final) and os.path.exists(ms_0)):
        raise RuntimeError("needs CheckM1 of iteration 0 (baseline or own) and of the final bins "
                           "(checkm1-final) with their lineage.ms")
    ms0, msf = Q.read_lineage_ms(ms_0), Q.read_lineage_ms(ms_final)
    b0, bf = RU.bins_dir(run_dir, 0), os.path.join(fin, "bins")
    changed = [m for m in RU.list_mags(b0)
               if _contig_names(os.path.join(b0, f"{m}.fa"))
               != _contig_names(os.path.join(bf, f"{m}.fa"))]
    fx = os.path.join(fin, "qc", "checkm1_fixed")
    bins = os.path.join(fx, "bins")
    if os.path.isdir(bins):
        shutil.rmtree(bins)
    os.makedirs(bins)
    for m in changed:
        for tag, src in (("v0", os.path.join(b0, f"{m}.fa")), ("vF", os.path.join(bf, f"{m}.fa"))):
            dst = os.path.join(bins, f"{m}.{tag}.fa")
            try:
                os.link(src, dst)
            except OSError:
                shutil.copyfile(src, dst)
    for name, ms, key in (("iter0set", ms0, key0), ("finalset", msf, lambda m: m)):
        lines, missing = [], []
        for m in changed:
            rest = ms.get(key(m))
            if rest is None:
                missing.append(m)
                continue
            lines += [(f"{m}.v0", rest), (f"{m}.vF", rest)]
        if missing:
            C.log(f"checkm1-fixed {name}: no marker set for {len(missing)} MAGs: {missing}",
                  "refine")
        msp = os.path.join(fx, f"lineage.{name}.ms")
        Q.write_lineage_ms(msp, lines)
        out = os.path.join(fx, name)
        if os.path.isdir(out):
            shutil.rmtree(out)
        Q.run_checkm1_markers(bins, msp, out, threads=threads)
    C.log(f"checkm1-fixed: {len(changed)} changed MAGs scored under both marker sets", "refine")
    return finalize(run_dir)


# ----------------------------------------------------------------------------- clone
def clone_run(src, dst):
    """New run dir holding src's run.json and iteration 0 as hard links (to rerun the loop
    with other settings without repeating step 1 and QC at iteration 0)."""
    src, dst = os.path.abspath(src), os.path.abspath(dst)
    if os.path.exists(dst):
        raise FileExistsError(dst)
    C.check_writable(dst)
    os.makedirs(dst)
    shutil.copytree(RU.iter_dir(src, 0), RU.iter_dir(dst, 0), copy_function=os.link,
                    ignore=shutil.ignore_patterns("audit", "refine.json", "*.log"))
    # step 1 and QC paths inside the JSON still point into src (read-only use)
    run = RU.load_run(src)
    run["cloned_from"] = {"run_dir": src, "iteration": 0, "created": C.now_ct()}
    C.write_json(os.path.join(dst, "run.json"), run)
    # the audit's PAFs are reusable (their key files match), the decisions are not
    a_src, a_dst = os.path.join(RU.iter_dir(src, 0), "audit"), os.path.join(RU.iter_dir(dst, 0),
                                                                           "audit")
    if os.path.isdir(a_src):
        shutil.copytree(a_src, a_dst, copy_function=os.link,
                        ignore=shutil.ignore_patterns("contig_evidence.tsv", "mag_summary.tsv",
                                                      "audit.json"))
    C.log(f"cloned {src} iteration 0 into {dst}", "refine")
    return dst


# ----------------------------------------------------------------------------- CLI
def _kv(items):
    from .synth import parse_knob
    out = {}
    for t in items or []:
        key, val = parse_knob(t)
        out[key] = val
    return out


def _typed_overrides(items, defaults, what):
    """['KEY=VALUE', ...] -> {key: value} overrides of `defaults`: qc.GATE, for --gate. (--param
    goes through contig_audit.parse_params, the one rule set of DEFAULT_PARAMS.) The key must be
    one of the defaults' (a misspelt one would be recorded in the run's settings yet never used)
    and the value is parsed as its default's type: a list as shell words, or JSON when it starts
    with '[', int, finite float, a str as one word, stripped. ValueError naming the key
    otherwise."""
    import shlex
    out = {}
    for t in items or []:
        key, sep, raw = t.partition("=")
        key = key.strip()
        if not sep or not key:
            raise ValueError(f"{what} override {t!r}: expected KEY=VALUE")
        if key not in defaults:
            raise ValueError(f"unknown {what} {key!r}; known: {sorted(defaults)}")
        want = defaults[key]
        try:
            if isinstance(want, list):
                val = json.loads(raw) if raw.lstrip().startswith("[") else shlex.split(raw)
                kind = type(want[0]) if want else str
                if not isinstance(val, list) or not all(isinstance(x, kind) for x in val):
                    raise ValueError(f"not a list of {kind.__name__}")
            elif isinstance(want, bool):
                if raw.strip().lower() not in ("true", "false"):
                    raise ValueError("not true or false")
                val = raw.strip().lower() == "true"
            elif isinstance(want, int):
                val = int(raw)
            elif isinstance(want, float):
                val = float(raw)
                if not math.isfinite(val):
                    raise ValueError("not a finite number")
            elif isinstance(want, str):         # preset: minimap2 takes it as one argument
                if len(raw.split()) != 1:
                    raise ValueError("not one word")
                val = raw.strip()
            else:
                raise ValueError(f"no value of a {type(want).__name__}")
        except ValueError as exc:                   # json.JSONDecodeError is one
            raise ValueError(f"{what} {key!r} takes a {type(want).__name__} like its default "
                             f"{want!r}, not {raw!r} ({exc})") from None
        out[key] = val
    return out


def add_cli(sub):
    from . import contig_audit as A
    p = sub.add_parser("refine", help="steps 4-5: loop step 1, QC, gate, audit and pruning")
    p.add_argument("--run-dir", required=True)
    p.add_argument("--max-iter", type=int, default=5)
    p.add_argument("--rule", choices=sorted(A.RULES), default=A.DEFAULT_RULE)
    p.add_argument("--param", action="append", metavar="KEY=VALUE",
                   help="contig_audit parameter override (repeatable), validated as `audit "
                        "--param` is (contig_audit.parse_params): a key of "
                        "contig_audit.DEFAULT_PARAMS, the value of its default's type (mm_args: "
                        "shell words or a JSON list; preset: one word; int parameters: whole "
                        "numbers >= 0)")
    p.add_argument("--gate", action="append", metavar="KEY=VALUE",
                   help="QC gate override (repeatable): a key of qc.GATE, a number")
    p.add_argument("--knob", action="append", metavar="KEY=VALUE",
                   help="step-1 selection knob override (repeatable)")
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--topk", type=int, default=100)
    p.add_argument("--no-gunc", action="store_true")
    p.add_argument("--report-only", action="store_true",
                   help="rewrite final/ from a finished loop")
    p.set_defaults(fn=_cli)
    q = sub.add_parser("checkm1-final", help="CheckM1 on final/bins (outside the loop)")
    q.add_argument("--run-dir", required=True)
    q.add_argument("--threads", type=int, default=16)
    q.add_argument("--pplacer-threads", type=int, default=1)
    q.set_defaults(fn=lambda a: checkm1_final(a.run_dir, a.threads, a.pplacer_threads))
    q = sub.add_parser("checkm1-fixed", help="CheckM1 of the iteration-0 and final version of each "
                       "changed MAG under one marker set (after checkm1-final)")
    q.add_argument("--run-dir", required=True)
    q.add_argument("--threads", type=int, default=16)
    q.set_defaults(fn=lambda a: checkm1_fixed(a.run_dir, a.threads))
    c = sub.add_parser("clone-run", help="hard-link a run's iteration 0 into a new run dir")
    c.add_argument("--src", required=True)
    c.add_argument("--dst", required=True)
    c.set_defaults(fn=lambda a: clone_run(a.src, a.dst))


def _cli(a):
    from . import contig_audit as A
    from . import qc as Q
    try:            # checked before refine() records them in the run's settings
        # DEFAULT_PARAMS has one rule set, contig_audit's (`audit --param` uses it too); the
        # validated overrides are what refine_state.json records and the audit phase compares
        params = A.parse_params(a.param)
        gate_params = _typed_overrides(a.gate, Q.GATE, "QC gate parameter")
    except ValueError as exc:
        raise SystemExit(f"refine: {exc}") from None
    if a.report_only:
        finalize(a.run_dir)
        return
    refine(a.run_dir, max_iter=a.max_iter, rule=a.rule, params=params,
           gate_params=gate_params, threads=a.threads, gunc=not a.no_gunc, topk=a.topk,
           knobs=_kv(a.knob))
