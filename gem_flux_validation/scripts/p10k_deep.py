#!/usr/bin/env python
"""Panel-10k stage 1b (PANEL10K_DESIGN.md, "Depth"): re-select the depth-exhausted records from
500-hit records.

  fasta   the records p10k_select.py flagged depth_exhausted in excl, gmask or fmask -> their
          amplicon md5s (amplicon_md5_fanout.json) -> data/panel10k/deep/queries.fasta.
          align_hits.py then searches them exactly as the panel was searched (edlib top-500
          prefilter, GPU SW scores, Biopython traceback), keeping all 500 candidates (--k2 500)
          instead of 100.
  select  checks that each 500-hit record's first 100 hits are the stored record's (genome,
          feature, identity, score, in order), then re-runs excl / gmask / fmask on the 500-hit
          records for every flagged key (all three, so the masks stay nested in the exclusion)
          and writes data/panel10k/selections_16s_deep.json: the stage-1 selections with those
          keys replaced (status ok / abstained / depth_exhausted_500, field depth = 500).
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plan as PL  # noqa: E402
import p10k_select as PS  # noqa: E402

OUT = PS.OUT
RV_DATA = f"{PL.RV}/data"
# depth -> (work dir, input selections, flagged status, output selections)
STEPS = {500: ("deep", "selections_16s.json", "depth_exhausted", "selections_16s_deep.json"),
         5000: ("deep5000", "selections_16s_deep.json", "depth_exhausted_500",
                "selections_16s_deep5000.json")}
DEPTH = 500
DEEP = os.path.join(OUT, "deep")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def flagged(sel):
    st = STEPS[DEPTH][2]
    return sorted(k for k, row in sel["selections"].items()
                  if any((row.get(m) or {}).get("status") == st for m in ("excl", "gmask", "fmask")))


def cmd_fasta():
    sel = json.load(open(os.path.join(OUT, STEPS[DEPTH][1])))
    keys = set(flagged(sel))
    fan = json.load(open(f"{RV_DATA}/amplicon_md5_fanout.json"))
    md5s = sorted(m for m, ks in fan.items() if keys & set(ks))
    os.makedirs(DEEP, exist_ok=True)
    seqs, cur = {}, None
    for line in open(f"{RV_DATA}/combined_amplicons.unique.fasta"):
        if line.startswith(">"):
            cur = line[1:].split()[0]
        elif cur in md5s:
            seqs[cur] = seqs.get(cur, "") + line.strip()
    assert set(seqs) == set(md5s), (len(seqs), len(md5s))
    with open(os.path.join(DEEP, "queries.fasta"), "w") as fh:
        for m in md5s:
            fh.write(f">{m}\n{seqs[m]}\n")
    json.dump({"keys": sorted(keys), "md5s": md5s}, open(os.path.join(DEEP, "queries.json"), "w"))
    log(f"{len(keys)} flagged records -> {len(md5s)} unique amplicons -> {DEEP}/queries.fasta")


def same_hit(a, b):
    return (str(a.get("genome_id")) == str(b.get("genome_id")) and a.get("feature_id") == b.get("feature_id")
            and a.get("md5") == b.get("md5") and a.get("align_score") == b.get("align_score")
            and abs((a.get("identity") or 0) - (b.get("identity") or 0)) < 1e-12)


def cmd_select():
    import ijson
    import score_genecap as SG
    import select_references as SR
    import pfunc_estimator as P
    from _common import PATHS, _norm
    sel = json.load(open(os.path.join(OUT, STEPS[DEPTH][1])))
    q = json.load(open(os.path.join(DEEP, "queries.json")))
    keys = set(q["keys"])
    fan = json.load(open(f"{RV_DATA}/amplicon_md5_fanout.json"))
    deep_raw = json.load(open(os.path.join(DEEP, "raw", "asv_top20_alignment_hits.json")))
    deep = {}
    for m, rec in deep_raw.items():
        for k in fan.get(m, []):
            if k in keys:
                deep[k] = rec
    assert set(deep) == keys, (len(deep), len(keys))
    stored = {}
    with open(PATHS.hits_json, "rb") as fh:
        for k, v in ijson.kvitems(fh, "", use_float=True):
            if k in keys:
                stored[k] = v
    chk = {"n": 0, "prefix_equal": 0, "diff": [], "tie_order_at_cut": 0, "higher_scoring_hits_found": 0,
           "superset_and_dominating": 0, "examples_higher": []}
    for k in sorted(keys):
        a, b = stored[k].get("top20") or [], deep[k].get("top20") or []
        ok = len(b) >= len(a) and all(same_hit(x, y) for x, y in zip(a, b))
        chk["n"] += 1
        chk["prefix_equal"] += ok
        if ok:
            continue
        if len(chk["diff"]) < 20:
            chk["diff"].append(k)
        # depth 5000 (larger edlib prefilter): every stored hit must be in the deep record with the
        # same score and identity, and the deep record must score >= the stored one rank for rank
        # (ties at the rank-100 cut resolved otherwise, or higher-scoring hits the shipped top-500
        # prefilter had not shortlisted)
        bk = {(str(h["genome_id"]), h.get("feature_id"), h.get("md5")): h for h in b}
        sup = all((str(x["genome_id"]), x.get("feature_id"), x.get("md5")) in bk and
                  same_hit(x, bk[(str(x["genome_id"]), x.get("feature_id"), x.get("md5"))]) for x in a)
        dom = all((y.get("align_score") or 0) >= (x.get("align_score") or 0) for x, y in zip(a, b))
        higher = sorted(x.get("align_score") for x in a) != sorted(y.get("align_score") for y in b[:len(a)])
        if DEPTH == 500 or not dom:
            continue
        chk["superset_and_dominating"] += sup
        chk["higher_scoring_hits_found" if higher else "tie_order_at_cut"] += 1
        if higher and len(chk["examples_higher"]) < 20:
            chk["examples_higher"].append(k)
    log("deep-record prefix check", {k: v for k, v in chk.items() if k not in ("diff", "examples_higher")},
        chk["diff"][:5])
    if DEPTH == 500:
        assert chk["prefix_equal"] == chk["n"]
    else:
        assert chk["prefix_equal"] + chk["tie_order_at_cut"] + chk["higher_scoring_hits_found"] == chk["n"], \
            "a 5000-hit record scores below the stored record at some rank"
    recs = {g["genome_id"]: g for g in json.load(open(f"{PL.RV}/data/selection_10k.json"))["genomes"]}
    cand = {str(h["genome_id"]) for v in deep.values() for h in v.get("top20") or []}
    store = P.PGFamStore()
    store.ensure(cand)
    gcount = {g: len(store.get(g) or ()) for g in cand}
    gcf = lambda g: gcount.get(str(g)) or None  # noqa: E731
    exh = f"depth_exhausted_{DEPTH}"
    n = {"ok": 0, "abstained": 0, exh: 0}
    for k in sorted(keys):
        g, reg = k.split("__")
        r = recs[g]
        rec = deep[k]
        tid = SG._src_taxon_id(g)
        full = len(rec.get("top20") or []) >= DEPTH
        row = sel["selections"][k]
        for mode in ("excl", "gmask", "fmask"):
            if (row.get(mode) or {}).get("status") == "mask_undefined":
                continue
            if mode == "excl":
                mr = PS.mask_record(rec, g, tid, None, None, _norm)
            else:
                rk, nm = ("Genus", r.get("genus")) if mode == "gmask" else ("Family", r.get("family"))
                mr = PS.mask_record(rec, g, tid, rk, nm, _norm)
            s = SR.select_representatives(mr, gene_count_fn=gcf)
            reps = SG.selected_rep_gids(s)
            nh = len(mr.get("top20") or [])
            st = "ok" if reps else (exh if (nh == 0 and full) else "abstained")
            prev = row.get(mode) or {}
            row[mode] = {"reps": reps, "n": len(reps), "tier": s.get("tier"),
                         "best_identity": mr.get("best_identity"), "n_hits": nh, "status": st,
                         "depth": DEPTH, f"before_depth{DEPTH}": {x: prev.get(x) for x in ("reps", "status")}}
            if prev.get("status") == STEPS[DEPTH][2]:
                n[st] += 1
    sel["meta"][f"deep{DEPTH}" if DEPTH != 500 else "deep"] = {"n_keys": len(keys), "n_md5": len(q["md5s"]), "prefix_check": chk,
                           "previously_exhausted_now": n,
                           "align": json.load(open(os.path.join(DEEP, "raw", "method_selection.json")))}
    json.dump(sel, open(os.path.join(OUT, STEPS[DEPTH][3]), "w"))
    log("previously depth-exhausted ->", n)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("fasta", "select"))
    ap.add_argument("--depth", type=int, default=500, choices=sorted(STEPS))
    a = ap.parse_args()
    DEPTH = a.depth
    DEEP = os.path.join(OUT, STEPS[DEPTH][0])
    {"fasta": cmd_fasta, "select": cmd_select}[a.cmd]()
