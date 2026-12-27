#!/usr/bin/env python
"""selected_before_after.tsv for one deployment (the coordinating session's request of
2026-12-24, ~/prfba_funcvote/deploy_fv/REQUESTS.md): one row per ASV, the selected genomes of
the production build ("before": PGFam selection key, no domain filter, the audit every shipped
depth-100 genome set was built from) against the staged function-string build ("after": role
selection key + species-count domain filter).

A change is attributed with a third selection, the role key WITHOUT the filter (role_select.py):
  selection key : production != role-without-filter
  domain filter : role-without-filter != staged (only possible where the filter dropped hits;
                  a change without dropped hits is counted as an error and fails the run)
A row whose ASV answers in one build and abstains in the other is 'newly abstains' or 'newly
built', and its causes go to reason_detail. Identical ordered lists are 'none'.

It also checks the staged audit against an independent recompute of the same selection
(role_select.py --domain-filter species), record by record, and writes a JSON summary.

    python selected_before_after.py --dep codif --production P.json --role-nofilter R.json.gz \
        --staged S.json [--staged-recompute S2.json.gz] [--manifest-before M0] [--manifest-after M1] \
        --out-tsv T.tsv --out-json J.json
"""
import argparse
import csv
import gzip
import json
from collections import Counter


def load(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as f:
        d = json.load(f)
    meta = d.pop("_meta", {}) if isinstance(d, dict) else {}
    return {k: v for k, v in d.items() if not k.startswith("_")}, meta


SPECIES = {}   # taxid -> species key, from the filter's domain map (--domain-map)


def species(r):
    out = []
    for x in (r or {}).get("selected") or ():
        t = str(x.get("taxon_id") or str(x["genome_id"]).split(".")[0])
        v = SPECIES.get(t)
        out.append(str(v[1]) if v and v[1] is not None else f"taxid:{t}")
    return out


def genera(r):
    return [str(x.get("genus") or "") for x in (r or {}).get("selected") or ()]


def change_kind(p, f):
    """How the selected list changed, for readers who name members by it: the same genomes in
    another order, other genomes of the same species set, of the same genus set, or other genera."""
    b, s = sel(p), sel(f)
    if b == s:
        return "unchanged"
    if not b or not s:
        return "abstains" if b else "built"
    if set(b) == set(s):
        return "same genomes, other order"
    if set(species(p)) == set(species(f)):
        return "same species set, other genomes"
    if set(genera(p)) == set(genera(f)):
        return "same genus set, other species"
    return "other genera"


def sel(r):
    return [str(s["genome_id"]) for s in (r or {}).get("selected") or ()]


def names(r):
    return [str(s.get("organism") or "") for s in (r or {}).get("selected") or ()]


def manifest_status(p):
    if not p:
        return {}
    m = json.load(open(p))
    m.pop("_meta", None)
    return {a: e.get("status") for a, e in m.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dep", required=True)
    ap.add_argument("--production", required=True)
    ap.add_argument("--role-nofilter", required=True)
    ap.add_argument("--staged", required=True)
    ap.add_argument("--staged-recompute")
    ap.add_argument("--manifest-before")
    ap.add_argument("--manifest-after")
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--domain-map", default="/home/freiburger/prfba_funcvote/deploy_fv/domain_map.json")
    a = ap.parse_args()
    SPECIES.update(json.load(open(a.domain_map))["taxids"])

    P, pm = load(a.production)
    R, rm = load(a.role_nofilter)
    F, fm = load(a.staged)
    assert set(P) == set(R) == set(F), (len(P), len(R), len(F))
    assert pm.get("gene_data") == "bvbrc", pm.get("gene_data")
    assert "domain_filter" not in pm and "domain_filter" not in rm
    assert (fm.get("domain_filter") or {}).get("mode") == "species", fm.get("domain_filter")
    assert str(rm.get("gene_data", "")).startswith("functions:role"), rm.get("gene_data")
    assert str(fm.get("gene_data", "")).startswith("functions:role"), fm.get("gene_data")
    st0, st1 = manifest_status(a.manifest_before), manifest_status(a.manifest_after)

    rows, reasons, detail_counts, errors = [], Counter(), Counter(), []
    for asv in sorted(P, key=lambda x: -(P[x].get("rel_ab") or 0)):
        p, r, f = P[asv], R[asv], F[asv]
        b, m, s = sel(p), sel(r), sel(f)
        df = f.get("domain_filter") or {}
        dropped = int(df.get("hits_dropped") or 0)
        causes = []
        if m != b:
            causes.append("selection key")
        if s != m:
            causes.append("domain filter")
            if dropped == 0:
                errors.append(f"{asv}: changed by the filter step with no hit dropped")
        if b == s:
            reason = "none"
        elif b and not s:
            reason = "newly abstains"
        elif not b and s:
            reason = "newly built"
        else:
            reason = " + ".join(causes) or "none"
        detail = " + ".join(causes) if reason in ("newly abstains", "newly built") else ""
        if b == s and causes:
            detail = "role key and filter changes cancel"   # both changed it, back to the original
        reasons[reason] += 1
        if detail:
            detail_counts[f"{reason}: {detail}"] += 1
        rows.append({
            "asv": asv,
            "rel_ab": p.get("rel_ab"),
            "midas_taxonomy": p.get("midas_taxonomy"),
            "reason": reason,
            "reason_detail": detail,
            "change_kind": change_kind(p, f),
            "same_species_set": ("" if not b or not s else
                                 "yes" if set(species(p)) == set(species(f)) else "no"),
            "selected_before": ";".join(b),
            "selected_after": ";".join(s),
            "n_before": len(b),
            "n_after": len(s),
            "organisms_before": ";".join(names(p)),
            "organisms_after": ";".join(names(f)),
            "selected_role_nofilter": ";".join(m),
            "best_identity_before": p.get("best_identity"),
            "best_identity_after": f.get("best_identity"),
            "tier_before": p.get("tier"),
            "tier_after": f.get("tier"),
            "status_before": st0.get(asv, ""),
            "status_after": st1.get(asv, ""),
            "domain_filter_decision": df.get("decision"),
            "domain": df.get("domain"),
            "dropped_domain": df.get("dropped_domain"),
            "species_bacteria": df.get("species_bacteria"),
            "species_archaea": df.get("species_archaea"),
            "hits_in": df.get("hits_in"),
            "hits_dropped": dropped,
            "hits_unknown_taxid": df.get("hits_unknown_taxid"),
        })

    recompute = None
    if a.staged_recompute:
        F2, _ = load(a.staged_recompute)
        diff = [k for k in F if F[k] != F2.get(k)]
        recompute = {"records": len(F), "equal": len(F) - len(diff), "different": len(diff),
                     "examples": diff[:10]}

    with open(a.out_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    def ab(pred):
        return round(sum(r["rel_ab"] or 0 for r in rows if pred(r)), 6)

    def groups(col):   # codiffusion's members: groups of ASVs with identical selected lists
        g = Counter(r[col] for r in rows if r[col])
        return len(g)

    summary = {
        "dep": a.dep, "n_asvs": len(rows), "reasons": dict(reasons), "reason_detail": dict(detail_counts),
        "rel_ab_total": ab(lambda r: True),
        "rel_ab_changed": ab(lambda r: r["reason"] != "none"),
        "rel_ab_by_reason": {k: ab(lambda r, k=k: r["reason"] == k) for k in reasons},
        "change_kind": dict(Counter(r["change_kind"] for r in rows)),
        "rel_ab_by_change_kind": {k: ab(lambda r, k=k: r["change_kind"] == k)
                                  for k in set(r["change_kind"] for r in rows)},
        "reason_by_change_kind": {f"{r1} | {k1}": n for (r1, k1), n in
                                  Counter((r["reason"], r["change_kind"]) for r in rows).items()},
        "abstain_before": sum(1 for r in rows if not r["selected_before"]),
        "abstain_after": sum(1 for r in rows if not r["selected_after"]),
        "abstain_role_nofilter": sum(1 for r in rows if not r["selected_role_nofilter"]),
        "selected_list_groups_before": groups("selected_before"),
        "selected_list_groups_after": groups("selected_after"),
        "filter_decisions": dict(Counter(r["domain_filter_decision"] for r in rows)),
        "errors": errors,
        "staged_vs_recompute": recompute,
        "inputs": {"production": a.production, "role_nofilter": a.role_nofilter, "staged": a.staged,
                   "staged_recompute": a.staged_recompute, "manifest_before": a.manifest_before,
                   "manifest_after": a.manifest_after},
    }
    json.dump(summary, open(a.out_json, "w"), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "inputs"}, indent=1))
    if errors or (recompute and recompute["different"]):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
