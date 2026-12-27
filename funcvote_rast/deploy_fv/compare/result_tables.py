#!/usr/bin/env python
"""Markdown tables for RESULT.md from the comparison JSONs (2026-12-24). Prints them; the report
text around them is written by hand."""
import json
import os

S = "/home/freiburger/prfba_funcvote/deploy_fv/staging"
C = "/home/freiburger/prfba_funcvote/deploy_fv/compare/out"
DEPS = (("codif", "codiffusion"), ("emilykin", "EmilyKin"))


def jl(p):
    return json.load(open(p))


def pct(x, tot):
    return f"{100 * x / tot:.1f}%"


def main():
    sba = {d: jl(f"{S}/{d}/selected_before_after_summary.json") for d, _ in DEPS}
    con = {d: jl(f"{C}/content_{d}.json") for d, _ in DEPS}
    gate = {d: jl(f"{C}/gate_{d}.json") for d, _ in DEPS}
    man = {d: jl(f"{S}/{d}/synthetic_genomes_fv_bvbrc_d100/synthetic_genome_manifest.json")["_meta"]
           for d, _ in DEPS}

    print("### Builds\n")
    print("| | " + " | ".join(n for _, n in DEPS) + " |\n|---|" + "---|" * len(DEPS))
    rows = [("ASVs", lambda d: f"{sba[d]['n_asvs']:,}"),
            ("built before → after", lambda d: f"{con[d]['built_before']:,} → {con[d]['built_after']:,}"),
            ("abstain before → after", lambda d: f"{sba[d]['abstain_before']} → {sba[d]['abstain_after']}"),
            ("failed", lambda d: f"{man[d].get('failed')}"),
            ("features checked by the upload feature gate", lambda d: f"{gate[d]['feature_gate']['n_checked']:,}")]
    for name, f in rows:
        print(f"| {name} | " + " | ".join(f(d) for d, _ in DEPS) + " |")

    print("\n### Selected genomes, production → staged\n")
    kinds = ["unchanged", "same species set, other genomes", "same genus set, other species",
             "other genera", "abstains", "built"]
    print("| change of the selected list | " + " | ".join(f"{n} ASVs | {n} abundance" for _, n in DEPS)
          + " |\n|---|" + "---|---|" * len(DEPS))
    for k in kinds:
        cells = []
        for d, _ in DEPS:
            n = sba[d]["change_kind"].get(k, 0)
            ab = sba[d]["rel_ab_by_change_kind"].get(k, 0.0)
            cells += [f"{n:,}", pct(ab, sba[d]["rel_ab_total"])]
        print(f"| {k} | " + " | ".join(cells) + " |")
    print("\nBy cause (reason column):\n")
    reasons = sorted({r for d, _ in DEPS for r in sba[d]["reasons"]})
    print("| reason | " + " | ".join(f"{n} ASVs | {n} abundance" for _, n in DEPS)
          + " |\n|---|" + "---|---|" * len(DEPS))
    for r in reasons:
        cells = []
        for d, _ in DEPS:
            cells += [f"{sba[d]['reasons'].get(r, 0):,}",
                      pct(sba[d]["rel_ab_by_reason"].get(r, 0.0), sba[d]["rel_ab_total"])]
        print(f"| {r} | " + " | ".join(cells) + " |")
    for d, n in DEPS:
        print(f"\n{n}: reason x kind {sba[d]['reason_by_change_kind']}; groups of identical lists "
              f"{sba[d]['selected_list_groups_before']} → {sba[d]['selected_list_groups_after']}; "
              f"staged vs recompute {sba[d]['staged_vs_recompute']}")

    print("\n### Gene content, production vote (PGFam) → staged vote (roles), genomes built in both\n")
    print("| | " + " | ".join(f"{n}: same genomes | {n}: other genomes" for _, n in DEPS)
          + " |\n|---|" + "---|---|" * len(DEPS))

    def m(b, k):
        return b[k]["median"] if b.get(k) else "—"
    lines = [
        ("genomes", lambda b: f"{b['n_asvs']:,}"),
        ("features, median", lambda b: f"{m(b, 'n_features_before'):,.0f} → {m(b, 'n_features_after'):,.0f}"),
        ("summed p (expected genes), median", lambda b: f"{m(b, 'sum_p_before'):,.0f} → {m(b, 'sum_p_after'):,.0f}"),
        ("single functions, median", lambda b: f"{m(b, 'n_roles_before'):,.0f} → {m(b, 'n_roles_after'):,.0f}"),
        ("complete EC numbers, median", lambda b: f"{m(b, 'n_ecs_before'):,.0f} → {m(b, 'n_ecs_after'):,.0f}"),
        ("overlap of single functions (Jaccard), median [p10–p90]",
         lambda b: f"{b['jaccard_roles']['median']:.3f} [{b['jaccard_roles']['p10']:.2f}–{b['jaccard_roles']['p90']:.2f}]"),
        ("… weighted by abundance", lambda b: f"{b['jaccard_roles_abundance_weighted']:.3f}"),
        ("overlap of EC numbers (Jaccard), median", lambda b: f"{b['jaccard_ecs']['median']:.3f}"),
        ("… weighted by abundance", lambda b: f"{b['jaccard_ecs_abundance_weighted']:.3f}"),
        ("hypothetical share, median", lambda b: f"{100 * m(b, 'hypothetical_share_before'):.2f}% → {100 * m(b, 'hypothetical_share_after'):.2f}%"),
    ]
    for name, f in lines:
        cells = []
        for d, _ in DEPS:
            cells += [f(con[d]["same_genomes"]), f(con[d]["changed_genomes"])]
        print(f"| {name} | " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main()
