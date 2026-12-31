#!/usr/bin/env python
"""Template sets for the panel-10k rebuild (Andrew, 2026-12-23: use the edited templates if they correct known issues that
the current models would inherit).

Every set starts from ModelSEEDTemplates main (2294299) and takes, field by field, what each source changed relative to
main. Two sources that want different values for one field stop the script, except new role/complex ids that two pull
requests both invented: the later one gets the next free ids. Only the v7.0 files that the panel uses are written.
  t22   #11 + #22                         (#11 is what the panel's first templates, 21a8084, already had)
  all   every open pull request (#9, #11-#22) + the nine follow-up reactions tested in atp_loops (loops23)
  plus  `all` with two edits of it dropped after review and six reactions limited to forward that no pull request limits
        (PATCH below)
  final `plus` with sul00002 kept in its present direction
  curated  `final` with three more sulfatases limited to forward: with rxn06798 closed, all 5 trial models that used it
        moved to rxn02798 or rxn02444. The set that the panel was rebuilt with
  base, basesix, open, opensix   for the pull request on the six limits that no other one carries (2026-12-30): main as it is and main with all
        open pull requests at their heads of that day (#9, #11-#23), each without and with SIX
  python p10k_templates.py t22|all|plus|final|curated|base|basesix|open|opensix        -> ~/Documents/ModelSEEDTemplates-panel-<set>/templates/v7.0 and edits.json"""
import collections
import hashlib
import json
import os
import re
import subprocess
import sys

DOCS = os.environ.get("GF_DOCS", os.path.expanduser("~/Documents"))
REPO = os.path.join(DOCS, "ModelSEEDTemplates")
FILES = ("ArchaeaTemplateV6.json", "GramNegModelTemplateV7.json", "GramPosModelTemplateV7.json", "Core-V6.json")
MAIN = "2294299"
PR = {9: "e7fc410", 11: "21a8084", 12: "5516611", 13: "09f6bab", 14: "b6fe86b", 15: "627ffaa", 16: "0f6a5f6",
      17: "e57ea75", 18: "8947583", 19: "f60a292", 20: "93a0751", 21: "4773f3a", 22: "3402094"}
PR.update({"14b": "2877b38", "20b": "b1dc1f4", 23: "b4974cd"})            # heads of 2026-12-30
SETS = {"t22": [11, 22], "all": [9, *range(11, 23), "nine"]}
SETS["plus"] = SETS["final"] = SETS["curated"] = SETS["all"]
# after the merge: reactions to remove, and reactions to set to '>' (they are '=' in the merged files); reason in the log
PATCH = {"plus": {
    "remove": {"rxn13150_c": "#14 flips it to '<', which makes ATP from O2 and 5-methyl-THF (9 of 260 trial models); '>' splits water",
               "rxn54366_c": "#20 adds it on a role name that no BV-BRC genome carries (0 of 9,996), so it could only be gapfilled"},
    "forward": {"rxn00145_c": "L-lactate twin of rxn00146; with #14's equation of rxn14414 it closes an ATP loop in 6 truth models",
                "rxn48583_c": "sulfate to thiosulfate with cytochrome c, far uphill; takes over when rxn48586 is closed",
                "rxn48586_c": "sulfate to tetrathionate with cytochrome c, far uphill (26 of 260 trial models)",
                "rxn00606_c": "trehalose-6-phosphate hydrolase run as a synthase (85 of 260), as #15 closes for the glucosidases",
                "rxn09487_c": "glutamate to its semialdehyde without ATP (23 of 260), as #21 closes for rxn00503 and rxn00504",
                "rxn06798_c": "sulfatide made from sulfate without PAPS (5 of 260), as #14 closes for rxn00359"}}}
PATCH["final"] = dict(PATCH["plus"], keep_direction={
    "sul00002_c": "#14 opens it for anaerobic sulfate reducers; its electrons come from cytochrome c in the templates, so open it "
                  "raises the ATP yield of sulfate respiration several-fold (core Pyr.SO4 1.7 to 10.4). #14's equation is kept"})
PATCH["curated"] = dict(PATCH["final"], forward=dict(PATCH["final"]["forward"], **{
    k: "a sulfate ester made from sulfate without PAPS, as rxn06798; the gapfiller moves here when that is closed"
    for k in ("rxn02798_c", "rxn02444_c", "rxn00925_c")}))
SETS["base"] = SETS["basesix"] = []
SETS["open"] = SETS["opensix"] = [9, 11, 12, 13, "14b", 15, 16, 17, 18, 19, "20b", 21, 22, 23]
SIX = {k: v for k, v in PATCH["curated"]["forward"].items() if k not in ("rxn00145_c", "rxn48583_c", "rxn48586_c")}      # those are in #23
PATCH["basesix"] = PATCH["opensix"] = {"forward": SIX}
DIRECTION = ("direction", "GapfillDirection", "lower_bound", "upper_bound", "maxrevflux", "maxforflux")


def load(src, f):
    if src == "nine":
        return json.load(open(os.path.join(DOCS, "ModelSEEDTemplates-loops23", "templates", "v7.0", f)))
    ref = MAIN if src == "main" else PR[src]
    return json.loads(subprocess.run(["git", "-C", REPO, "show", f"{ref}:templates/v7.0/{f}"], capture_output=True,
                                     text=True, check=True).stdout)


def rename(t, base, taken):
    """Give the roles and complexes that `t` adds, and that are already taken with other content, the next free ids."""
    new = {}
    for sec, pre in (("roles", "tftr"), ("complexes", "tcpx")):
        old = {x["id"] for x in base[sec]}
        clash = sorted(x["id"] for x in t[sec] if x["id"] not in old and x["id"] in taken[sec])
        n = max([int(re.sub(r"\D", "", i)) for i in old | set(taken[sec]) | {x["id"] for x in t[sec]} if i.startswith(pre)])
        for i in clash:
            n += 1
            new[i] = f"{pre}{n:05d}"
    s = json.dumps(t)
    for a, b in new.items():
        s = re.sub(rf"\b{a}\b", b, s)
    return json.loads(s), new


def build(name):
    out = os.path.join(DOCS, f"ModelSEEDTemplates-panel-{name}", "templates", "v7.0")
    os.makedirs(out, exist_ok=True)
    log = {"set": name, "main": MAIN, "sources": {str(s): PR.get(s, "loops23") for s in SETS[name]}, "files": {}}
    for f in FILES:
        m = load("main", f)
        lists = [s for s in m if isinstance(m[s], list) and m[s] and isinstance(m[s][0], dict) and "id" in m[s][0]]
        item = {s: collections.OrderedDict((x["id"], x) for x in m[s]) for s in lists}
        done, edits, ren = {}, [], {}
        for src in SETS[name]:
            base, t = load("main", f), load(src, f)
            added = {s: {k for (q, k, w) in done if q == s and w == "<item>" and done[q, k, w][0] != "REMOVED"} for s in lists}
            if {"roles", "complexes"} <= set(lists):
                same = {"roles": {x["id"] for x in t["roles"] if x["id"] in added["roles"] and item["roles"][x["id"]] == x}}
                clash = added["roles"] - same["roles"]           # the same text on a role that means something else is not the same
                same["complexes"] = {x["id"] for x in t["complexes"] if x["id"] in added["complexes"] and item["complexes"][x["id"]] == x
                                     and not clash & {r["templaterole_ref"].split("/")[-1] for r in x["complexroles"]}}
                t, r = rename(t, base, {s: added[s] - same[s] for s in ("roles", "complexes")})
                if r:
                    ren[str(src)] = r
            for s in t:
                assert s in lists or t[s] == m[s], (f, src, s, "a field outside the lists changed")
            for s in lists:
                a, b = {x["id"]: x for x in base[s]}, collections.OrderedDict((x["id"], x) for x in t[s])
                for k in list(a) + [k for k in b if k not in a]:
                    if k not in b:
                        ch = {"<item>": "REMOVED"}
                    elif k not in a:
                        ch = {"<item>": b[k]}
                    else:
                        ch = {q: b[k].get(q) for q in {**a[k], **b[k]} if a[k].get(q) != b[k].get(q)}
                    for q, v in ch.items():
                        if (s, k, q) in done:
                            assert done[s, k, q][0] == v, ("CONFLICT", f, s, k, q, done[s, k, q][1], src)
                            done[s, k, q][1].append(src)
                            continue
                        done[s, k, q] = [v, [src]]
                        if q != "<item>":
                            item[s][k][q] = v
                        elif v == "REMOVED":
                            del item[s][k]
                        else:
                            item[s][k] = v
        pat = PATCH.get(name, {})
        for k, why in pat.get("remove", {}).items():
            if item["reactions"].pop(k, None):
                done["reactions", k, "<item>"] = ["REMOVED", ["review: " + why]]
        for k, why in pat.get("forward", {}).items():
            x = item["reactions"].get(k)
            if x is None:
                continue
            assert (x["direction"], x["lower_bound"], x["GapfillDirection"]) == ("=", -1000, "="), (f, k, x["direction"])
            for q, v in (("direction", ">"), ("GapfillDirection", ">"), ("lower_bound", 0), ("maxrevflux", 0.0)):
                x[q] = v
                done["reactions", k, q] = [v, done.get(("reactions", k, q), [0, []])[1] + ["review: " + why]]
        first = {x["id"]: x for x in load("main", f)["reactions"]}
        for k, why in pat.get("keep_direction", {}).items():
            for q in DIRECTION if k in item["reactions"] else ():
                item["reactions"][k][q] = first[k][q]
                done.pop(("reactions", k, q), None)
            done["reactions", k, "(direction kept)"] = [first.get(k, {}).get("direction"), ["review: " + why]]
        for s in lists:
            m[s] = list(item[s].values())
        for (s, k, q), (v, who) in done.items():
            edits.append({"section": s, "id": k, "field": q, "new": v if len(json.dumps(v)) < 300 else "(see file)", "from": who})
        roles, cpx = {x["id"] for x in m["roles"]}, {x["id"] for x in m["complexes"]}
        for x in m["complexes"]:
            assert all(r["templaterole_ref"].split("/")[-1] in roles for r in x.get("complexroles", [])), (f, x["id"])
        cc = {x["id"] for x in m["compcompounds"]}
        for x in m["reactions"]:
            assert all(c.split("/")[-1] in cpx for c in x.get("templatecomplex_refs", [])), (f, x["id"])
            assert all(g["templatecompcompound_ref"].split("/")[-1] in cc for g in x["templateReactionReagents"]), (f, x["id"])
            assert (x["direction"], x["lower_bound"] < 0, x["upper_bound"] > 0) in \
                ((">", False, True), ("<", True, False), ("=", True, True)) or x["id"] not in {e["id"] for e in edits}, x["id"]
        txt = json.dumps(m)
        with open(os.path.join(out, f), "w") as fh:
            fh.write(txt)
        log["files"][f] = {"sha256": hashlib.sha256(txt.encode()).hexdigest(), "n_edits": len(edits), "renamed": ren, "edits": edits}
        print(name, f, len(m["reactions"]), "reactions,", len(edits), "field edits,", len({e["id"] for e in edits if e["section"] == "reactions"}),
              "reactions edited; renamed", ren)
    with open(os.path.join(DOCS, f"ModelSEEDTemplates-panel-{name}", "edits.json"), "w") as fh:
        json.dump(log, fh, indent=1)


if __name__ == "__main__":
    for q in sys.argv[1:]:
        build(q)
