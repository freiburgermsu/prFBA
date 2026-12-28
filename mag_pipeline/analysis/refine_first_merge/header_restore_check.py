"""step7_headers, restore test (R2_restored_D_shore, 2026-12-28).

    python header_restore_check.py RUN CHECK.jsonl.gz JOURNAL_OF_THE_APPLY.jsonl

After step7_headers restore: every key's genome, object and taxonomy hold the bytes the check recorded as old,
with the journal's mtime; progress/manifest copies and stamps are the old ones."""
import json, os, sys
sys.path.insert(0, os.path.expanduser("~/Documents/prFBA"))
from mag_pipeline import step7_headers as H, fragments as FR, common as C
run, check, journal = sys.argv[1:4]
R = H.load_run(run); synth = R["synth"]
man = C.read_json(FR.paths(R["run"])["manifest"])
J = {}
for l in open(journal):
    if l.strip():
        x = json.loads(l); J[x["key"]] = x
bad, n = [], 0
for x in H.read_lines(check):
    if x["status"] != "equal": continue
    n += 1; k = x["key"]; e = R["entries"][k]; rels = H.key_rels(k, e)
    for role in ("genome", "genome_object", "taxonomy"):
        p = os.path.join(synth, rels[role]); f = x["files"][role]
        sha = C.sha256_file(p) if os.path.isfile(p) else None
        if sha != f["old_sha256"]: bad.append((k, role, "sha"))
    for where, ent in (("progress", e), ("manifest", man.get(k))):
        for kk, v in (x.get("entry_old") or {}).items():
            if (ent or {}).get(kk) != v: bad.append((k, where, kk))
        for role in ("genome", "genome_object"):
            st = ((ent or {}).get("files") or {}).get(role) or {}
            if st.get("sha256") != x["files"][role]["old_sha256"]: bad.append((k, where, "stamp " + role))
    jm = (J.get(k) or {}).get("mtime_ns") or {}
    for role, mt in (jm.items() if isinstance(jm, dict) else []):
        p = os.path.join(synth, rels.get(role, ""))
        if os.path.isfile(p) and os.stat(p).st_mtime_ns != mt: bad.append((k, role, "mtime"))
print(json.dumps({"keys": n, "problems": len(bad), "first": bad[:10],
                  "header_fix_in_manifest": "header_fix" in (man.get("_meta") or {}),
                  "header_fix_json": os.path.exists(os.path.join(synth, "header_fix.json"))}))
