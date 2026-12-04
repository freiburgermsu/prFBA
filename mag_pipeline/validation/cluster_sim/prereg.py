"""Pre-registration of the cluster_sim full run (README.md section 2, amendment A6).

`sim preregister` writes PREREGISTRATION.json next to this file. Running it is the sign-off of
the full-run design: until the record exists, a non-pilot `prepare` refuses, and so do the
full-run launchers. The record holds:
  * the sha256 of README sections 1 and 2 (what is simulated; scoring and criterion) and the
    criterion itself (sim.CRITERION, with its sha256);
  * the design: sizes (sim.FULL), strata parameters, seed key, sigma, sample name, simulator
    constants;
  * the input stamps: path, size and sha256 of the V4 cells, the truth lineages, the PGFam panel
    index and the contig counts; a listing digest of hits_n500 (every file hashed, since it
    drives exclusion and strata) and of the contigs directory (names and sizes; the 33 Gbp are
    not hashed);
  * the code: sha256 of sim.py, simulate.py, score.py, prereg.py, tune.py, TUNING.md and the
    length study's scorer.py and study.py, plus cluster.rule_binding() (rule constants of
    cluster.DEFAULT_RULE, cluster.py, fragsearch.py);
  * the step-8 rule choice (README A7 (ii), TUNING.md): the tune decision written by
    `sim tune-select` (path, sha256, chosen rule). `sim preregister` refuses unless that decision
    is bindable (not a pilot), was made under the current TUNING.md and tune.py, and chose
    cluster.DEFAULT_RULE, and unless README section 2 names the same rule in place of the A7
    placeholder (readme_chosen_rule). Since the W6c-A review (2026-12-03, about 10:15 PM CST)
    it also refuses unless the code the decision was tuned with (its `code`: cluster.py up to
    its DEFAULT_RULE line, sim.py, score.py, the length study's scorer.py; tune.CODE_KEYS) is
    the current code, so the DEFAULT_RULE switch is the only change between tuning and sign-off.
`--supersede` replaces an existing record and appends the old one to
PREREGISTRATION_HISTORY.jsonl, so a re-registration stays visible. check_against (a full
prepare) also reports a tune decision file that changed or went missing since the record.

score.py writes CALIBRATION.json only for a non-pilot run whose config.json was prepared
against the current record and whose code and rule binding still match it; it appends every
non-pilot verdict, pass or fail, matched or not, to VERDICTS.jsonl (append-only).
"""
from __future__ import annotations

import hashlib
import json
import os
import re

from mag_pipeline import common as C

HERE = os.path.dirname(os.path.abspath(__file__))
README = os.path.join(HERE, "README.md")
RECORD = os.path.join(HERE, "PREREGISTRATION.json")
VERDICTS = os.path.join(HERE, "VERDICTS.jsonl")
TUNING_MD = os.path.join(HERE, "TUNING.md")
TUNE_DECISION = os.path.join(HERE, "TUNE_DECISION.json")
STAMPED_FILES = ("v4_cells", "truth", "pgfams", "contig_counts")
#: README sections whose text the record hashes (A7 is written inside sections 1 and 2)
README_SECTIONS = ("1", "2")
#: README A7 (ii): the line that names the full run's clustering rule; until sim tune-select has
#: chosen, it holds RULE_PLACEHOLDER and sim preregister refuses
CHOSEN_RULE_RE = re.compile(r"Chosen rule \(A7 \(ii\)\): `([^`]*)`")
RULE_PLACEHOLDER = "PLACEHOLDER: the rule sim tune-select chose"


def history_path(record):
    return os.path.splitext(record)[0] + "_HISTORY.jsonl"


def sha256_text(text):
    return hashlib.sha256(text.encode()).hexdigest()


def sha256_json(obj):
    return sha256_text(json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str))


def readme_sections(path=README, numbers=README_SECTIONS):
    """{number: sha256 of the section's text, heading line included, up to the next '## '}."""
    lines = open(path).read().split("\n")
    out = {}
    for n in numbers:
        start = next((i for i, x in enumerate(lines) if x.startswith(f"## {n}. ")), None)
        if start is None:
            raise ValueError(f"{path}: no section '## {n}. '")
        end = next((i for i in range(start + 1, len(lines)) if lines[i].startswith("## ")),
                   len(lines))
        out[n] = sha256_text("\n".join(lines[start:end]).rstrip("\n"))
    return out


def readme_chosen_rule(path=README):
    """The rule README section 2 names on its 'Chosen rule (A7 (ii))' line: None when the line
    is missing, RULE_PLACEHOLDER while the choice is pending, else the rule name."""
    m = CHOSEN_RULE_RE.search(open(path).read())
    return None if m is None else m.group(1).strip()


def file_entry(path):
    """{path, size, sha256} of a file (mtime is left out: a copy keeps the content)."""
    st = C.file_stamp(path)
    if st is None:
        raise FileNotFoundError(path)
    return {k: st[k] for k in ("path", "size", "sha256")}


def listing_digest(directory, *, hash_files):
    """{path, n, bytes, sha256} of a directory's regular files: sha256 over sorted lines
    'name<TAB>size[<TAB>sha256]' (file contents hashed only with hash_files)."""
    names = sorted(f for f in os.listdir(directory)
                   if os.path.isfile(os.path.join(directory, f)))
    h, tot = hashlib.sha256(), 0
    for f in names:
        p = os.path.join(directory, f)
        size = os.path.getsize(p)
        tot += size
        line = f"{f}\t{size}" + (f"\t{C.sha256_file(p)}" if hash_files else "")
        h.update((line + "\n").encode())
    return {"path": os.path.abspath(directory), "n": len(names), "bytes": tot,
            "sha256": h.hexdigest(), "contents_hashed": bool(hash_files)}


def code_entry():
    """sha256 of the simulation's and scorer's code plus cluster.rule_binding()."""
    from mag_pipeline import cluster as CL
    from mag_pipeline.validation.length_study import scorer as S
    from mag_pipeline.validation.length_study import study as ST
    files = {}
    for p in (os.path.join(HERE, "sim.py"), os.path.join(HERE, "simulate.py"),
              os.path.join(HERE, "score.py"), os.path.join(HERE, "prereg.py"),
              os.path.join(HERE, "tune.py"), TUNING_MD, S.__file__, ST.__file__):
        p = os.path.abspath(p).replace(".pyc", ".py")
        files[os.path.relpath(p, C.PRFBA)] = C.sha256_file(p)
    return {"files": files, "cluster": CL.rule_binding()}


def inputs_entry(paths):
    """paths: {v4_cells, truth, pgfams, contig_counts, hits_n500, contigs} -> stamps."""
    out = {k: file_entry(paths[k]) for k in STAMPED_FILES}
    out["hits_n500"] = listing_digest(paths["hits_n500"], hash_files=True)
    out["contigs"] = listing_digest(paths["contigs"], hash_files=False)
    return out


def design_entry(*, criterion, sizes, strata, seed_key, sigma, sample, simulator):
    return {"criterion": criterion, "criterion_sha256": sha256_json(criterion),
            "sizes": sizes, "strata": strata, "seed_key": seed_key, "sigma": sigma,
            "sample": sample, "simulator": simulator}


def tuning_entry(decision_path=TUNE_DECISION):
    """The step-8 rule choice the record binds (README A7 (ii)): {path, sha256, chosen,
    bindable, pilot, tuning_md_sha256, tune_py_sha256, code} of a `sim tune-select` decision
    (code: the sha256 of the code its designs were tuned with, tune.CODE_KEYS).
    FileNotFoundError when it is missing."""
    if not os.path.isfile(decision_path):
        raise FileNotFoundError(decision_path)
    d = C.read_json(decision_path)
    return {"path": os.path.abspath(decision_path), "sha256": C.sha256_file(decision_path),
            "kind": d.get("kind"), "chosen": d.get("chosen"), "how": d.get("how"),
            "bindable": d.get("bindable"), "pilot": d.get("pilot"),
            "tuning_md_sha256": (d.get("tuning_md") or {}).get("sha256"),
            "tune_py_sha256": (d.get("tune_py") or {}).get("sha256"),
            "code": d.get("code")}


def tuning_problems(entry, *, default_rule, readme_rule, tuning_md_sha256, tune_py_sha256,
                    code=None):
    """Why a tune decision cannot be bound by the pre-registration ([] = it can). code: the
    current code's sha256 by key (sim preregister passes tune.code_now() restricted to
    tune.CODE_KEYS, cluster.py compared up to its DEFAULT_RULE line); every key must equal the
    decision's `code`."""
    why = []
    if entry.get("kind") != "cluster_sim tune decision":
        why.append(f"not a tune decision (kind {entry.get('kind')!r})")
    if entry.get("pilot") or not entry.get("bindable"):
        why.append("a pilot decision is never bindable")
    if entry.get("tuning_md_sha256") != tuning_md_sha256:
        why.append("the decision was made under another TUNING.md")
    if entry.get("tune_py_sha256") != tune_py_sha256:
        why.append("the decision was made under another tune.py")
    if code is not None:
        dc = entry.get("code") or {}
        if not dc:
            why.append("the decision does not record the code its designs were tuned with "
                       "(made before the W6c-A review): run `sim tune-select` again")
        else:
            changed = [k for k in code if dc.get(k) != code[k]]
            if changed:
                why.append(f"the code changed since the tuning runs ({', '.join(changed)}); "
                           f"only cluster.py's DEFAULT_RULE line may change before the sign-off")
    if entry.get("chosen") != default_rule:
        why.append(f"the decision chose {entry.get('chosen')!r} but cluster.DEFAULT_RULE is "
                   f"{default_rule!r} (switch DEFAULT_RULE first)")
    if readme_rule in (None, RULE_PLACEHOLDER):
        why.append("README section 2 still holds the A7 (ii) placeholder: name the chosen rule")
    elif readme_rule != entry.get("chosen"):
        why.append(f"README section 2 names {readme_rule!r}, the decision {entry.get('chosen')!r}")
    return why


def build_record(*, design, inputs, readme=README, tuning=None):
    rec = {"kind": "cluster_sim preregistration", "created": C.now_ct(),
           "readme_sections_sha256": readme_sections(readme), "design": design,
           "inputs": inputs, "code": code_entry(),
           "note": ("written by `sim preregister`: running it is the sign-off of the full-run "
                    "design (README section 2, A6, A7). A non-pilot prepare refuses unless its "
                    "design, inputs, code and README sections 1-2 match this record.")}
    if tuning is not None:
        rec["tuning"] = tuning
    return rec


def write_record(rec, path=RECORD, *, supersede=False):
    if os.path.exists(path):
        if not supersede:
            raise SystemExit(f"{path} exists: pass --supersede to replace it (the old record is "
                             f"appended to {history_path(path)})")
        old = C.read_json(path)
        old["superseded"] = C.now_ct()
        with open(history_path(path), "a") as fh:
            fh.write(json.dumps(old, sort_keys=True) + "\n")
    C.write_json(path, rec)
    return path


def diff(expected, actual, prefix=""):
    """Paths where two JSON-like values differ (dicts compared key by key)."""
    if isinstance(expected, dict) and isinstance(actual, dict):
        out = []
        for k in sorted(set(expected) | set(actual), key=str):
            p = f"{prefix}.{k}" if prefix else str(k)
            if k not in expected or k not in actual:
                out.append(f"{p}: {'missing in the record' if k not in expected else 'missing now'}")
            else:
                out += diff(expected[k], actual[k], p)
        return out
    a = json.loads(json.dumps(expected, default=str))
    b = json.loads(json.dumps(actual, default=str))
    return [] if a == b else [f"{prefix}: record {str(a)[:80]} != now {str(b)[:80]}"]


def load_record(path=RECORD):
    if not os.path.isfile(path):
        return None
    return C.read_json(path)


def record_sha256(path=RECORD):
    return C.sha256_file(path) if os.path.isfile(path) else None


def check_against(rec, *, design, inputs, readme=README):
    """Mismatches of the current design, inputs, code and README sections 1-2 against rec, and,
    when rec binds a tune decision, of that decision file (missing, or another sha256)."""
    out = []
    out += diff(rec.get("design"), design, "design")
    out += diff(rec.get("inputs"), inputs, "inputs")
    out += diff(rec.get("code"), code_entry(), "code")
    out += diff(rec.get("readme_sections_sha256"), readme_sections(readme), "readme")
    tun = rec.get("tuning")
    if tun is not None:
        path = (tun or {}).get("path")
        if not path or not os.path.isfile(path):
            out.append(f"tuning: the tune decision {path} is missing")
        else:
            out += diff((tun or {}).get("sha256"), C.sha256_file(path), "tuning.sha256")
    return out


def append_verdict(entry, path=VERDICTS):
    """Append one verdict (JSON line) to the append-only log."""
    with open(path, "a") as fh:
        fh.write(json.dumps(entry, sort_keys=True, default=str) + "\n")
