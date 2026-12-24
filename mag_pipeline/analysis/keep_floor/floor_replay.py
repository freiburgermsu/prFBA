"""Read-only replay of refine.finalize() on copies of production runs, for the CheckM1 keep floor (2026-12-24).

For each sample: copy run.json, refine_state.json, iter*/ (without qc/input, qc/checkm2, qc/gunc and synth/ other than
synth/manifest.json) and final/qc/checkm1* into WORK/<run>, run finalize() there twice and compare its
refine_summary.tsv with production's:
  off: the floor turned off (qc.checkm1_floor with floor=None): must equal production byte for byte;
  on:  the floor at 30: the cells that differ from production are listed.
Nothing under runs/salterns_all is written. Usage: floor_replay.py WORK OUT.json [SAMPLE ...]
"""
import functools
import json
import os
import shutil
import subprocess
import sys

sys.path.insert(0, "/home/freiburger/Documents/prFBA")
from mag_pipeline import common as C          # noqa: E402
from mag_pipeline import qc as Q              # noqa: E402
from mag_pipeline import refine as RF         # noqa: E402

ROOT = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all"
TAG = "combined_031"
GUARDED = []
EXCL = ["--exclude=qc/input/", "--exclude=qc/checkm2/", "--exclude=qc/gunc/",
        "--include=synth/", "--include=synth/manifest.json", "--exclude=synth/**"]


def _guard():
    """Refuse any write, rename, delete, link or mkdir under ROOT (no read-only mount is possible on this host)."""
    import builtins
    real = os.path.realpath(ROOT) + os.sep

    def bad(path):
        try:
            return os.path.realpath(os.fspath(path)).startswith(real)
        except TypeError:
            return False

    def deny(name, path):
        raise PermissionError(f"replay guard: {name} under production refused: {path}")
    _open = builtins.open

    def g_open(file, mode="r", *a, **k):
        if any(c in mode for c in "wax+") and bad(file):
            deny("open", file)
        return _open(file, mode, *a, **k)
    builtins.open = g_open
    for mod, names in ((os, ("remove", "unlink", "rmdir", "makedirs", "mkdir", "symlink", "link", "rename",
                             "replace", "truncate", "chmod")), (shutil, ("rmtree", "move", "copy", "copy2",
                                                                         "copyfile", "copytree"))):
        for n in names:
            f = getattr(mod, n)

            def wrap(*a, _f=f, _n=n, **k):
                targets = a[1:2] if _n in ("symlink", "link", "rename", "replace", "move", "copy", "copy2",
                                           "copyfile", "copytree") else a[:1]
                for t in targets:
                    if bad(t):
                        deny(_n, t)
                return _f(*a, **k)
            setattr(mod, n, wrap)


def replica(src, dst):
    os.makedirs(os.path.join(dst, "final", "qc"), exist_ok=True)
    for f in ("run.json", "refine_state.json"):
        shutil.copy2(os.path.join(src, f), os.path.join(dst, f))
    for d in sorted(os.listdir(src)):
        if d.startswith("iter") and os.path.isdir(os.path.join(src, d)):
            subprocess.run(["rsync", "-a", *EXCL, os.path.join(src, d) + "/", os.path.join(dst, d) + "/"], check=True)
    for d in ("checkm1", "checkm1_fixed"):
        s = os.path.join(src, "final", "qc", d)
        if os.path.isdir(s):
            subprocess.run(["rsync", "-a", "--exclude=bins/", s + "/", os.path.join(dst, "final", "qc", d) + "/"],
                           check=True)


def main(work, out, samples):
    assert not os.path.realpath(work).startswith(os.path.realpath(ROOT))
    orig = Q.checkm1_floor
    res = {}
    for s in samples:
        src, dst = os.path.join(ROOT, f"{s}.{TAG}"), os.path.join(work, f"{s}.{TAG}")
        if os.path.exists(dst):
            shutil.rmtree(dst)
        replica(src, dst)
        if not GUARDED:
            _guard()
            GUARDED.append(1)
        prod_p = os.path.join(src, "final", "refine_summary.tsv")
        prod_txt = open(prod_p).read()
        prod = {r["mag"]: r for r in C.read_tsv(prod_p)}
        rep = os.path.join(dst, "final", "refine_summary.tsv")
        Q.checkm1_floor = functools.partial(orig, floor=None)
        try:
            RF.finalize(dst)
        finally:
            Q.checkm1_floor = orig
        off_equal = open(rep).read() == prod_txt
        RF.finalize(dst)
        on = {r["mag"]: r for r in C.read_tsv(rep)}
        diffs = [(m, c, prod[m][c], on[m][c]) for m in prod for c in prod[m] if prod[m][c] != on[m][c]]
        meta = C.read_json(os.path.join(dst, "final", "manifest.json"))["_meta"].get("keep_rule")
        res[s] = {"mags": len(prod), "off_equal": off_equal, "on_diffs": diffs, "keep_rule": meta,
                  "kept_prod": sum(r["keep_final"] in ("1", "True") for r in prod.values()),
                  "kept_on": sum(r["keep_final"] in ("1", "True") for r in on.values())}
        print(s, "off_equal", off_equal, "on_diffs", diffs, flush=True)
        shutil.rmtree(dst)
        C.write_json(out, res)
    return res


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
