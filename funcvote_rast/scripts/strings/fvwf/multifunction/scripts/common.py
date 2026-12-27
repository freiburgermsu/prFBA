"""Shared rules. split variants:
 whole   the RAST string as one term (gf_core.msgenome, the GEM harness today)
 split   SEED's own rule: SeedUtils::roles_of_function / ModelSEEDpy split_role: \s*;\s+ | \s+[@/]\s+  (parts only)
 sa      split on ' / ' and ' @ ' only; '; ' strings stay whole
 slash   split on ' / ' only
 both    whole string kept AND its parts added"""
import os, re, sys
O = os.path.expanduser("~/prfba_funcvote/fvwf/multifunction")
FV = os.path.expanduser("~/prfba_funcvote/function_cache/fv1/records")
DOCS = "/home/freiburger/Documents"
SEP = re.compile(r"\s*;\s+|\s+[@/]\s+")
R_ALL, R_SA, R_SL, R_AT, R_SC = SEP, re.compile(r"\s+[@/]\s+"), re.compile(r"\s+/\s+"), re.compile(r"\s+@\s+"), re.compile(r"\s*;\s+")


def parts(s, rx=R_ALL): return [p.strip() for p in rx.split(s) if p.strip()]
def norm(s): return re.sub(r"[\W_]+", "", s.strip().lower())   # msgenome.normalize_role
def seps(s): return "".join(c for c, rx in (("/", R_SL), ("@", R_AT), (";", R_SC)) if rx.search(s))


def variant(fns, v):
    if v == "whole": return set(fns)
    rx = {"split": R_ALL, "both": R_ALL, "sa": R_SA, "slash": R_SL}[v]
    out = {p for f in fns for p in parts(f, rx)}
    return out | set(fns) if v == "both" else out
