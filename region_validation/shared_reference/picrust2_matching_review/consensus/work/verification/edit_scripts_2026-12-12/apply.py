"""Apply exact, once-only replacements; abort on any miss."""
import sys, json
def apply(path, edits, dry=False):
    s = open(path).read()
    for i, (old, new) in enumerate(edits):
        n = s.count(old)
        if n != 1:
            print(f"MISS edit {i}: count={n}: {old[:120]!r}"); sys.exit(1)
        s = s.replace(old, new)
    if not dry:
        open(path, "w").write(s)
    print(f"{path}: {len(edits)} edits applied")
