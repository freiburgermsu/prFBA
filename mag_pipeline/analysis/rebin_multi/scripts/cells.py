"""Cells of the five-sample re-binning test (PREDECLARE.md section 4). Imported by the driver and eval scripts;
`python cells.py S` prints one line per cell: CELL POOL SEED SETS (comma list of c2b basenames)."""
import sys

PROD = ["mb2500_prod", "mx1000_prod", "cc2500_prod"]


def sfx(seed):
    return "" if seed == 1 else f"_s{seed}"


def reasm_cells():
    """Re-assembly sample (PREDECLARE.md section 8): MetaBAT2 1.5 kb per seed plus 2.5 kb, MaxBin2 1 kb, CONCOCT 1 kb."""
    return [dict(cell=f"M_s{seed}", pool="M", seed=seed,
                 sets=[f"mb1500_M{sfx(seed)}", "mb2500_M", "mx1000_M", f"cc1000_M{sfx(seed)}"]) for seed in (1, 2)]


def cells(S=None):
    if S is not None and S.endswith("_reasm"):
        return reasm_cells()
    out = [dict(cell="B", pool="B", seed=0, sets=PROD)]
    for pool in ("N", "Q"):
        for seed in (1, 2):
            out.append(dict(cell=f"{pool}_s{seed}", pool=pool, seed=seed,
                            sets=[f"mb1500_{pool}{sfx(seed)}", f"mx1000_{pool}", f"cc1000_{pool}{sfx(seed)}"]))
    for seed in (1, 2):
        out.append(dict(cell=f"A_s{seed}", pool="A", seed=seed,
                        sets=PROD + [f"mb1500_A{sfx(seed)}", f"cc1000_A{sfx(seed)}"]))
    return out


if __name__ == "__main__":
    for c in cells(sys.argv[1] if len(sys.argv) > 1 else None):
        print(c["cell"], c["pool"], c["seed"], ",".join(c["sets"]))
