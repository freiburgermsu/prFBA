"""GUNC 1.1.1 with glob.glob sorted (a measurement wrapper; analysis/ff_parity/gunc_order_2026-12-30/PLAN.md).
Run with the bt_gunc env's python in place of the `gunc` launcher: <env>/bin/python gunc_sorted.py run --input_dir ...
GUNC joins all gene calls into one DIAMOND query in glob.glob(input_dir/*suffix) order (gunc/gunc.py:485), which
depends on the file system; sorted, the order is the same everywhere. Nothing in the env is changed."""
import glob
import sys

_glob = glob.glob


def _sorted_glob(*args, **kwargs):
    return sorted(_glob(*args, **kwargs))


glob.glob = _sorted_glob

from gunc.gunc import main  # noqa: E402

if __name__ == "__main__":
    sys.argv[0] = "gunc"
    sys.exit(main())
