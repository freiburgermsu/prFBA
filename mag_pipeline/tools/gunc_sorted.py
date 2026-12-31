"""GUNC 1.1.1 with its input listing sorted: qc.run_gunc runs this with the GUNC env's python in place of the `gunc`
launcher (<env>/bin/python gunc_sorted.py run --input_dir ...). GUNC joins all gene calls into one DIAMOND query in
glob.glob(<input_dir>/*<suffix>) order (gunc/gunc.py:485), which depends on the file system; sorted, the order is the
same everywhere. GUNC's own main() runs unchanged; nothing in the env is changed. Measured 2026-12-30 (FM and FF give
the same output sorted; analysis/ff_parity/gunc_order_2026-12-30/RESULT.md), adopted by Andrew 10:51 PM CST."""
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
