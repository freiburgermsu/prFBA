"""CheckM2 1.1.0 with every directory listing sorted: qc.run_checkm2's launcher (adopted by Andrew 2026-12-29 ~12:30 AM
CST, "sorting checkm2 results makes sense for the sake generating and storing reproducible numbers"; parity tests in
analysis/ff_parity/checkm2_sort_2026-12-28/ and diamond_ff_2026-12-29/).

Run with the checkm2 env's python, in place of the `checkm2` launcher:
    <checkm2 env>/bin/python checkm2_sorted.py predict --input BINS ...
CheckM2 lists its protein files with os.listdir (checkm2/fileManager.py:182, verify_prodigal_output), whose order
depends on the file system, and runs DIAMOND (--max-target-seqs 1) on chunks of 250 genomes in that order, so its
numbers depend on which genomes share a chunk. Sorting every listing of this process makes the chunks the same on
every file system and machine. Nothing in the shared env is changed.
"""
import os
import sys

_listdir = os.listdir


def _sorted_listdir(path="."):
    return sorted(_listdir(path))


os.listdir = _sorted_listdir

from checkm2.main import main  # noqa: E402  (after the patch, so every module sees the sorted listing)

if __name__ == "__main__":
    sys.argv[0] = "checkm2"
    sys.exit(main())
