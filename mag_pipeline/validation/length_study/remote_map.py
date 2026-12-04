#!/usr/bin/env python3
"""Stand-alone E1 mapping of the length study for another machine (poplar).

Imports only the standard library, mag_pipeline.common / mag_pipeline.fragsearch and prFBA's
select_references (all standard-library only), so any Python >= 3.8 runs it without the FM venv.
It calls the same fragsearch.map_fragments as `study.py map-e1` and writes the same files:
<out> (gzipped PAF without CIGAR/cs/MD) and map.json beside it.

    MAGP_MINIMAP2=<minimap2 2.28> python3 remote_map.py --queries Q --targets T --out E1/hits.paf.gz \
        --threads 32 --split-index 4G [--extra study|production] [--tmp-dir D]

Code layout it accepts: this file next to a `mag_pipeline/` package and `select_references.py`
(how run_full_poplar.sh stages it), or its home in prFBA/mag_pipeline/validation/length_study/.
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (os.path.abspath(os.path.join(HERE, "..", "..", "..")), HERE):
    if os.path.isdir(os.path.join(_p, "mag_pipeline")) and _p not in sys.path:
        sys.path.insert(0, _p)

from mag_pipeline import common as C            # noqa: E402
from mag_pipeline import fragsearch as F        # noqa: E402

EXTRAS = {"study": F.STUDY_MM_EXTRA, "production": F.PRODUCTION_MM_EXTRA}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--queries", required=True)
    ap.add_argument("--targets", required=True, help="file with one target FASTA path per line "
                    "(same order as the study's targets.txt: the order fixes the index partition)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--split-index", default="4G")
    ap.add_argument("--extra", choices=sorted(EXTRAS), default="study")
    ap.add_argument("--tmp-dir", default=None)
    a = ap.parse_args(argv)
    targets = [x.strip() for x in open(a.targets) if x.strip()]
    missing = [t for t in targets if not os.path.exists(t)]
    if missing:
        raise SystemExit(f"{len(missing)} target FASTAs missing, e.g. {missing[:3]}")
    summary = F.map_fragments(a.queries, targets, a.out, preset="map-ont", threads=a.threads,
                              split_index=a.split_index or None, extra=EXTRAS[a.extra],
                              tmp_dir=a.tmp_dir)
    summary.update(extra_name=a.extra, host=os.uname().nodename,
                   provenance=dict(fragsearch_sha256=C.sha256_file(F.__file__),
                                   common_sha256=C.sha256_file(C.__file__)))
    with open(os.path.join(os.path.dirname(os.path.abspath(a.out)), "map.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
        fh.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
