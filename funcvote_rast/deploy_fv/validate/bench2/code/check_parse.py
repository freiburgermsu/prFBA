"""Parse equivalence: every record of a fold's hit file parsed by ijson (yajl2_c, use_float=True;
stage 1) and by orjson (fv_bench / ec_run) serialises to the same bytes (types, floats, key order).
python -B check_parse.py FOLD     (peak ~9 GB: the orjson side loads the whole file, as fv_bench does)"""
import sys
sys.dont_write_bytecode = True
import hashlib  # noqa: E402
import resource  # noqa: E402
import time  # noqa: E402

import ijson  # noqa: E402
import orjson  # noqa: E402

fold = int(sys.argv[1])
p = ("/home/freiburger/Documents/prFBA/region_validation/shared_reference/data/prfba/"
     f"f{fold:02d}_d100/hits/asv_top20_alignment_hits.json")
t = time.time()
a = {}
with open(p, "rb") as fh:
    for k, v in ijson.kvitems(fh, "", use_float=True):
        a[k] = hashlib.blake2b(orjson.dumps(v), digest_size=16).digest()
t1 = time.time()
with open(p, "rb") as fh:
    b = orjson.loads(fh.read())
keys_equal = list(a) == list(b)
diff = [k for k in b if a.get(k) != hashlib.blake2b(orjson.dumps(b[k]), digest_size=16).digest()]
print(f"fold {fold}: {len(a)} ijson / {len(b)} orjson records; key order equal {keys_equal}; "
      f"records differing {len(diff)} {diff[:5]}; ijson {t1 - t:.0f} s, orjson {time.time() - t1:.0f} s; "
      f"peak {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576:.1f} GB")
sys.exit(1 if diff or not keys_equal else 0)
