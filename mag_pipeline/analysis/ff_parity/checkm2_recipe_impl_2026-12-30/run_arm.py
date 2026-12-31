"""One arm of PLAN.md: qc.run_checkm2 from the frozen code copy CODE (its prFBA folder) on INPUT into OUT, 8 threads."""
import sys

code, inp, out = sys.argv[1:4]
sys.path.insert(0, code)
from mag_pipeline import qc as Q  # noqa: E402

assert Q.__file__.startswith(code), f"imported {Q.__file__}, not the copy under {code}"
print(Q.run_checkm2(inp, out, threads=8))
