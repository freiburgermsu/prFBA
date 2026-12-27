"""Stage 1 must stop before streaming when the live tree's pfunc_estimator.py differs from the worktree's."""
import sys
sys.dont_write_bytecode = True
import os  # noqa: E402
V = "/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/smoke/v2/petest"
sys.path.insert(0, "/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/code")
import stage1_select as S1  # noqa: E402
alt = os.path.join(V, "repo")
os.makedirs(alt, exist_ok=True)
src = open(os.path.expanduser("~/Documents/prFBA/pfunc_estimator.py")).read()
open(os.path.join(alt, "pfunc_estimator.py"), "w").write(src + "\n# altered copy for the bench2 mismatch test\n")
orig = S1.load_dfv_common


def patched():
    D = orig()
    D.REPO = alt
    return D


S1.load_dfv_common = patched
sys.argv = ["stage1_select.py", "--fold", "1", "--depth", "100", "--limit", "300", "--out-root", os.path.join(V, "out")]
try:
    S1.main()
    print("NO EXIT: test FAILED")
except SystemExit as e:
    print("EXIT:", e)
print("output folder created:", os.path.exists(os.path.join(V, "out")))
