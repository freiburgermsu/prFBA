import sys, numpy as np
sys.path.insert(0, "scripts"); import bench_common as BC
R = BC.Refs("inputs"); Q = BC.Queries("inputs", sys.argv[1])
for f in sys.argv[2:]:
    z = np.load(f); keys = list(z["keys"]); kix = {k: i for i, k in enumerate(Q.key)}
    acc = np.zeros(7); called = np.zeros(7); n = np.zeros(7)
    for k, lf, cf in zip(keys, z["leaf"], z["conf"]):
        t = Q.truth[kix[k]]
        for r in range(7):
            if not t[r]: continue
            n[r] += 1
            if lf < 0: continue
            p = R.leaf_path[lf][r]
            if BC.is_placeholder(p): continue
            called[r] += 1; acc[r] += (p == t[r])
    print(f, "n", n.astype(int), "called", called.astype(int), "correct/called", np.round(acc/np.maximum(called,1),3), "meanconf", np.round(z["conf"].mean(0),3))
