"""Seat T: Marton type of theta_w(base) vs the weighted empirical letter type of a k-zone code (explicit words from
the zone product).  Type of a code = sum_words w(word) * (letter counts)/m / W."""
import sys, itertools
import numpy as np, cvxpy as cp
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from t_verify_words import base
from t_expand_zones import realise

def theta_type(let, w, N):
    k = len(let); r = np.sqrt(np.array(w, float))
    X = cp.Variable((k, k), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, j] == 0 for i in range(k) for j in range(i + 1, k) if N[i, j]]
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(r, r), X))), cons); p.solve(solver=cp.CLARABEL)
    Xv = np.array(X.value)
    return r * (Xv @ r) / p.value

bname, fn, ms = sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3].split(",")]
let, w, N = base(bname)
tt = theta_type(let, w, N)
cnt = np.zeros(len(let), dtype=object); W = 0
with open(fn) as fh:
    for line in fh:
        line = line.strip()
        if not line or line.startswith("#"): continue
        zs = [z.strip() for z in line.split("||")]
        sets = [realise(z, m) for z, m in zip(zs, ms)]
        for z, S in enumerate(sets):
            pass
        # weight and counts via product structure
        zw = []; zc = []
        for S in sets:
            tw = 0; tc = np.zeros(len(let), dtype=object)
            for x in S:
                p = 1
                for c in x: p *= w[let.index(c)]
                tw += p
                for c in x: tc[let.index(c)] += p
            zw.append(tw); zc.append(tc)
        tot = 1
        for v in zw: tot *= v
        W += tot
        for z in range(len(sets)):
            other = tot // zw[z]
            cnt += zc[z] * other
m = sum(ms)
emp = np.array([float(c) / float(W) / m for c in cnt])
print("letters      ", "  ".join(f"{c:>7}" for c in let))
print("theta type   ", "  ".join(f"{x:7.4f}" for x in tt))
print("code type    ", "  ".join(f"{x:7.4f}" for x in emp), f"  (rate {float(W) ** (1/m):.6f})")
