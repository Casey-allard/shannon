"""d5: strength probe of SDP relaxations for alpha_w(Q^m). Run: m=2 all variants; m=3 th, th+ (thF stopped: too slow in cvxpy).
TH body: Y = [[1, x^T],[x, X]] psd, diag X = x, X_uv = 0 on edges.  Variants:
  th   : TH (= weighted theta)
  th+  : + X >= 0 (Schrijver theta')
  thF  : th+ + fiber cuts  sum_{fiber Q^j} q x <= alpha_w(Q^j)  (j < m)
  thFL : thF + lifted fiber cuts  sum_{u in fiber} q_u X_uv <= alpha_w(Q^j) x_v  and
                                  sum_{u in fiber} q_u (x_u - X_uv) <= alpha_w(Q^j) (1 - x_v)
"""
import itertools, sys, time
import numpy as np
import cvxpy as cp

Q = [37, 19, 8, 8, 26]
AL = {1: 45, 2: 2089, 3: 94453}


def build(m):
    W = list(itertools.product(range(5), repeat=m))
    ix = {w: i for i, w in enumerate(W)}
    wt = np.array([np.prod([Q[c] for c in w]) for w in W], float)
    E = [(i, j) for i, j in itertools.combinations(range(len(W)), 2)
         if all((a - b) % 5 in (0, 1, 4) for a, b in zip(W[i], W[j]))]
    fibers = []
    for j in range(1, m):
        for coords in itertools.combinations(range(m), j):
            rest = [c for c in range(m) if c not in coords]
            for fix in itertools.product(range(5), repeat=m - j):
                mem = []
                for y in itertools.product(range(5), repeat=j):
                    w = [0] * m
                    for c, a in zip(coords, y): w[c] = a
                    for c, a in zip(rest, fix): w[c] = a
                    mem.append((ix[tuple(w)], float(np.prod([Q[a] for a in y]))))
                fibers.append((j, mem))
    return W, wt, E, fibers


def solve(m, variant):
    W, wt, E, fibers = build(m)
    n = len(W)
    Y = cp.Variable((n + 1, n + 1), symmetric=True)
    x = Y[0, 1:]
    cons = [Y >> 0, Y[0, 0] == 1] + [Y[i + 1, i + 1] == Y[0, i + 1] for i in range(n)]
    cons += [Y[i + 1, j + 1] == 0 for i, j in E]
    if variant in ("th+", "thF", "thFL"):
        cons += [Y >= 0]
    if variant in ("thF", "thFL"):
        for j, mem in fibers:
            idx = [i for i, _ in mem]; c = np.array([c for _, c in mem])
            cons.append(c @ cp.hstack([x[i] for i in idx]) <= AL[j])
            if variant == "thFL":
                for v in range(n):
                    col = cp.hstack([Y[i + 1, v + 1] for i in idx])
                    cons.append(c @ col <= AL[j] * x[v])
                    cons.append(c @ cp.hstack([x[i] for i in idx]) - c @ col <= AL[j] * (1 - x[v]))
    pr = cp.Problem(cp.Maximize(wt @ x), cons)
    pr.solve(solver=cp.CLARABEL)
    return pr.value


if __name__ == "__main__":
    m = int(sys.argv[1])
    for var in sys.argv[2:]:
        t0 = time.time()
        print(f"m={m} {var}: {solve(m, var):.4f}  (alpha_w = {AL.get(m, '?')})  [{time.time()-t0:.1f}s]", flush=True)
