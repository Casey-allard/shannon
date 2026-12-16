"""Seat alpha, round 8.  p-adic Schatten ("Smith-Chernoff") bound.

Claim tested: let A be an integer matrix on V(G) with A[u][v] = 0 for u != v non-adjacent,
and v_p(A[v][v]) <= k for every v.  Let e_1 <= e_2 <= ... be the p-adic valuations of the
Smith invariant factors of A.  Then
    alpha(G)  <= #{i : e_i <= k}                         (one copy)
    Theta(G)  <= beta := min_{0<x<=1} x^{-k} sum_i x^{e_i}   (all powers, Chernoff)
The matrix M = A / p^k has unit-size diagonal but NON-INTEGRAL edge entries; this is the
regime not covered by Stage 38 quick seal S1 (which assumed M integral).
"""
import itertools, math, random, sys

def smith_vals(A, p, m):
    """p-adic valuations of invariant factors of integer matrix A, computed mod p^m.
    Valuations >= m are returned as m (pessimistic for the bound)."""
    q = p ** m
    M = [[a % q for a in row] for row in A]
    n = len(M); nc = len(M[0])
    def val(a):
        if a == 0: return m
        v = 0
        while a % p == 0:
            a //= p; v += 1
        return v
    rows = list(range(n)); cols = list(range(nc)); out = []
    while rows and cols:
        best = None
        for i in rows:
            Mi = M[i]
            for j in cols:
                v = val(Mi[j])
                if best is None or v < best[0]:
                    best = (v, i, j)
                    if v == 0: break
            if best[0] == 0: break
        v, pi, pj = best
        out.append(v)
        if v >= m:
            out.extend([m] * (min(len(rows), len(cols)) - 1)); break
        pe = p ** v
        u = (M[pi][pj] // pe) % q
        uinv = pow(u, -1, q)
        rows.remove(pi); cols.remove(pj)
        prow = M[pi]
        for i in rows:
            c = M[i][pj]
            if c:
                f = (c // pe) * uinv % q
                Mi = M[i]
                for j in cols:
                    Mi[j] = (Mi[j] - f * prow[j]) % q
    out.sort()
    return out

def beta(evals, k, m):
    """min over x in (0,1] of x^{-k} sum x^{e_i}; e_i == m treated as given."""
    cnt = {}
    for e in evals: cnt[e] = cnt.get(e, 0) + 1
    def P(x): return sum(c * x ** (e - k) for e, c in cnt.items())
    best = P(1.0); bx = 1.0
    lo, hi = 1e-9, 1.0
    # P is convex in log x: golden section on t=log x
    a, b = math.log(lo), 0.0
    g = (math.sqrt(5) - 1) / 2
    c = b - g * (b - a); d = a + g * (b - a)
    for _ in range(200):
        if P(math.exp(c)) < P(math.exp(d)): b = d
        else: a = c
        c = b - g * (b - a); d = a + g * (b - a)
    x = math.exp((a + b) / 2)
    if P(x) < best: best, bx = P(x), x
    return best, bx

def cycle_edges(n):
    return {(i, (i + 1) % n) for i in range(n)} | {((i + 1) % n, i) for i in range(n)}

def alpha(nv, edges):
    best = 0
    for mask in range(1 << nv):
        vs = [i for i in range(nv) if mask >> i & 1]
        if len(vs) <= best: continue
        if all((a, b) not in edges for a in vs for b in vs if a < b): best = len(vs)
    return best

if __name__ == "__main__":
    random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    # 1. soundness test of the one-copy bound on random graphs / random matrices
    bad = 0; tot = 0
    for trial in range(4000):
        nv = random.randint(3, 8)
        edges = set()
        for a in range(nv):
            for b in range(a + 1, nv):
                if random.random() < 0.5: edges |= {(a, b), (b, a)}
        al = alpha(nv, edges)
        p = random.choice([2, 3, 5]); k = random.randint(0, 3); m = 12
        A = [[0] * nv for _ in range(nv)]
        for a in range(nv):
            A[a][a] = p ** random.randint(0, k) * random.choice([x for x in range(1, 50) if x % p])
            for b in range(nv):
                if (a, b) in edges:
                    A[a][b] = random.choice([0, 1, 1, p, p * p, random.randint(-20, 20)])
        ev = smith_vals(A, p, m)
        cnt = sum(1 for e in ev if e <= k)
        tot += 1
        if cnt < al: bad += 1; print("VIOLATION", nv, sorted(edges), A, p, k, ev, al)
    print("soundness trials", tot, "violations", bad)
