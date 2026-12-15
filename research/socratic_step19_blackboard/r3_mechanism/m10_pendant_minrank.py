"""r3 m10: minrank over GF(2), GF(3) of H = C5 (B,A,V,H,D) + pendant N ~ B (6 vertices), and of C5 itself.
Fitting matrix: M_ii != 0, M_ij = 0 for non-adjacent i != j, arbitrary on edges (not necessarily symmetric)."""
import itertools, numpy as np
def rank_mod(M, p):
    M = [list(r) for r in M]; n = len(M); c = len(M[0]); r = 0
    for col in range(c):
        piv = next((i for i in range(r, n) if M[i][col] % p), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]; inv = pow(M[r][col], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(n):
            if i != r and M[i][col] % p:
                f = M[i][col]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        r += 1
    return r
def minrank(nv, edges, p):
    E = sorted({(a, b) for a, b in edges} | {(b, a) for a, b in edges})
    best = nv
    for diag in itertools.product(range(1, p), repeat=nv):
        for vals in itertools.product(range(p), repeat=len(E)):
            M = [[0] * nv for _ in range(nv)]
            for i in range(nv): M[i][i] = diag[i]
            for (a, b), v in zip(E, vals): M[a][b] = v
            best = min(best, rank_mod(M, p))
        if p == 2: break
    return best
C5 = [(i, (i + 1) % 5) for i in range(5)]
H = C5 + [(0, 5)]
for p in (2, 3):
    print(f"GF({p}): minrk(C5)={minrank(5, C5, p)}  minrk(C5+pendant)={minrank(6, H, p)}", flush=True)
