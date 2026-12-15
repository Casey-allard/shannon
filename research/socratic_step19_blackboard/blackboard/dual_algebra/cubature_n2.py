"""Complex circulant minrank of complement(C_7)^{*n} (OR power) over C
== minimal N of a (signed, WLOG real-weight) cubature on the grid mu_7^n exact on
the Laurent monomials z^x, x in Q={-1,0,1}^n  (Sum_k h_k w^{k.x} = delta_{x,0}).
n=2 exhaustive with node 0 fixed (translation symmetry), batched least squares."""
import itertools, sys, numpy as np
n = 2
Q = [x for x in itertools.product((-1, 0, 1), repeat=n)]
Qh = [x for x in Q if x > tuple([0] * n)]          # one of each +-pair
K = list(itertools.product(range(7), repeat=n))
rows, rhs = [[1.0] * len(K)], [1.0]
for x in Qh:
    ang = np.array([2 * np.pi * (sum(a * b for a, b in zip(k, x)) % 7) / 7 for k in K])
    rows += [list(np.cos(ang)), list(np.sin(ang))]
    rhs += [0.0, 0.0]
B, e = np.array(rows), np.array(rhs)                 # (1+2|Qh|) x 49 real system
def search(N, chunk=200000):
    hits = []
    it = itertools.combinations(range(1, len(K)), N - 1)
    while True:
        block = list(itertools.islice(it, chunk))
        if not block:
            break
        idx = np.array([[0] + list(b) for b in block])
        M = B[:, idx].transpose(1, 0, 2)              # (batch, m, N)
        P = np.linalg.pinv(M)                          # (batch, N, m)
        h = P @ e
        res = np.linalg.norm(np.einsum('bmn,bn->bm', M, h) - e, axis=1)
        for j in np.nonzero(res < 1e-8)[0]:
            hits.append((idx[j], h[j]))
    return hits
for N in range(3, 8):
    hits = search(N)
    print(f"N={N}: #node-sets (0 fixed) giving exact rule = {len(hits)}", flush=True)
    if hits:
        for idx, h in hits[:3]:
            print("   nodes", [K[i] for i in idx], "weights", np.round(h, 5), flush=True)
        break
