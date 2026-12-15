"""Independent check of exact PP at m = 3 for given (q, n): alpha_w(H^3) vs Z_3 = sum_j C(3,j) n^(3-j) alpha_w(Q^j).
alpha(Q^j), j<=2 by the pure-python B&B of o1 (exact); alpha(H^3) and alpha(Q^3) by the pure-python B&B as well
(216 / 125 vertices), no CP-SAT involved."""
import itertools, sys
from math import comb
from o1_mwis import mwis, ladj, QADJ, HADJ

def power(L, Lw, E, m):
    V = list(itertools.product(L, repeat=m)); idx = {v: i for i, v in enumerate(V)}
    w = []
    for v in V:
        p = 1
        for l in v: p *= Lw[l]
        w.append(p)
    nbr = [0] * len(V)
    for i, u in enumerate(V):
        msk = 0
        for j, v in enumerate(V):
            if i != j and all(a == b or ladj(E, a, b) for a, b in zip(u, v)): msk |= 1 << j
        nbr[i] = msk
    return V, w, nbr

if __name__ == "__main__":
    q = [int(t) for t in sys.argv[1].split(",")]; n = int(sys.argv[2]); m = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    aQ = [1]
    for j in range(1, m + 1):
        V, w, nbr = power(range(5), q, QADJ, j); aQ.append(mwis(len(V), w, nbr)[0])
    Z = sum(comb(m, j) * n ** (m - j) * aQ[j] for j in range(m + 1))
    wH = list(q) + [n]; wH[0] = q[0] + n
    V, w, nbr = power(range(6), wH, HADJ, m); aH, sel = mwis(len(V), w, nbr)
    code = [V[i] for i in range(len(V)) if sel >> i & 1]
    print("q", q, "n", n, "m", m, "alpha(Q^j)", aQ, "Z_m", Z, "alpha(H^m)", aH, "deficit", Z - aH)
    print("optimal H^m code:", ["".join("BAVHDN"[l] for l in c) for c in code])
