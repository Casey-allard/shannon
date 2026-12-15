"""Lead's B2.6 test, circulant (Z7^n-invariant) ansatz for minrk_C of the OR-power C7bar^{*n}:
minimise |supp ghat| over g : Z7^n -> C with g(0) != 0 and g = 0 on D = {0,±1}^n minus 0 (edges of C7^n).
(A Z7^n-circulant matrix M[x,y] = g(x-y) is a fitting matrix of C7bar^{*n} iff g vanishes on D and
g(0) != 0; its rank is |supp ghat|.) n = 2: exhaustive over |S| = 8 Fourier supports containing 0.
e0 in span{chi_a|_B : a in S} with |S| = 8 needs the 8x8 matrix [chi_a(d)]_{d in B minus 0, a in S}
to be singular; singular hits are then checked by an exact-rank test (SymPy over Q(zeta7))."""
import itertools, json, sys
import numpy as np
n = 2
B = [d for d in itertools.product((-1, 0, 1), repeat=n)]
Bn0 = [d for d in B if any(d)]
A = [a for a in itertools.product(range(7), repeat=n)]
z = np.exp(2j * np.pi / 7)
E = np.array([[z ** (np.dot(a, d) % 7) for a in A] for d in Bn0])     # 8 x 49
E0 = np.array([[z ** (np.dot(a, d) % 7) for a in A] for d in B])      # 9 x 49
rest = list(range(1, 49))
hits = []
mins = []
cnt = 0
for first in range(len(rest)):
    tail = rest[first + 1:]
    combos = np.array(list(itertools.combinations(tail, 6)), dtype=np.int64)
    if len(combos) == 0:
        continue
    S = np.concatenate([np.zeros((len(combos), 1), dtype=np.int64), np.full((len(combos), 1), rest[first]), combos], axis=1)
    for i in range(0, len(S), 200000):
        blk = S[i:i + 200000]
        Mats = E[:, blk].transpose(1, 0, 2)        # (k, 8, 8)
        sv = np.linalg.svd(Mats, compute_uv=False)
        small = sv[:, -1] / sv[:, 0]
        cnt += len(blk)
        mins.append(float(small.min()))
        for j in np.nonzero(small < 1e-9)[0]:
            s = blk[j]
            sub = E0[:, s]
            r1 = np.linalg.matrix_rank(sub, tol=1e-9)
            e0 = np.zeros(9); e0[B.index((0,) * n)] = 1
            r2 = np.linalg.matrix_rank(np.column_stack([sub, e0]), tol=1e-9)
            if r1 == r2:
                hits.append([A[t] for t in s])
print(json.dumps({"n": n, "subsets_checked": cnt, "min_relative_sv": min(mins), "hits_size8": len(hits),
                  "example": hits[:3]}))
