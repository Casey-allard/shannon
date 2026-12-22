#!/usr/bin/env python3
"""Probe: KKT off-support check for uniform-on-coset p at s=u1.

For K (k x n) over F7, C=ker K, |C|=7^(n-k). D={d in {0,+-1}^n : K d=0}.
Z=sum_{d in D} u^wt(d), m=Z/|C|. For y in coset with syndrome s=K y,
|C|*(W p)_y = sum_{d in {0,+-1}^n : K d = s} u^wt(d) =: Wsum(s).
KKT for minimization of p^T W p: Wsum(0)=Z and Wsum(s)>=Z for all s!=0.
"""
import itertools, math
import numpy as np

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
U = U1
ln7 = math.log(7)

K12 = [[1,0,0,0,2,2,0,0,0,3,0,0],
       [0,1,0,0,0,0,2,5,4,0,0,4],
       [0,0,1,0,0,0,4,0,5,0,0,0],
       [0,0,0,1,0,4,6,5,6,0,2,0]]
K6 = [[1,0,3,4,6,2],[0,1,0,3,2,0]]
K9 = [[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
Kline = [[1,2,3]]

def rref(rows, n):
    A = [[int(v) % 7 for v in r] for r in rows if any(int(v) % 7 for v in r)]
    piv = []; r = 0
    for c in range(n):
        p = next((i for i in range(r, len(A)) if A[i][c] % 7), None)
        if p is None: continue
        A[r], A[p] = A[p], A[r]
        inv = pow(A[r][c] % 7, 5, 7)
        A[r] = [(v * inv) % 7 for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % 7:
                f = A[i][c] % 7
                A[i] = [(A[i][j] - f * A[r][j]) % 7 for j in range(n)]
        piv.append(c); r += 1
        if r == len(A): break
    return A[:r], piv

def analyze(name, K):
    n = len(K[0]); R, piv = rref(K, n); k = len(R); Karr = np.array(R, dtype=np.int64)
    raw = np.array(list(itertools.product((-1,0,1), repeat=n)), dtype=np.int8)
    wt = np.sum(raw != 0, axis=1).astype(np.int64)
    # syndromes
    syn = (raw.astype(np.int64) @ Karr.T) % 7
    codes = np.zeros(len(raw), dtype=np.int64)
    for j in range(k):
        codes = codes * 7 + syn[:, j]
    # weight sums per syndrome
    w = U ** wt
    uniq, inv = np.unique(codes, return_inverse=True)
    sums = np.bincount(inv, weights=w)
    zero_code = 0
    zidx = np.where(uniq == 0)[0][0]
    Z = sums[zidx]
    other = np.delete(sums, zidx)
    # D stats
    m = Z / (7 ** (n - k))
    print(f"{name}: n={n} k={k} |C|=7^{n-k}={7**(n-k)} Z={Z:.12f} lnZ={math.log(Z):.12f} m={m:.12e} m*theta^n={m*(7/(1+2*U1))**n:.9f}")
    print(f"   cosets={len(sums)} min_other={other.min():.9f} max_other={other.max():.9f} "
          f"n_below_Z={int(np.sum(other < Z - 1e-12))} min_other/Z={other.min()/Z:.9f} "
          f"Z/max={Z/sums.max():.9f}")
    # D stats from syndrome zero
    Dwt = wt[codes == 0]
    Dw = U ** Dwt
    Zd = Dw.sum()
    Ea = float((Dwt * Dw).sum() / Zd)
    print(f"   D={len(Dwt)} wt_hist={np.bincount(Dwt)} Ea={Ea:.12f} target={Ea*math.log(1/U):.12f}")
    return dict(name=name,n=n,k=k,Z=float(Z),lnZ=math.log(float(Z)),Ea=Ea,target=Ea*math.log(1/U),
                D=int(len(Dwt)),m=float(m),min_other=float(other.min()),max_other=float(other.max()),
                n_below_Z=int(np.sum(other<Z-1e-12)))

if __name__ == '__main__':
    for nm,K in [('n3_line',Kline),('n6_K6min',K6),('n9_C1',K9),('n12_D153new',K12)]:
        analyze(nm,K)
