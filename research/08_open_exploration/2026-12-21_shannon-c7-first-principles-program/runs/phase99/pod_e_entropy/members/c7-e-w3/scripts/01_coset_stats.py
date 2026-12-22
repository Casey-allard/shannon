#!/usr/bin/env python3
"""p99-w3: independent MITM construction of the three n21 cosets t=0,+-t*
and exact integer weight/value count tables (Q(u) coefficients).

Fully self-contained: K21 matrix pinned from the Phase94/95 definition;
no import of shared lib94/95/96 code.  Only numpy used for enumeration.
"""
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)

K21 = np.array([
 [1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
 [0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
 [0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
 [0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
 [0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
 [0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0],
], dtype=np.int64) % 7
# note row 7 (index 6) pinned: [0*11,1,0,0,0,0,5,3,0,0,0] length 21
assert K21.shape == (7, 21)

TSTAR = np.array([0,0,3,0,0,6,0], dtype=np.int64)

def ternary(k):
    # little-endian? order irrelevant as long as columns consistent
    arr = np.empty((3**k, k), dtype=np.int8)
    x = np.arange(3**k, dtype=np.int64)
    for j in range(k):
        arr[:, j] = (x % 3).astype(np.int8) - 1
        x //= 3
    return arr

def encode7(V):
    V = np.asarray(V, dtype=np.int64) % 7
    out = np.zeros(V.shape[0], dtype=np.int64); mul = 1
    for j in range(V.shape[1]):
        out += V[:, j] * mul; mul *= 7
    return out

def add_code(a, b, r=7):
    a = np.array(a, dtype=np.int64, copy=True); b = np.array(b, dtype=np.int64, copy=True)
    out = np.zeros_like(a); mul = 1
    for _ in range(r):
        out += ((a % 7 + b % 7) % 7) * mul
        a //= 7; b //= 7; mul *= 7
    return out

def neg_code(a, r=7):
    a = np.array(a, dtype=np.int64, copy=True)
    out = np.zeros_like(a); mul = 1
    for _ in range(r):
        out += ((7 - (a % 7)) % 7) * mul
        a //= 7; mul *= 7
    return out

class MITM:
    def __init__(self, K, m=10):
        self.K = K.astype(np.int64) % 7
        self.n = K.shape[1]
        L = ternary(m); R = ternary(self.n - m)
        self.L = L; self.R = R
        self.wL = (L != 0).sum(1).astype(np.int16)
        self.wR = (R != 0).sum(1).astype(np.int16)
        SL = (L.astype(np.int64) @ self.K[:, :m].T) % 7
        SR = (R.astype(np.int64) @ self.K[:, m:].T) % 7
        self.kL = encode7(SL); self.kR = encode7(SR)
        self.ordR = np.argsort(self.kR, kind='stable')
        self.skR = self.kR[self.ordR]
    def coset(self, code):
        code = int(code)
        need = add_code(np.full(self.kL.shape, code, dtype=np.int64),
                        neg_code(self.kL))
        lo = np.searchsorted(self.skR, need, 'left')
        hi = np.searchsorted(self.skR, need, 'right')
        cnt = (hi - lo).astype(np.int64)
        total = int(cnt.sum())
        repL = np.repeat(np.arange(len(self.kL), dtype=np.int64), cnt)
        cum = np.cumsum(cnt) - cnt
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, cnt)
        idxR = np.repeat(lo, cnt) + within
        rowsR = self.ordR[idxR]
        D = np.empty((total, self.n), dtype=np.int8)
        D[:, :10] = self.L[repL]
        D[:, 10:] = self.R[rowsR]
        wt = (self.wL[repL].astype(np.int32) + self.wR[rowsR].astype(np.int32)).astype(np.int16)
        return D, wt

def main():
    t0 = time.time()
    E = MITM(K21, 10)
    codes = {c: int(encode7(((c*TSTAR) % 7)[None,:])[0]) for c in range(7)}
    assert codes == {0: 0, 1: 100989, 2: 84329, 3: 67326, 4: 50666, 5: 33663, 6: 17003}, codes
    store = {}
    summary = {"K21": K21.tolist(), "tstar": TSTAR.tolist(), "codes": codes,
               "cosets": {}}
    # value encoding: -1 -> 0, 0 -> 1, +1 -> 2  index = val+1
    for c, code in codes.items():
        D, wt = E.coset(code)
        # sanity: K21 x = t code
        assert np.all((((D.astype(np.int64) @ K21.T) % 7)+7)%7 == ((c*TSTAR) % 7)[None,:])
        n = D.shape[1]
        cw = np.bincount(wt.astype(np.int64), minlength=22).astype(np.int64)
        # joint counts by weight and values of coords 10 and 13
        a = D[:,10].astype(np.int64)+1
        b = D[:,13].astype(np.int64)+1
        T = np.zeros((22,3,3), dtype=np.int64)
        for w in range(22):
            m = wt == w
            if m.any():
                T[w] = np.bincount(a[m]*3+b[m], minlength=9).reshape(3,3)
        # per-coordinate nonzero joint counts: nz[k,w,a,b]
        nz = np.zeros((n,22,3,3), dtype=np.int64)
        for k in range(n):
            m = D[:,k] != 0
            if m.any():
                idx = wt[m].astype(np.int64)*9 + a[m]*3+b[m]
                nz[k] = np.bincount(idx, minlength=22*9).reshape(22,3,3)
        store[f"cw_{c}"] = cw
        store[f"T_{c}"] = T
        store[f"nz_{c}"] = nz
        # marginal coordinate nonzero counts by weight
        nzk = np.zeros((n,22), dtype=np.int64)
        for k in range(n):
            nzk[k] = np.bincount(wt[D[:,k]!=0].astype(np.int64), minlength=22)
        store[f"nzk_{c}"] = nzk
        summary["cosets"][str(c)] = dict(code=code, size=int(len(D)),
                                         weight_min=int(wt.min()), weight_max=int(wt.max()),
                                         cw=cw.tolist())
        print(f"coset c={c} code={code}: size={len(D)} wt range {wt.min()}..{wt.max()} "
              f"marginal col10 nonzero mass counts {T[:, :, :].sum()} nzcol10={int(nz[10].sum())}", flush=True)
    np.savez_compressed(OUT/"n21_cosets_stats.npz", **store)
    summary["elapsed"] = round(time.time()-t0, 2)
    (OUT/"01_coset_stats.json").write_text(json.dumps(summary, indent=1))
    print("elapsed", summary["elapsed"], "saved", OUT/"n21_cosets_stats.npz")

if __name__ == "__main__":
    main()
