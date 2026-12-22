#!/usr/bin/env python3
"""p100-w2: independent construction of signed-kernel D_B for B=n21,n24new,n30new.
Self-contained (no prior shipped libraries imported).  We only copy the published
integer matrices K21,K9,K3 and t*=(0,0,3,0,0,6,0).
"""
from __future__ import annotations
import json, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"

P = 7
TSTAR = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)
K21 = np.array([
 [1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
 [0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
 [0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
 [0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
 [0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
 [0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]], dtype=np.int64) % 7
K9 = np.array([
 [1,4,0,5,0,6,1,6,4],
 [0,0,1,0,0,1,0,3,5],
 [0,0,0,0,1,4,2,4,6]], dtype=np.int64) % 7
K3 = np.array([[1, 2, 3]], dtype=np.int64) % 7

def rref(K):
    A = np.array(K, dtype=np.int64) % 7
    r = 0; piv = []
    for c in range(A.shape[1]):
        idx = np.flatnonzero(A[r:, c])
        if len(idx) == 0:
            continue
        pr = r + int(idx[0]); A[[r, pr]] = A[[pr, r]]
        A[r] = (A[r] * [0,1,4,5,2,3,6][int(A[r,c])]) % 7
        rows = np.flatnonzero(A[r+1:, c]) + r + 1
        if len(rows):
            A[rows] = (A[rows] - A[rows, c, None] * A[r][None, :]) % 7
        piv.append(int(c)); r += 1
    return A, piv

def ternary_arrays(k):
    T = np.zeros((1, 0), dtype=np.int8)
    for _ in range(k):
        T = np.concatenate([np.column_stack([T, np.full(len(T), v, np.int8)]) for v in (-1, 0, 1)], axis=0)
    return T

def signed_coset(K, target, chunk=1 << 20):
    """All x in F7^n with K x = target and x_i in {-1,0,1} (as signed ints).
    Requires K in RREF with identity pivot block."""
    Km = np.array(K, dtype=np.int64) % 7
    R, piv = rref(Km)
    assert np.array_equal(R, Km), "K must be RREF"
    n = Km.shape[1]
    free = [c for c in range(n) if c not in set(piv)]
    nf = len(free)
    target = np.asarray(target, dtype=np.int64) % 7
    out = []
    T = ternary_arrays(nf)
    for s in range(0, len(T), chunk):
        Tc = T[s:s+chunk].astype(np.int64)
        # pivot residual = target - Tc @ K[:,free].T
        res = (target[None, :] - Tc @ Km[:, free].T) % 7
        ok = np.all((res == 0) | (res == 1) | (res == 6), axis=1)
        if not ok.any():
            continue
        Tc = Tc[ok]; rr = res[ok]
        x = np.zeros((len(Tc), n), dtype=np.int8)
        x[:, free] = Tc.astype(np.int8)
        x[:, piv] = np.where(rr == 1, 1, np.where(rr == 6, -1, 0)).astype(np.int8)
        out.append(x)
    if not out:
        return np.zeros((0, n), dtype=np.int8)
    return np.concatenate(out, axis=0)

def main():
    t0 = time.time()
    r21, piv21 = rref(K21)
    assert r21.shape[0] == 7 and len(piv21) == 7 and np.array_equal(r21, K21)
    r9, piv9 = rref(K9)
    assert len(piv9) == 3 and np.array_equal(r9, K9)
    r3, piv3 = rref(K3)
    assert len(piv3) == 1 and np.array_equal(r3, K3)
    print("RREF pivots", piv21, piv9, piv3, flush=True)

    # n21 signed kernel and the two nonminimal cosets +-t*
    D21 = signed_coset(K21, np.zeros(7, dtype=np.int64))
    D21p = signed_coset(K21, TSTAR)
    D21m = signed_coset(K21, (-TSTAR) % 7)
    assert len(D21) == 7721 and len(D21p) == 7517 and len(D21m) == 7517, (len(D21), len(D21p), len(D21m))
    D21p_set = {tuple(r) for r in D21p.tolist()}
    D21m_set = {tuple(r) for r in D21m.tolist()}
    negm = {tuple(int(v - 7 if v > 3 else v) for v in ((-np.array(r)) % 7)) for r in D21m_set}
    assert D21p_set == negm
    # verify each row satisfies constraints and K x=target
    assert np.all((K21 @ D21p.T) % 7 == TSTAR[:, None])
    assert np.all((K21 @ D21m.T) % 7 == ((-TSTAR) % 7)[:, None])
    print("coset sizes", len(D21), len(D21p), len(D21m), "sec", round(time.time()-t0,2), flush=True)

    # small factors
    D3 = signed_coset(K3, np.zeros(K3.shape[0], dtype=np.int64))
    D9 = signed_coset(K9, np.zeros(K9.shape[0], dtype=np.int64))
    assert len(D3) == 3 and len(D9) == 47, (len(D3), len(D9))
    print("D3", D3.tolist(), "D9", len(D9), flush=True)

    def coset_for(c):
        return {0: D21, 1: D21p, 2: D21m}[int(c)]

    # n24new: K_new = [[U,K21],[K3,0]], y=B=n3 first, x=A=n21 last,
    # U[:,0] = -t*.  target for x: K21 x = -U y = y0 * t*.
    U24 = np.zeros((7, 3), dtype=np.int64)
    U24[:, 0] = (-TSTAR) % 7
    K24 = np.zeros((8, 24), dtype=np.int64)
    K24[:7, :3] = U24; K24[:7, 3:] = K21; K24[7:, :3] = K3
    parts = []
    for y in D3:
        c = int(y[0]) % 7
        assert c in (0, 1, 6)
        cidx = 0 if c == 0 else (1 if c == 1 else 2)
        X = coset_for(cidx)
        Y = np.tile(y.astype(np.int8), (len(X), 1))
        parts.append(np.concatenate([Y, X], axis=1))
    D24 = np.concatenate(parts, axis=0)
    assert len(D24) == 22755, len(D24)
    assert np.all((K24 @ D24.astype(np.int64).T) % 7 == 0)
    assert len({tuple(r) for r in D24.tolist()}) == len(D24)
    print("n24 D", len(D24), "sec", round(time.time()-t0,2), flush=True)

    # n30new: K_new = [[U,K21],[K9,0]], U[:,5]=-t*, y=B=n9 first,x=A=n21 last
    U30 = np.zeros((7, 9), dtype=np.int64)
    U30[:, 5] = (-TSTAR) % 7
    K30 = np.zeros((10, 30), dtype=np.int64)
    K30[:7, :9] = U30; K30[:7, 9:] = K21; K30[7:, :9] = K9
    # target = -U y = t* y5
    parts = []
    for y in D9:
        c = int(y[5]) % 7
        assert c in (0, 1, 6)
        cidx = 0 if c == 0 else (1 if c == 1 else 2)
        X = coset_for(cidx)
        Y = np.tile(y.astype(np.int8), (len(X), 1))
        parts.append(np.concatenate([Y, X], axis=1))
    D30 = np.concatenate(parts, axis=0)
    assert len(D30) == 355543, len(D30)
    assert np.all((K30 @ D30.astype(np.int64).T) % 7 == 0)
    assert len({tuple(r) for r in D30.tolist()}) == len(D30)
    print("n30 D", len(D30), "sec", round(time.time()-t0,2), flush=True)

    # ranks (over F7) of D rows and K
    def rowrank(M):
        A = np.array(M, dtype=np.int64) % 7
        r = 0
        for c in range(A.shape[1]):
            idx = np.flatnonzero(A[r:, c])
            if len(idx) == 0:
                continue
            pr = r + int(idx[0]); A[[r, pr]] = A[[pr, r]]
            A[r] = A[r] * [0,1,4,5,2,3,6][int(A[r,c])] % 7
            rows = np.flatnonzero(A[r+1:, c]) + r + 1
            A[rows] = (A[rows] - A[rows, c, None] * A[r][None, :]) % 7
            r += 1
            if r == A.shape[0]:
                break
        return r

    out = {}
    data = {"n21": (D21, K21), "n24new": (D24, K24), "n30new": (D30, K30)}
    for name, (D, K) in data.items():
        wt = (D != 0).sum(axis=1).astype(np.int16)
        dK = K.shape[0]
        rK = rowrank(K)
        rD = rowrank(D)
        vals, cnt = np.unique(wt, return_counts=True)
        hist = {int(a): int(b) for a, b in zip(vals, cnt)}
        assert rK == K.shape[0], (name, "K not full rank")
        rec = dict(n=D.shape[1], r=int(rK), D=int(len(D)), rankD=int(rD),
                   d_eff=int(rD), codim_K=int(D.shape[1] - rK),
                   wt_hist=hist, wt_min=int(vals.min()), wt_max=int(vals.max()),
                   Ewt=float(wt.mean()))
        out[name] = rec
        np.savez_compressed(OUT / f"D_{name}.npz", D=D, wt=wt, K=K, tstar=TSTAR)
        print(name, rec, flush=True)
    (OUT / "01_build_D.json").write_text(json.dumps(out, indent=1))
    print("total sec", round(time.time()-t0,2))

if __name__ == "__main__":
    main()
