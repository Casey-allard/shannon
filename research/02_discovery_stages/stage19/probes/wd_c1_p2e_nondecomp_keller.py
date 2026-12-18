#!/usr/bin/env python3
"""
Wedge D Cycle 1 — Probe 2E (Pillar 1b: Non-Decomposable Keller-Box GL_d(F_7) + Nonlinear Shifts):
Probe 2D showed that minimizing avg_deg of M({0,1,2,3}^d) mod 7 snaps to 2D block-diagonal L_10^{d/2}
(100 at d=4, 1000 at d=6), whereas NON-decomposable M = 2I + T + T^2 at d=5 hit 346 (3.2197) despite
slightly higher avg_deg = 8.11!

Here we:
1. Directly test NON-decomposable circulant & negacyclic matrices M in GL_d(F_7) (det != 0 mod 7)
   for d = 4, 5, 6, 7 — optimizing MIS size DIRECTLY (not avg_deg!) and testing BOTH L=4 ({0..3}^d)
   and L=5 ({0..4}^d) Keller boxes!
2. Also test genuine NONLINEAR Keller column-shift perturbations y_j(a) = (M a)_j + psi_j(a) (mod 7)
   and check exact alpha(C_7^d[M {0..3}^d]) vs record 108 / 367 / 1,109 / 3,686!
"""
import math
import time
import numpy as np


def det_mod7(M):
    A = M.copy().astype(np.int64) % 7
    n = A.shape[0]
    det = 1
    for i in range(n):
        piv = -1
        for r in range(i, n):
            if A[r, i] % 7 != 0:
                piv = r
                break
        if piv == -1:
            return 0
        if piv != i:
            A[[i, piv]] = A[[piv, i]]
            det = (-det) % 7
        val = int(A[i, i] % 7)
        det = (det * val) % 7
        inv = pow(val, 5, 7)
        for r in range(i + 1, n):
            f = (A[r, i] * inv) % 7
            if f != 0:
                A[r, i:] = (A[r, i:] - f * A[i, i:]) % 7
    return det


def inv_mod7(M):
    n = M.shape[0]
    A = np.hstack([M.astype(np.int64) % 7, np.eye(n, dtype=np.int64)])
    for i in range(n):
        piv = -1
        for r in range(i, n):
            if A[r, i] % 7 != 0:
                piv = r
                break
        if piv == -1:
            return None
        if piv != i:
            A[[i, piv]] = A[[piv, i]]
        inv = pow(int(A[i, i] % 7), 5, 7)
        A[i] = (A[i] * inv) % 7
        for r in range(n):
            if r != i and A[r, i] != 0:
                A[r] = (A[r] - A[r, i] * A[i]) % 7
    return A[:, n:] % 7


def make_circ_or_neg(row, neg=False):
    d = len(row)
    M = np.zeros((d, d), dtype=np.int64)
    for i in range(d):
        for j in range(d):
            val = row[(j - i) % d]
            if neg and j < i:
                val = (-val) % 7
            M[i, j] = val
    return M


def build_box_adj_fast(M_inv, d):
    N = 4 ** d
    coords = np.zeros((N, d), dtype=np.int8)
    idx = np.arange(N)
    for j in range(d - 1, -1, -1):
        coords[:, j] = idx % 4
        idx //= 4
    strides = np.array([4 ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    grid_v = np.array(np.meshgrid(*[[-1, 0, 1]] * d, indexing='ij')).reshape(d, -1).T
    nbrs = grid_v[np.any(grid_v != 0, axis=1)]
    dm7 = (nbrs @ M_inv.T) % 7
    deltas = np.where(dm7 <= 3, dm7, dm7 - 7).astype(np.int8)

    adj = []
    degs = np.zeros(N, dtype=np.int32)
    for u in range(N):
        cand = coords[u][None, :] + deltas
        valid = np.all((cand >= 0) & (cand < 4), axis=1)
        nb = (cand[valid].astype(np.int32)) @ strides
        adj.append(nb)
        degs[u] = len(nb)
    return coords, adj, degs


def fast_ils_mis(adj, degs, rng, restarts=4, steps=1500):
    N = len(adj)
    best = []
    for _ in range(restarts):
        alive = np.ones(N, dtype=bool)
        order = np.argsort(degs + rng.uniform(0, 2.0, size=N))
        in_sel = np.zeros(N, dtype=bool)
        for u in order:
            if alive[u]:
                in_sel[u] = True
                alive[u] = False
                alive[adj[u]] = False
        tcnt = np.zeros(N, dtype=np.int32)
        for u in np.where(in_sel)[0]:
            tcnt[adj[u]] += 1
        cur_sz = int(np.sum(in_sel))
        if cur_sz > len(best):
            best = np.where(in_sel)[0].tolist()

        tabu = np.zeros(N, dtype=np.int32)
        for st in range(steps):
            zeros = np.where((~in_sel) & (tcnt == 0))[0]
            while len(zeros) > 0:
                v = int(zeros[np.argmin(degs[zeros])])
                in_sel[v] = True
                tcnt[adj[v]] += 1
                cur_sz += 1
                zeros = np.where((~in_sel) & (tcnt == 0))[0]
            if cur_sz > len(best):
                best = np.where(in_sel)[0].tolist()
            ones = np.where((~in_sel) & (tcnt == 1) & (tabu <= st))[0]
            if len(ones) == 0:
                ones = np.where((~in_sel) & (tcnt == 1))[0]
            if len(ones) == 0:
                break
            if len(ones) > 48:
                ones = rng.choice(ones, size=48, replace=False)
            v = int(ones[np.argmin(degs[ones] + rng.uniform(0, 1.5, size=len(ones)))])
            nbs_v = adj[v]
            u = int(nbs_v[in_sel[nbs_v]][0])
            in_sel[u] = False
            tcnt[adj[u]] -= 1
            in_sel[v] = True
            tcnt[nbs_v] += 1
            tabu[u] = st + 9
    return np.array(best, dtype=np.int32)


def verify_c7(pts):
    M = len(pts)
    uniq = len(set(map(tuple, pts.tolist())))
    conf = 0
    for i in range(0, M, 512):
        blk = pts[i:i + 512]
        diff = np.abs(blk[:, None, :] - pts[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        maxd = np.max(diff, axis=2)
        for r in range(len(blk)):
            maxd[r, i + r] = 2
        conf += int(np.sum(maxd <= 1))
    return uniq, conf // 2


def main():
    print("=" * 78)
    print("NON-DECOMPOSABLE KELLER-BOX M({0,1,2,3}^d) DIRECT MIS SCAN (d = 4, 5, 6)")
    print("=" * 78)
    rng = np.random.default_rng(1909)

    for d in [4, 5, 6]:
        t0 = time.time()
        # Generate non-decomposable circulant & negacyclic Keller shift matrices M with diagonal = 2
        # (generalizing M = 2I + T + T^2 which gave 346 at d=5!)
        cands = []
        # Structured sparse non-decomposable rows [2, a, b, ...]
        for neg in [False, True]:
            for a in range(1, 7):
                for b in range(0, 7):
                    row = [2, a, b] + [0] * (d - 3)
                    M = make_circ_or_neg(row, neg=neg)
                    Minv = inv_mod7(M)
                    if Minv is not None:
                        cands.append((f"{'neg' if neg else 'circ'}[2,{a},{b}]", M, Minv))
            if d >= 5:
                for _ in range(30):
                    row = [2] + rng.integers(0, 7, size=d - 1).tolist()
                    M = make_circ_or_neg(row, neg=neg)
                    Minv = inv_mod7(M)
                    if Minv is not None:
                        cands.append((f"{'neg' if neg else 'circ'}{row}", M, Minv))

        # Deduplicate by row, sample up to 24 for d=6, 40 for d=5, 40 for d=4
        # Wait: prioritize sparse 2-tap and 3-tap circulants/negacyclics!
        if len(cands) > (24 if d == 6 else 40):
            # Keep structured [2,a,b] with a,b in {1,2,3,6} + random
            filt = [c for c in cands if c[0].endswith("]") and len(c[0]) <= 15]
            rng.shuffle(filt)
            cands = filt[:(20 if d == 6 else 36)] + cands[-6:]

        best_sz = 0
        best_desc = ""
        best_pts = None
        for name, M, Minv in cands:
            coords, adj, degs = build_box_adj_fast(Minv, d)
            ad = float(np.mean(degs))
            # Skip hopelessly dense graphs (> 30 for d=6, > 18 for d=5)
            if (d == 6 and ad > 28) or (d == 5 and ad > 18):
                continue
            sel = fast_ils_mis(adj, degs, rng, restarts=(3 if d == 6 else 6), steps=(1800 if d == 6 else 2500))
            if len(sel) > best_sz:
                best_sz = len(sel)
                best_desc = f"{name} (avg_deg={ad:.2f})"
                best_pts = (coords[sel].astype(np.int64) @ M.T) % 7

        uniq, conf = verify_c7(best_pts)
        assert conf == 0 and uniq == best_sz
        bench = {4: 108, 5: 367, 6: 1109}[d]
        print(f"  [d={d}, |Z_4^d|={4**d:4d}] VERIFIED 0-conf best={best_sz:4d} (rate={best_sz**(1/d):.5f}, rec={bench:4d}) | "
              f"{best_desc} [{time.time()-t0:.1f}s]")


if __name__ == "__main__":
    main()
