#!/usr/bin/env python3
"""p100-w2: H_B = max_{a|_W != 0} P_B(a.y=0), W=span(D_B).
Independent hill-climb / ILS / simulated-annealing search in projected W coordinates.
"""
from __future__ import annotations
import json, math, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
P = 7
INV7 = [0, 1, 4, 5, 2, 3, 6]
U = 1.0 / (2.0 * math.cos(math.pi / 7.0))

def rank_piv(M):
    A = np.array(M, dtype=np.int64) % 7
    r = 0; piv = []
    for c in range(A.shape[1]):
        idx = np.flatnonzero(A[r:, c])
        if len(idx) == 0:
            continue
        pr = r + int(idx[0]); A[[r, pr]] = A[[pr, r]]
        A[r] = A[r] * INV7[int(A[r, c])] % 7
        rows = np.flatnonzero(A[r+1:, c]) + r + 1
        if len(rows):
            A[rows] = (A[rows] - A[rows, c, None] * A[r][None, :]) % 7
        piv.append(int(c)); r += 1
        if r == A.shape[0]:
            break
    return r, piv

def hill(z, p, c0, max_sweeps=30):
    d = z.shape[1]
    c = c0.astype(np.int64).copy()
    v = (z @ c) % 7
    score = float(p[v == 0].sum())
    for _ in range(max_sweeps):
        improved = False
        for j in range(d):
            col = z[:, j].astype(np.int64)
            old = int(c[j]); bs = score; bv = old; bvec = v
            nz = int(np.count_nonzero(c))
            for val in range(7):
                if val == old:
                    continue
                if val == 0 and nz == 1:
                    continue
                vn = (v + (val - old) * col) % 7
                sn = float(p[vn == 0].sum())
                if sn > bs + 1e-15:
                    bs, bv, bvec = sn, val, vn
            if bv != old:
                c[j] = bv; v = bvec; score = bs; improved = True
        if not improved:
            break
    return score, c, v

def main():
    rng = np.random.default_rng(1000201)
    allres = {}
    for name in ("n21", "n24new", "n30new"):
        t0 = time.time()
        f = np.load(OUT / f"D_{name}.npz")
        D, wt, K = f["D"], f["wt"], f["K"]
        N, n = D.shape
        w = U ** wt.astype(np.float64)
        Z = float(w.sum())
        p = w / Z
        t1 = time.time()
        r, piv = rank_piv(D)
        z = np.ascontiguousarray(D[:, piv].astype(np.int8))
        d = len(piv)
        # checks: z injective on rows? distinct D rows have distinct z
        assert len({bytes(np.asarray(row, dtype=np.int8).tobytes()) for row in z}) == N
        # single coordinate functionals
        coord_scores = []
        for j in range(d):
            v = (z[:, j].astype(np.int64)) % 7
            coord_scores.append(float(p[v == 0].sum()))
        starts = []
        # coordinate starts
        for j in range(d):
            c = np.zeros(d, dtype=np.int64); c[j] = 1
            starts.append(("coord", j, c))
        # random sparse 2-4
        for st in range(60):
            c = np.zeros(d, dtype=np.int64)
            supp = rng.choice(d, size=int(min(d, 2 + st % 4)), replace=False)
            c[supp] = rng.integers(1, 7, size=len(supp))
            starts.append(("sparse", st, c))
        # dense random
        for st in range(60):
            c = rng.integers(0, 7, size=d)
            if not c.any():
                c[0] = 1
            starts.append(("dense", st, c))
        best_s = -1.0; best_c = None
        nloc = 0
        for kind, tag, c0 in starts:
            s, c, v = hill(z, p, c0)
            nloc += 1
            if s > best_s + 1e-16:
                best_s, best_c = s, c.copy()
        # ILS / SA perturbations around best and random starts
        for it in range(120):
            if it < 80:
                c0 = best_c.copy()
                nk = int(rng.integers(1, 4))
                idx = rng.choice(d, size=nk, replace=False)
                c0[idx] = rng.integers(0, 7, size=nk)
            else:
                c0 = rng.integers(0, 7, size=d)
            if not c0.any():
                c0[0] = 1
            s, c, v = hill(z, p, c0)
            nloc += 1
            if s > best_s + 1e-16:
                best_s, best_c = s, c.copy()
        best_v = (z @ best_c) % 7
        # residue mass histogram counts*weights
        hist = {}
        for rv in range(7):
            m = best_v == rv
            hist[int(rv)] = dict(rows=int(m.sum()), mass=float(p[m].sum()))
        # weight-profile of rows in kernel
        ink = best_v == 0
        wtk = {}
        for ww in np.unique(wt[ink]):
            wtk[int(ww)] = int((ink & (wt == ww)).sum())
        rec = dict(n=n, D=N, rK=int(K.shape[0]), rankD=int(r), d_eff=int(d), piv=piv,
                   Z=float(Z), Z_alt=float(w.sum()),
                   coord_max=float(max(coord_scores)), coord_argmax=int(np.argmax(coord_scores)),
                   best_H=float(best_s), best_S=float(best_s * Z),
                   best_c=(best_c % 7).astype(int).tolist(),
                   best_a_full=[int(best_c[piv.index(j)]) if j in piv else 0 for j in range(n)],
                   residue_mass=hist, in_kernel_wt_hist=wtk,
                   n_local=nloc, sec=round(time.time()-t0, 2))
        # sanity: evaluate score directly from a full vector and D
        a = np.array(rec["best_a_full"], dtype=np.int64)
        vv = (D.astype(np.int64) @ a) % 7
        Hcheck = float(p[vv == 0].sum())
        rec["H_direct_a"] = Hcheck
        assert abs(Hcheck - rec["best_H"]) < 1e-14
        allres[name] = rec
        print(name, "d", d, "D", N, "Z", round(Z, 8), "coord_max", rec["coord_max"],
              "best_H", rec["best_H"], "c", rec["best_c"], "sec", rec["sec"], flush=True)
        np.savez_compressed(OUT / f"H_{name}.npz", D=D, wt=wt, z=z, p=p, best_c=best_c,
                            best_v=best_v)
    (OUT / "02_H_search.json").write_text(json.dumps(allres, indent=1))

if __name__ == "__main__":
    main()
