"""
Socratic Step 13 — Probe 6: Exact r = 2, 3, 4, 5, 6 Scaling Ladder of Core-Only K=1, K=2, K=inf
on Random Edge-Free GL_r(F_7) Matrices & Flat Dual-Bohr Negacyclic Frames!

Tests whether K=1 (0 <= y <= w) and K=2 (0 <= y <= 2w, Theorem 13.2) stay strictly exponentially
below F_0^r across the ENTIRE dimension ladder r = 2, 3, 4, 5, 6 (to pair with r = 8 from Probe 4B!).
"""
import time
import numpy as np
from scipy.optimize import linprog
from itertools import product

beta0 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
Z0 = 1.0 + 2.0 * beta0
th7 = 7.0 / Z0
F0 = th7**2 / 7.0
u1 = (1.0 + 2.0 * beta0 * np.cos(2 * np.pi / 7.0)) / Z0
u2 = (1.0 + 2.0 * beta0 * np.cos(4 * np.pi / 7.0)) / Z0
w_lut = np.array([1.0, u1, u2, 0.0, 0.0, u2, u1], dtype=np.float64)

def solve_exact_core_ladder(name, M):
    r = M.shape[0]
    M = np.array(M, dtype=int) % 7
    P = np.hstack([np.eye(r, dtype=int), M])
    sh = (7,) * r
    grid = np.indices(sh).reshape(r, -1).T
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)
    W = np.prod(w_lut[(grid @ P) % 7], axis=1)
    f0 = np.fft.ifftn(((Z0 ** (2 * r)) * W).reshape(sh)).real.ravel()
    if abs(f0[0] - 1.0) > 1e-7:
        return None
    Z_idx = np.where(f0 < 1e-8)[0]
    R2 = float(np.sum(W[1:] ** 2))
    def cpairs(idxs):
        v = grid[idxs]; k = np.minimum(idxs, ((-v) % 7) @ pows)
        return np.unique(k[k != 0])
    cp = cpairs(np.where(W > 1e-14)[0])
    zp = cpairs(Z_idx)
    if len(zp) == 0:
        print(f"  {name:26s} (r={r}): |Z|=0 (PERFECT COVER!) -> thp_Core=1.0000 (F={1/F0**r:.5f}, rt={(1/F0**r)**(1/r):.4f})")
        return {"r": r, "nZ": 0, "F1": 1/F0**r, "F2": 1/F0**r, "Finf": 1/F0**r}
    w_cp = W[cp]
    C = np.cos((2.0 * np.pi / 7.0) * ((grid[zp] @ grid[cp].T) % 7))
    out = {"r": r, "nZ": len(Z_idx), "R2": R2, "n_cp": len(cp)}
    for K, key in [(1.0, "F1"), (2.0, "F2"), (None, "Finf")]:
        bnds = [(0.0, None if K is None else K * float(w_cp[j])) for j in range(len(cp))]
        res = linprog(2.0 * np.ones(len(cp)), A_ub=2.0 * C, b_ub=-np.ones(len(zp)), bounds=bnds, method="highs")
        val = (1.0 + float(res.fun)) / (F0 ** r)
        out[key] = val
    print(f"  {name:26s} (r={r}, |Z|={len(Z_idx):5d} [{100*len(Z_idx)/7**r:5.2f}%], R2={R2:.4f}): "
          f"K1={out['F1']:.4f} (rt={out['F1']**(1/r):.4f}) | K2={out['F2']:.4f} (rt={out['F2']**(1/r):.4f}) | Kinf={out['Finf']:.4f} (rt={out['Finf']**(1/r):.4f})", flush=True)
    return out

def find_random_ef(r, n_want=3, seed=1300):
    rng = np.random.default_rng(seed + r)
    T = np.array(list(product((-1, 0, 1), repeat=r)), dtype=np.int16)
    T_nz = np.delete(T, (3**r) // 2, axis=0)
    found = []
    tries = 0
    while len(found) < n_want and tries < 20000:
        tries += 1
        M = rng.integers(0, 7, size=(r, r))
        # quick check det != 0 mod 7
        if int(round(np.linalg.det(M))) % 7 == 0:
            continue
        Mb = (T_nz @ M.T) % 7
        if bool(np.all(np.max(np.minimum(Mb, 7 - Mb), axis=1) >= 2)):
            found.append(M)
    return found

def main():
    print("=== SOCRATIC STEP 13 PROBE 6: r = 2..6 FLAT-POLE & RANDOM EDGE-FREE CORE-DUAL LADDER ===")
    # 1. Dual-Bohr negacyclic flat frames across r = 2, 3, 4, 5, 6!
    neg_rows = {
        2: [3, 6],
        3: [3, 6, 6],
        4: [3, 6, 6, 1],
        5: [3, 6, 6, 0, 6],
        6: [3, 6, 6, 0, 6, 0],
    }
    print("\n--- (A) Dual-Bohr Negacyclic Flat Frames ---")
    for r, row in neg_rows.items():
        M = np.array([[row[j-s] if j>=s else (-row[j-s+r])%7 for j in range(r)] for s in range(r)], dtype=int)
        res = solve_exact_core_ladder(f"Y{r}_neg {row}", M)
        if res is None:
            print(f"  Y{r}_neg {row}: NOT edge-free (trying variant)")

    print("\n--- (B) Uniformly Random Edge-Free GL_r(F_7) Matrices (r = 2, 3, 4, 5) ---")
    for r in (2, 3, 4, 5):
        mats = find_random_ef(r, n_want=3, seed=1300)
        for i, M in enumerate(mats):
            solve_exact_core_ladder(f"RandEF_r{r}_#{i+1}", M)

if __name__ == "__main__":
    main()
