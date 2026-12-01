#!/usr/bin/env python3
"""Gen 4 Exploration across kappa in (0.25, 0.3837]:
1. Test Phi_U^{(beta)} on random (non-pure-kernel & pure-kernel) subspaces at:
   - (8, 3) (kappa = 0.3750)
   - (9, 3) (kappa = 0.3333)
   - (10, 3) (kappa = 0.3000) -- pure-kernel AND low-c(W)!
   - (11, 3) (kappa = 0.2727) -- pure-kernel!
2. Measure beta_max(U), average Lovasz-weighted edge weight w_bar(U), d_edge(U),
   Var_nz(lambda), |Z(W)|, and the exact tensor-multiplicative ratio!
3. Also test ANISOTROPIC coordinate-boosted Phi_U^{(beta_vec)} on U_4 and (7,2) #39 to see if breaking
   isotropy escapes Z(W) != empty!
"""
import math, itertools, time
import numpy as np

pi = math.pi
c_pi7 = math.cos(pi / 7)
theta7 = 7 * c_pi7 / (1 + c_pi7)
theta7c = 7.0 / theta7
alpha = 0.5 / c_pi7

def rref_G(W_rows):
    W_b = np.array(W_rows, dtype=int) % 7
    r, n = W_b.shape
    k = n - r
    M = W_b.copy()
    piv_cols = []
    row = 0
    for col in range(n):
        piv = None
        for i in range(row, r):
            if M[i, col] % 7 != 0:
                piv = i; break
        if piv is None: continue
        M[[row, piv]] = M[[piv, row]]
        inv = pow(int(M[row, col]), 5, 7)
        M[row] = (M[row] * inv) % 7
        for i in range(r):
            if i != row and M[i, col] != 0:
                M[i] = (M[i] - M[i, col] * M[row]) % 7
        piv_cols.append(col)
        row += 1
    free_cols = [c for c in range(n) if c not in piv_cols]
    G = np.zeros((k, n), dtype=int)
    for idx, fc in enumerate(free_cols):
        G[idx, fc] = 1
        for i, pc in enumerate(piv_cols):
            G[idx, pc] = (-M[i, fc]) % 7
    return G, n, r, k

def get_edges_fast(W_rows):
    G, n, r, k = rref_G(W_rows)
    # Enumerate {0,1,6}^k using vectorized numpy!
    # 3^k: k=5->243, k=6->729, k=7->2187, k=8->6561 -- ALL INSTANT!
    xs = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int16)
    us = (xs @ G) % 7
    mask = np.all((us == 0) | (us == 1) | (us == 6), axis=1)
    xs_e = xs[mask]
    us_e = us[mask]
    wts = np.count_nonzero(us_e, axis=1)
    return xs_e, us_e, wts, n, r, k

def eval_beta_vec(xs_e, wts, k, beta):
    arr = np.zeros((7,) * k, dtype=np.float64)
    vals = (beta * alpha) ** wts
    arr[tuple(xs_e.T)] = vals
    lam = np.fft.fftn(arr).real.ravel()
    return float(lam[0]), float(np.min(lam)), int(np.sum(lam[1:] < 1e-10))

def analyze_subspace(W_rows):
    xs_e, us_e, wts, n, r, k = get_edges_fast(W_rows)
    lam0_1, lmin_1, n_zero = eval_beta_vec(xs_e, wts, k, 1.0)
    cW = lam0_1 * (theta7 ** n) / (7 ** k) - 1.0
    nz_wts = wts[wts > 0]
    d_edge = int(np.min(nz_wts)) if len(nz_wts) > 0 else n + 1
    w_bar = float(np.sum(nz_wts * (alpha ** nz_wts)) / np.sum(alpha ** nz_wts)) if len(nz_wts) > 0 else 0.0
    if lmin_1 < 1e-10:
        bmax = 1.0
        lam0_b = lam0_1
    else:
        lo, hi = 1.0, 1.0
        while hi < 8.0:
            hi *= 1.4
            _, lm, _ = eval_beta_vec(xs_e, wts, k, hi)
            if lm < 0:
                break
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            _, lm, _ = eval_beta_vec(xs_e, wts, k, mid)
            if lm >= 0.0:
                lo = mid
            else:
                hi = mid
        bmax = lo
        lam0_b, _, _ = eval_beta_vec(xs_e, wts, k, bmax)
    ratio_glob = 1.0 / (1.0 + max(0.0, cW))
    ratio_beta = (7 ** k) / (lam0_b * (theta7 ** n))
    return dict(n=n, r=r, k=k, cW=cW, lam0=lam0_1, lmin=lmin_1, n_zero=n_zero,
                d_edge=d_edge, w_bar=w_bar, bmax=bmax, ratio_glob=ratio_glob, ratio_beta=ratio_beta)

rng = np.random.default_rng(2026)

# Precompute 57 projective lines in F_7^3
coeffs_l3 = []
for a in range(7):
    for b in range(7):
        for c in range(7):
            v = (a, b, c)
            if v == (0,0,0): continue
            for x in v:
                if x != 0:
                    if x == 1: coeffs_l3.append(v)
                    break
coeffs_l3 = np.array(coeffs_l3, dtype=int)

def is_pk3(W_b):
    reps = (coeffs_l3 @ W_b) % 7
    return bool(np.all(np.any((reps==1)|(reps==6), axis=1) &
                       np.any((reps==2)|(reps==5), axis=1) &
                       np.any((reps==3)|(reps==4), axis=1)))

print("=== 1. Truly Pure-Kernel (10, 3, 7) (kappa = 0.3000) under Phi_U^{(beta)} ===")
t0 = time.time()
pk10 = []
for _ in range(25000):
    P = rng.integers(0, 7, size=(3, 7))
    W_b = np.hstack([np.eye(3, dtype=int), P])
    if is_pk3(W_b):
        res = analyze_subspace(W_b)
        pk10.append(res)
        if len(pk10) <= 6:
            print(f"  pk(10,3) #{len(pk10)}: lmin={res['lmin']:.5f}, |Z|={res['n_zero']:5d}, "
                  f"d_edge={res['d_edge']}, w_bar={res['w_bar']:.2f} | bmax={res['bmax']:.5f}, "
                  f"ratio_beta={res['ratio_beta']:.6f} (per-coord={res['ratio_beta']**(1/10):.6f})")
        if len(pk10) >= 12:
            break
if pk10:
    n_pos = sum(1 for x in pk10 if x['lmin'] > 1e-10)
    print(f"  SUMMARY pk(10,3): found={len(pk10)}, lmin>0: {n_pos}/{len(pk10)}, "
          f"bmax=[{min(x['bmax'] for x in pk10):.4f}, {max(x['bmax'] for x in pk10):.4f}], "
          f"ratio_beta=[{min(x['ratio_beta'] for x in pk10):.5f}, {max(x['ratio_beta'] for x in pk10):.5f}] ({time.time()-t0:.1f}s)")

print("\n=== 2. Low-c(W) (Non-Pure-Kernel) Random (8, 3, 5) (kappa = 0.3750) ===")
# Search for (8,3) subspaces with SMALLEST c(W) (closest to pure-kernel!)
best_83 = []
for _ in range(20000):
    P = rng.integers(0, 7, size=(3, 5))
    W_b = np.hstack([np.eye(3, dtype=int), P])
    reps = (coeffs_l3 @ W_b) % 7
    # count how many of 57 lines fail 3-color:
    ok = (np.any((reps==1)|(reps==6), axis=1) &
          np.any((reps==2)|(reps==5), axis=1) &
          np.any((reps==3)|(reps==4), axis=1))
    n_bad = int(np.sum(~ok))
    if n_bad <= 2:
        res = analyze_subspace(W_b)
        best_83.append((n_bad, res))
best_83.sort(key=lambda x: x[1]['cW'])
print(f"  Found {len(best_83)} near-pure-kernel (8,3) with <=2 active lines (out of 20000 random):")
for n_bad, res in best_83[:6]:
    print(f"    bad_lines={n_bad}, cW={res['cW']:.5f}, lam0={res['lam0']:.4f}, lmin={res['lmin']:.5f}, "
          f"d_edge={res['d_edge']}, w_bar={res['w_bar']:.2f} | bmax={res['bmax']:.5f}, "
          f"glob={res['ratio_glob']:.5f} -> beta={res['ratio_beta']:.5f} (per-coord={res['ratio_beta']**(1/8):.5f})")

print("\n=== 3. Test ANISOTROPIC Phi_U^{(beta_vec)} on U_4 (4,1) and (7,2) #39 ===")
# Wait: on U_4, Z(W) != empty because lmin(1) = 0. Can anisotropic beta_j != 1 keep Phi_U^{(beta_vec)} >= 0?
for name, W_rows in [("U_4 (4,1)", [[1, 1, 2, 3]]), ("(7,2) #39", [[1, 0, 1, 3, 0, 3, 5], [0, 1, 2, 3, 2, 0, 3]])]:
    xs_e, us_e, wts, n, r, k = get_edges_fast(W_rows)
    nz_mask = (us_e != 0).astype(np.float64) # (m, n)
    best_rat = 1.0
    for trial in range(200):
        bvec = 1.0 + rng.uniform(-0.3, 0.5, size=n)
        vals = np.prod((bvec * alpha) ** nz_mask, axis=1)
        arr = np.zeros((7,) * k, dtype=np.float64)
        arr[tuple(xs_e.T)] = vals
        lam = np.fft.fftn(arr).real.ravel()
        if np.min(lam) >= -1e-12:
            rat = (7 ** k) / (lam[0] * (theta7 ** n))
            if rat < best_rat:
                best_rat = rat
    print(f"  {name}: anisotropic random search best ratio = {best_rat:.6f}")
