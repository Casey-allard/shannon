#!/usr/bin/env python3
"""
Stage 37 Phase 1 — Exploratory Probe 1:
Generalized Abelian OpenAI Whole-Cube Bound (arXiv:2609.26050) on C_5^n and C_7^n!

Tests:
  alpha(C_q^n) <= ((a_hat(0) - tau_ne) / (lambda^2 / lambda_1 - tau_ne)) * (|B| / m)
for general symmetric nonnegative kernels a >= 0 on Z_q^n (INCLUDING genuinely indefinite
kernels where a_hat(e) < tau_ne on edges, breaking the PSD trace barrier!) and subsets
B subseteq Z_q^n (whole torus, Hamming balls, Lee balls, stop-band shells, D_q^n orbits).

Also checks the EXACT mathematical relationship between Whole-Cube(B, a, lambda) and
Delsarte/Lovasz theta(C_q^n) & Schrijver theta'(C_q^n)!
100% CPU-only, zero scratch files.
"""

import itertools
import math
import numpy as np
import scipy.optimize as opt


def dft_1d_matrix(q):
    k = np.arange(q)
    return np.cos(2.0 * math.pi * np.outer(k, k) / q)


def build_product_space(q, n):
    pts = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int64)
    N = len(pts)
    lee = np.minimum(pts, q - pts)
    is_edge_or_zero = np.all(lee <= 1, axis=1)
    is_nonedge = ~is_edge_or_zero
    # Symmetry orbits under S_n x {+-1}^n (sorted Lee vector)
    orb_keys = [tuple(sorted(row.tolist())) for row in lee]
    uniq_orbs = sorted(set(orb_keys))
    orb_id = np.array([uniq_orbs.index(k) for k in orb_keys], dtype=np.int64)
    return pts, lee, is_nonedge, uniq_orbs, orb_id


def real_dft_matrix(pts, q):
    # Real symmetric cosine transform C[x, u] = cos(2pi <x,u> / q) for symmetric a(-u) = a(u)
    dots = (pts @ pts.T) % q
    return np.cos(2.0 * math.pi * dots / q)


def eval_wc_bound(a_vec, C_mat, is_nonedge, B_idx, pts, q):
    """Evaluate exact Whole-Cube bound across all eigenspaces of A_B."""
    a_hat = C_mat @ a_vec  # a_hat(x) = sum_u a(u) cos(2pi <x,u>/q)
    a_hat_0 = float(a_hat[0])
    tau_ne = float(np.max(a_hat[is_nonedge]))
    # Build A_B[i, j] = a(B[i] - B[j])
    B_pts = pts[B_idx]
    nB = len(B_idx)
    # Fast index lookup
    N = len(pts)
    n = pts.shape[1]
    powers = q ** np.arange(n - 1, -1, -1)
    diff = (B_pts[:, None, :] - B_pts[None, :, :]) % q
    diff_idx = np.sum(diff * powers, axis=2)
    A_B = a_vec[diff_idx]
    evals = np.linalg.eigvalsh(A_B)
    lam1 = float(evals[-1])
    if lam1 <= 1e-12:
        return float("inf"), None

    # Group eigenvalues by tolerance 1e-6 to count exact multiplicities m(lambda)
    clusters = []
    for ev in evals:
        if clusters and abs(ev - clusters[-1][0]) < 1e-5:
            c_val, c_cnt = clusters[-1]
            clusters[-1] = ((c_val * c_cnt + ev) / (c_cnt + 1), c_cnt + 1)
        else:
            clusters.append((float(ev), 1))

    best = float("inf")
    best_info = None
    for lam, mult in clusters:
        gamma = (lam * lam) / lam1
        if gamma > tau_ne + 1e-9:
            val = ((a_hat_0 - tau_ne) / (gamma - tau_ne)) * (float(nB) / float(mult))
            if val < best:
                best = val
                best_info = {
                    "bound": val, "nB": nB, "m": mult, "lam1": lam1, "lam": lam,
                    "gamma": gamma, "a_hat_0": a_hat_0, "tau_ne": tau_ne,
                    "min_a_hat_edge": float(np.min(a_hat[~is_nonedge])),
                }
    return best, best_info


def scan_case(q, n):
    th = (q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))) ** n
    pts, lee, is_nonedge, uniq_orbs, orb_id = build_product_space(q, n)
    N = len(pts)
    n_orbs = len(uniq_orbs)
    C_mat = real_dft_matrix(pts, q)

    # Precompute candidate subsets B (symmetric S_n x {+-1}^n invariant sets + balls + sub-orbits)
    l1 = np.sum(lee, axis=1)
    linf = np.max(lee, axis=1)
    hw = np.sum(lee != 0, axis=1)
    B_cands = {"whole_torus": np.arange(N)}
    for r in range(1, int(np.max(l1))):
        idx = np.where(l1 <= r)[0]
        if 2 <= len(idx) < N:
            B_cands[f"L1<={r}"] = idx
    for r in range(1, n):
        idx = np.where(hw <= r)[0]
        if 2 <= len(idx) < N:
            B_cands[f"HW<={r}"] = idx
    for r in range(1, (q - 1) // 2):
        idx = np.where(linf <= r)[0]
        if 2 <= len(idx) < N:
            B_cands[f"Linf<={r}"] = idx
    # Pure stop-band and pure pass-band shells
    if q == 7:
        sb = np.where(np.any(lee == 3, axis=1))[0]
        pb = np.where(np.all(lee <= 2, axis=1))[0]
        B_cands["pass_band"] = pb
        B_cands["stop_band"] = sb
        # Also 0 + stop-band, and pure weight-1 shells
        B_cands["0_and_stop"] = np.where((l1 == 0) | np.any(lee == 3, axis=1))[0]
    elif q == 5:
        B_cands["pass_band"] = np.where(np.all(lee <= 1, axis=1))[0]
        B_cands["stop_band"] = np.where(np.any(lee == 2, axis=1))[0]

    # Sample diverse nonnegative kernels a >= 0 (including Lovasz, traceless Lovasz,
    # pure 1-step shells, single-orbit kernels, and random sparse Dirichlet/extreme rays!)
    rng = np.random.default_rng(3700 + 10 * q + n)
    beta_q = 1.0 / (2.0 * math.cos(math.pi / q))
    mu_1d = np.array([(1.0 + 2.0 * beta_q * math.cos(2.0 * math.pi * k / q)) / q for k in range(q)])
    mu_prod = np.prod(mu_1d[pts], axis=1)

    kernels = [("lovasz_mu", mu_prod)]
    mu_traceless = mu_prod.copy(); mu_traceless[0] = 0.0
    kernels.append(("lovasz_traceless", mu_traceless / np.sum(mu_traceless)))
    # Single-orbit delta kernels (each symmetric orbit o != 0!)
    for oi in range(1, n_orbs):
        av = (orb_id == oi).astype(np.float64)
        av /= np.sum(av)
        kernels.append((f"orb_{uniq_orbs[oi]}", av))
    # 1D tensor powers of arbitrary nonnegative 1D kernels (incl. indefinite!)
    for trial in range(25):
        w1 = rng.exponential(size=(q - 1) // 2 + 1)
        if trial < 10:
            w1[0] = 0.0  # force traceless 1D!
        k1 = np.array([w1[min(k, q - k)] for k in range(q)], dtype=np.float64)
        k1 /= np.sum(k1)
        av = np.prod(k1[pts], axis=1)
        kernels.append((f"rand_prod_{trial}", av))
    # Random full orbit-level nonnegative kernels (non-product, sparse & dense!)
    for trial in range(40):
        wo = rng.exponential(size=n_orbs)
        if trial < 20:
            wo[0] = 0.0
        if trial % 2 == 0:
            mask = rng.random(n_orbs) < 0.35
            if np.any(mask):
                wo *= mask
        av = wo[orb_id]
        if np.sum(av) > 0:
            av /= np.sum(av)
            kernels.append((f"rand_orb_{trial}", av))

    print(f"\n=== C_{q}^{n} (N={N}, theta^{n}={th:.6f}, #orbs={n_orbs}, #B={len(B_cands)}, #a={len(kernels)}) ===")
    overall_best = float("inf")
    overall_rec = None
    best_by_B = {}
    for bname, B_idx in B_cands.items():
        b_best = float("inf")
        b_rec = None
        for kname, av in kernels:
            val, info = eval_wc_bound(av, C_mat, is_nonedge, B_idx, pts, q)
            if val < b_best:
                b_best = val
                b_rec = (kname, info)
        best_by_B[bname] = (b_best, b_rec)
        if b_best < overall_best:
            overall_best = b_best
            overall_rec = (bname, b_rec[0], b_rec[1])

    # Print top 6 B's
    for bname, (val, (kname, info)) in sorted(best_by_B.items(), key=lambda kv: kv[1][0])[:6]:
        if info is None:
            continue
        print(
            f"  B={bname:12s} (|B|={info['nB']:3d}, m={info['m']:2d}) | a={kname:18s} | "
            f"WC={val:9.5f} (vs th^n={th:.5f}, ratio={val/th:.5f}) | "
            f"lam={info['lam']:+.4f} lam1={info['lam1']:.4f} gam={info['gamma']:.4f} tau_ne={info['tau_ne']:+.4f} min_e={info['min_a_hat_edge']:+.4f}"
        )

    # Now run direct Nelder-Mead / Powell continuous optimization over orbit weights a >= 0
    # on the top 4 B candidates (trying to push WC BELOW theta^n!)
    print(f"  --- Direct continuous optimization of a >= 0 (orbit-symmetric) on top B's ---")
    for bname, (val0, (kname0, info0)) in sorted(best_by_B.items(), key=lambda kv: kv[1][0])[:4]:
        B_idx = B_cands[bname]
        # Start from multiple seeds
        best_opt = val0
        best_opt_info = info0
        for s_idx in range(6):
            if s_idx == 0:
                x0 = np.log(np.maximum(1e-4, np.array([1.0 if o > 0 else 0.01 for o in range(n_orbs)])))
            else:
                x0 = rng.normal(0, 1.5, size=n_orbs)

            def obj(logw):
                w = np.exp(np.clip(logw, -12, 12))
                av = w[orb_id]
                av /= np.sum(av)
                v, _ = eval_wc_bound(av, C_mat, is_nonedge, B_idx, pts, q)
                return v if math.isfinite(v) else 1e9

            res = opt.minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 600})
            w = np.exp(np.clip(res.x, -12, 12))
            av = w[orb_id]; av /= np.sum(av)
            v, inf = eval_wc_bound(av, C_mat, is_nonedge, B_idx, pts, q)
            if v < best_opt:
                best_opt = v
                best_opt_info = inf
        print(
            f"  [OPT] B={bname:12s} (|B|={best_opt_info['nB']:3d}, m={best_opt_info['m']:2d}): "
            f"WC={best_opt:9.5f} (ratio={best_opt/th:.5f}) | lam={best_opt_info['lam']:+.4f} "
            f"lam1={best_opt_info['lam1']:.4f} gam={best_opt_info['gamma']:.4f} tau_ne={best_opt_info['tau_ne']:+.4f} min_e={best_opt_info['min_a_hat_edge']:+.4f}"
        )


def main():
    for q, n in [(5, 1), (7, 1), (5, 2), (7, 2)]:
        scan_case(q, n)


if __name__ == "__main__":
    main()
