#!/usr/bin/env python3
"""
Exp U1 — Phase 1 & 2: Adversarial Global Simplex Minimization of the Indefinite
Z_2-Graded Krein 3-Loop Supertrace Q_{K1(alpha)}^{otimes d}(f) = Tr((A_gamma^{otimes d} F)^3)
on C_5^{boxtimes d} and C_7^{boxtimes d} for d = 1, 2, 3.

Kill-Switch:
  - alpha_*(C_5^{boxtimes d}) < 2/3  (breaks Theta(C_5) = sqrt(5))
  - alpha_*(C_7^{boxtimes d}) <= 0.57529106  (fails to beat Lovasz vartheta(C_7) = 3.3176672074)
"""

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from scipy.optimize import minimize

OUT_DIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_u1"
LOG_PATH = os.path.join(OUT_DIR, "progress.log")

LOVASZ_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
ALPHA_LOVASZ_C7 = (49.0 / (LOVASZ_C7 ** 2) - 1.0) / 6.0  # 0.5752910602463...
ALPHA_HESS_C7 = math.cos(2.0 * math.pi / 7.0)             # 0.6234898018587...
ALPHA_LB_C7 = (49.0 / (3.258839180620259 ** 2) - 1.0) / 6.0  # 0.6023202...
ALPHA_TIGHT_C5 = 2.0 / 3.0
ALPHA_HESS_C5 = math.cos(math.pi / 5.0)                   # 0.8090169943749...


def log_msg(msg: str):
    ts = time.strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as fp:
        fp.write(line + "\n")
        fp.flush()


def build_A_tensor(n: int, d: int, gamma: float) -> np.ndarray:
    """Build A_gamma^{otimes d} on Z_n^d where A_gamma = I + gamma * A(C_n)."""
    A1 = np.eye(n, dtype=np.float64)
    for i in range(n):
        A1[i, (i + 1) % n] = gamma
        A1[i, (i - 1) % n] = gamma
    P = A1
    for _ in range(d - 1):
        P = np.kron(P, A1)
    return P


def build_P_coeffs(n: int, d: int):
    """
    Build sparse representation for exact degree-d polynomial decomposition:
      Q_{K1(alpha)}^{otimes d}(f) = sum_{k=0}^d c_k(f) * alpha^k
    Also returns exact P(gamma) builder and fast Q, grad evaluator.
    For general fast evaluation at fixed alpha > 0, gamma = sqrt(alpha) works directly:
      C = (P * f[None, :]) @ P
      g3 = (P * C) @ f      # = (1/3) * grad_f Q
      Q = f @ g3
    """
    # For sanity check & exact crossing alpha(f), build the exact 7^d hexagon offset table for d<=3
    hex1 = [(0, 0, 0), (1, 0, 1), (-1, 0, 1), (0, 1, 1), (0, -1, 1), (1, 1, 1), (-1, -1, 1)]
    return hex1


def eval_Q_and_grad(f: np.ndarray, P: np.ndarray):
    """Exact Q(f) = Tr((P diag(f))^3) and grad_f Q(f)."""
    # C_{x,y} = sum_z P_{x,z} f_z P_{z,y}
    C = (P * f[None, :]) @ P
    g3 = (P * C) @ f
    Q = float(np.dot(f, g3))
    return Q, 3.0 * g3


def eval_Q_direct_fft(f: np.ndarray, n: int, d: int, alpha: float) -> float:
    """Independent verification via 3-wave FFT bispectrum formula (exact for d<=2, reference check)."""
    shape = (n,) * d
    Fhat = np.fft.fftn(f.reshape(shape))
    # Build 1D K1_hat(xi, eta) = 1 + 2*alpha*(cos(2pi xi/n) + cos(2pi eta/n) + cos(2pi(xi+eta)/n))
    ks = np.arange(n)
    c = np.cos(2.0 * np.pi * ks / n)
    K1h = np.zeros((n, n), dtype=np.float64)
    for xi in range(n):
        for eta in range(n):
            zeta = (-xi - eta) % n
            K1h[xi, eta] = 1.0 + 2.0 * alpha * (c[xi] + c[eta] + c[zeta])
    # Contract via Kron on small d
    Kh = K1h
    for _ in range(d - 1):
        Kh = np.kron(Kh, K1h)
    N = n ** d
    Fflat = Fhat.reshape(N)
    # Index of (-xi - eta) mod n coordinatewise
    coords = np.array(np.unravel_index(np.arange(N), shape)).T  # (N, d)
    # Build sum-negation lookup
    strides = np.array([n ** (d - 1 - j) for j in range(d)])
    neg_sum_idx = np.zeros((N, N), dtype=np.int32)
    for a in range(N):
        z = (-coords[a] - coords) % n
        neg_sum_idx[a] = z @ strides
    Fz = Fflat[neg_sum_idx]
    val = np.sum(Kh * np.outer(Fflat, Fflat) * Fz) / (n ** (2 * d))
    return float(np.real(val))


def poly_coeffs_Q(f: np.ndarray, n: int, d: int) -> np.ndarray:
    """
    Compute exact polynomial coefficients c[0..d] such that
      Q_{K1(alpha)}^{otimes d}(f) = sum_{k=0}^d c[k] * alpha^k
    using d+1 evaluations (Chebyshev/Vandermonde exact interpolation).
    """
    alphas = np.linspace(0.1, 1.1, d + 1)
    vals = np.zeros(d + 1, dtype=np.float64)
    for idx, a in enumerate(alphas):
        P = build_A_tensor(n, d, math.sqrt(a))
        vals[idx], _ = eval_Q_and_grad(f, P)
    V = np.vander(alphas, increasing=True)
    return np.linalg.solve(V, vals)


def exact_crossing_alpha(f: np.ndarray, n: int, d: int, alpha_hi: float = 0.99) -> float:
    """
    Given f on simplex, find the smallest alpha in (0, alpha_hi] where
    Q_{K1(alpha)}^{otimes d}(f) <= ((1 + 6*alpha)/n^2)^d.
    Returns np.inf if f stays strictly above uniform throughout (0, alpha_hi].
    """
    c = poly_coeffs_Q(f, n, d)
    # Check dense grid and refine roots of g(a) = Q(a) - ((1+6a)/n^2)^d
    grid = np.linspace(1e-6, alpha_hi, 2000)
    Q_grid = np.zeros_like(grid)
    for k in range(d + 1):
        Q_grid += c[k] * (grid ** k)
    U_grid = ((1.0 + 6.0 * grid) / (n * n)) ** d
    diff = Q_grid - U_grid
    # Ignore tiny numerical noise around f == uniform
    if np.max(np.abs(f - 1.0 / (n ** d))) < 1e-7:
        return np.inf
    idx = np.where(diff <= -1e-13)[0]
    if len(idx) == 0:
        return np.inf
    i0 = idx[0]
    if i0 == 0:
        return float(grid[0])
    lo, hi = float(grid[i0 - 1]), float(grid[i0])
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        qm = sum(c[k] * (mid ** k) for k in range(d + 1))
        um = ((1.0 + 6.0 * mid) / (n * n)) ** d
        if qm - um <= 0.0:
            hi = mid
        else:
            lo = mid
    return hi


def project_simplex(v: np.ndarray) -> np.ndarray:
    """Exact Euclidean projection onto the probability simplex."""
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(v) + 1)
    cond = u - cssv / ind > 0
    rho = ind[cond][-1]
    theta = cssv[cond][-1] / float(rho)
    return np.maximum(v - theta, 0.0)


def optimize_softmax_lbfgs(f0: np.ndarray, P: np.ndarray, maxiter: int = 800):
    f0_clip = np.clip(f0, 1e-12, 1.0)
    f0_clip /= f0_clip.sum()
    z0 = np.log(f0_clip)

    def obj_and_grad(z):
        zm = z - np.max(z)
        e = np.exp(zm)
        f = e / np.sum(e)
        Q, g = eval_Q_and_grad(f, P)
        gz = f * (g - np.dot(f, g))
        return Q, gz

    res = minimize(obj_and_grad, z0, method="L-BFGS-B", jac=True,
                   options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-12})
    zm = res.x - np.max(res.x)
    f = np.exp(zm)
    f /= f.sum()
    Q, _ = eval_Q_and_grad(f, P)
    return Q, f


def optimize_mirror_and_pgd(f0: np.ndarray, P: np.ndarray, steps: int = 1200):
    """
    Exponentiated gradient (mirror descent) followed by exact-face projected gradient
    with Barzilai-Borwein + Armijo backtracking so exact boundary zeros are reached!
    """
    f = np.clip(f0.copy(), 0.0, 1.0)
    s = f.sum()
    f = f / s if s > 0 else np.full_like(f, 1.0 / len(f))
    Q, g = eval_Q_and_grad(f, P)
    best_Q, best_f = Q, f.copy()

    # Phase A: adaptive mirror descent (multiplicative weights)
    lr = 1.0 / (np.max(np.abs(g)) + 1e-12)
    for it in range(steps // 2):
        gnorm = np.max(np.abs(g)) + 1e-15
        step_dir = -(g - np.min(g)) / gnorm
        accepted = False
        cur_lr = lr
        for _ in range(15):
            log_f = np.log(np.clip(f, 1e-300, 1.0)) + cur_lr * step_dir
            log_f -= np.max(log_f)
            f_new = np.exp(log_f)
            f_new /= f_new.sum()
            Q_new, g_new = eval_Q_and_grad(f_new, P)
            if Q_new < Q - 1e-15:
                f, Q, g = f_new, Q_new, g_new
                lr = min(cur_lr * 1.3, 50.0)
                accepted = True
                if Q < best_Q:
                    best_Q, best_f = Q, f.copy()
                break
            cur_lr *= 0.4
        if not accepted:
            break

    # Phase B: exact-face Projected Gradient Descent (reaches exact zeros f_x == 0!)
    f = best_f.copy()
    Q, g = eval_Q_and_grad(f, P)
    step = 1.0 / (np.linalg.norm(g) + 1e-12)
    for it in range(steps // 2):
        # Compute simplex-projected stationarity residual
        f_try = project_simplex(f - step * g)
        d_vec = f_try - f
        if np.linalg.norm(d_vec) < 1e-13:
            break
        Q_new, g_new = eval_Q_and_grad(f_try, P)
        bt = 0
        while Q_new > Q + 1e-15 and bt < 20:
            step *= 0.4
            f_try = project_simplex(f - step * g)
            Q_new, g_new = eval_Q_and_grad(f_try, P)
            bt += 1
        if Q_new < Q:
            df = f_try - f
            dg = g_new - g
            denom = float(np.dot(df, dg))
            if denom > 1e-18:
                step = min(max(float(np.dot(df, df)) / denom, 1e-6), 1e4)
            else:
                step *= 1.2
            f, Q, g = f_try, Q_new, g_new
            if Q < best_Q:
                best_Q, best_f = Q, f.copy()
        else:
            break

    return best_Q, best_f


def optimize_slsqp(f0: np.ndarray, P: np.ndarray, maxiter: int = 400):
    N = len(f0)
    bounds = [(0.0, 1.0)] * N
    cons = [{"type": "eq", "fun": lambda x: np.sum(x) - 1.0, "jac": lambda x: np.ones(N)}]
    res = minimize(lambda x: eval_Q_and_grad(x, P), f0, method="SLSQP", jac=True,
                   bounds=bounds, constraints=cons, options={"maxiter": maxiter, "ftol": 1e-14})
    f = project_simplex(res.x)
    Q, _ = eval_Q_and_grad(f, P)
    return Q, f


def resonant_3wave_seeds(n: int, d: int, alpha: float, rng: np.random.Generator, count: int = 40):
    """
    Generate adversarial seeds explicitly exciting resonant 3-wave triangles xi + eta + zeta = 0
    where prod_j K1_hat(xi_j, eta_j) is maximally NEGATIVE!
    """
    N = n ** d
    shape = (n,) * d
    coords = np.array(np.unravel_index(np.arange(N), shape)).T  # (N, d)
    ks = np.arange(n)
    c = np.cos(2.0 * np.pi * ks / n)
    K1h = np.zeros((n, n))
    for xi in range(n):
        for eta in range(n):
            K1h[xi, eta] = 1.0 + 2.0 * alpha * (c[xi] + c[eta] + c[(-xi - eta) % n])

    # Find negative 1D triples (xi, eta, zeta)
    neg_1d = []
    pos_1d = []
    for xi in range(n):
        for eta in range(n):
            zeta = (-xi - eta) % n
            if xi == 0 and eta == 0:
                continue
            v = K1h[xi, eta]
            if v < -1e-9:
                neg_1d.append((v, xi, eta, zeta))
            elif v > 1e-9:
                pos_1d.append((v, xi, eta, zeta))
    neg_1d.sort()
    pos_1d.sort(reverse=True)

    seeds = []
    # Build d-dimensional resonant triangles with ODD number of negative coordinates
    # (1 negative + d-1 largest positive, OR 3 negative if d>=3)
    triples_d = []
    if neg_1d:
        for num_neg in range(1, d + 1, 2):
            for _ in range(12):
                xi_v = np.zeros(d, dtype=int)
                eta_v = np.zeros(d, dtype=int)
                neg_axes = rng.choice(d, size=num_neg, replace=False)
                for j in range(d):
                    if j in neg_axes:
                        _, x1, e1, _ = neg_1d[rng.integers(0, min(len(neg_1d), 6))]
                    else:
                        _, x1, e1, _ = pos_1d[rng.integers(0, min(len(pos_1d), 6))]
                    xi_v[j] = x1
                    eta_v[j] = e1
                zeta_v = (-xi_v - eta_v) % n
                triples_d.append((xi_v, eta_v, zeta_v))

    for idx in range(min(count, len(triples_d))):
        xi_v, eta_v, zeta_v = triples_d[idx]
        # Build real wave w(x) = a1 cos(2pi xi.x/n + ph1) + a2 cos(2pi eta.x/n + ph2) + a3 cos(2pi zeta.x/n + ph3)
        # To make Re(fhat(xi)fhat(eta)fhat(zeta)) NEGATIVE, set ph1 + ph2 + ph3 = pi!
        ph1 = rng.uniform(0, 2 * math.pi)
        ph2 = rng.uniform(0, 2 * math.pi)
        ph3 = math.pi - ph1 - ph2
        amp = rng.uniform(0.3, 2.0) / N
        w = (np.cos(2 * math.pi * (coords @ xi_v) / n + ph1)
             + np.cos(2 * math.pi * (coords @ eta_v) / n + ph2)
             + np.cos(2 * math.pi * (coords @ zeta_v) / n + ph3))
        f = project_simplex(np.full(N, 1.0 / N) + amp * w)
        seeds.append(f)

    # Also add superpositions of multiple negative 3-wave triangles
    for _ in range(15):
        w = np.zeros(N)
        for _k in range(min(5, len(triples_d))):
            xi_v, eta_v, zeta_v = triples_d[rng.integers(0, len(triples_d))]
            ph1, ph2 = rng.uniform(0, 2 * math.pi, size=2)
            ph3 = math.pi - ph1 - ph2
            w += (np.cos(2 * math.pi * (coords @ xi_v) / n + ph1)
                  + np.cos(2 * math.pi * (coords @ eta_v) / n + ph2)
                  + np.cos(2 * math.pi * (coords @ zeta_v) / n + ph3))
        amp = rng.uniform(0.2, 1.5) / (N * (np.std(w) + 1e-12))
        seeds.append(project_simplex(np.full(N, 1.0 / N) + amp * w))

    return seeds


def known_structured_seeds(n: int, d: int, rng: np.random.Generator):
    """Build known optimal IS, primal Lovasz ghost, S_bad, subgroup, and mixed seeds."""
    N = n ** d
    shape = (n,) * d
    coords = np.array(np.unravel_index(np.arange(N), shape)).T
    seeds = []

    # 1. Primal Lovasz ghost f^* tensor power
    c_max = math.cos(math.pi / n)
    m = (n - 1) // 2
    f1_ghost = np.array([(1.0 + math.cos(2 * math.pi * m * x / n) / c_max) / n for x in range(n)])
    f1_ghost = np.maximum(f1_ghost, 0.0)
    f1_ghost /= f1_ghost.sum()
    fg = f1_ghost
    for _ in range(d - 1):
        fg = np.kron(fg, f1_ghost)
    seeds.append(("lovasz_ghost", fg))
    for t in [0.1, 0.3, 0.6]:
        seeds.append((f"ghost_mix_{t}", (1 - t) * fg + t / N))

    # 2. Known optimal / large independent sets + blends with uniform
    indep_sets = []
    if n == 5 and d == 1:
        indep_sets.append([0, 2])
    elif n == 5 and d == 2:
        indep_sets.append([x * 5 + (2 * x) % 5 for x in range(5)])
    elif n == 5 and d == 3:
        # I_5 x {0, 2} (size 10)
        s = []
        for x in range(5):
            for z in [0, 2]:
                s.append(x * 25 + ((2 * x) % 5) * 5 + z)
        indep_sets.append(s)
    elif n == 7 and d == 1:
        indep_sets.append([0, 2, 4])
    elif n == 7 and d == 2:
        # Exact size-10 optimal independent set of C_7^2:
        # {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)? check}
        # Let's use the exact known cyclic/standard size-10 independent set:
        # (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,4) is 9;
        # exact 10-set: {(0,0),(0,3),(1,5),(2,1),(2,4),(3,6),(4,2),(5,0),(5,4),(6,2)}? Verify dynamically!
        pts10 = [(0, 0), (0, 2), (0, 5), (2, 1), (2, 3), (3, 6), (4, 1), (4, 4), (5, 6), (6, 3)]
        # Verify independence, or construct exact 10-set cleanly via mod-10 lattice:
        # Wait: (a, b) with 2a + 5b mod 7? Let's verify any candidate!
        def is_indep(pts):
            for i in range(len(pts)):
                for j in range(i + 1, len(pts)):
                    ok = False
                    for k in range(d):
                        diff = abs(pts[i][k] - pts[j][k]) % n
                        diff = min(diff, n - diff)
                        if diff >= 2:
                            ok = True
                            break
                    if not ok:
                        return False
            return True
        # Known exact size-10 IS in C_7^2 (from floor(7*k/10) with (1, 3)):
        # k=0..9: (floor(7k/10) mod 7, floor(21k/10) mod 7)
        pts_c = [(int((7 * k) // 10) % 7, int((21 * k) // 10) % 7) for k in range(10)]
        if is_indep(pts_c):
            indep_sets.append([a * 7 + b for a, b in pts_c])
    elif n == 7 and d == 3:
        # Exact size-33 IS in C_7^3 via cyclic packing (1, 4, 10) or (1, 5, 14) mod 33 -> floor(7*k*w/33)
        def is_indep3(pts):
            for i in range(len(pts)):
                for j in range(i + 1, len(pts)):
                    ok = False
                    for k in range(3):
                        diff = abs(pts[i][k] - pts[j][k]) % 7
                        if min(diff, 7 - diff) >= 2:
                            ok = True
                            break
                    if not ok:
                        return False
            return True
        # Quick search for cyclic 33-set (takes <5ms)
        found33 = None
        for w2 in range(2, 17):
            for w3 in range(w2 + 1, 17):
                pts = [(int((7 * k) // 33) % 7, int((7 * k * w2) // 33) % 7, int((7 * k * w3) // 33) % 7)
                       for k in range(33)]
                if len(set(pts)) == 33 and is_indep3(pts):
                    found33 = pts
                    break
            if found33 is not None:
                break
        if found33 is not None:
            indep_sets.append([a * 49 + b * 7 + c for a, b, c in found33])
        # Also include Catch 2's S_bad = {x1 + 2x2 + 3x3 == 0 mod 7} (size 49)
        sbad = [idx for idx in range(N) if (coords[idx, 0] + 2 * coords[idx, 1] + 3 * coords[idx, 2]) % 7 == 0]
        f_sbad = np.zeros(N)
        f_sbad[sbad] = 1.0 / len(sbad)
        seeds.append(("S_bad_49", f_sbad))
        for t in [0.1, 0.3, 0.5]:
            seeds.append((f"S_bad_mix_{t}", (1 - t) * f_sbad + t / N))
        # Also include the 7-point subgroup <(1,2,3)>
        s7 = [((t) % 7) * 49 + ((2 * t) % 7) * 7 + ((3 * t) % 7) for t in range(7)]
        f_s7 = np.zeros(N)
        f_s7[s7] = 1.0 / 7.0
        seeds.append(("subgrp_123", f_s7))

    for si, iset in enumerate(indep_sets):
        fi = np.zeros(N)
        fi[iset] = 1.0 / len(iset)
        seeds.append((f"IS_{len(iset)}_{si}", fi))
        for t in [0.05, 0.2, 0.5, 0.8]:
            seeds.append((f"IS_{len(iset)}_mix_{t}", (1 - t) * fi + t / N))
        # Small random jitter around IS
        for j in range(4):
            jitter = rng.exponential(0.05, size=N)
            seeds.append((f"IS_{len(iset)}_jit_{j}", project_simplex(fi + jitter / N)))

    # 3. Linear subspaces / cosets of Z_n^d (e.g. x1 + 2 x2 = 0 mod 7 in d=2, etc.)
    if d >= 2:
        for _ in range(10):
            v = rng.integers(0, n, size=d)
            if np.all(v == 0):
                v[0] = 1
            mask = (coords @ v) % n == 0
            fs = mask.astype(np.float64)
            fs /= fs.sum()
            seeds.append(("hyperplane", fs))
            seeds.append(("hyperplane_mix", 0.5 * fs + 0.5 / N))

    return seeds


def run_worker_batch(args):
    n, d, alpha, seed_id, n_random, use_slsqp = args
    rng = np.random.default_rng(seed_id)
    N = n ** d
    gamma = math.sqrt(alpha)
    P = build_A_tensor(n, d, gamma)
    Q_unif = ((1.0 + 6.0 * alpha) / (n * n)) ** d

    best_Q = Q_unif
    best_f = np.full(N, 1.0 / N)
    best_tag = "uniform"

    # Gather diverse starting points
    starts = []
    if seed_id % 100 == 0:
        for tag, f0 in known_structured_seeds(n, d, rng):
            starts.append((tag, f0))
        for idx, f0 in enumerate(resonant_3wave_seeds(n, d, alpha, rng, count=40)):
            starts.append((f"res3w_{idx}", f0))
    else:
        for idx, f0 in enumerate(resonant_3wave_seeds(n, d, alpha, rng, count=12)):
            starts.append((f"res3w_{idx}", f0))

    # Random Dirichlet & sparse & Gaussian-logit starts
    for r in range(n_random):
        mode = r % 5
        if mode == 0:
            # Uniform-ish Dirichlet
            f0 = rng.dirichlet(np.ones(N) * rng.choice([0.1, 0.3, 1.0, 5.0]))
            tag = f"dir_{r}"
        elif mode == 1:
            # Sparse random subset of size k
            k = int(rng.integers(max(2, int(N ** 0.35)), max(3, int(N * 0.7))))
            idx = rng.choice(N, size=k, replace=False)
            f0 = np.zeros(N)
            f0[idx] = rng.dirichlet(np.ones(k) * rng.choice([0.3, 1.0, 10.0]))
            tag = f"sparse_{k}_{r}"
        elif mode == 2:
            # Near-uniform perturbation (testing tunneling barrier!)
            eps = rng.normal(0, rng.choice([0.05, 0.2, 0.5, 1.0]) / N, size=N)
            f0 = project_simplex(np.full(N, 1.0 / N) + eps)
            tag = f"near_unif_{r}"
        elif mode == 3:
            # Random Fourier-band-limited seed (exciting Z_n(d) = {exists j: |xi_j| = m})
            shape = (n,) * d
            Fh = np.zeros(shape, dtype=np.complex128)
            Fh.flat[0] = 1.0
            # Put random amplitudes on a random sparse subset of frequencies
            n_modes = int(rng.integers(3, min(30, N // 2 + 2)))
            for _m in range(n_modes):
                kvec = tuple(int(x) for x in rng.integers(0, n, size=d))
                if all(x == 0 for x in kvec):
                    continue
                amp = rng.uniform(0.05, 0.8) * np.exp(1j * rng.uniform(0, 2 * math.pi))
                Fh[kvec] = amp
                neg_k = tuple((-x) % n for x in kvec)
                Fh[neg_k] = np.conj(amp)
            f_raw = np.real(np.fft.ifftn(Fh)).ravel()
            f0 = project_simplex(f_raw)
            tag = f"fourier_{r}"
        else:
            # Random 2-value / near-Boolean seed with density around (theta/n)^d
            p_on = rng.uniform(0.08, 0.5)
            mask = rng.random(N) < p_on
            if not np.any(mask):
                mask[0] = True
            f0 = mask.astype(np.float64) + rng.uniform(0.0, 0.15, size=N)
            f0 /= f0.sum()
            tag = f"boolmix_{r}"
        starts.append((tag, f0))

    # Optimize each start with BOTH mirror+PGD (boundary-exact) and softmax L-BFGS
    for tag, f0 in starts:
        q1, f1 = optimize_mirror_and_pgd(f0, P, steps=900 if N <= 125 else 500)
        if q1 < best_Q - 1e-14:
            best_Q, best_f, best_tag = q1, f1, tag + "+mpgd"
        q2, f2 = optimize_softmax_lbfgs(f0, P, maxiter=500 if N <= 125 else 250)
        if q2 < best_Q - 1e-14:
            best_Q, best_f, best_tag = q2, f2, tag + "+lbfgs"
        # Polish from mirror result with L-BFGS and vice versa if promising
        if q1 < Q_unif * 1.02:
            q3, f3 = optimize_mirror_and_pgd(f2, P, steps=600)
            if q3 < best_Q - 1e-14:
                best_Q, best_f, best_tag = q3, f3, tag + "+lbfgs+mpgd"
            if use_slsqp and N <= 49:
                q4, f4 = optimize_slsqp(f1, P, maxiter=300)
                if q4 < best_Q - 1e-14:
                    best_Q, best_f, best_tag = q4, f4, tag + "+slsqp"

    # Final ultra-tight polish on best_f
    if best_tag != "uniform":
        q_p, f_p = optimize_mirror_and_pgd(best_f, P, steps=2000)
        if q_p < best_Q:
            best_Q, best_f = q_p, f_p
        if use_slsqp and N <= 49:
            q_s, f_s = optimize_slsqp(best_f, P, maxiter=600)
            if q_s < best_Q:
                best_Q, best_f = q_s, f_s

    return best_Q, best_f, best_tag


def analyze_point(f: np.ndarray, n: int, d: int, alpha: float):
    """Return compact diagnostic dictionary for a simplex minimizer f."""
    N = n ** d
    P = build_A_tensor(n, d, math.sqrt(alpha))
    Q, g = eval_Q_and_grad(f, P)
    Q_unif = ((1.0 + 6.0 * alpha) / (n * n)) ** d
    supp = int(np.sum(f > 1e-6))
    f_max = float(np.max(f))
    f_l2_dist = float(np.linalg.norm(f - 1.0 / N))
    # Check if support is an independent set
    A1 = np.zeros((n, n), dtype=int)
    for i in range(n):
        A1[i, i] = 1
        A1[i, (i + 1) % n] = 1
        A1[i, (i - 1) % n] = 1
    Adj = A1
    for _ in range(d - 1):
        Adj = np.kron(Adj, A1)
    np.fill_diagonal(Adj, 0)
    idx = np.where(f > 1e-6)[0]
    edge_mass = float(f @ (Adj @ f))
    num_edges = int(np.sum(Adj[np.ix_(idx, idx)]) // 2)
    alpha_cross = exact_crossing_alpha(f, n, d, alpha_hi=0.95)
    # Stationarity KKT gap: max_{i in supp} g_i - min_j g_j
    kkt_gap = float(np.max(g[f > 1e-7]) - np.min(g)) if np.any(f > 1e-7) else 0.0
    # Spectral energy on B_n vs Z_n(d)
    shape = (n,) * d
    Fhat = np.fft.fftn(f.reshape(shape))
    power = np.abs(Fhat) ** 2
    tot_non_dc = float(np.sum(power) - power.flat[0])
    m = (n - 1) // 2
    coords = np.array(np.unravel_index(np.arange(N), shape)).T
    has_m = np.any((coords == m) | (coords == n - m), axis=1)
    z_power = float(np.sum(power.ravel()[has_m]))
    b_power = tot_non_dc - z_power
    return {
        "Q": Q,
        "Q_unif": Q_unif,
        "ratio": Q / Q_unif,
        "undercut": (Q < Q_unif - 1e-11),
        "supp_size": supp,
        "f_max": f_max,
        "dist_unif": f_l2_dist,
        "edge_mass": edge_mass,
        "supp_edges": num_edges,
        "alpha_cross": None if not math.isfinite(alpha_cross) else alpha_cross,
        "kkt_gap": kkt_gap,
        "frac_power_Z": z_power / tot_non_dc if tot_non_dc > 1e-15 else 0.0,
        "frac_power_B": b_power / tot_non_dc if tot_non_dc > 1e-15 else 0.0,
    }


def sweep_graph_dim(n: int, d: int, alphas: list, n_workers: int, n_batches: int, n_random_per_batch: int):
    log_msg(f"=== Starting adversarial sweep: C_{n}^{{boxtimes {d}}} (N={n**d}), {n_batches} batches x {n_random_per_batch} starts ===")
    results = {}
    all_undercut_alphas = []
    best_tunnel_f = None
    best_tunnel_alpha_cross = np.inf

    for alpha in alphas:
        t0 = time.time()
        use_slsqp = (n ** d <= 49)
        tasks = [(n, d, alpha, 10000 * d + 1000 * n + int(alpha * 1e5) + 100 * b, n_random_per_batch, use_slsqp)
                 for b in range(n_batches)]
        best_Q = ((1.0 + 6.0 * alpha) / (n * n)) ** d
        best_f = np.full(n ** d, 1.0 / (n ** d))
        best_tag = "uniform"

        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            futs = [ex.submit(run_worker_batch, t) for t in tasks]
            for fut in as_completed(futs):
                q, f, tag = fut.result()
                if q < best_Q - 1e-14:
                    best_Q, best_f, best_tag = q, f, tag

        # Cross-check if previously found tunneling f beats even lower alpha!
        if best_tunnel_f is not None:
            P = build_A_tensor(n, d, math.sqrt(alpha))
            qt, ft = optimize_mirror_and_pgd(best_tunnel_f, P, steps=1500)
            if qt < best_Q - 1e-14:
                best_Q, best_f, best_tag = qt, ft, "warmstart_tunnel+mpgd"
            ql, fl = optimize_softmax_lbfgs(best_tunnel_f, P, maxiter=600)
            if ql < best_Q - 1e-14:
                best_Q, best_f, best_tag = ql, fl, "warmstart_tunnel+lbfgs"

        diag = analyze_point(best_f, n, d, alpha)
        diag["tag"] = best_tag
        diag["elapsed_s"] = round(time.time() - t0, 2)
        results[f"{alpha:.6f}"] = diag

        if diag["alpha_cross"] is not None and diag["alpha_cross"] < best_tunnel_alpha_cross:
            best_tunnel_alpha_cross = diag["alpha_cross"]
            best_tunnel_f = best_f.copy()
        if diag["undercut"]:
            all_undercut_alphas.append(alpha)

        log_msg(
            f"  C_{n}^{d} alpha={alpha:.6f} | ratio={diag['ratio']:.10f} | undercut={diag['undercut']} "
            f"| supp={diag['supp_size']} (edges={diag['supp_edges']}, edge_mass={diag['edge_mass']:.4e}) "
            f"| alpha_cross={diag['alpha_cross']} | tag={best_tag} | {diag['elapsed_s']}s"
        )

    # Now do warm-started continuation DOWNWARD in alpha from best_tunnel_f to find the TRUE sharp alpha_*!
    if best_tunnel_f is not None and math.isfinite(best_tunnel_alpha_cross):
        log_msg(f"  -> Running downward continuation from alpha_cross={best_tunnel_alpha_cross:.8f} for C_{n}^{d}...")
        cur_f = best_tunnel_f.copy()
        cur_alpha = best_tunnel_alpha_cross
        for step_idx in range(25):
            # Step slightly below cur_alpha and re-optimize to see if minimizer tracks downward!
            test_a = max(0.30, cur_alpha - 0.005)
            P = build_A_tensor(n, d, math.sqrt(test_a))
            q1, f1 = optimize_mirror_and_pgd(cur_f, P, steps=2000)
            q2, f2 = optimize_softmax_lbfgs(cur_f, P, maxiter=800)
            cand_f = f1 if q1 <= q2 else f2
            ac = exact_crossing_alpha(cand_f, n, d, alpha_hi=0.95)
            if math.isfinite(ac) and ac < cur_alpha - 1e-7:
                cur_alpha = ac
                cur_f = cand_f.copy()
                log_msg(f"     [cont step {step_idx}] sharpened alpha_* -> {cur_alpha:.8f} (supp={int(np.sum(cur_f>1e-6))}, fmax={np.max(cur_f):.5f})")
            else:
                # Try fine step
                test_a2 = max(0.30, cur_alpha - 0.0005)
                P2 = build_A_tensor(n, d, math.sqrt(test_a2))
                q1, f1 = optimize_mirror_and_pgd(cur_f, P2, steps=2500)
                ac2 = exact_crossing_alpha(f1, n, d, alpha_hi=0.95)
                if math.isfinite(ac2) and ac2 < cur_alpha - 1e-8:
                    cur_alpha = ac2
                    cur_f = f1.copy()
                    log_msg(f"     [fine step {step_idx}] sharpened alpha_* -> {cur_alpha:.8f}")
                else:
                    break
        best_tunnel_alpha_cross = cur_alpha
        best_tunnel_f = cur_f.copy()
        # Save counterexample / critical witness
        np.save(os.path.join(OUT_DIR, f"crit_f_C{n}_d{d}.npy"), best_tunnel_f)
        crit_diag = analyze_point(best_tunnel_f, n, d, min(best_tunnel_alpha_cross + 1e-4, 0.90))
        results["critical_continuation"] = {
            "alpha_star_upper_bound": best_tunnel_alpha_cross,
            "implied_capacity_bound": n / math.sqrt(1.0 + 6.0 * best_tunnel_alpha_cross),
            "witness_diag": crit_diag,
        }
        log_msg(
            f"  => RESULT C_{n}^{d}: alpha_* <= {best_tunnel_alpha_cross:.8f} "
            f"(implied bound {n / math.sqrt(1.0 + 6.0 * best_tunnel_alpha_cross):.8f}, "
            f"supp={crit_diag['supp_size']}, edges={crit_diag['supp_edges']}, edge_mass={crit_diag['edge_mass']:.4e})"
        )
    else:
        log_msg(f"  => RESULT C_{n}^{d}: NO undercut found across tested alphas!")
    return results


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    if os.path.exists(LOG_PATH):
        os.remove(LOG_PATH)

    log_msg("=== EXP U1 PHASE 1 & 2 LAUNCH ===")
    log_msg(f"Benchmarks: vartheta(C_7)={LOVASZ_C7:.10f}, alpha_Lov(C_7)={ALPHA_LOVASZ_C7:.10f}, "
            f"alpha_LB(C_7)={ALPHA_LB_C7:.10f}, alpha_Hess(C_7)={ALPHA_HESS_C7:.10f}, alpha_C5={ALPHA_TIGHT_C5:.10f}")

    # 0. Exact 3-way verification (Matrix trace vs Hadamard formula vs 3-wave FFT)
    rng = np.random.default_rng(42)
    for (n, d, alpha) in [(5, 1, 2/3), (5, 2, 2/3), (7, 1, 0.60), (7, 2, 0.60)]:
        f = rng.dirichlet(np.ones(n ** d))
        P = build_A_tensor(n, d, math.sqrt(alpha))
        Q_fast, grad_fast = eval_Q_and_grad(f, P)
        B = P * f[None, :]
        Q_tr = float(np.trace(B @ B @ B))
        Q_fft = eval_Q_direct_fft(f, n, d, alpha)
        # Finite-diff gradient check
        eps = 1e-7
        e0 = np.zeros_like(f); e0[0] = eps
        fd0 = (eval_Q_and_grad(f + e0, P)[0] - eval_Q_and_grad(f - e0, P)[0]) / (2 * eps)
        err_tr = abs(Q_fast - Q_tr)
        err_fft = abs(Q_fast - Q_fft)
        err_grad = abs(grad_fast[0] - fd0)
        log_msg(f"[Verify C_{n}^{d} a={alpha:.4f}] |Q_fast-Q_tr|={err_tr:.2e}, |Q_fast-Q_fft|={err_fft:.2e}, |grad_err|={err_grad:.2e}")
        assert err_tr < 1e-13 and err_fft < 1e-13 and err_grad < 1e-8

    n_workers = min(16, os.cpu_count() or 4)
    summary = {}

    # 1. C_5 calibration: d = 1, 2, 3
    alphas_c5 = [0.60, 0.65, 0.665, 2.0/3.0, 0.67, 0.70, 0.75, 0.80, 0.82]
    summary["C5_d1"] = sweep_graph_dim(5, 1, alphas_c5, n_workers=8, n_batches=8, n_random_per_batch=30)
    summary["C5_d2"] = sweep_graph_dim(5, 2, alphas_c5, n_workers=12, n_batches=12, n_random_per_batch=25)
    summary["C5_d3"] = sweep_graph_dim(5, 3, [0.60, 0.65, 2.0/3.0, 0.67, 0.70, 0.75], n_workers=16, n_batches=16, n_random_per_batch=15)

    # 2. C_7 direct-hit attack: d = 1, 2, 3
    alphas_c7 = [0.55, 0.575291, 0.585, 0.595, 0.60232, 0.615, 0.62349, 0.635]
    summary["C7_d1"] = sweep_graph_dim(7, 1, alphas_c7, n_workers=8, n_batches=8, n_random_per_batch=30)
    summary["C7_d2"] = sweep_graph_dim(7, 2, alphas_c7, n_workers=16, n_batches=16, n_random_per_batch=25)
    summary["C7_d3"] = sweep_graph_dim(7, 3, [0.55, 0.575291, 0.585, 0.595, 0.60232, 0.615, 0.625], n_workers=16, n_batches=16, n_random_per_batch=12)

    out_json = os.path.join(OUT_DIR, "exp_u1_phase12_results.json")
    with open(out_json, "w") as fp:
        json.dump(summary, fp, indent=2)
    log_msg(f"=== EXP U1 PHASE 1 & 2 COMPLETE -> {out_json} ===")


if __name__ == "__main__":
    main()
