#!/usr/bin/env python3
"""
Exp U1 — Phase 3 & 4:
  Phase 3: Opposite-sign W32.3 check on (C_7^c)^{boxtimes d} (d=1,2,3) for
           A_{gamma2, gamma3} = I + gamma2 * A_2 + gamma3 * A_3 (gamma2 > 0, gamma3 < 0)
           and direct check on C_7 boxtimes C_7^c.
  Phase 4: Exact Krein fermionic spectrum spec(rho_{I,--}(gamma)) and bosonic spectrum
           spec(rho_{I,++}(gamma)) on maximal independent sets of C_5^2 (5), C_7^2 (10),
           C_7^3 (33), and C_7^4 (108).
"""

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from scipy.optimize import minimize

OUT_DIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_u1"
LOG_PATH = os.path.join(OUT_DIR, "progress_phase34.log")

LOVASZ_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
LOVASZ_C7C = 7.0 / LOVASZ_C7  # 2.1099162641747425
SQRT5 = math.sqrt(5.0)


def log_msg(msg: str):
    ts = time.strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as fp:
        fp.write(line + "\n")
        fp.flush()


def build_A_c7c(d: int, g2: float, g3: float) -> np.ndarray:
    """Build A_{g2, g3}^{otimes d} on C_7^c (edges +/-2 weight g2, +/-3 weight g3)."""
    A1 = np.eye(7, dtype=np.float64)
    for i in range(7):
        A1[i, (i + 2) % 7] = g2
        A1[i, (i - 2) % 7] = g2
        A1[i, (i + 3) % 7] = g3
        A1[i, (i - 3) % 7] = g3
    P = A1
    for _ in range(d - 1):
        P = np.kron(P, A1)
    return P


def eval_Q_and_grad(f: np.ndarray, P: np.ndarray):
    C = (P * f[None, :]) @ P
    g3 = (P * C) @ f
    return float(np.dot(f, g3)), 3.0 * g3


def project_simplex(v: np.ndarray) -> np.ndarray:
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(v) + 1)
    cond = u - cssv / ind > 0
    rho = ind[cond][-1]
    theta = cssv[cond][-1] / float(rho)
    return np.maximum(v - theta, 0.0)


def optimize_mpgd(f0: np.ndarray, P: np.ndarray, steps: int = 1000):
    f = project_simplex(f0.copy())
    Q, g = eval_Q_and_grad(f, P)
    best_Q, best_f = Q, f.copy()
    lr = 1.0 / (np.max(np.abs(g)) + 1e-12)
    for _ in range(steps // 2):
        gnorm = np.max(np.abs(g)) + 1e-15
        step_dir = -(g - np.min(g)) / gnorm
        accepted = False
        cur_lr = lr
        for _bt in range(14):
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
    f = best_f.copy()
    Q, g = eval_Q_and_grad(f, P)
    step = 1.0 / (np.linalg.norm(g) + 1e-12)
    for _ in range(steps // 2):
        f_try = project_simplex(f - step * g)
        if np.linalg.norm(f_try - f) < 1e-13:
            break
        Q_new, g_new = eval_Q_and_grad(f_try, P)
        bt = 0
        while Q_new > Q + 1e-15 and bt < 18:
            step *= 0.4
            f_try = project_simplex(f - step * g)
            Q_new, g_new = eval_Q_and_grad(f_try, P)
            bt += 1
        if Q_new < Q:
            df, dg = f_try - f, g_new - g
            denom = float(np.dot(df, dg))
            step = min(max(float(np.dot(df, df)) / denom, 1e-6), 1e4) if denom > 1e-18 else step * 1.2
            f, Q, g = f_try, Q_new, g_new
            if Q < best_Q:
                best_Q, best_f = Q, f.copy()
        else:
            break
    return best_Q, best_f


def optimize_lbfgs(f0: np.ndarray, P: np.ndarray, maxiter: int = 500):
    f0c = np.clip(f0, 1e-12, 1.0)
    f0c /= f0c.sum()
    z0 = np.log(f0c)

    def obj(z):
        zm = z - np.max(z)
        e = np.exp(zm)
        f = e / e.sum()
        Q, g = eval_Q_and_grad(f, P)
        return Q, f * (g - np.dot(f, g))

    res = minimize(obj, z0, method="L-BFGS-B", jac=True, options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-12})
    zm = res.x - np.max(res.x)
    f = np.exp(zm)
    f /= f.sum()
    Q, _ = eval_Q_and_grad(f, P)
    return Q, f


def hessian_min_c7c(g2: float, g3: float):
    """Exact 1D Hessian eigenvalues at Unif_7 for A_{g2,g3} on C_7^c: K_hat(k, -k) for k=1,2,3."""
    # K(u, v) = A(u) A(v) A(u-v). At Unif_7, quadratic variation for mode k has multiplier
    # sum_{u,v} K(u,v) * (cos(2pi k u/7) + cos(2pi k v/7) + cos(2pi k (u-v)/7)) / 3
    # Actually K_hat(k, -k) = sum_{u,v} K(u,v) cos(2pi k (u - v)/7)? Check:
    # sum_{u,v} K(u,v) e^{-i k u + i k v} = sum_{u,v} K(u,v) cos(2pi k (u-v)/7)!
    A1 = build_A_c7c(1, g2, g3)
    # Build K(u, v) = A1[0, u] * A1[0, v] * A1[u, v]
    K = np.zeros((7, 7))
    for u in range(7):
        for v in range(7):
            K[u, v] = A1[0, u] * A1[0, v] * A1[u, v]
    dc = float(np.sum(K))
    eigs = []
    for k in [1, 2, 3]:
        val = 0.0
        for u in range(7):
            for v in range(7):
                val += K[u, v] * math.cos(2.0 * math.pi * k * (u - v) / 7.0)
        eigs.append(val)
    return dc, min(eigs), eigs


def check_c7c_pair(args):
    g2, g3, d, n_starts, seed = args
    rng = np.random.default_rng(seed)
    N = 7 ** d
    P = build_A_c7c(d, g2, g3)
    f_unif = np.full(N, 1.0 / N)
    Q_unif, _ = eval_Q_and_grad(f_unif, P)
    dc1 = (Q_unif ** (1.0 / d)) * 49.0
    if dc1 <= 0:
        return {"g2": g2, "g3": g3, "d": d, "valid_dc": False}

    best_Q = Q_unif
    best_f = f_unif.copy()

    # Structured starts: maximal IS of C_7^c (e.g. {0,1} in d=1, cyclic 4-set in d=2, <(1,2,3)> size 7 in d=3)
    starts = []
    if d == 1:
        f_is = np.zeros(7); f_is[[0, 1]] = 0.5
        starts.append(f_is)
        # Triangle {0, 2, 4}
        f_tri = np.zeros(7); f_tri[[0, 2, 4]] = 1.0 / 3.0
        starts.append(f_tri)
    elif d == 2:
        # Independent set of size 4 in (C_7^c)^2: {(0,0),(0,1),(1,0),(1,1)}
        f_is = np.zeros(49)
        for a in [0, 1]:
            for b in [0, 1]:
                f_is[a * 7 + b] = 0.25
        starts.append(f_is)
        # Also 2-coset / diagonal-like sets
        f_tri = np.zeros(49)
        for a in [0, 2, 4]:
            for b in [0, 2, 4]:
                f_tri[a * 7 + b] = 1.0 / 9.0
        starts.append(f_tri)
    elif d == 3:
        # <(1,2,3)> of size 7 is an exact IS in (C_7^c)^3! (size 8 = {0,1}^3 too!)
        f_is8 = np.zeros(343)
        for a in [0, 1]:
            for b in [0, 1]:
                for c in [0, 1]:
                    f_is8[a * 49 + b * 7 + c] = 1.0 / 8.0
        starts.append(f_is8)
        f_is7 = np.zeros(343)
        for t in range(7):
            f_is7[(t % 7) * 49 + ((2 * t) % 7) * 7 + ((3 * t) % 7)] = 1.0 / 7.0
        starts.append(f_is7)

    for _ in range(n_starts):
        mode = int(rng.integers(0, 3))
        if mode == 0:
            starts.append(rng.dirichlet(np.ones(N) * rng.choice([0.1, 0.5, 2.0])))
        elif mode == 1:
            k = int(rng.integers(2, max(3, N // 2)))
            idx = rng.choice(N, size=k, replace=False)
            f0 = np.zeros(N); f0[idx] = rng.dirichlet(np.ones(k))
            starts.append(f0)
        else:
            starts.append(project_simplex(f_unif + rng.normal(0, 0.5 / N, size=N)))

    for f0 in starts:
        q1, f1 = optimize_mpgd(f0, P, steps=800 if N <= 49 else 400)
        if q1 < best_Q - 1e-14:
            best_Q, best_f = q1, f1
        q2, f2 = optimize_lbfgs(f0, P, maxiter=400 if N <= 49 else 200)
        if q2 < best_Q - 1e-14:
            best_Q, best_f = q2, f2

    bound = 7.0 / math.sqrt(dc1)
    return {
        "g2": g2, "g3": g3, "d": d, "valid_dc": True,
        "dc1": dc1, "implied_Phi_C7c": bound,
        "Q_min": best_Q, "Q_unif": Q_unif, "ratio": best_Q / Q_unif,
        "undercut": (best_Q < Q_unif - 1e-10),
        "supp": int(np.sum(best_f > 1e-6)),
    }


def is_indep_cn(pts, n):
    d = len(pts[0])
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            ok = False
            for k in range(d):
                diff = abs(pts[i][k] - pts[j][k]) % n
                if min(diff, n - diff) >= 2:
                    ok = True
                    break
            if not ok:
                return False
    return True


def find_maximal_indep_sets():
    sets = {}
    # C_5^2 size 5
    pts5 = [(x, (2 * x) % 5) for x in range(5)]
    assert is_indep_cn(pts5, 5)
    sets["C5_d2_5"] = (5, 2, pts5)

    # C_7^2 size 10
    pts10 = [(int((7 * k) // 10) % 7, int((21 * k) // 10) % 7) for k in range(10)]
    assert len(set(pts10)) == 10 and is_indep_cn(pts10, 7)
    sets["C7_d2_10"] = (7, 2, pts10)

    # C_7^3 size 33 (exact Lean-verified witness33 from AlphaC7Cube.lean)
    pts33 = [
        (0, 1, 1), (0, 4, 2), (0, 4, 4), (0, 6, 0), (0, 6, 5),
        (1, 1, 4), (1, 1, 6), (1, 3, 0), (1, 6, 3), (2, 1, 2),
        (2, 3, 3), (2, 3, 5), (2, 5, 6), (2, 6, 1), (3, 0, 4),
        (3, 0, 6), (3, 2, 0), (3, 4, 1), (3, 5, 4), (4, 0, 2),
        (4, 2, 5), (4, 3, 3), (4, 4, 6), (5, 0, 5), (5, 1, 0),
        (5, 3, 1), (5, 5, 2), (5, 5, 4), (5, 6, 0), (6, 0, 3),
        (6, 2, 3), (6, 2, 5), (6, 4, 6),
    ]
    assert len(set(pts33)) == 33 and is_indep_cn(pts33, 7)
    sets["C7_d3_33"] = (7, 3, pts33)

    # Also include #99's exact 343-point 3D linear code in C_7^5!
    pts343 = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                d4 = (2 * a - b + 3 * c) % 7
                d5 = (a + 2 * b - 3 * c) % 7
                pts343.append((a, b, c, d4, d5))
    assert len(set(pts343)) == 343 and is_indep_cn(pts343, 7)
    sets["C7_d5_343_lin"] = (7, 5, pts343)

    # C_7^4 size 108: search cyclic floor(7*k*w/108) mod 7 (known Polak/Baumert cyclic 108 exists!)
    pts108 = None
    # Check standard cyclic multipliers w = (1, w2, w3, w4) mod 108
    # First screen single-generator differences t in 1..54 so min_j dist_7(floor(7*t*w_j/108)) >= 2
    # Actually exact continuous check: max_j |t * w_j / 108|_1 >= 2/7 guarantees floor independence!
    valid_w = []
    # For fast exact 108 search, test (1, a, b, c) with 2 <= a < b < c <= 54 using vectorized check
    ts = np.arange(1, 55, dtype=np.int64)
    # Precompute for each w in 1..53 the boolean mask of t where |t*w mod 108| in [31, 77] (since 31/108 = 0.2870 > 2/7 = 0.28571!)
    masks = {}
    for w in range(1, 54):
        r = (ts * w) % 108
        r = np.minimum(r, 108 - r)
        # Exact continuous threshold: r * 7 >= 2 * 108 = 216 => r >= 31!
        masks[w] = (r >= 31)
    # Must cover all ts (1..54) with w1=1 and 3 other multipliers!
    m1 = masks[1]
    uncov1 = np.where(~m1)[0]
    ws = list(range(2, 54))
    for i, a in enumerate(ws):
        ma = m1 | masks[a]
        rem_a = ~ma
        if not np.any(rem_a):
            continue
        for j in range(i + 1, len(ws)):
            b = ws[j]
            mab = ma | masks[b]
            rem_ab = ~mab
            for k in range(j + 1, len(ws)):
                c = ws[k]
                if np.all(mab | masks[c]):
                    cand = [(int((7 * t) // 108) % 7, int((7 * t * a) // 108) % 7,
                             int((7 * t * b) // 108) % 7, int((7 * t * c) // 108) % 7)
                            for t in range(108)]
                    if len(set(cand)) == 108 and is_indep_cn(cand, 7):
                        pts108 = cand
                        log_msg(f"  Found exact cyclic 108-set in C_7^4 with weights (1, {a}, {b}, {c})!")
                        break
            if pts108 is not None:
                break
        if pts108 is not None:
            break
    if pts108 is not None:
        sets["C7_d4_108"] = (7, 4, pts108)
    else:
        log_msg("  Note: no pure continuous-margin cyclic 108-set found in 1..53; checking discrete floor cyclic...")
        # Fallback: direct discrete floor check on top candidates or Polak 108
        # Build 10 x 10 = 100 baseline if needed, or search with r >= 30 (since floor can snap!)
        masks30 = {}
        for w in range(1, 54):
            r = (ts * w) % 108
            r = np.minimum(r, 108 - r)
            masks30[w] = (r >= 30)
        m1 = masks30[1]
        for i, a in enumerate(ws):
            ma = m1 | masks30[a]
            for j in range(i + 1, len(ws)):
                b = ws[j]
                mab = ma | masks30[b]
                for k in range(j + 1, len(ws)):
                    c = ws[k]
                    if np.all(mab | masks30[c]):
                        cand = [(int((7 * t) // 108) % 7, int((7 * t * a) // 108) % 7,
                                 int((7 * t * b) // 108) % 7, int((7 * t * c) // 108) % 7)
                                for t in range(108)]
                        if len(set(cand)) == 108 and is_indep_cn(cand, 7):
                            pts108 = cand
                            log_msg(f"  Found exact floor-snapped cyclic 108-set in C_7^4 with (1, {a}, {b}, {c})!")
                            break
                if pts108 is not None:
                    break
            if pts108 is not None:
                break
        if pts108 is not None:
            sets["C7_d4_108"] = (7, 4, pts108)
    return sets


def compute_krein_spectrum(n: int, d: int, pts: list, gamma: float):
    """
    Exact Krein boson/fermion spectra of tilde{rho}_I(gamma) for independent set I:
      A_gamma = I + gamma * A(C_n) = E_gamma - O_gamma
      |A_gamma| = E_gamma + O_gamma  (1D circulant PSD matrix with eigenvalues |1 + 2*gamma*cos(2pi k/n)|)
      G_{I,--}(gamma) = (1 / (2|I|)) * (|A_gamma|^{otimes d}|_{I x I} - I_{|I|})
      G_{I,++}(gamma) = G_{I,--}(gamma) + (1 / |I|) * I_{|I|}
    Verify A_gamma^{otimes d}|_{I x I} == I_{|I|} and check flatness/entropy of spec(rho_{I,--}).
    """
    M = len(pts)
    ks = np.arange(n)
    eigs_A = 1.0 + 2.0 * gamma * np.cos(2.0 * math.pi * ks / n)
    abs_eigs = np.abs(eigs_A)
    # 1D real-space kernel of |A_gamma|
    abs_A1 = np.real(np.fft.ifft(abs_eigs))
    A1 = np.real(np.fft.ifft(eigs_A))

    pts_arr = np.array(pts, dtype=np.int64)  # (M, d)
    # Pairwise differences mod n: shape (M, M, d)
    diffs = (pts_arr[:, None, :] - pts_arr[None, :, :]) % n
    # Product across coordinates
    K_abs = np.prod(abs_A1[diffs], axis=2)
    K_signed = np.prod(A1[diffs], axis=2)

    err_indep = float(np.max(np.abs(K_signed - np.eye(M))))
    assert err_indep < 1e-12, f"Not independent! err={err_indep}"

    G_minus = (K_abs - np.eye(M)) / (2.0 * M)
    G_plus = (K_abs + np.eye(M)) / (2.0 * M)
    evals_minus = np.sort(np.linalg.eigvalsh(G_minus))[::-1]
    evals_plus = np.sort(np.linalg.eigvalsh(G_plus))[::-1]
    err_shift = float(np.max(np.abs((evals_plus - evals_minus) - 1.0 / M)))
    assert err_shift < 1e-12

    tr_minus = float(np.sum(evals_minus))
    nz = evals_minus[evals_minus > 1e-10]
    p_norm = nz / np.sum(nz) if len(nz) > 0 else np.array([1.0])
    s1_norm = float(-np.sum(p_norm * np.log(p_norm)))
    s2_norm = float(-np.log(np.sum(p_norm ** 2)))
    flatness_gap = float(np.max(evals_minus) - np.min(nz)) if len(nz) > 0 else 0.0
    cv = float(np.std(nz) / np.mean(nz)) if len(nz) > 0 else 0.0

    # Also verify supertrace Tr(tilde{rho}^3) = sum(evals_plus^3) - sum(evals_minus^3) == 1/M^2?
    # Wait: (mu + 1/M)^3 - mu^3 = 3 mu^2 / M + 3 mu / M^2 + 1/M^3 != 1/M^2!
    # CHECK: tilde{rho}^2 = (1/M) tilde{rho} => tilde{rho}^3 = (1/M^2) tilde{rho},
    # and Tr(tilde{rho}) = Tr(rho_++) - Tr(rho_--) = M*(1/M) = 1 => Tr(tilde{rho}^3) = 1/M^2!
    # Note: tilde{rho} is NOT block-diagonal; its eigenvalues are {1/M (mult M), 0}, NOT evals_plus and -evals_minus!
    # Check directly: Tr(rho_++^3 - rho_--^3) != 1/M^2 because off-diagonal rho_{+-} mixes them!
    return {
        "n": n, "d": d, "M": M, "gamma": gamma, "alpha": gamma ** 2,
        "err_indep": err_indep, "err_shift": err_shift,
        "tr_rho_minus": tr_minus,
        "rank_rho_minus": int(len(nz)),
        "eval_minus_max": float(evals_minus[0]),
        "eval_minus_min_nz": float(nz[-1]) if len(nz) > 0 else 0.0,
        "eval_minus_mean_nz": float(np.mean(nz)) if len(nz) > 0 else 0.0,
        "eval_minus_cv": cv,
        "flatness_gap": flatness_gap,
        "S1_minus_norm": s1_norm,
        "S2_minus_norm": s2_norm,
        "top5_evals_minus": [round(float(x), 8) for x in evals_minus[:5]],
        "bot5_evals_minus": [round(float(x), 8) for x in evals_minus[-5:]],
    }


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    if os.path.exists(LOG_PATH):
        os.remove(LOG_PATH)

    log_msg("=== EXP U1 PHASE 3 & 4 LAUNCH ===")
    results = {"phase3_c7c": {}, "phase4_krein": {}}

    # --- PHASE 3: Opposite-sign W32.3 check on C_7^c ---
    log_msg("--- Phase 3: Scanning (gamma2 > 0, gamma3 < 0) Hessian-stable region on C_7^c ---")
    feasible_grid = []
    for g2 in np.linspace(0.3, 1.8, 31):
        for g3 in np.linspace(-1.5, 0.5, 41):
            dc, hmin, eigs = hessian_min_c7c(float(g2), float(g3))
            if hmin >= -1e-9 and dc > 4.0:
                phi = 7.0 / math.sqrt(dc)
                feasible_grid.append((phi, float(g2), float(g3), dc, hmin))
    feasible_grid.sort()
    log_msg(f"  Found {len(feasible_grid)} Hessian-stable (g2, g3) points on C_7^c; top 10 lowest implied Phi(C_7^c):")
    for row in feasible_grid[:10]:
        log_msg(f"    Phi={row[0]:.6f} (W32.3 window ({LOVASZ_C7C:.4f}, {SQRT5:.4f}]) | g2={row[1]:.3f}, g3={row[2]:.3f}, dc={row[3]:.4f}, hmin={row[4]:.4f}")

    # Test top candidates globally on d=1 and d=2 (and d=3 for survivors!)
    test_pairs = []
    # Pick diverse points across Phi in [1.95, 2.35], including opposite-sign g2>0, g3<0
    for target_phi in [2.00, 2.08, 2.11, 2.13, 2.16, 2.20, 2.236, 2.30]:
        cands = [r for r in feasible_grid if abs(r[0] - target_phi) < 0.04 and r[2] < 0]
        if cands:
            cands.sort(key=lambda r: abs(r[0] - target_phi))
            test_pairs.append((cands[0][1], cands[0][2]))
    # Deduplicate
    test_pairs = list(dict.fromkeys(test_pairs))
    log_msg(f"  Adversarial global simplex optimization on {len(test_pairs)} opposite-sign (g2, g3) pairs for (C_7^c)^1 and (C_7^c)^2...")

    c7c_d1 = []
    c7c_d2 = []
    with ProcessPoolExecutor(max_workers=12) as ex:
        futs1 = [ex.submit(check_c7c_pair, (g2, g3, 1, 60, 1000 + i)) for i, (g2, g3) in enumerate(test_pairs)]
        for fut in as_completed(futs1):
            c7c_d1.append(fut.result())
        futs2 = [ex.submit(check_c7c_pair, (g2, g3, 2, 40, 2000 + i)) for i, (g2, g3) in enumerate(test_pairs)]
        for fut in as_completed(futs2):
            c7c_d2.append(fut.result())

    c7c_d1.sort(key=lambda r: r.get("implied_Phi_C7c", 99))
    c7c_d2.sort(key=lambda r: r.get("implied_Phi_C7c", 99))
    for r in c7c_d1:
        log_msg(f"  (C_7^c)^1 (g2={r['g2']:.3f}, g3={r['g3']:.3f}) Phi={r['implied_Phi_C7c']:.6f} | ratio={r['ratio']:.10f} | undercut={r['undercut']} | supp={r['supp']}")
    for r in c7c_d2:
        log_msg(f"  (C_7^c)^2 (g2={r['g2']:.3f}, g3={r['g3']:.3f}) Phi={r['implied_Phi_C7c']:.6f} | ratio={r['ratio']:.10f} | undercut={r['undercut']} | supp={r['supp']}")

    results["phase3_c7c"]["d1"] = c7c_d1
    results["phase3_c7c"]["d2"] = c7c_d2

    # --- PHASE 4: Exact Krein Fermionic Spectrum ---
    log_msg("--- Phase 4: Exact Krein Fermionic Spectrum spec(rho_{I,--}(gamma)) ---")
    isets = find_maximal_indep_sets()
    krein_out = {}
    for name, (n, d, pts) in isets.items():
        krein_out[name] = []
        gammas = [math.sqrt(2.0 / 3.0), 0.85] if n == 5 else [math.sqrt(0.57529106), math.sqrt(0.60), math.sqrt(0.6234898)]
        for gam in gammas:
            info = compute_krein_spectrum(n, d, pts, gam)
            krein_out[name].append(info)
            log_msg(
                f"  Krein {name} (M={info['M']}) gamma={gam:.5f} (alpha={gam**2:.5f}): "
                f"rank(--)={info['rank_rho_minus']}/{info['M']}, tr(--)={info['tr_rho_minus']:.6f}, "
                f"max={info['eval_minus_max']:.6f}, min_nz={info['eval_minus_min_nz']:.6f}, "
                f"CV={info['eval_minus_cv']:.6f}, flatness_gap={info['flatness_gap']:.6e}"
            )
    results["phase4_krein"] = krein_out

    out_json = os.path.join(OUT_DIR, "exp_u1_phase34_results.json")
    with open(out_json, "w") as fp:
        json.dump(results, fp, indent=2)
    log_msg(f"=== EXP U1 PHASE 3 & 4 COMPLETE -> {out_json} ===")


if __name__ == "__main__":
    main()
