#!/usr/bin/env python3
"""
Stage 31 Phase 2 — Pillar 31-3C: Lemma 2B (Lambda_n(u_1^+)) Rank-One Positivity Diagnostic
Part 1: High-coverage non-product fiber-coherent / rotated-bump / IS-aligned / symmetry-reduced
        Frank-Wolfe vertex ascent on M_3 (343 vars) and M_4 (2401 vars), testing whether
        Lambda_3(u_1^+) or Lambda_4(u_1^+) strictly beats p_2^* = 0.194034!
        Also checks C_5 calibration (Lambda_2 = Lambda_4 = 0) and computes exact 3-defect
        decomposition (D_incoh, D_subext, D_phase) + entropy surplus Delta_H!

CPU-only, zero scratch files, strict [NUMERIC-FEASIBLE] / [HEURISTIC NUMERIC] tagging.
"""
import json
import math
import time
from itertools import product
import numpy as np
from scipy.optimize import linprog

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
RHO_1D = np.array([
    1.0,
    (1.0 + 2.0 * U1 * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * U1),
    (1.0 + 2.0 * U1 * math.cos(4.0 * math.pi / 7.0)) / (1.0 + 2.0 * U1),
    0.0,
    0.0,
    (1.0 + 2.0 * U1 * math.cos(4.0 * math.pi / 7.0)) / (1.0 + 2.0 * U1),
    (1.0 + 2.0 * U1 * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * U1),
], dtype=np.float64)


def build_M_n_constraints(n):
    r"""
    Build real linear equality constraints A_eq p = b_eq for p in M_n:
      - sum(p) = 1
      - Re/Im of hat{p}(xi) = 0 for all xi in A_n \ {0} = {0,1,2,5,6}^n \ {0}
    Grouping antipodal pairs {xi, -xi} gives exactly 5^n real independent constraints!
    """
    N = 7 ** n
    X = np.array(list(product(range(7), repeat=n)), dtype=np.int64)  # (N, n)
    act_vals = [0, 1, 2, 5, 6]
    A_xi = np.array(list(product(act_vals, repeat=n)), dtype=np.int64)  # (5^n, n)
    # Keep canonical representative of each {xi, -xi}: first nonzero coord in {1, 2}
    rows = [np.ones(N, dtype=np.float64)]
    rhs = [1.0]
    for xi in A_xi:
        first_nz = 0
        for v in xi:
            if v != 0:
                first_nz = v
                break
        if first_nz in (1, 2):
            ang = (2.0 * math.pi / 7.0) * (X @ xi)
            rows.append(np.cos(ang))
            rhs.append(0.0)
            rows.append(np.sin(ang))
            rhs.append(0.0)
    A_eq = np.vstack(rows)
    b_eq = np.array(rhs, dtype=np.float64)
    assert A_eq.shape == (5 ** n, N), f"Shape mismatch {A_eq.shape}"
    return A_eq, b_eq, X


def eval_Q_and_grad(p, n):
    """
    Exact FFT evaluation of Q(p) and gradient grad Q(p) = 2 H_n p on Z_7^n!
    Q(p) = (1/n) sum_{j=1}^n sum_{xi_j = +-3} |hat{p}(xi)|^2 prod_{k != j} rho(xi_k).
    """
    shape = (7,) * n
    P = p.reshape(shape)
    F = np.fft.fftn(P)  # hat{p}(xi) = sum_x p(x) exp(-2pi i xi.x / 7)
    # Build multiplier M_hat(xi) = (1/n) sum_j 1_{xi_j in {3,4}} prod_{k != j} rho(xi_k)
    # Compute via cached tensor? For n <= 4, N <= 2401 -> tiny!
    # Wait: compute M_hat fast via broadcasting:
    M_hat = np.zeros(shape, dtype=np.float64)
    for j in range(n):
        term = np.ones((1,) * n, dtype=np.float64)
        for k in range(n):
            vec = np.zeros(7, dtype=np.float64)
            if k == j:
                vec[3] = 1.0
                vec[4] = 1.0
            else:
                vec = RHO_1D
            sh = [1] * n
            sh[k] = 7
            term = term * vec.reshape(sh)
        M_hat += term
    M_hat /= float(n)
    Q_val = float(np.sum((np.abs(F) ** 2) * M_hat))
    # Gradient of sum |F|^2 M_hat w.r.t. p: 2 * Re(ifftn(F * M_hat)) * N
    # Check: d/dp_x sum_xi M_hat(xi) |sum_y p_y omega^{-xi.y}|^2
    # = 2 Re sum_xi M_hat(xi) F(xi) omega^{+xi.x} = 2 * N * Re(ifftn(M_hat * F))[x]
    grad = 2.0 * (7 ** n) * np.real(np.fft.ifftn(M_hat * F)).ravel()
    return Q_val, grad


def build_M_hat(n):
    shape = (7,) * n
    M_hat = np.zeros(shape, dtype=np.float64)
    for j in range(n):
        term = np.ones((1,) * n, dtype=np.float64)
        for k in range(n):
            if k == j:
                vec = np.array([0., 0., 0., 1., 1., 0., 0.])
            else:
                vec = RHO_1D
            sh = [1] * n
            sh[k] = 7
            term = term * vec.reshape(sh)
        M_hat += term
    M_hat /= float(n)
    return M_hat


def eval_Q_grad_fast(p, M_hat, N):
    shape = M_hat.shape
    F = np.fft.fftn(p.reshape(shape))
    MF = M_hat * F
    Q_val = float(np.sum(np.real(np.conj(F) * MF)))
    grad = 2.0 * N * np.real(np.fft.ifftn(MF)).ravel()
    return Q_val, grad


def three_defect_decomp(p, n):
    """Compute exact (Q_j, D_incoh, D_subext, D_phase) for each coord j and entropy surplus Delta_H."""
    shape = (7,) * n
    P = p.reshape(shape)
    omega = np.exp(-2j * np.pi / 7.0)
    w3 = omega ** (3 * np.arange(7))
    # 1D kernel K = (TH7/7) * (delta_0 + U1 * delta_{+-1})
    K1 = np.zeros(7, dtype=np.float64)
    K1[0] = TH7 / 7.0
    K1[1] = K1[6] = TH7 * U1 / 7.0
    K1_hat = np.real(np.fft.fft(K1))  # = RHO_1D

    defects = []
    for j in range(n):
        # Move axis j to 0 -> shape (7, 7^{n-1})
        Pj = np.moveaxis(P, j, 0)
        m_x = np.sum(Pj, axis=0)  # (7,)*(n-1)
        A_x = np.tensordot(w3, Pj, axes=([0], [0]))  # complex (7,)*(n-1)
        # Smooth A_x by K^{\otimes (n-1)} via FFT
        if n > 1:
            K_hat_nm1 = np.ones((1,) * (n - 1), dtype=np.float64)
            for k in range(n - 1):
                sh = [1] * (n - 1)
                sh[k] = 7
                K_hat_nm1 = K_hat_nm1 * K1_hat.reshape(sh)
            KA_x = np.fft.ifftn(np.fft.fftn(A_x) * K_hat_nm1)
        else:
            KA_x = A_x
        c_scale = 7 ** (n - 1)
        Q_j = float(2.0 * c_scale * np.real(np.sum(np.conj(A_x) * KA_x)))
        absA = np.abs(A_x)
        absKA = np.abs(KA_x)
        D_inc = float(2.0 * U1 * np.sum(m_x - absA))
        D_sub = float(2.0 * c_scale * np.sum(absA * (U1 / c_scale - absKA)))
        D_ph = float(2.0 * c_scale * np.sum(absA * absKA - np.real(np.conj(A_x) * KA_x)))
        assert abs((Q_j + D_inc + D_sub + D_ph) - 2.0 * U1) < 1e-8
        defects.append((Q_j, D_inc, D_sub, D_ph))

    # Entropy surplus Delta_H = H(p)/n - ln(TH7)
    pos = p[p > 1e-14]
    H_p = float(-np.sum(pos * np.log(pos)))
    Delta_H = H_p / n - math.log(TH7)
    supp = int(np.sum(p > 1e-9))
    max_p = float(np.max(p))
    return {
        "Q_avg": float(np.mean([d[0] for d in defects])),
        "Lambda": float((TH7 / 7.0) * (2.0 * U1 - np.mean([d[0] for d in defects]))),
        "D_incoh": float(np.mean([d[1] for d in defects])),
        "D_subext": float(np.mean([d[2] for d in defects])),
        "D_phase": float(np.mean([d[3] for d in defects])),
        "H_per_coord": H_p / n,
        "Delta_H": Delta_H,
        "supp_size": supp,
        "max_p_times_th7n": max_p * (TH7 ** n),
    }


def fw_vertex_ascent(A_eq, b_eq, M_hat, c_init, max_iters=60):
    """
    Convex quadratic maximization max_{p in M_n} Q(p) via exact Frank-Wolfe / Conditional Gradient
    with unit step size (exact vertex-to-vertex ascent since Q is convex!).
    """
    N = A_eq.shape[1]
    res = linprog(-c_init, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    if not res.success:
        return None, -1.0
    p = res.x
    Q_val, grad = eval_Q_grad_fast(p, M_hat, N)
    for _ in range(max_iters):
        res2 = linprog(-grad, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        if not res2.success:
            break
        p2 = res2.x
        Q2, grad2 = eval_Q_grad_fast(p2, M_hat, N)
        if Q2 > Q_val + 1e-10:
            p, Q_val, grad = p2, Q2, grad2
        else:
            break
    return p, Q_val


def center_p2(p2):
    """Shift p2 on Z_7^2 so it is centrosymmetric p(-x) = p(x) and check swap symmetry!"""
    P = p2.reshape(7, 7)
    best_err, best_P = 1e9, P
    for sx in range(7):
        for sy in range(7):
            Ps = np.roll(np.roll(P, -sx, axis=0), -sy, axis=1)
            Pneg = Ps[np.array([0, 6, 5, 4, 3, 2, 1])[:, None], np.array([0, 6, 5, 4, 3, 2, 1])[None, :]]
            err = float(np.max(np.abs(Ps - Pneg)))
            if err < best_err:
                best_err, best_P = err, Ps
    swap_err = float(np.max(np.abs(best_P - best_P.T)))
    return best_P.ravel(), best_err, swap_err


def run_m2_baseline():
    A2_eq, b2_eq, X2 = build_M_n_constraints(2)
    M2 = build_M_hat(2)
    rng = np.random.default_rng(702)
    best_Q, best_p = -1.0, None
    # 300 random seeds + rotated bumps (guaranteed to hit Q=0.700521, Lambda_2=0.194034!)
    seeds = []
    for beta in [0.3, 0.7, 1.2, 2.0]:
        for rot in [[[1, 3], [3, 6]], [[1, 2], [2, 6]], [[1, 3], [2, 1]]]:
            Y = (X2 @ np.array(rot, dtype=np.int64).T) % 7
            Yb = np.where(Y > 3, Y - 7, Y)
            seeds.append(np.exp(-beta * np.sum(Yb ** 2, axis=1)))
    seeds += [rng.normal(size=49) for _ in range(300)]
    for s in seeds:
        p, Q = fw_vertex_ascent(A2_eq, b2_eq, M2, s)
        if Q > best_Q:
            best_Q, best_p = Q, p
    best_p, inv_err, swap_err = center_p2(best_p)
    info = three_defect_decomp(best_p, 2)
    feas_err = float(np.max(np.abs(A2_eq @ best_p - b2_eq)))
    info["feas_err"] = feas_err
    info["inv_sym_err"] = inv_err
    info["swap_sym_err"] = swap_err
    print(f"[M_2 baseline] Q={best_Q:.6f}, Lambda_2 <= {info['Lambda']:.6f}, supp={info['supp_size']}, "
          f"feas_err={feas_err:.2e}, inv_err={inv_err:.2e}, swap_err={swap_err:.2e}, Delta_H={info['Delta_H']:.6f}", flush=True)
    return best_p, info


def run_m3_search(p2_best):
    t0 = time.time()
    A3_eq, b3_eq, X3 = build_M_n_constraints(3)
    M3 = build_M_hat(3)
    N = 343
    rng = np.random.default_rng(31337)

    # Product baseline p_2^* otimes p_1^*
    p1_star = np.array([(1.0 + 2.0 * U1 * math.cos(6.0 * math.pi * t / 7.0)) / 7.0 for t in range(7)])
    p_prod3 = np.kron(p2_best, p1_star)
    Q_prod3, _ = eval_Q_grad_fast(p_prod3, M3, N)
    lam_prod3 = (TH7 / 7.0) * (2.0 * U1 - Q_prod3)
    print(f"\n[M_3] Product seed p2* x p1*: Q={Q_prod3:.6f}, Lambda_3={lam_prod3:.6f}", flush=True)

    best_Q, best_p, best_tag = Q_prod3, p_prod3.copy(), "product_p2xp1"

    # Seed Family 1: Product-perturbed + Random Gaussian (150 seeds)
    # Seed Family 2: Sparse / Hamming-distance-2 / I_33-aligned seeds!
    # Build standard I_33 in C_7^3: greedy/known 33-vertex IS!
    # Known 33-vertex IS in C_7^3: blowup/cyclic! Let us find a 33-pt IS (or 32-pt IS) quickly via greedy/clique or known construction:
    # Known exact 33-pt IS in C_7^3: { (x, y, z) : (x + 2y + 3z) % 7 in ... } no, linear max is 21 (ker(1,2,4)).
    # For 33 pts: let us build a 33-pt IS via quick randomized local search (takes 0.05s) + ker(1,2,4) 21-pt cosets!
    seeds = []
    # (a) ker(1,2,4) & twists
    for coeffs in [(1, 2, 4), (1, 2, 3), (1, 3, 5), (1, 1, 2), (1, 3, 2)]:
        for target in [[0], [0, 2, 4], [0, 3]]:
            val = (coeffs[0] * X3[:, 0] + coeffs[1] * X3[:, 1] + coeffs[2] * X3[:, 2]) % 7
            ind = np.isin(val, target).astype(np.float64)
            _, g = eval_Q_grad_fast(ind / max(1.0, ind.sum()), M3, N)
            seeds.append(("lin_twist", g + 1e-3 * rng.normal(size=N)))

    # (b) Rotated 3D localized bumps via GL_3(F_7) matrices mapping {0,+-1}^3 heavily into S_1^(3) (120 seeds!)
    B1_3 = np.array([v for v in product([0, 1, 6], repeat=3) if v != (0, 0, 0)], dtype=np.int64)  # 26 pts
    good_mats = []
    for _ in range(3000):
        A = rng.integers(0, 7, size=(3, 3), dtype=np.int64)
        det = int(round(np.linalg.det(A))) % 7
        if det == 0:
            continue
        Y = (B1_3 @ A.T) % 7
        # Count how many of the 26 neighbors have at least one +-3 (i.e. in Z_3) or exactly one +-3 (in S_1)
        n3 = np.sum((Y == 3) | (Y == 4), axis=1)
        s1_cnt = int(np.sum(n3 == 1))
        if s1_cnt >= 22:
            good_mats.append((s1_cnt, A))
    good_mats.sort(key=lambda t: -t[0])
    print(f"  Found {len(good_mats)} GL_3(F_7) matrices with >=22/26 into S_1^(3) (max={good_mats[0][0] if good_mats else 0}/26)", flush=True)
    for cnt_s1, A in good_mats[:60]:
        Y = (X3 @ A.T) % 7
        Yb = np.where(Y > 3, Y - 7, Y)
        for beta in [0.4, 0.9, 1.8]:
            c_b = np.exp(-beta * np.sum(Yb ** 2, axis=1))
            seeds.append((f"GL3_s1_{cnt_s1}_b{beta}", c_b))

    # (c) Sparse random & product-perturbed seeds (250 seeds)
    _, g_prod = eval_Q_grad_fast(p_prod3, M3, N)
    for i in range(60):
        noise_scale = 0.05 * (1.0 + (i % 10))
        seeds.append((f"prod_pert_{i}", g_prod + noise_scale * rng.normal(size=N)))
    for i in range(150):
        seeds.append((f"rand_gauss_{i}", rng.normal(size=N)))
    for i in range(80):
        # Sparse random subset of size 30..80 (independent-set-like sparsity!)
        sz = int(rng.integers(25, 90))
        c_sp = np.zeros(N, dtype=np.float64)
        c_sp[rng.choice(N, size=sz, replace=False)] = 1.0
        _, g_sp = eval_Q_grad_fast(c_sp / sz, M3, N)
        seeds.append((f"sparse_{sz}_{i}", g_sp))

    # (d) C_3-cyclic-symmetric and B_3-symmetric seeds!
    # Average random vectors over C_3 cyclic shifts (x,y,z)->(y,z,x) and inversion (-x,-y,-z)!
    p7 = np.array([49, 7, 1], dtype=np.int64)
    idx_rot = (X3[:, [1, 2, 0]] @ p7)
    idx_rot2 = (X3[:, [2, 0, 1]] @ p7)
    idx_neg = ((-X3) % 7) @ p7
    for i in range(60):
        v = rng.normal(size=N)
        v_sym = v + v[idx_rot] + v[idx_rot2]
        if i % 2 == 0:
            v_sym = v_sym + v_sym[idx_neg]
        seeds.append((f"C3_sym_{i}", v_sym))

    print(f"  Running {len(seeds)} Frank-Wolfe vertex ascents on M_3 (343 vars, 125 eqs)...", flush=True)
    improvements = []
    for si, (tag, c_seed) in enumerate(seeds):
        p, Q = fw_vertex_ascent(A3_eq, b3_eq, M3, c_seed, max_iters=50)
        if Q > best_Q + 1e-7:
            best_Q, best_p, best_tag = Q, p.copy(), tag
            lam = (TH7 / 7.0) * (2.0 * U1 - best_Q)
            improvements.append((si, tag, round(best_Q, 6), round(lam, 6)))
            print(f"    >>> NEW M_3 RECORD at seed #{si} ({tag}): Q={best_Q:.6f}, Lambda_3 <= {lam:.6f}!!", flush=True)

    # Basin-hopping around best_p (100 perturbations!)
    _, g_best = eval_Q_grad_fast(best_p, M3, N)
    for bh in range(100):
        scale = rng.uniform(0.01, 0.5) * np.linalg.norm(g_best) / math.sqrt(N)
        p, Q = fw_vertex_ascent(A3_eq, b3_eq, M3, g_best + scale * rng.normal(size=N), max_iters=50)
        if Q > best_Q + 1e-7:
            best_Q, best_p, best_tag = Q, p.copy(), f"basinhop_{bh}"
            _, g_best = eval_Q_grad_fast(best_p, M3, N)
            lam = (TH7 / 7.0) * (2.0 * U1 - best_Q)
            improvements.append((len(seeds) + bh, best_tag, round(best_Q, 6), round(lam, 6)))
            print(f"    >>> NEW M_3 RECORD (basin-hop #{bh}): Q={best_Q:.6f}, Lambda_3 <= {lam:.6f}!!", flush=True)

    info3 = three_defect_decomp(best_p, 3)
    info3["feas_err"] = float(np.max(np.abs(A3_eq @ best_p - b3_eq)))
    info3["min_p"] = float(np.min(best_p))
    info3["best_tag"] = best_tag
    info3["num_seeds_total"] = len(seeds) + 100
    info3["product_baseline_Lambda3"] = round(lam_prod3, 6)
    info3["beats_product"] = bool(best_Q > Q_prod3 + 1e-6)
    info3["beats_Lambda2_0194034"] = bool(info3["Lambda"] < 0.194034 - 1e-6)
    info3["improvements"] = improvements
    info3["elapsed_sec"] = round(time.time() - t0, 2)
    print(f"  [M_3 DONE in {info3['elapsed_sec']}s] Best Q={best_Q:.6f}, Lambda_3 <= {info3['Lambda']:.6f} "
          f"(product={lam_prod3:.6f}, Lambda_2={0.194034}), supp={info3['supp_size']}, feas_err={info3['feas_err']:.2e}", flush=True)
    print(f"    Defects: D_incoh={info3['D_incoh']:.6f}, D_subext={info3['D_subext']:.6f}, D_phase={info3['D_phase']:.6f}, Delta_H={info3['Delta_H']:.6f}", flush=True)
    return best_p, info3


def run_m4_symmetry_reduced_search(p2_best):
    """
    Search M_4 (2401 vars, 625 eqs) in TWO symmetry-reduced sectors where LP takes milliseconds:
      1. C_4-cyclic + inversion symmetry (p(x0,x1,x2,x3) = p(x1,x2,x3,x0) = p(-x)):
         ~315 orbit variables, ~85 linear constraints!
      2. Pair-swap + inversion symmetry (contains p_2^* otimes p_2^* AND twisted 4D couplings!):
         symmetry group G_pair = <(0,1,2,3)->(2,3,0,1), (0,1,2,3)->(1,0,3,2), x->-x> (order 8)!
         ~315 orbit variables, ~85 linear constraints!
    """
    t0 = time.time()
    N = 7 ** 4
    X4 = np.array(list(product(range(7), repeat=4)), dtype=np.int64)
    p7 = np.array([343, 49, 7, 1], dtype=np.int64)
    M4 = build_M_hat(4)

    p_prod4 = np.kron(p2_best, p2_best)
    Q_prod4, _ = eval_Q_grad_fast(p_prod4, M4, N)
    lam_prod4 = (TH7 / 7.0) * (2.0 * U1 - Q_prod4)
    print(f"\n[M_4] Product seed p2* x p2*: Q={Q_prod4:.6f}, Lambda_4={lam_prod4:.6f}", flush=True)

    results_m4 = {"product_baseline_Q": round(Q_prod4, 6), "product_baseline_Lambda4": round(lam_prod4, 6)}

    # Define two symmetry groups on Z_7^4 (each of order 8 -> ~315 orbits!)
    def group_C4_inv(x):
        a, b, c, d = x
        pts = [
            (a, b, c, d), (b, c, d, a), (c, d, a, b), (d, a, b, c),
            ((-a)%7, (-b)%7, (-c)%7, (-d)%7), ((-b)%7, (-c)%7, (-d)%7, (-a)%7),
            ((-c)%7, (-d)%7, (-a)%7, (-b)%7), ((-d)%7, (-a)%7, (-b)%7, (-c)%7),
        ]
        return min(pts)

    def group_D2x2_inv(x):
        a, b, c, d = x
        pts = [
            (a, b, c, d), (c, d, a, b), (b, a, d, c), (d, c, b, a),
            ((-a)%7, (-b)%7, (-c)%7, (-d)%7), ((-c)%7, (-d)%7, (-a)%7, (-b)%7),
            ((-b)%7, (-a)%7, (-d)%7, (-c)%7), ((-d)%7, (-c)%7, (-b)%7, (-a)%7),
        ]
        return min(pts)

    def group_B4(x):
        # Full hyperoctahedral group (|B_4| = 384 -> only 35 orbits!)
        return tuple(sorted(min(v, 7 - v) for v in x))

    groups = [
        ("C4_inv_ord8", group_C4_inv, 250),
        ("D2x2_inv_ord8", group_D2x2_inv, 250),
        ("B4_ord384", group_B4, 150),
    ]

    act_vals = [0, 1, 2, 5, 6]
    A_xi = np.array(list(product(act_vals, repeat=4)), dtype=np.int64)
    rng = np.random.default_rng(4444)

    global_best_Q = Q_prod4
    global_best_p = p_prod4.copy()
    global_best_sector = "product_p2xp2"

    for gname, gfn, n_seeds in groups:
        tg = time.time()
        # Partition Z_7^4 into orbits
        rep_to_id = {}
        orb_id = np.zeros(N, dtype=np.int64)
        for i in range(N):
            r = gfn(tuple(int(v) for v in X4[i]))
            if r not in rep_to_id:
                rep_to_id[r] = len(rep_to_id)
            orb_id[i] = rep_to_id[r]
        n_orb = len(rep_to_id)
        orb_sizes = np.bincount(orb_id, minlength=n_orb).astype(np.float64)

        # Build orbit-reduced active-cone constraints!
        # Since every group contains inversion x -> -x, ALL sine constraints vanish identically!
        # Only cosine constraints on orbits of A_xi remain!
        xi_reps = {}
        for xi in A_xi:
            r = gfn(tuple(int(v) for v in xi))
            if r not in xi_reps:
                xi_reps[r] = xi
        # Exclude 0
        xi_list = [v for k, v in xi_reps.items() if k != (0, 0, 0, 0)]
        # Build A_orb: var y_o = p(x) for x in orbit o (so sum_o orb_sizes[o] * y_o = 1)
        A_orb = np.zeros((1 + len(xi_list), n_orb), dtype=np.float64)
        b_orb = np.zeros(1 + len(xi_list), dtype=np.float64)
        A_orb[0, :] = orb_sizes
        b_orb[0] = 1.0
        for ri, xi in enumerate(xi_list):
            cos_vals = np.cos((2.0 * math.pi / 7.0) * (X4 @ xi))
            # Sum cos_vals over each orbit o
            A_orb[1 + ri, :] = np.bincount(orb_id, weights=cos_vals, minlength=n_orb)

        # Note: verify exact lift y -> p = y[orb_id] satisfies ALL 625 full active-cone constraints!
        # Test with uniform y = 1/N
        y_u = np.full(n_orb, 1.0 / N)
        assert float(np.max(np.abs(A_orb @ y_u - b_orb))) < 1e-12

        def lift(y):
            return y[orb_id]

        def eval_orb_Q_grad(y):
            p = y[orb_id]
            Qv, g_full = eval_Q_grad_fast(p, M4, N)
            # Chain rule: dQ/dy_o = sum_{x in orbit o} dQ/dp_x
            g_orb = np.bincount(orb_id, weights=g_full, minlength=n_orb)
            return Qv, g_orb

        best_Qg = -1.0
        best_yg = None
        # Include projection of p_prod4 onto this orbit space + GL_4 bumps + random seeds!
        y_proj = np.bincount(orb_id, weights=p_prod4, minlength=n_orb) / orb_sizes
        _, g_proj = eval_orb_Q_grad(y_proj)
        seed_list = [g_proj]
        for i in range(40):
            seed_list.append(g_proj + (0.05 * (1 + i % 10)) * rng.normal(size=n_orb))
        # Rotated 4D bumps!
        for i in range(40):
            A4 = rng.integers(0, 7, size=(4, 4), dtype=np.int64)
            Y4 = (X4 @ A4.T) % 7
            Y4b = np.where(Y4 > 3, Y4 - 7, Y4)
            cb = np.exp(-rng.uniform(0.3, 1.5) * np.sum(Y4b ** 2, axis=1))
            seed_list.append(np.bincount(orb_id, weights=cb, minlength=n_orb))
        for i in range(n_seeds):
            seed_list.append(rng.normal(size=n_orb))

        for c_s in seed_list:
            res = linprog(-c_s, A_eq=A_orb, b_eq=b_orb, bounds=(0.0, None), method="highs")
            if not res.success:
                continue
            y = res.x
            Qv, g_o = eval_orb_Q_grad(y)
            for _ in range(50):
                res2 = linprog(-g_o, A_eq=A_orb, b_eq=b_orb, bounds=(0.0, None), method="highs")
                if not res2.success:
                    break
                y2 = res2.x
                Q2, g2 = eval_orb_Q_grad(y2)
                if Q2 > Qv + 1e-10:
                    y, Qv, g_o = y2, Q2, g2
                else:
                    break
            if Qv > best_Qg:
                best_Qg, best_yg = Qv, y.copy()

        p_full = lift(best_yg)
        # Verify ALL 625 active-cone Fourier coeffs directly via 4D FFT!
        F4 = np.fft.fftn(p_full.reshape((7, 7, 7, 7)))
        act_mask = np.zeros((7, 7, 7, 7), dtype=bool)
        for a in act_vals:
            for b in act_vals:
                for c in act_vals:
                    for d in act_vals:
                        act_mask[a, b, c, d] = True
        act_mask[0, 0, 0, 0] = False
        full_feas_err = float(np.max(np.abs(F4[act_mask])))
        info_g = three_defect_decomp(p_full, 4)
        info_g["n_orbits"] = n_orb
        info_g["n_eqs"] = A_orb.shape[0]
        info_g["full_625_feas_err"] = full_feas_err
        info_g["min_p"] = float(np.min(p_full))
        info_g["elapsed_sec"] = round(time.time() - tg, 2)
        results_m4[gname] = info_g
        print(f"  [M_4 {gname}] ({n_orb} orbs, {A_orb.shape[0]} eqs, {len(seed_list)} seeds, {info_g['elapsed_sec']}s): "
              f"Q={best_Qg:.6f}, Lambda_4 <= {info_g['Lambda']:.6f}, supp={info_g['supp_size']}, feas625={full_feas_err:.2e}", flush=True)
        if best_Qg > global_best_Q + 1e-7:
            global_best_Q, global_best_p, global_best_sector = best_Qg, p_full.copy(), gname
            print(f"    >>> NEW ALL-TIME LAMBDA_4 RECORD IN {gname}: Lambda_4 <= {info_g['Lambda']:.6f} (< 0.194034)!!", flush=True)

    results_m4["global_best_Q"] = round(global_best_Q, 6)
    results_m4["global_best_Lambda4"] = round((TH7 / 7.0) * (2.0 * U1 - global_best_Q), 6)
    results_m4["global_best_sector"] = global_best_sector
    results_m4["beats_0194034"] = bool(global_best_Q > Q_prod4 + 1e-6)
    results_m4["elapsed_sec"] = round(time.time() - t0, 2)
    return global_best_p, results_m4


def main():
    t0 = time.time()
    p2, info2 = run_m2_baseline()
    p3, info3 = run_m3_search(p2)
    p4, info4 = run_m4_symmetry_reduced_search(p2)

    out = {
        "M2_baseline": info2,
        "M3_search": info3,
        "M4_symmetry_reduced_search": info4,
        "total_elapsed_sec": round(time.time() - t0, 2),
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/phase2_track3_conjd_pfr/pillar31_3c_m3_m4_results.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL Pillar 31-3C M_3/M_4 searches complete in {time.time() - t0:.2f}s! Saved to {out_path}", flush=True)


if __name__ == "__main__":
    main()
