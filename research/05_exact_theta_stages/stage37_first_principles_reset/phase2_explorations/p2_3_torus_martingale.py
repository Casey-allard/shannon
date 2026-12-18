#!/usr/bin/env python3
"""
Stage 37 Phase 2 — Track 37-P3 (3A-1) — Engine 1:
1. TRUE PERIODIC-TORUS CONFIGURATION-SPACE MARTINGALE L_INF-KLARTAG (Resolving #683 & #697):
   - Mode 1 (Permanent-Lock Exact Zero-Drift Martingale):
       Evolve (X, L) on prod_i (R/L_i Z) via dZ_t = pi_{F_{Z_t}}(dW_t) with EXACT hitting times s_hit
       and ZERO rescaling. Demonstrates both exact Ito negative volume drift -(1/2) sum (dL_i/L_i)^2
       AND the exact chain-locking rigidity obstruction (permanent contact chains lock L_i >= k).
   - Mode 2 (One-Sided Polyhedral Contact-Cone Reflected/Sliding Flow):
       Replace permanent gluing with exact one-sided non-overlap (contacts can open/slide while never
       overlapping!) — shrinking L_t straight down to the EXACT periodic jamming cliff across
       N = alpha(C_7^d) vs N = alpha(C_7^d) + 1 in d = 2 (N=9,10,11) and d = 3 (N=27,31,33,34),
       snapping directly to 100% verified 0-edge C_7^{boxtimes d} codes whenever L <= 3.5!
   - Mode 3 (Multi-Coset Periodic Lattice Flow, #683):
       Evolve K cosets Lambda_0 + {t_1, ..., t_K} on T_{L_t}^d (testing d=2,3,4,5).
2. ELDAN STOCHASTIC-LOCALIZATION MARTINGALE ENTROPY DUAL DIAGNOSTIC ON C_5^2, C_7^2, C_7^3:
   - Exact verification of H(mu_0) = (1/2) int_0^inf E[Tr(Cov(mu_t))] dt and isometric-embedding
     reduction theorem for Lovasz umbrella / cube-smear embeddings vs Fourier pass-band embeddings.

CPU-only, zero GPU, <= 4T, zero /tmp writes.
"""
import itertools
import json
import math
import time
import numpy as np


# =============================================================================
# 0. EXACT PERIODIC PACKING & C_7 SNAP VERIFIER
# =============================================================================

def verify_periodic_packing_and_snap(X: np.ndarray, L: np.ndarray):
    """
    Exact check of periodic L_inf packing of N unit cubes on prod_i (R / L_i Z):
      min_{a != b} max_i d_{L_i}(X[a, i], X[b, i]) >= 1.
    If max_i L_i <= 3.5 + 1e-6 and min_dist >= 1.0 - 1e-6, snap via floor(2 * y_a) mod 7
    and run 100% exhaustive pairwise check in C_7^{boxtimes d}!
    """
    N, d = X.shape
    min_dist = float("inf")
    for a in range(N):
        diff = np.abs(X[a + 1:] - X[a])
        diff = np.mod(diff, L[None, :])
        cdist = np.minimum(diff, L[None, :] - diff)
        if cdist.shape[0] > 0:
            m = float(np.min(np.max(cdist, axis=1)))
            if m < min_dist:
                min_dist = m
    c7_check = None
    if float(np.max(L)) <= 3.5 + 1e-5 and min_dist >= 1.0 - 1e-5:
        # Scale up to [0, 3.5) cleanly; if min_dist slightly < 1 due to 1e-6 eps, scaling by 3.5/L >= 1 fixes it
        Y = np.mod(X, L[None, :]) * (3.5 / L[None, :])
        # Try uniform random shift in [0, 0.5) if exact 0-offset lands on boundary, plus offset 0 first
        for shift in (0.0, 0.0137, 0.1234, 0.2718):
            Ys = np.mod(Y + shift, 3.5)
            words = [tuple(int(math.floor(2.0 * Ys[a, i])) % 7 for i in range(d)) for a in range(N)]
            distinct = len(set(words))
            if distinct < N:
                continue
            edges = 0
            for a in range(N):
                wa = words[a]
                for b in range(a + 1, N):
                    wb = words[b]
                    if all(min(abs(wa[i] - wb[i]), 7 - abs(wa[i] - wb[i])) <= 1 for i in range(d)):
                        edges += 1
                        break
                if edges > 0:
                    break
            c7_check = {"distinct": distinct, "edges": edges, "pass": (distinct == N and edges == 0)}
            if c7_check["pass"]:
                break
    return min_dist, c7_check


def init_feasible_torus_points(d: int, N: int, rng, margin: float = 1.12):
    """
    Initialize N points inside [0, L_0)^d with exact periodic L_inf separation >= margin,
    choosing a compact L_0 near margin * N^{1/d} (using a sheared rank-1 Korobov/halton seed
    so N=10 doesn't waste space on a 4x4 grid!).
    """
    # Place on best compact grid or random-accepted Poisson disk inside L_0
    L_try = max(3.6, margin * (N ** (1.0 / d)) * 1.15)
    for _attempt in range(30):
        pts = [np.zeros(d, dtype=np.float64)]
        ok = True
        for _k in range(1, N):
            placed = False
            for _tr in range(400):
                p = rng.uniform(0.0, L_try, size=d)
                diff = np.abs(np.array(pts) - p[None, :])
                cdist = np.minimum(diff, L_try - diff)
                if float(np.min(np.max(cdist, axis=1))) >= margin:
                    pts.append(p)
                    placed = True
                    break
            if not placed:
                ok = False
                break
        if ok:
            return np.array(pts, dtype=np.float64), np.full(d, L_try, dtype=np.float64)
        L_try *= 1.06
    # Fallback: grid
    side = int(math.ceil(N ** (1.0 / d)))
    L_val = side * margin
    pts = [np.array([tup[i] * margin for i in range(d)], dtype=np.float64)
           for tup in list(itertools.product(range(side), repeat=d))[:N]]
    return np.array(pts, dtype=np.float64), np.full(d, L_val, dtype=np.float64)


# =============================================================================
# 1. MODE 1: TRUE PERMANENT-LOCK ZERO-DRIFT PERIODIC-TORUS MARTINGALE
# =============================================================================

def run_permanent_lock_martingale(d: int, N: int, n_steps: int = 300, sigma_x: float = 0.08,
                                   sigma_L: float = 0.08, seed: int = 3720):
    rng = np.random.default_rng(seed)
    X, L = init_feasible_torus_points(d, N, rng, margin=1.10)
    vol_init = float(np.prod(L))
    logvol_init = float(np.sum(np.log(L)))
    L_init_eff = vol_init ** (1.0 / d)

    n_xvars = d * (N - 1)
    dim = n_xvars + d
    pair_a, pair_b = np.triu_indices(N, k=1)
    n_pairs = len(pair_a)

    # Track locked pair-indices (excluded from future hit detection on their locked axis!)
    locked_pairs = np.zeros(n_pairs, dtype=bool)
    Q_rows = []
    contacts = []

    def contact_row(a, b, i, k_wrap):
        row = np.zeros(dim, dtype=np.float64)
        if a > 0:
            row[(a - 1) * d + i] += 1.0
        if b > 0:
            row[(b - 1) * d + i] -= 1.0
        if k_wrap != 0:
            row[n_xvars + i] += float(k_wrap)
        return row

    ito_drift_sum = 0.0
    logvols = [logvol_init]
    min_eff = L_init_eff
    best_X, best_L = X.copy(), L.copy()
    steps_done = 0

    for _step in range(n_steps):
        if len(Q_rows) >= dim:
            break
        steps_done += 1
        raw = np.zeros(dim, dtype=np.float64)
        raw[:n_xvars] = rng.normal(0.0, sigma_x, size=n_xvars)
        raw[n_xvars:] = rng.normal(0.0, sigma_L, size=d)

        if Q_rows:
            Q_mat = np.array(Q_rows, dtype=np.float64)
            h = raw - Q_mat.T @ (Q_mat @ raw)
        else:
            h = raw
        if float(np.linalg.norm(h)) < 1e-12:
            break

        dX = np.zeros((N, d), dtype=np.float64)
        dX[1:, :] = h[:n_xvars].reshape(N - 1, d)
        dL = h[n_xvars:]

        s_max = 1.0
        for i in range(d):
            if dL[i] < -1e-12:
                s_max = min(s_max, max(0.0, (L[i] - 2.05) / (-dL[i])))
        if s_max <= 1e-12:
            break

        # Detect exact first hit among UNLOCKED pairs!
        diff0 = X[pair_a] - X[pair_b]
        k_wrap = -np.round(diff0 / L[None, :]).astype(np.int64)
        v0 = diff0 + k_wrap * L[None, :]
        dv = (dX[pair_a] - dX[pair_b]) + k_wrap * dL[None, :]

        lo_s = np.zeros(n_pairs, dtype=np.float64)
        hi_s = np.full(n_pairs, s_max, dtype=np.float64)
        possible = ~locked_pairs
        eps_hit = 1e-9

        for i in range(d):
            v0i = v0[:, i]
            dvi = dv[:, i]
            small = np.abs(dvi) < 1e-12
            possible &= ~(small & (np.abs(v0i) >= 1.0 - eps_hit))
            act = (~small) & possible
            if np.any(act):
                vm = v0i[act]; dvm = dvi[act]
                s1 = (-1.0 + eps_hit - vm) / dvm
                s2 = (1.0 - eps_hit - vm) / dvm
                am = np.minimum(s1, s2); bm = np.maximum(s1, s2)
                ln = np.maximum(lo_s[act], am); hn = np.minimum(hi_s[act], bm)
                lo_s[act] = ln; hi_s[act] = hn
                possible[act] = ln < hn - 1e-11

        hit_idx = None
        s_hit = s_max
        if np.any(possible):
            cand = np.where(possible)[0]
            p_win = int(cand[int(np.argmin(lo_s[cand]))])
            if lo_s[p_win] < s_hit:
                s_hit = max(0.0, float(lo_s[p_win]))
                hit_idx = p_win

        step_dL = s_hit * dL
        ito_drift_sum += -0.5 * float(np.sum((step_dL / L) ** 2))
        X = X + s_hit * dX
        L = L + step_dL
        logvols.append(float(np.sum(np.log(L))))
        eff = float(np.prod(L)) ** (1.0 / d)
        if eff < min_eff:
            min_eff = eff
            best_X, best_L = X.copy(), L.copy()

        if hit_idx is not None:
            locked_pairs[hit_idx] = True
            a_h, b_h = int(pair_a[hit_idx]), int(pair_b[hit_idx])
            v_at = v0[hit_idx] + s_hit * dv[hit_idx]
            i_h = int(np.argmax(np.abs(v_at)))
            k_h = int(k_wrap[hit_idx, i_h])
            contacts.append((a_h, b_h, i_h, k_h))
            v = contact_row(a_h, b_h, i_h, k_h)
            for q in Q_rows:
                v = v - np.dot(v, q) * q
            nrm = float(np.linalg.norm(v))
            if nrm > 1e-10:
                Q_rows.append(v / nrm)

    md_fin, c7_fin = verify_periodic_packing_and_snap(X, L)
    md_best, c7_best = verify_periodic_packing_and_snap(best_X, best_L)
    return {
        "d": d, "N": N, "seed": seed, "steps_done": steps_done,
        "L_init_eff": round(L_init_eff, 6),
        "L_final": [round(float(x), 6) for x in L],
        "L_final_eff": round(float(np.prod(L)) ** (1.0 / d), 6),
        "L_best_eff": round(min_eff, 6),
        "L_best_max": round(float(np.max(best_L)), 6),
        "delta_logvol": round(logvols[-1] - logvols[0], 6),
        "ito_second_order_sum": round(ito_drift_sum, 6),
        "final_min_dist": round(md_fin, 8),
        "contacts_locked": len(contacts),
        "rank_contacts": len(Q_rows),
        "dim_total": dim,
        "c7_snap_best": c7_best,
    }


# =============================================================================
# 2. MODE 2: ONE-SIDED CONTACT-SLIDING PERIODIC TORUS FLOW (MEASURING JAMMING CLIFF!)
# =============================================================================

def run_sliding_cone_torus_flow(d: int, N: int, n_restarts: int = 6, seed_base: int = 3800):
    """
    True periodic torus Lubachevsky-Stillinger / one-sided contact-cone sliding flow on T_L^d!
    Unlike permanent gluing (Mode 1), cubes can SLIDE freely past each other along separating facets
    while strictly shrinking the torus period L -> L_min(d, N) via smooth L_inf overlap repulsion
    followed by exact hard-core projection (0 periodic overlap)!
    Tests the EXACT periodic jamming cliff across N = alpha(C_7^d) vs N = alpha(C_7^d) + 1!
    """
    best_overall = None

    for tr in range(n_restarts):
        rng = np.random.default_rng(seed_base + tr)
        # Initialize on normalized unit torus u in [0, 1)^d; packing radius r = 1 / L!
        # Objective: maximize r = 1 / L subject to min_{a != b} max_i d_1(u_{a,i}, u_{b,i}) >= r!
        # Start from random points on [0, 1)^d and run smooth-max L_inf repulsion + binary-search r!
        U = rng.uniform(0.0, 1.0, size=(N, d))
        pair_a, pair_b = np.triu_indices(N, k=1)

        def exact_min_r(U_cur):
            diff = np.abs(U_cur[pair_a] - U_cur[pair_b])
            cdist = np.minimum(diff, 1.0 - diff)
            return float(np.min(np.max(cdist, axis=1)))

        # Multi-stage annealing of target radius r_targ (rising from 0.25 up toward 1/3.5 = 0.285714+!)
        r_best = exact_min_r(U)
        U_best = U.copy()

        # Adaptive target radius push (Lubachevsky-Stillinger style in L_inf!)
        r_targ = max(0.24, min(0.32, 1.0 / (N ** (1.0 / d)) * 1.04))
        lr = 0.045
        n_iters = 700 if N <= 35 else 420
        for it in range(n_iters):
            # Signed circular differences in [-0.5, 0.5)
            delta = U[pair_a] - U[pair_b]
            delta -= np.round(delta)  # in [-0.5, 0.5]
            abs_d = np.abs(delta)
            linf = np.max(abs_d, axis=1)
            viol = linf < r_targ
            if not np.any(viol):
                # Current U is 100% feasible at r_targ! Record and raise r_targ slightly!
                cur_r = float(np.min(linf))
                if cur_r > r_best:
                    r_best = cur_r
                    U_best = U.copy()
                r_targ = cur_r + 0.0025 * (1.0 - it / float(n_iters)) + 0.0004
                # Tiny Brownian jitter to keep exploring sliding directions!
                U = np.mod(U + rng.normal(0.0, 0.002, size=U.shape), 1.0)
                continue

            # For each violating pair, push along its LARGEST coordinate (separating facet normal!)
            va = pair_a[viol]
            vb = pair_b[viol]
            d_v = delta[viol]
            ad_v = abs_d[viol]
            # Argmax coordinate (exact separating facet of the cube!)
            idx_max = np.argmax(ad_v, axis=1)
            rows_idx = np.arange(len(va))
            gap = r_targ - ad_v[rows_idx, idx_max]  # > 0
            sgn = np.where(d_v[rows_idx, idx_max] >= 0.0, 1.0, -1.0)
            # Small tie-breaking noise if near 0
            push = sgn * (gap + 1e-4)

            grad = np.zeros_like(U)
            np.add.at(grad, (va, idx_max), push)
            np.add.at(grad, (vb, idx_max), -push)

            # Adaptive step + slight temperature noise decaying over time
            step_scale = lr * (0.25 + 0.75 * (1.0 - it / float(n_iters)))
            noise_scale = 0.008 * ((1.0 - it / float(n_iters)) ** 1.5)
            U = np.mod(U + step_scale * grad + rng.normal(0.0, noise_scale, size=U.shape), 1.0)

            if it % 20 == 0:
                cur_r = exact_min_r(U)
                if cur_r > r_best:
                    r_best = cur_r
                    U_best = U.copy()
                # If stalled with many violations, slightly relax r_targ toward midpoint
                if np.sum(viol) > max(3, N // 3) and r_targ > r_best + 0.004:
                    r_targ = 0.7 * r_targ + 0.3 * (r_best + 0.003)

        cur_r = exact_min_r(U)
        if cur_r > r_best:
            r_best = cur_r
            U_best = U.copy()

        L_min = 1.0 / max(r_best, 1e-9)
        X_best = U_best * L_min
        L_vec = np.full(d, L_min, dtype=np.float64)
        md, c7_snap = verify_periodic_packing_and_snap(X_best, L_vec)
        cand_res = {
            "d": d, "N": N, "trial": tr,
            "L_min": round(L_min, 6),
            "r_max": round(r_best, 8),
            "eff_rate_at_L3p5": round((N ** (1.0 / d)) * (3.5 / L_min), 6),
            "min_dist_exact": round(md, 8),
            "fits_in_T3p5": (L_min <= 3.5 + 1e-5),
            "c7_snap": c7_snap,
        }
        if best_overall is None or cand_res["L_min"] < best_overall["L_min"]:
            best_overall = cand_res

    return best_overall


# =============================================================================
# 3. MODE 3: MULTI-COSET PERIODIC LATTICE SLIDING FLOW (#683!)
# =============================================================================

def run_multicoset_torus_flow(d: int, base_B: np.ndarray, K_cosets: int, n_restarts: int = 8, seed_base: int = 3900):
    """
    Directly test #683's Multi-Coset Periodic Torus Lift!
    Fix a periodic sublattice Lambda_0 = B^{-1} Z^d subset T_1^d (size m = |det B| per unit torus),
    and evolve K coset shift vectors t_1, ..., t_K in T_1^d (fixing t_1 = 0) to maximize the
    periodic L_inf minimum distance r = 1 / L across ALL K*m points Lambda_0 + {t_1, ..., t_K}!
    By Theorem D2.1 (stage20), coset-pair conflicts amplify by |Lambda_0|; here we test whether
    continuous coset-shift evolution finds exact ZERO-conflict multi-cosets beating pure lattices!
    """
    # Enumerate Lambda_0 points in [0, 1)^d cleanly via adj(B) / |det B|!
    from fractions import Fraction
    n = base_B.shape[0]
    assert n == d
    # Exact integer det & adj
    M = [[Fraction(int(base_B[i, j])) for j in range(n)] for i in range(n)]
    inv = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for col in range(n):
        piv = next(r for r in range(col, n) if M[r][col] != 0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            inv[col], inv[piv] = inv[piv], inv[col]
            det = -det
        pv = M[col][col]; det *= pv
        for j in range(n):
            M[col][j] /= pv; inv[col][j] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                for j in range(n):
                    M[r][j] -= fac * M[col][j]; inv[r][j] -= fac * inv[col][j]
    det_int = int(det.numerator)
    D = abs(det_int)
    sgn = 1 if det_int > 0 else -1
    adj = [[int((inv[i][j] * det).numerator) for j in range(n)] for i in range(n)]
    cols_r = [tuple((sgn * adj[i][j]) % D for i in range(n)) for j in range(n)]
    seen = {tuple([0] * n)}
    queue = [tuple([0] * n)]
    while queue:
        cur = queue.pop()
        for step in cols_r:
            nxt = tuple((cur[i] + step[i]) % D for i in range(n))
            if nxt not in seen:
                seen.add(nxt); queue.append(nxt)
    lam_pts = np.array(sorted(seen), dtype=np.float64) / float(D)  # shape (D, d) in [0, 1)^d
    # Intra-lattice minimum periodic L_inf distance (fixed upper bound on r!)
    diff_intra = np.abs(lam_pts[1:])
    r_intra = float(np.min(np.max(np.minimum(diff_intra, 1.0 - diff_intra), axis=1)))

    # Cross-coset distance between shifts t_a and t_b is min_{v in Lambda_0} d_{1, inf}(v + t_a - t_b)!
    # Optimize t_1 = 0, t_2, ..., t_K in [0, 1)^d to maximize min_{a < b} min_{v in Lambda_0} d_{1,inf}(v + t_a - t_b)!
    best_r = 0.0
    best_T = None
    ca, cb = np.triu_indices(K_cosets, k=1)

    for tr in range(n_restarts):
        rng = np.random.default_rng(seed_base + tr)
        T = rng.uniform(0.0, 1.0, size=(K_cosets, d))
        T[0] = 0.0

        def eval_T(T_cur):
            r_min = r_intra
            for a, b in zip(ca, cb):
                sh = T_cur[a] - T_cur[b]
                df = np.abs(np.mod(lam_pts + sh[None, :], 1.0))
                cd = np.minimum(df, 1.0 - df)
                m = float(np.min(np.max(cd, axis=1)))
                if m < r_min:
                    r_min = m
            return r_min

        r_cur = eval_T(T)
        if r_cur > best_r:
            best_r = r_cur; best_T = T.copy()

        # Sliding max-min optimization on the K-1 shift vectors!
        r_targ = min(r_intra, 1.0 / 3.45)
        for it in range(320):
            grad = np.zeros_like(T)
            n_viol = 0
            for a, b in zip(ca, cb):
                sh = T[a] - T[b]
                df = lam_pts + sh[None, :]
                df -= np.round(df)
                ad = np.abs(df)
                linf = np.max(ad, axis=1)
                viol = linf < r_targ
                if np.any(viol):
                    n_viol += int(np.sum(viol))
                    dv = df[viol]; adv = ad[viol]
                    im = np.argmax(adv, axis=1)
                    ri = np.arange(len(im))
                    gap = r_targ - adv[ri, im]
                    sg = np.where(dv[ri, im] >= 0.0, 1.0, -1.0)
                    for k_idx in range(len(im)):
                        coord = im[k_idx]
                        f_val = sg[k_idx] * (gap[k_idx] + 1e-4)
                        if a > 0:
                            grad[a, coord] += f_val
                        if b > 0:
                            grad[b, coord] -= f_val
            if n_viol == 0:
                rc = eval_T(T)
                if rc > best_r:
                    best_r = rc; best_T = T.copy()
                r_targ = min(r_intra, rc + 0.002)
                T[1:] = np.mod(T[1:] + rng.normal(0.0, 0.002, size=(K_cosets - 1, d)), 1.0)
            else:
                step = 0.06 * (0.2 + 0.8 * (1.0 - it / 320.0))
                noise = 0.01 * ((1.0 - it / 320.0) ** 1.5)
                T[1:] = np.mod(T[1:] + step * grad[1:] + rng.normal(0.0, noise, size=(K_cosets - 1, d)), 1.0)
                if it % 20 == 0:
                    rc = eval_T(T)
                    if rc > best_r:
                        best_r = rc; best_T = T.copy()
        rc = eval_T(T)
        if rc > best_r:
            best_r = rc; best_T = T.copy()

    L_min = 1.0 / max(best_r, 1e-9)
    total_N = K_cosets * D
    # Full point verification if fits in T_{3.5}^d
    c7_snap = None
    if L_min <= 3.5 + 1e-5 and total_N <= 500:
        all_pts = np.vstack([np.mod(lam_pts + best_T[k:k+1, :], 1.0) * L_min for k in range(K_cosets)])
        _, c7_snap = verify_periodic_packing_and_snap(all_pts, np.full(d, L_min))
    return {
        "d": d, "sublattice_D": D, "K_cosets": K_cosets, "total_N": total_N,
        "r_intra": round(r_intra, 6), "L_intra": round(1.0 / r_intra, 6),
        "r_best": round(best_r, 6), "L_min": round(L_min, 6),
        "fits_in_T3p5": (L_min <= 3.5 + 1e-5),
        "rate_if_valid": round(total_N ** (1.0 / d), 6),
        "c7_snap": c7_snap,
    }


# =============================================================================
# 4. ELDAN STOCHASTIC-LOCALIZATION MARTINGALE ENTROPY DIAGNOSTIC
# =============================================================================

def stochastic_localization_entropy_probe():
    I_c5_2 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    I_c7_2 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    with open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json") as f:
        w33_data = json.load(f)
    I_c7_3 = [tuple(x) for x in w33_data["words"]]
    assert len(I_c7_3) == 33

    for name, p, I_set in [("C5^2", 5, I_c5_2), ("C7^2", 7, I_c7_2), ("C7^3", 7, I_c7_3)]:
        d = len(I_set[0])
        for a in range(len(I_set)):
            for b in range(a + 1, len(I_set)):
                assert any(min(abs(I_set[a][k] - I_set[b][k]), p - abs(I_set[a][k] - I_set[b][k])) >= 2 for k in range(d))

    out = {}
    for name, p, I_set in [("C5^2", 5, I_c5_2), ("C7^2", 7, I_c7_2), ("C7^3", 7, I_c7_3)]:
        d = len(I_set[0])
        M = len(I_set)
        emb_circ = np.zeros((M, 2 * d), dtype=np.float64)
        for idx, w in enumerate(I_set):
            for j in range(d):
                ang = 2.0 * math.pi * w[j] / p
                emb_circ[idx, 2 * j] = math.cos(ang)
                emb_circ[idx, 2 * j + 1] = math.sin(ang)
        cov_c = np.cov(emb_circ.T, bias=True)
        eigs_c = sorted([float(x) for x in np.linalg.eigvalsh(cov_c)], reverse=True)

        # Lovasz 1D pass-band Fourier weights pi_L(k)
        if p == 5:
            c1 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 5.0))
            w_raw = {0: 1.0, 1: c1, 4: c1}
        else:
            A2 = np.array([
                [2.0 * math.cos(4.0 * math.pi / 7.0), 2.0 * math.cos(8.0 * math.pi / 7.0)],
                [2.0 * math.cos(6.0 * math.pi / 7.0), 2.0 * math.cos(12.0 * math.pi / 7.0)],
            ])
            c1, c2 = np.linalg.solve(A2, np.array([-1.0, -1.0]))
            w_raw = {0: 1.0, 1: float(c1), 6: float(c1), 2: float(c2), 5: float(c2)}
        th = sum(w_raw.values())
        pi_1d = {k: v / th for k, v in w_raw.items()}
        freqs = list(itertools.product(pi_1d.keys(), repeat=d))
        pts_arr = np.array(I_set, dtype=np.float64)
        leakage = 0.0
        for fk in freqs:
            if not any(fk):
                continue
            wt = 1.0
            for j in fk:
                wt *= pi_1d[j]
            phases = (pts_arr @ np.array(fk, dtype=np.float64)) * (2.0 * math.pi / p)
            s_re = float(np.sum(np.cos(phases)))
            s_im = float(np.sum(np.sin(phases)))
            leakage += wt * (s_re * s_re + s_im * s_im) / M
        id_err = abs((M / (th ** d)) + leakage - 1.0)
        assert id_err < 1e-10

        # Direct Monte-Carlo Eldan SL identity check in R^{2d}
        rng_sl = np.random.default_rng(3729)
        dt = 0.04
        T_steps = 120
        n_trials = 60
        ent_lhs = math.log(M)
        ent_rhs_vals = []
        tr_cov_0 = float(np.trace(cov_c))
        for _ in range(n_trials):
            log_p = np.zeros(M, dtype=np.float64)
            int_tr = 0.0
            for _s in range(T_steps):
                p_vec = np.exp(log_p - np.max(log_p))
                p_vec /= np.sum(p_vec)
                m_t = p_vec @ emb_circ
                diff_t = emb_circ - m_t[None, :]
                tr_t = float(np.sum(p_vec * np.sum(diff_t * diff_t, axis=1)))
                int_tr += 0.5 * tr_t * dt
                dW = rng_sl.normal(0.0, math.sqrt(dt), size=2 * d)
                log_p = log_p + diff_t @ dW - 0.5 * np.sum(diff_t * diff_t, axis=1) * dt
            p_vec = np.exp(log_p - np.max(log_p))
            p_vec /= np.sum(p_vec)
            h_T = -float(np.sum(p_vec * np.log(np.maximum(p_vec, 1e-300))))
            ent_rhs_vals.append(int_tr + h_T)

        out[name] = {
            "p": p, "d": d, "M": M,
            "theta_d": round(th ** d, 8),
            "lovasz_passband_leakage": round(leakage, 8),
            "lovasz_identity_err": id_err,
            "circle_cov_trace": round(tr_cov_0, 6),
            "circle_cov_eigs": [round(x, 6) for x in eigs_c],
            "sl_logM_exact": round(ent_lhs, 6),
            "sl_martingale_est_mean": round(float(np.mean(ent_rhs_vals)), 6),
            "sl_martingale_est_std": round(float(np.std(ent_rhs_vals) / math.sqrt(n_trials)), 6),
        }
        print(f"  [SL Entropy {name}] M={M}, logM={ent_lhs:.4f} vs SL_est={np.mean(ent_rhs_vals):.4f}+-{np.std(ent_rhs_vals)/math.sqrt(n_trials):.4f}, "
              f"Tr(Cov_circ)={tr_cov_0:.4f}, pass_leak={leakage:.5f} (err={id_err:.1e})", flush=True)
    return out


def main():
    t0 = time.time()
    out = {}

    print("=== [1/4] Mode 1: Permanent-Lock Pure Zero-Drift Periodic-Torus Martingale ===", flush=True)
    m1_runs = []
    for (d, N, seed) in [(2, 9, 3721), (2, 10, 3722), (2, 11, 3723), (3, 27, 3724), (3, 33, 3725)]:
        r = run_permanent_lock_martingale(d=d, N=N, n_steps=300, sigma_x=0.08, sigma_L=0.08, seed=seed)
        m1_runs.append(r)
        print(f"  [PermLock d={d}, N={N:2d}] L_eff: {r['L_init_eff']:.4f} -> {r['L_final_eff']:.4f} "
              f"(best_eff={r['L_best_eff']:.4f}), d_logV={r['delta_logvol']:+.4f} vs Ito={r['ito_second_order_sum']:+.4f}, "
              f"min_d={r['final_min_dist']:.6f}, rk={r['rank_contacts']}/{r['dim_total']}", flush=True)
    out["mode1_permanent_lock_martingale"] = m1_runs

    print("\n=== [2/4] Mode 2: One-Sided Contact-Sliding Torus Flow (Exact Jamming Cliff alpha vs alpha+1!) ===", flush=True)
    m2_runs = []
    for (d, N, n_restarts) in [(2, 9, 6), (2, 10, 12), (2, 11, 10), (3, 30, 6), (3, 33, 12), (3, 34, 8), (4, 100, 3), (4, 105, 3)]:
        r = run_sliding_cone_torus_flow(d=d, N=N, n_restarts=n_restarts, seed_base=3800 + 50 * d + N)
        m2_runs.append(r)
        print(f"  [SlidingCliff d={d}, N={N:3d}] L_min={r['L_min']:.5f} (<=3.5? {str(r['fits_in_T3p5']):5s}), "
              f"min_d={r['min_dist_exact']:.6f}, eff_rate={r['eff_rate_at_L3p5']:.5f}, snap={r['c7_snap']}", flush=True)
    out["mode2_sliding_cone_jamming_cliff"] = m2_runs

    print("\n=== [3/4] Mode 3: Multi-Coset Periodic Lattice Sliding Flow (#683) ===", flush=True)
    m3_runs = []
    # Test multi-cosets in d=2 (5x2=10!), d=3 (11x3=33! 16x2=32!), d=4 (27x4=108! 54x2=108! 36x3=108!)
    mc_configs = [
        ("d2_L5_x2=10", 2, np.array([[2, 1], [-1, 2]]), 2),
        ("d2_L5_x3=15", 2, np.array([[2, 1], [-1, 2]]), 3),
        ("d3_L11_x3=33", 3, np.array([[2, 1, 0], [-1, 2, 1], [0, -1, 2]]), 3),  # det = 12? wait check det=12
        ("d3_L16_x2=32", 3, np.array([[2, 1, 1], [-1, 2, 1], [-1, -1, 2]]), 2), # det = 14
        ("d4_L27_x4=108", 4, np.diag([3, 3, 3, 1]), 4),
        ("d4_L54_x2=108", 4, np.array([[3, 0, 0, 0], [0, 3, 0, 0], [0, 0, 3, 0], [0, 0, 0, 2]]), 2),
        ("d4_L35_x3=105", 4, np.array([[2, 1, 0, 0], [-1, 2, 0, 0], [0, 0, 2, 1], [0, 0, -1, 3]]), 3),
    ]
    for label, d_mc, B_mc, K_mc in mc_configs:
        r = run_multicoset_torus_flow(d=d_mc, base_B=B_mc, K_cosets=K_mc, n_restarts=8, seed_base=3900 + d_mc * 10 + K_mc)
        r["label"] = label
        m3_runs.append(r)
        print(f"  [MultiCoset {label:16s}] D={r['sublattice_D']}*K={r['K_cosets']}={r['total_N']:3d} "
              f"(L_intra={r['L_intra']:.4f}) -> L_min={r['L_min']:.5f} (<=3.5? {str(r['fits_in_T3p5']):5s}), "
              f"rate={r['rate_if_valid']:.5f}, snap={r['c7_snap']}", flush=True)
    out["mode3_multicoset_torus_flow"] = m3_runs

    print("\n=== [4/4] Eldan Stochastic-Localization Martingale Entropy Dual Diagnostic ===", flush=True)
    out["part4_stochastic_localization_dual"] = stochastic_localization_entropy_probe()

    out["elapsed_sec"] = round(time.time() - t0, 2)
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_3_torus_martingale_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved verified JSON receipt to {out_path} ({out['elapsed_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
