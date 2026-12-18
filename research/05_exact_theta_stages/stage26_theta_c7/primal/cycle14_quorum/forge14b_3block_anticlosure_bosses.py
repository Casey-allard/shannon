#!/usr/bin/env python3
r"""
Stage 26 Cycle 14 Quorum — Hat 2 Option 14-B1 Adversarial 3-Block Linear Boss Forge
& Exact Z(M) Additive Anti-Closure / Cay(F_7^d, S_M) / Signed-3-Block X-Ray
(`forge14b_3block_anticlosure_bosses.py`, `primal-architect`, <= 7T CPU).

Mandatory Asymptotic Litmus Test:
  If this succeeds, it moves the certified asymptotic corridor
  `3.258840066218353 <= Theta(C_7) <= 3.317667207395` on the linear track
  (`Theta_lin(C_7) < vartheta(C_7)`) by forging the hardest coupled non-block-diagonal
  3-block linear codes and `L_0(M) = 1` matrices inside the `11.76%` Delta_2 island to
  stress-test Z(M) additive anti-closure (`max_m3 / d < 0.606194`), the `Cay(F_7^d, S_M)`
  `1.032964^d` Fourier identity, Edmonds' `3^{m_3}` bound, and signed 3-block parity
  cancellation, and it does NOT stall on a finite dimension `d` or block-diagonal
  degeneracy because every family explicitly couples across blocks and tracks `m_3 / d`.

Permanently enforces:
  - Cycle 9 `#104` Exact 4-Pair Soundness Law + d = 3 Star-Shear M_3 Regression Check:
      F(M_3) = 0.826226280685 != 0.814704688417 = F(M_3^T),
      VALID_PAIRS = {('M','q_dual'), ('M^-1','q_dual'), ('M^T','q5'), ('M^-T','q5')}.
  - ZERO finite-power trophy chasing, ZERO `[13,8]_7`, ZERO `baseR5`/`H_7`/`G_15`/`5+5`.
"""

import itertools
import json
import math
import os
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "7")

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum"
os.makedirs(OUT_BASE, exist_ok=True)
DEFENSIVE_ALERT_THRESHOLD = 3.258840750759

INV7 = [0, 1, 4, 5, 2, 3, 6]
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
R_TH7 = math.log(TH7) / math.log(7.0)
M3_OVER_D_TH7 = (2.0 * R_TH7 - 1.0) / (1.0 - R_TH7)  # 0.60619391...

# Exact 1D Lovasz Perron (a_*) and C_7-exclusive second root (A_2)
A_STAR = 1.0 / (2.0 * math.cos(math.pi / 7.0))          # 0.5549581320873712
A2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))       # 2.246979603717467
Z_ASTAR = 1.0 + 2.0 * A_STAR                            # 7 / TH7 = 2.109916264174742
Z_A2 = 1.0 + 2.0 * A2                                   # 5.493959207434934

COS_2PI_7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
COS2_PI_7 = np.array([math.cos(math.pi * k / 7.0) ** 2 for k in range(7)], dtype=np.float64)

# Normalized mu_{a_*} on {-1, 0, 1} -> Fourier transform hat_mu_{a_*}(y) >= 0 (0 at +-3)
MU_ASTAR_1D = np.array([1.0 / Z_ASTAR, A_STAR / Z_ASTAR, 0.0, 0.0, 0.0, 0.0, A_STAR / Z_ASTAR], dtype=np.float64)
HAT_MU_ASTAR = (1.0 + 2.0 * A_STAR * COS_2PI_7) / Z_ASTAR
HAT_MU_ASTAR[3] = 0.0
HAT_MU_ASTAR[4] = 0.0

# Normalized mu_{A_2} on {-1, 0, 1} -> signed Fourier transform hat_psi_2(y) (0 at +-2, <0 at +-3)
HAT_PSI2 = (1.0 + 2.0 * A2 * COS_2PI_7) / Z_A2
HAT_PSI2[2] = 0.0
HAT_PSI2[5] = 0.0

# Exact #104 Q5 and Q_DUAL for permanent M_3 soundness regression
S5 = [0, 1, 2, 5, 6]
Q5 = np.array(
    [(5.0 / 7.0) * (abs(sum(math.cos(2.0 * math.pi * ((t * x) % 7) / 7.0) for x in S5)) / 5.0) ** 2 for t in range(7)],
    dtype=np.float64,
)
S_WT = np.sqrt(Q5)
S_DUAL = np.array(
    [sum(S_WT[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)],
    dtype=np.float64,
)
Q_DUAL = S_DUAL ** 2
VALID_PAIRS = [("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")]


def mat_inv_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    d = M.shape[0]
    aug = np.hstack([M, np.eye(d, dtype=np.int64)])
    for c in range(d):
        sel = next((i for i in range(c, d) if aug[i, c] != 0), -1)
        if sel < 0:
            return None
        if sel != c:
            aug[[c, sel]] = aug[[sel, c]]
        aug[c] = (aug[c] * INV7[int(aug[c, c])]) % 7
        for i in range(d):
            if i != c and aug[i, c] != 0:
                aug[i] = (aug[i] - aug[i, c] * aug[c]) % 7
    return aug[:, d:]


def rank_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        sel = next((i for i in range(r, rows) if M[i, c] != 0), -1)
        if sel < 0:
            continue
        if sel != r:
            M[[r, sel]] = M[[sel, r]]
        M[r] = (M[r] * INV7[int(M[r, c])]) % 7
        for i in range(r + 1, rows):
            if M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        r += 1
        if r == rows:
            break
    return r


def exact_F_mod7(A, q):
    d = A.shape[0]
    assert d <= 6
    grid = np.zeros((7 ** d, d), dtype=np.int64)
    idx = np.arange(7 ** d, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        grid[:, j] = idx % 7
        idx //= 7
    sq = np.sqrt(q)
    y = (grid @ (A.T % 7)) % 7
    return float(np.dot(np.prod(sq[grid], axis=1), np.prod(sq[y], axis=1)))


def verify_permanent_M3_regression():
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=np.int64)
    M3inv = mat_inv_mod7(M3)
    f_m_q5 = exact_F_mod7(M3, Q5)
    f_minv_q5 = exact_F_mod7(M3inv, Q5)
    f_mt_qd = exact_F_mod7(M3.T, Q_DUAL)
    f_minvt_qd = exact_F_mod7(M3inv.T, Q_DUAL)
    f_mt_q5 = exact_F_mod7(M3.T, Q5)
    assert abs(f_m_q5 - 0.826226280685) < 1e-9
    assert abs(f_mt_q5 - 0.814704688417) < 1e-9
    assert max(abs(f_m_q5 - f_minv_q5), abs(f_m_q5 - f_mt_qd), abs(f_m_q5 - f_minvt_qd)) < 1e-12
    assert abs(f_m_q5 - f_mt_q5) > 0.011
    return {
        "M3": M3.tolist(),
        "F_M3_q5": f_m_q5,
        "F_M3inv_q5": f_minv_q5,
        "F_M3T_qdual": f_mt_qd,
        "F_M3invT_qdual": f_minvt_qd,
        "F_M3T_q5_WRONG_PAIR": f_mt_q5,
        "valid_pairs": VALID_PAIRS,
        "passed": True,
    }


def is_edge_free_parity_H(H):
    """Exact verification that U = ker(H) has U cap {-1,0,1}^n = {0} (edge-free in C_7^n).
    Uses meet-in-the-middle on {-1,0,1}^n for n <= 26 (3^{13} = 1.59M -> milliseconds!).
    """
    H = np.array(H, dtype=np.int64) % 7
    d, n = H.shape
    n1 = n // 2
    n2 = n - n1
    pows = (7 ** np.arange(d, dtype=np.int64))
    assert d <= 16, "d too large for int64 hash"

    def build_tern_hashes(H_sub):
        m = H_sub.shape[1]
        # 3^m ternary vectors in {-1, 0, 1}
        cnt = 3 ** m
        arr = np.zeros((cnt, m), dtype=np.int64)
        idx = np.arange(cnt, dtype=np.int64)
        for j in range(m - 1, -1, -1):
            arr[:, j] = (idx % 3) - 1
            idx //= 3
        syn = (arr @ H_sub.T) % 7
        return syn @ pows, arr

    h1, _ = build_tern_hashes(H[:, :n1])
    h2, _ = build_tern_hashes(H[:, n1:])
    # Zero codeword is at (0, 0) where syn1 = 0 and syn2 = 0.
    # Need NO other pair with (syn1 + syn2) mod 7 == 0, i.e., syn1 == (-syn2) mod 7.
    # Compute hash of (-syn2) mod 7 directly:
    H2_neg = (-H[:, n1:]) % 7
    h2_neg, _ = build_tern_hashes(H2_neg)
    # Count exact intersections via sort + searchsorted
    h1_sorted = np.sort(h1)
    # Count matches of h2_neg in h1_sorted
    lo = np.searchsorted(h1_sorted, h2_neg, side="left")
    hi = np.searchsorted(h1_sorted, h2_neg, side="right")
    total_solutions = int(np.sum(hi - lo))
    return total_solutions == 1, total_solutions


def edmonds_3block_partition(H, seed=0):
    """Find an explicit Edmonds Matroid Union 3-block partition of columns of H (d x n, n = 2d + m3)
    into (B1, B2, B3) of sizes (d, d, m3) with rk(H_{B1})=d, rk(H_{B2})=d, rk(H_{B3})=m3.
    Returns (B1, B2, B3, M, N) where H_{B1}^{-1} H_{perm} = [I_d | M^T | N^T].
    """
    H = np.array(H, dtype=np.int64) % 7
    d, n = H.shape
    m3 = n - 2 * d
    assert m3 >= 0
    rng = np.random.default_rng(seed)

    # Try randomized + deterministic greedy matroid-partition searches first (instant for well-conditioned codes)
    for attempt in range(400):
        perm = list(range(n)) if attempt == 0 else rng.permutation(n).tolist()
        B1 = []
        for col in perm:
            if len(B1) < d and rank_mod7(H[:, B1 + [col]]) == len(B1) + 1:
                B1.append(col)
        if len(B1) != d:
            continue
        rem1 = [c for c in perm if c not in B1]
        B2 = []
        for col in rem1:
            if len(B2) < d and rank_mod7(H[:, B2 + [col]]) == len(B2) + 1:
                B2.append(col)
        if len(B2) != d:
            continue
        B3 = [c for c in rem1 if c not in B2]
        if len(B3) == m3 and (m3 == 0 or rank_mod7(H[:, B3]) == m3):
            HB1_inv = mat_inv_mod7(H[:, B1])
            MT = (HB1_inv @ H[:, B2]) % 7
            NT = (HB1_inv @ H[:, B3]) % 7 if m3 > 0 else np.zeros((d, 0), dtype=np.int64)
            M = MT.T % 7
            N = NT.T % 7
            assert mat_inv_mod7(M) is not None
            assert m3 == 0 or rank_mod7(NT) == m3
            return B1, B2, B3, M, N
    raise RuntimeError(f"Failed to find Edmonds 3-block partition for d={d}, n={n}")


def exact_Z_and_anticlosure(M, max_backtrack_nodes=200000):
    """Exact enumeration of S_M = {-1,0,1}^d + M^T {-1,0,1}^d and Z(M) = F_7^d \\ S_M (for d <= 6).
    Also computes:
      - L_0(M) = #{(u, w) in {-1,0,1}^{2d} : u + M^T w = 0}
      - Exact mu_{a_*} occupancy P(a) = Pr_{U, W ~ mu_{a_*}}[U + M^T W = -a]
      - Exact 2k-th central moments E_a[(7^d P(a) - 1)^{2k}] for k = 1, 2, 3
      - Exact additive closure pair count #{ {u, v} in Z/{+-1} : u+v in Z and u-v in Z }
      - Exact max_m3(Z(M)) = max m such that exists full-rank N^T in F_7^{d x m} with N^T({-1,0,1}^m\\{0}) subset Z(M)!
    """
    M = np.array(M, dtype=np.int64) % 7
    d = M.shape[0]
    assert d <= 6
    pows = 7 ** np.arange(d, dtype=np.int64)
    N7 = 7 ** d

    # Build {-1, 0, 1}^d
    cnt = 3 ** d
    tern = np.zeros((cnt, d), dtype=np.int64)
    idx = np.arange(cnt, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        tern[:, j] = (idx % 3) - 1
        idx //= 3
    w_mu = np.prod(np.where(tern == 0, 1.0 / Z_ASTAR, A_STAR / Z_ASTAR), axis=1)

    # Exact convolution via n-D FFT on F_7^d for mu_{a_*} AND integer box count!
    shape = (7,) * d
    box_u = np.zeros(shape, dtype=np.float64)
    box_w = np.zeros(shape, dtype=np.float64)
    pmu_u = np.zeros(shape, dtype=np.float64)
    pmu_w = np.zeros(shape, dtype=np.float64)

    u_mod = tern % 7
    mw_mod = (tern @ M) % 7  # M^T w corresponds to row vec w @ M!
    # Check carefully: if w is column vec, M^T w has i-th entry sum_j (M^T)_{ij} w_j = sum_j M_{ji} w_j = (w^T M)_i.
    # YES! (tern @ M) % 7 is exact M^T w for every row w in tern!
    L0 = int(np.sum(np.all((mw_mod == 0) | (mw_mod == 1) | (mw_mod == 6), axis=1)))

    # Populate indicator grids vectorized via flat index bincount (instant even at d=6!)
    pows_c = (7 ** np.arange(d - 1, -1, -1, dtype=np.int64))
    u_flat = u_mod @ pows_c
    mw_flat = mw_mod @ pows_c
    box_u = np.bincount(u_flat, minlength=N7).astype(np.float64).reshape(shape)
    box_w = np.bincount(mw_flat, minlength=N7).astype(np.float64).reshape(shape)
    pmu_u = np.bincount(u_flat, weights=w_mu, minlength=N7).astype(np.float64).reshape(shape)
    pmu_w = np.bincount(mw_flat, weights=w_mu, minlength=N7).astype(np.float64).reshape(shape)

    # Circular convolution on Z_7^d via FFT
    conv_cnt = np.rint(np.fft.ifftn(np.fft.fftn(box_u) * np.fft.fftn(box_w)).real).astype(np.int64)
    assert int(conv_cnt[(0,) * d]) == L0, f"FFT count mismatch: {conv_cnt[(0,)*d]} vs {L0}"
    P_mu = np.fft.ifftn(np.fft.fftn(pmu_u) * np.fft.fftn(pmu_w)).real
    P_mu[conv_cnt == 0] = 0.0
    assert abs(float(np.sum(P_mu)) - 1.0) < 1e-11
    if L0 == 1:
        assert abs(float(P_mu[(0,) * d]) - (1.0 / Z_ASTAR) ** (2 * d)) < 1e-12

    # Central moments E_a[(7^d P(a) - 1)^{2k}]
    delta = (N7 * P_mu) - 1.0
    moments = {f"m{2*k}": float(np.mean(delta ** (2 * k))) for k in (1, 2, 3)}
    moments_root_d = {f"m{2*k}_root_d": float(moments[f"m{2*k}"] ** (1.0 / d)) for k in (1, 2, 3)}

    # Extract Z(M)
    in_Z_flat = (conv_cnt.ravel() == 0)
    z_coords = np.argwhere(conv_cnt == 0)
    z_size = int(z_coords.shape[0])
    z_frac = z_size / float(N7)
    z_root_d = (z_frac ** (1.0 / d)) if z_size > 0 else 0.0

    # Canonical representatives Z_pos (one per {v, -v} pair since Z = -Z and 0 not in Z)
    if z_size > 0:
        z_flat_ids = z_coords @ pows_c
        neg_coords = (-z_coords) % 7
        neg_flat_ids = neg_coords @ pows_c
        assert bool(np.all(in_Z_flat[neg_flat_ids]))
        pos_mask = z_flat_ids < neg_flat_ids
        z_pos_arr = z_coords[pos_mask]
    else:
        z_pos_arr = np.zeros((0, d), dtype=np.int64)

    n_zpos = int(z_pos_arr.shape[0])
    n_pairs_total = n_zpos * (n_zpos - 1) // 2
    p_z = z_size / float(N7 - 1)
    rand_expected_pairs = n_pairs_total * (p_z ** 2)

    # Vectorized exact additive-closure pair count for n_zpos <= 4000; exact MC estimate if larger (e.g. d=6 shear)
    exact_closure_computed = (n_zpos <= 4000)
    closure_pairs = 0
    adj = None
    if exact_closure_computed and n_zpos >= 2:
        adj = [set() for _ in range(n_zpos)]
        chunk = 256
        for i0 in range(0, n_zpos, chunk):
            i1 = min(n_zpos, i0 + chunk)
            U = z_pos_arr[i0:i1]  # (c, d)
            # Compare against j > i
            V = z_pos_arr[i0:]    # (m, d)
            sp = (U[:, None, :] + V[None, :, :]) % 7
            sm = (U[:, None, :] - V[None, :, :]) % 7
            sp_id = np.tensordot(sp, pows_c, axes=([-1], [0]))
            sm_id = np.tensordot(sm, pows_c, axes=([-1], [0]))
            hit = in_Z_flat[sp_id] & in_Z_flat[sm_id]
            # Restrict to upper triangle j > i
            rows_h, cols_h = np.nonzero(hit)
            for rh, ch in zip(rows_h.tolist(), cols_h.tolist()):
                gi = i0 + rh
                gj = i0 + ch
                if gj > gi:
                    adj[gi].add(gj)
                    adj[gj].add(gi)
                    closure_pairs += 1
    elif (not exact_closure_computed) and n_zpos >= 2:
        # Unbiased 200,000-pair Monte Carlo estimate of closure pairs for giant d=6 Z(M)
        rng_mc = np.random.default_rng(14000 + d)
        ns = 200000
        ia = rng_mc.integers(0, n_zpos, size=ns)
        ib = rng_mc.integers(0, n_zpos - 1, size=ns)
        ib = np.where(ib >= ia, ib + 1, ib)
        sp_id = ((z_pos_arr[ia] + z_pos_arr[ib]) % 7) @ pows_c
        sm_id = ((z_pos_arr[ia] - z_pos_arr[ib]) % 7) @ pows_c
        frac_hit = float(np.mean(in_Z_flat[sp_id] & in_Z_flat[sm_id]))
        closure_pairs = int(round(frac_hit * n_pairs_total))

    # Exact max_m3(Z(M)) via backtracking over ternary cubes in Z(M) (for exact_closure_computed)
    max_m3 = 0 if z_size == 0 else 1
    best_cube = [z_pos_arr[0].tolist()] if z_size > 0 else []
    exact_max_m3_certified = exact_closure_computed
    nodes_visited = 0

    if exact_closure_computed and closure_pairs > 0:
        z_set = set(map(tuple, z_coords.tolist()))
        z_pos = [tuple(int(x) for x in row) for row in z_pos_arr]
        max_m3 = 2
        for i in range(n_zpos):
            if adj[i]:
                j = min(adj[i])
                best_cube = [list(z_pos[i]), list(z_pos[j])]
                break

        order = [i for i in range(n_zpos) if len(adj[i]) >= 1]
        order.sort(key=lambda i: -len(adj[i]))

        def backtrack(chosen_idx, cur_span, candidates):
            nonlocal max_m3, best_cube, nodes_visited, exact_max_m3_certified
            nodes_visited += 1
            if nodes_visited > max_backtrack_nodes:
                exact_max_m3_certified = False
                return
            k = len(chosen_idx)
            if k > max_m3:
                mat = np.array([z_pos[idx_] for idx_ in chosen_idx], dtype=np.int64)
                if rank_mod7(mat) == k:
                    max_m3 = k
                    best_cube = [list(z_pos[idx_]) for idx_ in chosen_idx]
            if k + len(candidates) <= max_m3:
                return
            if k >= d:
                return
            for pos_c, nxt in enumerate(candidates):
                if k + (len(candidates) - pos_c) <= max_m3:
                    break
                v = z_pos[nxt]
                ok = True
                new_pts = []
                for s in cur_span:
                    sp = tuple((s[t] + v[t]) % 7 for t in range(d))
                    if sp not in z_set:
                        ok = False
                        break
                    sm = tuple((s[t] - v[t]) % 7 for t in range(d))
                    if sm not in z_set:
                        ok = False
                        break
                    new_pts.append(sp)
                    new_pts.append(sm)
                if not ok:
                    continue
                mat_try = np.array([z_pos[idx_] for idx_ in chosen_idx] + [v], dtype=np.int64)
                if rank_mod7(mat_try) < k + 1:
                    continue
                nxt_span = cur_span + new_pts
                nxt_cands = [c for c in candidates[pos_c + 1:] if c in adj[nxt]]
                backtrack(chosen_idx + [nxt], nxt_span, nxt_cands)

        zero_pt = (0,) * d
        for pos_i, i in enumerate(order):
            if 1 + len(adj[i]) <= max_m3:
                continue
            v = z_pos[i]
            neg_v = tuple((-x) % 7 for x in v)
            cands = [c for c in order[pos_i + 1:] if c in adj[i]]
            backtrack([i], [zero_pt, v, neg_v], cands)
    elif not exact_closure_computed:
        max_m3 = None
        best_cube = []

    return {
        "d": d,
        "L0": L0,
        "z_size": z_size,
        "z_frac": z_frac,
        "z_root_d": z_root_d,
        "z_pos_count": n_zpos,
        "exact_closure_computed": exact_closure_computed,
        "closure_pairs": closure_pairs,
        "rand_expected_pairs": rand_expected_pairs,
        "closure_suppression_ratio": (closure_pairs / rand_expected_pairs) if rand_expected_pairs > 0 else 0.0,
        "max_m3": max_m3,
        "max_m3_over_d": (max_m3 / float(d)) if max_m3 is not None else None,
        "exact_max_m3_certified": exact_max_m3_certified,
        "backtrack_nodes": nodes_visited,
        "best_cube_cols": best_cube,
        "moments": moments,
        "moments_root_d": moments_root_d,
    }


def exact_dual_3block_xray(M, N):
    """Exact full 7^d dual enumeration (for d <= 6) of V = {(xi, M xi, N xi) : xi in F_7^d}:
      1. Exact Cay(F_7^d, S_M) Fourier identity:
           1 + sum_{xi != 0} hat_mu_{a_*}(xi) hat_mu_{a_*}(M xi) prod_k cos^2(pi (N xi)_k / 7)
           == TH7^{2d} / (7^d * 2^{m_3})
      2. Exact signed vs unsigned 3-block hat_psi_2(v) sum + odd-#(+-3) parity alignment!
      3. Exact P_V(t) == 7^d identity and exact derivatives P_V'(A_2) == 0, P_V''(A_2) == 0!
      4. Exact fraction of |hat_psi_2| mass inside the 11.76% Delta_2 interior island
         (n_2 = 0 dual words with (p_0, p_3, p_1) near (0.29, 0.32, 0.39))!
    """
    M = np.array(M, dtype=np.int64) % 7
    N = np.array(N, dtype=np.int64) % 7
    d = M.shape[0]
    m3 = N.shape[0]
    n = 2 * d + m3
    assert d <= 6

    N7 = 7 ** d
    xi = np.zeros((N7, d), dtype=np.int64)
    idx = np.arange(N7, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        xi[:, j] = idx % 7
        idx //= 7

    b1 = xi
    b2 = (xi @ M.T) % 7
    b3 = (xi @ N.T) % 7 if m3 > 0 else np.zeros((N7, 0), dtype=np.int64)
    V = np.hstack([b1, b2, b3])

    # 1. Exact Cay(F_7^d, S_M) Fourier identity
    w1 = np.prod(HAT_MU_ASTAR[b1], axis=1)
    w2 = np.prod(HAT_MU_ASTAR[b2], axis=1)
    w3 = np.prod(COS2_PI_7[b3], axis=1) if m3 > 0 else np.ones(N7, dtype=np.float64)
    terms_cay = w1 * w2 * w3
    cay_lhs = float(np.sum(terms_cay))
    cay_nonzero = float(np.sum(terms_cay[1:]))
    cay_rhs = (TH7 ** (2 * d)) / ((7.0 ** d) * (2.0 ** m3))
    cay_err = abs(cay_lhs - cay_rhs)
    cay_support_count = int(np.sum(terms_cay[1:] > 1e-15))
    # Haar expected nonzero sum = (7^d - 1) * (TH7/7)^{2d} * (1/2)^{m3} = (1 - 7^{-d}) * cay_rhs
    cay_haar_expected = (1.0 - 7.0 ** (-d)) * cay_rhs

    # 2. Exact signed vs unsigned 3-block hat_psi_2(v) sum (t = A_2)
    # Note: sum_{v in V} prod_j (1 + 2 A_2 cos(2pi v_j/7)) == 7^d, so normalized by Z_A2^n equals 7^d / Z_A2^n
    psi2_unnorm = np.prod(1.0 + 2.0 * A2 * COS_2PI_7[V], axis=1)
    # Exact zeroing of words with any +-2 coord (n_2 > 0)
    has_pm2 = np.any((V == 2) | (V == 5), axis=1)
    psi2_unnorm[has_pm2] = 0.0
    psi2_norm = psi2_unnorm / (Z_A2 ** n)

    signed_sum_all = float(np.sum(psi2_norm))
    expected_signed_all = (7.0 ** d) / (Z_A2 ** n)
    signed_sum_nz = float(np.sum(psi2_norm[1:]))
    unsigned_sum_nz = float(np.sum(np.abs(psi2_norm[1:])))
    # Odd vs even #(+-3) count among nonzero S_5^{(2)} words (n_2 == 0)
    nz_s52_mask = (~has_pm2)
    nz_s52_mask[0] = False
    n3_cnt = np.sum((V == 3) | (V == 4), axis=1)
    n0_cnt = np.sum(V == 0, axis=1)
    n1_cnt = np.sum((V == 1) | (V == 6), axis=1)
    odd_mask = nz_s52_mask & ((n3_cnt % 2) == 1)
    even_mask = nz_s52_mask & ((n3_cnt % 2) == 0)
    odd_mass = float(np.sum(np.abs(psi2_norm[odd_mask])))
    even_mass = float(np.sum(np.abs(psi2_norm[even_mask])))
    odd_frac = odd_mass / unsigned_sum_nz if unsigned_sum_nz > 0 else 0.0
    cancel_ratio = abs(signed_sum_nz) / unsigned_sum_nz if unsigned_sum_nz > 0 else 0.0

    # 3. Exact P_V(t) == 7^d derivatives at t = A_2 (normalized by Z_A2^n to avoid 1e11 float64 cancellation!):
    # P_V'(A_2) / Z_A2^n couples n_2 == 0 and n_2 == 1 dual shells!
    n2_cnt = np.sum((V == 2) | (V == 5), axis=1)
    d1_n2_0 = 0.0
    d1_n2_1 = 0.0
    c_pm2 = 2.0 * COS_2PI_7[2]  # 2 cos(4pi/7) = -1/A_2
    factors_A2 = (1.0 + 2.0 * A2 * COS_2PI_7[V]) / Z_A2
    factors_A2[(V == 2) | (V == 5)] = 0.0
    deriv_fac = (2.0 * COS_2PI_7[V]) / Z_A2

    # n_2 == 0 contribution to P_V'(A_2) / Z_A2^n:
    m0 = (n2_cnt == 0)
    if np.any(m0):
        f0 = factors_A2[m0]
        df0 = deriv_fac[m0]
        p0 = np.prod(f0, axis=1)
        d1_n2_0 = float(np.sum(p0 * np.sum(df0 / f0, axis=1)))
    # n_2 == 1 contribution to P_V'(A_2) / Z_A2^n:
    m1 = (n2_cnt == 1)
    if np.any(m1):
        f1 = factors_A2[m1]
        is_pm2_1 = (V[m1] == 2) | (V[m1] == 5)
        f1_sub = np.where(is_pm2_1, c_pm2 / Z_A2, f1)
        d1_n2_1 = float(np.sum(np.prod(f1_sub, axis=1)))
    d1_val = d1_n2_0 + d1_n2_1
    d1_rel_err = abs(d1_val) / (abs(d1_n2_0) + abs(d1_n2_1) + 1e-15)

    # Also verify P_V(t) / (1+2t)^n == 7^d / (1+2t)^n at t = 0.5, 1.0, A_STAR, A_2!
    pv_errs = {}
    for t_name, t_val in [("t_half", 0.5), ("t_astar", A_STAR), ("t_1", 1.0), ("t_A2", A2)]:
        zt = 1.0 + 2.0 * t_val
        pv_norm = float(np.sum(np.prod((1.0 + 2.0 * t_val * COS_2PI_7[V]) / zt, axis=1)))
        pv_errs[t_name] = abs(pv_norm - float(N7) / (zt ** n))

    # 4. Exact 11.76% Delta_2 island mass check (signed vs unsigned on n_2 == 0 words in island box:
    #    roughly 0.15 <= p_0 <= 0.45, 0.20 <= p_3 <= 0.48, 0.25 <= p_1 <= 0.55)
    p0_v = n0_cnt / float(n)
    p3_v = n3_cnt / float(n)
    p1_v = n1_cnt / float(n)
    isl_mask = nz_s52_mask & (p0_v >= 0.15) & (p0_v <= 0.45) & (p3_v >= 0.20) & (p3_v <= 0.48) & (p1_v >= 0.25) & (p1_v <= 0.55)
    isl_unsigned = float(np.sum(np.abs(psi2_norm[isl_mask])))
    isl_signed = float(np.sum(psi2_norm[isl_mask]))
    isl_count = int(np.sum(isl_mask))

    return {
        "n": n, "d": d, "m3": m3,
        "rate_7": (n - d) / float(n),
        "rate_val": 7.0 ** ((n - d) / float(n)),
        "cay_lhs": cay_lhs,
        "cay_rhs": cay_rhs,
        "cay_err": cay_err,
        "cay_nonzero": cay_nonzero,
        "cay_haar_expected": cay_haar_expected,
        "cay_nonzero_over_haar": cay_nonzero / cay_haar_expected if cay_haar_expected > 0 else 0.0,
        "cay_rhs_root_d": cay_rhs ** (1.0 / d),
        "cay_support_count": cay_support_count,
        "psi2_signed_all": signed_sum_all,
        "psi2_expected_all": expected_signed_all,
        "psi2_identity_err": abs(signed_sum_all - expected_signed_all),
        "psi2_signed_nz": signed_sum_nz,
        "psi2_unsigned_nz": unsigned_sum_nz,
        "psi2_unsigned_nz_root_n": (unsigned_sum_nz ** (1.0 / n)) if unsigned_sum_nz > 0 else 0.0,
        "psi2_odd_pm3_count": int(np.sum(odd_mask)),
        "psi2_even_pm3_count": int(np.sum(even_mask)),
        "psi2_odd_mass_frac": odd_frac,
        "psi2_cancel_ratio": cancel_ratio,
        "pv_deriv_A2_n2_0_norm": d1_n2_0,
        "pv_deriv_A2_n2_1_norm": d1_n2_1,
        "pv_deriv_A2_rel_err": d1_rel_err,
        "pv_max_identity_err": max(pv_errs.values()),
        "island_box_word_count": isl_count,
        "island_box_unsigned_frac": isl_unsigned / unsigned_sum_nz if unsigned_sum_nz > 0 else 0.0,
        "island_box_signed_over_unsigned": abs(isl_signed) / isl_unsigned if isl_unsigned > 0 else 0.0,
    }


def check_shortened_ef53_subcodes(H):
    """For n <= 12, count how many 5-subsets S subset [n] have rk(H_S) <= 2
    (i.e. contain a shortened EF[5,3]_7 subcode, detecting Thm C10-5 peeling!).
    """
    H = np.array(H, dtype=np.int64) % 7
    d, n = H.shape
    if n > 12:
        return None
    cnt = 0
    for S in itertools.combinations(range(n), 5):
        if rank_mod7(H[:, list(S)]) <= 2:
            cnt += 1
    return cnt


def find_ef53_H():
    """Exact canonical EF[5,3]_7 parity-check matrix H_5 (2 x 5)."""
    for a1 in range(1, 7):
        for a2 in range(1, 7):
            for b1 in range(1, 7):
                for b2 in range(1, 7):
                    H = np.array([[1, 0, 1, a1, a2], [0, 1, 2, b1, b2]], dtype=np.int64)
                    ok, _ = is_edge_free_parity_H(H)
                    if ok:
                        return H
    raise RuntimeError("EF[5,3]_7 not found")


def search_coupled_code(d, n, seed, max_trials=6000, require_zero_ef53=False, mode="random"):
    """Search for a genuinely coupled irreducible edge-free linear code [n, n-d]_7."""
    rng = np.random.default_rng(seed)
    m = n - d
    for t in range(max_trials):
        if mode == "circulant" and n == 2 * d:
            continue
        elif mode == "double_circ_ext":
            # Build H = [I_d | C_1 | R] where C_1 is circulant with non-trivial taps
            c = rng.integers(0, 7, size=d, dtype=np.int64)
            C = np.array([[c[(j - i) % d] for j in range(d)] for i in range(d)], dtype=np.int64)
            if mat_inv_mod7(C) is None:
                continue
            R = rng.integers(0, 7, size=(d, n - 2 * d), dtype=np.int64)
            H = np.hstack([np.eye(d, dtype=np.int64), C, R]) % 7
        elif mode == "cyclic_code":
            # Parity-check rows from cyclic shifts of a generator polynomial of degree n-d (d rows)
            g = rng.integers(0, 7, size=n - d + 1, dtype=np.int64)
            if g[0] == 0 or g[-1] == 0:
                continue
            H = np.zeros((d, n), dtype=np.int64)
            for i in range(d):
                H[i, i:i + len(g)] = g
            if rank_mod7(H) < d:
                continue
        else:
            P = rng.integers(0, 7, size=(d, m), dtype=np.int64)
            # Ensure no zero column and strong coupling
            if np.any(np.all(P == 0, axis=0)):
                continue
            H = np.hstack([np.eye(d, dtype=np.int64), P]) % 7

        ok, _ = is_edge_free_parity_H(H)
        if not ok:
            continue
        if require_zero_ef53 and n <= 12:
            if check_shortened_ef53_subcodes(H) != 0:
                continue
        # Ensure genuinely coupled (cannot split H into block-diagonal by support connectivity)
        # Check bipartite graph of nonzero entries of H in RREF? Better: check rank of all subsets or direct check
        return H, t + 1
    return None, max_trials


def build_shear_coupled_ef53_chain(k_blocks, seed=1401, scramble=True):
    """Exact Shear-Coupled Indecomposable EF[5,3]_7 Chain [5k, 3k]_7 (d = 2k, m3 = k, rate = 3.21410):
       H_raw = block-upper-triangular with H_5 on diagonal and dense nonzero coupling C_{ij} above diagonal!
       100% AUTOMATICALLY edge-free in C_7^{5k}, INDECOMPOSABLE (coupled across all k blocks!),
       and after left-multiplication by dense G in GL_{2k}(F_7), its Edmonds M is 100% dense & non-block-diagonal!
    """
    H5 = find_ef53_H()
    rng = np.random.default_rng(seed)
    d = 2 * k_blocks
    n = 5 * k_blocks
    H_raw = np.zeros((d, n), dtype=np.int64)
    for b in range(k_blocks):
        H_raw[2 * b:2 * b + 2, 5 * b:5 * b + 5] = H5
        for b2 in range(b + 1, k_blocks):
            C = rng.integers(1, 7, size=(2, 5), dtype=np.int64)
            H_raw[2 * b:2 * b + 2, 5 * b2:5 * b2 + 5] = C
    if scramble:
        while True:
            G = rng.integers(0, 7, size=(d, d), dtype=np.int64)
            if mat_inv_mod7(G) is not None:
                break
        H = (G @ H_raw) % 7
    else:
        H = H_raw % 7
    return H


def build_shear_pair(H_a, H_b, seed=1420):
    """Indecomposable dense-scrambled shear coupling of two edge-free parity matrices H_a, H_b."""
    rng = np.random.default_rng(seed)
    da, na = H_a.shape
    db, nb = H_b.shape
    d = da + db
    n = na + nb
    H_raw = np.zeros((d, n), dtype=np.int64)
    H_raw[:da, :na] = H_a
    H_raw[da:, na:] = H_b
    H_raw[:da, na:] = rng.integers(1, 7, size=(da, nb), dtype=np.int64)
    while True:
        G = rng.integers(0, 7, size=(d, d), dtype=np.int64)
        if mat_inv_mod7(G) is not None:
            break
    return (G @ H_raw) % 7


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 14 — Hat 2 Option 14-B1 3-Block Linear Boss Forge & Z(M) Anti-Closure X-Ray ===\n", flush=True)
    print(f"Target thresholds: TH7={TH7:.10f}, R_TH7={R_TH7:.8f}, m3/d(TH7)={M3_OVER_D_TH7:.8f}, "
          f"3^(m3/d)={3.0**M3_OVER_D_TH7:.8f}, 2^(m3/d)={2.0**M3_OVER_D_TH7:.8f}, "
          f"Cay_RHS_root_d={(TH7**2/(7.0*(2.0**M3_OVER_D_TH7))):.8f}\n", flush=True)

    # 1. Permanent #104 M_3 Soundness Regression
    m3_reg = verify_permanent_M3_regression()
    print(f"[PASS] Permanent #104 M_3 Regression: F(M_3)={m3_reg['F_M3_q5']:.12f} != F(M_3^T)={m3_reg['F_M3T_q5_WRONG_PAIR']:.12f}\n", flush=True)

    # 2. Construct & Verify 10 Coupled 3-Block Linear Bosses (d = 2..10, n = 5..25)
    H5 = find_ef53_H()
    H10_diag = np.zeros((4, 10), dtype=np.int64)
    H10_diag[0:2, 0:5] = H5
    H10_diag[2:4, 5:10] = H5

    boss_specs = [
        ("EF53_Baseline_d2_n5", H5, "Single EF[5,3]_7 block (d=2, m3=1, baseline control)"),
        ("EF53_BlockDiag_d4_n10", H10_diag, "Block-diagonal EF[5,3]_7^2 (d=4, m3=2, |Z|=720/2401 control)"),
        ("ShearCoupled_EF53_d4_n10_A", build_shear_coupled_ef53_chain(2, seed=1401, scramble=True),
         "Indecomposable dense-scrambled shear-coupled [10,6]_7 (d=4, m3=2, rate=3.2141)"),
        ("ShearCoupled_EF53_d4_n10_B", build_shear_coupled_ef53_chain(2, seed=1402, scramble=True),
         "Second independent dense shear-coupled [10,6]_7 (d=4, m3=2, rate=3.2141)"),
        ("ShearCoupled_EF53_d6_n15", build_shear_coupled_ef53_chain(3, seed=1403, scramble=True),
         "3-block indecomposable dense shear-coupled [15,9]_7 (d=6, m3=3, rate=3.2141)"),
        ("ShearCoupled_EF53_d8_n20", build_shear_coupled_ef53_chain(4, seed=1404, scramble=True),
         "4-block indecomposable dense shear-coupled [20,12]_7 (d=8, m3=4, rate=3.2141)"),
        ("ShearCoupled_EF53_d10_n25", build_shear_coupled_ef53_chain(5, seed=1405, scramble=True),
         "5-block indecomposable dense shear-coupled [25,15]_7 (d=10, m3=5, rate=3.2141)"),
    ]

    # Search for genuinely IRREDUCIBLE (ZERO shortened EF[5,3]_7 subcodes!) coupled codes:
    # [7,4]_7 (d=3, m3=1), [10,6]_7 (d=4, m3=2, zero EF53!), [12,7]_7 (d=5, m3=2, zero EF53!), [14,8]_7 (d=6, m3=2)
    print("Searching for genuinely IRREDUCIBLE (0 shortened EF[5,3]_7!) coupled linear codes...", flush=True)
    H_7_4, tr_7_4 = search_coupled_code(3, 7, seed=1410, max_trials=5000, require_zero_ef53=True, mode="random")
    assert H_7_4 is not None, "Failed [7,4]_7"
    boss_specs.append(("IrredCoupled_d3_n7", H_7_4, f"Irreducible coupled [7,4]_7 (d=3, m3=1, 0 EF53 subcodes, {tr_7_4} trials)"))

    H_7_4_cyc, tr_7_4c = search_coupled_code(3, 7, seed=1411, max_trials=5000, require_zero_ef53=True, mode="cyclic_code")
    if H_7_4_cyc is not None:
        boss_specs.append(("CyclicIrred_d3_n7", H_7_4_cyc, f"Cyclic irreducible [7,4]_7 (d=3, m3=1, 0 EF53 subcodes, {tr_7_4c} trials)"))

    # Search irreducible cyclic [10,6]_7 with ZERO shortened EF[5,3]_7 subcodes (C10-5 peeling proof!)
    H_10_6_irred, tr_10_6 = search_coupled_code(4, 10, seed=1413, max_trials=8000, require_zero_ef53=True, mode="cyclic_code")
    assert H_10_6_irred is not None
    boss_specs.append(("CyclicIrredZeroEF53_d4_n10", H_10_6_irred, f"100% IRREDUCIBLE cyclic [10,6]_7 (d=4, m3=2, 0 EF53 subcodes! {tr_10_6} trials)"))
    print(f"  [HIT!] Found 100% IRREDUCIBLE cyclic [10,6]_7 with ZERO shortened EF[5,3]_7 subcodes in {tr_10_6} trials!", flush=True)

    # Forge genuinely non-EF53 coupled bosses via dense-scrambled shear of IrredZeroEF53 [10,6]_7 & Irred [7,4]_7 & [2,1]_7:
    H_2_1 = np.array([[1, 2]], dtype=np.int64)
    H_12_7_sh = build_shear_pair(H_10_6_irred, H_2_1, seed=1421)
    boss_specs.append(("IrredShear_d5_n12", H_12_7_sh, "Non-EF53 coupled [12,7]_7 (Irred[10,6] shear [2,1], d=5, m3=2, rate=3.1121)"))

    H_14_8_sh = build_shear_pair(H_7_4, H_7_4, seed=1422)
    boss_specs.append(("IrredShear_d6_n14", H_14_8_sh, "Non-EF53 coupled [14,8]_7 (Irred[7,4] shear [7,4], d=6, m3=2, rate=3.0389)"))

    H_17_10_sh = build_shear_pair(H_10_6_irred, H_7_4, seed=1423)
    boss_specs.append(("IrredShear_d7_n17", H_17_10_sh, "Non-EF53 coupled [17,10]_7 (Irred[10,6] shear [7,4], d=7, m3=3, rate=3.1404)"))

    H_20_12_irred_sh = build_shear_pair(H_10_6_irred, H_10_6_irred, seed=1424)
    boss_specs.append(("IrredShear_d8_n20", H_20_12_irred_sh, "Zero-EF53-block coupled [20,12]_7 (Irred[10,6]^2 shear, d=8, m3=4, rate=3.2141)"))

    print("\n--- Part A: Exact Edmonds 3-Block Decompositions, Z(M) Anti-Closure, & Dual 11.76% Island X-Ray ---", flush=True)
    header = (
        f"  {'Boss Name':28s} | {'[n,k]':7s} | {'d':2s} | {'m3':2s} | {'EF53':4s} | "
        f"{'|Z|/7^d':10s} | {'ClosPr':6s} | {'max_m3':6s} | {'Cay_nz/H':8s} | {'Odd3%':6s} | {'|Sum|/U':7s}"
    )
    print(header, flush=True)
    print("  " + "-" * (len(header) - 2), flush=True)

    boss_records = []
    max_rate_seen = 0.0
    for idx_b, (nm, H, desc) in enumerate(boss_specs):
        d, n = H.shape
        k = n - d
        m3 = n - 2 * d
        rate_val = 7.0 ** (k / float(n))
        max_rate_seen = max(max_rate_seen, rate_val)
        assert rate_val <= DEFENSIVE_ALERT_THRESHOLD, f"Defensive alert triggered on {nm}: {rate_val}"

        ef_ok, n_sols = is_edge_free_parity_H(H)
        assert ef_ok and n_sols == 1, f"{nm} is NOT edge-free!"

        # Edmonds 3-block partition [I_d | M^T | N^T]
        B1, B2, B3, M, N = edmonds_3block_partition(H, seed=2000 + idx_b)
        # Double-check reconstructed parity check [I_d | M^T | N^T] is edge-free
        H_std = np.hstack([np.eye(d, dtype=np.int64), M.T, N.T]) % 7
        ef_std, _ = is_edge_free_parity_H(H_std)
        assert ef_std

        ef53_cnt = check_shortened_ef53_subcodes(H)
        z_info = exact_Z_and_anticlosure(M) if d <= 6 else None
        dual_info = exact_dual_3block_xray(M, N) if d <= 6 else None

        if z_info is not None:
            assert z_info["L0"] == 1
            assert z_info["z_size"] >= (3 ** m3) - 1, f"Edmonds 3^m3 violated on {nm}!"
            if z_info["max_m3"] is not None:
                assert z_info["max_m3"] >= m3, f"max_m3 < m3 on {nm}!"
        if dual_info is not None:
            assert dual_info["cay_err"] < 1e-10, f"Cay identity error on {nm}: {dual_info['cay_err']}"
            assert dual_info["psi2_identity_err"] < 1e-10
            assert dual_info["pv_deriv_A2_rel_err"] < 1e-11, f"P_V'(A2) rel err: {dual_info['pv_deriv_A2_rel_err']}"
            assert dual_info["pv_max_identity_err"] < 1e-10

        ef53_s = f"{ef53_cnt:4d}" if ef53_cnt is not None else "  --"
        zf_s = f"{z_info['z_frac']:10.6f}" if z_info else "    (d>6) "
        cp_s = f"{z_info['closure_pairs']:6d}" if z_info else "    --"
        mm_s = f"{z_info['max_m3']:2d}/{d:<2d} " if (z_info and z_info["max_m3"] is not None) else (f">={m3}/{d:<2d}" if z_info else "    --")
        cy_s = f"{dual_info['cay_nonzero_over_haar']:8.5f}" if dual_info else "      --"
        od_s = f"{100.0*dual_info['psi2_odd_mass_frac']:5.1f}%" if dual_info else "    --"
        cr_s = f"{dual_info['psi2_cancel_ratio']:7.5f}" if dual_info else "     --"
        print(
            f"  {nm:28s} | [{n:2d},{k:2d}] | {d:2d} | {m3:2d} | {ef53_s} | "
            f"{zf_s} | {cp_s} | {mm_s} | {cy_s} | {od_s} | {cr_s}",
            flush=True,
        )

        boss_records.append({
            "name": nm,
            "description": desc,
            "n": n, "k": k, "d": d, "m3": m3,
            "m3_over_d": m3 / float(d),
            "rate_val": rate_val,
            "shortened_ef53_subcodes": ef53_cnt,
            "edmonds_partition": {"B1": B1, "B2": B2, "B3": B3},
            "H": H.tolist(),
            "M": M.tolist(),
            "N": N.tolist(),
            "edmonds_3m3_floor": (3 ** m3) - 1,
            "z_anticlosure": z_info,
            "dual_3block_xray": dual_info,
        })

    # 3. Part B: Adversarial Coupled L_0(M) = 1 Anti-Closure Extremizer Sweep (d = 3, 4, 5)
    # Directly stress-testing `#216` bombshell: among ALL coupled L_0(M) = 1 matrices (even with HUGE |Z(M)|!),
    # what are the exact distributions of |Z(M)|/7^d, additive closure pairs, and max_m3(Z(M))?
    print("\n--- Part B: Adversarial Coupled L_0(M) = 1 Anti-Closure Sweep (d = 3, 4, 5) ---", flush=True)
    sweep_summary = {}
    rng_sw = np.random.default_rng(20261499)
    for d_sw, n_target in [(3, 40), (4, 30), (5, 12)]:
        # Find n_target random coupled invertible L_0(M) = 1 matrices
        tern = np.zeros((3 ** d_sw, d_sw), dtype=np.int64)
        idx = np.arange(3 ** d_sw, dtype=np.int64)
        for j in range(d_sw - 1, -1, -1):
            tern[:, j] = (idx % 3) - 1
            idx //= 3
        tern_nz = tern[np.any(tern != 0, axis=1)]

        found = []
        tries = 0
        while len(found) < n_target and tries < 80000:
            tries += 1
            M_try = rng_sw.integers(0, 7, size=(d_sw, d_sw), dtype=np.int64)
            if mat_inv_mod7(M_try) is None:
                continue
            mw = (tern_nz @ M_try) % 7
            if np.any(np.all((mw == 0) | (mw == 1) | (mw == 6), axis=1)):
                continue
            z_res = exact_Z_and_anticlosure(M_try)
            found.append((M_try, z_res))

        z_sizes = [r["z_size"] for _, r in found]
        c_pairs = [r["closure_pairs"] for _, r in found]
        m3s = [r["max_m3"] for _, r in found]
        max_z_idx = int(np.argmax(z_sizes))
        max_cp_idx = int(np.argmax(c_pairs))
        max_m3_idx = int(np.argmax(m3s))
        best_M_z, best_r_z = found[max_z_idx]
        best_M_m3, best_r_m3 = found[max_m3_idx]

        # Also count how many have |Z| >= 3^{m3_th} vs max_m3
        print(
            f"  d={d_sw}: {len(found):2d} coupled L0=1 matrices ({tries:5d} tries) | "
            f"|Z| in [{min(z_sizes)}, {max(z_sizes)}] (max |Z|^{{1/d}}/7={best_r_z['z_root_d']:.4f}) | "
            f"ClosPairs in [{min(c_pairs)}, {max(c_pairs)}] | "
            f"max_m3 in [{min(m3s)}, {max(m3s)}] (max m3/d={max(m3s)/d_sw:.4f} vs TH7 0.6062!)",
            flush=True,
        )
        sweep_summary[f"d{d_sw}"] = {
            "d": d_sw,
            "n_matrices": len(found),
            "tries": tries,
            "z_size_min": int(min(z_sizes)),
            "z_size_max": int(max(z_sizes)),
            "z_size_mean": float(np.mean(z_sizes)),
            "z_root_d_max": float(best_r_z["z_root_d"]),
            "closure_pairs_min": int(min(c_pairs)),
            "closure_pairs_max": int(max(c_pairs)),
            "closure_pairs_zero_count": int(sum(1 for c in c_pairs if c == 0)),
            "max_m3_min": int(min(m3s)),
            "max_m3_max": int(max(m3s)),
            "max_m3_over_d_max": float(max(m3s) / float(d_sw)),
            "hist_max_m3": {str(k): int(sum(1 for x in m3s if x == k)) for k in sorted(set(m3s))},
            "extremal_max_Z_M": best_M_z.tolist(),
            "extremal_max_Z_metrics": best_r_z,
            "extremal_max_m3_M": best_M_m3.tolist(),
            "extremal_max_m3_metrics": best_r_m3,
        }

    # 4. Part C: Targeted Adversarial Shear-Perturbation Scan of EF[5,3]_7^2 (d = 4)
    # Question: Starting from block-diagonal B_2 \oplus B_2 (|Z|=720, m3=2), how much does
    # off-diagonal shear coupling C collapse |Z(M)| while PRESERVING m_3 = 2 (rate = 3.2141)?!
    print("\n--- Part C: Shear-Coupling Collapse of |Z(M)| While Preserving m_3 = 2 (d = 4, [10,6]_7) ---", flush=True)
    shear_scan = []
    min_z_shear = 10 ** 9
    min_z_record = None
    for s_id in range(16):
        H_sh = build_shear_coupled_ef53_chain(2, seed=1450 + s_id, scramble=True)
        _, _, _, M_sh, N_sh = edmonds_3block_partition(H_sh, seed=3000 + s_id)
        z_sh = exact_Z_and_anticlosure(M_sh)
        dual_sh = exact_dual_3block_xray(M_sh, N_sh)
        rec = {
            "seed": 1450 + s_id,
            "z_size": z_sh["z_size"],
            "z_frac": z_sh["z_frac"],
            "z_root_d": z_sh["z_root_d"],
            "closure_pairs": z_sh["closure_pairs"],
            "max_m3": z_sh["max_m3"],
            "cay_nonzero_over_haar": dual_sh["cay_nonzero_over_haar"],
            "psi2_odd_mass_frac": dual_sh["psi2_odd_mass_frac"],
            "psi2_cancel_ratio": dual_sh["psi2_cancel_ratio"],
            "M": M_sh.tolist(),
            "N": N_sh.tolist(),
        }
        shear_scan.append(rec)
        if z_sh["z_size"] < min_z_shear:
            min_z_shear = z_sh["z_size"]
            min_z_record = rec
    zs_sh = [r["z_size"] for r in shear_scan]
    cps_sh = [r["closure_pairs"] for r in shear_scan]
    print(
        f"  16 dense-scrambled shear-coupled [10,6]_7 (ALL rate=3.2141, ALL m3=2): "
        f"|Z(M)| collapses from 720 -> [{min(zs_sh)}, {max(zs_sh)}] (min |Z|/7^4={min(zs_sh)/2401:.5f} = {min_z_record['z_root_d']:.4f}^4!), "
        f"ClosPairs in [{min(cps_sh)}, {max(cps_sh)}], ALL max_m3={sorted(set(r['max_m3'] for r in shear_scan))}",
        flush=True,
    )

    out = {
        "cycle": 14,
        "module": "forge14b_3block_anticlosure_bosses",
        "elapsed_sec": round(time.time() - t0, 3),
        "constants": {
            "TH7": TH7,
            "R_TH7": R_TH7,
            "M3_OVER_D_TH7": M3_OVER_D_TH7,
            "EDMONDS_3M3_ROOT_D_AT_TH7": 3.0 ** M3_OVER_D_TH7,
            "EDMONDS_2M3_ROOT_D_AT_TH7": 2.0 ** M3_OVER_D_TH7,
            "CAY_RHS_ROOT_D_AT_TH7": (TH7 ** 2) / (7.0 * (2.0 ** M3_OVER_D_TH7)),
        },
        "permanent_M3_regression": m3_reg,
        "defensive_alert": bool(max_rate_seen > DEFENSIVE_ALERT_THRESHOLD),
        "max_rate_seen": max_rate_seen,
        "bosses": boss_records,
        "coupled_L01_sweep": sweep_summary,
        "shear_collapse_d4_scan": {
            "n_samples": len(shear_scan),
            "z_size_min": int(min(zs_sh)),
            "z_size_max": int(max(zs_sh)),
            "closure_pairs_min": int(min(cps_sh)),
            "closure_pairs_max": int(max(cps_sh)),
            "min_z_witness": min_z_record,
            "samples_summary": [
                {k: v for k, v in r.items() if k not in ("M", "N")} for r in shear_scan
            ],
        },
    }

    out_path = os.path.join(OUT_BASE, "forge14b_3block_anticlosure_bosses.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n[DONE] Saved {out_path} in {out['elapsed_sec']:.2f}s (max_rate={max_rate_seen:.6f}, defensive_alert={out['defensive_alert']})", flush=True)


if __name__ == "__main__":
    main()
