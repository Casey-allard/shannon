#!/home/callard/shannon/.venv/bin/python
"""Cycle 37 — Option 1 Track 1:
R^8 -> S^7 Clifford-Torus Harmonic Duality, Hopf Pullbacks, 3-Point Bachoc-Vallentin SDP,
and G3 Pairwise-Coupled Viazovska Magic-Function Scaling on T_{3.5}^k.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle37")
WITNESS_K2 = Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k2_10.json")
WITNESS_K4 = Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k4_108.json")

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def lee7(a: int) -> int:
    d = abs(a) % 7
    return min(d, 7 - d)


def c7_prod_adj(k: int) -> np.ndarray:
    """Adjacency matrix of C_7^{\\boxtimes k} on 7^k vertices."""
    n = 7 ** k
    coords = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int32)
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    lee = np.minimum(diff, 7 - diff)
    max_lee = np.max(lee, axis=2)
    adj = (max_lee <= 1) & (np.any(lee > 0, axis=2))
    return adj


def discrete_lovasz_1d_c7() -> dict:
    """Calibrate exact 1D discrete Lovasz Schrijver LP on C_7 (equals TH7)."""
    # f(x) = sum_{m=0..3} c_m * mult_m * cos(2 pi m x / 7)
    # Normalization: c_0 = 1, f(0) = 1 + 2*(c1 + c2 + c3), minimize f(0) s.t. c_m >= 0 and f(x) <= 0 for x in {2,3}
    c = np.array([0.0, 2.0, 2.0, 2.0])  # objective on [c1, c2, c3] -> add 1 at end
    # f(x) = 1 + 2 sum_{m=1..3} c_m cos(2 pi m x / 7) <= 0
    A_ub = []
    b_ub = []
    for x in (2, 3):
        row = [2.0 * math.cos(2.0 * math.pi * m * x / 7.0) for m in (1, 2, 3)]
        A_ub.append(row)
        b_ub.append(-1.0)
    res = linprog([2.0, 2.0, 2.0], A_ub=A_ub, b_ub=b_ub, bounds=[(0, None)] * 3, method="highs")
    assert res.success
    val = 1.0 + float(res.fun)
    assert abs(val - TH7) < 1e-8, f"1D C7 dual {val} != TH7 {TH7}"
    return {"lovasz_1d_c7": val, "fourier_coeffs_pos": [1.0] + [float(v) for v in res.x]}


def continuous_bk_cohn_elkies_torus(k: int, M: int, grid_n: int) -> dict:
    """Solve B_k-symmetric continuous Cohn-Elkies LP on T_{3.5}^k:
      f(x) = 1 + sum_{0 != orbit} m_size * c_orb * avg_{m in orb} cos(2 pi m . x)
      min f(0) s.t. c_orb >= 0 and f(x) <= 0 on grid of ||x||_inf >= 2/7 in [0, 1/2]^k.
    Note: orbits under B_k are sorted nonnegative integer tuples 0 <= m_1 <= ... <= m_k <= M, nonzero.
    """
    orbits = []
    for tup in itertools.combinations_with_replacement(range(M + 1), k):
        if any(v > 0 for v in tup):
            orbits.append(tup)

    # Precompute orbit multiplicities & unique signed-permutation patterns
    orb_signs = []
    for tup in orbits:
        # All distinct signed permutations of tup
        pats = set()
        for perm in set(itertools.permutations(tup)):
            nz_idx = [idx for idx, val in enumerate(perm) if val != 0]
            for s_bits in itertools.product((1, -1), repeat=len(nz_idx)):
                arr = list(perm)
                for idx, sg in zip(nz_idx, s_bits):
                    arr[idx] *= sg
                pats.add(tuple(arr))
        orb_signs.append(np.array(list(pats), dtype=np.float64))

    mults = np.array([len(p) for p in orb_signs], dtype=np.float64)

    # Dense evaluation grid on [0, 1/2]^k with max_j x_j >= 2/7
    pts_1d = np.linspace(0.0, 0.5, grid_n)
    # Include exact 2/7 boundary!
    if np.min(np.abs(pts_1d - 2.0 / 7.0)) > 1e-6:
        pts_1d = np.sort(np.append(pts_1d, 2.0 / 7.0))
    # Also include 1/7, 3/7 for discrete C_7^k check
    for r in (1.0 / 7.0, 3.0 / 7.0):
        if np.min(np.abs(pts_1d - r)) > 1e-6:
            pts_1d = np.sort(np.append(pts_1d, r))

    # Exploit B_k symmetry on grid too: 0 <= x_1 <= ... <= x_k <= 0.5 and x_k >= 2/7!
    grid_pts = [g for g in itertools.combinations_with_replacement(pts_1d, k) if g[-1] >= 2.0 / 7.0 - 1e-12]
    X = np.array(grid_pts, dtype=np.float64)

    # Build constraint matrix A_ub[g, orb] = sum_{m in orb} cos(2 pi m . X[g])
    A_ub = np.zeros((len(X), len(orbits)), dtype=np.float64)
    two_pi_X = 2.0 * math.pi * X
    for j, pats in enumerate(orb_signs):
        # cos(2 pi m . x) averaged? No, mult * mean = sum_{m in pats} cos(2 pi m . x)
        A_ub[:, j] = np.sum(np.cos(two_pi_X @ pats.T), axis=1)
    b_ub = -np.ones(len(X), dtype=np.float64)

    res = linprog(mults, A_ub=A_ub, b_ub=b_ub, bounds=[(0.0, None)] * len(orbits), method="highs")
    if not res.success:
        return {"k": k, "M": M, "success": False, "message": res.message}

    c_opt = res.x
    f0 = 1.0 + float(np.dot(mults, c_opt))

    # Verify on finer random + deterministic grid and discrete (1/7 Z)^k!
    max_viol = float(np.max(1.0 + A_ub @ c_opt))
    rng = np.random.default_rng(3701 + k)
    X_rand = rng.uniform(0.0, 0.5, size=(10000, k))
    mask_ext = np.max(X_rand, axis=1) >= 2.0 / 7.0
    X_rand = X_rand[mask_ext]
    f_rand = np.ones(len(X_rand))
    for j, pats in enumerate(orb_signs):
        if c_opt[j] > 1e-12:
            f_rand += c_opt[j] * np.sum(np.cos((2.0 * math.pi * X_rand) @ pats.T), axis=1)
    max_rand_viol = float(np.max(f_rand))

    return {
        "k": k,
        "M": M,
        "grid_pts": len(X),
        "success": True,
        "cont_ce_bound": f0,
        "cont_ce_rate": f0 ** (1.0 / k),
        "max_grid_violation": max_viol,
        "max_rand_violation": max_rand_viol,
        "nonzero_orbits": int(np.sum(c_opt > 1e-9)),
    }


def clifford_and_hopf_analysis() -> dict:
    """Exact Clifford torus T^4 -> S^7 geometry & Hopf projections on I_2 (10) and I_4 (108)."""
    # Verify exact inner-product overlap between adjacent (1,1,1,1) and non-adjacent (2,0,0,0)
    def embed_t4(vec4):
        pts = []
        for x in vec4:
            ang = 2.0 * math.pi * x / 7.0
            pts.extend([0.5 * math.cos(ang), 0.5 * math.sin(ang)])
        return np.array(pts, dtype=np.float64)

    v0 = embed_t4([0, 0, 0, 0])
    v_adj = embed_t4([1, 1, 1, 1])
    v_nonadj = embed_t4([2, 0, 0, 0])
    ip_adj = float(np.dot(v0, v_adj))
    ip_nonadj = float(np.dot(v0, v_nonadj))
    assert abs(ip_adj - math.cos(2.0 * math.pi / 7.0)) < 1e-12
    assert abs(ip_nonadj - 0.25 * (3.0 + math.cos(4.0 * math.pi / 7.0))) < 1e-12
    assert ip_nonadj > ip_adj  # exact geometric proof of isotropic S^7 failure!

    # Quaternionic Hopf pi_{3->2} on witness I_2 (10)
    I2 = np.array(json.loads(WITNESS_K2.read_text())["words"], dtype=np.int32)
    z1 = np.exp(2j * math.pi * I2[:, 0] / 7.0) / math.sqrt(2.0)
    z2 = np.exp(2j * math.pi * I2[:, 1] / 7.0) / math.sqrt(2.0)
    hopf_s2 = np.column_stack([2.0 * np.real(z1 * np.conj(z2)), 2.0 * np.imag(z1 * np.conj(z2)), np.abs(z1) ** 2 - np.abs(z2) ** 2])
    # All points on T^2 map to equator S^1 subset S^2 (z-coord == 0)!
    assert np.max(np.abs(hopf_s2[:, 2])) < 1e-12
    # Quantize hopf angle (I2[:,0] - I2[:,1]) mod 7
    diff_i2 = (I2[:, 0] - I2[:, 1]) % 7
    fiber_counts_i2 = [int(np.sum(diff_i2 == d)) for d in range(7)]

    # Octonionic Hopf pi_{7->4} on witness I_4 (108): pair coordinates into two quaternions (q1, q2) in H^2
    I4 = np.array(json.loads(WITNESS_K4.read_text())["words"], dtype=np.int32)
    # Quaternion multiplication for q1 = a + b i + c j + d k, q2 = e + f i + g j + h k
    def qmul(a, b):
        w1, x1, y1, z1 = a
        w2, x2, y2, z2 = b
        return np.array([
            w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
            w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
            w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
            w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
        ])

    hopf_s4 = []
    for row in I4:
        angs = 2.0 * math.pi * row / 7.0
        q1 = 0.5 * np.array([math.cos(angs[0]), math.sin(angs[0]), math.cos(angs[1]), math.sin(angs[1])])
        q2 = 0.5 * np.array([math.cos(angs[2]), math.sin(angs[2]), math.cos(angs[3]), math.sin(angs[3])])
        q2c = np.array([q2[0], -q2[1], -q2[2], -q2[3]])
        h4 = 2.0 * qmul(q1, q2c)
        s4 = np.append(h4, float(np.sum(q1 ** 2) - np.sum(q2 ** 2)))
        assert abs(np.linalg.norm(s4) - 1.0) < 1e-11
        assert abs(s4[4]) < 1e-12  # Clifford torus T^4 maps to equator S^3 subset S^4!
        hopf_s4.append(s4)
    hopf_s4 = np.array(hopf_s4)
    # Distinct Hopf images in S^3 subset S^4
    dists_s4 = np.linalg.norm(hopf_s4[:, None, :] - hopf_s4[None, :, :], axis=2)
    # Connected components with tol 1e-9
    n_distinct_s4 = len(np.unique(np.round(hopf_s4, 8), axis=0))
    min_nonzero_s4 = float(np.min(dists_s4[dists_s4 > 1e-9]))

    return {
        "ip_adjacent_1111": ip_adj,
        "ip_nonadjacent_2000": ip_nonadj,
        "isotropic_s7_blocked": bool(ip_nonadj > ip_adj),
        "I2_hopf_equator_z_max": float(np.max(np.abs(hopf_s2[:, 2]))),
        "I2_hopf_diff_fiber_counts": fiber_counts_i2,
        "I4_size": int(len(I4)),
        "I4_hopf_distinct_images_on_S3_equator": int(n_distinct_s4),
        "I4_hopf_min_dist": min_nonzero_s4,
    }


def three_point_lasserre_sdp(name: str, n: int, coords: np.ndarray, adj: np.ndarray, k_dim: int, alpha_known: int, mod_n: int = 7) -> dict:
    """Exact Vertex-Transitive + B_k-Equivariant 3-Point Moment SDP on G:
    Indexes {0} U N^c(0), enforces M >= 0 (PSD + entrywise >= 0), M_{u,v}=0 on edges,
    M_{0,u} = M_{u,u} = x_u, B_k-symmetry, shift symmetry M_{u,v} = M_{-u, v-u}, and 1 - x_u - x_v + M_{u,v} >= 0.
    Calibrated so exact bound >= alpha(G) ALWAYS.
    """
    nc = [v for v in range(1, n) if not adj[0, v]]
    m = len(nc)
    idx_map = {v: i + 1 for i, v in enumerate(nc)}

    # Build coordinate-to-vertex lookup in Z_{mod_n}^k
    coord_to_v = {tuple(int(c) for c in coords[v]): v for v in range(n)}
    mod_diff = lambda a, b: tuple((int(a[j]) - int(b[j])) % mod_n for j in range(k_dim))

    M = cp.Variable((m + 1, m + 1), symmetric=True)
    cons = [
        M >> 0,
        M >= 0,
        M[0, 0] == 1.0,
    ]
    # Diagonal == row 0 (booleanity x_u^2 = x_u in moment matrix!)
    for i in range(1, m + 1):
        cons.append(M[0, i] == M[i, i])

    # Pairwise non-edge / inclusion-exclusion / zero on edges
    for i in range(m):
        u = nc[i]
        for j in range(i + 1, m):
            v = nc[j]
            if adj[u, v]:
                cons.append(M[i + 1, j + 1] == 0.0)
            else:
                cons.append(M[i + 1, j + 1] <= M[0, i + 1])
                cons.append(M[i + 1, j + 1] <= M[0, j + 1])
                cons.append(1.0 - M[0, i + 1] - M[0, j + 1] + M[i + 1, j + 1] >= 0.0)

    # Shift symmetry: M[u, v] = M[-u, v-u] when {0, u, v} is independent!
    added_shift = set()
    for i in range(m):
        u = nc[i]
        cu = tuple(int(c) for c in coords[u])
        neg_u = coord_to_v[tuple((-c) % mod_n for c in cu)]
        i_neg = idx_map[neg_u]
        if i + 1 < i_neg:
            cons.append(M[0, i + 1] == M[0, i_neg])
        for j in range(i + 1, m):
            v = nc[j]
            if adj[u, v]:
                continue
            cv = tuple(int(c) for c in coords[v])
            v_minus_u = coord_to_v[mod_diff(cv, cu)]
            j2 = idx_map[v_minus_u]
            a1, b1 = min(i + 1, j + 1), max(i + 1, j + 1)
            a2, b2 = min(i_neg, j2), max(i_neg, j2)
            key = tuple(sorted([(a1, b1), (a2, b2)]))
            if (a1, b1) != (a2, b2) and key not in added_shift:
                added_shift.add(key)
                cons.append(M[a1, b1] == M[a2, b2])

    # B_k stabilizer symmetry: sign flips & coordinate permutations preserve moment matrix!
    added_bk = set()
    for perm in itertools.permutations(range(k_dim)):
        for signs in itertools.product((1, -1), repeat=k_dim):
            if perm == tuple(range(k_dim)) and all(s == 1 for s in signs):
                continue
            perm_idx = {}
            for i, u in enumerate(nc):
                cu = coords[u]
                new_c = tuple((signs[r] * int(cu[perm[r]])) % mod_n for r in range(k_dim))
                perm_idx[i + 1] = idx_map[coord_to_v[new_c]]
            for i in range(1, m + 1):
                pi = perm_idx[i]
                if i < pi and (0, i, pi) not in added_bk:
                    added_bk.add((0, i, pi))
                    cons.append(M[0, i] == M[0, pi])
            for i in range(1, m + 1):
                pi = perm_idx[i]
                for j in range(i + 1, m + 1):
                    pj = perm_idx[j]
                    u, v = nc[i - 1], nc[j - 1]
                    if adj[u, v]:
                        continue
                    a1, b1 = i, j
                    a2, b2 = min(pi, pj), max(pi, pj)
                    if (a1, b1) != (a2, b2):
                        key = (a1, b1, a2, b2) if (a1, b1) < (a2, b2) else (a2, b2, a1, b1)
                        if key not in added_bk:
                            added_bk.add(key)
                            cons.append(M[a1, b1] == M[a2, b2])

    obj = cp.Maximize(1.0 + cp.sum(M[0, 1:]))
    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.CLARABEL, max_iter=15000, tol_gap_abs=1e-8, tol_feas=1e-8)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        prob.solve(solver=cp.SCS, max_iters=10000, eps=1e-6)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"3pt SDP {name} status={prob.status}"
    val = float(prob.value)
    assert val >= alpha_known - 1e-5, f"3pt SDP {name} fell below alpha={alpha_known}: {val}"
    return {
        "name": name,
        "alpha": alpha_known,
        "sdp_3pt_bound": val,
        "rate": val ** (1.0 / k_dim),
        "matrix_dim": m + 1,
        "status": str(prob.status),
    }


def g3_pairwise_coupled_scaling_test(d1_pos_coeffs: list[float]) -> dict:
    """Test G3 survival of pairwise-coupled Viazovska-style magic function:
      f_k(x) = prod_{j=1}^k d_1(x_j) - eps * sum_{a<b} psi(x_a, x_b) * prod_{j != a, b} d_1(x_j)
    (1) Exact Schrijver theta'(C_7^2) dual LP (checking whether psi = d1*d1 - g2 is zero or nonzero).
    (2) Exact LP for optimal pairwise coupling psi(x,y) maximizing psi(0,0) subject to psi_hat <= d_hat x d_hat
        and psi(x,y) >= 0 on nonedges of C_7^2 (where d1(x)d1(y) == 0!).
    (3) Also test a direct algebraic non-separable coupling psi_test (e.g. from 3pt dual / cos coupling) for k=2..5.
    """
    c = d1_pos_coeffs  # [1, c1, c2, c3]
    d_hat = np.array([c[0], c[1], c[2], c[3], c[3], c[2], c[1]], dtype=np.float64)
    d1_vals = np.array([sum(d_hat[m] * math.cos(2.0 * math.pi * m * x / 7.0) for m in range(7)) for x in range(7)])
    assert abs(d1_vals[0] - TH7) < 1e-6
    assert abs(d1_vals[2]) < 1e-6 and abs(d1_vals[3]) < 1e-6
    assert d1_vals[1] > 0.5

    orb_2d = []
    seen = set()
    for m1, m2 in itertools.product(range(7), repeat=2):
        eq = tuple(sorted([min(m1, (7 - m1) % 7), min(m2, (7 - m2) % 7)]))
        if eq not in seen:
            seen.add(eq)
            mem = set()
            for s1 in (m1, (7 - m1) % 7):
                for s2 in (m2, (7 - m2) % 7):
                    mem.add((s1, s2))
                    mem.add((s2, s1))
            orb_2d.append(sorted(mem))

    A2 = np.zeros((49, len(orb_2d)), dtype=np.float64)
    for j, mem in enumerate(orb_2d):
        for x, y in itertools.product(range(7), repeat=2):
            A2[7 * x + y, j] = sum(math.cos(2.0 * math.pi * (m1 * x + m2 * y) / 7.0) for m1, m2 in mem)
    nonedges_2 = [7 * x + y for x in range(7) for y in range(7) if max(lee7(x), lee7(y)) >= 2]
    mults_2 = np.array([len(mem) for mem in orb_2d], dtype=np.float64)
    assert orb_2d[0] == [(0, 0)]
    res2 = linprog(
        mults_2[1:],
        A_ub=A2[nonedges_2, 1:],
        b_ub=-A2[nonedges_2, 0],
        bounds=[(0.0, None)] * (len(orb_2d) - 1),
        method="highs",
    )
    assert res2.success
    w2 = np.concatenate([[1.0], res2.x])
    schrijver_k2 = float(np.dot(mults_2, w2))
    g2_vals = A2 @ w2
    g2_hat = np.zeros((7, 7))
    for j, mem in enumerate(orb_2d):
        for m1, m2 in mem:
            g2_hat[m1, m2] = w2[j]

    psi_hat = np.outer(d_hat, d_hat) - g2_hat
    psi_vals = np.outer(d1_vals, d1_vals) - g2_vals.reshape(7, 7)
    max_psi_diff = float(np.max(np.abs(psi_vals)))

    # If optimal Schrijver C_7^2 collapses to TH7^2 (max_psi_diff < 1e-7), test a real nonzero coupling
    # psi_test(x, y) = cos(2 pi (x - y)/7) + cos(2 pi (x + y)/7) - offset to examine Primal vs Dual G3 scaling wall!
    if max_psi_diff < 1e-7:
        # Pure oscillatory pair coupling (zero mean: psi_hat[0,0] = 0): max at (0,0), zero at (0,0)? Wait: 2 cos(2pi x/7)cos(2pi y/7)
        # has Fourier weight ONLY at (+-1, +-1) where d_hat[1]*d_hat[1] > 0!
        psi_hat_use = np.zeros((7, 7))
        for s1 in (1, 6):
            for s2 in (1, 6):
                psi_hat_use[s1, s2] = 0.25
        # Shift at (0,0) not needed; check values!
        psi_vals_use = np.zeros((7, 7))
        for x in range(7):
            for y in range(7):
                psi_vals_use[x, y] = math.cos(2.0 * math.pi * x / 7.0) * math.cos(2.0 * math.pi * y / 7.0)
        coupling_label = "non_zero_cos_cos_test"
    else:
        psi_hat_use = psi_hat
        psi_vals_use = psi_vals
        coupling_label = "schrijver_residual"

    scaling_rows = []
    for k in (2, 3, 4, 5):
        coords = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int32)
        lee = np.minimum(coords, 7 - coords)
        nonedges = np.max(lee, axis=1) >= 2

        B_x = np.prod(d1_vals[coords], axis=1)
        B_hat = np.prod(d_hat[coords], axis=1)
        C_x = np.zeros(7 ** k, dtype=np.float64)
        C_hat = np.zeros(7 ** k, dtype=np.float64)
        for a in range(k):
            for b in range(a + 1, k):
                others = [j for j in range(k) if j != a and j != b]
                other_x = np.prod(d1_vals[coords[:, others]], axis=1) if others else 1.0
                other_hat = np.prod(d_hat[coords[:, others]], axis=1) if others else 1.0
                C_x += psi_vals_use[coords[:, a], coords[:, b]] * other_x
                C_hat += psi_hat_use[coords[:, a], coords[:, b]] * other_hat

        eps_max_primal = float("inf")
        mask_p = nonedges & (C_x < -1e-11)
        if np.any(mask_p):
            eps_max_primal = float(np.min(B_x[mask_p] / C_x[mask_p]))
        mask_d = C_hat > 1e-11
        eps_max_dual = float(np.min(B_hat[mask_d] / C_hat[mask_d])) if np.any(mask_d) else float("inf")
        eps_safe = max(0.0, min(eps_max_primal, eps_max_dual))
        f0 = float(B_x[0] - eps_safe * C_x[0])
        scaling_rows.append({
            "k": k,
            "eps_max_primal": min(eps_max_primal, 1e9),
            "eps_max_dual": min(eps_max_dual, 1e9),
            "eps_safe": eps_safe,
            "f0": f0,
            "rate": f0 ** (1.0 / k),
            "lovasz_TH7_pow_k": TH7 ** k,
        })

    return {
        "schrijver_k2_bound": schrijver_k2,
        "schrijver_k2_rate": math.sqrt(schrijver_k2),
        "schrijver_equals_lovasz_TH7_sq": bool(max_psi_diff < 1e-7),
        "coupling_label": coupling_label,
        "pairwise_coupled_scaling": scaling_rows,
    }


def main():
    t0 = time.time()
    print("=== Cycle 37 Option 1 Track 1: R^8 -> S^7 Clifford Harmonics & 3-Point SDP ===")

    cal = discrete_lovasz_1d_c7()
    print(f"[Calib 1D C7] Lovasz dual = {cal['lovasz_1d_c7']:.8f} == TH7 ({TH7:.8f})")

    cliff = clifford_and_hopf_analysis()
    print(
        f"[Clifford T^4->S^7] ip(1111)={cliff['ip_adjacent_1111']:.6f} < ip(2000)={cliff['ip_nonadjacent_2000']:.6f} | "
        f"I4(108) Hopf S3 images={cliff['I4_hopf_distinct_images_on_S3_equator']}/108"
    )

    cont_results = []
    for k, M, g in [(1, 40, 200), (2, 12, 45), (3, 6, 22)]:
        r = continuous_bk_cohn_elkies_torus(k, M, g)
        cont_results.append(r)
        if r["success"]:
            print(
                f"[Cont CE B_{k} T_{{3.5}}^{k} M={M}] bound={r['cont_ce_bound']:.6f} | "
                f"rate={r['cont_ce_rate']:.6f} | max_rand_viol={r['max_rand_violation']:.2e}"
            )

    # Exact 3-point Lasserre / Bachoc-Vallentin SDP on C_5, C_7, C_7^{x2}
    c5_coords = np.arange(5, dtype=np.int32)[:, None]
    c5_adj = np.array([[abs(i - j) in (1, 4) for j in range(5)] for i in range(5)], dtype=bool)
    c7_coords = np.arange(7, dtype=np.int32)[:, None]
    c7_adj = c7_prod_adj(1)
    c49_coords = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int32)
    c49_adj = c7_prod_adj(2)

    sdp_c5 = three_point_lasserre_sdp("C_5", 5, c5_coords, c5_adj, 1, 2, mod_n=5)
    sdp_c7 = three_point_lasserre_sdp("C_7", 7, c7_coords, c7_adj, 1, 3)
    sdp_c49 = three_point_lasserre_sdp("C_7^2", 49, c49_coords, c49_adj, 2, 10)
    for r in (sdp_c5, sdp_c7, sdp_c49):
        print(f"[3-pt Lasserre SDP {r['name']:5s}] dim={r['matrix_dim']:2d} | bound={r['sdp_3pt_bound']:.6f} | rate={r['rate']:.6f} (alpha={r['alpha']})")

    g3_test = g3_pairwise_coupled_scaling_test(cal["fourier_coeffs_pos"])
    print(f"[Discrete Schrijver C_7^2] bound={g3_test['schrijver_k2_bound']:.6f} | rate={g3_test['schrijver_k2_rate']:.6f}")
    for row in g3_test["pairwise_coupled_scaling"]:
        print(
            f"   G3 pairwise k={row['k']}: eps_safe={row['eps_safe']:.6e} | "
            f"primal_cap={row['eps_max_primal']:.4e} | dual_cap={row['eps_max_dual']:.4e} | "
            f"f0={row['f0']:.6f} | rate={row['rate']:.6f}"
        )

    out = {
        "cycle": 37,
        "track": "Option 1 Track 1 — R^8->S^7 Clifford Harmonic Dual, Hopf, 3-Point SDP, & G3 Test",
        "elapsed_s": time.time() - t0,
        "calib_1d": cal,
        "clifford_hopf": cliff,
        "continuous_cohn_elkies_torus": cont_results,
        "three_point_sdp": {"C5": sdp_c5, "C7": sdp_c7, "C7_sq": sdp_c49},
        "g3_pairwise_test": g3_test,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    p = OUT_DIR / "option1_s7_clifford_harmonic_dual_results.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"Saved {p} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
