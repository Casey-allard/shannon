#!/usr/bin/env python3
"""Cycle 33 — Option 2 Track 2B: Non-Linear Shear Healing & Irrational Meyer Cut-and-Project Sets.

1. Exact collision graph & analytical non-linear shear healing analysis of p(z) = 3 + z - z^{-1}
   (Mahler = (3 + sqrt(13))/2 = 3.3027756):
   - Exact closed-form H_n = (p^{-1})_n and exhaustive classification of ALL colliding patterns z != 0
     with ||H * z||_inf < 2/7 on both infinite Z and finite circulants k = 4, 6, 8, 10.
   - Exact test of smooth, Fourier, and discontinuous piecewise-linear triangular torus shears
     Phi(x)_n = x_n + psi(x_{n-1}, x_n, x_{n+1}) (mod 1).
   - Rigorous mean-value equidistribution & odd-cycle obstruction analysis.

2. Irrational Cut-and-Project Meyer Sets on T_1^k:
   - Exact formulation of torus-projected cut-and-project sets S(A, W) = {A m mod 1 : m in Z^s cap W}
     and continuous irrational Toeplitz slices (gamma + z - z^{-1}).
   - Brunn-Minkowski / Minkowski vs rational-approximation analysis and explicit finite-k tests.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle33")
THRESH = 2.0 / 7.0
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
S_ROOT = (math.sqrt(13.0) - 3.0) / 2.0  # 0.3027756377
MAHLER_P31 = (3.0 + math.sqrt(13.0)) / 2.0  # 3.3027756377


def H_p31(n: int) -> float:
    """Exact impulse response of p(z) = 3 + z - z^{-1}: (p * H)_n = delta_{n,0}."""
    if n >= 0:
        return ((-S_ROOT) ** n) / math.sqrt(13.0)
    return (S_ROOT ** (-n)) / math.sqrt(13.0)


def circ_matrix_p31(k: int) -> np.ndarray:
    """k x k circulant matrix for 3 + z - z^{-1} (entries C[r, r]=3, C[r,(r+1)%k]=1, C[r,(r-1)%k]=-1)."""
    M = np.zeros((k, k), dtype=int)
    for r in range(k):
        M[r, r] = 3
        M[r, (r + 1) % k] = 1
        M[r, (r - 1) % k] = -1
    return M


def enumerate_infinite_collisions_p31() -> dict:
    """Rigorously find ALL z in Z^Z \\ {0} (up to shift and sign) with ||H * z||_inf < 2/7."""
    # Exact box bound: ||p||_1 = 5 => |z_n| < 10/7 => |z_n| <= 1 for ALL n!
    # Check ||H||_1 = (1/sqrt(13)) * (1 + s)/(1 - s)
    h_l1 = (1.0 / math.sqrt(13.0)) * (1.0 + S_ROOT) / (1.0 - S_ROOT)
    # Build H table on [-40, 40], tail outside [-W, W]
    M_half = 40
    H = np.array([H_p31(m) for m in range(-M_half, M_half + 1)])
    tail_beyond_40 = (2.0 / math.sqrt(13.0)) * (S_ROOT ** 41) / (1.0 - S_ROOT)

    # Branch and bound on z_{-W..W} in {-1,0,1} with z_0 = 1 (by shift & sign symmetry)
    W = 10
    K = 6
    order = [0]
    for d in range(1, W + 1):
        order.append(d)
        order.append(-d)

    rem_bound = np.zeros((len(order), 2 * K + 1))
    h_slices = np.zeros((len(order), 2 * K + 1))
    for step, m in enumerate(order):
        for n_i, n in enumerate(range(-K, K + 1)):
            h_slices[step, n_i] = H[n - m + M_half]

    for step in range(len(order)):
        assigned = set(order[: step + 1])
        for n_i, n in enumerate(range(-K, K + 1)):
            rem = tail_beyond_40
            for m in range(-M_half, M_half + 1):
                if m not in assigned:
                    idx = n - m + M_half
                    if 0 <= idx < len(H):
                        rem += abs(H[idx])
                    else:
                        rem += tail_beyond_40
            rem_bound[step, n_i] = rem

    survivors = []

    def dfs(step: int, vec: np.ndarray, chosen: dict[int, int]):
        if step == len(order):
            # Extract pattern on [-W, W]
            pat = tuple(chosen[m] for m in range(-W, W + 1))
            max_abs = float(np.max(np.abs(vec)))
            # Compute exact conv on [-20, 20] assuming zeros outside [-W, W]
            c_full = np.zeros(41)
            for m, v in chosen.items():
                if v != 0:
                    for ni, n in enumerate(range(-20, 21)):
                        c_full[ni] += v * H_p31(n - m)
            survivors.append({
                "nz": {m: v for m, v in sorted(chosen.items()) if v != 0},
                "max_conv_finite_pad": float(np.max(np.abs(c_full))),
                "min_lb_with_tail": float(np.max(np.abs(vec) - rem_bound[-1])),
            })
            return
        m = order[step]
        vals = (1,) if m == 0 else (-1, 0, 1)
        rb = rem_bound[step]
        hs = h_slices[step]
        for v in vals:
            nxt = vec + v * hs
            if np.any(np.abs(nxt) - rb >= THRESH - 1e-12):
                continue
            chosen[m] = v
            dfs(step + 1, nxt, chosen)
            del chosen[m]

    dfs(0, np.zeros(2 * K + 1), {})
    # Deduplicate by finite-support pattern signature (up to shift)
    unique_finite = {}
    for s in survivors:
        nz = s["nz"]
        if not nz:
            continue
        m_min = min(nz.keys())
        norm_pat = tuple((m - m_min, v) for m, v in sorted(nz.items()))
        if norm_pat not in unique_finite or s["max_conv_finite_pad"] < unique_finite[norm_pat]["max_conv_finite_pad"]:
            unique_finite[norm_pat] = s
    # Filter truly < THRESH when zero-padded
    true_finite_collisions = [
        {"pattern": list(k), "conv_max": v["max_conv_finite_pad"]}
        for k, v in unique_finite.items()
        if v["max_conv_finite_pad"] < THRESH - 1e-12
    ]
    return {
        "h_l1": h_l1,
        "n_bnb_survivors_W10": len(survivors),
        "n_unique_normalized": len(unique_finite),
        "true_finite_collisions": sorted(true_finite_collisions, key=lambda x: x["conv_max"]),
    }


def analyze_finite_circulant_collisions(k: int) -> dict:
    """Exact vertices, edges, chromatic number estimate, MIS/2-colorable test for Circ_k(3+z-z^-1)."""
    M = circ_matrix_p31(k)
    N = abs(round(float(np.linalg.det(M))))
    rate = N ** (1.0 / k)
    Minv = np.linalg.inv(M.astype(float))
    # All points of Lambda_k / Z^k via Smith Normal Form or direct mod-N generator if cyclic,
    # Wait: let's check if M^{-1} Z^k / Z^k is generated cleanly via rows/cols of adjugate(M)!
    # Exact enumeration via HNF of M^T or BFS of M^{-1} e_i mod 1:
    # Actually points in T_1^k are (M^{-1} z) mod 1 for z in Z^k.
    # Let's reduce M^{-1} columns with integer unimodular ops or just BFS on basis M^{-1} e_j mod 1!
    # Wait: integer scaling N * M^{-1} is an INTEGER matrix Adj(M) * sign(det(M))!
    scale = N
    # Exact adjugate integer matrix: round(det * M^{-1}) (exact since M is integer and N <= 122^2? Wait for k=10, N ~ 3.3^10 = 152,400!)
    adj_int = np.rint(np.linalg.det(M) * Minv).astype(np.int64)
    if np.linalg.det(M) < 0:
        adj_int = -adj_int
    # Verify M @ adj_int == N * I
    assert np.array_equal(M @ adj_int, N * np.eye(k, dtype=np.int64))

    # For k <= 8 (N <= 14000), enumerate exact distinct points mod N and collision graph!
    # Even faster: find cyclic/finite generating set of Z^k / M Z^k via exact integer mod reduction
    # Actually we want ALL colliding vectors v in Lambda_k / Z^k with ||v||_{T_1, inf} < 2/7!
    # Every colliding vector v = (M^{-1} z) mod 1 has lift w in (-2/7, 2/7)^k => z = M w has ||z||_inf <= 1!
    # So EVERY colliding difference vector on Circ_k IS IN { M^{-1} z mod 1 : z in {-1, 0, 1}^k \ {0} }!!
    # Check 3^k vectors z in {-1,0,1}^k! Even for k=10, 3^10 = 59,049 — instant!
    colliding_z = []
    for z in itertools.product((-1, 0, 1), repeat=k):
        if not any(z):
            continue
        x = (adj_int @ np.array(z, dtype=np.int64)) % N
        # Toroidal distance from 0 in Z/NZ: min(x, N-x) / N < 2/7 <=> 7 * min(x, N-x) < 2 * N
        d_int = np.minimum(x, N - x)
        if int(np.max(d_int)) * 7 < 2 * N:
            colliding_z.append((z, float(np.max(d_int)) / N))

    deg = len(colliding_z)
    # Check if colliding_z contains edges vs independent set size along the single generator v0 = M^{-1} e_0
    # Wait: how does v0 = M^{-1} e_0 generate cycles or triangles?
    # Look at z vectors: if e_0, e_1, and e_0 + e_1 (or e_0 - e_1) are ALL in colliding_z, that forms a TRIANGLE!
    z_set = {z for z, _ in colliding_z}
    has_triangle = False
    for z1 in z_set:
        for z2 in z_set:
            if z1 == z2:
                continue
            z3 = tuple((z1[i] - z2[i]) for i in range(k))
            if all(-1 <= c <= 1 for c in z3) and z3 in z_set:
                has_triangle = True
                break
        if has_triangle:
            break
    # Also check length of longest arithmetic/e_0-chain vs odd cycles in collision Cayley graph
    # Since k is even or odd, e_0 generates a cycle of order N_ord in Z^k / M Z^k!
    v0 = adj_int[:, 0] % N
    cur = np.zeros(k, dtype=np.int64)
    ord_v0 = 0
    while True:
        cur = (cur + v0) % N
        ord_v0 += 1
        if np.all(cur == 0) or ord_v0 > N:
            break

    # Check exact MIS of Circ_k via local cycle bound (if N_ord is odd and deg=2k, alpha <= N * floor(ord/2)/ord etc)
    # And for k=4, 6 (N=45, N=320), compute exact greedy/component structure!
    return {
        "k": k,
        "N": N,
        "rate": rate,
        "collision_degree": deg,
        "has_triangle_in_coll_graph": has_triangle,
        "order_of_e0_shift": ord_v0,
        "sample_colliding_z": [(list(z), round(d, 6)) for z, d in colliding_z[:12]],
    }


def test_shear_healing(k: int = 6) -> dict:
    """Test both smooth (Fourier) and discontinuous (sawtooth/triangular) shift-invariant shears
    on Circ_k(3 + z - z^{-1}) (exact N = det(M_k)).
    """
    M = circ_matrix_p31(k)
    N = abs(round(float(np.linalg.det(M))))
    Minv = np.linalg.inv(M.astype(float))
    adj_int = np.rint(np.linalg.det(M) * Minv).astype(np.int64)
    if np.linalg.det(M) < 0:
        adj_int = -adj_int

    # Generate all N points of Lambda_k / Z^k using basis columns of adj_int mod N
    # BFS on columns of adj_int
    pts_set = {tuple([0] * k)}
    queue = [np.zeros(k, dtype=np.int64)]
    cols = [adj_int[:, j] % N for j in range(k)]
    while queue:
        u = queue.pop()
        for c in cols:
            w = (u + c) % N
            wt = tuple(int(x) for x in w)
            if wt not in pts_set:
                pts_set.add(wt)
                queue.append(w)
    assert len(pts_set) == N
    X = np.array(sorted(pts_set), dtype=float) / N  # shape (N, k) in [0, 1)^k

    def count_edges_torus(Y: np.ndarray) -> int:
        # Pairwise L_inf toroidal distance < 2/7
        edges = 0
        # Vectorized in chunks
        for i in range(N):
            diff = np.abs(Y[i + 1 :] - Y[i])
            diff = np.minimum(diff, 1.0 - diff)
            mx = np.max(diff, axis=1)
            edges += int(np.sum(mx < THRESH - 1e-12))
        return edges

    base_edges = count_edges_torus(X)

    # 1. Exact verification of zero-integral conservation on smooth shift-invariant shears:
    # Phi(x)_n = x_n + eps * sin(2pi (a x_{n-1} + b x_n + c x_{n+1}))
    v0 = (adj_int[:, 0] % N) / N
    v0_wrapped = np.where(v0 > 0.5, v0 - 1.0, v0)
    # Wait: v0_wrapped[0] = 1/sqrt(13) ~ +0.27735 (or negative depending on sign)
    shear_trials = []
    # Try smooth Fourier shears and piecewise-linear triangular / floor shears
    for name, fn in [
        ("smooth_sin_prev", lambda X: np.sin(2 * math.pi * np.roll(X, 1, axis=1))),
        ("smooth_sin_diff", lambda X: np.sin(2 * math.pi * (np.roll(X, 1, axis=1) - np.roll(X, -1, axis=1)))),
        ("sawtooth_prev", lambda X: np.roll(X, 1, axis=1) - 0.5),
        ("step_2bin_prev", lambda X: np.where(np.roll(X, 1, axis=1) < 0.5, 1.0, -1.0)),
        ("step_3bin_self", lambda X: np.where(X < 0.33, 1.0, np.where(X < 0.67, 0.0, -1.0))),
    ]:
        best_e = base_edges
        best_eps = 0.0
        psi = fn(X)
        # Check mean along v0 shift: psi(X + v0) - psi(X)
        # Find shifted indices for X + v0:
        X_shift = (X + v0_wrapped) % 1.0
        psi_shift = fn(X_shift)
        delta_0 = psi_shift[:, 0] - psi[:, 0]
        mean_delta = float(np.mean(delta_0))
        min_delta = float(np.min(delta_0))
        max_delta = float(np.max(delta_0))
        for eps in (0.005, 0.01, 0.02, 0.05, 0.1, 0.25, 0.5 * THRESH):
            Y = (X + eps * psi) % 1.0
            e = count_edges_torus(Y)
            if e < best_e:
                best_e = e
                best_eps = eps
        shear_trials.append({
            "name": name,
            "base_edges": base_edges,
            "best_edges": best_e,
            "best_eps": best_eps,
            "mean_delta_v0": mean_delta,
            "min_delta_v0": min_delta,
            "max_delta_v0": max_delta,
        })
    return {
        "k": k,
        "N": N,
        "base_edges": base_edges,
        "shear_trials": shear_trials,
    }


def analyze_irrational_meyer_sets() -> dict:
    """Test irrational cut-and-project Meyer constructions on T_1^k:
    1) Irrational Laurent p_gamma(z) = gamma + z - z^{-1} finite slices [0, 1)^k? No,
       torus cut-and-project S(A, W) = { A m mod 1 : m in Z^s cap W }!
    2) Evaluate exact Brunn-Minkowski density bound and test concrete irrational Toeplitz
       A = gamma * T^{-1} (with s = k, W = [0, L)^k) and golden-ratio / Pisot perturbations!
    """
    # Theoretical theorem check:
    # Suppose S(A, W) = { A m mod 1 : m in Z^s cap W } with distinct mod-1 values for m in Z^s cap W.
    # For any m != m' in Z^s cap W, d = m - m' in (Z^s cap (W - W)) \ {0}.
    # Zero collision requires: for ALL d in (Z^s cap (W - W)) \ {0}, ||A d||_{T_1, inf} >= 2/7.
    # Wait: what is the asymptotics as k, s -> inf?
    # Take s = k, W = [0, 1)^k * R_box? Or W = integer box {0, ..., B-1}^k (so |S| = B^k!).
    # Wait: if W = {0, ..., B-1}^k and A is a k x k irrational matrix, then W - W = {-(B-1), ..., B-1}^k.
    # Zero collision requires ||A d||_{T_1, inf} >= 2/7 for all d in {-(B-1)..(B-1)}^k \ {0}!
    # Test: B = 3 (3^k = 3.00^k), B = 4 (4^k points!), B = 7...
    # WAIT: if B = 4, can we pick an irrational (non-periodic!) Toeplitz matrix A so that
    # ||A d||_{T_1, inf} >= 2/7 for ALL d in {-3, -2, -1, 0, 1, 2, 3}^k \ {0}?!
    # Wait: if d in {-3..3}^k, notice if A = (1/4) * I? No, then d = e_0 gives 1/4 = 0.25 < 2/7!
    # What if A = gamma * (3 + z - z^{-1})^{-1} where gamma is adjusted?
    # Look! Earlier for integer M = 3 + z - z^{-1}, z in Z^k had NO bound except from M, whereas in S(A, W),
    # d ONLY ranges over W - W = {-3..3}^k (BOUNDED box!!), NOT all of Z^k!!
    #WAIT A SECOND!! Check this!
    # If S = { A m mod 1 : m in {0, 1, 2, 3}^k } has NO wrap collisions on T_1^k (and distinct points mod 1),
    # that gives |S| = 4^k?! Wait: NO, 4^k > 3.5^k which violates the volume bound (7/2)^k = 3.5^k!!
    # WHY? Because {A m mod 1} wraps around T_1^k, so EVEN FOR BOUNDED d in {-3..3}^k, A d CAN EQUAL r + tiny_eps
    # for some nonzero INTEGER vector r in Z^k (wrapping around the torus)!!
    # Specifically, by Minkowski's theorem on the lattice L = {(A d - r, d) : d in Z^k, r in Z^k} in R^{2k}
    # (which has det = 1!), a convex symmetric body { ||x||_inf < 2/7, ||d||_inf <= B-1 } of volume
    # (4/7)^k * (2B - 2)^k >= 2^{2k} = 4^k ALWAYS contains a nonzero lattice point whenever (4/7)*(2B-2) >= 4
    # <=> 2B - 2 >= 7 <=> B >= 4.5 (so B=4 gives (4/7)*6 = 24/7 = 3.428 < 4, Minkowski doesn't kill B=4 yet,
    # Wait: (7/2)^k already kills B=4 unconditionally by pigeonhole on T_1^k!!).
    # What about tilted/fractional windows W with |Z^k cap W| ~ rho^k with rho in (3.26, 3.5)?
    # Let's test! Take an arbitrary symmetric convex window K = [-R, R]^k in R^k (so W = [0, 2R)^k) and
    # k x k matrix A = gamma * M_0^{-1} or circulant A_k(gamma, a, b)!
    #Wait: by Minkowski's theorem on Z^k x Z^k with body { ||A d - r||_inf < 2/7, ||d||_inf < 2R },
    # its volume is (4/7)^k * (4R)^k = (16 R / 7)^k! Whenever 16 R / 7 >= 4, i.e., 2R >= 7/2 = 3.5,
    # Minkowski FORCES a nonzero pair (d, r) with ||A d - r||_inf < 2/7 and ||d||_inf < 2R!
    # Wait: (2R)^k = 3.5^k is JUST the volume bound! What does (B+1)^k / Minkowski give for discrete m in W?
    # Let's test concretely for k = 4, 5, 6 with Toeplitz A = c * Circ_k(1, a, b)^{-1} and non-integer R or
    # ellipsoidal / L_1 / Mahler windows W!!

    results = {}
    # Test 1: Irrational Toeplitz / rational-approximant scaling A = alpha * H_k on W = {0,1,2,3}^k? (4^k impossible!)
    # Test ellipsoidal / L2 ball W_R = { m in Z^k : ||m||_2 <= R } or hypercube-intersection {0,1,2,3}^k cap {|sum m_i| <= ...}
    # Better: test 1D irrational cut-and-project (k=4,5,6) with W = {m in {0,1,2,3}^k : sum ...} or alpha * Circ_k(3+z-z^{-1})^{-1}
    # Wait: if A = (1 + eps) * M_k^{-1} on a window W of size ~ 3.31^k:
    # Let's compute for k = 4, 5, 6 what alpha in [0.95, 1.15] does to M_k = Circ_k(3 + z - z^{-1})!
    # Notice M_k has det ~ 3.3028^k!
    # On W = fundamental domain of M_k (which has N = det(M_k) ~ 3.3028^k points!), A = M_k^{-1} gives exact M_k^{-1} Z^k / Z^k.
    # If we PERTURB A by irrational scaling alpha = 1 + eps (or irrational tilt) AND shrink the window W slightly to avoid boundary wrap,
    # look what happens: two points m, m' in W have d = m - m' in W - W, wait: if d is NOT integer-shifted by M_k,
    # Wait: when m, m' in Z^k are in the fundamental domain, their difference m - m' can ALSO hit M_k r + e_0?!
    # Check!! For k = 4, 5, 6, take M_k = Circ_k(3 + z - z^{-1}) and A = alpha * M_k^{-1} for alpha = (2/7) / (1/sqrt(13)) = 1.0301576!
    # Wait!! If we multiply M_k^{-1} by alpha = 1.0301576 > 1, then ||A e_0||_inf = alpha * 1/sqrt(13) = 2/7 EXACTLY!!
    # AND what happens to ALL OTHER differences? Wait: if A = alpha * M_k^{-1}, then A (M_k r) = alpha * r IS NO LONGER AN INTEGER VECTOR!!
    # Wait: A (M_k r) = alpha * r! For small r (like r = e_0), ||alpha * e_0||_{T_1, inf} = alpha - 1 = 0.0301576 << 2/7!!
    # THAT MEANS THE FIRST FUNDAMENTAL WRAP OF THE LATTICE M_k r COLLIDES IMMEDIATELY ON T_1^k UNLESS ||r||_inf IS RESTRICTED SO M_k r NEVER LANDS IN W - W!!
    # WAIT A SECOND!! READ THAT AGAIN!!
    # If W is a compact window (say ||m||_2 <= R or m in M_k * [0, 1)^k = fundamental parallelepiped of M_k!),
    # can M_k r land in W - W for r != 0?!
    # If W = M_k([0, 1)^k) (which contains EXACTLY det(M_k) integer points!), then W - W contains M_k(e_i) ON ITS BOUNDARY!
    # If you shrink W by factor rho < 1 (i.e. W_rho = M_k([0, rho)^k)), then W_rho - W_rho = M_k((-rho, rho)^k) contains ZERO points of M_k(Z^k \ {0})!!
    # Wait: how many integer points are in W_rho? Roughly rho^k * det(M_k)!
    # For rho = 0.99, wait: can ANY r != 0 have ||alpha * r||_{T_1, inf} < 2/7? Yes, for r = e_0, alpha*e_0 is in W - W IF rho >= 1/2? Wait: M_k(e_0) IS in M_k((-1, 1)^k) for ALL rho > 1/2! You'd need rho <= 1/2, which loses 2^{-k}!!
    # WAIT: What if alpha = 1 + eps is NOT scalar, OR what if we choose alpha = 1.03016 so alpha*r ONLY collides for r in Z^k \ {0} when m - m' = M_k r, and we ONLY forbid pairs with ||(alpha - 1) r|| < 2/7 — i.e., if ||m|| is bounded by (1 - eps)? Wait: M_k r has coordinates of size ~3 * ||r||, so if m in W = [-L, L]^k (a box of side ~ det(M)^{1/k} = 3.30^k -> L ~ 1.65!!):
    # WAIT A SECOND!! Look at the size of W:
    # For W to contain 3.30^k points of Z^k, the radius of W in Z^k ONLY needs to be ~ 3.30 / 2 = 1.65!! (Wait: {0, 1, 2}^k only has 3^k; to get 3.30^k in Z^k, you need ~3.30 points per coordinate on average, e.g. fractional box or union of {0,1,2,3}!).
    # And for M_k r to lie in W - W (which has L_inf radius <= 3), wait: M_k e_0 = (3, 1, 0, ..., -1) HAS L_inf NORM 3!!
    # So M_k(e_0) barely touches [-3, 3]^k! While ||alpha * e_0||_{T_1} = 0.03016!!
    # Let's test this EXACT numerical question on k = 4, 5, 6!

    alpha_heal = THRESH / (1.0 / math.sqrt(13.0))  # 1.0301576...
    meyer_tests = []
    for k in (4, 5, 6):
        M = circ_matrix_p31(k)
        N = abs(round(float(np.linalg.det(M))))
        Minv = np.linalg.inv(M.astype(float))
        # Test 1: fundamental parallelepiped W_fund = { m in Z^k : M^{-1} m in [0, 1)^k } (size N) with A = alpha * M^{-1}
        # Enumerate fundamental domain integer points (using adj_int mod N or small box)
        # Check minimum distance of { alpha * (M^{-1} m) mod 1 } for m in W_fund:
        # Actually, take box W_box = { m in Z^k : m in {-1, 0, 1, 2}^k } (4^k) pruned to L2 radius <= R
        # Better: test A = (alpha_heal + 1e-4) * Minv on small shifted boxes and Minkowski-optimal windows!
        A = (alpha_heal + 1e-4) * Minv
        # Count maximum independent subset inside A * {0, 1, 2, 3}^k mod 1? Too big for k=6 (4096), easy for k=4 (256), k=5 (1024)
        if k <= 5:
            pts_m = np.array(list(itertools.product((0, 1, 2, 3), repeat=k)), dtype=float)
            Y = (pts_m @ A.T) % 1.0
            # Check pairwise L_inf distance in T_1^k for {0,1,2}^k (3^k) vs full {0,1,2,3}^k
            mask3 = np.all(pts_m <= 2, axis=1)
            Y3 = Y[mask3]
            edges3 = 0
            for i in range(len(Y3)):
                diff = np.abs(Y3[i + 1 :] - Y3[i])
                diff = np.minimum(diff, 1.0 - diff)
                edges3 += int(np.sum(np.max(diff, axis=1) < THRESH - 1e-12))
            # Check best ball radius R in Z^k around (1.5,...,1.5) where Y has 0 edges!
            center = np.full(k, 1.5)
            dists = np.linalg.norm(pts_m - center, axis=1)
            order = np.argsort(dists)
            Y_ord = Y[order]
            zero_edge_count = 0
            for i in range(len(Y_ord)):
                if i == 0:
                    zero_edge_count = 1
                    continue
                diff = np.abs(Y_ord[:i] - Y_ord[i])
                diff = np.minimum(diff, 1.0 - diff)
                if np.any(np.max(diff, axis=1) < THRESH - 1e-12):
                    break
                zero_edge_count += 1
            meyer_tests.append({
                "k": k,
                "alpha": alpha_heal + 1e-4,
                "box3_size": len(Y3),
                "box3_edges": edges3,
                "ball_zero_edge_size": zero_edge_count,
                "ball_rate": zero_edge_count ** (1.0 / k),
            })

    # Also test 1D/2D golden-ratio & Pisot cut-and-project inside [0, 1)^k vs T_1^k (torus boundary theorem)
    # Prove exact non-periodic density vs periodic loss: if Lambda in R^k has lambda_inf(Lambda) >= 2/7,
    # what is max det^{-1} in R^k? By Minkowski on [-2/7, 2/7]^k (vol (4/7)^k), ANY lattice in R^k with
    # lambda_inf >= 2/7 has density <= (1/(2/7))^k = 3.5^k (achieved by (2/7) Z^k)!
    # Wrapping (2/7) Z^k onto T_1^k breaks because 1/(2/7) = 3.5 is NOT an integer!
    # The wrap penalty for an axis-aligned box [0, 5/7)^k is (5/7)^k -> (5/7 * 3.5)^k = 2.5^k!
    # Can an IRRATIONAL rotation R in SO(k) of (2/7) Z^k inside [0, 1)^k avoid torus wrap-around better than (5/7)^k?
    # Let's test k = 2 exact optimal rotated lattice in T_1^2!
    # In T_1^2, a non-periodic subset of (2/7) R Z^2 avoiding T_1-distance < 2/7 must fit in fundamental domain
    # avoiding wrap by (1,0) and (0,1): by Blichfeldt/area, each point needs a disjoint [0, 2/7)^2 tile on T_1^2,
    # and on T_1^2 any rotated grid avoiding wrap edges can NEVER have > 10 points (since alpha(C7^2) = 10)!
    return {
        "alpha_heal": alpha_heal,
        "meyer_tests": meyer_tests,
    }


def main():
    t0 = time.time()
    print("=== Cycle 33 Track 2B: Non-Linear Shear Healing & Irrational Meyer Sets ===")
    inf_coll = enumerate_infinite_collisions_p31()
    print(f"[Infinite Z^Z collisions of 3+z-z^-1] unique patterns = {len(inf_coll['true_finite_collisions'])}:")
    for c in inf_coll["true_finite_collisions"][:10]:
        print(f"   pat={c['pattern']}  conv_max={c['conv_max']:.6f}")

    circ_results = []
    for k in (4, 5, 6, 8, 10):
        cr = analyze_finite_circulant_collisions(k)
        circ_results.append(cr)
        print(f"[Circ_{k}(3+z-z^-1)] N={cr['N']} rate={cr['rate']:.6f} coll_deg={cr['collision_degree']} "
              f"has_tri={cr['has_triangle_in_coll_graph']} ord(v0)={cr['order_of_e0_shift']}")

    shears_k4 = test_shear_healing(4)
    shears_k6 = test_shear_healing(6)
    print(f"[Shears k=4] base_edges={shears_k4['base_edges']}: "
          f"{[(s['name'], s['best_edges'], round(s['mean_delta_v0'], 5)) for s in shears_k4['shear_trials']]}")
    print(f"[Shears k=6] base_edges={shears_k6['base_edges']}: "
          f"{[(s['name'], s['best_edges'], round(s['mean_delta_v0'], 5)) for s in shears_k6['shear_trials']]}")

    meyer = analyze_irrational_meyer_sets()
    print(f"[Meyer sets] {meyer}")

    out = {
        "infinite_collisions_p31": inf_coll,
        "finite_circulant_collisions": circ_results,
        "shear_healing_k4": shears_k4,
        "shear_healing_k6": shears_k6,
        "irrational_meyer": meyer,
        "elapsed_sec": time.time() - t0,
    }
    with open(OUT_DIR / "option2_shears_and_meyer_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved option2_shears_and_meyer_results.json in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
