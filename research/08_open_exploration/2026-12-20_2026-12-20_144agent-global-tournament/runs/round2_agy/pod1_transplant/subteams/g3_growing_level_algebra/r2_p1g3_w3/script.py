#!/opt/homebrew/opt/python@3.15/bin/python3
"""Probe non-rank, non-submodular algebraic invariants from the
character ring / Hecke algebra / Schur ring / Burnside ring of
G_d = D_{14}^d rtimes S_d acting on C_7^{boxtimes d} (d=1..5).

Strictly zero minrk, slice-rank, CNS, BKK (Buckets 2, 11, 16, 30).
Also runs calibration checks on C_5, Cbar_7, and G_27.
"""
from __future__ import annotations

import itertools
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy.optimize as opt
import cvxpy as cp

REPO_ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
OUT_PATH = Path(__file__).parent / "output.json"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
E_LOV_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VARTHETA_C5 = math.sqrt(5.0)
THETA_LB_LEAN = 3.258840066218353


# ---------------------------------------------------------------------------
# 1. Exact symmetric association scheme / Schur ring S_d of (D_{14} wr S_d) on Z_7^d
# ---------------------------------------------------------------------------
def lee_dist(n: int, x: int) -> int:
    r = x % n
    return min(r, n - r)


def orbit_compositions(d: int, r: int = 4) -> list[tuple[int, ...]]:
    """All compositions k = (k_0, ..., k_{r-1}) with sum(k) = d."""
    if r == 1:
        return [(d,)]
    res = []
    for k0 in range(d + 1):
        for rest in orbit_compositions(d - k0, r - 1):
            res.append((k0,) + rest)
    return res


def multiset_size(k: tuple[int, ...], n: int = 7) -> int:
    """Size of H_0-orbit T_k in Z_n^d."""
    d = sum(k)
    num = math.factorial(d)
    den = 1
    deg_prod = 1
    for j, kj in enumerate(k):
        den *= math.factorial(kj)
        if j == 0:
            deg_j = 1
        elif n % 2 == 0 and j == n // 2:
            deg_j = 1
        else:
            deg_j = 2
        deg_prod *= deg_j ** kj
    return (num // den) * deg_prod


def base_eigenmatrix(n: int = 7) -> tuple[np.ndarray, list[int]]:
    """First eigenmatrix P^(1) for the Lee association scheme on Z_n.
    Entry P[m, j] = sum_{x in T_j} cos(2*pi*m*x/n) for representative m.
    """
    r = n // 2 + 1
    degs = [1 if (j == 0 or (n % 2 == 0 and j == n // 2)) else 2 for j in range(r)]
    P = np.zeros((r, r), dtype=np.float64)
    for m in range(r):
        for j in range(r):
            if j == 0:
                P[m, j] = 1.0
            elif n % 2 == 0 and j == n // 2:
                P[m, j] = math.cos(math.pi * m)
            else:
                P[m, j] = 2.0 * math.cos(2.0 * math.pi * m * j / n)
    return P, degs


def scheme_eigenmatrices(d: int, n: int = 7) -> tuple[list[tuple[int, ...]], np.ndarray, np.ndarray, np.ndarray]:
    """Build exact P^(d), Q^(d), and orbit sizes v_k for the d-th symmetric
    tensor power of the Lee scheme on Z_n^d (Schur ring S_d = H(G_d, H_0)).
    P[m, k] = sum_{x in T_k} chi_m(x) for any chi_m in T_m.
    Q[k, m] = (v_m / v_k) * P[m, k] (since the scheme is self-dual!).
    Wait: for distance distribution a_k = (1/M) n_k,
    dual distribution b_m = (1/M) sum_k n_k P[m, k] = sum_k a_k Q_char[m, k]
    where S_m = sum_{chi in T_m} |xhat(chi)|^2 = v_m * sum_k (n_k / v_k) P[m, k]
    and note sum_k (n_k / v_k) P[m, k] = |xhat(chi_m)|^2 averaged over T_m.
    Actually: sum_{x in T_k} chi_m(x) = P[m, k], so:
    sum_{chi in T_m} chi(x_k) = (v_m / v_k) * P[m, k] = Q[k, m].
    Thus S_m = sum_{k} n_k * Q[k, m] = sum_k n_k * (v_m / v_k) * P[m, k]!
    """
    orbs = orbit_compositions(d, n // 2 + 1)
    r = n // 2 + 1
    N_orb = len(orbs)
    P1, _ = base_eigenmatrix(n)
    sizes = np.array([multiset_size(k, n) for k in orbs], dtype=np.int64)

    # Exact recursive computation of symmetric tensor power character:
    # P[m, k] = coefficient of prod_j y_j^{k_j} in prod_i (sum_j P1[i, j] y_j)^{m_i}
    # For d <= 5, r <= 4, fast direct enumeration via multinomial grouping of m-assignments!
    P = np.zeros((N_orb, N_orb), dtype=np.float64)
    for mi, m in enumerate(orbs):
        # Expand prod_i (sum_j P1[i, j] y_j)^{m_i} as dict comp -> val
        poly: dict[tuple[int, ...], float] = {(0,) * r: 1.0}
        for i in range(r):
            for _ in range(m[i]):
                new_poly: dict[tuple[int, ...], float] = {}
                for exp, coeff in poly.items():
                    for j in range(r):
                        e2 = list(exp)
                        e2[j] += 1
                        key = tuple(e2)
                        new_poly[key] = new_poly.get(key, 0.0) + coeff * P1[i, j]
                poly = new_poly
        for ki, k in enumerate(orbs):
            P[mi, ki] = poly.get(k, 0.0)

    # Q_sum[m, k] = sum_{chi in T_m} chi(x_k) = (v_m / v_k) * P[m, k]
    Q_sum = (sizes[:, None] / sizes[None, :]) * P
    return orbs, sizes, P, Q_sum


def is_edge_orbit(k: tuple[int, ...]) -> bool:
    """For C_n^{boxtimes d}, non-zero orbit k is an edge iff all coord dists are in {0, 1}."""
    return k[0] < sum(k) and sum(k[2:]) == 0


def test_schur_delsarte_lp(d: int, n: int = 7) -> dict:
    """Verify Schur-ring Delsarte LP on C_n^{boxtimes d} (exact dual-solver check)."""
    orbs, sizes, P, Q_sum = scheme_eigenmatrices(d, n)
    N_orb = len(orbs)
    n_tot = n ** d

    # Verify orthogonality: Q_sum @ P^T / n^d ? Check: (1/n^d) sum_m Q_sum[m, k] = delta_{k,0}
    # And (1/n^d) sum_k P[m, k] P[m', k] / v_k = delta_{m, m'} / v_m
    orth_mat = (P * (1.0 / sizes)[None, :]) @ P.T
    expected_diag = n_tot / sizes
    orth_err = float(np.max(np.abs(orth_mat - np.diag(expected_diag))))

    # Also verify exact symmetry: Q_sum[m, k] = P[k, m]?!
    # Check: v_m * P[m, k] = v_k * P[k, m]
    sym_err = float(np.max(np.abs(sizes[:, None] * P - sizes[None, :] * P.T)))

    # Delsarte LP: maximize sum_k a_k s.t. a_0 = 1, a_edge = 0, a_k >= 0, Q_sum @ a >= 0
    a = cp.Variable(N_orb, nonneg=True)
    idx_0 = orbs.index((d,) + (0,) * (n // 2))
    edge_idxs = [i for i, k in enumerate(orbs) if is_edge_orbit(k)]
    constraints = [a[idx_0] == 1.0, Q_sum @ a >= 0]
    for ei in edge_idxs:
        constraints.append(a[ei] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(a)), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status == "optimal", f"LP failed d={d}, n={n}: {prob.status}"
    val_cl = float(prob.value)
    a_opt = np.array(a.value, dtype=np.float64)
    a_opt = np.maximum(a_opt, 0.0)

    # Cross-check with scipy HiGHS
    c = -np.ones(N_orb)
    A_ub = -Q_sum
    b_ub = np.zeros(N_orb)
    eq_rows = [idx_0] + edge_idxs
    A_eq = np.zeros((len(eq_rows), N_orb))
    b_eq = np.zeros(len(eq_rows))
    for r_i, col_i in enumerate(eq_rows):
        A_eq[r_i, col_i] = 1.0
    b_eq[0] = 1.0
    res_hi = opt.linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    assert res_hi.success
    val_hi = float(-res_hi.fun)

    exact_theta_d = (VARTHETA_C7 ** d) if n == 7 else (VARTHETA_C5 ** d)
    # Check max a_k / |T_k| and orbit-alpha ratios
    # Note: for k = (0, 0, 0, d) on C_7^d, T_k = {+-3}^d is a 2^d-clique, so alpha_k = 1!
    idx_all3 = orbs.index((0, 0, 0, d)) if n == 7 else None
    a_all3 = float(a_opt[idx_all3]) if idx_all3 is not None else None
    a_all3_hi = float(res_hi.x[idx_all3]) if idx_all3 is not None else None

    return {
        "n": n,
        "d": d,
        "num_orbits": N_orb,
        "orth_err": orth_err,
        "sym_err": sym_err,
        "clarabel_val": val_cl,
        "highs_val": val_hi,
        "solver_diff": abs(val_cl - val_hi),
        "theta_d": exact_theta_d,
        "gap_to_theta_d": val_hi - exact_theta_d,
        "a_all3_cl": a_all3,
        "a_all3_hi": a_all3_hi,
        "zero_b_orbits": [list(orbs[i]) for i in range(N_orb) if float((Q_sum @ a_opt)[i]) < 1e-6],
        "_orbs": orbs,
        "_sizes": sizes,
        "_P": P,
        "_Q_sum": Q_sum,
        "_a_opt": a_opt,
    }


# ---------------------------------------------------------------------------
# 2. Orbit-Restriction Cuts: n_k <= M * alpha(C_7^{boxtimes d}[T_k])
# ---------------------------------------------------------------------------
def exact_orbit_alpha(k: tuple[int, ...], n: int = 7) -> tuple[int, str]:
    """Compute (or exact-verify for small orbits) alpha(C_n^{boxtimes d}[T_k]).
    For C_7:
      - Two vertices x, y in Z_7^d are adjacent iff for all j, |x_j - y_j|_7 in {0, 1}.
      - In a single coord, distance-set {0} has 1 vertex (clique).
      - {+-1} has 2 vertices: 1 - (-1) = 2 (non-edge -> independent pair!).
      - {+-2} has 2 vertices: 2 - (-2) = 4 = -3 (non-edge -> independent pair!).
      - {+-3} has 2 vertices: 3 - (-3) = 6 = -1 (EDGE -> clique of size 2!).
    WAIT A SECOND! That immediately proves an EXACT theorem for EVERY orbit k = (k_0, k_1, k_2, k_3):
      - Any two points with identical support of (0, +-1, +-2) and differing only in the +-3 coordinates
        are ALWAYS adjacent! Thus alpha(T_k) <= |T_k| / 2^{k_3}!
      - Even sharper: for small |T_k| <= 200 we compute exact alpha via branch-and-bound / CP!
      - For larger |T_k|, we use the exact clique-cover upper bound |T_k| / 2^{k_3} (or tighter).
    """
    d = sum(k)
    sz = multiset_size(k, n)
    if k == (d,) + (0,) * (n // 2):
        return 1, "trivial_origin"
    if n == 7:
        # Exact upper bound from +-3 cliques: partition T_k into |T_k|/2^{k_3} cliques of size 2^{k_3}
        ub_clique3 = sz // (2 ** k[3])
        if sz <= 16:
            # Enumerate vertices of T_k
            verts = []
            # positions choosing k[0] of 0, k[1] of 1, k[2] of 2, k[3] of 3
            vals_by_type = {0: [0], 1: [1, 6], 2: [2, 5], 3: [3, 4]}
            labels = [0] * k[0] + [1] * k[1] + [2] * k[2] + [3] * k[3]
            for perm in sorted(set(itertools.permutations(labels))):
                for signs in itertools.product(*(vals_by_type[t] for t in perm)):
                    verts.append(signs)
            assert len(verts) == sz
            nv = len(verts)
            # Adjacency bitmasks
            adj = [0] * nv
            for i in range(nv):
                vi = verts[i]
                for j in range(i + 1, nv):
                    vj = verts[j]
                    ok = True
                    for c in range(d):
                        dd = (vi[c] - vj[c]) % 7
                        if dd not in (0, 1, 6):
                            ok = False
                            break
                    if ok:
                        adj[i] |= 1 << j
                        adj[j] |= 1 << i
            best = 0
            def bt(cand: int, cur: int) -> None:
                nonlocal best
                if cur + cand.bit_length() <= best:
                    return
                if cur + cand.bit_count() <= best:
                    return
                if cand == 0:
                    if cur > best:
                        best = cur
                    return
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                bt(cand & ~lsb & ~adj[v], cur + 1)
                bt(cand & ~lsb, cur)
            bt((1 << nv) - 1, 0)
            return best, "exact_bnb"
        return ub_clique3, "clique_cover_pm3"
    return sz, "trivial"


def test_schur_orbit_alpha_cuts(d: int, info: dict) -> dict:
    """Add Schur-ring orbit-restriction cuts a_k <= alpha(C_7^d[T_k]) to Delsarte LP."""
    orbs = info["_orbs"]
    sizes = info["_sizes"]
    Q_sum = info["_Q_sum"]
    N_orb = len(orbs)
    idx_0 = orbs.index((d, 0, 0, 0))
    edge_idxs = [i for i, k in enumerate(orbs) if is_edge_orbit(k)]

    alphas = []
    methods = []
    tight_on_delsarte = []
    for i, k in enumerate(orbs):
        al, meth = exact_orbit_alpha(k, 7)
        alphas.append(al)
        methods.append(meth)
        if not is_edge_orbit(k) and i != idx_0:
            if info["_a_opt"][i] > al + 1e-6:
                tight_on_delsarte.append({
                    "orbit": list(k),
                    "size": int(sizes[i]),
                    "alpha_ub": int(al),
                    "method": meth,
                    "a_opt_product": float(info["_a_opt"][i]),
                    "excess": float(info["_a_opt"][i] - al),
                })

    # Solve LP with a_k <= alphas[k] using HiGHS (and verify with CLARABEL)
    c = -np.ones(N_orb)
    A_ub = -Q_sum
    b_ub = np.zeros(N_orb)
    eq_rows = [idx_0] + edge_idxs
    A_eq = np.zeros((len(eq_rows), N_orb))
    b_eq = np.zeros(len(eq_rows))
    for r_i, col_i in enumerate(eq_rows):
        A_eq[r_i, col_i] = 1.0
    b_eq[0] = 1.0
    bounds = [(0.0, float(alphas[i])) for i in range(N_orb)]
    res_hi = opt.linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    assert res_hi.success
    val_hi = float(-res_hi.fun)

    a = cp.Variable(N_orb)
    cons = [a >= 0, a <= np.array(alphas, dtype=np.float64), a[idx_0] == 1.0, Q_sum @ a >= 0]
    for ei in edge_idxs:
        cons.append(a[ei] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(a)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status == "optimal"
    val_cl = float(prob.value)

    # Also check: what is the MAXIMUM possible a_{(0,0,0,d)} among all optimal Delsarte solutions?
    # Compare product solution (a^*)^{otimes d} against alpha_k on EVERY orbit!
    a1_opt = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)
    # Solve d=1 uniquely (since S_3 = 0 pins a_2, a_3 uniquely):
    P1, _ = base_eigenmatrix(7)
    s1 = np.array([1.0, 2.0, 2.0, 2.0])
    Q1 = (s1[:, None] / s1[None, :]) * P1
    a1_v = cp.Variable(4, nonneg=True)
    cp.Problem(cp.Maximize(cp.sum(a1_v)), [a1_v[0] == 1.0, a1_v[1] == 0.0, Q1 @ a1_v >= 0]).solve(
        solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12
    )
    a1_opt = np.maximum(np.array(a1_v.value, dtype=np.float64), 0.0)
    violated_on_tensor_prod = []
    for i, k in enumerate(orbs):
        if is_edge_orbit(k) or i == idx_0:
            continue
        # Product dist weight on orbit k: (d! / prod k_j!) * prod a1_opt[j]^{k_j}
        coeff = math.factorial(d)
        val_p = 1.0
        for j, kj in enumerate(k):
            coeff //= math.factorial(kj)
            val_p *= (a1_opt[j] ** kj)
        a_prod_k = coeff * val_p
        if a_prod_k > alphas[i] + 1e-6:
            violated_on_tensor_prod.append({
                "orbit": list(k),
                "size": int(sizes[i]),
                "alpha_ub": int(alphas[i]),
                "a_prod_k": float(a_prod_k),
                "excess": float(a_prod_k - alphas[i]),
            })

    theta_d = VARTHETA_C7 ** d
    return {
        "d": d,
        "theta_d": theta_d,
        "val_with_orbit_alpha_highs": val_hi,
        "val_with_orbit_alpha_clarabel": val_cl,
        "solver_diff": abs(val_hi - val_cl),
        "per_dim_rate": val_hi ** (1.0 / d),
        "beats_theta_d": val_hi < theta_d - 1e-9,
        "gap_below_theta_d": theta_d - val_hi,
        "num_exact_bnb": sum(1 for m in methods if m == "exact_bnb"),
        "a1_opt_C7": a1_opt.tolist(),
        "violated_on_tensor_prod": violated_on_tensor_prod[:10],
        "num_violated_on_tensor_prod": len(violated_on_tensor_prod),
        "violated_on_sample_delsarte_opt": tight_on_delsarte[:10],
        "num_violated_on_sample_delsarte_opt": len(tight_on_delsarte),
    }


# ---------------------------------------------------------------------------
# 3. Schur-Ring MILP (even integer pair counts n_k in 2Z_{>=0}) + Galois norm
# ---------------------------------------------------------------------------
def test_schur_milp_and_galois(d: int, info: dict) -> dict:
    """Test exact integer Schur-ring pair counts n_k in 2Z_{>=0} for M = floor(theta^d)
    (and check M = alpha(C_7^d) for d=1,2), plus exact Galois-norm lower bound when 7 not| M.
    """
    orbs = info["_orbs"]
    sizes = info["_sizes"]
    Q_sum = info["_Q_sum"]
    N_orb = len(orbs)
    idx_0 = orbs.index((d, 0, 0, 0))
    edge_idxs = [i for i, k in enumerate(orbs) if is_edge_orbit(k)]

    M_floor = int(math.floor(VARTHETA_C7 ** d))
    alphas = [exact_orbit_alpha(k, 7)[0] for k in orbs]

    results = {}
    if d <= 4:
        # Test feasibility of exact MILP: n_k = 2 * z_k (z_k in Z_{>=0}) for k != 0,
        # sum n_k = M^2, Q_sum @ n >= 0, WITH AND WITHOUT n_k <= M * alpha_k
        targets = [M_floor]
        if d == 2:
            targets = [11, 10]
        elif d == 3:
            targets = [36, 35, 34, 33]
        elif d == 4:
            targets = [121, 120]
        for M in targets:
            # Variables z_k >= 0 integer; n_k = 2*z_k for k != 0, n_0 = M
            integrality = np.ones(N_orb, dtype=np.int8)
            lb = np.zeros(N_orb)
            ub_oa = np.array([M * alphas[i] / 2.0 for i in range(N_orb)])
            ub_no_oa = np.array([M * float(sizes[i]) / 2.0 for i in range(N_orb)])
            # Fix z_0 = 0 and handle n_0 = M in RHS; fix edge z_ei = 0
            ub_oa[idx_0] = 0.0
            ub_no_oa[idx_0] = 0.0
            for ei in edge_idxs:
                ub_oa[ei] = 0.0
                ub_no_oa[ei] = 0.0
            # sum_{k != 0} 2 z_k = M^2 - M
            A_eq = np.ones((1, N_orb)) * 2.0
            A_eq[0, idx_0] = 0.0
            b_eq = np.array([float(M * M - M)])
            # Q_sum @ (2 z) >= -Q_sum[:, idx_0] * M
            A_ub = -2.0 * Q_sum
            b_ub = M * sizes.astype(np.float64)
            res = opt.milp(
                c=np.zeros(N_orb),
                integrality=integrality,
                bounds=opt.Bounds(lb, ub_oa),
                constraints=[
                    opt.LinearConstraint(A_eq, b_eq, b_eq),
                    opt.LinearConstraint(A_ub, -np.inf, b_ub),
                ],
                options={"time_limit": 5.0},
            )
            res_no_oa = opt.milp(
                c=np.zeros(N_orb),
                integrality=integrality,
                bounds=opt.Bounds(lb, ub_no_oa),
                constraints=[
                    opt.LinearConstraint(A_eq, b_eq, b_eq),
                    opt.LinearConstraint(A_ub, -np.inf, b_ub),
                ],
                options={"time_limit": 5.0},
            )
            # Check exact S_m values if feasible
            min_S = None
            b0_S = None
            sol_n = None
            if res.success:
                n_vec = 2.0 * np.round(res.x)
                n_vec[idx_0] = float(M)
                S_vec = Q_sum @ n_vec
                min_S = float(np.min(S_vec))
                b0_idxs = [i for i, k in enumerate(orbs) if k[1] == 0 and k[2] == 0 and k[3] >= 1]
                b0_S = float(np.sum(S_vec[b0_idxs]))
                sol_n = [int(x) for x in n_vec]
            results[f"M={M}"] = {
                "feasible": bool(res.success),
                "feasible_without_orbit_alpha": bool(res_no_oa.success),
                "status": int(res.status),
                "status_without_oa": int(res_no_oa.status),
                "message": res.message,
                "min_S": min_S,
                "S_B0": b0_S,
                "mod7": M % 7,
                "sample_n": sol_n if d <= 2 else None,
            }
            # Also test minimizing S_{B_0} over even-integer Schur-ring solutions!
            if res.success and d <= 3:
                b0_idxs = [i for i, k in enumerate(orbs) if k[1] == 0 and k[2] == 0 and k[3] >= 1]
                c_b0 = np.sum(2.0 * Q_sum[b0_idxs, :], axis=0)
                c_b0[idx_0] = 0.0
                res_min = opt.milp(
                    c=c_b0,
                    integrality=integrality,
                    bounds=opt.Bounds(lb, ub_oa),
                    constraints=[
                        opt.LinearConstraint(A_eq, b_eq, b_eq),
                        opt.LinearConstraint(A_ub, -np.inf, b_ub),
                    ],
                    options={"time_limit": 5.0},
                )
                if res_min.success:
                    n_v = 2.0 * np.round(res_min.x)
                    n_v[idx_0] = float(M)
                    results[f"M={M}"]["min_S_B0"] = float(np.sum((Q_sum @ n_v)[b0_idxs]))

    # Exact Galois-norm lower bound on delta = theta^d - M when 7 not| M:
    # For N = (I + e_Lov A_{C_7})^{otimes d}, eigenvalues are prod_j lam_{chi_j}
    lam1 = [1.0 + 2.0 * E_LOV_C7 * math.cos(2.0 * math.pi * k / 7.0) for k in range(4)]
    # lam1[0] = VARTHETA_C7, lam1[1] > 0, lam1[2] > 0, lam1[3] = 0
    # For any chi in B_0 = {0, +-3}^d \ {0}, lam_{2*chi} has factor lam1[1] on +-3,
    # and lam_{3*chi} has factor lam1[2] on +-3.
    # AM-GM on Galois triple {chi, 2*chi, 3*chi}:
    # |xhat(chi)|^2 * |xhat(2*chi)|^2 * |xhat(3*chi)|^2 >= 1 (when 7 not| M)
    # Using |xhat(chi)|^2 <= M^2, we get
    # lam_{2*chi}|xhat(2*chi)|^2 + lam_{3*chi}|xhat(3*chi)|^2 >= 2 * sqrt(lam_{2*chi}*lam_{3*chi}) / M
    # Summing over chi in B_0: sum = (2/M) * ((lam0 + 2*sqrt(lam1*lam2))^d - lam0^d)
    # And LHS <= 7^d * M * (1 - M / theta^d) = 7^d * M * delta / theta^d
    # => delta >= theta^d * 2 * ((lam0 + 2*sqrt(lam1*lam2))^d - lam0^d) / (7^d * M^2)
    base_gal = lam1[0] + 2.0 * math.sqrt(lam1[1] * lam1[2])
    gal_sum = (base_gal ** d - lam1[0] ** d)
    delta_lb_galois = (VARTHETA_C7 ** d) * 2.0 * gal_sum / ((7.0 ** d) * (M_floor ** 2))
    # Sharper: sum over ALL chi with m_3 >= 1 and m_2 == 0 or m_1 == 0?
    # Note: for chi with m_1 >= 1, m_2 == 0, m_3 >= 1: lam_{2*chi} = lam0^{m0} lam1^{m3} lam2^{m1} > 0,
    # while lam_{3*chi} = 0 because m_1 >= 1 maps to m_3! So only B_0 has BOTH 2*chi and 3*chi nonzero!
    return {
        "d": d,
        "M_floor": M_floor,
        "lam1_C7": lam1,
        "galois_base": base_gal,
        "galois_growth_ratio_vs_7_theta2": base_gal / (7.0 * VARTHETA_C7 ** 2),
        "delta_lb_galois_at_M_floor": delta_lb_galois,
        "milp_results": results,
    }


# ---------------------------------------------------------------------------
# 4. Exact Twisted Hecke Algebras H(G_d, H_0, eps) for all 4 1D chars of B_d
# ---------------------------------------------------------------------------
def test_twisted_hecke_algebras(d: int) -> dict:
    """Compute exact dimensions and spectra of H(G_d, H_0, eps) for the 4 1D
    characters eps in {++, -+, +-, --} of H_0 = Z_2^d rtimes S_d.
    """
    # ++: trivial on Z_2^d, trivial on S_d => compositions of d into 4 parts: C(d+3, 3)
    dim_pp = math.comb(d + 3, 3)
    # -+: sgn on each Z_2, trivial on S_d => multiset of d elements from {1, 2, 3}: C(d+2, 2)
    dim_mp = math.comb(d + 2, 2)
    # +-: trivial on Z_2^d, sgn on S_d => subset of d distinct elements from {0, 1, 2, 3}: C(4, d)
    dim_pm = math.comb(4, d) if d <= 4 else 0
    # --: sgn on each Z_2, sgn on S_d => subset of d distinct elements from {1, 2, 3}: C(3, d)
    dim_mm = math.comb(3, d) if d <= 3 else 0

    # Check whether H(G_d, H_0, -+) contains any non-trivial matrix with diagonal 1:
    # Since reflection r_j fixes 0 and eps_{-+}(r_j) = -1, T_{0,0} = -T_{0,0} => T_{0,0} = 0 identically!
    # Same for --. For +-, swapping coords fixes 0, so T_{0,0} = 0 for d >= 2!
    # Check eigenvalues of odd-in-each-coord algebra (for d=1, T(u) = sum_{j=1}^3 c_j (e_j - e_{-j}))
    # i*T is Hermitian with eigenvalues 2*sum c_j sin(2*pi*m*j/7) for m = +-1, +-2, +-3 (0 at m=0).
    # Test: if we add I to i*T (making Hermitian matrix M = I + i*T with M_{xx}=1, M_{xy}=0 on non-edges,
    # M_{xy} = i*c1 on edges), eigenvalues are 1 + 2*c1*sin(2*pi*m/7) (symmetric around 1!).
    # So lambda_max(I + i*T) = 1 + 2*|c1|*max|sin(2*pi*m/7)| >= 1, and lambda_min <= 1.
    # For M_{xy} = 1 on non-edges + i*c_e on edges: symmetrizing (M+M^T)/2 kills i*c_e
    # and cannot increase lambda_max (convexity of lambda_max)!
    sin_vals = [2.0 * math.sin(2.0 * math.pi * m / 7.0) for m in (1, 2, 3)]
    return {
        "d": d,
        "dim_eps_pp": dim_pp,
        "dim_eps_mp": dim_mp,
        "dim_eps_pm": dim_pm,
        "dim_eps_mm": dim_mm,
        "mp_forced_zero_diag": True,
        "pm_forced_zero_diag": d >= 2,
        "mm_forced_zero_diag": True,
        "d1_sin_spectrum": sin_vals if d == 1 else None,
        "note": "Twisted 1D-char Hecke algebras either vanish on the diagonal (mp, mm, pm for d>=2) or symmetrize via (M+M^T)/2 to the commutative ++ algebra (Bose-Mesner -> vartheta).",
    }


# ---------------------------------------------------------------------------
# 5. Burnside Fixed-Point Marks & Quotient-Graph Analysis for D_{14} wr S_d
# ---------------------------------------------------------------------------
def test_burnside_marks() -> dict:
    """Exact Burnside-ring fixed-point marks and orbit-quotient bounds on C_7."""
    # Subgroups of D_14 up to conjugacy: {1}, Z_2=<r>, Z_7=<t>, D_14
    subgroups = {}
    # Action on V = Z_7 (size 7)
    # {1}: 1 orbit of size 7 -> 7 fixed points
    subgroups["trivial"] = {"order": 1, "fixed_verts": 7, "orbit_sizes": [1]*7, "max_K_inv_indep": 3}
    # Z_2 = <x -> -x>: fixed={0}, pairs {1,6} (EDGE!), {2,5} (non-edge), {3,4} (EDGE!)
    subgroups["Z2_refl"] = {"order": 2, "fixed_verts": 1, "orbit_sizes": [1, 2, 2, 2],
                            "clique_orbits": [[1, 6], [3, 4]], "nonedge_orbits": [[0], [2, 5]],
                            "max_K_inv_indep": 2}
    # Z_7 = <x -> x+1>: 1 orbit of size 7 (contains edges!)
    subgroups["Z7_rot"] = {"order": 7, "fixed_verts": 0, "orbit_sizes": [7], "max_K_inv_indep": 0}
    # D_14: 1 orbit of size 7
    subgroups["D14"] = {"order": 14, "fixed_verts": 0, "orbit_sizes": [7], "max_K_inv_indep": 0}

    # Verify independence complex Ind(C_7) Euler characteristic and fixed-point subcomplexes Ind(C_7)^K
    # Exact independent sets of C_7
    ind_sets = []
    for mask in range(1 << 7):
        ok = True
        for i in range(7):
            if (mask & (1 << i)) and (mask & (1 << ((i + 1) % 7))):
                ok = False
                break
        if ok:
            ind_sets.append(mask)
    size_hist = Counter(m.bit_count() for m in ind_sets)
    euler_full = sum((-1) ** m.bit_count() for m in ind_sets)
    # Note: reduced Euler char of Ind(C_7) = -1 + 7 - 14 + 7 = -1? Check:
    # size 0: 1, size 1: 7, size 2: 14, size 3: 7 => 1 - 7 + 14 - 7 = 1 (reduced = 0, wait: Ind(C_7) ~ S^1 v S^1?!)
    # Check Z_2 = <x -> -x> fixed independent sets:
    def refl(m: int) -> int:
        out = 0
        for i in range(7):
            if m & (1 << i):
                out |= 1 << ((-i) % 7)
        return out
    z2_fixed = [m for m in ind_sets if refl(m) == m]
    z2_hist = Counter(m.bit_count() for m in z2_fixed)
    z2_euler = sum((-1) ** m.bit_count() for m in z2_fixed)

    # Check C_7^{boxtimes 2}: Burnside action of Z_2 = <(x,y)->(-x,-y)> and swap <(x,y)->(y,x)>
    # Fixed sets under diagonal refl: only (0,0) fixed; non-edge pairs give orbits of size 2
    # Quotient bound from Z_7 x {0}: alpha(C_7^{boxtimes d}) <= (7/2) * alpha(C_7^{boxtimes (d-1)}) (Bucket 1/7/16)
    return {
        "C7_subgroups": subgroups,
        "Ind_C7_size_hist": dict(sorted(size_hist.items())),
        "Ind_C7_total": len(ind_sets),
        "Ind_C7_euler_incl_empty": euler_full,
        "Ind_C7_Z2_fixed_hist": dict(sorted(z2_hist.items())),
        "Ind_C7_Z2_fixed_euler": z2_euler,
        "C7_Z7_quotient_rate": 3.5,
        "burnside_note": "Equivariant marks |V_d^K| average linearly to |I|*|V_d^K|/|V_d|; K-orbit quotient gives fractional clique cover rate 7/2 = 3.5; Ind(C_7)^K gives only lower bounds on alpha (K-invariant independent sets) and homotopy Euler chars.",
    }


# ---------------------------------------------------------------------------
# 6. Exact Analysis of Staged Record Codes (d=4 M=108, d=5 M=367) + Exact d=1,2,3
#    Schur-Ring Distance Distribution, Dual S_m, Galois Norm, Mod-7, Wielandt F_2
# ---------------------------------------------------------------------------
def load_witness(rel_path: str) -> list[tuple[int, ...]]:
    with open(REPO_ROOT / rel_path) as f:
        data = json.load(f)
    return [tuple(int(x) for x in v) for v in data["vertices"]]


def verify_independent_set(verts: list[tuple[int, ...]], n: int = 7) -> bool:
    d = len(verts[0])
    s = set(verts)
    if len(s) != len(verts):
        return False
    for i in range(len(verts)):
        vi = verts[i]
        for j in range(i + 1, len(verts)):
            vj = verts[j]
            adj = True
            for c in range(d):
                if (vi[c] - vj[c]) % n not in (0, 1, n - 1):
                    adj = False
                    break
            if adj:
                return False
    return True


def analyze_code_in_schur_ring(name: str, verts: list[tuple[int, ...]], d: int, info: dict, n: int = 7) -> dict:
    """Compute exact Schur-ring distance counts n_k, dual character sums S_m,
    Wielandt F_2 congruence (D^2 = D^(2) mod 2), F_7 augmentation-ideal Loewy depth,
    and Galois-norm statistics for a verified independent set I subset C_n^{boxtimes d}.
    """
    M = len(verts)
    orbs = info["_orbs"]
    sizes = info["_sizes"]
    Q_sum = info["_Q_sum"]
    orb_idx = {k: i for i, k in enumerate(orbs)}
    r = n // 2 + 1

    # Exact difference counts r_I(z) and orbit counts n_k
    diff_counts: Counter[tuple[int, ...]] = Counter()
    n_counts = np.zeros(len(orbs), dtype=np.int64)
    for x in verts:
        for y in verts:
            z = tuple((x[c] - y[c]) % n for c in range(d))
            diff_counts[z] += 1
            hist = [0] * r
            for c in range(d):
                hist[lee_dist(n, z[c])] += 1
            n_counts[orb_idx[tuple(hist)]] += 1

    assert int(n_counts.sum()) == M * M
    edge_sum = sum(int(n_counts[i]) for i, k in enumerate(orbs) if is_edge_orbit(k))
    assert edge_sum == 0, f"{name} has {edge_sum} edges!"

    # Dual sums S_m = sum_{chi in T_m} |xhat(chi)|^2
    S_vec = Q_sum @ n_counts.astype(np.float64)
    assert np.min(S_vec) >= -1e-7

    # Exact FFT to check mod-7 non-vanishing and Galois orbit norms
    arr = np.zeros((n,) * d, dtype=np.float64)
    for v in verts:
        arr[v] = 1.0
    fft_vals = np.fft.fftn(arr)
    abs2 = np.abs(fft_vals) ** 2

    # B_0 = {0, 3, 4}^d \ {0} (for n=7)
    b0_mass = 0.0
    min_abs2 = float("inf")
    min_gal_prod = float("inf")
    max_gal_prod = 0.0
    if n == 7:
        for chi in itertools.product(range(7), repeat=d):
            val = float(abs2[chi])
            if val < min_abs2:
                min_abs2 = val
            if all(c in (0, 3, 4) for c in chi) and any(c != 0 for c in chi):
                b0_mass += val
            if any(c != 0 for c in chi):
                c2 = tuple((2 * c) % 7 for c in chi)
                c3 = tuple((3 * c) % 7 for c in chi)
                prod = val * float(abs2[c2]) * float(abs2[c3])
                if prod < min_gal_prod:
                    min_gal_prod = prod
                if prod > max_gal_prod:
                    max_gal_prod = prod

    # Wielandt F_2 identity: D^2 == D^(2) (mod 2) in F_2[Z_n^d]
    # Check directly on group ring (exact integer arithmetic)
    d2_mismatch = 0
    if n ** d <= 2401:
        keys = list(diff_counts.keys())
        # Compute coeff of D^2 mod 2
        d2_mod2: dict[tuple[int, ...], int] = {}
        for z1 in keys:
            if diff_counts[z1] % 2 == 0:
                continue
            for z2 in keys:
                if diff_counts[z2] % 2 == 0:
                    continue
                z = tuple((z1[c] + z2[c]) % n for c in range(d))
                d2_mod2[z] = d2_mod2.get(z, 0) ^ 1
        d_sq_mod2: dict[tuple[int, ...], int] = {}
        for z1 in keys:
            if diff_counts[z1] % 2 == 0:
                continue
            z = tuple((2 * z1[c]) % n for c in range(d))
            d_sq_mod2[z] = 1
        all_keys = set(d2_mod2.keys()) | set(d_sq_mod2.keys())
        for z in all_keys:
            if d2_mod2.get(z, 0) != d_sq_mod2.get(z, 0):
                d2_mismatch += 1

    # F_7 augmentation-ideal Loewy depth of x_I: smallest deg >= 0 with sum_{x in I} prod x_j^{e_j} != 0 mod 7
    loewy_depth_xI = None
    if n == 7:
        for deg in range(min(d, 2) + 1):
            found_nz = False
            for exps in itertools.product(range(deg + 1), repeat=d):
                if sum(exps) != deg:
                    continue
                tot = 0
                for v in verts:
                    term = 1
                    for c in range(d):
                        term = (term * pow(v[c], exps[c], 7)) % 7
                    tot = (tot + term) % 7
                if tot != 0:
                    found_nz = True
                    break
            if found_nz:
                loewy_depth_xI = deg
                break

    # Ratio n_{(0,0,0,d)} / (M * alpha)
    idx_all3 = orb_idx.get((0, 0, 0, d))
    n_all3 = int(n_counts[idx_all3]) if idx_all3 is not None else None
    ratio_n_all3 = (n_all3 / M) if idx_all3 is not None else None

    return {
        "name": name,
        "n": n,
        "d": d,
        "M": M,
        "M_mod7": M % 7,
        "n_all3": n_all3,
        "n_all3_over_M": ratio_n_all3,
        "S_B0_total": b0_mass,
        "S_B0_normalized": b0_mass / (n ** d * M),
        "min_abs2_xhat": min_abs2,
        "min_galois_triple_prod": min_gal_prod,
        "max_galois_triple_prod": max_gal_prod,
        "wielandt_F2_mismatch": d2_mismatch,
        "F7_loewy_depth_xI": loewy_depth_xI,
        "num_nonzero_orbits": int(np.sum(n_counts > 0)),
        "total_orbits": len(orbs),
    }


# ---------------------------------------------------------------------------
# 7. Exact Calibration Compass: C_5, Cbar_7, G_27
# ---------------------------------------------------------------------------
def test_calibration_compass() -> dict:
    # C_5^1 and C_5^2 Delsarte LP
    c5_d1 = test_schur_delsarte_lp(1, n=5)
    c5_d2 = test_schur_delsarte_lp(2, n=5)

    # Cbar_7 Delsarte LP (edges are Lee dist 2, 3; non-edges are Lee dist 1)
    orbs, sizes, P, Q_sum = scheme_eigenmatrices(1, n=7)
    idx0_cb = orbs.index((1, 0, 0, 0))
    idx2_cb = orbs.index((0, 0, 1, 0))
    idx3_cb = orbs.index((0, 0, 0, 1))
    a = cp.Variable(4, nonneg=True)
    prob = cp.Problem(
        cp.Maximize(cp.sum(a)),
        [a[idx0_cb] == 1.0, a[idx2_cb] == 0.0, a[idx3_cb] == 0.0, Q_sum @ a >= 0],
    )
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    cbar7_val = float(prob.value)

    # G_27 = SRG(27, 10, 1, 5) Schur-ring / Bose-Mesner Delsarte LP
    # Eigenvalues of A (k=10): 10 (mult 1), r=1 (mult 20), s=-5 (mult 6)
    # Check: 1 + 20 + 6 = 27; 10 + 20*1 + 6*(-5) = 0; 100 + 20 + 150 = 270 = 27*10.
    # For Abar (k=16): 16 (mult 1), -2 (mult 20), 4 (mult 6).
    P_g27 = np.array([
        [1.0, 10.0, 16.0],
        [1.0, 1.0, -2.0],
        [1.0, -5.0, 4.0],
    ])
    sizes_g27 = np.array([1.0, 10.0, 16.0])
    mults_g27 = np.array([1.0, 20.0, 6.0])
    Q_g27 = (mults_g27[:, None] / sizes_g27[None, :]) * P_g27
    ag = cp.Variable(3, nonneg=True)
    pg = cp.Problem(cp.Maximize(cp.sum(ag)), [ag[0] == 1.0, ag[1] == 0.0, Q_g27 @ ag >= 0])
    pg.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    g27_delsarte = float(pg.value)

    # G_27 orbit alpha check: does a_2 = 8 violate alpha(non-neighbors of 0 in G_27)?
    # Actually non-neighbors of 0 in G_27 form Schlafli graph complement (16 verts, alpha=4) or similar;
    # Wait: in G_27 (Theta(G_27) <= 7), alpha(G_27) = 6! So alpha(non-neighbors of 0) <= 5!
    # Therefore a_2 <= 5 gives 1 + a_2 <= 6 = alpha(G_27) < 7 < 9!
    # Build G_27 explicitly as generalized quadrangle / affine construction:
    # Actually Schlafli complement is SRG(16, 6, 2, 2) = Shrikhande or 4x4 rook graph!
    # The complement of 4x4 rook graph has alpha = 4.
    # For G_27 = complement of Schlafli? No, G_27 = SRG(27, 10, 1, 5) is the intersection graph
    # of the 27 lines on a cubic surface (adjacent = intersecting)!
    # Non-neighbors of a line = the 16 lines skew to it!
    # The maximum number of mutually skew lines on a cubic surface is 6 (a half of a double-six),
    # so including the line itself = 6 -> at most 5 skew lines mutually skew to a fixed line!
    # So alpha(Nbar(0)) = 5, hence a_2 <= 5 -> 1 + a_2 <= 6 (trivial since we need alpha(G_27) to bound it!).
    # Wait: on C_7^d, we did NOT use alpha(G) — we only used alpha(T_k) for individual H_0-orbits!

    return {
        "C5_d1_delsarte": c5_d1["highs_val"],
        "C5_d2_delsarte": c5_d2["highs_val"],
        "C5_d1_exact": VARTHETA_C5,
        "C5_d2_exact": 5.0,
        "Cbar7_delsarte": cbar7_val,
        "Cbar7_exact": 7.0 / VARTHETA_C7,
        "G27_delsarte": g27_delsarte,
        "G27_haemers_true_upper": 7.0,
        "G27_note": "Commutative Bose-Mesner Delsarte LP gives vartheta(G_27)=9.0, blind to Haemers rank bound 7.0.",
    }


# ---------------------------------------------------------------------------
# 8. Exact Test of Schur-Ring Non-Negative Determinant / Permanent / Immanant
#    on B_opt^{otimes d}|_I (character-ring / Lieb / Schur permanent bound)
# ---------------------------------------------------------------------------
def test_permanent_immanant_bound() -> dict:
    """For Lovasz primal matrix B_opt = (1/vartheta) * (I + e_Lov A_{C_7})?
    Wait: check exact Lovasz primal matrix B on C_7:
    B_{xx} = 1, B_{xy} = 0 on non-edges? No:
      min lambda_max(A) s.t. A_{xx} = 1, A_{xy} = 1 on non-edges -> A_opt = J_7 - (1/e_Lov) * ...
    Specifically on C_7:
      N = I + e_Lov A_{C_7} >= 0, N_{xx} = 1, N_{xy} = 0 on non-edges, N_{xy} = e_Lov on edges.
      lambda_0(N) = vartheta(C_7), lambda_3(N) = 0.
      A_opt = J_7 - (7 - vartheta)/(2) * (-A_{C_7}) -> actually:
      A_opt has A_{xx} = 1, A_{xy} = 1 on non-edges, A_{xy} = c on edges:
      lambda_0 = 7 + 2(c - 1) = 5 + 2c; lambda_1 = -2 + 2(c-1)cos(2pi/7)? Wait:
      A_opt = J_7 + (c - 1) A_{C_7}. Set lambda_0 = lambda_3:
      7 + 2(c - 1) = 2(c - 1) cos(6pi/7) => c - 1 = -7 / (2(1 - cos(6pi/7))) = -7 / (2(1 + cos(pi/7))).
    Check: lambda_0 = 7 - 7/(1+cos(pi/7)) = 7 cos(pi/7)/(1+cos(pi/7)) = vartheta(C_7)!
    """
    c_minus_1 = -7.0 / (2.0 * (1.0 + math.cos(math.pi / 7.0)))
    c_edge = 1.0 + c_minus_1
    A_opt = np.ones((7, 7))
    for i in range(7):
        A_opt[i, (i + 1) % 7] = c_edge
        A_opt[i, (i - 1) % 7] = c_edge
    eigs_A = np.linalg.eigvalsh(A_opt)
    assert abs(eigs_A[-1] - VARTHETA_C7) < 1e-12

    # P = vartheta * I - A_opt >= 0. On ANY independent set I of size M, P|_I = vartheta * I_M - J_M.
    # So P|_I is S_M-invariant! Every immanant imm_lam(P|_I) depends only on (vartheta, M, lam),
    # and det(P|_I) = (vartheta - M) * vartheta^{M-1} >= 0 <=> M <= vartheta.
    # Compute perm(P|_I) for M = 1..4:
    perms = {}
    for M in range(1, 5):
        mat = VARTHETA_C7 * np.eye(M) - np.ones((M, M))
        # Exact permanent for small M
        tot = 0.0
        for p in itertools.permutations(range(M)):
            prod = 1.0
            for i in range(M):
                prod *= mat[i, p[i]]
            tot += prod
        perms[f"M={M}"] = {"det": float(np.linalg.det(mat)), "perm": tot}

    # Check dual PSD matrix B_opt (theta(Cbar_7) side: B_{xx}=1, B_{xy}=0 on edges, B_{xy}>=0 on non-edges)
    # B_opt = (1/7) * (I + e_Lov A_{C_7})? No, B has zero on edges:
    # B = I + b2 A_2 + b3 A_3, with lambda_min = 0 -> max lambda_max = vartheta(C_7)!
    P1, _ = base_eigenmatrix(7)
    b = cp.Variable(4)
    cons = [b[0] == 1.0, b[1] == 0.0, P1 @ b >= 0]
    pb = cp.Problem(cp.Maximize((P1 @ b)[0]), cons)
    pb.solve(solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    b_opt = np.array(b.value, dtype=np.float64)
    # Normalize so sum b_i = 1? No, B_opt has B_{xx}=1, B_{xy}=0 on edges, lambda_0(B_opt) = vartheta(C_7)
    # Check perm(B_opt|_I) on I = {0, 2, 4} (size 3)
    B_mat = np.zeros((7, 7))
    for i in range(7):
        for j in range(7):
            B_mat[i, j] = b_opt[lee_dist(7, i - j)]
    B_I = B_mat[np.ix_([0, 2, 4], [0, 2, 4])]
    perm_BI = sum(math.prod(B_I[i, p[i]] for i in range(3)) for p in itertools.permutations(range(3)))
    det_BI = float(np.linalg.det(B_I))

    return {
        "c_edge_A_opt": c_edge,
        "lambda_max_A_opt": float(eigs_A[-1]),
        "A_opt_complement_P_det_perm": perms,
        "b_opt_C7": b_opt.tolist(),
        "b_opt_lambda0": float((P1 @ b_opt)[0]),
        "b_opt_eigs": (P1 @ b_opt).tolist(),
        "B_I_024_det": det_BI,
        "B_I_024_perm": perm_BI,
        "note": "On I, P|_I = vartheta^d I_M - J_M is strictly S_M-invariant so det/perm/immanants give only M <= vartheta^d; on B_opt (where B_{xy} varies across Lee distances 2,3), Marcus permanent LB is trivial (prod B_{xx}=1) and det(I - B|_I/vartheta) >= 0 reduces to vartheta^d.",
    }


def main() -> None:
    delsarte_results = []
    orbit_alpha_results = []
    milp_galois_results = []
    hecke_results = []

    print("=== Running Schur-ring / Hecke / Burnside probe on C_7^{boxtimes d}, d=1..5 ===", flush=True)
    for d in range(1, 6):
        info = test_schur_delsarte_lp(d, n=7)
        delsarte_results.append({k: v for k, v in info.items() if not k.startswith("_")})
        print(
            f"d={d}: orbs={info['num_orbits']:2d}  HiGHS={info['highs_val']:.10f}  "
            f"CLARABEL={info['clarabel_val']:.10f}  theta^d={info['theta_d']:.10f}  "
            f"diff={info['solver_diff']:.2e}  a_all3={info['a_all3_hi']:.6f}",
            flush=True,
        )

        oa = test_schur_orbit_alpha_cuts(d, info)
        orbit_alpha_results.append(oa)
        print(
            f"  [Orbit-alpha cuts] d={d}: val={oa['val_with_orbit_alpha_highs']:.10f}  "
            f"rate={oa['per_dim_rate']:.10f}  beats_theta={oa['beats_theta_d']}  "
            f"viol_on_prod={oa['num_violated_on_sample_delsarte_opt']}  "
            f"exact_bnb={oa['num_exact_bnb']}",
            flush=True,
        )

        mg = test_schur_milp_and_galois(d, info)
        milp_galois_results.append(mg)
        print(
            f"  [Galois/MILP] d={d}: M_floor={mg['M_floor']}  "
            f"delta_lb_galois={mg['delta_lb_galois_at_M_floor']:.3e}  "
            f"milp_oa={ {k: v['feasible'] for k, v in mg['milp_results'].items()} }  "
            f"milp_no_oa={ {k: v['feasible_without_orbit_alpha'] for k, v in mg['milp_results'].items()} }",
            flush=True,
        )

        hk = test_twisted_hecke_algebras(d)
        hecke_results.append(hk)

    # Analyze exact codes d=1..5
    code_results = []
    exact_codes = [
        ("C7_d1_M3", [(0,), (2,), (4,)], 1),
        ("C7_d2_M10", [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)], 2),
    ]
    # Note: verify C7_d2_M10 or construct exact canonical 10-set via Z_10: k -> (k mod 7, 2k mod 7) ? No: (k, 2k) mod 7 is size 7;
    # Canonical C7^2 M=10: let's build by quick exact check if above has an edge
    for name, verts, d in exact_codes:
        if not verify_independent_set(verts, 7):
            # Fallback: quick exact search for M=10 on C_7^2 via cyclic-ish construction
            # Known M=10: (0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4) -> check (0,2)-(1,4): diff (-1,-2) OK; (2,6)-(3,3): OK; (4,5)-(5,2): OK; (6,4)-(0,0): (-1,4) OK
            # Use standard backtracking to get exact M=10
            pts = list(itertools.product(range(7), repeat=2))
            adj = [0] * 49
            for i in range(49):
                for j in range(i + 1, 49):
                    if ((pts[i][0] - pts[j][0]) % 7 in (0, 1, 6)) and ((pts[i][1] - pts[j][1]) % 7 in (0, 1, 6)):
                        adj[i] |= 1 << j
                        adj[j] |= 1 << i
            # Fix (0,0) and (0,2)
            found = []
            def find10(cand: int, chosen: list[int]) -> bool:
                if len(chosen) == 10:
                    found.extend(chosen)
                    return True
                if len(chosen) + cand.bit_count() < 10:
                    return False
                while cand:
                    lsb = cand & -cand
                    v = lsb.bit_length() - 1
                    chosen.append(v)
                    if find10(cand & ~lsb & ~adj[v], chosen):
                        return True
                    chosen.pop()
                    cand &= ~lsb
                return False
            assert find10(((1 << 49) - 1) & ~1 & ~adj[0], [0])
            verts = [pts[i] for i in found]
            assert verify_independent_set(verts, 7)
        info = test_schur_delsarte_lp(d, n=7)
        cr = analyze_code_in_schur_ring(name, verts, d, info, n=7)
        code_results.append(cr)
        print(f"[Code] {name}: M={cr['M']} (mod7={cr['M_mod7']})  n_all3/M={cr['n_all3_over_M']:.4f}  S_B0_norm={cr['S_B0_normalized']:.6f}  min_gal_prod={cr['min_galois_triple_prod']:.3f}  F2_err={cr['wielandt_F2_mismatch']}  loewy={cr['F7_loewy_depth_xI']}", flush=True)

    # Load staged d=4 M=108 and d=5 M=367
    for name, rel_p, d in [
        ("C7_d4_M108", "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json", 4),
        ("C7_d5_M367", "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", 5),
    ]:
        verts = load_witness(rel_p)
        assert verify_independent_set(verts, 7)
        info = test_schur_delsarte_lp(d, n=7)
        cr = analyze_code_in_schur_ring(name, verts, d, info, n=7)
        code_results.append(cr)
        print(f"[Code] {name}: M={cr['M']} (mod7={cr['M_mod7']})  n_all3/M={cr['n_all3_over_M']:.4f}  S_B0_norm={cr['S_B0_normalized']:.6f}  min_gal_prod={cr['min_galois_triple_prod']:.3f}  F2_err={cr['wielandt_F2_mismatch']}  loewy={cr['F7_loewy_depth_xI']}", flush=True)

    burnside = test_burnside_marks()
    calib = test_calibration_compass()
    perm_imm = test_permanent_immanant_bound()
    print(f"[Calibration] {calib}", flush=True)
    print(f"[Burnside] Ind(C7) hist={burnside['Ind_C7_size_hist']} euler={burnside['Ind_C7_euler_incl_empty']} Z2_hist={burnside['Ind_C7_Z2_fixed_hist']}", flush=True)
    print(f"[Perm/Imm] B_I det={perm_imm['B_I_024_det']:.6f} perm={perm_imm['B_I_024_perm']:.6f}", flush=True)

    out = {
        "agent": "r2_p1g3_w3",
        "vartheta_c7": VARTHETA_C7,
        "theta_lb_lean": THETA_LB_LEAN,
        "delsarte_schur_ring_d1_to_d5": delsarte_results,
        "schur_orbit_alpha_cuts_d1_to_d5": orbit_alpha_results,
        "schur_milp_and_galois_d1_to_d5": milp_galois_results,
        "twisted_hecke_algebras_d1_to_d5": hecke_results,
        "burnside_marks_C7": burnside,
        "record_codes_schur_analysis": code_results,
        "calibration_compass": calib,
        "permanent_immanant_check": perm_imm,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
