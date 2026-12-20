#!/usr/bin/env python3
"""Independent symmetry-reduced NPA / moment probe for alpha*(C7 x C7).

Run from the campaign root (or anywhere):

    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/npa_probe.py

Only file written: results/npa_probe.json (next to this campaign directory).

What this script does
---------------------
1. Builds G = C7 (strong) C7 on Z7^2 and its full Aut(G) orbit data.
2. Formalizes the CLMW definition of alpha*(G):

       alpha*(G) = max m  s.t.  there exist d, PSD rho, PSD rho_i^u
                  (i=1..m, u in V(G)) with
                    sum_u rho_i^u = rho   for every i,
                    rho_i^u rho_j^v = 0   for i != j and u ~= v
                  (u ~= v means u = v or u adjacent to v).

   Using Tr(A^2) <= (Tr A)^2 for PSD A, the level-1 (degree-2) tracial moment
   relaxation is set up with monomials {1} U {rho_i^u}.  It is exactly the
   symmetry-reduced SDP described in notes/npa_audit.md.  For m=11 it has 21
   scalar variables after S_m x Aut(G) symmetry (one first moment p, ten
   same-message second moments a_d, ten different-message second moments b_d)
   and PSD blocks of size 50 and 49.  It is equivalent (for this feasibility
   question) to a homogeneous problem in a,b alone (S := sum_d n_d a_d = 1).

3. Exhibits an explicit feasible point of the *full, unreduced* 540 x 540
   moment matrix at m=11 (a=e_(0,0), b = LP optimum, p=1/N) and verifies all
   moment/SDP constraints directly.  Hence the level-1 moment relaxation does
   NOT exclude m=11.  Its feasibility threshold in m is numerically
   theta(C7)^2 = 11.0069156990... > 11 (the LP subfamily a=(a0,0,...,0)
   attains theta7^2 exactly; CLARABEL/SCS agree within solver accuracy).

4. Reports non-convergence / exact blocker for the next level (degree-3
   localizing matrix): counts of triple-moment orbits and the symmetry blocks
   of the 540 x 540 localizing matrix under S_10 x D4.  The 540 x 540 complex
   PSD problem is too heavy for CVXPY/CLARABEL on this CPU within a short
   probe; the exact block sizes are recorded so it can be assembled as ten
   small blocks (max size 24) in a follow-up.

5. Records the relation to the prior NPA-(1+AB) computations (Cycle 25/27/28):
   those bound the *projective* quantum independence number alpha_q and a
   blow-up limit alpha_q^* of a relaxed (non-submultiplicative) parameter;
   alpha_q <= alpha*, so they do NOT upper-bound alpha* or exclude m=11.

The script does not use a GPU.
"""
from __future__ import annotations

import json
import os
import sys
import time
import warnings
from pathlib import Path

for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import numpy as np
import cvxpy as cp
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "results" / "npa_probe.json"

N = 49
Q = 7
VERTICES = [(a, b) for a in range(Q) for b in range(Q)]


# ---------------------------------------------------------------------------
# Basic geometry of C7 (strong) C7
# ---------------------------------------------------------------------------
def _norm7(x: int) -> int:
    return min(x % 7, (-x) % 7)


def vertex_orbit(dx: int, dy: int):
    a, b = _norm7(dx), _norm7(dy)
    return (min(a, b), max(a, b))


ORBITS = sorted({vertex_orbit(x, y) for x in range(7) for y in range(7)})
ORBIT_INDEX = {o: i for i, o in enumerate(ORBITS)}
N_ORBITS = len(ORBITS)
ORBIT_COUNTS = np.array(
    [sum(vertex_orbit(x, y) == o for x in range(7) for y in range(7)) for o in ORBITS],
    dtype=float,
)
CLOSED_ORBITS = [ORBIT_INDEX[(0, 0)], ORBIT_INDEX[(0, 1)], ORBIT_INDEX[(1, 1)]]


def adjacency_matrix() -> np.ndarray:
    A = np.zeros((N, N), dtype=bool)
    for i, (x1, y1) in enumerate(VERTICES):
        for j, (x2, y2) in enumerate(VERTICES):
            if i == j:
                continue
            dx, dy = (x2 - x1) % 7, (y2 - y1) % 7
            if max(_norm7(dx), _norm7(dy)) <= 1:
                A[i, j] = True
    return A


ADJ = adjacency_matrix()
# closed neighbourhood relation u ~= v  (equal or adjacent)
CLOSED = ADJ.copy()
np.fill_diagonal(CLOSED, True)

# Fourier eigenvalue matrix: P[k, d] = sum_{offset in orbit d} exp(2 pi i k.offset / 7)
KS = [(a, b) for a in range(7) for b in range(7)]
P_FOURIER = np.zeros((49, N_ORBITS), dtype=float)
for ik, k in enumerate(KS):
    for io, o in enumerate(ORBITS):
        s = 0.0
        for x in range(7):
            for y in range(7):
                if vertex_orbit(x, y) == o:
                    s += np.cos(2.0 * np.pi * (k[0] * x + k[1] * y) / 7.0)
        P_FOURIER[ik, io] = s

THETA7 = 7.0 * np.cos(np.pi / 7.0) / (1.0 + np.cos(np.pi / 7.0))
THETA7_SQ = float(THETA7**2)


def check_aut_orbit_fourier() -> dict:
    """Sanity: Fourier eigenvalues are equal on Aut-orbits and P[0] = counts."""
    rows = {}
    for ik, k in enumerate(KS):
        key = vertex_orbit(*k)
        rows.setdefault(key, set()).add(tuple(np.round(P_FOURIER[ik], 10)))
    consistent = all(len(v) == 1 for v in rows.values())
    return {
        "fourier_rows_equal_on_aut_orbits": bool(consistent),
        "n_k_orbits": len(rows),
        "P_row0_equals_orbit_counts": bool(np.allclose(P_FOURIER[0], ORBIT_COUNTS)),
    }


# ---------------------------------------------------------------------------
# Level-1 (degree-2) moment relaxation for alpha*
# ---------------------------------------------------------------------------
def solve_lp_subfamily() -> dict:
    """Maximize t = min_{k!=0} lambda_B(k) over b>=0, sum n_d b_d = 1, b closed = 0.

    With a = e_(0,0), lambda_A == 1, so m = 1 - 1/t.  This LP is a feasible
    subfamily (in fact numerically optimal for the full level-1 SDP).  Its
    optimum is t* = -1/(theta7^2 - 1), hence m* = theta7^2.
    """
    allowed = [i for i in range(N_ORBITS) if i not in CLOSED_ORBITS]
    na = len(allowed)
    A_ub = np.zeros((48, na + 1))
    for k in range(1, 49):
        A_ub[k - 1, :na] = -P_FOURIER[k, allowed]
        A_ub[k - 1, na] = 1.0
    b_ub = np.zeros(48)
    A_eq = np.zeros((1, na + 1))
    A_eq[0, :na] = ORBIT_COUNTS[allowed]
    c = np.zeros(na + 1)
    c[na] = -1.0  # maximize t
    bounds = [(0.0, None)] * na + [(None, None)]
    res = linprog(
        c,
        A_ub=A_ub,
        b_ub=b_ub,
        A_eq=A_eq,
        b_eq=np.array([1.0]),
        bounds=bounds,
        method="highs",
    )
    if not res.success:
        return {"success": False, "message": res.message}
    t_star = float(res.x[na])
    m_star = float(1.0 - 1.0 / t_star)
    b = np.zeros(N_ORBITS)
    b[allowed] = res.x[:na]
    return {
        "success": True,
        "message": res.message,
        "allowed_orbits": [list(ORBITS[i]) for i in allowed],
        "b_orbit_values": [float(x) for x in b],
        "b_orbit_labels": [list(o) for o in ORBITS],
        "t_star": t_star,
        "m_star": m_star,
        "theta7_sq": THETA7_SQ,
        "m_star_minus_theta7_sq": float(m_star - THETA7_SQ),
        "analytic_t_star": float(-1.0 / (THETA7_SQ - 1.0)),
        "analytic_t_star_error": float(abs(t_star - (-1.0 / (THETA7_SQ - 1.0)))),
        "b_orbit_sum": float(ORBIT_COUNTS @ b),
    }


def build_witness(m: int, b: np.ndarray, p: float, a: np.ndarray | None = None) -> dict:
    """Explicit full (unreduced) moment matrix at the LP-optimal b."""
    if a is None:
        a = np.zeros(N_ORBITS)
        a[0] = 1.0  # a = (1,0,...,0)
    n = 1 + m * N
    M = np.zeros((n, n), dtype=float)
    M[0, 0] = 1.0
    for i in range(m):
        for u in range(N):
            M[0, 1 + i * N + u] = p
            M[1 + i * N + u, 0] = p
    for i in range(m):
        for j in range(m):
            for u in range(N):
                uu = VERTICES[u]
                for v in range(N):
                    vv = VERTICES[v]
                    o = ORBIT_INDEX[vertex_orbit(vv[0] - uu[0], vv[1] - uu[1])]
                    if i == j:
                        val = a[o]
                    else:
                        val = b[o] if not CLOSED[u, v] else 0.0
                    M[1 + i * N + u, 1 + j * N + v] = val
    eigs = np.linalg.eigvalsh(M)
    # Direct checks on the full unreduced moment matrix
    zero_viol = 0.0
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            for u in range(N):
                for v in range(N):
                    if CLOSED[u, v]:
                        zero_viol = max(zero_viol, abs(M[1 + i * N + u, 1 + j * N + v]))
    # sum consistency: sum_u M[(i,u),(j,v)] independent of i
    sum_viol = 0.0
    for j in range(m):
        for v in range(N):
            sums = [
                sum(M[1 + i * N + u, 1 + j * N + v] for u in range(N)) for i in range(m)
            ]
            sum_viol = max(sum_viol, max(sums) - min(sums))
    first_row_sum_viol = max(
        abs(sum(M[0, 1 + i * N + u] for u in range(N)) - 1.0) for i in range(m)
    )
    return {
        "m": m,
        "dim": n,
        "p": float(p),
        "a_orbit_values": [float(x) for x in a],
        "b_orbit_values": [float(x) for x in b],
        "M00": float(M[0, 0]),
        "min_eigenvalue_M": float(eigs[0]),
        "max_eigenvalue_M": float(eigs[-1]),
        "min_entry_M": float(M.min()),
        "max_zero_product_violation": float(zero_viol),
        "max_sum_consistency_violation": float(sum_viol),
        "max_first_row_sum_violation": float(first_row_sum_viol),
        "M_symmetric_error": float(np.max(np.abs(M - M.T))),
        "is_psd": bool(eigs[0] >= -1e-12),
        "feasible_tolerance_1e-10": bool(
            eigs[0] >= -1e-10
            and zero_viol <= 1e-12
            and sum_viol <= 1e-10
            and first_row_sum_viol <= 1e-12
            and M.min() >= 0.0
        ),
    }


def reduced_margins(m: int, a: np.ndarray, b: np.ndarray) -> dict:
    lam_a = P_FOURIER @ a
    lam_b = P_FOURIER @ b
    # PSD block on 1^perp in the trivial message sector: lam_a(k) + (m-1) lam_b(k)
    c_eigs = np.array([lam_a[k] + (m - 1.0) * lam_b[k] for k in range(1, 49)])
    diff = lam_a - lam_b
    S_a = float(ORBIT_COUNTS @ a)
    S_b = float(ORBIT_COUNTS @ b)
    return {
        "m": m,
        "S_a": S_a,
        "S_b": S_b,
        "lambda_A_all_ones_error": float(np.max(np.abs(lam_a - 1.0))),
        "min_lambda_A_minus_lambda_B": float(diff.min()),
        "min_lambda_A_plus_m_minus_1_lambda_B_nonzero": float(c_eigs.min()),
        "min_a": float(a.min()),
        "min_b": float(b.min()),
        "b_closed_orbit_values": [float(b[i]) for i in CLOSED_ORBITS],
    }


def solve_feas_sdp(m: int, solver_name: str = "CLARABEL") -> dict:
    """Full 21-variable symmetry-reduced level-1 feasibility SDP at fixed m."""
    a = cp.Variable(N_ORBITS, nonneg=True)
    b = cp.Variable(N_ORBITS, nonneg=True)
    cons = [b[i] == 0.0 for i in CLOSED_ORBITS]
    lam_a = P_FOURIER @ a
    lam_b = P_FOURIER @ b
    cons += [lam_a - lam_b >= 0.0]
    cons += [lam_a[k] + (m - 1.0) * lam_b[k] >= 0.0 for k in range(1, 49)]
    cons += [ORBIT_COUNTS @ a == 1.0, ORBIT_COUNTS @ b == 1.0]
    prob = cp.Problem(cp.Minimize(0.0), cons)
    t0 = time.perf_counter()
    warn_messages = []
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            if solver_name == "CLARABEL":
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
            else:
                prob.solve(solver=cp.SCS, eps_abs=1e-10, eps_rel=1e-10, max_iters=200000)
        except Exception as exc:  # solver refusal
            warn_messages = [f"exception {type(exc).__name__}: {exc}"]
        for w in caught:
            warn_messages.append(str(w.message))
    dt = time.perf_counter() - t0
    out = {
        "m": float(m),
        "solver": solver_name,
        "status": prob.status,
        "solver_status_raw": getattr(prob.solver_stats, "status", None)
        if prob.solver_stats is not None
        else None,
        "solve_time_s": dt,
        "warnings": warn_messages,
    }
    if prob.status == "optimal" and a.value is not None and b.value is not None:
        out["primal_margins"] = reduced_margins(m, np.asarray(a.value), np.asarray(b.value))
    return out


def bisect_threshold(solver_name: str, lo: float = 11.0, hi: float = 12.0, steps: int = 24):
    trace = []
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        r = solve_feas_sdp(mid, solver_name)
        ok = r["status"] == "optimal"
        trace.append({"m": mid, "status": r["status"], "ok": ok})
        if ok:
            lo = mid
        else:
            hi = mid
    return {"solver": solver_name, "lower_optimal_m": lo, "upper_nonoptimal_m": hi, "trace": trace}


# ---------------------------------------------------------------------------
# Degree-3 (localizing) counts: exact variable / block counts, no big solve
# ---------------------------------------------------------------------------
def _canonical_vertex_triple(u, v, w):
    d1 = ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7)
    d2 = ((w[0] - u[0]) % 7, (w[1] - u[1]) % 7)
    best = None
    for s1 in (1, -1):
        for s2 in (1, -1):
            for sw in (0, 1):
                def g(z):
                    aa = (z[0] * s1) % 7
                    bb = (z[1] * s2) % 7
                    return (bb, aa) if sw else (aa, bb)

                cand = (g(d1), g(d2))
                if best is None or cand < best:
                    best = cand
    return best


def degree3_counts(m: int = 11) -> dict:
    """Exact orbit counts for triple moments tau(rho_i^u rho_j^v rho_k^w).

    The full symmetry group is S_m x Aut(G) acting diagonally, plus cyclic
    invariance of the trace.  Message-equality classes:
      all equal, exactly two equal, all distinct.
    """
    vo = np.zeros((N, N, N), dtype=np.int32)
    v_reps = []
    v_index = {}
    for iu in range(N):
        for iv in range(N):
            for iw in range(N):
                c = _canonical_vertex_triple(VERTICES[iu], VERTICES[iv], VERTICES[iw])
                if c not in v_index:
                    v_index[c] = len(v_index)
                    v_reps.append((iu, iv, iw))
                vo[iu, iv, iw] = v_index[c]
    VO = len(v_index)

    cyc_index = {}
    cyc_reps = []
    same_idx = np.zeros((N, N, N), dtype=np.int32)
    for iu in range(N):
        for iv in range(N):
            for iw in range(N):
                key = tuple(
                    sorted((vo[iu, iv, iw], vo[iv, iw, iu], vo[iw, iu, iv]))
                )
                if key not in cyc_index:
                    cyc_index[key] = len(cyc_index)
                    cyc_reps.append((iu, iv, iw))
                same_idx[iu, iv, iw] = cyc_index[key]
    CY = len(cyc_index)

    rev_same = np.zeros(CY, dtype=np.int32)
    for o, (iu, iv, iw) in enumerate(cyc_reps):
        rev_same[o] = same_idx[iw, iv, iu]
    rev_two = np.zeros(VO, dtype=np.int32)
    for o, (iu, iv, iw) in enumerate(v_reps):
        rev_two[o] = vo[iv, iu, iw]
    assert np.all(rev_same[rev_same] == np.arange(CY))
    assert np.all(rev_two[rev_two] == np.arange(VO))

    fixed_same = int(np.sum(rev_same == np.arange(CY)))
    fixed_two = int(np.sum(rev_two == np.arange(VO)))

    zero_two = []
    for o, (iu, iv, iw) in enumerate(v_reps):
        # canonical two-equal word (i,i,j): pairs (v,w) and (w,u) are different-message
        if CLOSED[iv, iw] or CLOSED[iw, iu]:
            zero_two.append(o)
    zero_dist = []
    for o, (iu, iv, iw) in enumerate(cyc_reps):
        if CLOSED[iu, iv] or CLOSED[iv, iw] or CLOSED[iw, iu]:
            zero_dist.append(o)

    n_same_orbit = CY
    n_two_orbit = VO
    n_dist_orbit = CY
    n_zero_two = len(zero_two)
    n_zero_dist = len(zero_dist)
    nonzero_orbits = n_same_orbit + (n_two_orbit - n_zero_two) + (n_dist_orbit - n_zero_dist)

    # D4 stabilizer of the fixed site a0=(message 1, vertex 0), decomposed on V=Z7^2.
    # Character table of D4 (classes e, r^2, {r,r^3}, reflections A, reflections B):
    #   A1 (1,1,1,1,1), A2 (1,1,1,-1,-1), B1 (1,1,-1,1,-1),
    #   B2 (1,1,-1,-1,1), E (2,-2,0,0,0).
    # Class sizes: 1,1,2,2,2; fixed-point counts of V under class reps: 49,1,1,7,7.
    char = {
        "A1": ([1, 1, 1, 1, 1], 1),
        "A2": ([1, 1, 1, -1, -1], 1),
        "B1": ([1, 1, -1, 1, -1], 1),
        "B2": ([1, 1, -1, -1, 1], 1),
        "E": ([2, -2, 0, 0, 0], 2),
    }
    class_sizes = [1, 1, 2, 2, 2]
    fixed_v = [49, 1, 1, 7, 7]
    blocks = {}
    for name, (chi, dim) in char.items():
        c = sum(sz * ch * fx for sz, ch, fx in zip(class_sizes, chi, fixed_v)) / 8.0
        c = int(round(c))
        blocks[name] = {
            "irrep_dim": dim,
            "multiplicity_on_V": c,
            "S_m_trivial_block_size": (1 if name == "A1" else 0) + 2 * c,
            "S_m_standard_block_size": c,
        }
    total_block_order = sum(
        v["S_m_trivial_block_size"] + v["S_m_standard_block_size"] for v in blocks.values()
    )
    return {
        "m": m,
        "moment_matrix_localizing_size": 1 + m * N,
        "Aut_orbit_count_ordered_vertex_triples": VO,
        "Aut_x_C3_orbit_count_for_all_equal_and_all_distinct": CY,
        "third_moment_orbit_variables": {
            "all_equal": n_same_orbit,
            "exactly_two_equal": n_two_orbit,
            "all_distinct": n_dist_orbit,
            "total_before_zero_products": n_same_orbit + n_two_orbit + n_dist_orbit,
        },
        "hermiticity_fixed_orbits": {
            "all_equal": fixed_same,
            "exactly_two_equal": fixed_two,
            "all_distinct": fixed_same,
        },
        "real_parameters_before_zero_products": n_same_orbit + n_two_orbit + n_dist_orbit,
        "zero_product_orbit_count": {
            "exactly_two_equal": n_zero_two,
            "all_distinct": n_zero_dist,
        },
        "orbits_left_after_zero_products": nonzero_orbits,
        "estimated_level15_real_parameters": nonzero_orbits + 1 + 2 * N_ORBITS,
        "stabilizer_blocks_for_L_a0": blocks,
        "sum_of_block_orders": total_block_order,
        "reason_not_solved": (
            "Unreduced representative localizing matrix L_a0 is "
            f"{1 + m * N} x {1 + m * N} complex PSD with "
            f"~{nonzero_orbits} free real parameters.  A CVXPY/CLARABEL benchmark "
            "of a generic 540 x 540 PSD affine expression did not finish within 60 s "
            "on this CPU and was killed.  The 10-block symmetry reduction is "
            "recorded above for a follow-up."
        ),
    }


# ---------------------------------------------------------------------------
# Prior-art relation (values read from prior campaign reports; not recomputed)
# ---------------------------------------------------------------------------
PRIOR_ART = {
    "alpha_star_definition_reference": "CLMW10; arXiv:1810.00744 formulation: PSD rho, rho_i^u, sum_u rho_i^u=rho, rho_i^u rho_j^v=0 for i!=j and u~=v.",
    "projection_independence": {
        "alpha_q_C7sq": 10,
        "claim": "Cycle25 M25-B2 certifies alpha_q(C7^2)=10 via S_k x Aut-symmetric projective NPA-(1+AB); alpha_q is a LOWER bound on alpha*, so this does not upper-bound alpha*.",
        "files": [
            "research/01_spectral_and_upper_atlas/c7_new_math/cycle25/banach/verify_cycle25_banach.py",
            "research/01_spectral_and_upper_atlas/c7_new_math/cycle25/banach/cycle25_banach_results.json",
            "research/01_spectral_and_upper_atlas/c7_new_math/cycle25/banach/cycle25_banach.md",
            "research/01_spectral_and_upper_atlas/c7_new_math/cycle25/coder/probe_quantum_indep_and_weak_tensors.py",
            "research/01_spectral_and_upper_atlas/c7_new_math/cycle25/coder/probe_quantum_indep_and_weak_tensors_results.json",
        ],
    },
    "blowup_parameter": {
        "alpha_q_star_approx": [10.300, 10.312],
        "claim": "Cycle27 Thm B27.2 computes a k_blow->infinity fractional blow-up limit of the projective NPA-(1+AB) parameter (alpha_q^*(C7^2)~10.302).  It fails strong-product submultiplicativity (Cycle26 B26.2/Cycle28 B28.2) and is not a projective-packing or alpha* upper bound.",
        "files": [
            "research/01_spectral_and_upper_atlas/c7_new_math/cycle27/banach/verify_cycle27_banach.py",
            "research/01_spectral_and_upper_atlas/c7_new_math/cycle27/banach/cycle27_banach_results.json",
            "research/01_spectral_and_upper_atlas/c7_new_math/cycle27/banach/cycle27_banach.md",
            "research/01_spectral_and_upper_atlas/c7_new_math/cycle27/coder/probe_blowup_npa_and_peps_mahler.py",
            "research/01_spectral_and_upper_atlas/c7_new_math/cycle27/coder/probe_blowup_npa_and_peps_mahler_results.json",
            "research/01_spectral_and_upper_atlas/c7_new_math/cycle28/banach/verify_cycle28_banach.py",
            "research/01_spectral_and_upper_atlas/c7_new_math/cycle28/banach/cycle28_banach.md",
        ],
    },
    "tracial_projective_packing": {
        "Tracial_NPA2_C7sq_certified_ub": 10.067017,
        "claim": "Stage29 Thm S29-A1.2 bounds the tracial projective packing number alpha_tr (projection variables P_v with P_u P_v=0 on edges, indexed by graph vertices), not the CLMW alpha* (which has message-indexed PSD operators rho_i^u summing to a state).  No implication alpha* <= alpha_tr is known/proved.",
        "files": [
            "research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md",
        ],
    },
}


def main() -> int:
    t_start = time.perf_counter()
    data = {
        "script": str(Path(__file__).resolve()),
        "theorem_under_test": "alpha*(C7^2) <= 10  (i.e. m=11 excluded)",
        "graph": {
            "name": "C7 strong C7",
            "N": N,
            "description": "vertex set Z7^2; (a,b) adjacent to (a',b') iff max(|a-a'|_7,|b-b'|_7)=1",
            "orbit_labels": [list(o) for o in ORBITS],
            "orbit_counts": [int(x) for x in ORBIT_COUNTS],
            "closed_neighborhood_orbits": [list(ORBITS[i]) for i in CLOSED_ORBITS],
            "theta7": float(THETA7),
            "theta7_sq": THETA7_SQ,
            "alpha_classical_known": 10,
        },
        "aut_checks": check_aut_orbit_fourier(),
        "level1_moment_relaxation": {
            "description": (
                "Degree-2 tracial Gram/moment relaxation for the CLMW PSD-operator system. "
                "Monomials {1} U {rho_i^u}; M_{ab}=tau(A_a A_b), tau(1)=1, tau=Tr/d. "
                "By S_m x Aut symmetry: p=tau(rho_i^u), a_d=tau(rho_i^u rho_i^v) (u,v in orbit d), "
                "b_d=tau(rho_i^u rho_j^v), i!=j.  Constraints: M>=0, sum consistency "
                "sum_d n_d a_d = sum_d n_d b_d = S, b_d=0 on closed-neighbourhood orbits, "
                "all entries >=0, p<=1/N.  Feasibility in m is invariant under scaling (a,b), "
                "so we set S=1.  T block PSD iff lambda_A(k)>=lambda_B(k), "
                "lambda_A(k)+(m-1)lambda_B(k)>=0 (k!=0)."
            ),
            "full_unreduced_moment_matrix_dim_m11": 1 + 11 * N,
            "symmetry_reduced_variables": {
                "p": 1,
                "a_d": N_ORBITS,
                "b_d": N_ORBITS,
                "total": 1 + 2 * N_ORBITS,
            },
            "symmetry_reduced_psd_blocks": {"T_trivial": N + 1, "standard_A_minus_B": N},
            "lp_subfamily": solve_lp_subfamily(),
        },
        "level1_bisection": [],
        "level1_feasibility_checks": [],
        "level15_counts": degree3_counts(11),
        "prior_art_relation": PRIOR_ART,
    }

    lp = data["level1_moment_relaxation"]["lp_subfamily"]
    if lp.get("success"):
        b = np.array(lp["b_orbit_values"])
        a = np.zeros(N_ORBITS)
        a[0] = 1.0
        data["level1_moment_relaxation"]["explicit_witness_m11"] = build_witness(
            11, b, 1.0 / N, a
        )
        data["level1_moment_relaxation"]["witness_reduced_margins_m11"] = reduced_margins(
            11, a, b
        )
        # also report the theta7^2-optimal witness margins at m=theta7^2
        data["level1_moment_relaxation"]["witness_reduced_margins_m_theta7_sq"] = (
            reduced_margins(THETA7_SQ, a, b)
        )

    for m in (10, 11, 12, 11.1, THETA7_SQ + 1e-4):
        for solver in ("CLARABEL", "SCS"):
            data["level1_feasibility_checks"].append(solve_feas_sdp(m, solver))

    data["level1_bisection"].append(bisect_threshold("CLARABEL", 11.0, 12.0, 24))
    data["level1_bisection"].append(bisect_threshold("SCS", 11.0, 12.0, 20))

    data["elapsed_s"] = time.perf_counter() - t_start
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=2, sort_keys=False)
    print(f"wrote {OUT_PATH}")
    print("theta7^2 =", THETA7_SQ)
    if lp.get("success"):
        print("LP m* =", lp["m_star"], "diff vs theta^2 =", lp["m_star_minus_theta7_sq"])
        w = data["level1_moment_relaxation"]["explicit_witness_m11"]
        print(
            "full 540x540 M witness at m=11: min eig",
            w["min_eigenvalue_M"],
            "feasible(1e-10)=",
            w["feasible_tolerance_1e-10"],
        )
    for r in data["level1_feasibility_checks"]:
        print(r["solver"], "m=", r["m"], "->", r["status"], f"({r['solve_time_s']:.3f}s)")
    for bres in data["level1_bisection"]:
        print(
            bres["solver"],
            "threshold: lower_optimal=",
            bres["lower_optimal_m"],
            "upper_nonoptimal=",
            bres["upper_nonoptimal_m"],
        )
    print("level-1.5 counts:", json.dumps(data["level15_counts"], indent=None)[:500])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
