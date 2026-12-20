#!/usr/bin/env python3
"""Fourier-clique coupling probe for P_d(vartheta) and Phi_d.

Campaign: research/08_open_exploration/2026-12-20_optimal-face-booleanity
Task: task-19 (proof-reconstructor / p2b)
Tree: tree-9397f39c91e7da39

Definitions used (from the campaign task descriptions):
  G = Z_7^d, N = 7^d, K = 1_{0,1}^d, theta = theta(C_7).
  B0 = {chi in Z_7^d : no coordinate chi_j equals +-3}
       = {0,+-1,+-2}^d;   A0 = Z_7^d \\ (B0 u {0})  (frequencies with a +-3 coordinate).
  P_d(vartheta) = { x in R^N :
        x >= 0,
        g := 1 - K*x >= 0          (all 2^d clique inequalities: sum_{b in {0,1}^d} x(a-b) <= 1),
        hat x(chi) = 0 for chi in B0 \\ {0},
        sum_a x(a) = theta^d }.
  Phi_d(x) = sum_a x(a)^2 / sum_a x(a) = ||x||_2^2 / theta^d.

The script does only CPU-side checks with numpy/scipy:
  (0) exact calibration: C5^2 classical 5-code has Phi=1; no-clique point
      theta^3/49 * 1_H for H=(1,2,3)^perp has Phi=theta^3/49=0.74525 but
      violates a 2^3-clique inequality;
  (1) exact d=1 vertex enumeration; random-vertex + Frank-Wolfe exploration
      for d=2,3 (heuristic lower bounds on max Phi, NOT certified);
  (2) Fourier-clique identities: hat g = -hat K hat x off 0, Parseval
      decompositions, 0<=x,g<=1 and x+g<=1;
  (3) a quadratic/Fourier moment LP relaxation and its (failure to give a
      sub-1 upper bound for d>=2);
  (4) the elementary rigorous bound Phi_d <= 1 - r_d(1-r_d)/theta^d,
      r_d = frac(theta^d), valid for every finite d; it is strict for C7
      (theta^d irrational) and equals 1 at C5^2 (theta^2=5 integer); its
      gap is NOT d-uniform constant (it is <=1/(4 theta^d), and tiny when
      theta^d is close to an integer).

Run (mandated CPU-only):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
      python3 -B -W error checks/fourier_clique_probe.py
"""

from __future__ import annotations

import itertools
import json
import math
import platform
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
from scipy.optimize import linprog


SEED = 20261220
TOL = 1e-8
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "fourier_clique.json"

THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA5 = math.sqrt(5.0)


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, np.ndarray):
        return [clean(v) for v in x.tolist()]
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.floating, float)):
        v = float(x)
        if math.isnan(v) or math.isinf(v):
            return str(v)
        return float(f"{v:.15g}")
    if isinstance(x, (np.integer, int)):
        return int(x)
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    return x


def mat_to_json(A):
    return {"real": clean(np.real(A)), "imag": clean(np.imag(A))}


# ---------------------------------------------------------------------------
# Polytope construction
# ---------------------------------------------------------------------------


def allowed_coords(prime):
    # odd-cycle theta primal Fourier support is {0, +- (p-1)/2}.
    c = (prime - 1) // 2
    return {c, prime - c}


def build_problem(prime: int, d: int):
    """Return Finset-like lists and real linear-system matrices for P_d(theta).

    Equality: Fourier zero rows (orthonormal basis of the real constraint
    space) and the sum row.  Inequality: clique rows C x <= 1 and -x <= 0.
    """
    N = prime ** d
    idx = list(itertools.product(range(prime), repeat=d))
    imap = {a: i for i, a in enumerate(idx)}
    ac = allowed_coords(prime)
    # B0 = frequencies with NO allowed (+- (p-1)/2) coordinate.
    B0 = [chi for chi in idx if not any((chi[j] % prime) in ac for j in range(d))]
    rows = []
    for chi in B0:
        if all(c == 0 for c in chi):
            continue
        ph = np.array(
            [2.0 * math.pi * sum(chi[j] * a[j] for j in range(d)) / prime for a in idx],
            dtype=float,
        )
        rows.append(np.cos(ph))
        rows.append(np.sin(ph))
    if rows:
        Fr = np.array(rows)
        u, s, vt = np.linalg.svd(Fr, full_matrices=False)
        Fr = vt[s > 1e-9]
    else:
        Fr = np.zeros((0, N))

    C = np.zeros((N, N))
    for ia, a in enumerate(idx):
        for b in itertools.product([0, 1], repeat=d):
            aa = tuple((a[j] + b[j]) % prime for j in range(d))
            C[ia, imap[aa]] += 1
    return {
        "idx": idx,
        "N": N,
        "imap": imap,
        "Fr": Fr,
        "C": C,
        "B0": B0,
        "allowed_coords": sorted(ac),
    }


def theta_power(prime: int, d: int) -> float:
    if prime == 7:
        return THETA7 ** d
    if prime == 5:
        return THETA5 ** d
    raise ValueError(prime)


def phi_of(x: np.ndarray) -> float:
    return float(np.dot(x, x) / np.sum(x))


# ---------------------------------------------------------------------------
# Calibration: C5^2 5-code, and the no-clique H=(1,2,3)^perp point
# ---------------------------------------------------------------------------


C5_SQUARE_CODE = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]


def calibrate_c5_square() -> dict:
    p = 5
    d = 2
    prob = build_problem(p, d)
    N = prob["N"]
    idx = prob["idx"]
    x = np.zeros(N)
    for v in C5_SQUARE_CODE:
        x[prob["imap"][v]] = 1.0
    # independence / clique intersection
    max_inter = 0
    for a in itertools.product(range(p), repeat=d):
        Q = {tuple((a[j] + b[j]) % p for j in range(d)) for b in itertools.product([0, 1], repeat=d)}
        inter = sum(1 for v in C5_SQUARE_CODE if v in Q)
        max_inter = max(max_inter, inter)
    Kx = prob["C"] @ x
    w = np.fft.fftn(x.reshape((p,) * d))
    allowed = np.zeros((p,) * d, dtype=bool)
    ac = allowed_coords(p)
    for chi in idx:
        allowed[chi] = any(c in ac for c in chi)
    forbidden_nonzero = allowed.copy()
    # forbidden = not allowed, nonzero
    B0mask = ~allowed
    B0mask[(0,) * d] = False
    forbidden_weight = float(np.sum(np.abs(w[B0mask]) ** 2))
    return {
        "description": (
            "A maximum independent 5-code in C5^2 gives x=1_S with sum=5=theta5^2, "
            "all clique sums <=1 (max|Q cap S|=1), and Fourier support on allowed "
            "frequencies (all forbidden nonzero coefficients vanish).  Phi=1."
        ),
        "code": C5_SQUARE_CODE,
        "sum_x": float(np.sum(x)),
        "theta5_sq": THETA5 ** 2,
        "max_clique_intersection": int(max_inter),
        "max_clique_sum": float(Kx.max()),
        "forbidden_nonzero_fourier_energy": forbidden_weight,
        "Phi": phi_of(x),
        "is_boolean": bool(np.all((x == 0) | (x == 1))),
        "feasible_in_P2theta": bool(
            abs(np.sum(x) - 5.0) < 1e-12
            and max_inter <= 1
            and forbidden_weight < 1e-18
            and np.min(x) >= 0
        ),
    }


def no_clique_hyperplane_benchmark() -> dict:
    """d=3, H={x1+2x2+3x3=0} in F7^3; x=theta^3/49 * 1_H."""
    p = 7
    d = 3
    idx = list(itertools.product(range(p), repeat=d))
    H = [a for a in idx if (a[0] + 2 * a[1] + 3 * a[2]) % p == 0]
    Hset = set(H)
    s = THETA7 ** 3
    c = s / len(H)
    x = np.array([c if a in Hset else 0.0 for a in idx])
    # Fourier support: 1_H has Fourier support on H^perp = {t(1,2,3)}.
    # Check all nonzero characters on that line have a +-3 coordinate.
    line_ok = True
    line_modes = []
    for t in range(1, p):
        chi = tuple((t * v) % p for v in (1, 2, 3))
        line_modes.append(chi)
        if not any(v in (3, 4) for v in chi):
            line_ok = False
    # numerical Fourier zeros on B0\{0}
    w = np.fft.fftn(x.reshape((p,) * d))
    B0mask = np.zeros((p,) * d, dtype=bool)
    for chi in idx:
        if not any(v in (3, 4) for v in chi):
            B0mask[chi] = True
    B0mask[(0, 0, 0)] = False
    forbidden_energy = float(np.sum(np.abs(w[B0mask]) ** 2))
    # clique intersections
    max_inter = 0
    violation = None
    for a in itertools.product(range(p), repeat=d):
        Q = {tuple((a[j] + b[j]) % p for j in range(d)) for b in itertools.product([0, 1], repeat=d)}
        inter = len(Q & Hset)
        if inter > max_inter:
            max_inter = inter
            violation = (list(a), sorted(list(Q & Hset)))
    clique_sums = []
    for a in itertools.product(range(p), repeat=d):
        Q = {tuple((a[j] + b[j]) % p for j in range(d)) for b in itertools.product([0, 1], repeat=d)}
        clique_sums.append(len(Q & Hset) * c)
    return {
        "description": (
            "No-clique point x=(theta^3/49)*1_H on H=(1,2,3)^perp (|H|=49, "
            "half=theta^3/49=0.74525).  It has sum theta^3, is nonnegative and "
            "its Fourier zeros on B0\\{0} hold, but max_Q |Q cap H|=2 so a "
            "2^3 clique attains sum 2*theta^3/49=1.4905>1: it is NOT in "
            "P_3(theta) once clique inequalities are imposed."
        ),
        "H_size": len(H),
        "theta3": s,
        "scaled_1_H_value": c,
        "Phi": phi_of(x),
        "theta3_over_49": s / 49.0,
        "nonzero_Hperp_line_modes": line_modes,
        "all_line_modes_have_pm3": line_ok,
        "forbidden_nonzero_fourier_energy": forbidden_energy,
        "max_clique_intersection": int(max_inter),
        "max_clique_sum": float(max(clique_sums)),
        "clique_violation": violation,
        "clique_ok": bool(max_inter <= 1),
    }


# ---------------------------------------------------------------------------
# d=1 exact vertex enumeration and d=2,3 heuristic maximum-Phi search
# ---------------------------------------------------------------------------


def d1_exact_vertices() -> dict:
    p = 7
    d = 1
    prob = build_problem(p, d)
    N = prob["N"]
    Fr = prob["Fr"]
    C = prob["C"]
    s = THETA7
    E = np.vstack([Fr, np.ones((1, N))])
    b = np.r_[np.zeros(Fr.shape[0]), s]
    xp = np.linalg.lstsq(E, b, rcond=None)[0]
    u, sv, vt = np.linalg.svd(E)
    rank = int(np.sum(sv > 1e-10))
    Z = vt[rank:].T
    dim = Z.shape[1]
    # inequalities: -x<=0, Cx<=1
    G = np.vstack([-np.eye(N), C])
    h = np.r_[np.zeros(N), np.ones(N)]
    A = G @ Z
    bb = h - G @ xp
    verts = []
    for i in range(len(A)):
        for j in range(i + 1, len(A)):
            M = np.array([A[i], A[j]])
            if abs(np.linalg.det(M)) < 1e-10:
                continue
            y = np.linalg.solve(M, np.array([bb[i], bb[j]]))
            x = xp + Z @ y
            if np.max(G @ x - h) < 1e-7:
                verts.append(x)
    uniq = np.unique(np.round(np.array(verts), 9), axis=0)
    phis = np.array([phi_of(v) for v in uniq])
    feasible = [
        abs(np.sum(v) - s) < 1e-7
        and np.min(v) >= -1e-7
        and np.max(C @ v) <= 1 + 1e-7
        for v in uniq
    ]
    return {
        "dimension_affine": int(dim),
        "num_vertices_found": int(len(uniq)),
        "all_vertices_feasible": bool(all(feasible)),
        "Phi_values": clean(np.unique(np.round(phis, 12))),
        "max_Phi_at_vertices": float(phis.max()),
        "min_Phi_at_vertices": float(phis.min()),
        "argmax_vertex": clean(uniq[int(phis.argmax())]),
        "note": (
            "The slice is a 2-dimensional polygon (7 variables, 5 independent "
            "equalities).  Enumerating all pairs of active inequalities finds "
            "7 vertices, all cyclic shifts of one vector and all with the same "
            "Phi.  Since ||x||^2 is convex, its maximum over the polygon is "
            "attained at a vertex; this gives the exact d=1 maximum "
            "(up to floating-point vertex enumeration)."
        ),
    }


def random_vertex_search(d: int, nrand: int, fw_steps: int = 40, seed: int = 0) -> dict:
    prob = build_problem(7, d)
    N = prob["N"]
    Fr = prob["Fr"]
    C = prob["C"]
    s = THETA7 ** d
    Aeq = np.vstack([Fr, np.ones((1, N))])
    beq = np.r_[np.zeros(Fr.shape[0]), s]
    rng = np.random.default_rng(seed + 17 * d)
    t0 = time.time()
    best_phi = -1.0
    best_x = None
    n_success = 0
    for _ in range(nrand):
        r = linprog(
            rng.normal(size=N),
            A_eq=Aeq,
            b_eq=beq,
            A_ub=C,
            b_ub=np.ones(N),
            bounds=[(0, None)] * N,
            method="highs",
        )
        if r.success:
            n_success += 1
            ph = phi_of(r.x)
            if ph > best_phi:
                best_phi = ph
                best_x = r.x.copy()
    # Frank-Wolfe (convex maximization at boundary), deterministic from best and a few seeds
    seeds = [best_x]
    for _ in range(3):
        r = linprog(
            rng.normal(size=N),
            A_eq=Aeq,
            b_eq=beq,
            A_ub=C,
            b_ub=np.ones(N),
            bounds=[(0, None)] * N,
            method="highs",
        )
        if r.success:
            seeds.append(r.x)
    for xk in seeds:
        for _ in range(fw_steps):
            r = linprog(
                -2.0 * xk,
                A_eq=Aeq,
                b_eq=beq,
                A_ub=C,
                b_ub=np.ones(N),
                bounds=[(0, None)] * N,
                method="highs",
            )
            if not r.success:
                break
            y = r.x
            if float(np.dot(y, y)) > float(np.dot(xk, xk)) + 1e-14:
                xk = y
                ph = phi_of(xk)
                if ph > best_phi:
                    best_phi = ph
                    best_x = xk.copy()
            else:
                break
    # validate
    residual_eq = float(np.max(np.abs(Aeq @ best_x - beq)))
    min_x = float(np.min(best_x))
    max_clique = float(np.max(C @ best_x))
    return {
        "d": d,
        "N": N,
        "affine_dimension": int(N - Fr.shape[0] - 1),
        "random_LP_calls": int(nrand),
        "random_LP_successes": int(n_success),
        "fw_steps_per_seed": int(fw_steps),
        "best_Phi_sampled": float(best_phi),
        "max_entry": float(np.max(best_x)),
        "nonzero_entries_gt_1e-7": int(np.sum(best_x > 1e-7)),
        "eq_residual": residual_eq,
        "min_x": min_x,
        "max_clique_sum": max_clique,
        "seconds": time.time() - t0,
        "x": clean(best_x),
        "note": "Heuristic lower bound on max_{P_d} Phi; not a certified global maximum.",
    }


def tensor_product_check(d1_vertex: np.ndarray, d: int) -> dict:
    # x1^{(x) d} is feasible by product of Fourier-zero and clique constraints.
    p = 7
    x = d1_vertex.copy()
    for _ in range(d - 1):
        x = np.kron(x, d1_vertex)
    return {
        "d": d,
        "Phi": phi_of(x),
        "sum_x": float(np.sum(x)),
        "feasible_note": (
            "Tensor of d=1 P_1(theta) point; tensor products preserve Fourier "
            "support in allowed frequencies and clique sums <=1."
        ),
    }


def max_entry_lp(d: int) -> dict:
    prob = build_problem(7, d)
    N = prob["N"]
    s = THETA7 ** d
    Aeq = np.vstack([prob["Fr"], np.ones((1, N))])
    beq = np.r_[np.zeros(prob["Fr"].shape[0]), s]
    c = np.zeros(N)
    c[0] = -1.0
    r = linprog(
        c,
        A_eq=Aeq,
        b_eq=beq,
        A_ub=prob["C"],
        b_ub=np.ones(N),
        bounds=[(0, None)] * N,
        method="highs",
    )
    if not r.success:
        return {"d": d, "success": False, "message": r.message}
    x = r.x
    return {
        "d": d,
        "success": True,
        "max_x_at_origin": float(x[0]),
        "sum_x": float(np.sum(x)),
        "Phi_of_this_point": phi_of(x),
        "max_entry_all": float(np.max(x)),
        "note": (
            "LP maximizes one coordinate of x over P_d(theta).  d=1,2 stay "
            "below 1; at d=3 max x_0 reaches 1.  Hence no strict bound "
            "sup_x x_a <= c < 1 can hold for d>=3, and the trivial pointwise "
            "argument cannot be improved through the max entry."
        ),
    }


# ---------------------------------------------------------------------------
# Fourier identities and pointwise inequalities audit
# ---------------------------------------------------------------------------


def fourier_identities_audit(x: np.ndarray, d: int, prime: int = 7) -> dict:
    p = prime
    N = p ** d
    idx = list(itertools.product(range(p), repeat=d))
    s = float(np.sum(x))
    K = np.zeros((p,) * d)
    for b in itertools.product([0, 1], repeat=d):
        K[b] = 1.0
    Fx = np.fft.fftn(x.reshape((p,) * d))
    FK = np.fft.fftn(K)
    Kx = np.fft.ifftn(FK * Fx).real
    g_arr = 1.0 - Kx
    Fg = np.fft.fftn(g_arr)
    g = g_arr.reshape(-1)
    G = float(N - (2 ** d) * s)

    ac = allowed_coords(p)
    allowed_mask = np.zeros((p,) * d, dtype=bool)
    B0mask = np.zeros((p,) * d, dtype=bool)
    for chi in idx:
        if any((chi[j] % p) in ac for j in range(d)):
            allowed_mask[chi] = True
        else:
            B0mask[chi] = True
    B0mask0 = B0mask.copy()
    B0mask0[(0,) * d] = False
    A0mask = allowed_mask.copy()  # nonzero automatically since 0 has no allowed coord
    w = np.abs(Fx) ** 2
    q = np.abs(FK) ** 2
    A = float(np.sum(w[A0mask]))
    Cw = float(np.sum(q[A0mask] * w[A0mask]))
    # D = sum Re(FK) w over A0
    D = float(np.sum(np.real(FK[A0mask]) * w[A0mask]))
    # Fourier residuals
    hatg_res = float(np.max(np.abs(Fg[allowed_mask] + FK[allowed_mask] * Fx[allowed_mask])))
    zeros_x = float(np.max(np.abs(Fx[B0mask0]))) if np.any(B0mask0) else 0.0
    zeros_g = float(np.max(np.abs(Fg[B0mask0]))) if np.any(B0mask0) else 0.0
    return {
        "d": d,
        "s=sum_x": s,
        "G=N-2^d s": G,
        "min_x": float(np.min(x)),
        "min_g": float(np.min(g)),
        "max_g": float(np.max(g)),
        "max_x_plus_g": float(np.max(x + g)),
        "max_x_minus_1": float(np.max(x - 1.0)),
        "max_g_minus_1": float(np.max(g - 1.0)),
        "min_x_one_minus_x_minus_g": float(np.min(x * (1.0 - x - g))),
        "min_x_one_minus_x_minus_xg": float(np.min(x * (1.0 - x) - x * g)),
        "max_forbidden_x_fourier": zeros_x,
        "max_forbidden_g_fourier": zeros_g,
        "max_hatg_relation_residual_on_allowed": hatg_res,
        "identities": {
            "A_sum_allowed_w": A,
            "N||x||^2-s^2": float(N * np.dot(x, x) - s * s),
            "residual_A": float(A - (N * np.dot(x, x) - s * s)),
            "C_sum_q_w": Cw,
            "N||g||^2-G^2": float(N * np.dot(g, g) - G * G),
            "residual_C": float(Cw - (N * np.dot(g, g) - G * G)),
            "D_sum_ReFK_w": D,
            "sG-N<x,g>": float(s * G - N * np.dot(x, g)),
            "residual_D": float(D - (s * G - N * np.dot(x, g))),
            "x_dot_g": float(np.dot(x, g)),
            "x_dot_g_over_s": float(np.dot(x, g) / s),
            "defect_over_s": float(1.0 - np.dot(x, x) / s),
            "defect_minus_xg": float(np.dot(x, 1.0 - x) - np.dot(x, g)),
        },
        "pointwise_bounds_hold": bool(
            np.min(x) >= -1e-8
            and np.min(g) >= -1e-8
            and np.max(x + g) <= 1.0 + 1e-7
            and np.max(x) <= 1.0 + 1e-7
            and np.max(g) <= 1.0 + 1e-7
        ),
    }


# ---------------------------------------------------------------------------
# Quadratic Fourier moment LP relaxation
# ---------------------------------------------------------------------------


def moment_lp(d: int) -> dict:
    p = 7
    N = p ** d
    s = THETA7 ** d
    G = N - (2 ** d) * s
    idx = list(itertools.product(range(p), repeat=d))
    ac = allowed_coords(p)
    allowed = [chi for chi in idx if any((chi[j] % p) in ac for j in range(d))]
    Kv = []
    qv = []
    rev = []
    fv = []
    for chi in allowed:
        K = np.prod([1.0 + np.exp(-2j * math.pi * c / p) for c in chi])
        Kv.append(K)
        qv.append(abs(K) ** 2)
        rev.append(K.real)
        fv.append(abs(1.0 - K) ** 2)
    qv = np.array(qv)
    rev = np.array(rev)
    fv = np.array(fv)
    Cmax = N * (2 ** d) * s - (4 ** d) * s * s  # = N*2^d*s - 4^d*s^2, same as G(N-G)
    Dmax = s * G
    Wbound = (s + G) * (N - s - G)
    target = s * (N - s)
    bounds = [(0.0, s * s)] * len(allowed)
    cons = [("C", qv, Cmax), ("D", rev, Dmax), ("F", fv, Wbound)]
    results = {}
    for name, vec, rhs in cons:
        r = linprog(
            -np.ones(len(allowed)),
            A_ub=vec[None, :],
            b_ub=np.array([rhs]),
            bounds=bounds,
            method="highs",
        )
        results[name] = {
            "rhs": float(rhs),
            "A_upper": float(-r.fun) if r.success else None,
            "ratio_to_target": float(-r.fun / target) if r.success else None,
        }
    # all three constraints together
    A_ub = np.vstack([qv, rev, fv])
    b_ub = np.array([Cmax, Dmax, Wbound])
    r = linprog(
        -np.ones(len(allowed)),
        A_ub=A_ub,
        b_ub=b_ub,
        bounds=bounds,
        method="highs",
    )
    return {
        "d": d,
        "num_allowed_modes": len(allowed),
        "s": s,
        "G": G,
        "target_A=s(N-s)": float(target),
        "Cmax": float(Cmax),
        "Dmax": float(Dmax),
        "Wbound": float(Wbound),
        "individual_bounds": results,
        "all_three_A_upper": float(-r.fun) if r.success else None,
        "all_three_ratio_to_target": float(-r.fun / target) if r.success else None,
        "note": (
            "LP over arbitrary nonnegative Fourier weights w_chi at allowed "
            "frequencies, constrained by the quadratic Parseval moments "
            "C<=Cmax, D<=Dmax, F<=Wbound and w_chi<=s^2.  If its maximum A "
            "were <= s(N-s), these moment constraints would prove Phi<=1; "
            "for d>=2 the bound exceeds the target, so this moment relaxation "
            "cannot prove Phi<1."
        ),
    }


# ---------------------------------------------------------------------------
# Elementary rigorous theta-power concavity bound
# ---------------------------------------------------------------------------


def _decimal_theta7(prec: int = 100) -> Decimal:
    """High-precision theta(C7) via a Taylor cosine in Decimal.

    Needed for fractional parts of theta^d at d around 20, where double
    precision is not accurate enough for the r(1-r) gap illustration.
    """
    getcontext().prec = prec
    # pi to 100 digits
    pi = Decimal(
        "3.14159265358979323846264338327950288419716939937510"
        "5820974944592307816406286208998628034825342117068"
    )
    x = pi / Decimal(7)
    term = Decimal(1)
    s = Decimal(1)
    n = 1
    tol = Decimal(10) ** (-(prec - 5))
    while True:
        term *= -(x * x) / Decimal((2 * n - 1) * (2 * n))
        s += term
        n += 1
        if abs(term) < tol:
            break
    return Decimal(7) * s / (Decimal(1) + s)


def theta_fractional_bound() -> dict:
    rows = {}
    # C7 with high precision
    getcontext().prec = 100
    thd = _decimal_theta7(100)
    rpow = Decimal(1)
    for d in range(1, 11):
        rpow *= thd
        s = rpow
        r = s - int(s)
        gap = r * (Decimal(1) - r) / s
        rows.setdefault("C7", {})[str(d)] = {
            "s=theta^d": float(s),
            "fractional_part_r": float(r),
            "1-r(1-r)/s": float(Decimal(1) - gap),
            "gap_from_1": float(gap),
        }
    # C5 (float is enough: s=5^{d/2})
    for d in range(1, 11):
        s = THETA5 ** d
        # snap exact integer powers of sqrt5
        if d % 2 == 0:
            s = float(5 ** (d // 2))
        r = s - math.floor(s)
        rows.setdefault("C5", {})[str(d)] = {
            "s=theta^d": s,
            "fractional_part_r": r,
            "1-r(1-r)/s": 1.0 - r * (1.0 - r) / s,
            "gap_from_1": r * (1.0 - r) / s,
        }
    rows["C7_near_integer_examples"] = {}
    rpow = Decimal(1)
    for d in range(1, 31):
        rpow *= thd
        if d in (14, 20, 21):
            s = rpow
            r = s - int(s)
            gap = r * (Decimal(1) - r) / s
            rows["C7_near_integer_examples"][str(d)] = {
                "fractional_part_r": float(r),
                "fractional_part_r_str": str(r)[:24],
                "1-r(1-r)/s": float(Decimal(1) - gap),
                "gap_from_1": float(gap),
                "gap_from_1_str": str(gap)[:24],
            }
    return {
        "description": (
            "Rigorous elementary bound.  Since every x in P_d(theta) obeys "
            "0<=x_a<=1 (clique Q={a} plus nonnegativity) and sum_a x_a=s=theta^d, "
            "the convex maximum of ||x||^2 on the slice [0,1]^N cap {sum=s} is "
            "attained at an extreme point with floor(s) ones and one fractional "
            "r=frac(s).  Therefore sum x(1-x) >= r(1-r) and "
            "Phi=1-sum x(1-x)/s <= 1-r(1-r)/s.  For C7, s is irrational for "
            "every d (theta has degree 3; its positive conjugate differs from "
            "theta, so theta^d cannot be rational), so r in (0,1) and the "
            "bound is strictly <1 for every d.  For C5^2, s=5, r=0 and the "
            "bound is exactly 1, matching the classical 5-code.  The gap "
            "r(1-r)/s is at most 1/(4 theta^d) and is tiny when theta^d is "
            "close to an integer; it is NOT a d-uniform constant."
        ),
        "rows": rows,
        "uniform_gap_upper_bound": "r(1-r)/theta^d <= 1/(4 theta^d) -> 0 as d->infinity",
        "high_precision_note": (
            "C7 fractional parts for d<=10 and the d=14,20,21 illustration use "
            "a Decimal Taylor cosine to 100 digits; double precision is not "
            "enough for theta^21 fractional parts."
        ),
    }


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------


def main() -> int:
    rng = np.random.default_rng(SEED)

    # d=1 exact vertex enumeration
    d1 = d1_exact_vertices()
    x1 = np.array(d1["argmax_vertex"])
    # ensure sign/orientation of stored x1 is fine; Phi equals max
    d1_phi_ident = fourier_identities_audit(x1, 1)

    # tensor products of the d=1 vertex
    tensor = {
        "d=2": tensor_product_check(x1, 2),
        "d=3": tensor_product_check(x1, 3),
    }

    # heuristic searches d=2,3
    t0 = time.time()
    d2search = random_vertex_search(2, nrand=800, fw_steps=40, seed=SEED)
    d3search = random_vertex_search(3, nrand=60, fw_steps=45, seed=SEED + 1)

    x2 = np.array(d2search["x"])
    x3 = np.array(d3search["x"])
    ident2 = fourier_identities_audit(x2, 2)
    ident3 = fourier_identities_audit(x3, 3)

    maxent = {str(d): max_entry_lp(d) for d in [1, 2, 3]}
    moments = {str(d): moment_lp(d) for d in [1, 2, 3]}

    cal_c5 = calibrate_c5_square()
    no_clique = no_clique_hyperplane_benchmark()
    theta_bound = theta_fractional_bound()

    # a few random convex combinations to verify identities on interiors
    interior_checks = []
    for d, xa, xb in [(1, x1, x1[::-1].copy()), (2, x2, x2[::-1].copy()), (3, x3, x3[::-1].copy())]:
        xm = 0.5 * (xa + xb)
        interior_checks.append(fourier_identities_audit(xm, d))
        # random convex combination with the uniform vector (uniform is feasible for Fourier,
        # not necessarily clique; keep to convex combos of two feasible points only)
        xm2 = 0.7 * xa + 0.3 * xb
        interior_checks.append(fourier_identities_audit(xm2, d))

    result = {
        "schema": "shannon-c7-optimal-face-fourier-clique-v1",
        "campaign": "research/08_open_exploration/2026-12-20_optimal-face-booleanity",
        "task": "task-19 (proof-reconstructor, tree tree-9397f39c91e7da39)",
        "script": "checks/fourier_clique_probe.py",
        "run_command": (
            'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 '
            "python3 -B -W error checks/fourier_clique_probe.py"
        ),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "scipy": __import__("scipy").__version__,
            "platform": platform.platform(),
            "cuda": "suppressed by caller (CUDA_VISIBLE_DEVICES='')",
        },
        "seed": SEED,
        "theta7": THETA7,
        "theta5": THETA5,
        "d1_exact": d1,
        "d1_identities": d1_phi_ident,
        "tensor_1d_best": tensor,
        "d2_search": d2search,
        "d3_search": d3search,
        "d2_identities": ident2,
        "d3_identities": ident3,
        "interior_identities": interior_checks,
        "max_entry_LP": maxent,
        "moment_LP": moments,
        "calibration_C5_square": cal_c5,
        "no_clique_H_benchmark_d3": no_clique,
        "theta_fractional_bound": theta_bound,
        "summary": {
            "d1_exact_max_Phi": d1["max_Phi_at_vertices"],
            "d2_sampled_best_Phi": d2search["best_Phi_sampled"],
            "d3_sampled_best_Phi": d3search["best_Phi_sampled"],
            "tensor_d2_Phi": tensor["d=2"]["Phi"],
            "tensor_d3_Phi": tensor["d=3"]["Phi"],
            "no_clique_H_Phi": no_clique["Phi"],
            "no_clique_H_clique_ok": no_clique["clique_ok"],
            "no_clique_H_max_clique_intersection": no_clique["max_clique_intersection"],
            "C5_square_Phi": cal_c5["Phi"],
            "C5_square_feasible": cal_c5["feasible_in_P2theta"],
            "max_entry_d1": maxent["1"].get("max_x_at_origin"),
            "max_entry_d2": maxent["2"].get("max_x_at_origin"),
            "max_entry_d3": maxent["3"].get("max_x_at_origin"),
            "moment_LP_all3_ratio_d1": moments["1"]["all_three_ratio_to_target"],
            "moment_LP_all3_ratio_d2": moments["2"]["all_three_ratio_to_target"],
            "moment_LP_all3_ratio_d3": moments["3"]["all_three_ratio_to_target"],
            "concavity_bound_Phi_d1": theta_bound["rows"]["C7"]["1"]["1-r(1-r)/s"],
            "concavity_bound_Phi_d2": theta_bound["rows"]["C7"]["2"]["1-r(1-r)/s"],
            "concavity_bound_Phi_d3": theta_bound["rows"]["C7"]["3"]["1-r(1-r)/s"],
            "all_identity_residuals_small": bool(
                abs(ident2["identities"]["residual_A"]) < 1e-7
                and abs(ident2["identities"]["residual_C"]) < 1e-7
                and abs(ident2["identities"]["residual_D"]) < 1e-7
                and abs(ident3["identities"]["residual_A"]) < 1e-7
                and abs(ident3["identities"]["residual_C"]) < 1e-7
                and abs(ident3["identities"]["residual_D"]) < 1e-7
            ),
            "bottom_line": (
                "Rigorous: Phi_d <= 1 - frac(theta^d)(1-frac(theta^d))/theta^d < 1 "
                "for C7^d and =1 at C5^2; but the gap is not constant-uniform. "
                "Exact d=1 vertex enumeration gives max Phi=0.49176014. "
                "Sampled/local search gives max Phi around 0.433 (d=2) and "
                "0.363 (d=3, recorded run); no-clique point theta^3/49 1_H has Phi=0.74525 "
                "but violates a clique inequality (max intersection2).  "
                "The quadratic Fourier moment LP cannot prove Phi<1 for d>=2 "
                "(ratios >1), and at d=3 even a feasible point with x(0)=1 "
                "exists, so max-entry <1 is impossible.  No constant-gap "
                "analytic d-uniform bound was obtained."
            ),
        },
        "timing_seconds": time.time() - t0,
    }

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(clean(result), indent=1) + "\n", encoding="utf-8")

    print("fourier_clique_probe: wrote", OUT)
    print("d1 exact max Phi", d1["max_Phi_at_vertices"])
    print("d2 sampled best Phi", d2search["best_Phi_sampled"], "max entry", d2search["max_entry"])
    print("d3 sampled best Phi", d3search["best_Phi_sampled"], "max entry", d3search["max_entry"])
    print("no-clique H Phi", no_clique["Phi"], "max clique inter", no_clique["max_clique_intersection"], "clique_ok", no_clique["clique_ok"])
    print("C5 square Phi", cal_c5["Phi"], "feasible", cal_c5["feasible_in_P2theta"])
    print("max entry LP d=1,2,3", [maxent[str(d)].get("max_x_at_origin") for d in (1, 2, 3)])
    print("moment LP ratios", [moments[str(d)]["all_three_ratio_to_target"] for d in (1, 2, 3)])
    print("concavity bounds d=1,2,3",
          [theta_bound["rows"]["C7"][str(d)]["1-r(1-r)/s"] for d in (1, 2, 3)])
    print("identity residuals d2", {k: ident2["identities"][k] for k in ("residual_A", "residual_C", "residual_D")})
    print("identity residuals d3", {k: ident3["identities"][k] for k in ("residual_A", "residual_C", "residual_D")})
    print("bottom_line:", result["summary"]["bottom_line"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
