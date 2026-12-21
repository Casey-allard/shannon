#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact d=4 optimal-face P_4(rho) linear constraints in the 35-orbit basis.

Role: r2_p3_w04 (Pod 3 — pod3_globald)
Verifies every linear constraint of P_4(rho) on C_7^{boxtimes 4} (Z_7^4, N=2401):
  - x >= 0
  - sum_v x_v = rho^4
  - B_0 = 0  (hat{x}(chi) = 0 for all chi in {0,+-1,+-2}^4 \\ {0})
  - Q_Lov(a) <= (7/vartheta)^4 (vartheta^4 - rho^4)  (exact lifted Lovasz face for rho < vartheta)
  - y = 1_{0,1}^4 * x <= 1  (circular convolution)
  - 2^4-clique sums sum_{u in w+{0,1}^4} x_u <= 1  (forward translates)
  - edge-zeros: x_v = 0 for all v in N(0) = {-1,0,1}^4 \\ {0} (80 vertices, 4 orbits)
  - PSD / Shor RLT-2: hat{x}(chi) >= 0 for all chi in Z_7^4

Cross-verifies:
  1. Exact arithmetic in Q(s), s = 2 cos(2 pi / 7), s^3 + s^2 - 2s - 1 = 0
     (full 35x35 character table P, orthogonality, exact fhat_1(k), exact vartheta^4).
  2. Exact integer clique/convolution incidence matrix C (35x35) and bijection
     between y(v) and forward clique sums w = v - 1.
  3. Brute-force 2401-coordinate FFT, circular convolution, clique sums, and
     edge-zeros on:
       - random H-invariant vectors (|H| = 384),
       - random non-invariant vectors averaged over all 384 elements of H,
       - the staged d=4, M=108 record code autocorrelation vector.
  4. Dual-solver LP diagnostics (HiGHS + CVXPY/CLARABEL) for rho=vartheta(C_7)
     and rho=3.30 (both literal B_0=0 and exact lifted Q_Lov face), plus
     brute-force 2401-coord verification of optimal LP solutions.
  5. C_5^{boxtimes 4} control at rho=sqrt(5) (N=625, 15 orbits, sum=25).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[6]
D4_M108_PATH = (
    REPO_ROOT
    / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
)

# ---------------------------------------------------------------------------
# Exact arithmetic in Q(s), s = 2 cos(2 pi / 7), minimal poly s^3 + s^2 - 2s - 1 = 0
# ---------------------------------------------------------------------------
# Poly represented as tuple (c0, c1, c2) = c0 + c1*s + c2*s^2 over Fraction.
Qs = tuple[Fraction, Fraction, Fraction]
F0 = Fraction(0)
F1 = Fraction(1)
Q_ZERO: Qs = (F0, F0, F0)
Q_ONE: Qs = (F1, F0, F0)
# Minimal polynomial: s^3 + s^2 - 2s - 1 = 0
MOD_POLY = [Fraction(-1), Fraction(-2), Fraction(1), Fraction(1)]
S_FLOAT = 2.0 * math.cos(2.0 * math.pi / 7.0)


def q_add(a: Qs, b: Qs) -> Qs:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def q_sub(a: Qs, b: Qs) -> Qs:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def q_scale(a: Qs, c: Fraction) -> Qs:
    return (a[0] * c, a[1] * c, a[2] * c)


def q_mul(a: Qs, b: Qs) -> Qs:
    # Degree <= 4 product, then reduce s^4 and s^3 mod (s^3 + s^2 - 2s - 1).
    p = [F0] * 5
    for i in range(3):
        for j in range(3):
            p[i + j] += a[i] * b[j]
    # s^3 = 1 + 2s - s^2
    for deg in (4, 3):
        coef = p[deg]
        if coef != 0:
            p[deg - 3] += coef * F1
            p[deg - 2] += coef * Fraction(2)
            p[deg - 1] += coef * Fraction(-1)
            p[deg] = F0
    return (p[0], p[1], p[2])


def q_pow(a: Qs, n: int) -> Qs:
    res = Q_ONE
    base = a
    e = n
    while e > 0:
        if e & 1:
            res = q_mul(res, base)
        base = q_mul(base, base)
        e >>= 1
    return res


def _poly_trim(p: list[Fraction]) -> list[Fraction]:
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def _poly_divmod(a: list[Fraction], b: list[Fraction]) -> tuple[list[Fraction], list[Fraction]]:
    a = _poly_trim(a)
    b = _poly_trim(b)
    if len(a) < len(b):
        return [F0], a
    q = [F0] * (len(a) - len(b) + 1)
    rem = list(a)
    lc = b[-1]
    for i in range(len(q) - 1, -1, -1):
        coef = rem[i + len(b) - 1] / lc
        q[i] = coef
        for j in range(len(b)):
            rem[i + j] -= coef * b[j]
    return _poly_trim(q), _poly_trim(rem)


def _poly_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    out = [F0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return _poly_trim(out)


def _poly_sub(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    out = [F0] * n
    for i in range(n):
        out[i] = (a[i] if i < len(a) else F0) - (b[i] if i < len(b) else F0)
    return _poly_trim(out)


def q_inv(a: Qs) -> Qs:
    if a == Q_ZERO:
        raise ZeroDivisionError("Cannot invert 0 in Q(s)")
    r0, r1 = list(MOD_POLY), _poly_trim(list(a))
    t0, t1 = [F0], [F1]
    while not (len(r1) == 1 and r1[0] == 0):
        quo, rem = _poly_divmod(r0, r1)
        r0, r1 = r1, rem
        t0, t1 = t1, _poly_sub(t0, _poly_mul(quo, t1))
    assert len(r0) == 1 and r0[0] != 0
    inv_poly = [c / r0[0] for c in t0]
    inv_poly += [F0] * (3 - len(inv_poly))
    res = (inv_poly[0], inv_poly[1], inv_poly[2])
    assert q_mul(a, res) == Q_ONE
    return res


def q_div(a: Qs, b: Qs) -> Qs:
    return q_mul(a, q_inv(b))


def q_to_float(a: Qs) -> float:
    return float(a[0]) + float(a[1]) * S_FLOAT + float(a[2]) * (S_FLOAT * S_FLOAT)


def q_to_json(a: Qs) -> list[str]:
    return [str(a[0]), str(a[1]), str(a[2])]


def q_from_cos_z7(k_mod_7: int) -> Qs:
    """Exact cos(2 pi k / 7) in Q(s)."""
    r = min(k_mod_7 % 7, (-k_mod_7) % 7)
    half = Fraction(1, 2)
    if r == 0:
        return (F1, F0, F0)
    if r == 1:
        return (F0, half, F0)
    if r == 2:
        return (F0 - F1, F0, half)
    # r == 3: 2 cos(6 pi / 7) = 1 - s - s^2
    return (half, -half, -half)


def exact_c7_constants():
    # rho0 = 2 cos(pi / 7) = -2 cos(6 pi / 7) = -1 + s + s^2
    rho0 = (Fraction(-1), F1, F1)
    # Verify minimal poly of rho0: rho0^3 - rho0^2 - 2 rho0 + 1 = 0
    check_rho0 = q_add(
        q_sub(q_sub(q_pow(rho0, 3), q_pow(rho0, 2)), q_scale(rho0, Fraction(2))),
        Q_ONE,
    )
    assert check_rho0 == Q_ZERO
    # vartheta(C_7) = 7 rho0 / (2 + rho0)
    two_plus_rho0 = q_add((Fraction(2), F0, F0), rho0)
    theta1 = q_div(q_scale(rho0, Fraction(7)), two_plus_rho0)
    theta4 = q_pow(theta1, 4)
    # fhat_1(k) = 1 + 2 cos(2 pi k / 7) / rho0
    inv_rho0 = q_inv(rho0)
    fhat1 = [
        q_add(Q_ONE, q_mul(q_scale(q_from_cos_z7(k), Fraction(2)), inv_rho0))
        for k in range(7)
    ]
    assert fhat1[3] == Q_ZERO and fhat1[4] == Q_ZERO
    assert fhat1[0] == q_div((Fraction(7), F0, F0), theta1)
    return {
        "rho0": rho0,
        "theta1": theta1,
        "theta4": theta4,
        "fhat1": fhat1,
        "seven_over_theta_pow4": q_pow(fhat1[0], 4),
    }


def q_rank(rows: list[list[Qs]]) -> int:
    """Exact Gaussian elimination rank over Q(s)."""
    m = len(rows)
    n = len(rows[0]) if m else 0
    A = [list(r) for r in rows]
    rank = 0
    for col in range(n):
        pivot = None
        for r in range(rank, m):
            if A[r][col] != Q_ZERO:
                pivot = r
                break
        if pivot is None:
            continue
        A[rank], A[pivot] = A[pivot], A[rank]
        inv_p = q_inv(A[rank][col])
        A[rank] = [q_mul(x, inv_p) for x in A[rank]]
        for r in range(m):
            if r != rank and A[r][col] != Q_ZERO:
                factor = A[r][col]
                A[r] = [q_sub(A[r][c], q_mul(factor, A[rank][c])) for c in range(n)]
        rank += 1
        if rank == m:
            break
    return rank


# ---------------------------------------------------------------------------
# Group H = Z_2^d rtimes S_d and orbit builders for Z_q^d
# ---------------------------------------------------------------------------
def lee(x: int, q: int) -> int:
    x %= q
    return min(x, q - x)


def vertex_orbit_key(v: tuple[int, ...], q: int) -> tuple[int, ...]:
    return tuple(sorted(lee(x, q) for x in v))


def clique_orbit_key(w: tuple[int, ...], q: int) -> tuple[int, ...]:
    """H-orbit key of the 2^d-clique w + {0,1}^d (mod q).

    Under negation of coordinate j, {w_j, w_j+1} maps to {-w_j-1, -w_j},
    so w_j is paired with (-w_j - 1) mod q.
    """
    return tuple(sorted(min(x % q, (-x - 1) % q) for x in w))


def apply_h(v: tuple[int, ...], signs: tuple[int, ...], perm: tuple[int, ...], q: int) -> tuple[int, ...]:
    return tuple((signs[i] * v[perm[i]]) % q for i in range(len(v)))


def build_orbit_structure(q: int, d: int):
    V = list(itertools.product(range(q), repeat=d))
    N = len(V)
    v_to_idx = {v: i for i, v in enumerate(V)}

    # Vertex / pair orbits O_2
    v_orbits = sorted({vertex_orbit_key(v, q) for v in V})
    vo_to_idx = {o: i for i, o in enumerate(v_orbits)}
    O = len(v_orbits)
    v_orb_of = [vo_to_idx[vertex_orbit_key(v, q)] for v in V]
    v_orb_members: list[list[int]] = [[] for _ in range(O)]
    for i, oi in enumerate(v_orb_of):
        v_orb_members[oi].append(i)
    v_orb_sizes = np.array([len(m) for m in v_orb_members], dtype=np.int64)
    v_orb_reps = [V[m[0]] for m in v_orb_members]

    # Frequency orbits (same labeling as vertex orbits)
    half = (q - 1) // 2
    b0_indices = [
        i for i, o in enumerate(v_orbits)
        if o != (0,) * d and all(a < half for a in o)
    ]
    b_ge1_indices = [
        i for i, o in enumerate(v_orbits)
        if any(a == half for a in o)
    ]
    bohr_weights = [sum(1 for a in o if a == half) for o in v_orbits]

    # Edge-zero orbits: N(0) = {-1,0,1}^d \ {0}
    edge_orbit_indices = [
        i for i, o in enumerate(v_orbits)
        if o != (0,) * d and all(a <= 1 for a in o)
    ]

    # Clique orbits for w + {0,1}^d
    c_orbits = sorted({clique_orbit_key(w, q) for w in V})
    co_to_idx = {o: i for i, o in enumerate(c_orbits)}
    OC = len(c_orbits)
    c_orb_of = [co_to_idx[clique_orbit_key(w, q)] for w in V]
    c_orb_members: list[list[int]] = [[] for _ in range(OC)]
    for i, ci in enumerate(c_orb_of):
        c_orb_members[ci].append(i)
    c_orb_sizes = np.array([len(m) for m in c_orb_members], dtype=np.int64)
    c_orb_reps = [V[m[0]] for m in c_orb_members]

    # Exact integer clique incidence matrix C_clq[ci, oi] = |{s in {0,1}^d : orb(w_ci + s) == oi}|
    cube = list(itertools.product((0, 1), repeat=d))
    C_clq = np.zeros((OC, O), dtype=np.int64)
    for ci, w in enumerate(c_orb_reps):
        for s in cube:
            u = tuple((w[j] + s[j]) % q for j in range(d))
            C_clq[ci, v_orb_of[v_to_idx[u]]] += 1

    # Verify C_clq is identical across ALL clique members in each orbit
    for ci, members in enumerate(c_orb_members):
        row = C_clq[ci]
        for wi in members:
            w = V[wi]
            test_row = np.zeros(O, dtype=np.int64)
            for s in cube:
                u = tuple((w[j] + s[j]) % q for j in range(d))
                test_row[v_orb_of[v_to_idx[u]]] += 1
            assert np.array_equal(row, test_row)

    # Exact integer circular convolution matrix C_conv[yi, oi] for y(v) = (1_{0,1}^d * x)(v)
    # y(v) = sum_{s in {0,1}^d} x(v - s) = sum_{u in (v - 1) + {0,1}^d} x(u)
    y_orb_of = [co_to_idx[clique_orbit_key(tuple((v[j] - 1) % q for j in range(d)), q)] for v in V]
    y_orb_members: list[list[int]] = [[] for _ in range(OC)]
    for i, yi in enumerate(y_orb_of):
        y_orb_members[yi].append(i)
    C_conv = np.zeros((OC, O), dtype=np.int64)
    for yi, members in enumerate(y_orb_members):
        v = V[members[0]]
        for s in cube:
            u = tuple((v[j] - s[j]) % q for j in range(d))
            C_conv[yi, v_orb_of[v_to_idx[u]]] += 1
    assert np.array_equal(C_conv, C_clq)

    # Verify double-counting & row sums
    assert np.all(C_clq.sum(axis=1) == (1 << d))
    assert np.array_equal(c_orb_sizes @ C_clq, (1 << d) * v_orb_sizes)
    assert int(v_orb_sizes.sum()) == N
    assert int(c_orb_sizes.sum()) == N

    # Float Fourier eigenvalue table P[chi_orb, delta_orb] = sum_{delta in o} cos(2 pi chi.delta / q)
    P_float = np.zeros((O, O), dtype=np.float64)
    cos_table = np.array([math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    for ki, chi in enumerate(v_orb_reps):
        for oi, members in enumerate(v_orb_members):
            acc = 0.0
            for di in members:
                delta = V[di]
                dot = sum(chi[j] * delta[j] for j in range(d)) % q
                acc += cos_table[dot]
            P_float[ki, oi] = acc

    return {
        "q": q,
        "d": d,
        "N": N,
        "V": V,
        "v_to_idx": v_to_idx,
        "v_orbits": v_orbits,
        "v_orb_of": v_orb_of,
        "v_orb_members": v_orb_members,
        "v_orb_sizes": v_orb_sizes,
        "v_orb_reps": v_orb_reps,
        "b0_indices": b0_indices,
        "b_ge1_indices": b_ge1_indices,
        "bohr_weights": bohr_weights,
        "edge_orbit_indices": edge_orbit_indices,
        "c_orbits": c_orbits,
        "c_orb_of": c_orb_of,
        "c_orb_sizes": c_orb_sizes,
        "c_orb_reps": c_orb_reps,
        "y_orb_of": y_orb_of,
        "C_clq": C_clq,
        "C_conv": C_conv,
        "P_float": P_float,
    }


def build_exact_p_matrix_q7(st: dict) -> list[list[Qs]]:
    """Exact 35x35 association-scheme character table P over Q(s) for C_7^4."""
    V = st["V"]
    O = len(st["v_orbits"])
    cos_q = [q_from_cos_z7(k) for k in range(7)]
    P_q: list[list[Qs]] = [[Q_ZERO for _ in range(O)] for _ in range(O)]
    for ki, chi in enumerate(st["v_orb_reps"]):
        for oi, members in enumerate(st["v_orb_members"]):
            acc = Q_ZERO
            for di in members:
                delta = V[di]
                dot = (chi[0] * delta[0] + chi[1] * delta[1] + chi[2] * delta[2] + chi[3] * delta[3]) % 7
                acc = q_add(acc, cos_q[dot])
            P_q[ki][oi] = acc
    return P_q


def brute_force_eval(x_vec: np.ndarray, st: dict):
    """Brute-force 2401-coord evaluation of all P_4(rho) constraints."""
    q, d, N = st["q"], st["d"], st["N"]
    half = (q - 1) // 2
    x_grid = x_vec.reshape((q,) * d)

    # Full unnormalized FFT
    x_hat = np.fft.fftn(x_grid)
    imag_max = float(np.max(np.abs(x_hat.imag)))
    x_hat_real = x_hat.real

    # B_0 \ {0} frequencies
    b0_mask = np.ones((q,) * d, dtype=bool)
    for ax in range(d):
        idx = [slice(None)] * d
        idx[ax] = [half, q - half]
        b0_mask[tuple(idx)] = False
    b0_mask[(0,) * d] = False
    b0_vals = x_hat[b0_mask]

    # Brute-force circular convolution y = 1_{0,1}^d * x
    k_grid = np.zeros((q,) * d, dtype=np.float64)
    for s in itertools.product((0, 1), repeat=d):
        k_grid[s] = 1.0
    y_grid = np.zeros((q,) * d, dtype=np.float64)
    cube = list(itertools.product((0, 1), repeat=d))
    for s in cube:
        shifted = x_grid
        for ax in range(d):
            if s[ax]:
                shifted = np.roll(shifted, shift=1, axis=ax)
        y_grid += shifted
    y_vec = y_grid.ravel()

    # Brute-force forward 2^d-clique sums sum_{u in w + {0,1}^d} x(u)
    clq_grid = np.zeros((q,) * d, dtype=np.float64)
    for s in cube:
        shifted = x_grid
        for ax in range(d):
            if s[ax]:
                shifted = np.roll(shifted, shift=-1, axis=ax)
        clq_grid += shifted
    clq_vec = clq_grid.ravel()

    # Edge-zeros: N(0) = {-1,0,1}^d \ {0}
    edge_indices = [
        i for i, v in enumerate(st["V"])
        if v != (0,) * d and all(lee(t, q) <= 1 for t in v)
    ]
    edge_vals = x_vec[edge_indices]

    # Lovasz quadratic form on B_0 \ {0}
    cos_pi_q = math.cos(math.pi / q)
    fhat1 = np.array([1.0 + math.cos(2.0 * math.pi * k / q) / cos_pi_q for k in range(q)])
    fhat1[half] = 0.0
    fhat1[q - half] = 0.0
    fhat_d = fhat1
    for _ in range(d - 1):
        fhat_d = np.multiply.outer(fhat_d, fhat1)
    q_lov_quad = float(np.sum(fhat_d[b0_mask] * (np.abs(b0_vals) ** 2)))
    q_lov_lin = float(np.sum(fhat_d[b0_mask] * x_hat_real[b0_mask]))

    # Cross-check convolution identity: hat{y} = hat{K} * hat{x}
    k_hat = np.fft.fftn(k_grid)
    conv_fft_err = float(np.max(np.abs(np.fft.fftn(y_grid) - k_hat * x_hat)))

    return {
        "min_x": float(np.min(x_vec)),
        "max_x": float(np.max(x_vec)),
        "sum_x": float(np.sum(x_vec)),
        "x0": float(x_vec[0]),
        "x_hat": x_hat_real.ravel(),
        "x_hat_imag_max": imag_max,
        "b0_abs_max": float(np.max(np.abs(b0_vals))),
        "b0_vals": b0_vals,
        "y_vec": y_vec,
        "clq_vec": clq_vec,
        "edge_vals": edge_vals,
        "q_lov_quad": q_lov_quad,
        "q_lov_lin": q_lov_lin,
        "conv_fft_err": conv_fft_err,
        "min_hat": float(np.min(x_hat_real)),
    }


def orbit_eval(a: np.ndarray, st: dict, fhat_d_orb: np.ndarray):
    sizes = st["v_orb_sizes"].astype(np.float64)
    P = st["P_float"]
    C = st["C_clq"].astype(np.float64)
    a_hat = P @ a
    b0_idx = st["b0_indices"]
    edge_idx = st["edge_orbit_indices"]
    y_orb = C @ a
    q_lov_lin = float(np.sum(sizes[b0_idx] * fhat_d_orb[b0_idx] * a_hat[b0_idx]))
    q_lov_quad = float(np.sum(sizes[b0_idx] * fhat_d_orb[b0_idx] * (a_hat[b0_idx] ** 2)))
    return {
        "min_x": float(np.min(a)),
        "max_x": float(np.max(a)),
        "sum_x": float(sizes @ a),
        "x0": float(a[0]),
        "a_hat": a_hat,
        "b0_abs_max": float(np.max(np.abs(a_hat[b0_idx]))),
        "y_orb": y_orb,
        "clq_orb": y_orb,
        "edge_vals": a[edge_idx],
        "q_lov_lin": q_lov_lin,
        "q_lov_quad": q_lov_quad,
        "min_hat": float(np.min(a_hat)),
    }


def expand_orbit(a: np.ndarray, st: dict) -> np.ndarray:
    return a[np.array(st["v_orb_of"], dtype=np.int64)]


def average_over_h(x_vec: np.ndarray, st: dict) -> np.ndarray:
    O = len(st["v_orbits"])
    a = np.zeros(O, dtype=np.float64)
    for oi, members in enumerate(st["v_orb_members"]):
        a[oi] = float(np.mean(x_vec[members]))
    return a


def verify_h_equivariance_bruteforce(x_vec: np.ndarray, st: dict):
    """Explicitly apply all |H| = 2^d * d! = 384 automorphisms and verify average."""
    q, d = st["q"], st["d"]
    x_grid = x_vec.reshape((q,) * d)
    acc = np.zeros_like(x_grid)
    count = 0
    for perm in itertools.permutations(range(d)):
        xp = np.transpose(x_grid, perm)
        for signs in itertools.product((1, -1), repeat=d):
            xs = xp
            for ax, s in enumerate(signs):
                if s == -1:
                    # v_ax -> -v_ax mod q leaves index 0 fixed and reverses 1..q-1
                    idx = [0] + list(range(q - 1, 0, -1))
                    xs = np.take(xs, idx, axis=ax)
            acc += xs
            count += 1
    assert count == (1 << d) * math.factorial(d)
    x_avg = (acc / count).ravel()
    a_avg = average_over_h(x_vec, st)
    return float(np.max(np.abs(x_avg - expand_orbit(a_avg, st)))), x_avg, a_avg


def fhat_d_on_orbits(st: dict) -> np.ndarray:
    q, d = st["q"], st["d"]
    half = (q - 1) // 2
    cos_pi_q = math.cos(math.pi / q)
    fhat1 = np.array([1.0 + math.cos(2.0 * math.pi * k / q) / cos_pi_q for k in range(q)])
    fhat1[half] = 0.0
    fhat1[q - half] = 0.0
    out = np.empty(len(st["v_orbits"]), dtype=np.float64)
    for ki, o in enumerate(st["v_orbits"]):
        val = 1.0
        for a in o:
            val *= fhat1[a]
        out[ki] = val
    return out


# ---------------------------------------------------------------------------
# Dual-solver LP diagnostics (HiGHS + CVXPY/CLARABEL)
# ---------------------------------------------------------------------------
def solve_orbit_lp(
    st: dict,
    fhat_d_orb: np.ndarray,
    sigma: float,
    theta_d: float,
    face_mode: str,   # "b0_zero" or "q_lov_lin"
    use_psd: bool,
    use_edge_zero: bool,
    objective: str = "max_x0",  # "max_x0" or "min_max_y"
):
    O = len(st["v_orbits"])
    OC = len(st["c_orbits"])
    sizes = st["v_orb_sizes"].astype(np.float64)
    P = st["P_float"]
    C = st["C_clq"].astype(np.float64)
    b0_idx = st["b0_indices"]
    edge_idx = st["edge_orbit_indices"]
    seven_over_theta_d = (st["q"] ** st["d"]) / theta_d

    # Equality constraints: sum x = sigma; optional B_0=0; optional edge-zeros
    A_eq_rows = [sizes.copy()]
    b_eq_vals = [sigma]
    if face_mode == "b0_zero":
        for ki in b0_idx:
            A_eq_rows.append(P[ki].copy())
            b_eq_vals.append(0.0)
    if use_edge_zero:
        for ei in edge_idx:
            row = np.zeros(O, dtype=np.float64)
            row[ei] = 1.0
            A_eq_rows.append(row)
            b_eq_vals.append(0.0)
    A_eq = np.vstack(A_eq_rows)
    b_eq = np.array(b_eq_vals, dtype=np.float64)

    # Inequality constraints A_ub @ a <= b_ub
    A_ub_rows = [C]
    b_ub_vals = [np.ones(OC, dtype=np.float64)]
    if face_mode == "q_lov_lin":
        q_row = (sizes[b0_idx] * fhat_d_orb[b0_idx]) @ P[b0_idx]
        q_rhs = seven_over_theta_d * (theta_d - sigma)
        A_ub_rows.append(q_row.reshape(1, -1))
        b_ub_vals.append(np.array([q_rhs], dtype=np.float64))
    if use_psd:
        # hat{a}(chi) >= 0; when B_0=0 is already enforced as equality, drop those
        # 14 exact-zero rows from A_ub to preserve Slater conditioning for CLARABEL
        # (all 35 frequency orbits / 2401 freqs are still checked below).
        psd_idx = st["b_ge1_indices"] if face_mode == "b0_zero" else list(range(1, O))
        A_ub_rows.append(-P[psd_idx])
        b_ub_vals.append(np.zeros(len(psd_idx), dtype=np.float64))
    A_ub = np.vstack(A_ub_rows)
    b_ub = np.concatenate(b_ub_vals)

    if objective == "max_x0":
        c_obj = np.zeros(O, dtype=np.float64)
        c_obj[0] = -1.0
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        highs_val = float(-res.fun) if res.success else None
        highs_a = res.x.copy() if res.success else None

        # Cross-check with CLARABEL (row-scaled for numerical conditioning; residuals checked unscaled)
        eq_scale = np.maximum(np.max(np.abs(A_eq), axis=1), 1.0)
        ub_scale = np.maximum(np.max(np.abs(A_ub), axis=1), 1.0)
        A_eq_s = A_eq / eq_scale[:, None]
        b_eq_s = b_eq / eq_scale
        A_ub_s = A_ub / ub_scale[:, None]
        b_ub_s = b_ub / ub_scale
        a_var = cp.Variable(O, nonneg=True)
        cons = [A_eq_s @ a_var == b_eq_s, A_ub_s @ a_var <= b_ub_s]
        prob = cp.Problem(cp.Maximize(a_var[0]), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        clar_status = str(prob.status)
        clar_val = float(prob.value) if prob.value is not None and math.isfinite(prob.value) else None
        clar_a = np.array(a_var.value, dtype=np.float64) if a_var.value is not None else None
    else:
        raise ValueError(f"Unknown objective {objective}")

    out = {
        "face_mode": face_mode,
        "use_psd": use_psd,
        "use_edge_zero": use_edge_zero,
        "sigma": sigma,
        "highs_status": int(res.status),
        "highs_feasible": bool(res.success),
        "highs_val": highs_val,
        "clarabel_status": clar_status,
        "clarabel_val": clar_val,
        "solver_diff": (
            abs(highs_val - clar_val)
            if highs_val is not None and clar_val is not None
            else None
        ),
    }

    if highs_a is not None:
        oe = orbit_eval(highs_a, st, fhat_d_orb)
        bf = brute_force_eval(expand_orbit(highs_a, st), st)
        out["highs_check"] = {
            "x0_orbit": oe["x0"],
            "x0_bf": bf["x0"],
            "sum_err": abs(bf["sum_x"] - sigma),
            "min_x_bf": bf["min_x"],
            "max_x_bf": bf["max_x"],
            "b0_abs_max_bf": bf["b0_abs_max"],
            "max_y_bf": float(np.max(bf["y_vec"])),
            "max_clq_bf": float(np.max(bf["clq_vec"])),
            "max_edge_abs_bf": float(np.max(np.abs(bf["edge_vals"]))),
            "min_hat_bf": bf["min_hat"],
            "q_lov_lin_bf": bf["q_lov_lin"],
            "q_lov_rhs": float(seven_over_theta_d * (theta_d - sigma)),
            "orbit_vs_bf_hat_err": float(np.max(np.abs(bf["x_hat"] - oe["a_hat"][st["v_orb_of"]]))),
            "orbit_vs_bf_y_err": float(np.max(np.abs(bf["y_vec"] - oe["y_orb"][st["y_orb_of"]]))),
            "orbit_vs_bf_clq_err": float(np.max(np.abs(bf["clq_vec"] - oe["clq_orb"][st["c_orb_of"]]))),
        }
        # Record optimal orbit vector when z_0 saturates or is notable
        out["a_opt"] = [float(v) for v in highs_a]
    if clar_a is not None:
        eq_res = float(np.max(np.abs(A_eq @ clar_a - b_eq)))
        ub_viol = float(np.max(np.maximum(A_ub @ clar_a - b_ub, 0.0)))
        nonneg_viol = float(np.max(np.maximum(-clar_a, 0.0)))
        dual_eq = np.array(cons[0].dual_value, dtype=np.float64) / eq_scale
        dual_ub = np.array(cons[1].dual_value, dtype=np.float64) / ub_scale
        dual_obj = float(dual_eq @ b_eq + dual_ub @ b_ub)
        out["clarabel_receipt"] = {
            "solver": "CLARABEL",
            "status": clar_status,
            "max_eq_residual": eq_res,
            "max_eq_residual_scaled": float(np.max(np.abs(A_eq_s @ clar_a - b_eq_s))),
            "max_ub_violation": ub_viol,
            "max_ub_violation_scaled": float(np.max(np.maximum(A_ub_s @ clar_a - b_ub_s, 0.0))),
            "max_nonneg_violation": nonneg_viol,
            "min_dual_ub": float(np.min(dual_ub)),
            "primal_obj": clar_val,
            "dual_obj": dual_obj,
            "duality_gap": abs(dual_obj - clar_val) if clar_val is not None else None,
        }
    return out


# ---------------------------------------------------------------------------
# Staged d=4, M=108 independent set check
# ---------------------------------------------------------------------------
def verify_m108_code(st: dict, fhat_d_orb: np.ndarray, theta4: float):
    raw = json.loads(D4_M108_PATH.read_text())
    verts = raw["vertices"]
    M = len(verts)
    assert M == raw["size"] == 108

    # Brute-force independence check
    x_ind = np.zeros(st["N"], dtype=np.float64)
    for v in verts:
        x_ind[st["v_to_idx"][tuple(v)]] = 1.0
    assert int(x_ind.sum()) == M
    conflicts = 0
    for i in range(M):
        vi = verts[i]
        for j in range(i + 1, M):
            vj = verts[j]
            if all(lee(vi[k] - vj[k], 7) <= 1 for k in range(4)):
                conflicts += 1
    assert conflicts == 0

    # Autocorrelation z_v = (1/M) sum_{u in I} 1_I(u + v)
    xg = x_ind.reshape((7, 7, 7, 7))
    x_hat = np.fft.fftn(xg)
    z_grid = np.fft.ifftn((np.abs(x_hat) ** 2) / M).real
    z_vec = z_grid.ravel()
    z_orb = average_over_h(z_vec, st)
    z_exp = expand_orbit(z_orb, st)

    bf_z = brute_force_eval(z_exp, st)
    oe_z = orbit_eval(z_orb, st, fhat_d_orb)
    bf_raw = brute_force_eval(z_vec, st)

    rhs_expected = ((7.0 ** 4) / theta4) * (theta4 - M)
    return {
        "M": M,
        "conflicts": conflicts,
        "z0_raw": bf_raw["x0"],
        "z0_orbit": oe_z["x0"],
        "sum_z_err": abs(bf_z["sum_x"] - M),
        "min_z_raw": bf_raw["min_x"],
        "max_z_raw": bf_raw["max_x"],
        "max_edge_raw": float(np.max(np.abs(bf_raw["edge_vals"]))),
        "max_edge_orbit": float(np.max(np.abs(oe_z["edge_vals"]))),
        "max_y_raw": float(np.max(bf_raw["y_vec"])),
        "max_y_orbit": float(np.max(oe_z["y_orb"])),
        "max_clq_orbit": float(np.max(oe_z["clq_orb"])),
        "min_hat_raw": bf_raw["min_hat"],
        "min_hat_orbit": oe_z["min_hat"],
        "b0_abs_max_orbit": oe_z["b0_abs_max"],
        "q_lov_lin_raw": bf_raw["q_lov_lin"],
        "q_lov_lin_orbit": oe_z["q_lov_lin"],
        "q_lov_exact_rhs_at_M108": rhs_expected,
        "q_lov_exact_equality_err": abs(oe_z["q_lov_lin"] - rhs_expected),
        "orbit_vs_bf_hat_err": float(np.max(np.abs(bf_z["x_hat"] - oe_z["a_hat"][st["v_orb_of"]]))),
        "orbit_vs_bf_y_err": float(np.max(np.abs(bf_z["y_vec"] - oe_z["y_orb"][st["y_orb_of"]]))),
        "orbit_vs_bf_clq_err": float(np.max(np.abs(bf_z["clq_vec"] - oe_z["clq_orb"][st["c_orb_of"]]))),
        "h_avg_equivariance_hat_err": float(np.max(np.abs(bf_z["x_hat"] - average_over_h(bf_raw["x_hat"], st)[st["v_orb_of"]]))),
        "z_orbit_values": [float(v) for v in z_orb],
    }


# ---------------------------------------------------------------------------
# C_5^4 calibration control (q=5, d=4, N=625, 15 orbits, M=25 = sqrt(5)^4)
# ---------------------------------------------------------------------------
def verify_c5_d4_control():
    st5 = build_orbit_structure(5, 4)
    fhat5 = fhat_d_on_orbits(st5)
    theta4_c5 = 25.0

    # Explicit 25-point linear independent set in C_5^4:
    # (a, b, a+2b, 2a+b) mod 5 — wait, check Lee distance!
    # We know C_5^2 has I_2 = {(t, 2t mod 5)}, so I_2 x I_2 has size 25!
    pts = []
    for t1 in range(5):
        for t2 in range(5):
            pts.append((t1, (2 * t1) % 5, t2, (2 * t2) % 5))
    assert len(pts) == 25
    for i in range(25):
        for j in range(i + 1, 25):
            assert not all(lee(pts[i][k] - pts[j][k], 5) <= 1 for k in range(4))

    x_ind = np.zeros(st5["N"], dtype=np.float64)
    for v in pts:
        x_ind[st5["v_to_idx"][v]] = 1.0
    xg = x_ind.reshape((5, 5, 5, 5))
    z_grid = np.fft.ifftn((np.abs(np.fft.fftn(xg)) ** 2) / 25.0).real
    z_orb = average_over_h(z_grid.ravel(), st5)
    oe = orbit_eval(z_orb, st5, fhat5)
    bf = brute_force_eval(expand_orbit(z_orb, st5), st5)

    lp_res = solve_orbit_lp(
        st5, fhat5, sigma=25.0, theta_d=theta4_c5,
        face_mode="b0_zero", use_psd=True, use_edge_zero=True,
    )
    return {
        "N": st5["N"],
        "num_orbits": len(st5["v_orbits"]),
        "num_b0_orbits": len(st5["b0_indices"]),
        "num_edge_orbits": len(st5["edge_orbit_indices"]),
        "code_M": 25,
        "code_z0": oe["x0"],
        "code_b0_abs_max": oe["b0_abs_max"],
        "code_max_y": float(np.max(oe["y_orb"])),
        "code_max_edge": float(np.max(np.abs(oe["edge_vals"]))),
        "code_min_hat": oe["min_hat"],
        "code_orbit_vs_bf_y_err": float(np.max(np.abs(bf["y_vec"] - oe["y_orb"][st5["y_orb_of"]]))),
        "lp_b0_psd_edge_highs_val": lp_res["highs_val"],
        "lp_b0_psd_edge_clarabel_val": lp_res["clarabel_val"],
    }


def main():
    t0 = time.perf_counter()
    c7 = exact_c7_constants()
    st = build_orbit_structure(7, 4)
    fhat_d_orb = fhat_d_on_orbits(st)
    P_q = build_exact_p_matrix_q7(st)

    O = len(st["v_orbits"])
    OC = len(st["c_orbits"])
    sizes = st["v_orb_sizes"]
    b0_idx = st["b0_indices"]
    edge_idx = st["edge_orbit_indices"]
    assert O == 35 and OC == 35
    assert len(b0_idx) == 14
    assert int(sizes[b0_idx].sum()) == 5**4 - 1 == 624
    assert len(edge_idx) == 4
    assert int(sizes[edge_idx].sum()) == 3**4 - 1 == 80
    assert len(st["b_ge1_indices"]) == 20
    assert int(sizes[st["b_ge1_indices"]].sum()) == 7**4 - 5**4 == 1776

    # 1. Exact Q(s) verification of the 35x35 character table P
    #    First orthogonality: sum_chi |chi| P[chi,o] P[chi,o'] = 2401 |o| delta_{o,o'}
    #    Second orthogonality: sum_o (1/|o|) P[chi,o] P[chi',o] = (2401/|chi|) delta_{chi,chi'}
    for o1 in range(O):
        assert P_q[0][o1] == (Fraction(int(sizes[o1])), F0, F0)
        assert P_q[o1][0] == Q_ONE
    for o1 in range(O):
        for o2 in range(O):
            acc = Q_ZERO
            for k in range(O):
                acc = q_add(acc, q_scale(q_mul(P_q[k][o1], P_q[k][o2]), Fraction(int(sizes[k]))))
            target = (Fraction(2401 * int(sizes[o1])), F0, F0) if o1 == o2 else Q_ZERO
            assert acc == target, f"First ortho failed at ({o1},{o2})"
    for k1 in range(O):
        for k2 in range(O):
            acc = Q_ZERO
            for o in range(O):
                acc = q_add(acc, q_scale(q_mul(P_q[k1][o], P_q[k2][o]), Fraction(1, int(sizes[o]))))
            target = (Fraction(2401, int(sizes[k1])), F0, F0) if k1 == k2 else Q_ZERO
            assert acc == target, f"Second ortho failed at ({k1},{k2})"

    # Max mismatch between exact Q(s) P_q and float64 P_float
    p_exact_vs_float_err = max(
        abs(q_to_float(P_q[k][o]) - st["P_float"][k, o])
        for k in range(O) for o in range(O)
    )
    assert p_exact_vs_float_err < 1e-12

    # Exact ranks over Q(s)
    rank_b0 = q_rank([P_q[k] for k in b0_idx])
    rank_sum_b0 = q_rank([P_q[0]] + [P_q[k] for k in b0_idx])
    edge_rows = [[Q_ONE if o == ei else Q_ZERO for o in range(O)] for ei in edge_idx]
    rank_sum_b0_edge = q_rank([P_q[0]] + [P_q[k] for k in b0_idx] + edge_rows)
    assert rank_b0 == 14
    assert rank_sum_b0 == 15
    assert rank_sum_b0_edge == 19

    # Exact fhat_4 on all 35 frequency orbits in Q(s)
    fhat1_q = c7["fhat1"]
    fhat4_q: list[Qs] = []
    for o in st["v_orbits"]:
        val = Q_ONE
        for a in o:
            val = q_mul(val, fhat1_q[a])
        fhat4_q.append(val)
    # Check vanishing on all B_>=1 and positivity on B_0
    for ki in st["b_ge1_indices"]:
        assert fhat4_q[ki] == Q_ZERO
    for ki in [0] + b0_idx:
        assert q_to_float(fhat4_q[ki]) > 0.0
    # Exact Q_Lov linear coefficient vector over Q(s): q_vec[o] = sum_{chi in B0\0} |chi| fhat4(chi) P[chi,o]
    q_lov_vec_q = [Q_ZERO for _ in range(O)]
    for ki in b0_idx:
        w = q_scale(fhat4_q[ki], Fraction(int(sizes[ki])))
        for o in range(O):
            q_lov_vec_q[o] = q_add(q_lov_vec_q[o], q_mul(w, P_q[ki][o]))
    # Sanity check: on uniform vector a = 1 (all 1s), sum_{chi in B0\0} |chi| fhat4(chi) * 0 = 0
    assert sum((q_to_float(q_lov_vec_q[o]) for o in range(O))) < 1e-10
    # Exact Q(s) vertex-cap identity:
    #   (1/2401) sum_{chi in B_0} |chi| fhat4(chi) P[chi, o] = K_Lov^{otimes 4}(o)
    # where K_Lov(0)=1, K_Lov(+-1)=u1=1/rho0>0, K_Lov(+-2)=K_Lov(+-3)=0.
    inv_rho0 = q_inv(c7["rho0"])
    klov_1d = [Q_ONE, inv_rho0, Q_ZERO, Q_ZERO]
    for o_idx, o in enumerate(st["v_orbits"]):
        lhs = Q_ZERO
        for ki in [0] + b0_idx:
            lhs = q_add(lhs, q_scale(q_mul(fhat4_q[ki], P_q[ki][o_idx]), Fraction(int(sizes[ki]), 2401)))
        rhs = Q_ONE
        for a_coord in o:
            rhs = q_mul(rhs, klov_1d[a_coord])
        assert lhs == q_scale(rhs, Fraction(int(sizes[o_idx]))), f"K_Lov identity failed at orbit {o}"
        if o_idx == 0:
            assert rhs == Q_ONE
        elif o_idx in edge_idx:
            assert q_to_float(rhs) > 0.0
        else:
            assert rhs == Q_ZERO

    # Check exact value at theta = vartheta(C_7)
    theta1_f = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    theta4_f = theta1_f ** 4
    theta4_q = c7["theta4"]
    theta4_err = abs(q_to_float(theta4_q) - theta4_f)
    theta4_rel_err = theta4_err / theta4_f
    assert theta4_rel_err < 1e-12
    assert theta4_q == (Fraction(17689), Fraction(-4312), Fraction(-7840))
    rho_330_f = 3.30
    sigma_330_q = Fraction(33, 10) ** 4
    sigma_330_f = float(sigma_330_q)
    q_lov_rhs_330_q = q_mul(
        c7["seven_over_theta_pow4"],
        q_sub(theta4_q, (sigma_330_q, F0, F0)),
    )
    q_lov_rhs_330_f = q_to_float(q_lov_rhs_330_q)

    # 2. Brute-force 2401-coord verification on random H-invariant vectors
    rng = np.random.default_rng(20261220)
    rand_inv_errs = {
        "sum": 0.0, "hat": 0.0, "b0_max": 0.0, "y": 0.0, "clq": 0.0,
        "y_vs_clq_sorted": 0.0, "edge": 0.0, "q_lov_lin_abs": 0.0, "q_lov_lin_rel": 0.0,
        "q_lov_quad_abs": 0.0, "q_lov_quad_rel": 0.0,
        "fft_imag": 0.0, "conv_fft": 0.0,
    }
    for _ in range(10):
        a = rng.normal(size=O)
        x = expand_orbit(a, st)
        oe = orbit_eval(a, st, fhat_d_orb)
        bf = brute_force_eval(x, st)
        rand_inv_errs["sum"] = max(rand_inv_errs["sum"], abs(oe["sum_x"] - bf["sum_x"]))
        rand_inv_errs["hat"] = max(rand_inv_errs["hat"], float(np.max(np.abs(bf["x_hat"] - oe["a_hat"][st["v_orb_of"]]))))
        rand_inv_errs["b0_max"] = max(rand_inv_errs["b0_max"], abs(oe["b0_abs_max"] - bf["b0_abs_max"]))
        rand_inv_errs["y"] = max(rand_inv_errs["y"], float(np.max(np.abs(bf["y_vec"] - oe["y_orb"][st["y_orb_of"]]))))
        rand_inv_errs["clq"] = max(rand_inv_errs["clq"], float(np.max(np.abs(bf["clq_vec"] - oe["clq_orb"][st["c_orb_of"]]))))
        rand_inv_errs["y_vs_clq_sorted"] = max(rand_inv_errs["y_vs_clq_sorted"], float(np.max(np.abs(np.sort(bf["y_vec"]) - np.sort(bf["clq_vec"])))))
        rand_inv_errs["edge"] = max(rand_inv_errs["edge"], abs(float(np.max(np.abs(oe["edge_vals"]))) - float(np.max(np.abs(bf["edge_vals"])))))
        ql_err = abs(oe["q_lov_lin"] - bf["q_lov_lin"])
        qq_err = abs(oe["q_lov_quad"] - bf["q_lov_quad"])
        rand_inv_errs["q_lov_lin_abs"] = max(rand_inv_errs["q_lov_lin_abs"], ql_err)
        rand_inv_errs["q_lov_lin_rel"] = max(rand_inv_errs["q_lov_lin_rel"], ql_err / max(1.0, abs(bf["q_lov_lin"])))
        rand_inv_errs["q_lov_quad_abs"] = max(rand_inv_errs["q_lov_quad_abs"], qq_err)
        rand_inv_errs["q_lov_quad_rel"] = max(rand_inv_errs["q_lov_quad_rel"], qq_err / max(1.0, abs(bf["q_lov_quad"])))
        rand_inv_errs["fft_imag"] = max(rand_inv_errs["fft_imag"], bf["x_hat_imag_max"])
        rand_inv_errs["conv_fft"] = max(rand_inv_errs["conv_fft"], bf["conv_fft_err"])
    assert max(
        rand_inv_errs[k] for k in ("sum", "hat", "b0_max", "y", "clq", "y_vs_clq_sorted", "edge", "fft_imag", "conv_fft")
    ) < 1e-11
    assert rand_inv_errs["q_lov_lin_rel"] < 1e-13
    assert rand_inv_errs["q_lov_quad_rel"] < 1e-13

    # 3. Explicit |H|=384 group-averaging equivariance check on random NON-invariant vector
    x_raw = rng.uniform(0.0, 1.0, size=st["N"])
    x_raw = x_raw * (theta4_f / x_raw.sum())
    h_avg_err, x_avg, a_avg = verify_h_equivariance_bruteforce(x_raw, st)
    bf_raw = brute_force_eval(x_raw, st)
    bf_avg = brute_force_eval(x_avg, st)
    oe_avg = orbit_eval(a_avg, st, fhat_d_orb)
    h_equiv_checks = {
        "h_order": 384,
        "explicit_avg_vs_orbit_err": h_avg_err,
        "sum_preserved_err": abs(bf_raw["sum_x"] - oe_avg["sum_x"]),
        "y_max_contracted": float(np.max(oe_avg["y_orb"])) <= float(np.max(bf_raw["y_vec"])) + 1e-12,
        "clq_max_contracted": float(np.max(oe_avg["clq_orb"])) <= float(np.max(bf_raw["clq_vec"])) + 1e-12,
        "b0_max_contracted": oe_avg["b0_abs_max"] <= bf_raw["b0_abs_max"] + 1e-12,
        "edge_max_contracted": float(np.max(np.abs(oe_avg["edge_vals"]))) <= float(np.max(np.abs(bf_raw["edge_vals"]))) + 1e-12,
        "q_lov_quad_contracted": oe_avg["q_lov_quad"] <= bf_raw["q_lov_quad"] + 1e-10,
        "orbit_vs_bf_avg_y_err": float(np.max(np.abs(bf_avg["y_vec"] - oe_avg["y_orb"][st["y_orb_of"]]))),
        "orbit_vs_bf_avg_hat_err": float(np.max(np.abs(bf_avg["x_hat"] - oe_avg["a_hat"][st["v_orb_of"]]))),
    }
    assert h_avg_err < 1e-12 and h_equiv_checks["y_max_contracted"] and h_equiv_checks["q_lov_quad_contracted"]

    # 4. Real d=4, M=108 record code check
    m108_res = verify_m108_code(st, fhat_d_orb, theta4_f)
    assert m108_res["q_lov_exact_equality_err"] < 1e-10
    assert m108_res["orbit_vs_bf_y_err"] < 1e-12
    assert m108_res["max_edge_orbit"] < 1e-12

    # 5. C_5^4 calibration control
    c5_res = verify_c5_d4_control()
    assert abs(c5_res["code_z0"] - 1.0) < 1e-12
    assert abs(c5_res["lp_b0_psd_edge_highs_val"] - 1.0) < 1e-9

    # 6. Dual-solver LP diagnostics on P_4(rho) for rho=vartheta(C_7) and rho=3.30
    lp_grid = {}
    configs = [
        ("theta_b0_only", theta4_f, "b0_zero", False, False),
        ("theta_b0_edge", theta4_f, "b0_zero", False, True),
        ("theta_b0_psd", theta4_f, "b0_zero", True, False),
        ("theta_b0_psd_edge", theta4_f, "b0_zero", True, True),
        ("rho330_b0_only", sigma_330_f, "b0_zero", False, False),
        ("rho330_b0_edge", sigma_330_f, "b0_zero", False, True),
        ("rho330_b0_psd", sigma_330_f, "b0_zero", True, False),
        ("rho330_b0_psd_edge", sigma_330_f, "b0_zero", True, True),
        ("rho330_qlov_only", sigma_330_f, "q_lov_lin", False, False),
        ("rho330_qlov_edge", sigma_330_f, "q_lov_lin", False, True),
        ("rho330_qlov_psd", sigma_330_f, "q_lov_lin", True, False),
        ("rho330_qlov_psd_edge", sigma_330_f, "q_lov_lin", True, True),
    ]
    for name, sigma, fmode, psd_flag, edge_flag in configs:
        lp_grid[name] = solve_orbit_lp(
            st, fhat_d_orb, sigma=sigma, theta_d=theta4_f,
            face_mode=fmode, use_psd=psd_flag, use_edge_zero=edge_flag,
        )

    exact_ratio_330 = sigma_330_f / theta4_f
    for bname in ("rho330_b0_only", "rho330_b0_edge", "rho330_b0_psd", "rho330_b0_psd_edge"):
        assert abs(lp_grid[bname]["highs_val"] - exact_ratio_330) < 1e-11

    # Also check redundant lower clique RLT bounds: y >= 16 - 2401/rho^4
    lower_rlt_theta = 16.0 - 2401.0 / theta4_f
    lower_rlt_330 = 16.0 - 2401.0 / sigma_330_f

    # Verify x_v <= 1 is implied by x >= 0 and y <= 1: every vertex belongs to 16 cliques
    # and specifically orbit o has diagonal column sum 16.
    assert np.all(C_col_sum := (st["c_orb_sizes"] @ st["C_clq"]) == 16 * sizes)
    assert all(
        any(st["C_clq"][ci, oi] >= 1 for ci in range(OC))
        for oi in range(O)
    )

    elapsed = time.perf_counter() - t0

    # Export compact exact orbit basis JSON (for downstream Pod 3 consumers)
    orbit_basis = {
        "graph": "C_7^{boxtimes 4}",
        "q": 7,
        "d": 4,
        "N": 2401,
        "aut_order": (14 ** 4) * 24,
        "stabilizer_H_order": 384,
        "field": "Q(s), s = 2 cos(2 pi / 7), s^3 + s^2 - 2s - 1 = 0",
        "constants": {
            "rho0_2cos_pi_7_Qs": q_to_json(c7["rho0"]),
            "vartheta_C7_Qs": q_to_json(c7["theta1"]),
            "vartheta_C7_float": theta1_f,
            "vartheta_C7_pow4_Qs": q_to_json(theta4_q),
            "vartheta_C7_pow4_float": theta4_f,
            "rho_330_pow4_exact": str(sigma_330_q),
            "rho_330_pow4_float": sigma_330_f,
            "q_lov_rhs_theta_exact": "0",
            "q_lov_rhs_330_Qs": q_to_json(q_lov_rhs_330_q),
            "q_lov_rhs_330_float": q_lov_rhs_330_f,
            "lower_clique_rlt_theta": lower_rlt_theta,
            "lower_clique_rlt_330": lower_rlt_330,
        },
        "vertex_orbits": [
            {
                "index": i,
                "key": list(st["v_orbits"][i]),
                "size": int(sizes[i]),
                "rep": list(st["v_orb_reps"][i]),
                "bohr_weight": st["bohr_weights"][i],
                "in_B0_nonzero": i in b0_idx,
                "in_edge_N0": i in edge_idx,
            }
            for i in range(O)
        ],
        "clique_orbits": [
            {
                "index": i,
                "key": list(st["c_orbits"][i]),
                "size": int(st["c_orb_sizes"][i]),
                "rep_w": list(st["c_orb_reps"][i]),
            }
            for i in range(OC)
        ],
        "b0_nonzero_orbit_indices": b0_idx,
        "edge_zero_orbit_indices": edge_idx,
        "b_ge1_orbit_indices": st["b_ge1_indices"],
        "C_clq_int_35x35": st["C_clq"].tolist(),
        "P_Qs_35x35": [[q_to_json(P_q[k][o]) for o in range(O)] for k in range(O)],
        "P_float_35x35": st["P_float"].tolist(),
        "fhat4_Qs_35": [q_to_json(x) for x in fhat4_q],
        "fhat4_float_35": fhat_d_orb.tolist(),
        "q_lov_lin_vec_Qs_35": [q_to_json(x) for x in q_lov_vec_q],
        "q_lov_lin_vec_float_35": [q_to_float(x) for x in q_lov_vec_q],
    }
    (SCRIPT_DIR / "orbit_basis_d4.json").write_text(json.dumps(orbit_basis, indent=2) + "\n")

    # Summary output.json (compact without duplicating huge 35x35 Q(s) tables)
    output = {
        "agent": "r2_p3_w04",
        "pod": "pod3_globald",
        "role": "Exact d=4 B_0=0 & y=1_{0,1}^4*x<=1 linear constraints in orbit vars",
        "elapsed_seconds": elapsed,
        "dimensions": {
            "N_vertices": 2401,
            "O_vertex_orbits": O,
            "OC_clique_orbits": OC,
            "B0_nonzero_orbits": len(b0_idx),
            "B0_nonzero_freqs": int(sizes[b0_idx].sum()),
            "B_ge1_orbits": len(st["b_ge1_indices"]),
            "B_ge1_freqs": int(sizes[st["b_ge1_indices"]].sum()),
            "edge_zero_orbits": len(edge_idx),
            "edge_zero_vertices": int(sizes[edge_idx].sum()),
            "exact_rank_B0_over_Qs": rank_b0,
            "exact_rank_sum_B0_over_Qs": rank_sum_b0,
            "exact_rank_sum_B0_edge_over_Qs": rank_sum_b0_edge,
        },
        "exact_Qs_verification": {
            "ortho_first_passed": True,
            "ortho_second_passed": True,
            "fhat1_zero_at_pm3_exact": True,
            "fhat4_zero_on_all_20_Bge1_orbits_exact": True,
            "P_exact_vs_float_max_err": p_exact_vs_float_err,
            "theta4_exact_vs_float_err": theta4_err,
            "theta4_exact_vs_float_rel_err": theta4_rel_err,
            "klov_vertex_cap_identity_exact_Qs": True,
            "rho330_over_theta_pow4": exact_ratio_330,
            "vartheta_C7_pow4_float": theta4_f,
            "rho_330_pow4_float": sigma_330_f,
            "q_lov_rhs_330_float": q_lov_rhs_330_f,
            "lower_clique_rlt_theta": lower_rlt_theta,
            "lower_clique_rlt_330": lower_rlt_330,
        },
        "bruteforce_2401_random_invariant_max_errs": rand_inv_errs,
        "h384_equivariance_check": h_equiv_checks,
        "staged_d4_M108_check": {k: v for k, v in m108_res.items() if k != "z_orbit_values"},
        "c5_d4_control": c5_res,
        "lp_diagnostics": {
            name: {k: v for k, v in val.items() if k != "a_opt"}
            for name, val in lp_grid.items()
        },
        "saturated_witnesses_z0_eq_1": {
            name: val["a_opt"]
            for name, val in lp_grid.items()
            if val.get("highs_val") is not None and abs(val["highs_val"] - 1.0) < 1e-6
        },
        "all_checks_passed": True,
    }
    (SCRIPT_DIR / "output.json").write_text(json.dumps(output, indent=2) + "\n")

    print("=== r2_p3_w04: Exact d=4 Orbit-Basis P_4(rho) Verification ===")
    print(f"Elapsed: {elapsed:.2f}s | Orbits: {O} vertex, {OC} clique, {len(b0_idx)} B0\\0 ({int(sizes[b0_idx].sum())} freqs), {len(edge_idx)} edge ({int(sizes[edge_idx].sum())} verts)")
    print(f"Exact Q(s) ranks: B0={rank_b0}, sum+B0={rank_sum_b0}, sum+B0+edge={rank_sum_b0_edge}")
    print(f"Exact Q(s) ortho 1 & 2: PASS | max|P_exact - P_float| = {p_exact_vs_float_err:.2e}")
    lin_max_err = max(rand_inv_errs[k] for k in ("sum", "hat", "b0_max", "y", "clq", "y_vs_clq_sorted", "edge", "fft_imag", "conv_fft"))
    print(f"Brute-force 2401 random H-inv: max lin/FFT/y/clq/edge err = {lin_max_err:.2e}, q_lov_lin_rel = {rand_inv_errs['q_lov_lin_rel']:.2e}, q_lov_quad_rel = {rand_inv_errs['q_lov_quad_rel']:.2e}")
    print(f"Exact K_Lov^4 vertex-cap identity in Q(s): PASS | (3.30/vartheta)^4 = {exact_ratio_330:.12f}")
    print(f"Explicit |H|=384 averaging error: {h_avg_err:.2e}")
    print(f"Staged d=4 M=108: conflicts={m108_res['conflicts']}, z0={m108_res['z0_orbit']:.12f}, edge={m108_res['max_edge_orbit']:.2e}, max_y={m108_res['max_y_orbit']:.6f}, Q_Lov_eq_err={m108_res['q_lov_exact_equality_err']:.2e}")
    print(f"C_5^4 control (sum=25): code z0={c5_res['code_z0']:.12f}, LP={c5_res['lp_b0_psd_edge_highs_val']:.12f}")
    print("LP diagnostics (max x0 / z0, HiGHS vs CLARABEL):")
    for name, val in lp_grid.items():
        hv = val["highs_val"]
        cv = val["clarabel_val"]
        df = val["solver_diff"]
        chk = val.get("highs_check", {})
        print(
            f"  {name:22s}  HiGHS={hv:.10f}  CLARABEL={cv:.10f}  diff={df:.2e}  "
            f"b0_bf={chk.get('b0_abs_max_bf', -1):.2e}  max_y_bf={chk.get('max_y_bf', -1):.6f}  "
            f"edge_bf={chk.get('max_edge_abs_bf', -1):.2e}"
        )


if __name__ == "__main__":
    main()
