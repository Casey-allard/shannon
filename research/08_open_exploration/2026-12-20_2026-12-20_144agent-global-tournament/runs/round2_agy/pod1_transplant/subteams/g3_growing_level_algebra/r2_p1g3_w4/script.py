#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p1g3_w4: Growing-degree polynomial-method duals on P_d(rho).

Tests symmetric multivariate polynomial duals of degree growing linearly with d
(exact Z[rho]-aware Krawtchouk / Hahn / Chebyshev combinations on the Lee
association scheme of Z_7^d) coupled with physical-space nonnegativity x >= 0,
exact B_0 = 0 (or Lovasz quadratic inequality for rho < vartheta), PSD
autocorrelation, 2^d-clique RLT, joint (x, y, g, h) nonnegativity (incl.
C x C / r_gg >= 0, r_yy <= 2^d, r_hh >= 0, r_gh >= 0), and 1D/2D/3D subcube
alpha cuts (3, 10, 33).

Evaluates d = 1..7 (plus d = 8, 9 clique-slack scaling) and C_5 @ sqrt(5).
"""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

RHO_FLOAT = 2.0 * math.cos(math.pi / 7.0)
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA5 = math.sqrt(5.0)


# ---------------------------------------------------------------------------
# Exact arithmetic in Z[rho] / Q(rho), rho = 2 cos(pi/7), rho^3-rho^2-2rho+1=0
# ---------------------------------------------------------------------------
QElem = tuple[Fraction, Fraction, Fraction]
ZERO_Q: QElem = (Fraction(0), Fraction(0), Fraction(0))
ONE_Q: QElem = (Fraction(1), Fraction(0), Fraction(0))
RHO_Q: QElem = (Fraction(0), Fraction(1), Fraction(0))


def q_add(x: QElem, y: QElem) -> QElem:
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])


def q_sub(x: QElem, y: QElem) -> QElem:
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2])


def q_mul(x: QElem, y: QElem) -> QElem:
    # rho^3 = -1 + 2*rho + rho^2
    # rho^4 = -1 + rho + 3*rho^2
    a0, a1, a2 = x
    b0, b1, b2 = y
    c0 = a0 * b0
    c1 = a0 * b1 + a1 * b0
    c2 = a0 * b2 + a1 * b1 + a2 * b0
    c3 = a1 * b2 + a2 * b1
    c4 = a2 * b2
    return (c0 - c3 - c4, c1 + 2 * c3 + c4, c2 + c3 + 3 * c4)


def q_pow(x: QElem, n: int) -> QElem:
    res = ONE_Q
    base = x
    while n > 0:
        if n & 1:
            res = q_mul(res, base)
        base = q_mul(base, base)
        n >>= 1
    return res


def q_scale(x: QElem, s: int | Fraction) -> QElem:
    sf = Fraction(s)
    return (x[0] * sf, x[1] * sf, x[2] * sf)


def q_float(x: QElem) -> float:
    return float(x[0]) + float(x[1]) * RHO_FLOAT + float(x[2]) * (RHO_FLOAT ** 2)


def q_str(x: QElem) -> str:
    return f"({x[0]}) + ({x[1]})*rho + ({x[2]})*rho^2"


def verify_exact_zrho_identities() -> dict:
    # Minimal polynomial check
    min_poly = q_add(
        q_sub(q_sub(q_pow(RHO_Q, 3), q_pow(RHO_Q, 2)), q_scale(RHO_Q, 2)),
        ONE_Q,
    )
    assert min_poly == ZERO_Q

    # 2 cos(2 pi j / 7) in Z[rho] for j = 0, 1, 2, 3
    twocos: list[QElem] = [
        (Fraction(2), Fraction(0), Fraction(0)),
        (Fraction(-2), Fraction(0), Fraction(1)),
        (Fraction(1), Fraction(1), Fraction(-1)),
        (Fraction(0), Fraction(-1), Fraction(0)),
    ]
    twocos_max_err = max(
        abs(q_float(twocos[j]) - 2.0 * math.cos(2.0 * math.pi * j / 7.0))
        for j in range(4)
    )
    assert twocos_max_err < 1e-14

    theta7_q: QElem = (Fraction(-1), Fraction(6), Fraction(-2))
    thetabar7_q: QElem = (Fraction(5), Fraction(2), Fraction(-2))
    elov_q: QElem = (Fraction(2), Fraction(1), Fraction(-1))
    assert q_mul(theta7_q, thetabar7_q) == (Fraction(7), Fraction(0), Fraction(0))
    assert q_mul(elov_q, RHO_Q) == ONE_Q

    # 1D Lovasz primal matrix row X_th = (1, 0, rho - 1, 2*rho - rho^2)
    x_th: list[QElem] = [
        ONE_Q,
        ZERO_Q,
        (Fraction(-1), Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(2), Fraction(-1)),
    ]
    assert q_add(x_th[0], q_scale(q_add(x_th[2], x_th[3]), 2)) == theta7_q

    eigs: list[dict] = []
    for j in range(4):
        idx2 = (2 * j) % 7
        idx2 = min(idx2, 7 - idx2)
        idx3 = (3 * j) % 7
        idx3 = min(idx3, 7 - idx3)
        ev = q_add(ONE_Q, q_add(q_mul(x_th[2], twocos[idx2]), q_mul(x_th[3], twocos[idx3])))
        eigs.append({"chi": j, "exact": q_str(ev), "float": round(q_float(ev), 15)})
    assert eigs[1]["exact"] == q_str(ZERO_Q)
    assert eigs[2]["exact"] == q_str(ZERO_Q)

    # Exact d=1 clique sum b_2(X_th) = x2 + x3 = -1 + 3*rho - rho^2 > 1
    b2 = q_add(x_th[2], x_th[3])
    b2_excess = q_sub(b2, ONE_Q)
    w_k = [q_add((Fraction(2), Fraction(0), Fraction(0)), twocos[j]) for j in range(4)]

    # Build exact Z[rho] d=1 Lee character table P[u, t] and verify
    # (1/7) sum_u N_u P[u, t] P[u, t'] / N_t == delta_{t, t'}
    mult = [1, 2, 2, 2]
    p1 = []
    for j in range(4):
        row = []
        for a in range(4):
            ja = (j * a) % 7
            ja = min(ja, 7 - ja)
            val = q_scale(twocos[ja], Fraction(mult[a], 2))
            row.append(val)
        p1.append(row)
    for t in range(4):
        for tp in range(4):
            acc = ZERO_Q
            for u in range(4):
                acc = q_add(acc, q_scale(q_mul(p1[u][t], p1[u][tp]), Fraction(mult[u], mult[t])))
            expected = (Fraction(7), Fraction(0), Fraction(0)) if t == tp else ZERO_Q
            assert acc == expected, f"Z[rho] orthogonality failed at ({t},{tp}): {acc}"

    return {
        "minimal_poly_zero": True,
        "theta7_exact": q_str(theta7_q),
        "theta7_float": q_float(theta7_q),
        "thetabar7_exact": q_str(thetabar7_q),
        "e_lov_exact": q_str(elov_q),
        "theta_times_thetabar_equals_7": True,
        "e_lov_times_rho_equals_1": True,
        "twocos_max_float_err": twocos_max_err,
        "w_K_exact": [q_str(x) for x in w_k],
        "x_th_1d_exact": [q_str(x) for x in x_th],
        "x_th_1d_eigs": eigs,
        "x_th_1d_b2_exact": q_str(b2),
        "x_th_1d_b2_float": q_float(b2),
        "x_th_1d_b2_excess_exact": q_str(b2_excess),
        "x_th_1d_b2_excess_float": q_float(b2_excess),
        "d1_p_matrix_zrho_orthogonal": True,
    }


# ---------------------------------------------------------------------------
# Lee association scheme of Z_q^d under D_{2q}^d rtimes S_d
# ---------------------------------------------------------------------------
def compositions(d: int, k: int):
    if k == 1:
        yield (d,)
        return
    for i in range(d, -1, -1):
        for rest in compositions(d - i, k - 1):
            yield (i,) + rest


def orbit_sizes(comps: list[tuple[int, ...]]) -> np.ndarray:
    sizes = []
    for t in comps:
        d = sum(t)
        s = math.factorial(d)
        for c in t:
            s //= math.factorial(c)
        sizes.append(s * (1 << sum(t[1:])))
    return np.array(sizes, dtype=np.float64)


def build_lee_scheme(d: int, q: int = 7):
    k = (q + 1) // 2
    comps = list(compositions(d, k))
    idx = {t: i for i, t in enumerate(comps)}
    n_orb = len(comps)
    sizes = orbit_sizes(comps)

    # Generate 1D factors for Z[rho] (q=7) or float (q=5) character sums
    factors = [
        np.array([(1.0 if a == 0 else 2.0) * math.cos(2.0 * math.pi * j * a / q) for a in range(k)])
        for j in range(k)
    ]
    fac_pow: list[list[dict[tuple[int, ...], float]]] = [[{} for _ in range(d + 1)] for _ in range(k)]
    for j in range(k):
        fac_pow[j][0] = {(0,) * k: 1.0}
        for p in range(1, d + 1):
            nxt: dict[tuple[int, ...], float] = {}
            for key, val in fac_pow[j][p - 1].items():
                for a in range(k):
                    nk = list(key)
                    nk[a] += 1
                    nt = tuple(nk)
                    nxt[nt] = nxt.get(nt, 0.0) + val * factors[j][a]
            fac_pow[j][p] = nxt

    P = np.zeros((n_orb, n_orb), dtype=np.float64)
    for ui, u in enumerate(comps):
        cur: dict[tuple[int, ...], float] = {(0,) * k: 1.0}
        for j in range(k):
            if u[j] == 0:
                continue
            fp = fac_pow[j][u[j]]
            nxt = {}
            for k1, v1 in cur.items():
                for k2, v2 in fp.items():
                    nk = tuple(k1[a] + k2[a] for a in range(k))
                    nxt[nk] = nxt.get(nk, 0.0) + v1 * v2
            cur = nxt
        for t, val in cur.items():
            P[ui, idx[t]] = val

    # Exact orthogonality verification
    orth = (P.T * sizes[None, :]) @ (P / sizes[None, :]) / (q ** d)
    orth_err = float(np.max(np.abs(orth - np.eye(n_orb))))
    assert orth_err < 1e-9, f"Lee-scheme orthogonality err={orth_err}"

    def lee(x: int) -> int:
        x %= q
        return min(x, q - x)

    trans = [(lee(a), lee(a + 1)) for a in range(k)]
    B = np.zeros((n_orb, n_orb), dtype=np.float64)
    for wi, w in enumerate(comps):
        cur = {(0,) * k: 1.0}
        for a in range(k):
            p0, p1 = trans[a]
            for _ in range(w[a]):
                nxt = {}
                for key, val in cur.items():
                    nk0 = list(key)
                    nk0[p0] += 1
                    nt0 = tuple(nk0)
                    nxt[nt0] = nxt.get(nt0, 0.0) + val
                    nk1 = list(key)
                    nk1[p1] += 1
                    nt1 = tuple(nk1)
                    nxt[nt1] = nxt.get(nt1, 0.0) + val
                cur = nxt
        for t, val in cur.items():
            B[wi, idx[t]] = val

    w_K = np.array(
        [math.prod((4.0 * math.cos(math.pi * j / q) ** 2) ** u[j] for j in range(k)) for u in comps],
        dtype=np.float64,
    )
    zero_u = idx[(d,) + (0,) * (k - 1)]
    nonz = np.arange(n_orb) != zero_u
    C_gg = ((P[nonz, :].T * (sizes[nonz] * w_K[nonz])[None, :]) @ P[nonz, :]) / sizes[:, None] / (q ** d)
    return comps, idx, sizes, P, B, w_K, C_gg, orth_err


def build_subcube_constraints(d: int, comps: list[tuple[int, ...]], idx: dict[tuple[int, ...], int]):
    alpha_sub = {1: 3.0, 2: 10.0, 3: 33.0}
    n = len(comps)
    rows = []
    rhs = []
    for k_sub in (1, 2, 3):
        if k_sub >= d:
            continue
        rem = d - k_sub
        for w_rem in compositions(rem, 4):
            row = np.zeros(n, dtype=np.float64)
            for t_sub in compositions(k_sub, 4):
                ms = math.factorial(k_sub)
                for c in t_sub:
                    ms //= math.factorial(c)
                ms *= 1 << sum(t_sub[1:])
                t_full = tuple(w_rem[a] + t_sub[a] for a in range(4))
                row[idx[t_full]] += ms
            rows.append(row)
            rhs.append(alpha_sub[k_sub])
    return np.array(rows, dtype=np.float64) if rows else np.zeros((0, n)), np.array(rhs, dtype=np.float64)


def verify_zrho_scheme_matrix(d: int) -> float:
    """Spot-check exact Z[rho] evaluation of P[u, t] against float64 for small d."""
    twocos: list[QElem] = [
        (Fraction(2), Fraction(0), Fraction(0)),
        (Fraction(-2), Fraction(0), Fraction(1)),
        (Fraction(1), Fraction(1), Fraction(-1)),
        (Fraction(0), Fraction(-1), Fraction(0)),
    ]
    mult = [1, 2, 2, 2]
    comps, idx, _, P, _, _, _, _ = build_lee_scheme(d, 7)
    # Build exact 1D factors for j=0..3
    factors_q: list[list[QElem]] = []
    for j in range(4):
        row = []
        for a in range(4):
            ja = (j * a) % 7
            ja = min(ja, 7 - ja)
            row.append(q_scale(twocos[ja], Fraction(mult[a], 2)))
        factors_q.append(row)
    fac_pow_q: list[list[dict[tuple[int, ...], QElem]]] = [[{} for _ in range(d + 1)] for _ in range(4)]
    for j in range(4):
        fac_pow_q[j][0] = {(0, 0, 0, 0): ONE_Q}
        for p in range(1, d + 1):
            nxt: dict[tuple[int, ...], QElem] = {}
            for key, val in fac_pow_q[j][p - 1].items():
                for a in range(4):
                    nk = list(key)
                    nk[a] += 1
                    nt = tuple(nk)
                    nxt[nt] = q_add(nxt.get(nt, ZERO_Q), q_mul(val, factors_q[j][a]))
            fac_pow_q[j][p] = nxt
    max_err = 0.0
    for ui, u in enumerate(comps):
        cur: dict[tuple[int, ...], QElem] = {(0, 0, 0, 0): ONE_Q}
        for j in range(4):
            if u[j] == 0:
                continue
            fp = fac_pow_q[j][u[j]]
            nxt = {}
            for k1, v1 in cur.items():
                for k2, v2 in fp.items():
                    nk = tuple(k1[a] + k2[a] for a in range(4))
                    nxt[nk] = q_add(nxt.get(nk, ZERO_Q), q_mul(v1, v2))
            cur = nxt
        for t, val in cur.items():
            err = abs(q_float(val) - P[ui, idx[t]])
            if err > max_err:
                max_err = err
    return max_err


def solve_alpha_families(d: int) -> dict:
    comps, idx, sizes, P, B, _, _, orth_err = build_lee_scheme(d, 7)
    n = len(comps)
    zero_t = idx[(d, 0, 0, 0)]
    A_eq = [np.eye(1, n, zero_t)[0]]
    b_eq = [1.0]
    for ti, t in enumerate(comps):
        if ti != zero_t and t[2] == 0 and t[3] == 0:
            row = np.zeros(n)
            row[ti] = 1.0
            A_eq.append(row)
            b_eq.append(0.0)
    A_eq_arr = np.array(A_eq)
    b_eq_arr = np.array(b_eq)

    # Univariate Hamming Krawtchouk PSD rows
    A_ub_h = []
    for m in range(1, d + 1):
        mask = [ui for ui, u in enumerate(comps) if sum(u[1:]) == m]
        A_ub_h.append(-np.sum(sizes[mask, None] * P[mask, :], axis=0))
    A_ub_h_arr = np.array(A_ub_h)

    # Univariate Lee-weight Chebyshev PSD rows
    A_ub_l = []
    for m in range(1, 3 * d + 1):
        mask = [ui for ui, u in enumerate(comps) if sum(j * u[j] for j in range(1, 4)) == m]
        if mask:
            A_ub_l.append(-np.sum(sizes[mask, None] * P[mask, :], axis=0))
    A_ub_l_arr = np.array(A_ub_l)

    def _run(A_ub, b_ub):
        res = linprog(-sizes, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq_arr, b_eq=b_eq_arr,
                      bounds=[(0, 1)] * n, method="highs")
        assert res.success, res.message
        return float(-res.fun)

    ham = _run(A_ub_h_arr, np.zeros(len(A_ub_h_arr)))
    lee = _run(A_ub_l_arr, np.zeros(len(A_ub_l_arr)))
    ham_cl = _run(np.vstack([A_ub_h_arr, B]), np.concatenate([np.zeros(len(A_ub_h_arr)), np.ones(n)]))
    full = _run(-P, np.zeros(n))
    full_cl = _run(np.vstack([-P, B]), np.concatenate([np.zeros(n), np.ones(n)]))

    return {
        "d": d,
        "n_orbits": n,
        "orth_err": orth_err,
        "theta_d": THETA7 ** d,
        "hamming_krawtchouk": ham,
        "hamming_rate": ham ** (1.0 / d),
        "lee_chebyshev": lee,
        "lee_rate": lee ** (1.0 / d),
        "hamming_plus_cliques": ham_cl,
        "hamming_plus_cliques_rate": ham_cl ** (1.0 / d),
        "full_delsarte": full,
        "full_delsarte_plus_cliques": full_cl,
        "full_plus_cliques_rate": full_cl ** (1.0 / d),
    }


def solve_phi_degree_family(d: int, q: int, rho_val: float, basis_type: str, max_deg: int) -> float:
    comps, idx, sizes, P, B, _, C_gg, _ = build_lee_scheme(d, q)
    n = len(comps)
    k = (q + 1) // 2
    zero_t = idx[(d,) + (0,) * (k - 1)]
    N = q ** d
    sigma = rho_val ** d
    rhs_gg = (N - (2 ** d) * sigma) ** 2 / (N * sigma)
    rhs_gg0 = (2 ** d) * (N - (2 ** d) * sigma) / N
    A_eq = [sizes.copy()]
    b_eq = [sigma]
    A_ub = [B, -C_gg, C_gg[zero_t : zero_t + 1]]
    b_ub = [np.ones(n), np.full(n, rhs_gg), np.array([rhs_gg0])]
    if basis_type == "full_hamming":
        for ui, u in enumerate(comps):
            if ui != zero_t and sum(u[1:]) <= max_deg:
                if u[k - 1] == 0:
                    A_eq.append(P[ui].copy())
                    b_eq.append(0.0)
                else:
                    A_ub.append(-P[ui : ui + 1])
                    b_ub.append(np.array([0.0]))
    elif basis_type == "full_lee":
        for ui, u in enumerate(comps):
            wl = sum(j * u[j] for j in range(1, k))
            if ui != zero_t and wl <= max_deg:
                if u[k - 1] == 0:
                    A_eq.append(P[ui].copy())
                    b_eq.append(0.0)
                else:
                    A_ub.append(-P[ui : ui + 1])
                    b_ub.append(np.array([0.0]))
    elif basis_type == "univariate_krawtchouk":
        for m in range(1, max_deg + 1):
            mask = [ui for ui, u in enumerate(comps) if sum(u[1:]) == m]
            if mask:
                row = np.sum(sizes[mask, None] * P[mask, :], axis=0)
                A_ub.append(-row[None, :])
                b_ub.append(np.array([0.0]))
        for ui, u in enumerate(comps):
            if ui != zero_t and u[k - 1] == 0:
                A_eq.append(P[ui].copy())
                b_eq.append(0.0)
    elif basis_type == "univariate_lee":
        for m in range(1, max_deg + 1):
            mask = [ui for ui, u in enumerate(comps) if sum(j * u[j] for j in range(1, k)) == m]
            if mask:
                row = np.sum(sizes[mask, None] * P[mask, :], axis=0)
                A_ub.append(-row[None, :])
                b_ub.append(np.array([0.0]))
        for ui, u in enumerate(comps):
            if ui != zero_t and u[k - 1] == 0:
                A_eq.append(P[ui].copy())
                b_eq.append(0.0)
    c_obj = np.zeros(n)
    c_obj[zero_t] = -1.0
    res = linprog(c_obj, A_ub=np.vstack(A_ub), b_ub=np.concatenate(b_ub),
                  A_eq=np.array(A_eq), b_eq=np.array(b_eq), bounds=[(0, 1)] * n, method="highs")
    assert res.success, res.message
    return float(-res.fun)


def solve_phi_pd_slice(d: int, rho_val: float) -> dict:
    comps, idx, sizes, P, B, _, C_gg, _ = build_lee_scheme(d, 7)
    n = len(comps)
    zero_t = idx[(d, 0, 0, 0)]
    N = 7 ** d
    sigma = rho_val ** d
    rhs_gg = (N - (2 ** d) * sigma) ** 2 / (N * sigma)
    rhs_gg0 = (2 ** d) * (N - (2 ** d) * sigma) / N
    e_lov = 1.0 / RHO_FLOAT
    A_eq = [sizes.copy()]
    b_eq = [sigma]
    A_ub = [-P, B, -C_gg, C_gg[zero_t : zero_t + 1]]
    b_ub = [np.zeros(n), np.ones(n), np.full(n, rhs_gg), np.array([rhs_gg0])]
    if abs(rho_val - THETA7) < 1e-12:
        for ui, u in enumerate(comps):
            if ui != zero_t and u[3] == 0:
                A_eq.append(P[ui].copy())
                b_eq.append(0.0)
    else:
        row = np.zeros(n)
        for ui, u in enumerate(comps):
            if ui != zero_t and u[3] == 0:
                kl = math.prod((1.0 + 2.0 * e_lov * math.cos(2.0 * math.pi * j / 7.0)) ** u[j] for j in range(4))
                row += sizes[ui] * kl * P[ui]
        A_ub.append(row[None, :] / N)
        b_ub.append(np.array([1.0 - sigma / (THETA7 ** d)]))

    A_ub_arr = np.vstack(A_ub)
    b_ub_arr = np.concatenate(b_ub)
    A_eq_arr = np.array(A_eq)
    b_eq_arr = np.array(b_eq)

    c_phi = np.zeros(n)
    c_phi[zero_t] = -1.0
    r_phi = linprog(c_phi, A_ub=A_ub_arr, b_ub=b_ub_arr, A_eq=A_eq_arr, b_eq=b_eq_arr,
                    bounds=[(0, 1)] * n, method="highs")
    assert r_phi.success

    c_edge = np.zeros(n)
    for ti, t in enumerate(comps):
        if ti != zero_t and t[2] == 0 and t[3] == 0:
            c_edge[ti] = sizes[ti] / (2.0 ** d)
    r_edge = linprog(c_edge, A_ub=A_ub_arr, b_ub=b_ub_arr, A_eq=A_eq_arr, b_eq=b_eq_arr,
                     bounds=[(0, 1)] * n, method="highs")
    assert r_edge.success

    c_psi = -c_edge.copy()
    c_psi[zero_t] = -1.0
    r_psi = linprog(c_psi, A_ub=A_ub_arr, b_ub=b_ub_arr, A_eq=A_eq_arr, b_eq=b_eq_arr,
                    bounds=[(0, 1)] * n, method="highs")
    assert r_psi.success

    return {
        "d": d,
        "rho": rho_val,
        "max_phi": float(-r_phi.fun),
        "min_e_edge": float(r_edge.fun),
        "max_psi": float(-r_psi.fun),
    }


def solve_joint_xygh_subcube(d: int) -> dict:
    comps, idx, sizes, P, B, _, C_gg, _ = build_lee_scheme(d, 7)
    n = len(comps)
    zero_t = idx[(d, 0, 0, 0)]
    N = 7 ** d
    sigma = THETA7 ** d
    rhs_gg = (N - (2 ** d) * sigma) ** 2 / (N * sigma)
    c_yy = (4 ** d) * sigma / N

    sub_rows, sub_rhs = build_subcube_constraints(d, comps, idx)
    A_eq = [sizes.copy(), np.eye(1, n, zero_t)[0]]
    b_eq = [sigma, 1.0]
    for ti, t in enumerate(comps):
        if ti != zero_t and t[2] == 0 and t[3] == 0:
            row = np.zeros(n)
            row[ti] = 1.0
            A_eq.append(row)
            b_eq.append(0.0)
    for ui, u in enumerate(comps):
        if ui != zero_t and u[3] == 0:
            A_eq.append(P[ui].copy())
            b_eq.append(0.0)

    A_ub = [
        -P,
        B,
        -C_gg,
        C_gg,
        -(C_gg - 2.0 * B + np.eye(n)),
        C_gg - B,
    ]
    b_ub = [
        np.zeros(n),
        np.ones(n),
        np.full(n, rhs_gg),
        np.full(n, 2.0 ** d - c_yy),
        np.full(n, c_yy),
        np.full(n, (2.0 ** d - 1.0) - c_yy),
    ]
    if len(sub_rows) > 0:
        A_ub.append(sub_rows)
        b_ub.append(sub_rhs)

    A_ub_arr = np.vstack(A_ub)
    b_ub_arr = np.concatenate(b_ub)
    A_eq_arr = np.array(A_eq)
    b_eq_arr = np.array(b_eq)

    # First check pure feasibility (with r_0=1, r_edge=0, B_0=0, all (x,y,g,h), subcubes 1..3)
    res_feas = linprog(np.zeros(n), A_ub=A_ub_arr, b_ub=b_ub_arr, A_eq=A_eq_arr, b_eq=b_eq_arr,
                       bounds=[(0, 1)] * n, method="highs")
    if not res_feas.success:
        return {"d": d, "feasible_at_theta_d": False, "status": res_feas.message}

    # Minimize max_{w != 0} b_w(r) to measure strict clique-slack interiority
    nonz_w = [wi for wi in range(n) if wi != zero_t]
    c_min = np.zeros(n + 1)
    c_min[-1] = 1.0
    A_ub_min = np.vstack([
        np.hstack([-P, np.zeros((n, 1))]),
        np.hstack([B[nonz_w], -np.ones((len(nonz_w), 1))]),
        np.hstack([-C_gg, np.zeros((n, 1))]),
    ])
    b_ub_min = np.concatenate([np.zeros(n + len(nonz_w)), np.full(n, rhs_gg)])
    A_eq_min = np.hstack([A_eq_arr, np.zeros((len(A_eq_arr), 1))])
    res_min = linprog(c_min, A_ub=A_ub_min, b_ub=b_ub_min, A_eq=A_eq_min, b_eq=b_eq_arr,
                      bounds=[(0, 1)] * n + [(0, None)], method="highs")
    assert res_min.success
    r = res_feas.x
    r_min = res_min.x[:n]
    hat_r_min = P @ r_min
    r_yy = c_yy + C_gg @ r
    r_hh = r_yy - 2.0 * (B @ r) + r
    r_gh = (2.0 ** d - 1.0) - r_yy + (B @ r)
    r_gg0 = rhs_gg + float(C_gg[zero_t] @ r)
    exp_rgg0 = (N - (2 ** d) * sigma) / sigma
    eq_res = float(np.max(np.abs(A_eq_arr @ r - b_eq_arr)))
    sub_slack = float(np.min(sub_rhs - sub_rows @ r)) if len(sub_rows) > 0 else None
    active_u = int(np.sum(hat_r_min[np.arange(n) != zero_t] > 1e-6))
    return {
        "d": d,
        "n_orbits": n,
        "feasible_at_theta_d": True,
        "max_eq_residual": eq_res,
        "min_r": float(np.min(r)),
        "min_hat_r": float(np.min(P @ r)),
        "max_bw_feas": float(np.max(B @ r)),
        "r_gg0_err": abs(r_gg0 - exp_rgg0),
        "min_r_gg_feas": float(np.min(rhs_gg + C_gg @ r)),
        "max_r_yy_feas": float(np.max(r_yy)),
        "min_r_hh_feas": float(np.min(r_hh)),
        "min_r_gh_feas": float(np.min(r_gh)),
        "min_subcube_slack": sub_slack,
        "min_max_bw_nonz": float(res_min.fun),
        "two_theta_over_7_pow_d": (2.0 * THETA7 / 7.0) ** d,
        "ratio_to_two_theta_over_7": float(res_min.fun) / ((2.0 * THETA7 / 7.0) ** d),
        "min_r_gg_at_slack_opt": float(np.min(rhs_gg + C_gg @ r_min)),
        "active_fourier_modes_nonz": active_u,
    }


def main() -> int:
    t0 = time.monotonic()
    zrho = verify_exact_zrho_identities()
    zrho_scheme_errs = {f"d{d}": verify_zrho_scheme_matrix(d) for d in (1, 2, 3, 4)}
    assert all(v < 1e-10 for v in zrho_scheme_errs.values())

    # 1D X_th clique violations across d=1..7
    x_th_1d = np.array([1.0, 0.0, RHO_FLOAT - 1.0, -RHO_FLOAT ** 2 + 2.0 * RHO_FLOAT])
    x_th_violations = []
    for d in range(1, 8):
        comps, idx, sizes, P, B, _, C_gg, _ = build_lee_scheme(d, 7)
        r_th = np.array([math.prod(x_th_1d[a] ** t[a] for a in range(4)) for t in comps])
        sigma = THETA7 ** d
        N = 7 ** d
        rhs_gg = (N - (2 ** d) * sigma) ** 2 / (N * sigma)
        x_th_violations.append({
            "d": d,
            "max_bw": float(np.max(B @ r_th)),
            "expected_b2_pow_d": float((x_th_1d[2] + x_th_1d[3]) ** d),
            "min_r_gg": float(np.min(rhs_gg + C_gg @ r_th)),
        })

    alpha_sweep = [solve_alpha_families(d) for d in range(1, 8)]

    degree_sweeps = {}
    for d in (1, 2, 3, 4):
        degree_sweeps[f"d{d}"] = {
            "full_hamming": {str(deg): solve_phi_degree_family(d, 7, THETA7, "full_hamming", deg) for deg in range(1, d + 1)},
            "full_lee": {str(deg): solve_phi_degree_family(d, 7, THETA7, "full_lee", deg) for deg in sorted(set([1, 2, 3, d, 2 * d, 3 * d])) if deg <= 3 * d},
            "univariate_krawtchouk": {str(deg): solve_phi_degree_family(d, 7, THETA7, "univariate_krawtchouk", deg) for deg in range(1, d + 1)},
            "univariate_lee": {str(deg): solve_phi_degree_family(d, 7, THETA7, "univariate_lee", deg) for deg in sorted(set([1, 3, d, 2 * d, 3 * d])) if deg <= 3 * d},
        }

    phi_slices = {}
    for label, rho_val in (("theta7", THETA7), ("3.30", 3.30), ("3.26", 3.26)):
        phi_slices[label] = [solve_phi_pd_slice(d, rho_val) for d in range(1, 8)]

    joint_xygh_subcube = [solve_joint_xygh_subcube(d) for d in range(1, 8)]

    # Extended clique-slack scaling at d=8, 9 (without full subcube enumeration for speed)
    extended_slack = []
    for d in (8, 9):
        comps, idx, sizes, P, B, _, C_gg, _ = build_lee_scheme(d, 7)
        n = len(comps)
        zero_t = idx[(d, 0, 0, 0)]
        sigma = THETA7 ** d
        N = 7 ** d
        rhs_gg = (N - (2 ** d) * sigma) ** 2 / (N * sigma)
        A_eq = [sizes.copy(), np.eye(1, n, zero_t)[0]]
        b_eq = [sigma, 1.0]
        for ti, t in enumerate(comps):
            if ti != zero_t and t[2] == 0 and t[3] == 0:
                row = np.zeros(n)
                row[ti] = 1.0
                A_eq.append(row)
                b_eq.append(0.0)
        for ui, u in enumerate(comps):
            if ui != zero_t and u[3] == 0:
                A_eq.append(P[ui].copy())
                b_eq.append(0.0)
        nonz_w = [wi for wi in range(n) if wi != zero_t]
        c_min = np.zeros(n + 1)
        c_min[-1] = 1.0
        A_ub_min = np.vstack([
            np.hstack([-P, np.zeros((n, 1))]),
            np.hstack([B[nonz_w], -np.ones((len(nonz_w), 1))]),
            np.hstack([-C_gg, np.zeros((n, 1))]),
        ])
        b_ub_min = np.concatenate([np.zeros(n + len(nonz_w)), np.full(n, rhs_gg)])
        A_eq_min = np.hstack([np.array(A_eq), np.zeros((len(A_eq), 1))])
        res_min = linprog(c_min, A_ub=A_ub_min, b_ub=b_ub_min, A_eq=A_eq_min, b_eq=np.array(b_eq),
                          bounds=[(0, 1)] * n + [(0, None)], method="highs")
        assert res_min.success
        r_min = res_min.x[:n]
        extended_slack.append({
            "d": d,
            "n_orbits": n,
            "min_max_bw_nonz": float(res_min.fun),
            "two_theta_over_7_pow_d": (2.0 * THETA7 / 7.0) ** d,
            "ratio_to_two_theta_over_7": float(res_min.fun) / ((2.0 * THETA7 / 7.0) ** d),
            "min_r_gg_at_slack_opt": float(np.min(rhs_gg + C_gg @ r_min)),
        })

    c5_control = [
        {"d": d, "phi_max": solve_phi_degree_family(d, 5, THETA5, "full_hamming", d)}
        for d in range(1, 6)
    ]

    result = {
        "agent": "r2_p1g3_w4",
        "pod": "pod1_transplant",
        "subteam": "g3_growing_level_algebra",
        "status": "killed",
        "is_candidate": False,
        "gate_passed": False,
        "runtime_seconds": round(time.monotonic() - t0, 3),
        "exact_zrho": zrho,
        "zrho_scheme_float_max_err": zrho_scheme_errs,
        "x_th_clique_violations": x_th_violations,
        "alpha_families_d1_to_d7": alpha_sweep,
        "degree_sweeps_phi_theta7": degree_sweeps,
        "phi_pd_slices": phi_slices,
        "joint_xygh_subcube_d1_to_d7": joint_xygh_subcube,
        "extended_clique_slack_d8_d9": extended_slack,
        "c5_sqrt5_control": c5_control,
    }

    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {result['runtime_seconds']:.2f}s")
    print("Key d=4..7 joint (x,y,g,h)+subcube feasibility & clique slack:")
    for row in joint_xygh_subcube:
        if row["feasible_at_theta_d"]:
            print(
                f"  d={row['d']}: FEAS eq_res={row['max_eq_residual']:.2e} "
                f"min_max_bw={row['min_max_bw_nonz']:.6f} "
                f"ratio={row['ratio_to_two_theta_over_7']:.4f} "
                f"min_r_gg={row['min_r_gg_at_slack_opt']:+.3e} "
                f"min_sub_slack={row['min_subcube_slack']:.4f} "
                f"active_u={row['active_fourier_modes_nonz']}"
            )
        else:
            print(f"  d={row['d']}: INFEASIBLE")
    for row in extended_slack:
        print(
            f"  d={row['d']}: FEAS min_max_bw={row['min_max_bw_nonz']:.6f} "
            f"ratio={row['ratio_to_two_theta_over_7']:.4f} "
            f"min_r_gg={row['min_r_gg_at_slack_opt']:+.3e}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
