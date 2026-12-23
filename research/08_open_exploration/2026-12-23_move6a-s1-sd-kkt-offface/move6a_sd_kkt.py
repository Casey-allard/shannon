#!/usr/bin/env python3
"""Move 6a: SD-KKT exact tensor-power off-face shadow-defect scaling on C_7^{2,3}, C_5^2, G_27.

Uses the EXACT tensor power W_s^{otimes n} = (I_q + s A_{C_q})^{otimes n} (and I_27 + s A_{G27}),
plus a 1-table diagnostic comparison against Chair A1's flat I + s A(C_7^2).
Strictly single-threaded, sequential, dense N <= 343, < 40 MB RAM.
"""

from __future__ import annotations

import itertools
import json
import math
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
ORBITS_PATH = REPO_ROOT / "search/upper/c7_cube_33_orbits.txt"
OUT_PATH = HERE / "move6a_results.json"

LN2 = math.log(2.0)
SLOPE_R = 2.0 * LN2
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = 5.0 / (1.0 + 2.0 * U1_C5)
U1_G27 = 0.20
VT_G27 = 9.0

MAIN_S_GRID = [0.60, 0.70, 0.80, 0.90, 0.95]
C7_S_GRID = [U1_C7, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95]
C5_S_GRID = [U1_C5, 0.60, 0.65, 0.70, 0.80, 0.90, 0.95]
G27_S_GRID = [0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95]


def build_W1(q: int, s: float) -> np.ndarray:
    W = np.eye(q, dtype=np.float64)
    for i in range(q):
        W[i, (i + 1) % q] = s
        W[i, (i - 1) % q] = s
    return W


def build_cycle_power_adj(q: int, n: int) -> np.ndarray:
    coords = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int64)
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    cdist = np.minimum(diff, q - diff)
    adj = np.all(cdist <= 1, axis=2)
    np.fill_diagonal(adj, False)
    return adj


def build_g27_adj() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27

    def inter(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"):
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=bool)
    for i in range(27):
        for j in range(27):
            if inter(verts[i], verts[j]):
                A[i, j] = True
    # Verify SRG(27, 10, 1, 5)
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A] == 1)
    non_adj = (~A) & (~np.eye(27, dtype=bool))
    assert np.all(A2[non_adj] == 5)
    return A


def matvec_Ws(p: np.ndarray, W1: np.ndarray, q: int, n: int) -> np.ndarray:
    arr = p.reshape((q,) * n)
    for ax in range(n):
        arr = np.tensordot(W1, arr, axes=([1], [ax]))
        arr = np.moveaxis(arr, 0, ax)
    return arr.reshape(-1)


def build_Ws_dense(W1: np.ndarray, n: int) -> np.ndarray:
    W = W1.copy()
    for _ in range(n - 1):
        W = np.kron(W, W1)
    return W


def verify_is(adj: np.ndarray, vs: list[int]) -> bool:
    if len(set(vs)) != len(vs):
        return False
    return int(adj[np.ix_(vs, vs)].sum()) == 0


def find_max_is_milp(adj: np.ndarray) -> list[int]:
    n = adj.shape[0]
    rows, cols = [], []
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j]:
                rows.extend([k, k])
                cols.extend([i, j])
                k += 1
    A = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(k, n))
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(A, -np.inf, np.ones(k)),
        options={"presolve": True},
    )
    assert res.status == 0, f"MILP failed: {res.status}"
    sol = np.flatnonzero(res.x > 0.5).tolist()
    assert verify_is(adj, sol)
    return sol


def load_all_i33_orbits(adj3: np.ndarray) -> list[tuple[int, list[int]]]:
    orbits = []
    with ORBITS_PATH.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            oid = int(parts[0])
            slices = [int(parts[3 + z], 16) for z in range(7)]
            vs = []
            for x in range(7):
                m = slices[x]
                for i in range(49):
                    if (m >> i) & 1:
                        vs.append(x * 49 + i)
            assert len(vs) == 33 and verify_is(adj3, vs), f"bad I33 orbit {oid}"
            orbits.append((oid, vs))
    assert len(orbits) == 1016
    return orbits


def outside_degree_stats(adj: np.ndarray, W_dict: dict[float, np.ndarray], vs: list[int]) -> dict:
    n_tot = adj.shape[0]
    mask = np.ones(n_tot, dtype=bool)
    mask[vs] = False
    out_idx = np.flatnonzero(mask)
    degs = adj[np.ix_(out_idx, vs)].sum(axis=1)
    vals, cnts = np.unique(degs, return_counts=True)
    hist = {str(int(v)): int(c) for v, c in zip(vals, cnts)}
    by_s = {}
    for s, W in W_dict.items():
        dw = W[np.ix_(out_idx, vs)].sum(axis=1)
        by_s[f"{s:.2f}"] = {
            "n_lt_1": int(np.sum(dw < 1.0 - 1e-12)),
            "n_eq_1": int(np.sum(np.abs(dw - 1.0) <= 1e-12)),
            "min_ds": float(np.min(dw)),
        }
    return {
        "deg_hist": hist,
        "n_deg0": int(np.sum(degs == 0)),
        "n_deg1": int(np.sum(degs == 1)),
        "n_deg2": int(np.sum(degs == 2)),
        "by_s": by_s,
    }


def phi3_scalar(c: float) -> float:
    """Exact optimal lower envelope phi_3(c) matching Move 4."""
    c = max(0.0, min(1.0, c))
    if c <= 1e-15:
        return 0.0
    if c >= 1.0 - 1e-15:
        return 0.0
    # Move 3a/4 convention: exact convex minorant of H(p) s.t. sum p_j^2 = c over 3 outcomes
    # Wait: compute minimum binary/ternary entropy with collision c on 3 atoms!
    # For 3 outcomes (p1, p2, p3), the min-entropy at fixed c is attained at (a, b, b) or (a, b, 0):
    # Check both (a, 1-a, 0) for c in [0.5, 1] and (a, (1-a)/2, (1-a)/2) for c in [1/3, 1].
    if c >= 0.5:
        disc = max(0.0, 2.0 * c - 1.0)
        a = 0.5 * (1.0 + math.sqrt(disc))
        b = 1.0 - a
        vals = [a, b]
        return -sum(x * math.log(x) for x in vals if x > 1e-15)
    # c in [1/3, 0.5): 3 outcomes (a, b, b) with a >= b, a + 2b = 1, a^2 + 2b^2 = c
    # (1-2b)^2 + 2b^2 = c => 6b^2 - 4b + (1-c) = 0 => b = (4 - sqrt(16 - 24(1-c))) / 12
    disc = max(0.0, 24.0 * c - 8.0)
    b = (4.0 - math.sqrt(disc)) / 12.0
    a = 1.0 - 2.0 * b
    # Check convex boundary vs (a', b', 0) — for 3 outcomes at c < 0.5, (a, b, b) is exact!
    vals = [a, b, b]
    return -sum(x * math.log(x) for x in vals if x > 1e-15)


def solve_dnn_lb(W: np.ndarray) -> dict:
    n = W.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(W, X))), [X >> 0, X >= 0, cp.sum(X) == 1.0])
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        n_warn = len(ws)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"DNN status {prob.status}"
    Xv = 0.5 * (X.value + X.value.T)
    return {
        "m_dnn": float(prob.value),
        "X_min_eig": float(np.linalg.eigvalsh(Xv).min()),
        "X_min_entry": float(np.min(Xv)),
        "status": str(prob.status),
        "n_solver_warnings": n_warn,
    }


def active_set_kkt_polish(W: np.ndarray, p0: np.ndarray, tol: float = 1e-12) -> tuple[np.ndarray, float]:
    """Exact KKT linear-system polish on active support, pruning negatives & adding violated off-supp."""
    n = W.shape[0]
    p = np.maximum(0.0, p0.copy())
    p /= p.sum()
    for _ in range(40):
        S = np.flatnonzero(p > 1e-11)
        if len(S) == 0:
            break
        # Try solving W_{S,S} x = 1, normalize x / sum(x)
        Wss = W[np.ix_(S, S)]
        try:
            rhs = np.ones(len(S), dtype=np.float64)
            x = np.linalg.solve(Wss, rhs)
            if not np.all(np.isfinite(x)) or abs(x.sum()) < 1e-15:
                break
            x = x / x.sum()
        except np.linalg.LinAlgError:
            break
        if np.min(x) < -1e-12:
            # Move along line toward x until first coordinate hits zero
            pS = p[S]
            neg = x < -1e-12
            t_max = float(np.min(pS[neg] / (pS[neg] - x[neg])))
            t_max = max(0.0, min(1.0, t_max))
            p_new = np.zeros(n, dtype=np.float64)
            p_new[S] = np.maximum(0.0, pS + t_max * (x - pS))
            if p_new.sum() <= 0:
                break
            p_new /= p_new.sum()
            if float(p_new @ (W @ p_new)) <= float(p @ (W @ p)) + 1e-14:
                p = p_new
                continue
            break
        x = np.maximum(0.0, x)
        x /= x.sum()
        p_cand = np.zeros(n, dtype=np.float64)
        p_cand[S] = x
        val_old = float(p @ (W @ p))
        val_new = float(p_cand @ (W @ p_cand))
        if val_new > val_old + 1e-13:
            break
        p = p_cand
        Wp = W @ p
        j_min = int(np.argmin(Wp))
        gap = float(np.max(Wp[p > 1e-11]) - Wp[j_min])
        if gap < tol:
            return p, gap
        # If violated outside support, add j_min via exact pairwise FW step
        act = np.flatnonzero(p > 1e-11)
        i_max = int(act[np.argmax(Wp[act])])
        d = np.zeros(n, dtype=np.float64)
        d[j_min] = 1.0
        d[i_max] = -1.0
        Wd = W @ d
        denom = float(d @ Wd)
        numer = float(Wp @ d)
        if numer >= 0:
            return p, gap
        pmax = float(p[i_max])
        t = pmax if denom <= 1e-16 else min(pmax, max(0.0, -numer / denom))
        if t <= 1e-14:
            return p, gap
        p = np.maximum(0.0, p + t * d)
        p /= p.sum()
    Wp = W @ p
    act = p > 1e-10
    gap = float(np.max(Wp[act]) - np.min(Wp)) if np.any(act) else 1.0
    return p, gap


def pairwise_fw_polish(W: np.ndarray, p0: np.ndarray, max_iter: int = 3000, tol: float = 1e-11) -> tuple[np.ndarray, float]:
    n = W.shape[0]
    p = np.maximum(0.0, p0.copy())
    p /= p.sum()
    Wp = W @ p
    for _ in range(max_iter):
        act = p > 1e-12
        if not np.any(act):
            break
        i_min = int(np.argmin(Wp))
        Wp_act = np.where(act, Wp, -np.inf)
        i_max = int(np.argmax(Wp_act))
        gap = float(Wp[i_max] - Wp[i_min])
        if gap < tol:
            return p, gap
        # Exact step along e_{i_min} - e_{i_max}
        # Wd = W[:, i_min] - W[:, i_max], numer = Wp[i_min] - Wp[i_max] = -gap
        denom = float(W[i_min, i_min] + W[i_max, i_max] - 2.0 * W[i_min, i_max])
        pmax = float(p[i_max])
        if denom > 1e-16:
            t = min(pmax, gap / denom)
        else:
            t = pmax
        if t <= 1e-15:
            return p, gap
        p[i_min] += t
        p[i_max] -= t
        if p[i_max] < 1e-14:
            p[i_max] = 0.0
        Wp = Wp + t * (W[:, i_min] - W[:, i_max])
    Wp = W @ p
    act = p > 1e-10
    gap = float(np.max(Wp[act]) - np.min(Wp)) if np.any(act) else 1.0
    return p, gap


def check_second_order_face(W: np.ndarray, p: np.ndarray) -> tuple[bool, float]:
    S = np.flatnonzero(p > 1e-8)
    if len(S) <= 1:
        return True, 0.0
    Wss = W[np.ix_(S, S)]
    # Project onto 1_S^perp via orthonormal basis (Householder / QR)
    u = np.ones((len(S), 1), dtype=np.float64) / math.sqrt(len(S))
    Q_full, _ = np.linalg.qr(np.hstack([u, np.eye(len(S))]))
    # Pick last len(S)-1 columns orthogonal to u
    # Better: use SVD of I - u u^T
    P_orth = np.eye(len(S)) - u @ u.T
    _, _, Vt = np.linalg.svd(P_orth)
    B = Vt[:-1].T
    red = 0.5 * (B.T @ Wss @ B + (B.T @ Wss @ B).T)
    min_eig = float(np.linalg.eigvalsh(red).min())
    return (min_eig >= -1e-8), min_eig


def minimize_stqp(
    W: np.ndarray,
    seeds: list[np.ndarray],
    rng: np.random.Generator,
    n_rand: int = 15,
) -> dict:
    n = W.shape[0]
    all_seeds = [s.copy() for s in seeds]
    all_seeds.append(np.full(n, 1.0 / n))
    # Negative-eigenvector kicks around uniform
    evals, evecs = np.linalg.eigh(W)
    for k in range(min(3, n)):
        if evals[k] < -1e-10:
            v = evecs[:, k]
            for sgn in (1.0, -1.0):
                cand = np.maximum(0.0, np.full(n, 1.0 / n) + sgn * 0.5 * v)
                if cand.sum() > 0:
                    all_seeds.append(cand / cand.sum())
    for _ in range(n_rand):
        all_seeds.append(rng.dirichlet(np.full(n, 0.4)))

    best_val = math.inf
    best_p = None
    best_gap = math.inf
    for s0 in all_seeds:
        p1, g1 = pairwise_fw_polish(W, s0, max_iter=2500, tol=1e-10)
        p2, g2 = active_set_kkt_polish(W, p1, tol=1e-12)
        if g2 > 1e-10:
            p3, g3 = pairwise_fw_polish(W, p2, max_iter=4000, tol=1e-11)
            if float(p3 @ (W @ p3)) <= float(p2 @ (W @ p2)) + 1e-13:
                p2, g2 = p3, g3
        val = float(p2 @ (W @ p2))
        if val < best_val - 1e-14 or (abs(val - best_val) <= 1e-14 and g2 < best_gap):
            best_val, best_p, best_gap = val, p2, g2

    assert best_p is not None
    # Final re-polish with exact KKT check
    p_fin, g_fin = active_set_kkt_polish(W, best_p, tol=1e-13)
    if float(p_fin @ (W @ p_fin)) <= best_val + 1e-13 and g_fin <= best_gap + 1e-12:
        best_p, best_gap = p_fin, g_fin
        best_val = float(best_p @ (W @ best_p))

    Wp = W @ best_p
    act = best_p > 1e-8
    kkt_res = float(np.max(Wp[act]) - np.min(Wp))
    kkt_on_spread = float(np.max(Wp[act]) - np.min(Wp[act]))
    so_ok, so_eig = check_second_order_face(W, best_p)
    return {
        "p": best_p,
        "m": best_val,
        "supp_size": int(np.sum(act)),
        "kkt_residual": kkt_res,
        "kkt_on_spread": kkt_on_spread,
        "so_ok": so_ok,
        "so_min_eig": so_eig,
    }


def eval_metrics_cycle(
    p: np.ndarray,
    W: np.ndarray,
    q: int,
    n: int,
    s: float,
    alpha_n: int,
    opt_is_list: list[list[int]],
    adj: np.ndarray,
) -> dict:
    Wp = W @ p
    m = float(p @ Wp)
    ln_inv_s = math.log(1.0 / s) if s > 0 else 0.0
    g_n = math.log(1.0 / (alpha_n * m)) / n
    H_p = -float(np.sum(p[p > 1e-18] * np.log(p[p > 1e-18])))
    Delta_n = (H_p + math.log(m)) / n

    coords = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int64)
    act = np.flatnonzero(p > 1e-13)
    m_act = len(act)
    qx_l, qd_l, qw_l = [], [], []
    for d in itertools.product((-1, 0, 1), repeat=n):
        dv = np.array(d, dtype=np.int64)
        uw = s ** int(np.count_nonzero(dv))
        yc = (coords[act] + dv) % q
        yi = np.zeros(m_act, dtype=np.int64)
        for j in range(n):
            yi = yi * q + yc[:, j]
        pw = p[act] * p[yi] * uw
        nz = pw > 1e-28
        if np.any(nz):
            qx_l.append(coords[act][nz])
            qd_l.append(np.tile(dv, (int(np.sum(nz)), 1)))
            qw_l.append(pw[nz])
    qx = np.vstack(qx_l)
    qd = np.vstack(qd_l)
    qw = np.concatenate(qw_l)
    m_chk = float(qw.sum())
    assert abs(m_chk - m) < 1e-9, f"m mismatch: {m_chk} vs {m}"
    qw /= m_chk
    ea = float(np.dot(qw, np.count_nonzero(qd, axis=1)))
    Lambda_n = ea / n

    x_code = np.zeros(len(qw), dtype=np.int64)
    for j in range(n):
        x_code = x_code * q + qx[:, j]

    f_sum = np.zeros(n, dtype=np.float64)
    phi_sum = np.zeros(n, dtype=np.float64)
    cnt = np.zeros(n, dtype=np.int64)
    for k in range(n):
        for S in itertools.combinations(range(n), k):
            gkey = x_code.copy()
            for sc in S:
                gkey = gkey * 3 + (qd[:, sc] + 1)
            for i in range(n):
                if i in S:
                    continue
                fk = gkey * 3 + (qd[:, i] + 1)
                uk, inv = np.unique(fk, return_inverse=True)
                km = np.bincount(inv, weights=qw)
                pg = uk // 3
                _, pinv = np.unique(pg, return_inverse=True)
                gm = np.bincount(pinv, weights=km)
                ps = km / gm[pinv]
                c_i = np.bincount(pinv, weights=ps * ps)
                ec = float(np.dot(gm, c_i))
                f_sum[k] += 1.0 - ec
                phi_sum[k] += float(np.dot(gm, np.array([phi3_scalar(float(c)) for c in c_i])))
                cnt[k] += 1

    f_k = f_sum / cnt
    sum_f = float(np.sum(f_k))
    R_lin_total = SLOPE_R * sum_f - ea * ln_inv_s
    R_lin_avg = R_lin_total / n
    R_phi_avg = (float(np.sum(phi_sum / cnt)) - ea * ln_inv_s) / n
    rho_avg = (sum_f / ea) if ea > 1e-12 else None
    rho_crit = ln_inv_s / SLOPE_R
    rho_ratio = (rho_avg / rho_crit) if (rho_avg is not None and rho_crit > 1e-15) else None
    eta_kkt = (R_lin_avg / g_n) if g_n > 1e-12 else None

    # Best matching optimal IS shadow breakdown
    best_mass_is = -1.0
    best_sh = {"mass_on_IS": 0.0, "mass_on_deg1": 0.0, "mass_on_deg2": 0.0}
    for vs in opt_is_list:
        m_is = float(p[vs].sum())
        if m_is > best_mass_is:
            best_mass_is = m_is
            mask = np.ones(len(p), dtype=bool)
            mask[vs] = False
            out_idx = np.flatnonzero(mask)
            degs = adj[np.ix_(out_idx, vs)].sum(axis=1)
            best_sh = {
                "mass_on_IS": m_is,
                "mass_on_deg1": float(p[out_idx[degs == 1]].sum()),
                "mass_on_deg2": float(p[out_idx[degs == 2]].sum()),
            }

    return {
        "s": float(s),
        "m_n": m,
        "g_n": g_n,
        "Lambda_n": Lambda_n,
        "Delta_n": Delta_n,
        "H": H_p,
        "f_k": [float(x) for x in f_k],
        "R_lin_avg": R_lin_avg,
        "R_lin_total": R_lin_total,
        "R_phi_avg": R_phi_avg,
        "rho_avg": rho_avg,
        "rho_crit": rho_crit,
        "rho_ratio": rho_ratio,
        "eta_kkt": eta_kkt,
        "shadow_mass": best_sh,
    }


def eval_metrics_g27(p: np.ndarray, W: np.ndarray, s: float, alpha_n: int, opt_is: list[int], adj: np.ndarray) -> dict:
    Wp = W @ p
    m = float(p @ Wp)
    ln_inv_s = math.log(1.0 / s)
    g_n = math.log(1.0 / (alpha_n * m))
    H_p = -float(np.sum(p[p > 1e-18] * np.log(p[p > 1e-18])))
    Delta_n = H_p + math.log(m)
    q_mat = (p[:, None] * p[None, :] * W) / m
    Lambda_n = float(np.sum(q_mat * adj))
    # n=1: f_p(0) = 1 - E_x[ sum_y q(y|x)^2 ]
    row_sums = q_mat.sum(axis=1)
    nz = row_sums > 1e-18
    probs = q_mat[nz] / row_sums[nz, None]
    c0 = np.sum(probs * probs, axis=1)
    f0 = 1.0 - float(np.dot(row_sums[nz], c0))
    R_lin_avg = SLOPE_R * f0 - Lambda_n * ln_inv_s
    rho_avg = (f0 / Lambda_n) if Lambda_n > 1e-12 else None
    rho_crit = ln_inv_s / SLOPE_R
    rho_ratio = (rho_avg / rho_crit) if (rho_avg is not None and rho_crit > 1e-15) else None
    eta_kkt = (R_lin_avg / g_n) if g_n > 1e-12 else None

    mask = np.ones(len(p), dtype=bool)
    mask[opt_is] = False
    out_idx = np.flatnonzero(mask)
    degs = adj[np.ix_(out_idx, opt_is)].sum(axis=1)
    return {
        "s": float(s),
        "m_n": m,
        "g_n": g_n,
        "Lambda_n": Lambda_n,
        "Delta_n": Delta_n,
        "H": H_p,
        "f_k": [f0],
        "R_lin_avg": R_lin_avg,
        "rho_avg": rho_avg,
        "rho_crit": rho_crit,
        "rho_ratio": rho_ratio,
        "eta_kkt": eta_kkt,
        "shadow_mass": {
            "mass_on_IS": float(p[opt_is].sum()),
            "mass_on_deg1": float(p[out_idx[degs == 1]].sum()),
            "mass_on_deg2": float(p[out_idx[degs == 2]].sum()),
        },
    }


def trapezoid_danskin(rows: list[dict]) -> list[dict]:
    """Compare g_n(s) vs trapezoid integral int_s^1 Lambda_n(t) dt/t (using Lambda_n(1)=0)."""
    pts = [(r["s"], r["Lambda_n"]) for r in rows] + [(1.0, 0.0)]
    pts.sort(key=lambda x: x[0])
    out = []
    for r in rows:
        s0 = r["s"]
        sub = [p for p in pts if p[0] >= s0 - 1e-12]
        integ = 0.0
        for i in range(len(sub) - 1):
            t1, l1 = sub[i]
            t2, l2 = sub[i + 1]
            # Exact log-step trapezoid on int (Lambda(t)/t) dt = int Lambda(t) d(ln t)
            integ += 0.5 * (l1 + l2) * math.log(t2 / t1)
        out.append({"s": s0, "g_n": r["g_n"], "trapz_integral": integ, "abs_diff": abs(r["g_n"] - integ)})
    return out


def make_is_seeds(adj: np.ndarray, W_dict: dict[float, np.ndarray], vs_list: list[list[int]], s: float) -> list[np.ndarray]:
    n = adj.shape[0]
    W = W_dict[s]
    seeds = []
    for vs in vs_list:
        p = np.zeros(n, dtype=np.float64)
        p[vs] = 1.0 / len(vs)
        seeds.append(p)
        mask = np.ones(n, dtype=bool)
        mask[vs] = False
        out_idx = np.flatnonzero(mask)
        dw = W[np.ix_(out_idx, vs)].sum(axis=1)
        sh = out_idx[dw < 1.0]
        if len(sh) > 0:
            for t in (0.05, 0.15, 0.30):
                ps = p * (1.0 - t)
                ps[sh] += t / len(sh)
                seeds.append(ps)
    return seeds


def run_cycle_family(
    label: str,
    q: int,
    n: int,
    alpha_n: int,
    s_grid: list[float],
    opt_is_list: list[list[int]],
    extra_seeds: list[np.ndarray],
    adj: np.ndarray,
    run_dnn: bool,
    rng: np.random.Generator,
) -> tuple[list[dict], dict[str, list[float]]]:
    print(f"\n=== {label} (N={q**n}, alpha={alpha_n}) ===", flush=True)
    W_dict = {s: build_Ws_dense(build_W1(q, s), n) for s in s_grid}
    # Pass 1: upward continuation
    up_sols: dict[float, dict] = {}
    prev = None
    for s in s_grid:
        seeds = list(extra_seeds) + make_is_seeds(adj, W_dict, opt_is_list, s)
        if prev is not None:
            seeds.append(prev)
        res = minimize_stqp(W_dict[s], seeds, rng, n_rand=12 if q**n <= 49 else 10)
        up_sols[s] = res
        prev = res["p"]
    # Pass 2: downward continuation from highest s (often finds sharper IS-shadow basins!)
    prev = up_sols[s_grid[-1]]["p"]
    for s in reversed(s_grid):
        seeds = [prev, up_sols[s]["p"]] + make_is_seeds(adj, W_dict, opt_is_list, s)
        res = minimize_stqp(W_dict[s], seeds, rng, n_rand=6)
        if res["m"] < up_sols[s]["m"] - 1e-13:
            up_sols[s] = res
        prev = up_sols[s]["p"]

    rows = []
    saved_p: dict[str, list[float]] = {}
    for s in s_grid:
        sol = up_sols[s]
        met = eval_metrics_cycle(sol["p"], W_dict[s], q, n, s, alpha_n, opt_is_list, adj)
        met["supp_size"] = sol["supp_size"]
        met["kkt_residual"] = sol["kkt_residual"]
        met["kkt_on_spread"] = sol["kkt_on_spread"]
        met["so_ok"] = sol["so_ok"]
        met["so_min_eig"] = sol["so_min_eig"]
        if run_dnn and s in MAIN_S_GRID:
            met["dnn"] = solve_dnn_lb(W_dict[s])
            met["primal_minus_dnn"] = met["m_n"] - met["dnn"]["m_dnn"]
        rows.append(met)
        if any(abs(s - ms) < 1e-12 for ms in MAIN_S_GRID):
            saved_p[f"{s:.2f}"] = [float(x) for x in sol["p"]]
        dnn_str = f" dnn_gap={met['primal_minus_dnn']:+.2e}" if "primal_minus_dnn" in met else ""
        eta_str = f"{met['eta_kkt']:.3f}" if met["eta_kkt"] is not None else "None"
        rho_r_str = f"{met['rho_ratio']:.3f}" if met["rho_ratio"] is not None else "None"
        print(
            f"  s={s:.4f} | m={met['m_n']:.7f} | g_n={met['g_n']:.6f} | Lam={met['Lambda_n']:.5f} "
            f"| R_lin={met['R_lin_avg']:+.6f} | rho/c={rho_r_str} | eta={eta_str} "
            f"| supp={met['supp_size']:3d} | kkt={met['kkt_residual']:.2e} | so={met['so_ok']}{dnn_str}",
            flush=True,
        )
    return rows, saved_p


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261223)

    # 1. Build graphs & optimal ISs
    adj_c7_2 = build_cycle_power_adj(7, 2)
    adj_c7_3 = build_cycle_power_adj(7, 3)
    adj_c5_2 = build_cycle_power_adj(5, 2)
    adj_g27 = build_g27_adj()

    i10 = find_max_is_milp(adj_c7_2)
    assert len(i10) == 10
    i5 = find_max_is_milp(adj_c5_2)
    assert len(i5) == 5
    i_g27 = find_max_is_milp(adj_g27)
    alpha_g27 = len(i_g27)
    print(f"[OK] Exact MILP alphas: C7^2={len(i10)}, C5^2={len(i5)}, G27={alpha_g27}")

    # 2. Exhaustive I_33 (1,016 orbits) & I_10 shadow-degree audit
    W3_main = {s: build_Ws_dense(build_W1(7, s), 3) for s in MAIN_S_GRID}
    W2_main = {s: build_Ws_dense(build_W1(7, s), 2) for s in MAIN_S_GRID}
    i10_shadow = outside_degree_stats(adj_c7_2, W2_main, i10)
    print(f"[I_10 shadow] deg_hist={i10_shadow['deg_hist']} | lt1@0.70={i10_shadow['by_s']['0.70']['n_lt_1']} lt1@0.90={i10_shadow['by_s']['0.90']['n_lt_1']}")

    orbits = load_all_i33_orbits(adj_c7_3)
    deg1_arr = []
    deg2_arr = []
    lt1_by_s: dict[str, list[int]] = {f"{s:.2f}": [] for s in MAIN_S_GRID}
    min_ds_70 = []
    orb_stats = {}
    max_sh_oid, max_sh_val = -1, -1
    min_sh_oid, min_sh_val = -1, 10**9
    for oid, vs in orbits:
        st = outside_degree_stats(adj_c7_3, W3_main, vs)
        deg1_arr.append(st["n_deg1"])
        deg2_arr.append(st["n_deg2"])
        for sk in lt1_by_s:
            lt1_by_s[sk].append(st["by_s"][sk]["n_lt_1"])
        min_ds_70.append(st["by_s"]["0.70"]["min_ds"])
        key_val = (st["n_deg1"], st["by_s"]["0.70"]["n_lt_1"])
        if key_val > (max_sh_val, -1) if isinstance(max_sh_val, int) else False:
            pass
        if st["n_deg1"] > max_sh_val or (st["n_deg1"] == max_sh_val and st["by_s"]["0.70"]["n_lt_1"] > orb_stats.get(max_sh_oid, {}).get("by_s", {}).get("0.70", {}).get("n_lt_1", -1)):
            max_sh_oid, max_sh_val = oid, st["n_deg1"]
        if st["n_deg1"] < min_sh_val or (st["n_deg1"] == min_sh_val and st["by_s"]["0.70"]["n_lt_1"] < orb_stats.get(min_sh_oid, {}).get("by_s", {}).get("0.70", {}).get("n_lt_1", 10**9)):
            min_sh_oid, min_sh_val = oid, st["n_deg1"]
        if oid in (0, 103) or oid == max_sh_oid or oid == min_sh_oid:
            orb_stats[oid] = st

    # Ensure exact final max/min/0/103 saved
    orb_map = {oid: vs for oid, vs in orbits}
    saved_i33 = {}
    for label, oid in (("orb_0", 0), ("orb_103", 103), ("max_shadow", max_sh_oid), ("min_shadow", min_sh_oid)):
        vs = orb_map[oid]
        st = outside_degree_stats(adj_c7_3, W3_main, vs)
        saved_i33[label] = {"orbit_id": oid, "vertices": vs, **st}

    i33_summary = {
        "n_orbits": len(orbits),
        "deg1_min": int(np.min(deg1_arr)),
        "deg1_median": float(np.median(deg1_arr)),
        "deg1_max": int(np.max(deg1_arr)),
        "deg1_count_gt0": int(np.sum(np.array(deg1_arr) > 0)),
        "deg2_min": int(np.min(deg2_arr)),
        "deg2_median": float(np.median(deg2_arr)),
        "deg2_max": int(np.max(deg2_arr)),
        "lt1_summary_by_s": {
            sk: {"min": int(np.min(v)), "median": float(np.median(v)), "max": int(np.max(v)), "count_gt0": int(np.sum(np.array(v) > 0))}
            for sk, v in lt1_by_s.items()
        },
        "min_ds_070_range": [float(np.min(min_ds_70)), float(np.max(min_ds_70))],
        "saved_witnesses": saved_i33,
    }
    print(
        f"[I_33 1016 orbits] deg1 min/med/max={i33_summary['deg1_min']}/{i33_summary['deg1_median']}/{i33_summary['deg1_max']} "
        f"(gt0={i33_summary['deg1_count_gt0']}) | deg2 min/med/max={i33_summary['deg2_min']}/{i33_summary['deg2_median']}/{i33_summary['deg2_max']} | "
        f"lt1@0.70={i33_summary['lt1_summary_by_s']['0.70']}"
    )

    # 3. Run exact tensor-power SD-KKT sweeps
    # n3_base = (1/49) * 1_{<(1,2,3)>^perp}
    n3_base = np.zeros(343, dtype=np.float64)
    for x in range(7):
        for y in range(7):
            for z in range(7):
                if (x + 2 * y + 3 * z) % 7 == 0:
                    n3_base[x * 49 + y * 7 + z] = 1.0 / 49.0

    c7_2_rows, c7_2_p = run_cycle_family(
        "C_7^2", 7, 2, 10, C7_S_GRID, [i10], [], adj_c7_2, run_dnn=True, rng=rng
    )
    i33_seed_list = [saved_i33[k]["vertices"] for k in ("orb_0", "orb_103", "max_shadow", "min_shadow")]
    c7_3_rows, c7_3_p = run_cycle_family(
        "C_7^3", 7, 3, 33, C7_S_GRID, i33_seed_list, [n3_base], adj_c7_3, run_dnn=False, rng=rng
    )
    c5_2_rows, c5_2_p = run_cycle_family(
        "C_5^2", 5, 2, 5, C5_S_GRID, [i5], [], adj_c5_2, run_dnn=True, rng=rng
    )

    # G_27 control
    print(f"\n=== G_27 (N=27, alpha={alpha_g27}, vartheta=9) ===", flush=True)
    g27_rows = []
    g27_p = {}
    prev = None
    for s in G27_S_GRID:
        Wg = np.eye(27, dtype=np.float64) + s * adj_g27.astype(np.float64)
        seeds = make_is_seeds(adj_g27, {s: Wg}, [i_g27], s)
        if prev is not None:
            seeds.append(prev)
        sol = minimize_stqp(Wg, seeds, rng, n_rand=12)
        prev = sol["p"]
        met = eval_metrics_g27(sol["p"], Wg, s, alpha_g27, i_g27, adj_g27)
        met["supp_size"] = sol["supp_size"]
        met["kkt_residual"] = sol["kkt_residual"]
        met["kkt_on_spread"] = sol["kkt_on_spread"]
        met["so_ok"] = sol["so_ok"]
        met["so_min_eig"] = sol["so_min_eig"]
        if s in (0.50, 0.60, 0.70, 0.80, 0.90, 0.95):
            met["dnn"] = solve_dnn_lb(Wg)
            met["primal_minus_dnn"] = met["m_n"] - met["dnn"]["m_dnn"]
        g27_rows.append(met)
        if any(abs(s - ms) < 1e-12 for ms in MAIN_S_GRID):
            g27_p[f"{s:.2f}"] = [float(x) for x in sol["p"]]
        dnn_str = f" dnn_gap={met['primal_minus_dnn']:+.2e}" if "primal_minus_dnn" in met else ""
        eta_str = f"{met['eta_kkt']:.3f}" if met["eta_kkt"] is not None else "None"
        print(
            f"  s={s:.2f} | m={met['m_n']:.7f} | g_1={met['g_n']:.6f} | Lam={met['Lambda_n']:.5f} "
            f"| R_lin={met['R_lin_avg']:+.6f} | eta={eta_str} | supp={met['supp_size']:2d} | kkt={met['kkt_residual']:.2e}{dnn_str}",
            flush=True,
        )

    # 4. Scaling ratio g_3(s)/g_2(s) & Lambda_3(s)/Lambda_2(s)
    c2_map = {round(r["s"], 6): r for r in c7_2_rows}
    c3_map = {round(r["s"], 6): r for r in c7_3_rows}
    scaling = []
    for s in C7_S_GRID:
        r2, r3 = c2_map[round(s, 6)], c3_map[round(s, 6)]
        scaling.append({
            "s": float(s),
            "g2": r2["g_n"],
            "g3": r3["g_n"],
            "g3_over_g2": (r3["g_n"] / r2["g_n"]) if r2["g_n"] > 1e-10 else None,
            "Lam2": r2["Lambda_n"],
            "Lam3": r3["Lambda_n"],
            "Lam3_over_Lam2": (r3["Lambda_n"] / r2["Lambda_n"]) if r2["Lambda_n"] > 1e-10 else None,
            "R_lin2": r2["R_lin_avg"],
            "R_lin3": r3["R_lin_avg"],
            "eta2": r2["eta_kkt"],
            "eta3": r3["eta_kkt"],
        })

    # 5. Danskin trapezoid integral verification
    danskin_c7_2 = trapezoid_danskin(c7_2_rows)
    danskin_c7_3 = trapezoid_danskin(c7_3_rows)
    danskin_g27 = trapezoid_danskin(g27_rows)

    # 6. Flat I + s A(C_7^2) vs true tensor power W_s^{otimes 2} discrepancy audit
    print("\n=== Discrepancy Audit: Flat (I + s A(C_7^2)) vs Tensor (W_s^{otimes 2}) ===", flush=True)
    flat_audit = []
    for s in (0.70, 0.80, 0.90):
        Wf = np.eye(49, dtype=np.float64) + s * adj_c7_2.astype(np.float64)
        sol_f = minimize_stqp(Wf, [np.array(c7_2_p[f"{s:.2f}"])] + make_is_seeds(adj_c7_2, {s: Wf}, [i10], s), rng, n_rand=12)
        rt = c2_map[round(s, 6)]
        row = {
            "s": s,
            "flat_m": sol_f["m"],
            "flat_supp": sol_f["supp_size"],
            "flat_g2": math.log(1.0 / (10.0 * sol_f["m"])) / 2.0,
            "tensor_m": rt["m_n"],
            "tensor_supp": rt["supp_size"],
            "tensor_g2": rt["g_n"],
        }
        flat_audit.append(row)
        print(
            f"  s={s:.2f} | FLAT m={row['flat_m']:.6f} supp={row['flat_supp']:2d} g2={row['flat_g2']:.6f} "
            f"| TENSOR m={row['tensor_m']:.6f} supp={row['tensor_supp']:2d} g2={row['tensor_g2']:.6f}"
        )

    elapsed = time.perf_counter() - t0
    payload = {
        "elapsed_sec": round(elapsed, 3),
        "alpha_exact": {"C7_2": len(i10), "C7_3": 33, "C5_2": len(i5), "G27": alpha_g27},
        "saved_I10": {"vertices": i10, **i10_shadow},
        "I33_all_1016_summary": i33_summary,
        "C7_2": {"rows": c7_2_rows, "saved_p": c7_2_p, "danskin_check": danskin_c7_2},
        "C7_3": {"rows": c7_3_rows, "saved_p": c7_3_p, "danskin_check": danskin_c7_3},
        "C5_2": {"rows": c5_2_rows, "saved_p": c5_2_p},
        "G27": {"rows": g27_rows, "saved_p": g27_p, "danskin_check": danskin_g27},
        "scaling_C7_3_vs_2": scaling,
        "flat_vs_tensor_audit_C7_2": flat_audit,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    print(f"\n[DONE] Wrote {OUT_PATH} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
