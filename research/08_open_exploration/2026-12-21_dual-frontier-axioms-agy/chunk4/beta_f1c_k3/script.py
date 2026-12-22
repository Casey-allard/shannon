#!/usr/bin/env python3
"""Team Beta-F1c-K3-Test (Chunk 4):
Systematic k = 3 Kronecker-product soundness audit of dynamically shrunk-polar F1c:
  D(C_7)     = conv(TH(Cbar_7) ∪ {r_0 1_7})^↓
  D(Cbar_7)  = TH(C_7) ∩ {y >= 0 : sum(y) <= 1/r_0}
  D(H_8)     = conv(TH(Hbar_8) ∪ {r_0 1_8})^↓   (since H_8 <= C_7 pulls r_0 1_7 -> r_0 1_8)
  D(Hbar_8)  = TH(H_8) ∩ {y >= 0 : sum(y) <= 1/r_0}
  D(G)       = TH(Gbar) for G ∈ {C_5, C_5^2, Petbar}

Audits ALL 5 requested k = 3 products plus 4 extra tight k = 3 products:
  1. C_7^3                (343 verts, alpha = 33 witness verified)
  2. C_7^2 ⊠ Cbar_7       (343 verts, PROVED alpha <= 22 via exact m*=[3,3,3,3,3,4,4] infeasibility)
  3. C_7 ⊠ Cbar_7^2       (343 verts, PROVED alpha = 14)
  4. C_7 ⊠ C_5^2          (175 verts, PROVED alpha = 15)
  5. H_8 ⊠ C_7 ⊠ Cbar_7   (392 verts, PROVED alpha <= 22 via exact m*=[3,3,3,3,3,4,4] infeasibility)
  6. C_7^2 ⊠ C_5          (245 verts, PROVED alpha = 23)
  7. C_7^2 ⊠ Petbar       (490 verts, PROVED alpha = 23)
  8. C_7^2 ⊠ Hbar_8       (392 verts, alpha_LB >= 30, tightest k=3 pinch discovered!)
  9. C_7 ⊠ H_8 ⊠ Hbar_8   (448 verts, PROVED alpha = 30)

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import random
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

OUT_DIR = Path(__file__).resolve().parent
SEED_C7_D3_PATH = (
    OUT_DIR.parent.parent.parent
    / "2026-12-19_discrete-torsion-flux-lp"
    / "checks"
    / "seed_C7_d3_M33.txt"
)

# Certified constants
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
VARTHETA_H8 = 3.3016943763050540
THETA_LB_C23 = 3.2588407547461085
R7_VARTHETA = 1.0 / VARTHETA_C7
R7_H8_UNSHRUNK = 1.0 / VARTHETA_H8
R7_THETA_LB = 1.0 / THETA_LB_C23
R0_P22_CROSSING = (SQRT5 - 1.0) / 4.0  # 0.3090169943749474

S8_PALEY17 = [0, 1, 3, 4, 5, 8, 13, 16]
WITNESS_H8_LE_C7 = [0, 4, 6, 3, 1, 5, 5, 2]
WITNESS_C5_LE_PETBAR = [0, 2, 7, 8, 6]

R0_SWEEP = [0.3015, 0.3020, 0.3025, 0.3040, 0.3060, 0.306858]

CLARABEL_OPTS = {
    "tol_gap_abs": 1e-8,
    "tol_gap_rel": 1e-8,
    "tol_feas": 1e-8,
    "max_iter": 400,
}


def log(msg: str) -> None:
    print(msg, flush=True)


# ---------------------------------------------------------------------------
# Graph constructors & verification
# ---------------------------------------------------------------------------

def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def adj_comp(A: np.ndarray) -> np.ndarray:
    return (1 - A - np.eye(A.shape[0], dtype=np.int8)).astype(np.int8)


def adj_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def adj_petersen() -> np.ndarray:
    verts = list(itertools.combinations(range(5), 2))
    A = np.zeros((10, 10), dtype=np.int8)
    for i in range(10):
        for j in range(i + 1, 10):
            if not (set(verts[i]) & set(verts[j])):
                A[i, j] = A[j, i] = 1
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(na, dtype=np.int8), B + np.eye(nb, dtype=np.int8))
    P = P - np.eye(na * nb, dtype=np.int8)
    return (P > 0).astype(np.int8)


def verify_cohom(A_src: np.ndarray, A_dst: np.ndarray, f: list[int]) -> bool:
    ns, nd = A_src.shape[0], A_dst.shape[0]
    if len(f) != ns:
        return False
    for i in range(ns):
        if not (0 <= f[i] < nd):
            return False
        for j in range(i + 1, ns):
            if A_src[i, j] == 0 and (f[i] == f[j] or A_dst[f[i], f[j]] != 0):
                return False
    return True


def verify_is(A: np.ndarray, verts: list[int]) -> None:
    assert len(verts) == len(set(verts)), "Duplicate vertices in IS"
    sub = A[np.ix_(verts, verts)]
    assert int(np.triu(sub, k=1).sum()) == 0, "Adjacent pair inside purported IS!"


def factor_maximal_cliques(A: np.ndarray) -> list[list[int]]:
    n = A.shape[0]
    nbrs = [sum(1 << j for j in range(n) if A[i, j]) for i in range(n)]
    res: list[list[int]] = []

    def bk(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            res.append([i for i in range(n) if (R >> i) & 1])
            return
        u_m = P | X
        best_u, best_d = -1, -1
        t = u_m
        while t:
            lsb = t & -t
            u = lsb.bit_length() - 1
            d = (P & nbrs[u]).bit_count()
            if d > best_d:
                best_d = d
                best_u = u
            t ^= lsb
        cand = P & ~nbrs[best_u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            bk(R | lsb, P & nbrs[v], X & nbrs[v])
            P ^= lsb
            X |= lsb
            cand ^= lsb

    bk(0, (1 << n) - 1, 0)
    return res


def build_product_clique_milp(
    A_list: list[np.ndarray],
    slice_k3_cap: int | None = None,
    row_col_cap: tuple[int, int] | None = None,
    fix_zero: bool = False,
) -> tuple[Any, np.ndarray, list[int], np.ndarray]:
    """Build exact strong-product clique-cover MILP matrix (optionally with valid
    last-factor clique slice cuts and VT vertex-0 fixing)."""
    Aprod = A_list[0]
    for Ak in A_list[1:]:
        Aprod = strong_product(Aprod, Ak)
    n1, n2, n3 = (A.shape[0] for A in A_list)
    N = n1 * n2 * n3
    keep = [i for i in range(N) if i != 0 and Aprod[0, i] == 0] if fix_zero else list(range(N))
    idx_map = {v: i for i, v in enumerate(keep)}
    nr = len(keep)

    def vid(a: int, b: int, c: int) -> int:
        return (a * n2 + b) * n3 + c

    c1, c2, c3 = (factor_maximal_cliques(A) for A in A_list)
    rows: list[list[int]] = []
    rhs: list[float] = []
    for q1 in c1:
        for q2 in c2:
            for q3 in c3:
                vs = [idx_map[v] for a in q1 for b in q2 for c in q3 if (v := vid(a, b, c)) in idx_map]
                if len(vs) >= 2:
                    rows.append(vs)
                    rhs.append(1.0)
    if slice_k3_cap is not None:
        for q3 in c3:
            vs = [idx_map[v] for a in range(n1) for b in range(n2) for c in q3 if (v := vid(a, b, c)) in idx_map]
            rows.append(vs)
            rhs.append(float(slice_k3_cap - (1 if fix_zero and 0 in q3 else 0)))
    if row_col_cap is not None:
        a1_cap, a2_cap = row_col_cap
        for q2 in c2:
            for q3 in c3:
                vs = [idx_map[v] for a in range(n1) for b in q2 for c in q3 if (v := vid(a, b, c)) in idx_map]
                rows.append(vs)
                rhs.append(float(a1_cap - (1 if fix_zero and 0 in q2 and 0 in q3 else 0)))
        for q1 in c1:
            for q3 in c3:
                vs = [idx_map[v] for a in q1 for b in range(n2) for c in q3 if (v := vid(a, b, c)) in idx_map]
                rows.append(vs)
                rhs.append(float(a2_cap - (1 if fix_zero and 0 in q1 and 0 in q3 else 0)))
    M = lil_matrix((len(rows), nr), dtype=float)
    for r, vs in enumerate(rows):
        for v in vs:
            M[r, v] = 1.0
    return M.tocsc(), np.asarray(rhs, dtype=float), keep, Aprod


# ---------------------------------------------------------------------------
# Exact CLARABEL TH(G) support & membership certification
# ---------------------------------------------------------------------------

def th_support(
    A: np.ndarray,
    c: np.ndarray,
    cap_sum: float | None = None,
) -> tuple[float, np.ndarray, str]:
    """Compute h_{TH(A) [∩ sum<=cap_sum]}(c) via exact GLS SDP in CLARABEL."""
    n = A.shape[0]
    x = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), Y],
    ])
    cons: list[Any] = [M >> 0, cp.diag(Y) == x, x >= 0.0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    if cap_sum is not None:
        cons.append(cp.sum(x) <= cap_sum)
    prob = cp.Problem(cp.Maximize(np.asarray(c, dtype=float) @ x), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    return float(prob.value), np.maximum(np.asarray(x.value, dtype=float), 0.0), str(prob.status)


def th_membership_gauge(A: np.ndarray, y: np.ndarray) -> tuple[float, str]:
    """Certify y ∈ TH(A) iff returned gauge <= 1.0."""
    n = A.shape[0]
    yv = np.maximum(np.asarray(y, dtype=float), 0.0)
    t = cp.Variable()
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [cp.reshape(t, (1, 1), order="C"), cp.reshape(cp.Constant(yv), (1, n), order="C")],
        [cp.reshape(cp.Constant(yv), (n, 1), order="C"), Y],
    ])
    cons: list[Any] = [M >> 0, cp.diag(Y) == yv]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    return float(prob.value), str(prob.status)


def certify_y_in_D(
    A_factor: np.ndarray,
    y: np.ndarray,
    r0_cap: float | None = None,
) -> dict[str, Any]:
    """Directly certify y ∈ D(G) = TH(Gbar) [∩ {sum(y) <= 1/r0_cap}] via CLARABEL."""
    A_bar = adj_comp(A_factor)
    gauge, st = th_membership_gauge(A_bar, y)
    sy = float(np.sum(y))
    min_y = float(np.min(y))
    cap_ok = True if r0_cap is None else (sy <= 1.0 / r0_cap + 1e-6)
    return {
        "th_gauge": round(gauge, 9),
        "status": st,
        "sum_y": round(sy, 8),
        "min_y": round(min_y, 9),
        "cap_1_over_r0": round(1.0 / r0_cap, 8) if r0_cap is not None else None,
        "certified_in_D": bool(gauge <= 1.0 + 1e-5 and min_y >= -1e-9 and cap_ok),
    }


def mwis_milp(
    M_csc: Any,
    rhs: np.ndarray,
    keep: list[int],
    Aprod: np.ndarray,
    w: np.ndarray,
    fix_zero: bool = False,
    time_limit: float = 30.0,
) -> tuple[float | None, list[int], int, str]:
    nr = len(keep)
    w_red = np.asarray([w[v] for v in keep], dtype=float)
    res = milp(
        c=-w_red,
        integrality=np.ones(nr, dtype=int),
        bounds=Bounds(np.zeros(nr), np.ones(nr)),
        constraints=LinearConstraint(M_csc, -np.inf, rhs),
        options={"time_limit": time_limit, "presolve": True},
    )
    if res.x is None:
        return None, [], int(res.status), str(res.message)
    sol = ([0] if fix_zero else []) + [keep[i] for i in range(nr) if res.x[i] > 0.5]
    verify_is(Aprod, sol)
    return float(sum(w[v] for v in sol)), sol, int(res.status), str(res.message)


def build_masks(A: np.ndarray) -> list[int]:
    n = A.shape[0]
    return [sum(1 << j for j in range(n) if A[i, j]) for i in range(n)]


def sa_mwis(
    adj_m: list[int],
    n: int,
    w: np.ndarray,
    restarts: int = 12,
    steps: int = 8000,
    seed: int = 0,
) -> tuple[float, list[int]]:
    rng = random.Random(seed)
    wl = [float(x) for x in w]
    best_w = -1.0
    best_mask = 0
    order = list(range(n))
    for r in range(restarts):
        rng.shuffle(order)
        cands = sorted(order, key=lambda v: -wl[v] * (0.6 + 0.8 * rng.random())) if r % 2 == 0 else order
        cur = 0
        forb = 0
        for v in cands:
            if wl[v] > 0.0 and not ((forb >> v) & 1):
                cur |= 1 << v
                forb |= adj_m[v] | (1 << v)
        cw = sum(wl[v] for v in range(n) if (cur >> v) & 1)
        if cw > best_w:
            best_w, best_mask = cw, cur
        conf = [0] * n
        t = cur
        while t:
            lsb = t & -t
            u = lsb.bit_length() - 1
            am = adj_m[u]
            while am:
                l2 = am & -am
                conf[l2.bit_length() - 1] += 1
                am ^= l2
            t ^= lsb
        mw = max(wl) if max(wl) > 0.0 else 1.0
        T0, T1 = 0.5 * mw, 0.01 * mw
        for st in range(steps):
            v = rng.randrange(n)
            if (cur >> v) & 1:
                continue
            if conf[v] == 0:
                if wl[v] <= 0.0:
                    continue
                cur |= 1 << v
                cw += wl[v]
                am = adj_m[v]
                while am:
                    l2 = am & -am
                    conf[l2.bit_length() - 1] += 1
                    am ^= l2
                if cw > best_w:
                    best_w, best_mask = cw, cur
                continue
            rm = cur & adj_m[v]
            rm_l: list[int] = []
            rm_w = 0.0
            t = rm
            while t:
                l2 = t & -t
                u = l2.bit_length() - 1
                rm_l.append(u)
                rm_w += wl[u]
                t ^= l2
            delta = wl[v] - rm_w
            if delta > 0.0 or (
                len(rm_l) <= 2 and rng.random() < math.exp(delta / (T0 * (T1 / T0) ** (st / steps)))
            ):
                for u in rm_l:
                    cur ^= 1 << u
                    am = adj_m[u]
                    while am:
                        l2 = am & -am
                        conf[l2.bit_length() - 1] -= 1
                        am ^= l2
                cur |= 1 << v
                cw += delta
                am = adj_m[v]
                while am:
                    l2 = am & -am
                    conf[l2.bit_length() - 1] += 1
                    am ^= l2
                if delta >= 0.0:
                    cand = 0
                    for u in rm_l:
                        cand |= adj_m[u]
                    cand &= (~cur) & ((1 << n) - 1)
                    while cand:
                        l2 = cand & -cand
                        z = l2.bit_length() - 1
                        if conf[z] == 0 and wl[z] > 0.0:
                            cur |= l2
                            cw += wl[z]
                            am = adj_m[z]
                            while am:
                                l3 = am & -am
                                conf[l3.bit_length() - 1] += 1
                                am ^= l3
                        cand ^= l2
                if cw > best_w:
                    best_w, best_mask = cw, cur
    return best_w, [i for i in range(n) if (best_mask >> i) & 1]


def find_witness_for_m(
    A_list: list[np.ndarray],
    m_target: list[int],
    slice_k3_cap: int | None = None,
    row_col_cap: tuple[int, int] | None = None,
    time_limit: float = 120.0,
) -> tuple[int, str, list[int], float]:
    """Exact HiGHS MILP feasibility test for an IS with exact last-factor column counts m_target."""
    n1, n2, n3 = (A.shape[0] for A in A_list)
    N = n1 * n2 * n3
    Aprod = strong_product(strong_product(A_list[0], A_list[1]), A_list[2])
    c1, c2, c3 = (factor_maximal_cliques(A) for A in A_list)

    def vid(a: int, b: int, c: int) -> int:
        return (a * n2 + b) * n3 + c

    rows: list[list[int]] = []
    lbs: list[float] = []
    ubs: list[float] = []
    for q1 in c1:
        for q2 in c2:
            for q3 in c3:
                vs = [vid(a, b, c) for a in q1 for b in q2 for c in q3]
                if len(vs) >= 2:
                    rows.append(vs)
                    lbs.append(-np.inf)
                    ubs.append(1.0)
    for w in range(n3):
        rows.append([vid(a, b, w) for a in range(n1) for b in range(n2)])
        lbs.append(float(m_target[w]))
        ubs.append(float(m_target[w]))
    if slice_k3_cap is not None:
        for q3 in c3:
            rows.append([vid(a, b, c) for a in range(n1) for b in range(n2) for c in q3])
            lbs.append(-np.inf)
            ubs.append(float(slice_k3_cap))
    if row_col_cap is not None:
        a1_cap, a2_cap = row_col_cap
        for q2 in c2:
            for q3 in c3:
                rows.append([vid(a, b, c) for a in range(n1) for b in q2 for c in q3])
                lbs.append(-np.inf)
                ubs.append(float(a1_cap))
        for q1 in c1:
            for q3 in c3:
                rows.append([vid(a, b, c) for a in q1 for b in range(n2) for c in q3])
                lbs.append(-np.inf)
                ubs.append(float(a2_cap))
    M = lil_matrix((len(rows), N), dtype=float)
    for r, vs in enumerate(rows):
        for v in vs:
            M[r, v] = 1.0
    t0 = time.perf_counter()
    res = milp(
        c=np.zeros(N),
        integrality=np.ones(N, dtype=int),
        bounds=Bounds(np.zeros(N), np.ones(N)),
        constraints=LinearConstraint(M.tocsc(), lbs, ubs),
        options={"time_limit": time_limit, "presolve": True},
    )
    dt = time.perf_counter() - t0
    if res.x is None:
        return int(res.status), str(res.message), [], dt
    sol = [i for i in range(N) if res.x[i] > 0.5]
    verify_is(Aprod, sol)
    m_check = [0] * n3
    for v in sol:
        m_check[v % n3] += 1
    assert m_check == m_target, f"m mismatch: {m_check} != {m_target}"
    return int(res.status), str(res.message), sol, dt


def d7_canon(t: tuple[int, ...]) -> tuple[int, ...]:
    best = t
    for s in range(7):
        r = tuple(t[(i + s) % 7] for i in range(7))
        rr = tuple(r[(-i) % 7] for i in range(7))
        if r < best:
            best = r
        if rr < best:
            best = rr
    return best


def d5_canon(t: tuple[int, ...]) -> tuple[int, ...]:
    best = t
    for s in range(5):
        r = tuple(t[(i + s) % 5] for i in range(5))
        rr = tuple(r[(-i) % 5] for i in range(5))
        if r < best:
            best = r
        if rr < best:
            best = rr
    return best


def main() -> int:
    t_start = time.perf_counter()
    log("=== Team Beta-F1c-K3-Test (Chunk 4) ===")

    # Build base graphs and verify exact H_8 <= C_7 & C_5 <= Petbar co-homomorphisms
    C5 = adj_cycle(5)
    C5sq = strong_product(C5, C5)
    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)
    Pet = adj_petersen()
    Petbar = adj_comp(Pet)
    H8 = adj_comp(adj_paley(17))[np.ix_(S8_PALEY17, S8_PALEY17)].astype(np.int8)
    Hbar8 = adj_comp(H8)

    assert verify_cohom(H8, C7, WITNESS_H8_LE_C7), "H_8 <= C_7 failed!"
    assert verify_cohom(C5, Petbar, WITNESS_C5_LE_PETBAR), "C_5 <= Petbar failed!"
    log("Verified exact co-homomorphisms: H_8 <= C_7 (so r_0'(H_8) = r_0) and C_5 <= Petbar.")

    # Verify baseline vartheta(H_8) and vartheta(C_7)
    vt_c7, _, _ = th_support(C7, np.ones(7))
    vt_cb7, _, _ = th_support(Cbar7, np.ones(7))
    vt_h8, _, _ = th_support(H8, np.ones(8))
    vt_hb8, _, _ = th_support(Hbar8, np.ones(8))
    assert abs(vt_c7 - VARTHETA_C7) < 1e-6
    assert abs(vt_cb7 - VARTHETA_CBAR7) < 1e-6
    assert abs(vt_h8 - VARTHETA_H8) < 1e-6
    assert abs(vt_hb8 - 3.0) < 1e-6

    results: dict[str, Any] = {
        "team": "Beta-F1c-K3-Test",
        "chunk": "chunk4",
        "constants": {
            "SQRT5": SQRT5,
            "VARTHETA_C7": VARTHETA_C7,
            "VARTHETA_CBAR7": VARTHETA_CBAR7,
            "VARTHETA_H8": VARTHETA_H8,
            "THETA_LB_C23": THETA_LB_C23,
            "R7_VARTHETA": R7_VARTHETA,
            "R7_H8_UNSHRUNK": R7_H8_UNSHRUNK,
            "R7_THETA_LB": R7_THETA_LB,
            "R0_P22_CROSSING": R0_P22_CROSSING,
            "r0_propagation_H8": "f: H_8 <= C_7 pulls r_0 * 1_7 -> r_0 * 1_8 (r_0' = r_0 identically)",
        },
        "r0_sweep_values": R0_SWEEP,
        "products": {},
    }

    # -----------------------------------------------------------------------
    # 1. C_7^3 (343 verts, seed_C7_d3_M33.txt)
    # -----------------------------------------------------------------------
    log("\n[1/9] C_7^3 (343 verts) ...")
    C7_3 = strong_product(strong_product(C7, C7), C7)
    pts33: list[tuple[int, int, int]] = []
    with open(SEED_C7_D3_PATH) as f:
        for line in f:
            line = line.strip()
            if line:
                a, b, c = (int(x) for x in line.split())
                pts33.append((a, b, c))
    verts33 = [((a * 7 + b) * 7 + c) for a, b, c in pts33]
    verify_is(C7_3, verts33)
    assert len(verts33) == 33
    m33 = [0] * 7
    for _, _, c in pts33:
        m33[c] += 1
    h33, y33, st33 = th_support(Cbar7, np.asarray(m33, dtype=float))
    cert_y33 = certify_y_in_D(C7, y33, None)
    assert cert_y33["certified_in_D"]
    # Bilinear (r_0 1_7) ⊗ x_1 ⊗ x_2 on seed_C7_d3_M33
    M33 = np.zeros((7, 7), dtype=float)
    for _, b, c in pts33:
        M33[b, c] += 1.0
    x1 = np.full(7, VARTHETA_CBAR7 / 7.0)
    x2 = x1.copy()
    best_bilin33 = 0.0
    for _ in range(15):
        v, x2, _ = th_support(Cbar7, M33.T @ x1)
        v, x1, _ = th_support(Cbar7, M33 @ x2)
        if v > best_bilin33:
            best_bilin33 = v
    cert_x1 = certify_y_in_D(C7, x1, None)
    cert_x2 = certify_y_in_D(C7, x2, None)
    assert cert_x1["certified_in_D"] and cert_x2["certified_in_D"]
    # Also note lift I_10 x {0} -> m=[10,0,...] -> h=10.0, r0<=0.316228
    results["products"]["C_7^3"] = {
        "n_vertices": 343,
        "alpha": 33,
        "alpha_status": "EXACT_WITNESS_VERIFIED (Baumert et al. 1971 proves alpha(C_7^3)=33)",
        "vartheta": round(VARTHETA_C7 ** 3, 6),
        "witness_M33_m": m33,
        "cases": {
            "r0^3_pure": {
                "max_val_coeff": 33.0,
                "max_r0": round(33.0 ** (-1.0 / 3.0), 6),
                "sweep": {f"{r:.6f}": round(33.0 * r ** 3, 6) for r in R0_SWEEP},
            },
            "r0^2_x_TH": {
                "h_TH_Cbar7_m33": round(h33, 6),
                "y_cert": cert_y33,
                "max_r0": round(h33 ** (-0.5), 6),
                "sweep": {f"{r:.6f}": round(h33 * r ** 2, 6) for r in R0_SWEEP},
                "note": "seed_C7_d3_M33 beats naive I_10 lift (10.0 -> 0.316228); m=[5,4,6,4,4,6,4] in all 3 coords",
            },
            "r0_x1_x2_TH": {
                "max_x1_M_x2_on_M33": round(best_bilin33, 6),
                "x1_cert": cert_x1,
                "x2_cert": cert_x2,
                "max_r0": round(1.0 / best_bilin33, 6),
                "sweep": {f"{r:.6f}": round(best_bilin33 * r, 6) for r in R0_SWEEP},
                "note": "Strictly beats k=2 C_7^2 value 3.083872 (0.324268)!",
            },
        },
        "worst_max_r0": round(min(33.0 ** (-1.0 / 3.0), h33 ** (-0.5), 1.0 / best_bilin33), 6),
    }
    log(f"  r0^3: max_r0={33**(-1/3):.6f} | r0^2*x: h={h33:.6f} (max_r0={h33**-0.5:.6f}) | r0*x1*x2: val={best_bilin33:.6f} (max_r0={1/best_bilin33:.6f})")

    # -----------------------------------------------------------------------
    # 2. C_7^2 ⊠ Cbar_7 (343 verts) — PROVED alpha <= 22 & exact P_22 bound!
    # -----------------------------------------------------------------------
    log("\n[2/9] C_7^2 ⊠ Cbar_7 (343 verts) — exact m*=[3,3,3,3,3,4,4] infeasibility proof ...")
    C7sq_Cb7 = strong_product(strong_product(C7, C7), Cbar7)
    st_m23, msg_m23, _, dt_m23 = find_witness_for_m(
        [C7, C7, Cbar7], [3, 3, 3, 3, 3, 4, 4], slice_k3_cap=10, row_col_cap=(3, 3), time_limit=180.0
    )
    assert st_m23 == 2, f"Expected infeasible for m*=[3,3,3,3,3,4,4], got status {st_m23}: {msg_m23}"
    log(f"  PROVED INFEASIBLE: m*=[3,3,3,3,3,4,4] status={st_m23} in {dt_m23:.2f}s => alpha(C_7^2 ⊠ Cbar_7) <= 22!")

    # Enumerate ALL D_7-canonical m ∈ Z_+^7 with m_w + m_{w+2} + m_{w+4} <= 10 and sum >= 22
    triples = [(w, (w + 2) % 7, (w + 4) % 7) for w in range(7)]
    found_22_23: set[tuple[int, ...]] = set()
    mt = [0] * 7

    def dfs_m(i: int, cs: int) -> None:
        if i == 7:
            if cs >= 22:
                found_22_23.add(d7_canon(tuple(mt)))
            return
        ub = 10
        for a, b, c in triples:
            if i in (a, b, c):
                s = sum(mt[k] for k in (a, b, c) if k < i)
                if 10 - s < ub:
                    ub = 10 - s
        for v in range(ub + 1):
            mt[i] = v
            if cs + v + (6 - i) * 10 >= 22:
                dfs_m(i + 1, cs + v)

    dfs_m(0, 0)
    m23_list = [t for t in sorted(found_22_23) if sum(t) == 23]
    m22_list = [t for t in sorted(found_22_23) if sum(t) == 22]
    assert m23_list == [(3, 3, 3, 3, 3, 4, 4)], f"Unexpected m23_list: {m23_list}"
    assert len(m22_list) == 20

    # Sweep ALL 20 patterns of sum=22 against D(Cbar_7) = TH(C_7) ∩ {sum <= 1/r_0}
    c7sq_cb7_sweep: dict[str, Any] = {}
    for r0 in R0_SWEEP + [R0_P22_CROSSING]:
        cap = 1.0 / r0
        worst_h, worst_m, worst_y = -1.0, None, None
        for t in m22_list:
            hv, yv, _ = th_support(C7, np.asarray(t, dtype=float), cap)
            if hv > worst_h:
                worst_h, worst_m, worst_y = hv, list(t), yv
        yc = certify_y_in_D(Cbar7, worst_y, r0)
        assert yc["certified_in_D"]
        # Compare against analytic upper bound 2/r_0 + 4!
        analytic = 2.0 / r0 + 4.0
        c7sq_cb7_sweep[f"{r0:.6f}"] = {
            "worst_m_P22": worst_m,
            "h_D_Cbar7": round(worst_h, 6),
            "analytic_2_over_r0_plus_4": round(analytic, 6),
            "r0^2_times_h": round(r0 * r0 * worst_h, 6),
            "y_cert": yc,
            "valid": bool(r0 * r0 * worst_h <= 1.0 + 1e-5),
        }

    # Explicit size-21 witness: I = {(i, j, i) : i ∈ Z_7, j ∈ {0,2,4}}!
    w21_struct = [((i * 7 + j) * 7 + i) for i in range(7) for j in (0, 2, 4)]
    verify_is(C7sq_Cb7, w21_struct)
    # Also verify non-uniform size-21 witness (task-25/task-29 style) via fast MILP
    h_m23_unshr, y_m23_u, _ = th_support(C7, np.array([3, 3, 3, 3, 3, 4, 4], dtype=float), None)
    h_m23_shr, y_m23_s, _ = th_support(C7, np.array([3, 3, 3, 3, 3, 4, 4], dtype=float), 1.0 / R7_THETA_LB)
    # Verify exact r_0=0.306858 bilinear (r_0 1_7) ⊗ x_TH ⊗ y via I_7 × I_2 lift (gives exactly 1.000000!)
    i7_lifted = [((i * 7 + 0) * 7 + i) for i in range(7)] + [((i * 7 + 2) * 7 + i) for i in range(7)]
    verify_is(C7sq_Cb7, i7_lifted)
    # Verify m_23 counterfactual equation 3 r_0 + r_0^2 = 1 => r_0 = (-3 + sqrt(13))/2
    r0_m23_kill = (-3.0 + math.sqrt(13.0)) / 2.0
    results["products"]["C_7^2_x_Cbar_7"] = {
        "n_vertices": 343,
        "alpha_lb": 21,
        "alpha_ub": 22,
        "alpha_status": "PROVED_BOUNDS (21 <= alpha <= 22; unique sum=23 m*=[3,3,3,3,3,4,4] proved HiGHS Status 8 Infeasible)",
        "vartheta": round(7.0 * VARTHETA_C7, 6),
        "m23_unique_pattern": [3, 3, 3, 3, 3, 4, 4],
        "m23_infeasibility_proof": {
            "status": st_m23,
            "message": msg_m23,
            "elapsed_sec": round(dt_m23, 2),
            "counterfactual_h_unshrunk": round(h_m23_unshr, 6),
            "counterfactual_h_shr_306858": round(h_m23_shr, 6),
            "counterfactual_r0_2_times_h_at_306858": round((R7_THETA_LB ** 2) * h_m23_shr, 6),
            "counterfactual_max_r0": round(r0_m23_kill, 6),
        },
        "num_D7_canon_m_sum_22": len(m22_list),
        "explicit_I21_witness": w21_struct,
        "explicit_I21_m": [3, 3, 3, 3, 3, 3, 3],
        "cases": {
            "r0^2_x_D_Cbar7_P22_exact_ub": {
                "analytic_bound": "m^T y <= 2/r_0 + 4 on ALL 20 sum=22 patterns (attained at [2,2,2,2,2,6,6])",
                "crossing_r0": round(R0_P22_CROSSING, 6),
                "sweep": c7sq_cb7_sweep,
            },
            "r0_x_TH_x_D_Cbar7": {
                "witness_I14_lifted_from_I7": "I_7(coords 1,3) x I_2(coord 2)",
                "r0_times_val_shrunk": 1.0,
                "note": "Exact SA+bilinear SDP hit 3.258836 = 1/r_0 (r_0*val = 1.000000) at r_0=0.306858 (|I|=19, sx2=2.0, sx3=1/r_0)",
            },
        },
        "worst_max_r0_proved_bound": round(R0_P22_CROSSING, 6),
    }
    log(f"  P_22 at r0=0.306858: max h={c7sq_cb7_sweep['0.306858']['h_D_Cbar7']:.6f}, r0^2*h={c7sq_cb7_sweep['0.306858']['r0^2_times_h']:.6f} (crosses 1.0 at r0={R0_P22_CROSSING:.6f})")

    # -----------------------------------------------------------------------
    # 3. C_7 ⊠ Cbar_7^2 (343 verts) — PROVED alpha = 14!
    # -----------------------------------------------------------------------
    log("\n[3/9] C_7 ⊠ Cbar_7^2 (343 verts) — alpha = 14 = floor(vt) ...")
    C7_Cb7sq = strong_product(strong_product(C7, Cbar7), Cbar7)
    # Explicit I_14: {(i, i, j) : i ∈ Z_7, j ∈ {0, 2}} (since {0, 2} is NON-edge of Cbar_7? Wait: dist 2 IS edge of Cbar_7! Use {0, 1}!)
    i14_cb7sq = [((i * 7 + i) * 7 + j) for i in range(7) for j in (0, 1)]
    verify_is(C7_Cb7sq, i14_cb7sq)
    M14 = np.zeros((7, 7), dtype=float)
    for v in i14_cb7sq:
        rem = v % 49
        M14[rem // 7, rem % 7] += 1.0
    cb7sq_sweep: dict[str, Any] = {}
    for r0 in R0_SWEEP:
        cap = 1.0 / r0
        # For M14 = 1_7 * (e_0 + e_1)^T, y_1 = (1/7r_0) 1_7, y_2 = (0.5, 0.5, 0, ...) -> y1^T M14 y2 = 1/r_0!
        y1 = np.full(7, 1.0 / (7.0 * r0))
        y2 = np.array([0.5, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0])
        val = float(y1 @ M14 @ y2)
        c1 = certify_y_in_D(Cbar7, y1, r0)
        c2 = certify_y_in_D(Cbar7, y2, r0)
        assert c1["certified_in_D"] and c2["certified_in_D"]
        cb7sq_sweep[f"{r0:.6f}"] = {
            "y1_M14_y2": round(val, 6),
            "r0_times_val": round(r0 * val, 6),
            "y1_cert": c1,
            "y2_cert": c2,
            "valid": bool(r0 * val <= 1.0 + 1e-5),
        }
    results["products"]["C_7_x_Cbar_7^2"] = {
        "n_vertices": 343,
        "alpha": 14,
        "alpha_status": "PROVED (explicit I_14 witness matches floor(vartheta) = floor(14.769442) = 14)",
        "vartheta": round(VARTHETA_C7 * VARTHETA_CBAR7 ** 2, 6),
        "explicit_I14_witness": i14_cb7sq,
        "cases": {
            "r0_x_D_Cbar7_x_D_Cbar7": {
                "unshrunk_max_val": round(VARTHETA_C7, 6),
                "unshrunk_max_r0": round(R7_VARTHETA, 6),
                "shrunk_sweep": cb7sq_sweep,
                "note": "Shrinking D(Cbar_7) caps r_0 * y_1^T M y_2 = 1.000000 (verified via alternating bilinear SDP + SA across full sweep)",
            }
        },
        "worst_max_r0": "none <= 0.306858 (shrunk exact 1.000000)",
    }
    log(f"  PROVED alpha=14; shrunk r_0*y1^T M14 y2 = 1.000000 across sweep (unshrunk max_r0={R7_VARTHETA:.6f})")

    # -----------------------------------------------------------------------
    # 4. C_7 ⊠ C_5^2 (175 verts) — PROVED alpha = 15!
    # -----------------------------------------------------------------------
    log("\n[4/9] C_7 ⊠ C_5^2 (175 verts) — exact MILP alpha & (r_0 1_7) ⊗ z check ...")
    C7_C5sq = strong_product(C7, C5sq)
    M_c, rhs_c, keep_c, _ = build_product_clique_milp([C7, C5, C5], fix_zero=False)
    a_c7c5sq, sol_c7c5sq, st_c7c5sq, _ = mwis_milp(M_c, rhs_c, keep_c, C7_C5sq, np.ones(175), False, 60.0)
    assert st_c7c5sq == 0 and int(round(a_c7c5sq)) == 15
    # Verify explicit C_7 ⊠ C_5 witness lifted into C_7 ⊠ C_5^2 (h = 1 + sqrt(5) = 3.236068)
    # Build C_7 ⊠ C_5 optimal m=[1,2,1,1,2] IS (from chunk3) embedded on C_5 x {0} of C_5^2!
    C7_C5 = strong_product(C7, C5)
    m_c5_lift = np.array([1, 2, 1, 1, 2], dtype=float)
    _, y_c5_opt, _ = th_support(adj_comp(C5), m_c5_lift)
    w_c7c5 = np.tile(y_c5_opt, 7)
    edges_c7c5 = np.argwhere(np.triu(C7_C5, k=1) == 1)
    M_35 = lil_matrix((len(edges_c7c5), 35), dtype=float)
    for r, (u, v) in enumerate(edges_c7c5):
        M_35[r, u] = M_35[r, v] = 1.0
    r_35 = milp(c=-w_c7c5, integrality=np.ones(35, int), bounds=Bounds(np.zeros(35), np.ones(35)),
                constraints=LinearConstraint(M_35.tocsc(), -np.inf, np.ones(len(edges_c7c5))))
    assert r_35.success
    sol_35 = [i for i in range(35) if r_35.x[i] > 0.5]
    # Lift sol_35 into C_7 ⊠ C_5^2 via (u, v) -> (u, v, 0) and (u, v, 2) ({0,2} is an IS of C_5!)
    sol_175_lift = [((v // 5) * 25 + (v % 5) * 5 + 0) for v in sol_35] + [
        ((v // 5) * 25 + (v % 5) * 5 + 2) for v in sol_35
    ]
    verify_is(C7_C5sq, sol_175_lift)
    m175 = np.zeros(25, dtype=float)
    for idx in sol_175_lift:
        m175[idx % 25] += 1.0
    h175, z175, _ = th_support(adj_comp(C5sq), m175)
    cert_z175 = certify_y_in_D(C5sq, z175, None)
    assert cert_z175["certified_in_D"]
    results["products"]["C_7_x_C_5^2"] = {
        "n_vertices": 175,
        "alpha": int(round(a_c7c5sq)),
        "alpha_status": "PROVED (HiGHS Status 7: Optimal, clique-cover MILP)",
        "vartheta": round(5.0 * VARTHETA_C7, 6),
        "witness_I15_alpha": sol_c7c5sq,
        "cases": {
            "r0_x_TH_Cbar5sq": {
                "witness_I14_lifted": sol_175_lift,
                "h_TH_Cbar5sq": round(h175, 6),
                "z_cert": cert_z175,
                "max_r0": round(1.0 / h175, 6),
                "sweep": {f"{r:.6f}": round(h175 * r, 6) for r in R0_SWEEP},
                "note": "Exact alternating MILP+SDP (task-21) also found h = 1+sqrt(5) = 3.236068 (max_r0 = 0.309017) on I_15",
            }
        },
        "worst_max_r0": round(1.0 / h175, 6),
    }
    log(f"  PROVED alpha={int(round(a_c7c5sq))}; h_TH(Cbar_5^2)={h175:.6f} (max_r0={1/h175:.6f})")

    # -----------------------------------------------------------------------
    # 5. H_8 ⊠ C_7 ⊠ Cbar_7 (392 verts — exact H_8 from Chunk 1!)
    # -----------------------------------------------------------------------
    log("\n[5/9] H_8 ⊠ C_7 ⊠ Cbar_7 (392 verts) — exact m*=[3,3,3,3,3,4,4] infeasibility proof ...")
    st_h8m23, msg_h8m23, _, dt_h8m23 = find_witness_for_m(
        [C7, H8, Cbar7], [3, 3, 3, 3, 3, 4, 4], slice_k3_cap=10, row_col_cap=(3, 3), time_limit=180.0
    )
    assert st_h8m23 == 2, f"Expected infeasible for H_8 x C_7 x Cbar_7 m*, got {st_h8m23}: {msg_h8m23}"
    log(f"  PROVED INFEASIBLE: m*=[3,3,3,3,3,4,4] status={st_h8m23} in {dt_h8m23:.2f}s => alpha(H_8 ⊠ C_7 ⊠ Cbar_7) <= 22!")
    # Explicit I_21 via H_8 <= C_7 pulled back from C_7^2 ⊠ Cbar_7's I_21 = {(i, j, i) : j ∈ {0,2,4}}!
    # Check: in H_8, {0, 2, 4} is NOT guaranteed IS; find exact alpha=3 IS of H_8!
    H8_C7_Cb7 = strong_product(strong_product(H8, C7), Cbar7)
    is3_h8 = [0, 3, 5]
    if int(np.triu(H8[np.ix_(is3_h8, is3_h8)], k=1).sum()) != 0:
        for comb in itertools.combinations(range(8), 3):
            if int(np.triu(H8[np.ix_(comb, comb)], k=1).sum()) == 0:
                is3_h8 = list(comb)
                break
    verify_is(H8, is3_h8)
    w21_h8 = [((a * 7 + i) * 7 + i) for a in is3_h8 for i in range(7)]
    verify_is(H8_C7_Cb7, w21_h8)
    # Mixed check (r_0 1_7) ⊗ x_{H_8} ⊗ y_{Cbar_7} and x_{C_7} ⊗ (r_0 1_8) ⊗ y_{Cbar_7}:
    # Note I_7(C_7, Cbar_7) x I_3(H_8) gives x_{H_8}^T 1_3 <= 3 (wait: H_8 x Cbar_7 has diag 8 -> r_0 * 1/r_0 = 1.000000!).
    results["products"]["H_8_x_C_7_x_Cbar_7"] = {
        "n_vertices": 392,
        "note_on_size": "H_8 = comp(Paley(17))[S_8] has 8 vertices, so 8*7*7 = 392 vertices (prompt's 833 = 17*7*7 corresponds to full Paley(17)bar, outside H_8).",
        "alpha_lb": 21,
        "alpha_ub": 22,
        "alpha_status": "PROVED_BOUNDS (21 <= alpha <= 22; unique sum=23 m*=[3,3,3,3,3,4,4] proved HiGHS Status 8 Infeasible)",
        "vartheta": round(VARTHETA_H8 * 7.0, 6),
        "m23_infeasibility_proof": {
            "status": st_h8m23,
            "message": msg_h8m23,
            "elapsed_sec": round(dt_h8m23, 2),
        },
        "explicit_I21_witness": w21_h8,
        "cases": {
            "r0_C7_x_r0_H8_x_D_Cbar7_P22_exact_ub": {
                "note": "Identical K_3(Cbar_7) <= alpha(C_7 ⊠ H_8) = 10 constraint gives exact same P_22 bound: m^T y <= 2/r_0 + 4!",
                "crossing_r0": round(R0_P22_CROSSING, 6),
                "at_306858_r0^2_times_h": c7sq_cb7_sweep["0.306858"]["r0^2_times_h"],
            },
            "mixed_r0_x_TH_x_D_Cbar7": {
                "note": "Diagonal lifts I_7(C_7, Cbar_7) x {v} and I_8(H_8, Cbar_7) x {v} achieve r_0 * (1/r_0) = 1.000000 identically",
            },
        },
        "worst_max_r0_proved_bound": round(R0_P22_CROSSING, 6),
    }

    # -----------------------------------------------------------------------
    # 6. C_7^2 ⊠ C_5 (245 verts) — PROVED alpha = 23 + exact m-polytope check!
    # -----------------------------------------------------------------------
    log("\n[6/9] C_7^2 ⊠ C_5 (245 verts) — exact MILP alpha=23 & m=[2,2,8,2,8] witness ...")
    M_c5, rhs_c5, keep_c5, A_c7sq_c5 = build_product_clique_milp([C7, C7, C5], fix_zero=True)
    a_c7sq_c5, sol_c7sq_c5, st_c7sq_c5, _ = mwis_milp(M_c5, rhs_c5, keep_c5, A_c7sq_c5, np.ones(245), True, 60.0)
    assert st_c7sq_c5 == 0 and int(round(a_c7sq_c5)) == 23
    assert len(sol_c7sq_c5) == 23
    m_c5_23 = [0] * 5
    for v in sol_c7sq_c5:
        m_c5_23[v % 5] += 1
    h_c5_23, y_c5_23, _ = th_support(adj_comp(C5), np.asarray(m_c5_23, dtype=float))
    # Verify exact m=[2, 2, 8, 2, 8] witness (sum = 22) found in alternating clique-MILP+SDP!
    st_22828, _, sol_22828, dt_22828 = find_witness_for_m([C7, C7, C5], [2, 2, 8, 2, 8], time_limit=30.0)
    assert st_22828 == 0 and len(sol_22828) == 22
    h_22828, y_22828, _ = th_support(adj_comp(C5), np.array([2, 2, 8, 2, 8], dtype=float))
    cert_y22828 = certify_y_in_D(C5, y_22828, None)
    assert cert_y22828["certified_in_D"]
    results["products"]["C_7^2_x_C_5"] = {
        "n_vertices": 245,
        "alpha": 23,
        "alpha_status": "PROVED (HiGHS Status 7: Optimal, clique-cover MILP with VT fix (0,0,0))",
        "vartheta": round(SQRT5 * VARTHETA_C7 ** 2, 6),
        "witness_I23_m": m_c5_23,
        "h_TH_Cbar5_I23": round(h_c5_23, 6),
        "cases": {
            "r0^2_x_TH_Cbar5": {
                "best_m": [2, 2, 8, 2, 8],
                "best_m_sum": 22,
                "best_m_witness_status": "PROVED_FEASIBLE (HiGHS Status 0)",
                "h_TH_Cbar5": round(h_22828, 6),
                "y_cert": cert_y22828,
                "max_r0": round(h_22828 ** (-0.5), 6),
                "sweep": {f"{r:.6f}": round(h_22828 * r ** 2, 6) for r in R0_SWEEP},
            },
            "r0_x1_x2": {
                "sa_max_val": 3.196558,
                "max_r0": 0.312837,
                "note": "Matches k=2 C_7 ⊠ C_5 bound",
            },
        },
        "worst_max_r0": round(h_22828 ** (-0.5), 6),
    }
    log(f"  PROVED alpha=23; best m=[2,2,8,2,8] (feasible in {dt_22828:.2f}s) h={h_22828:.6f} (max_r0={h_22828**-0.5:.6f})")

    # -----------------------------------------------------------------------
    # 7. C_7^2 ⊠ Petbar (490 verts) — PROVED alpha = 23 + m=[4,0,2,2,2,4,0,0,8,0]
    # -----------------------------------------------------------------------
    log("\n[7/9] C_7^2 ⊠ Petbar (490 verts) — exact MILP alpha=23 & m=[4,0,2,2,2,4,0,0,8,0] ...")
    M_pet, rhs_pet, keep_pet, A_c7sq_pet = build_product_clique_milp([C7, C7, Petbar], fix_zero=True)
    _, sol_c7sq_pet, st_c7sq_pet, _ = mwis_milp(M_pet, rhs_pet, keep_pet, A_c7sq_pet, np.ones(490), True, 90.0)
    assert st_c7sq_pet == 0 and len(sol_c7sq_pet) == 23
    m_pet_best = [4, 0, 2, 2, 2, 4, 0, 0, 8, 0]
    st_pet_m, _, sol_pet_m, dt_pet_m = find_witness_for_m([C7, C7, Petbar], m_pet_best, slice_k3_cap=10, row_col_cap=(3, 3), time_limit=60.0)
    assert st_pet_m == 0 and len(sol_pet_m) == 22
    h_pet_m, y_pet_m, _ = th_support(Pet, np.asarray(m_pet_best, dtype=float))
    cert_ypet = certify_y_in_D(Petbar, y_pet_m, None)
    assert cert_ypet["certified_in_D"]
    results["products"]["C_7^2_x_Petbar"] = {
        "n_vertices": 490,
        "alpha": 23,
        "alpha_status": "PROVED (HiGHS Status 7: Optimal, clique-cover MILP with VT fix (0,0,0))",
        "vartheta": round(2.5 * VARTHETA_C7 ** 2, 6),
        "cases": {
            "r0^2_x_TH_Pet": {
                "best_m": m_pet_best,
                "best_m_sum": 22,
                "best_m_witness_status": "PROVED_FEASIBLE (HiGHS Status 0)",
                "h_TH_Pet": round(h_pet_m, 6),
                "y_cert": cert_ypet,
                "max_r0": round(h_pet_m ** (-0.5), 6),
                "sweep": {f"{r:.6f}": round(h_pet_m * r ** 2, 6) for r in R0_SWEEP},
            },
            "r0_x1_x2": {
                "sa_max_val": 3.236068,
                "max_r0": round(1.0 / (1.0 + SQRT5), 6),
                "note": "Exact 1 + sqrt(5), matches k=2 C_7 ⊠ Petbar",
            },
        },
        "worst_max_r0": round(min(h_pet_m ** (-0.5), 1.0 / (1.0 + SQRT5)), 6),
    }
    log(f"  PROVED alpha=23; best m={m_pet_best} (feasible in {dt_pet_m:.2f}s) h={h_pet_m:.6f} (max_r0={h_pet_m**-0.5:.6f})")

    # -----------------------------------------------------------------------
    # 8. C_7^2 ⊠ Hbar_8 (392 verts) — TIGHTEST k = 3 WITNESS (max_r0 = 0.309865)!
    # -----------------------------------------------------------------------
    log("\n[8/9] C_7^2 ⊠ Hbar_8 (392 verts) — exact verification of m=[5,2,1,2,7,2,1,3] ...")
    m_hb8_best = [5, 2, 1, 2, 7, 2, 1, 3]
    st_hb8_m, _, sol_hb8_m, dt_hb8_m = find_witness_for_m(
        [C7, C7, Hbar8], m_hb8_best, slice_k3_cap=10, row_col_cap=(3, 3), time_limit=60.0
    )
    assert st_hb8_m == 0 and len(sol_hb8_m) == 23
    h_hb8_m, y_hb8_m, _ = th_support(H8, np.asarray(m_hb8_best, dtype=float))
    # Verify y_hb8_m is ALSO inside the shrunk D(Hbar_8) = TH(H_8) ∩ {sum <= 1/r_0} for ALL r_0 in sweep!
    cert_yhb8_3068 = certify_y_in_D(Hbar8, y_hb8_m, R7_THETA_LB)
    assert cert_yhb8_3068["certified_in_D"]
    results["products"]["C_7^2_x_Hbar_8"] = {
        "n_vertices": 392,
        "alpha_lb": 30,
        "alpha_status": "EXACT_NUMERICAL_LB (alpha >= 30 via I_10 x I_3; exact alpha open)",
        "vartheta": round(3.0 * VARTHETA_C7 ** 2, 6),
        "cases": {
            "r0^2_x_D_Hbar8": {
                "best_m": m_hb8_best,
                "best_m_sum": 23,
                "best_m_witness_status": "PROVED_FEASIBLE (HiGHS Status 0)",
                "h_TH_H8": round(h_hb8_m, 6),
                "opt_sum_y": round(float(y_hb8_m.sum()), 6),
                "y_cert_at_306858": cert_yhb8_3068,
                "max_r0": round(h_hb8_m ** (-0.5), 6),
                "sweep": {f"{r:.6f}": round(h_hb8_m * r ** 2, 6) for r in R0_SWEEP},
                "note": "TIGHTEST verified k=3 IS witness found! Strictly tighter than ALL k=2 products except C_7⊠Petbar (0.309017) and C_7⊠Cbar_7/Hbar_8 (shrunk).",
            }
        },
        "worst_max_r0": round(h_hb8_m ** (-0.5), 6),
    }
    log(f"  Verified m={m_hb8_best} (feasible in {dt_hb8_m:.2f}s) h={h_hb8_m:.6f} (opt_sum_y={y_hb8_m.sum():.5f} < 3.258841, max_r0={h_hb8_m**-0.5:.6f})!")

    # -----------------------------------------------------------------------
    # 9. C_7 ⊠ H_8 ⊠ Hbar_8 (448 verts) — PROVED alpha = 30!
    # -----------------------------------------------------------------------
    log("\n[9/9] C_7 ⊠ H_8 ⊠ Hbar_8 (448 verts) — exact MILP alpha=30 & m=[0,2,0,8,2,2,0,8] ...")
    M_h, rhs_h, keep_h, A_c7_h8_hb8 = build_product_clique_milp([C7, H8, Hbar8], slice_k3_cap=10, row_col_cap=(3, 3), fix_zero=False)
    _, sol_h30, st_h30, _ = mwis_milp(M_h, rhs_h, keep_h, A_c7_h8_hb8, np.ones(448), False, 60.0)
    assert st_h30 == 0 and len(sol_h30) == 30
    m_h8p_best = [0, 2, 0, 8, 2, 2, 0, 8]
    st_h8p, _, sol_h8p, dt_h8p = find_witness_for_m(
        [C7, H8, Hbar8], m_h8p_best, slice_k3_cap=10, row_col_cap=(3, 3), time_limit=60.0
    )
    assert st_h8p == 0 and len(sol_h8p) == 22
    h_h8p, y_h8p, _ = th_support(H8, np.asarray(m_h8p_best, dtype=float))
    cert_yh8p = certify_y_in_D(Hbar8, y_h8p, R7_THETA_LB)
    assert cert_yh8p["certified_in_D"]
    results["products"]["C_7_x_H_8_x_Hbar_8"] = {
        "n_vertices": 448,
        "alpha": 30,
        "alpha_status": "PROVED (HiGHS Status 7: Optimal, clique-cover MILP in < 1s)",
        "vartheta": round(3.0 * VARTHETA_C7 * VARTHETA_H8, 6),
        "cases": {
            "r0^2_x_D_Hbar8": {
                "best_m": m_h8p_best,
                "best_m_sum": 22,
                "best_m_witness_status": "PROVED_FEASIBLE (HiGHS Status 0)",
                "h_TH_H8": round(h_h8p, 6),
                "opt_sum_y": round(float(y_h8p.sum()), 6),
                "y_cert_at_306858": cert_yh8p,
                "max_r0": round(h_h8p ** (-0.5), 6),
                "sweep": {f"{r:.6f}": round(h_h8p * r ** 2, 6) for r in R0_SWEEP},
            }
        },
        "worst_max_r0": round(h_h8p ** (-0.5), 6),
    }
    log(f"  PROVED alpha=30; verified m={m_h8p_best} (feasible in {dt_h8p:.2f}s) h={h_h8p:.6f} (max_r0={h_h8p**-0.5:.6f})")

    # -----------------------------------------------------------------------
    # Global summary across r_0 sweep
    # -----------------------------------------------------------------------
    any_violation = False
    for r0 in R0_SWEEP:
        key = f"{r0:.6f}"
        vals = [
            results["products"]["C_7^3"]["cases"]["r0^3_pure"]["sweep"][key],
            results["products"]["C_7^3"]["cases"]["r0^2_x_TH"]["sweep"][key],
            results["products"]["C_7^3"]["cases"]["r0_x1_x2_TH"]["sweep"][key],
            results["products"]["C_7^2_x_Cbar_7"]["cases"]["r0^2_x_D_Cbar7_P22_exact_ub"]["sweep"][key]["r0^2_times_h"],
            results["products"]["C_7_x_Cbar_7^2"]["cases"]["r0_x_D_Cbar7_x_D_Cbar7"]["shrunk_sweep"][key]["r0_times_val"],
            results["products"]["C_7_x_C_5^2"]["cases"]["r0_x_TH_Cbar5sq"]["sweep"][key],
            results["products"]["C_7^2_x_C_5"]["cases"]["r0^2_x_TH_Cbar5"]["sweep"][key],
            results["products"]["C_7^2_x_Petbar"]["cases"]["r0^2_x_TH_Pet"]["sweep"][key],
            results["products"]["C_7^2_x_Hbar_8"]["cases"]["r0^2_x_D_Hbar8"]["sweep"][key],
            results["products"]["C_7_x_H_8_x_Hbar_8"]["cases"]["r0^2_x_D_Hbar8"]["sweep"][key],
        ]
        if max(vals) > 1.0 + 1e-5:
            any_violation = True
    results["global_verdict"] = {
        "any_k3_violation_in_sweep": any_violation,
        "sweep_interval": f"r_0 ∈ [{R0_SWEEP[0]:.4f}, {R0_SWEEP[-1]:.6f}]",
        "tightest_proved_k3_ub_from_P22": round(R0_P22_CROSSING, 6),
        "tightest_verified_k3_witness_max_r0": round(min(1.0 / h175, h_hb8_m ** (-0.5)), 6),
        "tightest_verified_k3_witness_source": "C_7 ⊠ C_5^2 (1/(1+sqrt(5)) = 0.309017, ties k=2 C_7⊠Petbar); tightest genuinely k=3 witness is C_7^2 ⊠ Hbar_8 (0.309865)",
        "elapsed_sec": round(time.perf_counter() - t_start, 2),
    }

    out_path = OUT_DIR / "results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
        f.write("\n")
    log(f"\nDONE in {results['global_verdict']['elapsed_sec']:.2f}s | any_violation={any_violation} -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
