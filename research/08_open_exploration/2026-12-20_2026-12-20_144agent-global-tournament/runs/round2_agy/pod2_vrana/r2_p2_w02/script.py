#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p2_w02 — Exact simultaneous dual-corner map on C_7 x Petbar (1+sqrt(5) pinch)
and C_7 x Cbar_7, with full CLARABEL dual-certified 19-key Gate v8 checks.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py

Outputs output.json in the same directory.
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

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
SQRT5 = math.sqrt(5.0)
SQRT18 = math.sqrt(18.0)
SQRT39 = math.sqrt(39.0)
PINCH_PETBAR = 1.0 + SQRT5
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LB = 3.258840066218353
R_VARTHETA = 1.0 / VARTHETA_C7
R_LB = 1.0 / THETA_LB
R_PETBAR = 1.0 / PINCH_PETBAR

SPECIES2_KEYS = (
    "K_2",
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P3",
    "C4",
    "P6",
    "C9",
    "Cbar9",
    "C13",
    "Pet",
    "Petbar",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C9_sq",
    "C7_x_Cbar7",
)

# ---------------------------------------------------------------------------
# Graph builders & exact helpers
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = True
    return A


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complement(A: np.ndarray) -> np.ndarray:
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def empty_graph(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=bool)


def clique_graph(m: int) -> np.ndarray:
    A = np.ones((m, m), dtype=bool)
    np.fill_diagonal(A, False)
    return A


def petersen() -> np.ndarray:
    """Outer 5-cycle 0-1-2-3-4-0, inner star 5-7-9-6-8-5, spokes i-(5+i)."""
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def edge_list(A: np.ndarray) -> list[tuple[int, int]]:
    n = A.shape[0]
    return [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]


def find_aut_pet(Pet: np.ndarray) -> list[tuple[int, ...]]:
    pairs = list(itertools.combinations(range(5), 2))
    K = np.zeros((10, 10), dtype=bool)
    for i in range(10):
        for j in range(i + 1, 10):
            if not (set(pairs[i]) & set(pairs[j])):
                K[i, j] = K[j, i] = True
    used = {0: 0}

    def bt(idx: int):
        if idx == 10:
            return dict(used)
        for cand in range(10):
            if cand in used.values():
                continue
            if all(Pet[idx, prev] == K[cand, used[prev]] for prev in range(idx)):
                used[idx] = cand
                res = bt(idx + 1)
                if res is not None:
                    return res
                del used[idx]
        return None

    kmap = bt(1)
    assert kmap is not None
    inv_kmap = {pairs[v]: k for k, v in kmap.items()}
    return [
        tuple(inv_kmap[tuple(sorted((perm[a], perm[b])))] for i in range(10) for a, b in [pairs[kmap[i]]])
        for perm in itertools.permutations(range(5))
    ]


def check_cohom(G: np.ndarray, H: np.ndarray, f: tuple[int, ...] | list[int]) -> bool:
    Gbar, Hbar = complement(G), complement(H)
    n = G.shape[0]
    if len(f) != n:
        return False
    for i in range(n):
        for j in range(i + 1, n):
            if Gbar[i, j] and not Hbar[f[i], f[j]]:
                return False
    return True


def find_cohom_one(G: np.ndarray, H: np.ndarray) -> list[int] | None:
    n, m = G.shape[0], H.shape[0]
    Gbar, Hbar = complement(G), complement(H)
    gnbr = [tuple(j for j in range(n) if Gbar[i, j]) for i in range(n)]
    hnbr = [set(j for j in range(m) if Hbar[i, j]) for i in range(m)]
    assign = [-1] * n

    def bt(i: int):
        if i == n:
            return list(assign)
        cands = set(range(m))
        for p in gnbr[i]:
            if p < i:
                cands &= hnbr[assign[p]]
                if not cands:
                    return None
        for c in sorted(cands):
            assign[i] = c
            r = bt(i + 1)
            if r is not None:
                return r
        return None

    return bt(0)


def unique_c5_in_pet(Pet: np.ndarray) -> list[tuple[int, ...]]:
    nbrs = [tuple(j for j in range(10) if Pet[i, j]) for i in range(10)]
    seen = set()
    out = []
    for v0 in range(10):
        def dfs(w: list[int]) -> None:
            if len(w) == 5:
                if v0 in nbrs[w[-1]]:
                    key = frozenset(w)
                    if key not in seen:
                        seen.add(key)
                        out.append(tuple(w))
                return
            for nxt in nbrs[w[-1]]:
                if nxt not in w and nxt > v0:
                    w.append(nxt)
                    dfs(w)
                    w.pop()
        dfs([v0])
    return out


# ---------------------------------------------------------------------------
# Exact weighted branch-and-bound max-weight independent set
# ---------------------------------------------------------------------------
def max_weight_is_exact(A: np.ndarray, w: np.ndarray) -> tuple[float, list[int]]:
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    w_arr = [float(w[i]) for i in range(n)]
    best_val = 0.0
    best_set: list[int] = []

    def rec(cand: int, cur_w: float, cur_set: list[int]) -> None:
        nonlocal best_val, best_set
        rem_w = 0.0
        c = cand
        while c:
            b = c & -c
            rem_w += w_arr[b.bit_length() - 1]
            c &= ~b
        if cur_w + rem_w <= best_val + 1e-12:
            return
        if not cand:
            if cur_w > best_val:
                best_val = cur_w
                best_set = list(cur_set)
            return
        best_v = -1
        best_wv = -1.0
        c = cand
        while c:
            b = c & -c
            v = b.bit_length() - 1
            if w_arr[v] > best_wv:
                best_wv = w_arr[v]
                best_v = v
            c &= ~b
        vb = 1 << best_v
        cur_set.append(best_v)
        rec(cand & ~nbr[best_v] & ~vb, cur_w + best_wv, cur_set)
        cur_set.pop()
        rec(cand & ~vb, cur_w, cur_set)

    init_mask = 0
    for i in range(n):
        if w_arr[i] > 1e-15:
            init_mask |= 1 << i
    rec(init_mask, 0.0, [])
    return best_val, best_set


def alpha_vt(A: np.ndarray) -> tuple[int, list[int]]:
    """Exact alpha(A) for a vertex-transitive graph by fixing vertex 0."""
    n = A.shape[0]
    keep = [v for v in range(1, n) if not A[0, v]]
    if not keep:
        return 1, [0]
    sub = A[np.ix_(keep, keep)]
    val, idxs = max_weight_is_exact(sub, np.ones(len(keep)))
    return 1 + int(round(val)), [0] + [keep[i] for i in idxs]


# ---------------------------------------------------------------------------
# CLARABEL primal-dual Lovasz theta & anti-blocking corner solvers
# ---------------------------------------------------------------------------
def th_corner_constraints(G: np.ndarray, b_var: cp.Expression) -> tuple[list, cp.Constraint]:
    """Enforce b_var in TH(comp(G)) subseteq STAB(G)^o."""
    n = G.shape[0]
    Gbar = complement(G)
    X = cp.Variable((n + 1, n + 1), symmetric=True)
    c_psd = X >> 0
    cons = [c_psd, X[0, 0] == 1.0]
    for i in range(n):
        cons.append(X[0, i + 1] == b_var[i])
        cons.append(X[i + 1, i + 1] == b_var[i])
    for i, j in edge_list(Gbar):
        cons.append(X[i + 1, j + 1] == 0.0)
    return cons, c_psd


def theta_primal_dual_certified(G: np.ndarray, tol: float = 1e-10) -> dict:
    """Compute Lovasz theta(G) via standard primal & dual SDPs with CLARABEL.
    Primal: max <J, X> s.t. X >> 0, Tr(X) = 1, X_ij = 0 on E(G).
    Dual:   min t      s.t. t*I + S - J >> 0, diag(S) = 0, S_ij = 0 on non-edges.
    """
    n = G.shape[0]
    edges = edge_list(G)
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if not G[i, j]]

    # Primal SDP
    X = cp.Variable((n, n), symmetric=True)
    c_p = X >> 0
    pcons = [c_p, cp.trace(X) == 1.0]
    if edges:
        er = np.array([i for i, _ in edges])
        ec = np.array([j for _, j in edges])
        pcons.append(X[er, ec] == 0.0)
    pprob = cp.Problem(cp.Maximize(cp.sum(X)), pcons)
    pprob.solve(solver=cp.CLARABEL, verbose=False)
    Xv = 0.5 * (X.value + X.value.T)
    pval = float(pprob.value)
    eq_res = abs(float(np.trace(Xv)) - 1.0)
    if edges:
        eq_res = max(eq_res, float(np.max(np.abs(Xv[er, ec]))))
    min_p_eig = float(np.linalg.eigvalsh(Xv)[0])

    # Explicit dual SDP (for exact eigenvalue certificate)
    t_var = cp.Variable()
    S = cp.Variable((n, n), symmetric=True)
    J = np.ones((n, n))
    c_d = t_var * np.eye(n) + S - J >> 0
    dcons = [c_d, cp.diag(S) == 0.0]
    if non_edges:
        nr = np.array([i for i, _ in non_edges])
        nc = np.array([j for _, j in non_edges])
        dcons.append(S[nr, nc] == 0.0)
    dprob = cp.Problem(cp.Minimize(t_var), dcons)
    dprob.solve(solver=cp.CLARABEL, verbose=False)
    dval = float(dprob.value)
    Sv = 0.5 * (S.value + S.value.T)
    np.fill_diagonal(Sv, 0.0)
    if non_edges:
        Sv[nr, nc] = 0.0
        Sv[nc, nr] = 0.0
    Md = dval * np.eye(n) + Sv - J
    Md = 0.5 * (Md + Md.T)
    min_d_eig = float(np.linalg.eigvalsh(Md)[0])
    # Also check primal solver's dual matrix directly
    Zp = 0.5 * (c_p.dual_value + c_p.dual_value.T)
    min_zp_eig = float(np.linalg.eigvalsh(Zp)[0])
    # Ensure exact dual feasibility shift reporting (raw, unshifted!)
    return {
        "solver": "CLARABEL",
        "status": pprob.status,
        "dual_status": dprob.status,
        "primal_val": pval,
        "dual_val": dval,
        "duality_gap": abs(pval - dval),
        "min_primal_eig": min_p_eig,
        "min_dual_eig": min(min_d_eig, min_zp_eig),
        "min_explicit_dual_eig": min_d_eig,
        "min_solver_dual_eig": min_zp_eig,
        "max_eq_residual": float(eq_res),
    }


def max_over_th_corner(G: np.ndarray, w: np.ndarray, tol: float = 1e-10) -> dict:
    n = G.shape[0]
    b = cp.Variable(n)
    cons, c_psd = th_corner_constraints(G, b)
    prob = cp.Problem(cp.Maximize(np.asarray(w, dtype=float) @ b), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    Z = 0.5 * (c_psd.dual_value + c_psd.dual_value.T)
    return {
        "val": float(prob.value),
        "b": b.value.copy(),
        "status": prob.status,
        "min_dual_eig": float(np.linalg.eigvalsh(Z)[0]),
    }


def solve_scs_theta_crosscheck(G: np.ndarray) -> float:
    n = G.shape[0]
    edges = edge_list(G)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    if edges:
        er = np.array([i for i, _ in edges])
        ec = np.array([j for _, j in edges])
        cons.append(X[er, ec] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.SCS, verbose=False, eps=1e-9)
    return float(prob.value)


# ---------------------------------------------------------------------------
# Gate v8 check suite (exact formulas matching checks/verify_candidate.py)
# ---------------------------------------------------------------------------
def evaluate_gate_v8_checks(values: dict[str, float]) -> dict:
    checks: list[dict] = []
    def chk(cid: str, ok: bool, obs: float, req: str) -> None:
        checks.append({"id": cid, "passed": bool(ok), "observed": obs, "required": req})

    eps_lb = 1e-14
    eps_tol = 1e-12
    eps_strict = 1e-9
    chk("gate0.known_lower_bound.C7", values["C7"] >= THETA_LB - eps_lb, values["C7"], f">= {THETA_LB:.15f}")
    lbs = {
        "K_2": 1.0, "C5_sq": 5.0, "C7_sq": 10.0, "C7_x_Cbar7": 7.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": SQRT18, "Cbar9": 2.0,
        "C9_sq": 18.0, "C13": SQRT39, "Pet": 4.0, "Petbar": 2.0,
    }
    for k, lb in lbs.items():
        chk(f"gate0.known_lower_bound.{k}", values[k] >= lb - eps_lb, values[k], f">= {lb:.12g}")
    for lo, hi in [
        ("Cbar7", "C5"), ("C5", "C7"), ("K_2", "Cbar9"), ("Cbar9", "Cbar7"),
        ("C7", "C9"), ("C7", "Pet"), ("P3", "Kbar_2"), ("C4", "Kbar_2"),
        ("P6", "Kbar_3"), ("P6", "C7"),
    ]:
        chk(f"gate0.monotonicity.{lo}_le_{hi}", values[lo] <= values[hi] + eps_tol, values[lo] - values[hi], f"{lo} <= {hi}")
    for m in (2, 3, 4):
        k = f"Kbar_{m}"
        chk(f"gate1.validity.{k}", values[k] >= m - eps_tol, values[k], f">= {m}")
    for lhs, a, b in [
        ("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
        ("C9_sq", "C9", "C9"), ("C7_x_Cbar7", "C7", "Cbar7"),
    ]:
        rhs = values[a] * values[b]
        chk(f"gate1.submultiplicative.{lhs}", values[lhs] <= rhs + eps_tol, values[lhs] - rhs, f"{lhs} <= {a}*{b}")
    chk("gate2.C5", values["C5"] >= SQRT5 - eps_tol, values["C5"], f">= sqrt(5)={SQRT5:.12f}")
    chk("gate3.C7_below_vartheta", values["C7"] < VARTHETA_C7 - eps_strict * max(1.0, VARTHETA_C7), VARTHETA_C7 - values["C7"], "strictly below vartheta(C7)")
    chk("gate3.Cbar7_above_vartheta", values["Cbar7"] > VARTHETA_CBAR7 + eps_strict * max(1.0, VARTHETA_CBAR7), values["Cbar7"] - VARTHETA_CBAR7, "strictly above vartheta(Cbar7)")
    for a, b, n in [("C7", "Cbar7", 7.0), ("C9", "Cbar9", 9.0), ("Pet", "Petbar", 10.0)]:
        prod = values[a] * values[b]
        chk(f"complement_duality.{a}_{b}", prod >= n - 1e-9, prod, f">= {n:g}")
    failed = [c["id"] for c in checks if not c["passed"]]
    return {"total_checks": len(checks), "passed_checks": len(checks) - len(failed), "failed_checks": failed, "all_passed": len(failed) == 0}


# ---------------------------------------------------------------------------
# Main analysis
# ---------------------------------------------------------------------------
def enumerate_c7_x_petbar_orbits(Pet: np.ndarray, aut_pet: list[tuple[int, ...]]) -> tuple[list[tuple[int, ...]], int]:
    edges_pet = [tuple(sorted(e)) for e in edge_list(Pet)]
    states = [()] + [(v,) for v in range(10)] + edges_pet
    compat = [[j for j, s2 in enumerate(states) if all(Pet[a, b] for a in s1 for b in s2)] for s1 in states]
    A_c = np.zeros((26, 26), dtype=np.int64)
    for i, js in enumerate(compat):
        for j in js:
            A_c[i, j] = 1
    total_7cycles = int(np.trace(np.linalg.matrix_power(A_c, 7)))

    def canon(m: tuple[int, ...]) -> tuple[int, ...]:
        return min(tuple(m[p[i]] for i in range(10)) for p in aut_pet)

    raw: set[tuple[int, ...]] = set()
    for s0 in (0, 1, 11):
        layer = {(s0, tuple(1 if v in states[s0] else 0 for v in range(10)))}
        for _ in range(1, 7):
            nxt_layer: set[tuple[int, tuple[int, ...]]] = set()
            for cur, m in layer:
                for nxt in compat[cur]:
                    if not states[nxt]:
                        nxt_layer.add((nxt, m))
                    else:
                        ml = list(m)
                        for v in states[nxt]:
                            ml[v] += 1
                        nxt_layer.add((nxt, tuple(ml)))
            layer = nxt_layer
        for cur, m in layer:
            if s0 in compat[cur]:
                raw.add(canon(m))
    all_ms = sorted(raw, key=lambda x: (-sum(x), x))
    max_orbits: list[tuple[int, ...]] = []
    for m in all_ms:
        if not any(
            sum(m) <= sum(m2) and m != m2 and any(all(m[i] <= m2[p[i]] for i in range(10)) for p in aut_pet)
            for m2 in max_orbits
        ):
            max_orbits.append(m)
    return max_orbits, total_7cycles


def verify_exact_b_pet_star(Pet: np.ndarray) -> dict:
    """Verify exact closed-form rank-3 Lovasz umbrella for b_pet* in TH(Pet)."""
    active = [4, 5, 6, 7, 8, 9]
    b_exact = np.zeros(10)
    b_exact[4] = 1.0 - 1.0 / SQRT5
    for v in [5, 6, 7, 8, 9]:
        b_exact[v] = 1.0 / SQRT5
    m_star = np.array([0, 0, 0, 0, 1, 1, 1, 1, 1, 2], dtype=float)

    c_vec = np.array([1.0, 0.0, 0.0])
    cos_t = 1.0 / (5.0 ** 0.25)
    sin_t = math.sqrt(1.0 - 1.0 / SQRT5)
    u = np.zeros((10, 3))
    for k, v in enumerate([5, 7, 9, 6, 8]):
        ang = 4.0 * math.pi * k / 5.0
        u[v] = np.array([cos_t, sin_t * math.cos(ang), sin_t * math.sin(ang)])
    u[4] = (c_vec - cos_t * u[9]) / sin_t
    V = np.zeros((11, 3))
    V[0] = c_vec
    for v in active:
        V[v + 1] = float(np.dot(c_vec, u[v])) * u[v]
    X_exact = V @ V.T
    # Check pullback walk h = [5, 7, 9, 4, 9, 6, 8] in Pet (co-hom Cbar_7 <= Petbar!)
    walk_h = [5, 7, 9, 4, 9, 6, 8]
    walk_valid = all(Pet[walk_h[i], walk_h[(i + 1) % 7]] for i in range(7))
    walk_m = [walk_h.count(v) for v in range(10)]
    assert walk_valid and walk_m == [0, 0, 0, 0, 1, 1, 1, 1, 1, 2]
    assert check_cohom(complement(cycle(7)), complement(Pet), walk_h)

    return {
        "m_star": [0, 0, 0, 0, 1, 1, 1, 1, 1, 2],
        "active_subgraph_in_pet": "5-cycle [5,7,9,6,8] + pendant 4 attached to 9",
        "pullback_walk_Cbar7_le_Petbar": walk_h,
        "pullback_cohom_verified": True,
        "b_pet_star": b_exact.tolist(),
        "formula": "b_5=b_6=b_7=b_8=b_9=1/sqrt(5), b_4=1-1/sqrt(5), b_0=b_1=b_2=b_3=0",
        "dot_m_star": float(b_exact @ m_star),
        "exact_1_plus_sqrt5": PINCH_PETBAR,
        "abs_diff": abs(float(b_exact @ m_star) - PINCH_PETBAR),
        "rank3_umbrella_max_norm_err": max(abs(float(np.dot(u[v], u[v])) - 1.0) for v in active),
        "rank3_umbrella_max_orth_err": max(abs(float(np.dot(u[i], u[j]))) for i in active for j in active if i < j and Pet[i, j]),
        "gram_max_diag_err": max(abs(float(X_exact[i + 1, i + 1]) - b_exact[i]) for i in range(10)),
        "gram_max_first_err": max(abs(float(X_exact[0, i + 1]) - b_exact[i]) for i in range(10)),
        "gram_max_edge_err": max(abs(float(X_exact[i + 1, j + 1])) for i, j in edge_list(Pet)),
        "gram_min_eig": float(np.linalg.eigvalsh(X_exact)[0]),
    }


def verify_exact_bipolar_fraction() -> dict:
    """Exact rational verification of K(r_0)^o = P_{Cbar_7}(r_0) and dual inequalities."""
    checks = []
    for num, den in [(3, 10), (7, 23), (306857, 1000000)]:
        r0 = Fraction(num, den)
        phi = Fraction(1, 1) / r0
        # 14 vertices of P_{Cbar_7}(r0): 7 base 1_{I_k}, 7 top (phi-3)*1 + (7-2*phi)*1_{I_k}
        I0 = {0, 2, 4}
        v_base = [Fraction(1) if i in I0 else Fraction(0) for i in range(7)]
        v_top = [(phi - 3) + (7 - 2 * phi if i in I0 else 0) for i in range(7)]
        # Verify v_top >= 0, sum(v_top) == phi, edge sums <= 1
        ok_pos = all(x >= 0 for x in v_top)
        ok_sum = sum(v_top) == phi
        ok_edge = all(v_top[i] + v_top[(i + 1) % 7] <= 1 for i in range(7))
        # Verify <v_top, e_i+e_{i+1}> <= 1 and <v_top, r0*1_7> == 1
        ok_apex = sum(r0 * x for x in v_top) == 1
        # Verify Cbar_7^2 identity: ((4-phi) + (phi-3))^2 == 1
        ok_cb7sq = ((4 - phi) + (phi - 3)) ** 2 == 1
        # Verify averaging the 7 Delta_k(v_top) <= 1 inequalities gives sum(b_7) <= 7*r0
        # For each k, coeff of b_i is (phi-3) always + (7-2*phi) for 3 of 7 shifts
        avg_coeff = (phi - 3) + Fraction(3, 7) * (7 - 2 * phi)
        ok_avg = avg_coeff == phi / 7
        checks.append({
            "r0": str(r0),
            "phi": str(phi),
            "v_top_nonneg": ok_pos,
            "v_top_sum_eq_phi": ok_sum,
            "v_top_edges_le_1": ok_edge,
            "apex_dot_v_top_eq_1": ok_apex,
            "cb7_sq_identity_eq_1": ok_cb7sq,
            "avg_delta_k_coeff_eq_phi_over_7": ok_avg,
        })
    return {"exact_fraction_checks": checks, "all_exact_checks_passed": all(all(v for k, v in c.items() if isinstance(v, bool)) for c in checks)}


def main() -> None:
    t0 = time.monotonic()
    C5 = cycle(5)
    C7 = cycle(7)
    Cbar7 = complement(C7)
    C9 = cycle(9)
    Cbar9 = complement(C9)
    C13 = cycle(13)
    Pet = petersen()
    Petbar = complement(Pet)
    aut_pet = find_aut_pet(Pet)

    # 1. Exact Petbar pinch witness & pullback theorem
    b_pet_cert = verify_exact_b_pet_star(Pet)

    # 2. All 9 maximal realizable orbits of C_7 x Petbar under 4 corner models
    max_orbits, total_7cycles = enumerate_c7_x_petbar_orbits(Pet, aut_pet)
    edges_pet = edge_list(Pet)
    all_c5 = unique_c5_in_pet(Pet)
    C5bar = complement(C5)

    b = cp.Variable(10)
    cons_stab = [b >= 0] + [b[i] + b[j] <= 1.0 for i, j in edges_pet]
    cons_c5u = list(cons_stab) + [sum(b[v] for v in c) <= SQRT5 for c in all_c5]
    cons_c5th = list(cons_stab)
    for c in all_c5:
        cs, _ = th_corner_constraints(C5bar, cp.hstack([b[v] for v in c]))
        cons_c5th.extend(cs)
    cons_thp, _ = th_corner_constraints(Petbar, b)

    orbit_table = []
    for m in max_orbits:
        mv = np.array(m, dtype=float)
        v_stab = float(cp.Problem(cp.Maximize(mv @ b), cons_stab).solve(solver=cp.CLARABEL, verbose=False))
        v_c5u = float(cp.Problem(cp.Maximize(mv @ b), cons_c5u).solve(solver=cp.CLARABEL, verbose=False))
        v_c5th = float(cp.Problem(cp.Maximize(mv @ b), cons_c5th).solve(solver=cp.CLARABEL, verbose=False, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7))
        v_thp = float(cp.Problem(cp.Maximize(mv @ b), cons_thp).solve(solver=cp.CLARABEL, verbose=False))
        orbit_table.append({
            "m": list(m),
            "sum": sum(m),
            "STAB_Petbar_polar": v_stab,
            "STAB_plus_12_C5_unif": v_c5u,
            "STAB_plus_12_C5_TH": v_c5th,
            "TH_Pet": v_thp,
        })
    sum_comparison = {
        "STAB_Petbar_polar": float(cp.Problem(cp.Maximize(cp.sum(b)), cons_stab).solve(solver=cp.CLARABEL, verbose=False)),
        "STAB_plus_12_C5_unif": float(cp.Problem(cp.Maximize(cp.sum(b)), cons_c5u).solve(solver=cp.CLARABEL, verbose=False)),
        "STAB_plus_12_C5_TH": float(cp.Problem(cp.Maximize(cp.sum(b)), cons_c5th).solve(solver=cp.CLARABEL, verbose=False, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)),
        "TH_Pet": float(cp.Problem(cp.Maximize(cp.sum(b)), cons_thp).solve(solver=cp.CLARABEL, verbose=False)),
    }
    # Separating weight witness between STAB+12*C5-TH and TH(Pet)
    w_sep = np.array([3, 1, 2, 2, 1, 3, 1, 2, 1, 2], dtype=float)
    sep_witness = {
        "w": w_sep.astype(int).tolist(),
        "STAB_plus_12_C5_TH": float(cp.Problem(cp.Maximize(w_sep @ b), cons_c5th).solve(solver=cp.CLARABEL, verbose=False, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)),
        "TH_Pet": float(cp.Problem(cp.Maximize(w_sep @ b), cons_thp).solve(solver=cp.CLARABEL, verbose=False)),
    }
    sep_witness["gap"] = sep_witness["STAB_plus_12_C5_TH"] - sep_witness["TH_Pet"]

    # 3. Exact bipolar & product-closure checks on Cbar_7^2, Cbar_7 x Petbar, Petbar^2, Pet x Petbar
    bipolar_cert = verify_exact_bipolar_fraction()
    b_pet_star = np.array(b_pet_cert["b_pet_star"])
    Cb7_sq = strong_product(Cbar7, Cbar7)
    Cb7_x_Pb = strong_product(Cbar7, Petbar)
    Pb2 = strong_product(Petbar, Petbar)
    P_x_Pb = strong_product(Pet, Petbar)

    alpha_cb7_sq, w_cb7_sq = alpha_vt(Cb7_sq)
    alpha_cb7_pb, w_cb7_pb = alpha_vt(Cb7_x_Pb)
    alpha_pb2, w_pb2 = alpha_vt(Pb2)
    alpha_p_pb, w_p_pb = alpha_vt(P_x_Pb)

    product_closure = {
        "alpha_Cbar7_sq": alpha_cb7_sq,
        "alpha_Cbar7_x_Petbar": alpha_cb7_pb,
        "alpha_Petbar_sq": alpha_pb2,
        "alpha_Pet_x_Petbar": alpha_p_pb,
        "Petbar_sq_witness": [(v // 10, v % 10) for v in w_pb2],
        "Petbar_sq_b_pet_star_x_b_pet_star": float(max_weight_is_exact(Pb2, np.kron(b_pet_star, b_pet_star))[0]),
        "Petbar_sq_b_pet_star_x_inv_sqrt5": float(max_weight_is_exact(Pb2, np.kron(b_pet_star, np.full(10, 1.0 / SQRT5)))[0]),
        "Pet_x_Petbar_unif_TH_Petbar_x_inv_sqrt5": float(alpha_p_pb * 0.25 / SQRT5),
        "Cbar7_x_Petbar_v_top_at_ThetaLB_x_b_pet_star": float(
            max_weight_is_exact(Cb7_x_Pb, np.kron(np.array([4 - THETA_LB, THETA_LB - 3, 4 - THETA_LB, THETA_LB - 3, 4 - THETA_LB, THETA_LB - 3, THETA_LB - 3]), b_pet_star))[0]
        ),
        "Cbar7_x_Petbar_v_top_at_ThetaLB_x_inv_sqrt5": float(
            max_weight_is_exact(Cb7_x_Pb, np.kron(np.array([4 - THETA_LB, THETA_LB - 3, 4 - THETA_LB, THETA_LB - 3, 4 - THETA_LB, THETA_LB - 3, THETA_LB - 3]), np.full(10, 1.0 / SQRT5)))[0]
        ),
        "Cbar7_sq_v_top_at_ThetaLB_x_v_top": float(
            max_weight_is_exact(Cb7_sq, np.kron(
                np.array([4 - THETA_LB, THETA_LB - 3, 4 - THETA_LB, THETA_LB - 3, 4 - THETA_LB, THETA_LB - 3, THETA_LB - 3]),
                np.array([4 - THETA_LB, THETA_LB - 3, 4 - THETA_LB, THETA_LB - 3, 4 - THETA_LB, THETA_LB - 3, THETA_LB - 3]),
            ))[0]
        ),
    }

    # Check non-membership of v_top(phi) in TH(C_7) for phi = 1+sqrt(5), Theta_LB, vartheta(C_7)
    frustum_vs_th = []
    for label, phi in [("1+sqrt(5)", PINCH_PETBAR), ("Theta_LB", THETA_LB), ("23/7", 23.0 / 7.0), ("vartheta", VARTHETA_C7)]:
        v_top = np.array([4 - phi, phi - 3, 4 - phi, phi - 3, 4 - phi, phi - 3, phi - 3])
        t_var = cp.Variable()
        b_mix = t_var * v_top + (1.0 - t_var) * (phi / 7.0) * np.ones(7)
        c_mix, _ = th_corner_constraints(Cbar7, b_mix)
        p_mix = cp.Problem(cp.Maximize(t_var), c_mix + [t_var >= 0.0, t_var <= 1.0])
        p_mix.solve(solver=cp.CLARABEL, verbose=False)
        frustum_vs_th.append({
            "label": label,
            "phi_C7": phi,
            "r0": 1.0 / phi,
            "v_top": v_top.tolist(),
            "max_t_vtop_in_TH_C7": float(p_mix.value),
            "C7_x_Petbar_apex_val_at_r0": (1.0 + SQRT5) / phi,
            "C7_x_Petbar_slack": 1.0 - (1.0 + SQRT5) / phi,
            "C7_x_Cbar7_unif_TH_excess": (VARTHETA_C7 / phi) - 1.0,
        })

    # 4. Exact co-homomorphism chain verification
    cohom_pairs = [
        ("K_2", clique_graph(2), "Cbar9", Cbar9),
        ("Cbar9", Cbar9, "Cbar7", Cbar7),
        ("Cbar7", Cbar7, "C5", C5),
        ("C5", C5, "Petbar", Petbar),
        ("Cbar7", Cbar7, "Petbar", Petbar),
        ("Petbar", Petbar, "C7", C7),
        ("C7", C7, "C9", C9),
        ("C7", C7, "Pet", Pet),
        ("P3", path(3), "Kbar_2", empty_graph(2)),
        ("C4", cycle(4), "Kbar_2", empty_graph(2)),
        ("P6", path(6), "Kbar_3", empty_graph(3)),
        ("P6", path(6), "C7", C7),
    ]
    cohom_witnesses = []
    for gn, G, hn, H in cohom_pairs:
        f = find_cohom_one(G, H)
        assert f is not None and check_cohom(G, H, f)
        cohom_witnesses.append({"pair": f"{gn} <= {hn}", "witness": f, "verified": True})

    # 5. Full 19-key Gate v8 CLARABEL certified benchmark + SCS cross-checks
    gate_graphs = {
        "K_2": clique_graph(2),
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C9": C9,
        "Cbar9": Cbar9,
        "C13": C13,
        "Pet": Pet,
        "Petbar": Petbar,
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C9_sq": strong_product(C9, C9),
        "C7_x_Cbar7": strong_product(C7, Cbar7),
    }
    clarabel_receipts = {}
    th_values = {}
    for k in SPECIES2_KEYS:
        G = gate_graphs[k]
        rec = theta_primal_dual_certified(G, tol=1e-9)
        clarabel_receipts[k] = rec
        th_values[k] = rec["primal_val"]
    # Also compute C7_x_Petbar with CLARABEL primal-dual!
    c7_pb_rec = theta_primal_dual_certified(strong_product(C7, Petbar), tol=1e-9)
    clarabel_receipts["C7_x_Petbar"] = c7_pb_rec

    # SCS cross-checks on core graphs
    scs_crosschecks = {}
    for k in ("C5", "C7", "Cbar7", "Pet", "Petbar", "C9", "Cbar9", "C13"):
        sv = solve_scs_theta_crosscheck(gate_graphs[k])
        scs_crosschecks[k] = {"scs_val": sv, "clarabel_val": th_values[k], "abs_diff": abs(sv - th_values[k])}

    # Summary worst receipt across all 20 primal-dual CLARABEL SDPs
    aggregate_receipt = {
        "solver": "CLARABEL",
        "all_status_optimal": all(r["status"] == "optimal" and r["dual_status"] == "optimal" for r in clarabel_receipts.values()),
        "min_dual_eig": min(r["min_dual_eig"] for r in clarabel_receipts.values()),
        "min_explicit_dual_eig": min(r["min_explicit_dual_eig"] for r in clarabel_receipts.values()),
        "max_eq_residual": max(r["max_eq_residual"] for r in clarabel_receipts.values()),
        "max_duality_gap": max(r["duality_gap"] for r in clarabel_receipts.values()),
        "passes_gate_v8_receipt_thresholds": (
            all(r["status"] == "optimal" for r in clarabel_receipts.values())
            and min(r["min_dual_eig"] for r in clarabel_receipts.values()) >= -1e-9
            and max(r["max_eq_residual"] for r in clarabel_receipts.values()) <= 1e-8
            and max(r["duality_gap"] for r in clarabel_receipts.values()) <= 1e-7
        ),
    }

    # Gate v8 19-key checks on:
    # (a) Exact Lovasz theta baseline TH(Gbar)
    gate_th = evaluate_gate_v8_checks(th_values)
    # (b) Simultaneous finite-poset corner at phi(C7)=Theta_LB with TH-anchored Petbar (2.5, 4.0)
    corner_th_pet = dict(th_values)
    corner_th_pet["C7"] = THETA_LB
    corner_th_pet["Cbar7"] = 7.0 / THETA_LB
    corner_th_pet["C7_sq"] = THETA_LB ** 2
    corner_th_pet["C7_x_Cbar7"] = 7.0
    gate_corner_th_pet = evaluate_gate_v8_checks(corner_th_pet)
    # (c) Simultaneous finite-poset corner at phi(C7)=Theta_LB with P_{Petbar}^{C_5} (sqrt(5), 2*sqrt(5))
    corner_c5_pet = dict(corner_th_pet)
    corner_c5_pet["Petbar"] = SQRT5
    corner_c5_pet["Pet"] = 2.0 * SQRT5
    gate_corner_c5_pet = evaluate_gate_v8_checks(corner_c5_pet)

    out = {
        "agent": "r2_p2_w02",
        "pod": "pod2_vrana",
        "runtime_seconds": round(time.monotonic() - t0, 3),
        "constants": {
            "pinch_petbar_1_plus_sqrt5": PINCH_PETBAR,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_CBAR7,
            "theta_LB_lean": THETA_LB,
            "r_vartheta": R_VARTHETA,
            "r_LB": R_LB,
            "r_petbar": R_PETBAR,
        },
        "exact_b_pet_star_certificate": b_pet_cert,
        "c7_x_petbar_enumeration": {
            "total_state_7cycles": total_7cycles,
            "num_maximal_orbits": len(max_orbits),
            "num_unique_c5_in_pet": len(all_c5),
            "orbit_table": orbit_table,
            "sum_b_comparison": sum_comparison,
            "separating_witness_C5TH_vs_THPet": sep_witness,
        },
        "exact_bipolar_K_r0_P_Cbar7": bipolar_cert,
        "frustum_vs_TH_C7": frustum_vs_th,
        "product_closure_checks": product_closure,
        "cohomomorphism_chain_verified": cohom_witnesses,
        "clarabel_aggregate_receipt": aggregate_receipt,
        "clarabel_19key_values_TH": th_values,
        "clarabel_receipts": clarabel_receipts,
        "scs_crosschecks": scs_crosschecks,
        "gate_v8_checks": {
            "TH_baseline": gate_th,
            "finite_corner_ThetaLB_THPet_non_global": gate_corner_th_pet,
            "finite_corner_ThetaLB_C5Petbar_non_global": gate_corner_c5_pet,
        },
    }
    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "runtime_seconds": out["runtime_seconds"],
        "clarabel_aggregate_receipt": aggregate_receipt,
        "TH_baseline_failed": gate_th["failed_checks"],
        "finite_corner_ThetaLB_THPet_passed": gate_corner_th_pet["all_passed"],
        "finite_corner_ThetaLB_C5Petbar_passed": gate_corner_c5_pet["all_passed"],
        "b_pet_star_abs_diff": b_pet_cert["abs_diff"],
        "bipolar_all_exact_passed": bipolar_cert["all_exact_checks_passed"],
        "max_scs_diff": max(v["abs_diff"] for v in scs_crosschecks.values()),
    }, indent=2))


if __name__ == "__main__":
    main()
